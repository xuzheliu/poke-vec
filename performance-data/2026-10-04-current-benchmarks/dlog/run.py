"""Build current sources and measure the existing complete dlog case."""
from pathlib import Path
from zoneinfo import ZoneInfo
import datetime, hashlib, json, os, platform, shutil, subprocess

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
BUILD = OUT / 'build'
CPU = 7
LEVELS = (1, 3, 5)
TIMEZONE = ZoneInfo('Asia/Shanghai')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
now = lambda: datetime.datetime.now(TIMEZONE).isoformat()
def dump(name, obj):
    (OUT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n')
def controls():
    paths = [Path('/sys/devices/system/cpu/cpufreq/boost'),
             Path('/sys/devices/system/cpu/smt/active'),
             *Path(f'/sys/devices/system/cpu/cpu{CPU}/cpufreq').glob('scaling_*')]
    return {str(p): p.read_text().strip() for p in paths if p.is_file()}

assert not (OUT / 'records.json').exists(), 'Use a new directory for a new campaign'
assert not BUILD.exists(), 'Fresh build directory required'
assert CPU in os.sched_getaffinity(0)
assert 'microsoft' not in platform.release().lower()
(OUT / 'bin').mkdir()
(OUT / 'worktree.patch').write_bytes(subprocess.check_output(['git', 'diff', '--binary'], cwd=ROOT))
source_hashes = {str(p.relative_to(ROOT)): sha(p)
                 for d in ('src', '.cmake', 'include', 'scripts')
                 for p in (ROOT / d).rglob('*') if p.is_file()}
source_hashes['CMakeLists.txt'] = sha(ROOT / 'CMakeLists.txt')
commands = []
def run(args, label):
    args = list(map(str, args))
    result = subprocess.run(args, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log = label + '.log'
    (OUT / log).write_text(result.stdout)
    commands.append(dict(command=args, log=log, returncode=result.returncode))
    dump('build-commands.json', commands)
    assert result.returncode == 0, (label, result.stdout[-4000:])
    print(label, 'PASS', flush=True)
    return result.stdout

run(['cmake', '-S', ROOT, '-B', BUILD, '-DCMAKE_C_COMPILER=clang',
     '-DCMAKE_BUILD_TYPE=Release', '-DCMAKE_EXPORT_COMPILE_COMMANDS=ON',
     '-DCMAKE_C_FLAGS=-march=native -mtune=native -fno-vectorize -fno-slp-vectorize',
     '-DPOKE_BUILD_TYPE=opt', '-DPOKE_OPT_LVL1_BACKEND=r51p431',
     '-DPOKE_MATCHED_BASELINE=OFF', '-DPOKE_COMPONENT_PROFILE=OFF', '-DPOKE_REF_PROFILE=OFF'], 'configure')
run(['cmake', '--build', BUILD, '-j', '6', '--target',
     *[f'curve-bench_poke_lvl{n}' for n in LEVELS],
     *[f'curve-correctness.test_poke_lvl{n}' for n in LEVELS]], 'build')
result = run(['ctest', '--test-dir', BUILD, '--output-on-failure',
              '-R', r'^curve-correctness\.test_poke_lvl[135]$'], 'correctness')
assert '0 tests failed out of 3' in result
for name in ('CMakeCache.txt', 'compile_commands.json'):
    shutil.copy2(BUILD / name, OUT / name)
dump('flags-links.json', {str(p.relative_to(BUILD)): p.read_text()
                        for pattern in ('flags.make', 'link.txt') for p in BUILD.rglob(pattern)})
binaries = {}
for n in LEVELS:
    binary, = BUILD.rglob(f'curve-bench_poke_lvl{n}')
    frozen = OUT / 'bin' / f'curve-dlog-{n}'
    shutil.copy2(binary, frozen)
    binaries[n] = frozen
    s = run(['setarch', 'x86_64', '-R', 'taskset', '-c', CPU, frozen,
             '--case', 'dlog', '1', '1'], f'smoke-{n}')
    assert 'ec_dlog_weil_5 correctness: PASS' in s
    assert 'ec_dlog_weil_35 correctness: PASS' in s
    assert 'CURVE_BENCH_STATUS=PASS' in s

meta = dict(started=now(), cpu=CPU, unit='TSC ticks', runs=5, outer=21, inner=10,
            uname=platform.uname()._asdict(),
            lscpu=subprocess.check_output(['lscpu'], text=True),
            os_release=Path('/etc/os-release').read_text(),
            compiler=subprocess.check_output(['clang', '--version'], text=True),
            git_head=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
            controls_before=controls(), source_hashes=source_hashes,
            binary_hashes={str(p): sha(p) for p in binaries.values()},
            boundary='Ordinary ec_basis_t/ec_curve_t input; fixture copy and output zeroing included on both sides; complete function including vector representation conversion; four scalar outputs consumed after timing.',
            baseline='Scalar ec_dlog_weil_5/35 using BMI2/ADX Fp/Fp2; vector *_pairing_parallel with ordinary input interface, not *_51.',
            ASLR='setarch x86_64 -R for each process')
assert meta['controls_before']['/sys/devices/system/cpu/cpufreq/boost'] == '0'
assert meta['controls_before']['/sys/devices/system/cpu/smt/active'] == '0'
assert all(sha(ROOT / p) == h for p, h in source_hashes.items())
dump('environment.json', meta)
records = []
for i in range(5):
    for n in LEVELS if i % 2 == 0 else reversed(LEVELS):
        args = ['setarch', 'x86_64', '-R', 'taskset', '-c', str(CPU),
                str(binaries[n]), '--case', 'dlog', '21', '10']
        start = datetime.datetime.now(TIMEZONE)
        result = subprocess.run(args, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = f'run-dlog-{n}-{i}.txt'
        (OUT / log).write_text(result.stdout)
        records.append(dict(level=n, run=i, command=args, log=log, started=start.isoformat(),
                            seconds=(datetime.datetime.now(TIMEZONE)-start).total_seconds(), returncode=result.returncode))
        dump('records.json', records)
        assert result.returncode == 0 and 'CURVE_BENCH_STATUS=PASS' in result.stdout, log
        print('dlog', n, i+1, '/5 PASS', flush=True)
after = controls()
end = dict(finished=now(), invocations=len(records), controls_after=after,
           sources_unchanged=all(sha(ROOT / p) == h for p, h in source_hashes.items()),
           binaries_unchanged=all(sha(Path(p)) == h for p, h in meta['binary_hashes'].items()))
dump('end-audit.json', end)
assert end['sources_unchanged'] and end['binaries_unchanged']
assert all(after[k] == v for k, v in meta['controls_before'].items() if not k.endswith('scaling_cur_freq'))
print('All 15 fresh dlog invocations passed', flush=True)
