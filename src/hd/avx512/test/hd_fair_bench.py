#!/usr/bin/env python3
"""Collect isolated HD benchmark processes, retain evidence, and pair JSONL samples.

Example: python3 src/hd/avx512/test/hd_fair_bench.py --build-dir build --output results/run1
Ratios are numerator/denominator (defaults asm/vector, sqisign/vector, and layout
vector2/vector4 plus vector2/vector8 where those numerator backends occur): values above 1 mean the
numerator took more TSC ticks. TSC ticks are not claimed to be core cycles.
No CPU, affinity, governor, or frequency settings are changed.
"""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys

GROUP = ('level', 'case', 'frame', 'cache', 'fixture', 'outputs', 'unit')
BACKENDS = {'asm', 'vector', 'sqisign', 'vector2', 'vector4', 'vector8'}
DEFAULT_PAIRS = [('asm', 'vector'), ('sqisign', 'vector'),
                 ('vector2', 'vector4'), ('vector2', 'vector8')]


def applicable_pairs(backends, pairs, case=None):
    if pairs is not None:
        return [p for p in pairs if any(b in backends for b in p)]
    if case in ('generic-equal8-2x-vs-4x', 'generic-equal8-2x-vs-8x'):
        width = case[-2]
        return [('vector2', f'vector{width}')]
    selected = [p for p in DEFAULT_PAIRS if p[0] in backends]
    if not selected:
        raise ValueError(f'no default comparator for backends {sorted(backends)}')
    return selected


def group_key(row):
    return tuple(row[k] for k in GROUP)


def parse_records(stdout, *, level, case, samples, reps, pairs):
    """Require full, unique, metadata-identical pairs at every sample index."""
    records, indexed = [], {}
    requested = BACKENDS if pairs is None else {backend for pair in pairs for backend in pair}
    for number, line in enumerate(stdout.splitlines(), 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except ValueError as exc:
            raise ValueError(f'line {number}: invalid JSON') from exc
        if not isinstance(row, dict):
            raise ValueError(f'line {number}: expected object')
        for key in ('kind', 'case', 'backend', 'frame', 'cache', 'fixture', 'order', 'unit'):
            if not isinstance(row.get(key), str) or not row[key]:
                raise ValueError(f'line {number}: invalid {key}')
        for key in ('ticks', 'reps', 'outputs', 'sample', 'level'):
            if type(row.get(key)) is not int or row[key] < (0 if key == 'sample' else 1):
                raise ValueError(f'line {number}: invalid {key}')
        if (row['kind'] != 'hd_sample' or row['unit'] != 'tsc_ticks'
                or row['level'] != level or not (row['case'] == case
                    or (case == 'fair-generic' and row['case'].startswith(('generic-', 'theta-')))
                    or (case == 'fair-gluing' and row['case'].startswith('gluing-')))
                or row['reps'] != reps or row['sample'] >= samples
                or row['order'] != ('BA' if row['sample'] & 1 else 'AB')
                or row['backend'] not in BACKENDS):
            raise ValueError(f'line {number}: unexpected record metadata')
        key = group_key(row) + (row['sample'], row['backend'])
        if key in indexed:
            raise ValueError(f'line {number}: duplicate sample {key}')
        indexed[key] = row
        records.append(row)
    if not records:
        raise ValueError('empty sample stream')
    groups = {group_key(row) for row in records if row['backend'] in requested}
    if not groups:
        raise ValueError('no requested comparison records')
    for group in groups:
        backends = {r['backend'] for r in records if group_key(r) == group}
        for left, right in applicable_pairs(backends, pairs, group[1]):
            # A requested pair must occur together wherever either member occurs.
            if not any(group + (i, b) in indexed for i in range(samples) for b in (left, right)):
                continue
            for i in range(samples):
                try:
                    a, b = (indexed[group + (i, backend)] for backend in (left, right))
                except KeyError as exc:
                    raise ValueError(f'missing pair: {group}, sample {i}, {left}/{right}') from exc
                if a['order'] != b['order']:
                    raise ValueError(f'mismatched order: {group}, sample {i}')
    # Validate completeness of diagnostic-only rows too.
    for group, backend in {(group_key(r), r['backend']) for r in records}:
        if any(group + (i, backend) not in indexed for i in range(samples)):
            raise ValueError(f'incomplete backend samples: {group}, {backend}')
    return records


def summarize(process_records, pairs):
    grouped = defaultdict(lambda: defaultdict(dict))
    for process, rows in enumerate(process_records):
        for row in rows:
            grouped[group_key(row)][process, row['sample']][row['backend']] = row
    summaries = []
    for group, observations in sorted(grouped.items()):
        backends = {backend for rows in observations.values() for backend in rows}
        for left, right in applicable_pairs(backends, pairs, group[1]):
            matched = [(key, rows) for key, rows in sorted(observations.items())
                       if left in rows and right in rows]
            if not matched:
                continue
            a = [rows[left]['ticks'] / rows[left]['reps'] for _, rows in matched]
            b = [rows[right]['ticks'] / rows[right]['reps'] for _, rows in matched]
            ratios = [x / y for x, y in zip(a, b)]
            per_process = []
            for process in sorted({key[0] for key, _ in matched}):
                indexes = [i for i, (key, _) in enumerate(matched) if key[0] == process]
                ma = statistics.median(a[i] for i in indexes)
                mb = statistics.median(b[i] for i in indexes)
                per_process.append(dict(process=process, ratio_of_medians=ma / mb,
                                        median_paired_ratio=statistics.median(ratios[i] for i in indexes)))
            summaries.append(dict(zip(GROUP, group), numerator=left, denominator=right,
                                  median_ticks_per_rep={left: statistics.median(a), right: statistics.median(b)},
                                  ratio_of_medians=statistics.median(a) / statistics.median(b),
                                  median_paired_ratio=statistics.median(ratios), paired_ratios=ratios,
                                  observations=len(matched), processes=len(per_process), per_process=per_process))
    return summaries


def layout_summaries(process_records):
    """Summarize only directly timed, paired equal-eight layout experiments.

    Ordinary generic-eval-{2,4,8}x samples run in separate timing blocks and are
    deliberately never treated as paired measurements across those cases.
    """
    cases = {'generic-equal8-2x-vs-4x', 'generic-equal8-2x-vs-8x'}
    direct = [[r for r in rows if r['case'] in cases] for rows in process_records]
    if any(r['outputs'] != 8 for rows in direct for r in rows):
        raise ValueError('equal-eight layout experiments must report eight outputs')
    return summarize(direct, None)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def capture(command, cwd=None):
    try:
        result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return dict(command=command, returncode=result.returncode, stdout=result.stdout, stderr=result.stderr)
    except OSError as exc:
        return dict(command=command, error=str(exc))


def provenance(source, build, binaries):
    diff = capture(['git', 'diff', '--binary', 'HEAD'], source)
    source_list = capture(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'], source)
    source_hashes = {}
    for name in source_list.get('stdout', '').split('\0'):
        path = source / name
        if not name or not path.is_file() or build in path.parents:
            continue
        if any(part.startswith(('build', 'evidence', 'results', '__pycache__')) for part in Path(name).parts):
            continue
        source_hashes[name] = digest(path)
    commands = list(build.rglob('compile_commands.json'))
    cache = build / 'CMakeCache.txt'
    cache_text = cache.read_text(errors='replace') if cache.exists() else ''
    compilers = sorted(set(re.findall(r'^CMAKE_(?:C|CXX)_COMPILER:(?:FILEPATH|STRING)=(.+)$', cache_text, re.M)))
    cpu = Path('/proc/cpuinfo')
    governors = {}
    for path in Path('/sys/devices/system/cpu').glob('cpu[0-9]*/cpufreq/scaling_governor'):
        try:
            governors[str(path)] = path.read_text().strip()
        except OSError:
            pass
    return dict(timestamp_utc=datetime.now(timezone.utc).isoformat(),
                source=str(source), build=str(build), platform=platform.platform(),
                python=sys.version, cpuinfo=cpu.read_text() if cpu.exists() else None,
                lscpu=capture(['lscpu']), affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
                governors=governors, git_sha=capture(['git', 'rev-parse', 'HEAD'], source),
                git_status=capture(['git', 'status', '--porcelain=v1', '--untracked-files=all'], source),
                git_diff=diff, git_diff_sha256=hashlib.sha256(diff.get('stdout', '').encode()).hexdigest(),
                source_file_sha256=source_hashes,
                compile_commands={str(p): digest(p) for p in commands}, cmake_cache=cache_text,
                compiler_versions=[capture([c, '--version']) for c in compilers],
                binaries={str(p): digest(p) for p in binaries},
                environment={k: os.environ[k] for k in ('CC', 'CXX', 'CFLAGS', 'CXXFLAGS', 'LDFLAGS', 'OMP_NUM_THREADS') if k in os.environ})


def recompute(directory):
    """Revalidate a complete saved campaign without executing or writing anything."""
    directory = Path(directory).resolve()
    manifest = json.loads((directory / 'campaign.json').read_text())
    if not isinstance(manifest, dict) or manifest.get('status') != 'complete':
        raise ValueError('recomputation requires a complete campaign')
    config = manifest.get('configuration', {})
    if not isinstance(config, dict):
        raise ValueError('invalid saved configuration')
    for name in ('processes', 'samples', 'reps', 'warmup'):
        value = config.get(name)
        if type(value) is not int or value < (0 if name == 'warmup' else 1):
            raise ValueError(f'invalid saved {name}')
    levels, cases = config.get('levels'), config.get('cases')
    if (not isinstance(levels, list) or not levels
            or any(type(level) is not int or level not in (1, 3, 5) for level in levels)
            or len(set(levels)) != len(levels)):
        raise ValueError('invalid saved levels')
    if (not isinstance(cases, list) or not cases
            or any(not isinstance(case, str) or not re.fullmatch(r'[a-zA-Z0-9_-]+', case) for case in cases)
            or len(set(cases)) != len(cases)):
        raise ValueError('invalid saved cases')
    saved_pairs = config.get('pair')
    if saved_pairs is not None and (not isinstance(saved_pairs, list) or not saved_pairs
                                    or any(not isinstance(p, str) for p in saved_pairs)):
        raise ValueError('invalid saved pairs')
    pairs = [tuple(p.split(':')) for p in saved_pairs] if saved_pairs else None
    if any(len(p) != 2 or p[0] == p[1] or any(b not in BACKENDS for b in p) for p in (pairs or [])):
        raise ValueError('invalid saved pairs')
    expected = [(level, case, process) for level in levels for case in cases
                for process in range(config['processes'])]
    runs = manifest.get('runs')
    if not isinstance(runs, list) or len(runs) != len(expected):
        raise ValueError('missing or extra saved runs')
    all_records, signatures = [], {}
    for run, key in zip(runs, expected):
        level, case, process = key
        if (not isinstance(run, dict) or any(type(run.get(k)) is not int for k in ('level', 'process', 'returncode'))
                or (run.get('level'), run.get('case'), run.get('process')) != key
                or run.get('returncode') != 0):
            raise ValueError('saved run identity, order or exit status mismatch')
        command = run.get('command')
        expected_args = ['--case', case, str(config['reps']), str(config['samples']), str(config['warmup'])]
        if (not isinstance(command, list) or len(command) != 6
                or not isinstance(command[0], str) or not command[0]
                or command[1:] != expected_args):
            raise ValueError('saved run command does not match configuration')
        prefix = f'lvl{level}-{case}-process{process}'
        for stream in ('stdout', 'stderr'):
            name = prefix + '.' + stream
            if run.get(stream) != name or (directory / name).resolve().parent != directory:
                raise ValueError('invalid saved log path')
            if not (directory / name).is_file():
                raise ValueError('missing saved log')
        rows = parse_records((directory / run['stdout']).read_text(), level=level, case=case,
                             samples=config['samples'], reps=config['reps'], pairs=pairs)
        current = {(group_key(r), r['backend']) for r in rows}
        if (level, case) in signatures and signatures[level, case] != current:
            raise ValueError('saved metadata/backend groups changed across processes')
        signatures[level, case] = current
        all_records.append(rows)
    summary = summarize(all_records, pairs)
    if not summary:
        raise ValueError('no saved comparisons found')
    return dict(ratio_definition='numerator ticks/reps divided by denominator ticks/reps',
                groups=summary, equal_eight_layout_groups=layout_summaries(all_records))


def positive(value):
    value = int(value)
    if value <= 0:
        raise argparse.ArgumentTypeError('must be positive')
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recompute', type=Path, help='read-only recomputation of saved campaign; emit JSON to stdout')
    parser.add_argument('--build-dir', type=Path)
    parser.add_argument('--output', type=Path, help='new directory; never overwrites a campaign')
    parser.add_argument('--source-dir', type=Path, default=Path(__file__).resolve().parents[4])
    parser.add_argument('--levels', nargs='+', type=int, choices=[1, 3, 5], default=[1, 3, 5])
    parser.add_argument('--cases', nargs='+', default=['fair-gluing', 'fair-generic'])
    parser.add_argument('--processes', type=positive, default=5)
    parser.add_argument('--samples', type=positive, default=31)
    parser.add_argument('--reps', type=positive, default=16)
    parser.add_argument('--warmup', type=int, default=8)
    parser.add_argument('--pair', action='append', help='explicit numerator:denominator; repeat; otherwise infer fair/layout comparisons')
    args = parser.parse_args(argv)
    if args.recompute is not None:
        supplied = sys.argv[1:] if argv is None else argv
        if not ((len(supplied) == 2 and supplied[0] == '--recompute')
                or (len(supplied) == 1 and supplied[0].startswith('--recompute='))):
            parser.error('--recompute is standalone and uses only the saved configuration')
        try:
            print(json.dumps(recompute(args.recompute), indent=2))
            return 0
        except (OSError, ValueError) as exc:
            print(f'Recomputation failed: {exc}', file=sys.stderr)
            return 1
    if args.build_dir is None or args.output is None:
        parser.error('--build-dir and --output are required unless using --recompute')
    pairs = [tuple(p.split(':')) for p in args.pair] if args.pair else None
    if any(len(p) != 2 or p[0] == p[1] or any(b not in BACKENDS for b in p) for p in (pairs or [])):
        parser.error('pairs require two distinct known backends')
    if args.warmup < 0 or any(not re.fullmatch(r'[a-zA-Z0-9_-]+', c) for c in args.cases):
        parser.error('warmup must be nonnegative; cases must be safe identifiers')
    if len(set(args.levels)) != len(args.levels) or len(set(args.cases)) != len(args.cases):
        parser.error('duplicate levels/cases are not allowed')
    args.output.mkdir(parents=True, exist_ok=False)
    build = args.build_dir.resolve()
    manifest = dict(status='running', configuration={k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}, runs=[])
    def write(name, value):
        (args.output / name).write_text(json.dumps(value, indent=2) + '\n')
    all_records = []
    try:
        binaries = {}
        for level in args.levels:
            matches = [p for p in build.rglob(f'hd-bench_poke_lvl{level}') if p.is_file()]
            if len(matches) != 1:
                raise ValueError(f'expected one lvl{level} binary under {build}, found {len(matches)}')
            binaries[level] = matches[0]
        manifest['provenance'] = provenance(args.source_dir.resolve(), build, binaries.values())
        write('campaign.json', manifest)
        for level in args.levels:
            for case in args.cases:
                signatures = None
                for process in range(args.processes):
                    prefix = f'lvl{level}-{case}-process{process}'
                    command = [str(binaries[level]), '--case', case, str(args.reps), str(args.samples), str(args.warmup)]
                    start = datetime.now(timezone.utc).isoformat()
                    with (args.output / (prefix + '.stdout')).open('wb') as stdout, (args.output / (prefix + '.stderr')).open('wb') as stderr:
                        result = subprocess.run(command, stdout=stdout, stderr=stderr)
                    manifest['runs'].append(dict(level=level, case=case, process=process, command=command,
                                                 started_utc=start, returncode=result.returncode, stdout=prefix + '.stdout', stderr=prefix + '.stderr'))
                    write('campaign.json', manifest)
                    if result.returncode:
                        raise ValueError(f'{prefix} exited {result.returncode}; entire campaign discarded')
                    rows = parse_records((args.output / (prefix + '.stdout')).read_text(), level=level, case=case,
                                         reps=args.reps, samples=args.samples, pairs=pairs)
                    current = {(group_key(r), r['backend']) for r in rows}
                    if signatures is not None and current != signatures:
                        raise ValueError(f'{prefix}: metadata/backend groups changed across processes')
                    signatures = current
                    all_records.append(rows)
        summary = summarize(all_records, pairs)
        if not summary:
            raise ValueError('no comparisons found')
        write('summary.json', dict(ratio_definition='numerator ticks/reps divided by denominator ticks/reps', groups=summary,
                                   equal_eight_layout_groups=layout_summaries(all_records)))
        manifest['status'] = 'complete'
        write('campaign.json', manifest)
    except (OSError, ValueError) as exc:
        manifest.update(status='failed', error=str(exc))
        write('campaign.json', manifest)
        print(f'Campaign failed: {exc}', file=sys.stderr)
        return 1
    print(f'Campaign complete: {args.output / "summary.json"}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
