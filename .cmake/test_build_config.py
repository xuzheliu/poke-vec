#!/usr/bin/env python3
"""Check CMake backend selection and instruction-set isolation (no compilation)."""

import json
import shlex
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class BuildConfigurationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="poke-cmake-test-")
        self.addCleanup(self.temp.cleanup)
        self.build = Path(self.temp.name)

    def configure(self, family, *options, succeeds=True):
        result = subprocess.run(
            ["cmake", "-S", str(ROOT), "-B", str(self.build),
             "-DCMAKE_C_COMPILER=clang",
             "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON", f"-DPOKE_BUILD_TYPE={family}",
             *options], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        )
        if not succeeds:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            return result.stdout
        self.assertEqual(result.returncode, 0, result.stdout)
        return json.loads((self.build / "compile_commands.json").read_text())

    def test_reference_has_no_vector_sources_or_native_cpu_flags(self):
        entries = self.configure("ref")
        for entry in entries:
            self.assertNotRegex(entry["file"], r"/src/(gf|ec|hd|poke)/avx512/")
            self.assertNotIn("-march=native", entry["command"])
            self.assertNotIn("-mavx", entry["command"])

    def test_assembly_is_scalar_and_builds_all_levels(self):
        entries = self.configure("asm")
        files = {entry["file"] for entry in entries}
        for level in (1, 3, 5):
            self.assertIn(str(ROOT / f"src/gf/asm/poke_lvl{level}/fp.S"), files)
        for entry in entries:
            self.assertNotRegex(entry["file"], r"/src/(gf|ec|hd|poke)/avx512/")
            self.assertNotIn("-march=native", entry["command"])
            self.assertNotIn("-mavx", entry["command"])

    def test_optimized_defaults_to_all_radix51_backends(self):
        entries = self.configure("opt")
        files = {entry["file"] for entry in entries}
        for backend in ("r51p431", "r51p648", "r51p863"):
            source = str(ROOT / f"src/ec/avx512/{backend}/vec_ecx/curve.c")
            self.assertIn(source, files)
            prime = backend.split("p")[1]
            self.assertIn(str(ROOT / f"src/gf/avx512/{backend}/fp{prime}.c"), files)
            self.assertIn(str(ROOT / f"src/gf/avx512/{backend}/fp2.c"), files)
            command = next(e["command"] for e in entries if e["file"] == source)
            self.assertIn("-mavx512ifma", command)
            self.assertNotIn("-march=native", command)
        self.assertIn(str(ROOT / "src/hd/avx512/test/sqisign_schedule.c"), files)

    def test_backend_switch_does_not_reuse_stale_radix51_selection(self):
        self.configure("opt", "-DPOKE_OPT_LVL1_BACKEND=r51p431")
        entries = self.configure("opt", "-DPOKE_OPT_LVL1_BACKEND=r52p431")
        files = {entry["file"] for entry in entries}
        self.assertIn(str(ROOT / "src/ec/avx512/r52p431/vec_ecx/curve.c"), files)
        self.assertNotIn(str(ROOT / "src/gf/avx512/r51p431/fp431.c"), files)

    def test_removed_family_has_actionable_error(self):
        output = self.configure("r51p431", succeeds=False)
        self.assertIn("opt", output)

    def test_optimized_rejects_inke(self):
        output = self.configure("opt", "-DPOKE_ACTIVE_VARIANTS=inke_lvl1", succeeds=False)
        self.assertIn("POKE_ACTIVE_VARIANTS", output)

    def test_all_families_disable_automatic_vectorization(self):
        for family in ('ref', 'asm', 'opt'):
            for row in self.configure(family):
                if row['file'].endswith('.c'):
                    self.assertIn('-fno-vectorize', row['command'])
                    self.assertIn('-fno-slp-vectorize', row['command'])

    def test_benchmark_rejects_missing_asm_build(self):
        output = self.configure('opt', '-DPOKE_BENCH_ASM_BUILD_DIR=/missing/poke-asm', succeeds=False)
        self.assertIn('POKE_BENCH_ASM_BUILD_DIR', output)

    def test_external_asm_archives_only_link_into_benchmarks(self):
        # Empty archives suffice to inspect the generated link graph.
        asm = self.build / 'asm'
        (asm / 'src').mkdir(parents=True)
        (asm / 'CMakeCache.txt').write_text(
            'POKE_BUILD_TYPE:STRING=asm\nPOKE_MATCHED_BASELINE:BOOL=ON\n'
            'POKE_COMPONENT_PROFILE:BOOL=OFF\n')
        for level in (1, 3, 5):
            for part in ('ec', 'hd', 'gf'):
                (asm / 'src' / f'libpoke_{part}_poke_lvl{level}.a').touch()
        self.configure('opt', '-DPOKE_BENCH_ASM_BUILD_DIR=' + str(asm))
        for level in (1, 3, 5):
            link, = self.build.rglob(f'curve-bench_poke_lvl{level}.dir/link.txt')
            command = link.read_text()
            archives = [(link.parents[2] / arg).resolve()
                        for arg in shlex.split(command) if arg.endswith('.a')]
            for part in ('ec', 'hd', 'gf'):
                self.assertIn(asm / 'src' / f'libpoke_{part}_poke_lvl{level}.a', archives)
            self.assertIn('--start-group', command)
            for target in ('poke-test', 'curve-correctness.test'):
                link, = self.build.rglob(f'{target}_poke_lvl{level}.dir/link.txt')
                archives = [(link.parents[2] / arg).resolve()
                            for arg in shlex.split(link.read_text()) if arg.endswith('.a')]
                self.assertFalse(any(path.is_relative_to(asm) for path in archives))


if __name__ == "__main__":
    unittest.main()
