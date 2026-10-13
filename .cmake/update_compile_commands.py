#!/usr/bin/env python3
"""Merge CMake databases for clangd; optional configurations generate metadata only."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def merge_databases(databases):
    """Keep the first real command for each source, in caller-selected priority."""
    commands = {}
    for database in databases:
        for entry in json.loads(database.read_text()):
            directory = Path(entry["directory"])
            if not directory.is_absolute():
                directory = database.parent / directory
            source = (directory / entry["file"]).resolve()
            if not source.is_file():
                raise ValueError(f"Stale compilation database {database}: missing {source}")
            entry = dict(entry, directory=str(directory.resolve()), file=str(source))
            commands.setdefault(str(source), entry)
    if not commands:
        raise ValueError("No compilation commands found")
    return [commands[source] for source in sorted(commands)]


def configure_metadata(name, preset, options):
    directory = ROOT / ".cache" / "clangd" / name
    command = ["cmake", "--preset", preset, "-B", str(directory), *options]
    result = subprocess.run(command, cwd=ROOT, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(result.stdout)
    return directory / "compile_commands.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("databases", nargs="*", type=Path,
                        help="Databases in priority order (default: build-opt, build-ref, build-asm)")
    parser.add_argument("--all-backends", action="store_true",
                        help="Also configure index metadata for RADIX-52, INKE and profiling sources")
    parser.add_argument("--output", type=Path, default=ROOT / "compile_commands.json")
    args = parser.parse_args()
    databases = args.databases or [ROOT / f"build-{family}" / "compile_commands.json"
                                   for family in ("opt", "ref", "asm")]
    try:
        for database in databases:
            if not database.is_file():
                raise ValueError(f"Missing {database}; configure ref, asm and opt presets first.")
        if args.all_backends:
            databases += [
                configure_metadata("opt-r51-profile", "opt", ["-DPOKE_COMPONENT_PROFILE=ON"]),
                configure_metadata("opt-r52", "opt", ["-DPOKE_OPT_LVL1_BACKEND=r52p431"]),
                configure_metadata("ref-extra", "ref", [
                    "-DPOKE_ACTIVE_VARIANTS=poke_lvl1;poke_lvl3;poke_lvl5;inke_lvl1;inke_lvl3;inke_lvl5",
                    "-DPOKE_MATCHED_BASELINE=ON", "-DPOKE_COMPONENT_PROFILE=ON", "-DPOKE_REF_PROFILE=ON",
                ]),
            ]
        commands = merge_databases(databases)
        output = args.output.resolve()
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent,
                                         prefix=".compile_commands-", delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(commands, stream, ensure_ascii=False, indent=2)
            stream.write("\n")
        temporary.replace(output)
        print(f"Indexed {len(commands)} source files from {len(databases)} databases: {output}")
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
