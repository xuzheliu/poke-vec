#!/usr/bin/env python3

import argparse
import re
import statistics
from pathlib import Path


LEVELS = ("lvl1", "lvl3", "lvl5")
OPERATIONS = ("keygen", "encrypt", "decrypt")
OPERATION_DISPLAY = {
    "keygen": "KeyGen",
    "encrypt": "Encrypt",
    "decrypt": "Decrypt",
}
STAGES = (
    "integer_representation",
    "three_isogeny_chain",
    "two_two_isogeny_chain",
    "torsion_basis_generation",
    "weil_pairing_discrete_logarithms",
    "double_scalar_multiplication",
    "scalar_multiplication",
    "integer_modular_inversion",
    "hash_xof",
)
DISPLAY = {
    "integer_representation": "integer representation",
    "three_isogeny_chain": "3-isogeny chain",
    "two_two_isogeny_chain": "(2,2)-isogeny chain",
    "torsion_basis_generation": "torsion-basis generation",
    "weil_pairing_discrete_logarithms": "Weil-pairing discrete logarithms",
    "double_scalar_multiplication": "double-scalar multiplication",
    "scalar_multiplication": "scalar multiplication",
    "integer_modular_inversion": "integer modular inversion",
    "hash_xof": "hash/XOF",
    "covered_subtotal": "*Covered subtotal*",
    "other_uninstrumented": "*Other/uninstrumented*",
}
NO_COMPONENT_SPEEDUP = {
    "integer_representation",
    "torsion_basis_generation",
    "integer_modular_inversion",
    "hash_xof",
    "covered_subtotal",
    "other_uninstrumented",
}
FIELDS = re.compile(r"([a-z_]+)=([^ ]+)")


def parse_profile(path):
    records = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("poke_component_profile "):
            continue
        fields = dict(FIELDS.findall(line))
        key = (fields["operation"], fields["category"])
        if key in records:
            raise ValueError(f"duplicate record in {path}: {key}")
        records[key] = {
            "impl": fields["impl"],
            "level": fields["level"],
            "samples": int(fields["samples"]),
            "mean": float(fields["mean"]),
            "share": float(fields["share"]),
            "calls": float(fields["calls"]),
        }
    expected = {
        (operation, category)
        for operation in OPERATIONS
        for category in (
            "full",
            *STAGES,
            "covered_subtotal",
            "other_uninstrumented",
            "adjusted_without_common_heavy",
        )
    }
    missing = expected - records.keys()
    if missing:
        raise ValueError(f"missing records in {path}: {sorted(missing)}")
    return records


def median(values):
    return statistics.median(values)


def paired_ratios(pairs, operation, category):
    return [
        scalar[(operation, category)]["mean"]
        / vector[(operation, category)]["mean"]
        for scalar, vector in pairs
    ]


def format_speedup(values):
    return f"**{median(values):.2f}×** [{min(values):.2f}, {max(values):.2f}]"


def audit_pair(scalar, vector):
    errors = []
    ratio_errors = []
    for operation in OPERATIONS:
        for profile in (scalar, vector):
            full = profile[(operation, "full")]["mean"]
            covered = profile[(operation, "covered_subtotal")]["mean"]
            other = profile[(operation, "other_uninstrumented")]["mean"]
            adjusted = profile[
                (operation, "adjusted_without_common_heavy")
            ]["mean"]
            shared = (
                profile[(operation, "integer_representation")]["mean"]
                + profile[(operation, "torsion_basis_generation")]["mean"]
            )
            errors.extend(
                (abs(full - covered - other), abs(adjusted - (full - shared)))
            )

        scalar_full = scalar[(operation, "full")]["mean"]
        vector_full = vector[(operation, "full")]["mean"]
        scalar_sum = (
            scalar[(operation, "covered_subtotal")]["mean"]
            + scalar[(operation, "other_uninstrumented")]["mean"]
        )
        vector_sum = (
            vector[(operation, "covered_subtotal")]["mean"]
            + vector[(operation, "other_uninstrumented")]["mean"]
        )
        ratio_errors.append(
            abs(scalar_full / vector_full - scalar_sum / vector_sum)
        )
        scalar_adjusted = scalar[
            (operation, "adjusted_without_common_heavy")
        ]["mean"]
        vector_adjusted = vector[
            (operation, "adjusted_without_common_heavy")
        ]["mean"]
        adjusted_stages = tuple(
            stage
            for stage in STAGES
            if stage
            not in ("integer_representation", "torsion_basis_generation")
        )
        scalar_adjusted_sum = scalar[
            (operation, "other_uninstrumented")
        ]["mean"] + sum(
            scalar[(operation, stage)]["mean"] for stage in adjusted_stages
        )
        vector_adjusted_sum = vector[
            (operation, "other_uninstrumented")
        ]["mean"] + sum(
            vector[(operation, stage)]["mean"] for stage in adjusted_stages
        )
        ratio_errors.append(
            abs(
                scalar_adjusted / vector_adjusted
                - scalar_adjusted_sum / vector_adjusted_sum
            )
        )
    return max(errors), max(ratio_errors)


def load_pairs(raw_directory, level):
    pairs = []
    for pair_index in range(1, 6):
        scalar_path = raw_directory / f"{level}-pair{pair_index}-scalar.txt"
        vector_path = raw_directory / f"{level}-pair{pair_index}-vector.txt"
        pairs.append((parse_profile(scalar_path), parse_profile(vector_path)))
    return pairs


def print_aggregate(all_pairs, levels):
    print("| level | operation | scalar full | vector full | full speedup | "
          "scalar adjusted | vector adjusted | adjusted speedup |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    for level in levels:
        pairs = all_pairs[level]
        for operation in OPERATIONS:
            scalar_full = median(
                [pair[0][(operation, "full")]["mean"] for pair in pairs]
            ) / 1e6
            vector_full = median(
                [pair[1][(operation, "full")]["mean"] for pair in pairs]
            ) / 1e6
            scalar_adjusted = median(
                [
                    pair[0][(operation, "adjusted_without_common_heavy")][
                        "mean"
                    ]
                    for pair in pairs
                ]
            ) / 1e6
            vector_adjusted = median(
                [
                    pair[1][(operation, "adjusted_without_common_heavy")][
                        "mean"
                    ]
                    for pair in pairs
                ]
            ) / 1e6
            print(
                f"| {level} | {OPERATION_DISPLAY[operation]} | {scalar_full:.3f} | "
                f"{vector_full:.3f} | "
                f"{format_speedup(paired_ratios(pairs, operation, 'full'))} | "
                f"{scalar_adjusted:.3f} | {vector_adjusted:.3f} | "
                f"{format_speedup(paired_ratios(pairs, operation, 'adjusted_without_common_heavy'))} |"
            )


def print_components(all_pairs, levels):
    for level in levels:
        print(f"\n##### Level {level[-1]} Components\n")
        print("| phase | category | scalar Mcycles | scalar share | "
              "vector Mcycles | vector share | paired speedup median [range] |")
        print("|---|---|---:|---:|---:|---:|---:|")
        pairs = all_pairs[level]
        for operation in OPERATIONS:
            first = True
            for category in (*STAGES, "covered_subtotal", "other_uninstrumented"):
                scalar_values = [
                    pair[0][(operation, category)]["mean"] for pair in pairs
                ]
                vector_values = [
                    pair[1][(operation, category)]["mean"] for pair in pairs
                ]
                if not any(scalar_values) and not any(vector_values):
                    continue
                scalar_cycles = median(scalar_values) / 1e6
                vector_cycles = median(vector_values) / 1e6
                scalar_share = median(
                    [pair[0][(operation, category)]["share"] for pair in pairs]
                )
                vector_share = median(
                    [pair[1][(operation, category)]["share"] for pair in pairs]
                )
                if category in NO_COMPONENT_SPEEDUP:
                    speedup = "N/A"
                else:
                    speedup = format_speedup(
                        paired_ratios(pairs, operation, category)
                    )
                phase = f"**{OPERATION_DISPLAY[operation]}**" if first else ""
                first = False
                print(
                    f"| {phase} | {DISPLAY[category]} | {scalar_cycles:.3f} | "
                    f"{scalar_share:.2f}% | {vector_cycles:.3f} | "
                    f"{vector_share:.2f}% | {speedup} |"
                )


def main():
    parser = argparse.ArgumentParser(
        description="Summarize five paired POKE component-profile runs."
    )
    parser.add_argument("raw_directory", type=Path)
    parser.add_argument(
        "--levels",
        nargs="+",
        choices=LEVELS,
        default=LEVELS,
        help="levels present in raw_directory (default: all levels)",
    )
    args = parser.parse_args()

    all_pairs = {
        level: load_pairs(args.raw_directory, level) for level in args.levels
    }
    max_cycle_error = 0.0
    max_ratio_error = 0.0
    for pairs in all_pairs.values():
        for pair in pairs:
            cycle_error, ratio_error = audit_pair(*pair)
            max_cycle_error = max(max_cycle_error, cycle_error)
            max_ratio_error = max(max_ratio_error, ratio_error)

    print(
        "printed-mean audit: "
        f"max reconstruction error={max_cycle_error:.6f} cycles, "
        f"max full/adjusted-ratio error={max_ratio_error:.3e}\n"
    )
    print_aggregate(all_pairs, args.levels)
    print_components(all_pairs, args.levels)


if __name__ == "__main__":
    main()
