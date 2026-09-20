#!/usr/bin/env python3
"""Generate reproducible p863 public bases for correctness testing, without Sage.

All bases (P,Q,P-Q) are replaced by ([k]P,[k]Q,[k](P-Q)), using the same
k coprime to p+1. Scalar multiplication commutes with every endomorphism;
thus the action matrices, annihilator ideal and distortion map remain valid.
The modulus, curve and torsion orders are unchanged. These are alternative
public bases for testing, not new security parameters or independent setups.

Example:
  python3 tests/validation/gen_validation_params.py --seed case-1 --output /tmp/params-1

Copy the output into src/precomp/ref/poke_lvl5 of a disposable source copy.
Build ref there, regenerate its KATs, then compare opt against those new KATs.
Never compare new bases against the repository's original frozen KATs.
"""

import argparse
import ast
import hashlib
import json
import math
import re
import shutil
from pathlib import Path


P863 = 2**256 * 3**324 * 5**36 * 547 - 1
BASIS = re.compile(r"const ec_basis_t (BASIS_\w+) = (.*?);")
ORDERS = {
    "BASIS_EVEN": 2**256,
    "BASIS_THREE": 3**324,
    "BASIS_C": 5**36,
    "BASIS_ODD_PLUS": (P863 + 1) // 2**256,
    "BASIS_ODD_MINUS": 1,
    "BASIS_COMMITMENT_PLUS": (P863 + 1) // 2**256,
    "BASIS_COMMITMENT_MINUS": 1,
    "BASIS_CHALLENGE": 2**256,
}


class Curve:
    """X-only arithmetic on y^2=x^3+x over Fp[i]/(i^2+1), p=3 mod 4."""

    def __init__(self, p):
        if p % 4 != 3:
            raise ValueError("the field requires p = 3 mod 4")
        self.p = p

    def add(self, a, b):
        return ((a[0] + b[0]) % self.p, (a[1] + b[1]) % self.p)

    def sub(self, a, b):
        return ((a[0] - b[0]) % self.p, (a[1] - b[1]) % self.p)

    def mul(self, a, b):
        return ((a[0]*b[0] - a[1]*b[1]) % self.p,
                (a[0]*b[1] + a[1]*b[0]) % self.p)

    def inv(self, a):
        norm = pow((a[0]*a[0] + a[1]*a[1]) % self.p, -1, self.p)
        return (a[0]*norm % self.p, -a[1]*norm % self.p)

    def power(self, a, n):
        r = (1, 0)
        while n:
            if n & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            n >>= 1
        return r

    def double(self, point):
        x, z = point
        xx, zz = self.mul(x, x), self.mul(z, z)
        d = self.sub(xx, zz)
        return (self.mul(d, d), self.mul((4, 0), self.mul(self.mul(x, z), self.add(xx, zz))))

    def diff_add(self, a, b, difference):
        u = self.mul(self.add(a[0], a[1]), self.sub(b[0], b[1]))
        v = self.mul(self.sub(a[0], a[1]), self.add(b[0], b[1]))
        s, d = self.add(u, v), self.sub(u, v)
        return (self.mul(difference[1], self.mul(s, s)),
                self.mul(difference[0], self.mul(d, d)))

    def multiply(self, x, scalar):
        if scalar < 0:
            raise ValueError("negative scalar")
        if scalar == 0 or x is None:
            return None
        if x == (0, 0):
            return x if scalar & 1 else None
        point = (x, (1, 0))
        lo, hi = point, self.double(point)
        for bit in bin(scalar)[3:]:
            summed = self.diff_add(lo, hi, point)
            if bit == "0":
                lo, hi = self.double(lo), summed
            else:
                lo, hi = summed, self.double(hi)
        if lo[1] == (0, 0):
            return None
        return self.mul(lo[0], self.inv(lo[1]))

    def check_order(self, x, order):
        if x is None:
            if order != 1:
                raise ValueError("unexpected point at infinity")
            return
        rhs = self.add(self.mul(self.mul(x, x), x), x)
        if rhs != (0, 0) and self.power(rhs, (self.p*self.p - 1)//2) != (1, 0):
            raise ValueError("point is not on E0 over Fp2")
        if self.multiply(x, order) is not None:
            raise ValueError("point is not killed by its declared order")
        for prime in (2, 3, 5, 547):
            if order % prime == 0 and self.multiply(x, order // prime) is None:
                raise ValueError("point does not have the full declared order")


def scalar_from_seed(seed, order):
    counter = 0
    while True:
        material = f"POKE validation bases v1:{seed}:{counter}".encode()
        scalar = int.from_bytes(hashlib.shake_256(material).digest(128), "little") % order
        if 1 < scalar < order - 1 and math.gcd(scalar, order) == 1:
            return scalar
        counter += 1


def decode_field(words):
    return tuple(sum(word << (64*i) for i, word in enumerate(part)) for part in words)


def encode_field(value, words):
    return [[(part >> (64*i)) & ((1 << 64) - 1) for i in range(words)] for part in value]


def literal(value):
    if isinstance(value, int):
        return hex(value)
    return "{" + ", ".join(literal(part) for part in value) + "}"


def generate(source, output, seed):
    source, output = source.resolve(), output.resolve()
    if source == output or source in output.parents or output in source.parents:
        raise ValueError("output must be separate from the source parameter directory")
    if output.exists():
        raise ValueError("output already exists; choose a fresh directory")
    params = dict(re.findall(r"^(\w+)\s*=\s*(\S+)",
                             (source / "poke_parameters.txt").read_text(), re.M))
    if int(params["p"], 0) != P863 or int(params["use_twist"]) != 0:
        raise ValueError("this validation generator supports untwisted p863 only")
    curve = Curve(P863)
    scalar = scalar_from_seed(seed, P863 + 1)
    inverse = pow(scalar, -1, P863 + 1)
    original = (source / "endomorphism_action.c").read_text()
    generated, originals = {}, {}

    def replace(match):
        name, text = match.groups()
        if name in generated:
            if text != originals[name]:
                raise ValueError("inconsistent field data between DIGIT_LEN branches")
            return generated[name]
        basis = ast.literal_eval(text.replace("{", "[").replace("}", "]"))
        if name not in ORDERS or len(basis) != 3:
            raise ValueError(f"unsupported basis: {name}")
        result = []
        for point in basis:
            x, z = map(decode_field, point)
            affine = None if z == (0, 0) else curve.mul(x, curve.inv(z))
            curve.check_order(affine, ORDERS[name])
            fresh = curve.multiply(affine, scalar)
            curve.check_order(fresh, ORDERS[name])
            if curve.multiply(fresh, inverse) != affine:
                raise ValueError("inverse scalar failed to recover the original point")
            if fresh is None:
                result.append(point)
            else:
                words = len(point[0][0])
                result.append([encode_field(fresh, words), encode_field((1, 0), words)])
        originals[name] = text
        generated[name] = f"const ec_basis_t {name} = {literal(result)};"
        return generated[name]

    updated = BASIS.sub(replace, original)
    if set(generated) != set(ORDERS) or updated == original:
        raise ValueError("incomplete or unchanged public bases")
    # Compute and validate everything before creating output files.
    shutil.copytree(source, output, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (output / "endomorphism_action.c").write_text(updated)
    manifest = {
        "method": "common unit scalar on all public torsion bases",
        "seed": seed,
        "scalar": hex(scalar),
        "modulus": hex(P863),
        "source_sha256": hashlib.sha256(original.encode()).hexdigest(),
        "generated_sha256": hashlib.sha256(updated.encode()).hexdigest(),
        "checks": ["curve membership", "exact point orders", "inverse scalar recovery"],
        "basis_orders": {name: str(order) for name, order in ORDERS.items()},
    }
    (output / "validation-params.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path,
                        default=Path(__file__).resolve().parents[2] / "src/precomp/ref/poke_lvl5")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", required=True)
    args = parser.parse_args()
    try:
        manifest = generate(args.source, args.output, args.seed)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
