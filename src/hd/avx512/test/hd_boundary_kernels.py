#!/usr/bin/env python3
"""Extract test-only boundaries without modifying the production arithmetic.

The prepared basis omits exactly the two initial packed doublings. Splitting
copies the Release chain suffix and output writeback verbatim, changing only
local identifiers. CMake reruns this whenever either production source changes.
"""
import argparse
from pathlib import Path
import re


def function(source, name):
    match = re.search(r'^' + re.escape(name) + r'\(', source, re.M)
    if match is None:
        raise ValueError(f'missing function {name}')
    end = source.index('\n}\n', match.start()) + 3
    return source[match.start():end]


def basis_kernel(source):
    original = function(source, 'changeofbasis_1x8x1x1w')
    body = original[original.index('{'):]
    body = body.replace('    fp8_t K4X, K4Z, K2X, K2Z;\n', '', 1)
    body, count = re.subn(r'    // K8 -> K4 -> K2[^\n]*\n'
                         r'    xDBL_4x1x2x1w\([^\n]*\n'
                         r'    xDBL_4x1x2x1w\([^\n]*\n', '', body)
    if count != 1:
        raise ValueError('basis doubling boundary changed')
    # Macros preserve the exact original body and avoid copying prepared vectors.
    return ('#define K4X (*X4)\n#define K4Z (*Z4)\n'
            '#define K2X (*X2)\n#define K2Z (*Z2)\n'
            'static void\nbasis_vector(vfp2_t out[THETA_MATRIX_COLUMNS],\n'
            '    const fp8_t *X4, const fp8_t *Z4, const fp8_t *X2, const fp8_t *Z2)\n'
            + body)


def release_body(text):
    # Only NDEBUG blocks occur in the extracted suffix. Reject unfamiliar guards.
    out, depth = [], 0
    for line in text.splitlines(keepends=True):
        if line.strip() == '#ifndef NDEBUG':
            depth += 1
        elif line.strip() == '#endif' and depth:
            depth -= 1
        elif not depth:
            if line.lstrip().startswith('#'):
                raise ValueError('unexpected conditional in splitting suffix')
            out.append(line)
    if depth:
        raise ValueError('unclosed NDEBUG block')
    return ''.join(out)


def split_kernel(source, writeback_source=None):
    names = ('theta_chain_select_splitting_matrix_2x51',
             'theta_chain_apply_splitting_slot_2x51',
             'theta_chain_high_half_to_1x4x2x1w')
    helpers = '\n'.join('static void\n' + function(source, n) for n in names)
    start = source.index('    const uint32_t splitting_selector =')
    end = source.index('    return 1;\n}', start)
    suffix = release_body(source[start:end])
    suffix = suffix.replace('handoff.slots', 'slots')
    suffix = re.sub(r'\bcurrent_null_work\b', '(*A)', suffix)
    suffix = re.sub(r'\bout_curve\b', '(&product_curve51)', suffix)
    suffix = re.sub(r'\bout\b', 'chain_out', suffix)
    run = source if writeback_source is None else writeback_source
    start = run.index('    const int point_ch[2][4]')
    end = run.index('    return 1;', start)
    writeback = run[start:end]
    result = (helpers + '\nstatic void\nsplit_vector(ec_point_51t out_curve[2],\n'
              '    ec_point_51t out_point1[6], ec_point_51t out_point2[6],\n'
              '    const theta_point_2x51_t *A, const theta_point_2x51_t slots[3])\n{\n'
              '    fp8_t product_curve51;\n    vfp2_t chain_out[3];\n'
              + suffix + writeback + '}\n')
    for n, replacement in zip(names, ('split_select', 'split_apply', 'split_high')):
        result = result.replace(n, replacement)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    basis = basis_kernel((args.backend / 'hdx/gluing_step.c').read_text())
    basis += '\n#undef K4X\n#undef K4Z\n#undef K2X\n#undef K2Z\n'
    (args.output / 'basis-vector.h').write_text(basis)
    chain = (args.backend / 'hdx/chain.c').read_text()
    writeback = chain if args.backend.name == 'r51p431' else (args.backend.parents[2] / 'poke/avx512' / args.backend.name / 'pokex/poke.c').read_text()
    (args.output / 'split-vector.h').write_text(split_kernel(chain, writeback))


if __name__ == '__main__':
    main()
