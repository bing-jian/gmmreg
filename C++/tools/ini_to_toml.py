#!/usr/bin/env python3
"""Convert a gmmreg INI config to TOML.

Reads the INI file with the same rules as the C++ reader (gmmreg/utils/config.cc):
'[SECTION]' headers, 'key = value' lines, '#' or ';' comment lines, values
trimmed, first occurrence of a key wins. Comments and key order are kept.

Values are converted so the TOML file reads back exactly like the INI file:
  - whitespace-separated numbers become a number or an array of numbers
    ('sigma = .3 .2' -> 'sigma = [0.3, 0.2]'); floats are written with
    Python's repr, which parses back to the same double;
  - anything else becomes a string ('model = ./x.txt' -> 'model = "./x.txt"');
  - empty values become "" (the C++ reader treats both as unset).

Usage:
    python3 ini_to_toml.py config.ini            # writes config.toml
    python3 ini_to_toml.py config.ini -o out.toml
    python3 ini_to_toml.py config.ini -o -       # print to stdout

Keys the C++ code doesn't know are converted with a warning, since strict
TOML validation will reject them.
"""

import argparse
import json
import os
import re
import sys

KNOWN_KEYS = {
    'FILES': {
        'model', 'scene', 'ctrl_pts', 'source', 'init_affine', 'init_tps',
        'init_params', 'init_grbf', 'transformed_model', 'transformed_source',
        'final_rigid', 'final_rigid_matrix', 'final_affine', 'final_tps',
        'final_params', 'final_grbf', 'elapsed_time_in_ms', 'output_json'},
    'GMMREG_OPT': {
        'normalize', 'level', 'sigma', 'max_function_evals', 'lambda',
        'fix_affine', 'beta', 'init_rigid'},
    'GMMREG_EM': {
        'normalize', 'sigma', 'lambda', 'beta', 'anneal', 'emtol', 'tol',
        'outliers', 'max_iter', 'max_em_iter'},
    'CORRESPONDENCE': {
        'num_of_thresholds', 'min_threshold', 'max_threshold',
        'matched_pairs'},
}

_INT = re.compile(r'[+-]?\d+$')
_BARE_KEY = re.compile(r'[A-Za-z0-9_-]+$')


def _number(token):
    """Returns the TOML spelling of a numeric token, or None."""
    if _INT.match(token):
        return str(int(token))
    try:
        value = float(token)
    except ValueError:
        return None
    if value != value or value in (float('inf'), float('-inf')):
        return None  # leave nan/inf as strings, as the INI had them
    return repr(value)


def convert_value(raw):
    tokens = raw.split()
    if not tokens:
        return '""'
    numbers = [_number(t) for t in tokens]
    if all(n is not None for n in numbers):
        return numbers[0] if len(numbers) == 1 else '[' + ', '.join(numbers) + ']'
    return json.dumps(raw)  # a valid TOML basic string


def _toml_key(key):
    return key if _BARE_KEY.match(key) else json.dumps(key)


def convert(lines, source='<input>'):
    out, warnings = [], []
    section, seen = None, set()
    for lineno, line in enumerate(lines, 1):
        text = line.strip()
        if not text:
            out.append('')
        elif text[0] in '#;':
            out.append('#' + text[1:])
        elif text.startswith('[') and text.endswith(']'):
            section = text[1:-1].strip()
            out.append('[' + section + ']')
            if section not in KNOWN_KEYS:
                warnings.append(f'{source}:{lineno}: unknown section [{section}]')
        elif '=' in text:
            key, raw = (s.strip() for s in text.split('=', 1))
            if not key:
                continue
            if section is None:
                warnings.append(f'{source}:{lineno}: key {key!r} before any section, dropped')
                continue
            if (section, key) in seen:
                warnings.append(f'{source}:{lineno}: duplicate key {key!r} in [{section}], '
                                'dropped (the first one wins)')
                continue
            seen.add((section, key))
            if section in KNOWN_KEYS and key not in KNOWN_KEYS[section]:
                warnings.append(f'{source}:{lineno}: unknown key {key!r} in [{section}]')
            out.append(f'{_toml_key(key)} = {convert_value(raw)}')
        else:
            warnings.append(f'{source}:{lineno}: not a section or key = value line, dropped')
    return '\n'.join(out).rstrip('\n') + '\n', warnings


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('ini', help='input INI config')
    parser.add_argument('-o', '--output',
                        help="output path (default: input with .toml; '-' for stdout)")
    args = parser.parse_args()

    with open(args.ini) as f:
        toml_text, warnings = convert(f.read().splitlines(), args.ini)
    for w in warnings:
        print('warning: ' + w, file=sys.stderr)

    output = args.output or os.path.splitext(args.ini)[0] + '.toml'
    if output == '-':
        sys.stdout.write(toml_text)
    else:
        with open(output, 'w') as f:
            f.write(toml_text)
        print(f'wrote {output}', file=sys.stderr)


if __name__ == '__main__':
    main()
