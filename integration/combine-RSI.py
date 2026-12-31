#!/usr/bin/env python3
"""Combine the wwpMC integration results into sigma_R,fin (paper Tables 1 and 2).

    sigma_R,fin = sigma_RS + sigma_I,fin                        (nu nu~ -> W+ W- gamma)
    sigma_R,fin = sigma_RS + sigma_I,endp,fin + sigma_I,conv    (gamma e- -> W- nu gamma)

Reads <dir>/<process>_<part>/<subtraction>_<points>_integration.m written by the drivers
integration/integrate_<process>_<part>.m and prints the results (statistical errors added in
quadrature) in ab (nunuWW) and fb (PeWnu).

Usage:  python3 integration/combine-RSI.py [--points 10M|1M] [--full] [--dir reference-results]
"""
import argparse
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))

# process -> unit, conversion factor from pb, parts
PROCESSES = {'nunuWW': ('ab', 1e6, ['RS', 'I']), 'PeWnu': ('fb', 1e3, ['RS', 'I', 'KP'])}
SUBTRACTIONS = {'wBoson': 'W-boson dipoles', 'fermion': 'fermion dipoles (hep-ph/9904440)'}
PARTS = {'RS': 'sigma_RS', 'I': 'sigma_I,(endp,)fin', 'KP': 'sigma_I,conv'}
NUMBER = re.compile(r'-?[\d.]+(?:\*\^-?\d+)?')


def read_result(path):
    """Vegas result {{integral, error, probability}} written by Put[]."""
    with open(path) as f:
        values = [float(v.replace('*^', 'e')) for v in NUMBER.findall(f.read())]
    return values[0], values[1]


def fmt(x, dx, full):
    if full or dx == 0:
        return f'{x:+.6e} +- {dx:.1e}'
    digits = max(0, -int(math.floor(math.log10(dx))) + (1 if dx / 10**math.floor(math.log10(dx)) < 2 else 0))
    return f'{x:+.{digits}f}({math.ceil(dx * 10**digits):.0f})'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--points', default='10M', help='number of Vegas points of the runs (default: 10M)')
    ap.add_argument('--full', action='store_true', help='print full precision')
    ap.add_argument('--dir', default=os.path.join(HERE, 'output'),
                    help='directory with the <process>_<part> folders (default: integration/output; '
                         'reference-results-paper for the published numbers, '
                         'reference-results-repo for pre-computed numbers from this repo)')
    args = ap.parse_args()

    for process, (unit, factor, parts) in PROCESSES.items():
        results = {}
        for subtraction in SUBTRACTIONS:
            for part in parts:
                path = os.path.join(args.dir, f'{process}_{part}', f'{subtraction}_{args.points}_integration.m')
                if os.path.isfile(path):
                    results.setdefault(subtraction, {})[part] = read_result(path)
        if not results:
            continue
        print(f'===== {process}  [{unit}]  ({args.points} MC points)')
        for subtraction, res in results.items():
            print(f'--- {SUBTRACTIONS[subtraction]}')
            total, error2 = 0., 0.
            for part in parts:
                if part not in res:
                    print(f'  {PARTS[part]:<20} missing')
                    continue
                x, dx = res[part]
                total += x
                error2 += dx * dx
                print(f'  {PARTS[part]:<20} = {fmt(factor * x, factor * dx, args.full)}')
            print(f'  {"sigma_R,fin":<20} = {fmt(factor * total, factor * math.sqrt(error2), args.full)}')


if __name__ == '__main__':
    main()
