#!/usr/bin/env python3
"""Row-by-row comparison of the generated supplementary tables with the paper's LaTeX source.

Usage: python3 tests/compare_tables.py PATH/TO/02_Article_Supplementary_submit.tex
Compares results/tables/table_S1_parameters.tex and table_S2_areas.tex with the rows between
\\midrule and \\bottomrule of the tables labelled tab:free_parameters and tab:areas.
Whitespace around '&' and before '\\\\' is ignored. Exit 0 = identical.
"""
import os, re, sys

here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
tex = open(sys.argv[1], encoding='utf-8').read()

def norm(line):
    return re.sub(r'\s*&\s*', ' & ', re.sub(r'\s*\\\\\s*$', r' \\\\', line.strip()))

def paper_rows(label):
    end = tex.index(r'\label{' + label + '}')
    start = tex.rindex(r'\begin{table}', 0, end)
    body = tex[start:end]
    body = body[body.index(r'\midrule') + len(r'\midrule'):body.index(r'\bottomrule')]
    return [norm(l) for l in body.strip().splitlines() if l.strip()]

fail = 0
for label, fn in (('tab:free_parameters', 'table_S1_parameters.tex'), ('tab:areas', 'table_S2_areas.tex')):
    gen = [norm(l) for l in open(os.path.join(here, 'results', 'tables', fn), encoding='utf-8') if l.strip()]
    ref = paper_rows(label)
    bad = [(i + 1, r, g) for i, (r, g) in enumerate(zip(ref, gen)) if r != g]
    if len(ref) != len(gen):
        print(f'ROWS     {fn}: paper {len(ref)} generated {len(gen)}'); fail = 1
    for i, r, g in bad:
        print(f'DIFF     {fn} row {i}\n  paper:     {r}\n  generated: {g}'); fail = 1
    if len(ref) == len(gen) and not bad:
        print(f'OK       {fn} ({len(ref)} rows)')
sys.exit(fail)
