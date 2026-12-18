#!/usr/bin/env python3
"""List every number in the manuscript prose with its line and context.

Usage: tests/extract_tex_numbers.py MAIN.tex [SUPP.tex ...] > tests/tex_numbers.tsv
Skips LaTeX commands and their arguments that are not prose (citations, labels, refs,
figure files, lengths, colors) and comment lines. Each row: file, line, number, context.
"""
import re, sys, os

SKIP_ARG = r'\\(?:cite[tp]?|citep|citet|ref|label|includegraphics|eqref|url|href|orcidlink|hspace|vspace|' \
           r'setlength|definecolor|color|textcolor|begin|end|bibliography\w*|input|include|newcommand|renewcommand)' \
           r'\*?(?:\[[^\]]*\])*\{[^}]*\}'
NUM = re.compile(r'(?<![A-Za-z_\\])[-−]?\d+(?:[.,]\d+)?(?:\s*[×x]\s*10\^\{?-?\d+\}?)?')

def numbers(path):
    for i, line in enumerate(open(path, encoding='utf-8'), 1):
        s = line.split('%')[0] if not line.lstrip().startswith('%') else ''
        s = re.sub(r'\\%', ' percent', line if '\\%' in line and not line.lstrip().startswith('%') else s)
        s = s.split('%')[0]
        s = re.sub(SKIP_ARG, ' ', s)
        s = re.sub(r'\\[A-Za-z]+', ' ', s)          # remaining command names
        for m in NUM.finditer(s):
            a, b = max(0, m.start() - 40), min(len(s), m.end() + 40)
            yield i, m.group(0), ' '.join(s[a:b].split())

if __name__ == '__main__':
    for p in sys.argv[1:]:
        for i, n, ctx in numbers(p):
            print(f'{os.path.basename(p)}\t{i}\t{n}\t{ctx}')
