#!/usr/bin/env python3
"""Check every result number quoted in the paper against the outputs of pipeline/fig.

Usage: python3 tests/check_numbers.py PAPER_DIR
       (PAPER_DIR holds 01_Article_MainText_submit.tex and 02_Article_Supplementary_submit.tex)

Each check names a number in the LaTeX source (a regular expression with one group, matched on the
whole file), the output file and regular expression it comes from, and how the paper rounds it.
The check passes when the rounded output equals the number as written in the paper. Run run_all.sh
(or the scripts in pipeline/fig) first, so that results/numbers and results/tables exist.

Numbers that are not results (model constants, parameter bounds, filter bands, dataset description,
grant numbers) are not checked here; Table 1 and Tables S1-S2 are compared in full by
tests/compare_tables.py and by the Table 1 check at the end of this file.
"""
import os, re, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
NUM = os.path.join(ROOT, 'results', 'numbers')
TAB = os.path.join(ROOT, 'results', 'tables')
MAIN, SUPP = '01_Article_MainText_submit.tex', '02_Article_Supplementary_submit.tex'

AB = 'alphabold_stats.txt'
APN = 'alphabold_paper_numbers.txt'
SRF = 'sens_results_fresh.txt'
SUR = 'surrogates.txt'
SEN = 'sensitivity.txt'
INS = 'insights_numbers.txt'
KO = 'knockout.txt'
MOD = 'model.txt'
FOL = 'data/derived/ga_followup/generation_001_fitness.csv'

# (description, tex file, tex regex with one group, source file, source regex with one group, format)
# format: a format spec for float values ('.2f', '.3f', ...) or 'int'
F = r'(-?\d+(?:\.\d+)?)'
CHECKS = [
    # Abstract, Results (fit of the optimized model): 200 runs with the measured T1w/T2w map
    ('abstract R_BOLD', MAIN, r'connectivity \(\$R_\\text\{BOLD\} = ' + F, SUR, r'R_BOLD ' + F, '.2f'),
    ('abstract R_EEG', MAIN, r'spectra \(\$R_\\text\{EEG\} = ' + F, SUR, r'R_EEG ' + F, '.2f'),
    ('abstract R_RelAlpha', MAIN, r'distribution \(\$R_\\text\{RelAlpha\} = ' + F, SUR, r'R_RelAlpha ' + F, '.2f'),
    ('Results R_BOLD', MAIN, r'empirical matrix \(\$R_\\text\{BOLD\} = ' + F, SUR, r'R_BOLD ' + F, '.2f'),
    ('Results R_EEG', MAIN, r'middle; \$R_\\text\{EEG\} = ' + F, SUR, r'R_EEG ' + F, '.2f'),
    ('Results R_RelAlpha', MAIN, r'observations \(\$R_\\text\{RelAlpha\} = ' + F, SUR, r'R_RelAlpha ' + F, '.2f'),

    # Sensitivity analysis
    ('parameters with sensitivity > 0.01', MAIN, r'Of the 27 free parame.*?\), (\d+) showed', SEN, r': (\d+) of 27', 'int'),
    ('abstract number of parameters', MAIN, r'we jointly optimized (\d+) parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Introduction number of parameters', MAIN, r'We optimized (\d+) model parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Results number of parameters', MAIN, r'explored (\d+) free parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Methods number of parameters', MAIN, r'The model contains (\d+) free parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Methods sensitivity number of parameters', MAIN, r'by varying each of the (\d+) parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('GA sentence number of parameters', MAIN, r'among the (\d+) model parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Fig S2 caption number of parameters', SUPP, r'For each of the (\d+) parameters', SEN, r'^sweep: (\d+) parameters', 'int'),
    ('Fig 2 caption, parameters > 0.01', MAIN, r'log scale\) for the (\d+) parameters', SEN, r': (\d+) of 27', 'int'),

    # Alpha-BOLD, superior occipital gyrus (Fig 4, Results, Discussion)
    ('Fig 4 caption empirical median', MAIN, r'empirical data \(\$' + F + r'\$\), the dott', AB, r'empirical band-passed\s+n= 72 median ' + F, '.3f'),
    ('Fig 4 caption simulated median', MAIN, r'optimized parameters \(median \$' + F, AB, r'simulated optimum, fresh seeds\s+n=200 median ' + F, '.3f'),
    ('Results r_emp', MAIN, r'r_\\text\{emp\} = ' + F, AB, r'empirical band-passed\s+n= 72 median ' + F, '.3f'),
    ('Results p empirical vs zero', MAIN, r'72 subjects, \$p = ' + F, AB, r'empirical band-passed.*p\(one-sided<0\) ' + F, '.4f'),
    ('Results r_sim', MAIN, r'r_\\text\{sim\} = ' + F, AB, r'simulated optimum, fresh seeds\s+n=200 median ' + F, '.3f'),
    ('Results Mann-Whitney p', MAIN, r'Mann-Whitney U test, \$p = ' + F, AB, r'Mann-Whitney U two-sided.*? p ' + F + ';', '.3f'),
    ('Results p simulated vs zero', MAIN, r'signed-rank test, \$p = ' + F + r'\$\)\. The spat', AB, r'simulated optimum, fresh seeds.*p\(one-sided<0\) ' + F, '.3f'),
    ('Results map r_s', MAIN, r'autocorrelation structure \(\$r_\\text\{s\} = ' + F, AB, r'median over subjects\s+vs fresh optimum map: r_s \+?' + F, '.2f'),
    ('Results map p', MAIN, r'autocorrelation structure \(\$r_\\text\{s\} = [\d.]+\$, \$p = ' + F, AB, r'median over subjects.*p_BrainSMASH ' + F, '.2f'),
    ('Discussion empirical median', MAIN, r'around a median of \$' + F, AB, r'empirical band-passed\s+n= 72 median ' + F, '.3f'),
    ('Discussion simulated median', MAIN, r'in the subjects and \$' + F, AB, r'simulated optimum, fresh seeds\s+n=200 median ' + F, '.3f'),

    # Alpha-BOLD sweep (Results, Fig 4 caption, Fig S2 caption)
    ('g^PV_ch significant settings', MAIN, r'significant at all (\d+) settings', APN, r'gCHLocPV\s+(\d+) steps', 'int'),
    ('g^PV_ch lowest significant value', MAIN, r'settings from ' + F + r' to the uppe', APN, r'gCHLocPV\s+\d+ steps, values ' + F, '.2f'),
    ('g^PV_ch highest significant value', MAIN, r'to the upper bound of (\d+)', APN, r'gCHLocPV\s+\d+ steps, values [\d.]+\.\.' + F, 'int'),
    ('w^SI_FF significant settings', MAIN, r'significant at (\d+) of the 12', APN, r'FFSI\s+(\d+) steps', 'int'),
    ('w^SI_FF highest significant value', MAIN, r'12 settings from 0 to ' + F, APN, r'FFSI\s+\d+ steps, values [\d.]+\.\.' + F, '.3f'),
    ('g^PV_ch median range low', MAIN, r'ranged from \$' + F + r'\$ to \$-?[\d.]+\$ for \$g', APN, r'gCHLocPV\s+\d+ steps.*median ' + F, '.3f'),
    ('g^PV_ch median range high', MAIN, r'ranged from \$-?[\d.]+\$ to \$' + F + r'\$ for \$g', APN, r'gCHLocPV\s+\d+ steps.*median -?[\d.]+\.\.' + F, '.3f'),
    ('w^SI_FF median range low', MAIN, r'and from \$' + F + r'\$ to \$-?[\d.]+\$ for \$w', APN, r'FFSI\s+\d+ steps.*median ' + F, '.3f'),
    ('w^SI_FF median range high', MAIN, r'and from \$-?[\d.]+\$ to \$' + F + r'\$ for \$w', APN, r'FFSI\s+\d+ steps.*median -?[\d.]+\.\.' + F, '.3f'),
    ('other parameters median low (g_loc)', MAIN, r'median coupling between \$' + F, APN, r'gLoc\s+\d+ steps.*median ' + F, '.3f'),
    ('other parameters median high (g_net)', MAIN, r'median coupling between \$-?[\d.]+\$ and \$' + F, APN, r'gNet\s+\d+ steps.*median -?[\d.]+\.\.' + F, '.3f'),
    ('most anticorrelated g^PV_ch (Results)', MAIN, r'settings, \$g\^\\text\{PV\}_\\text\{ch\} = ' + F + r'\$ and', APN, r'gCHLocPV: most anticorrelated step \d+ value ' + F, '.2f'),
    ('most anticorrelated w^SI_FF (Results)', MAIN, r'\$ and \$w\^\\text\{SI\}_\\text\{FF\} = ' + F + r'\$ \(Figure', APN, r'FFSI: most anticorrelated step \d+ value ' + F, '.3f'),
    ('Fig 4 caption g^PV_ch setting', MAIN, r'\$g\^\\text\{PV\}_\\text\{ch\} = ' + F + r'\$ \(median', APN, r'gCHLocPV: most anticorrelated step \d+ value ' + F, '.2f'),
    ('Fig 4 caption g^PV_ch median', MAIN, r'= 13\.10\$ \(median \$' + F, APN, r'gCHLocPV: most anticorrelated.*median ' + F, '.3f'),
    ('Fig 4 caption w^SI_FF setting', MAIN, r'\$w\^\\text\{SI\}_\\text\{FF\} = ' + F + r'\$ \(median', APN, r'FFSI: most anticorrelated step \d+ value ' + F, '.3f'),
    ('Fig 4 caption w^SI_FF median', MAIN, r'= 0\.310\$ \(median \$' + F, APN, r'FFSI: most anticorrelated.*median ' + F, '.3f'),
    ('R_BOLD at g^PV_ch = 13.10', MAIN, r'fell from 0\.63 to ' + F, SRF, r'^gCHLocPV\s+20\s+\S+\s+\S+\s+(?:\S+\s+){7}\+?' + F, '.2f'),
    ('R_BOLD at w^SI_FF = 0.310', MAIN, r'fell from 0\.63 to [\d.]+ and ' + F, SRF, r'^FFSI\s+10\s+\S+\s+\S+\s+(?:\S+\s+){7}\+?' + F, '.2f'),
    ('R_EEG at g^PV_ch = 13.10', MAIN, r'from 0\.92 to ' + F, SRF, r'^gCHLocPV\s+20\s+\S+\s+\S+\s+(?:\S+\s+){8}\+?' + F, '.2f'),
    ('R_EEG at w^SI_FF = 0.310', MAIN, r'from 0\.92 to [\d.]+ and ' + F, SRF, r'^FFSI\s+10\s+\S+\s+\S+\s+(?:\S+\s+){8}\+?' + F, '.2f'),
    ('R_RelAlpha at g^PV_ch = 13.10', MAIN, r'from 0\.72 to ' + F, SRF, r'^gCHLocPV\s+20\s+\S+\s+\S+\s+(?:\S+\s+){9}\+?' + F, '.2f'),
    ('R_RelAlpha at w^SI_FF = 0.310', MAIN, r'from 0\.72 to [\d.]+ and ' + F, SRF, r'^FFSI\s+10\s+\S+\s+\S+\s+(?:\S+\s+){9}\+?' + F, '.2f'),
    ('Fig S2 caption analyzed settings', SUPP, r'across the (\d+) analyzed', APN, r'analyzed \(rows\) (\d+)', 'int'),
    ('Fig S2 caption diverged settings', SUPP, r'The (\d+) settings at', APN, r'diverged in every simulation (\d+)', 'int'),
    ('Fig S2 caption empirical median', SUPP, r'in the same area \(\$' + F, AB, r'empirical band-passed\s+n= 72 median ' + F, '.3f'),

    # T1w/T2w surrogates (Results; Table 1 is compared in full below)
    ('SST stable maps', MAIN, r'stable for (\d+) of 200 maps for SST', SUR, r'local SST output\s+200\s+(\d+)', 'int'),
    ('PV stable maps', MAIN, r'and (\d+) of 200 for PV', SUR, r'local PV output\s+200\s+(\d+)', 'int'),
    ('p SST', MAIN, r'measured map \(\$p = ' + F + r'\$ for SST', SUR, r'local SST output(?:\s+\S+){3}\s+\|\s+\S+\s+' + F, '.3f'),
    ('p PV', MAIN, r'\$p = ' + F + r'\$ for PV', SUR, r'local PV output(?:\s+\S+){3}\s+\|\s+\S+\s+' + F, '.3f'),
    ('p SST EEG', MAIN, r'EEG spectrum \(\$p = ' + F, SUR, r'local SST output(?:\s+\S+){3}(?:\s+\|\s+\S+\s+\S+){1}\s+\|\s+\S+\s+' + F, '.3f'),
    ('p all uses BOLD', MAIN, r'functional connectivity \(\$p = ' + F, SUR, r'all uses at once(?:\s+\S+){3}\s+\|\s+\S+\s+' + F, '.3f'),
    ('Table 1 caption R_BOLD', MAIN, r'measured map gives \$R_\\text\{BOLD\} = ' + F, SUR, r'R_BOLD ' + F, '.2f'),
    ('Table 1 caption R_EEG', MAIN, r'measured map gives .*?R_\\text\{EEG\} = ' + F, SUR, r'R_EEG ' + F, '.2f'),
    ('Table 1 caption R_RelAlpha', MAIN, r'measured map gives .*?R_\\text\{RelAlpha\} = ' + F, SUR, r'R_RelAlpha ' + F, '.2f'),

    # Model insights (Results, Discussion, Fig S5 caption)
    ('delta band r_s', MAIN, r'T1w/T2w \(\$r_\\text\{s\} = ' + F + r'\$, \$q', INS, r'delta\s+r_s ' + F, '.2f'),
    ('beta band r_s', MAIN, r'beta: \$r_\\text\{s\} = ' + F, INS, r'beta\s+r_s \+?' + F, '.2f'),
    ('gamma band r_s', MAIN, r'gamma: \$r_\\text\{s\} = ' + F, INS, r'gamma\s+r_s \+?' + F, '.2f'),
    ('alpha band r_s', MAIN, r'did not survive correction \(\$r_\\text\{s\} = ' + F, INS, r'alpha\s+r_s \+?' + F, '.2f'),
    ('alpha band q', MAIN, r'did not survive correction \(\$r_\\text\{s\} = [\d.]+\$, \$q = ' + F, INS, r'alpha\s+r_s.*?q ' + F, '.2f'),
    ('PV/SST ratio r_s (Results)', MAIN, r'hierarchy closely \(\$r_\\text\{s\} = ' + F, INS, r'^r_s ' + F, '.2f'),
    ('PV/SST ratio r_s (Discussion)', MAIN, r'ratios and T1w/T2w \(\$r_\\text\{s\} = ' + F, INS, r'^r_s ' + F, '.2f'),
    ('PV/SST ratio r_s (Fig S5)', SUPP, r'correlated with T1w/T2w \(\$r_\\text\{s\} = ' + F, INS, r'^r_s ' + F, '.2f'),
    ('Discussion delta r_s', MAIN, r'hierarchy \(\$r_\\text\{s\} = ' + F + r'\$, \$0', INS, r'delta\s+r_s ' + F, '.2f'),
    ('Discussion beta r_s', MAIN, r'hierarchy \(\$r_\\text\{s\} = -?[\d.]+\$, \$' + F, INS, r'beta\s+r_s \+?' + F, '.2f'),
    ('Discussion gamma r_s', MAIN, r'\$ and \$' + F + r'\$\), is most', INS, r'gamma\s+r_s \+?' + F, '.2f'),

    # Methods (model, optimization, sensitivity, knockout), from model.txt, knockout.txt and the scripts
    ('PYR self-excitation zeroed areas', MAIN, r'PYR self-excitation in (\d+), PV output', MOD, r'PYR self-excitation (\d+) of', 'int'),
    ('PV output zeroed areas', MAIN, r'PV output in (\d+) and SST', MOD, r'^PV output (\d+) of', 'int'),
    ('SST output zeroed areas', MAIN, r'SST output in (\d+) of the 41', MOD, r'^SST output (\d+) of', 'int'),
    ('settings in the relative sensitivity', MAIN, r'across the (\d+) settings of that parameter above', MOD, r'entering the variance (\d+)', 'int'),
    ('GA maximum generations', MAIN, r'maximum of (\d+) generations, running in parallel', 'pipeline/sim/ga/run_ga.m', r'nGen = (\d+);', 'int'),
    ('follow-up GA maximum generations', MAIN, r'second genetic algorithm with population size 200 and a maximum of (\d+) generations', 'pipeline/sim/ga_followup/run_ga_followup.m', r'nGen = (\d+);', 'int'),
    ('follow-up GA combined fit at the optimum', MAIN, r'\(' + F + r' at the optimized parameter set\)', FOL, r'^1,' + F + ',', '.2f'),
    ('knockout baseline R_EEG', MAIN, r'against ' + F + r', [\d.]+ and [\d.]+ for the optimized model', MOD, r'R_EEG ' + F, '.2f'),
    ('knockout baseline R_BOLD', MAIN, r'against [\d.]+, ' + F + r' and [\d.]+ for the optimized model', MOD, r'R_BOLD ' + F, '.2f'),
    ('knockout baseline R_RelAlpha', MAIN, r'against [\d.]+, [\d.]+ and ' + F + r' for the optimized model', MOD, r'R_RelAlpha ' + F, '.2f'),
]
for _grp, _tex, _src in (('sensitive', r'lowered the fits \(', r'^sensitive \(shown, n=\d+\): '), ('nonessential', r'as nonessential \(', r'^other \(n=\d+\): ')):
    for _k, (_t, _s) in enumerate((('EEG', 'EEG'), ('BOLD', 'BOLD'), ('RelAlpha', 'rel. alpha'))):
        _pre_t = _tex + r'(?:\$R_\\text\{\w+\}\$ [\d.]+-[\d.]+(?:, | and ))' + '{' + str(_k) + '}' + r'\$R_\\text\{' + _t + r'\}\$ '
        _pre_s = _src + r'(?:\S+(?: alpha)? [\d.]+-[\d.]+\s+)' + '{' + str(_k) + '}' + re.escape(_s) + ' '
        CHECKS.append((f'knockout {_grp} {_t} low', MAIN, _pre_t + F + '-', KO, _pre_s + F + '-', '.2f'))
        CHECKS.append((f'knockout {_grp} {_t} high', MAIN, _pre_t + r'[\d.]+-' + F, KO, _pre_s + r'[\d.]+-' + F, '.2f'))

# numbers written as words
WORDS = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7, 'eight': 8, 'nine': 9, 'ten': 10}
WORD_CHECKS = [
    ('critical local connections', MAIN, r'(\w+) local microcircuit connections were critical', KO, r'== local connections.*?\ncritical: (\d+)'),
    ('critical feedforward connections', MAIN, r'(\w+) network-level feedforward connections were also critical', KO, r'== feedforward input.*?\ncritical: (\d+)'),
    ('parameters with significant settings', MAIN, r'settings of (\w+) parameters', APN, r'parameters with any setting q<0.05: (\d+)'),
]

# p < 0.001 statements: the surrogate p must be below the bound
BOUNDS = [
    ('PV/SST ratio p (Results)', MAIN, r'across the 41 areas, \$p < ' + F, INS, r'^r_s [\d.]+\s+p_surr ' + F),
    ('PV/SST ratio p (Fig S5)', SUPP, r'across the 41 areas, \$p < ' + F, INS, r'^r_s [\d.]+\s+p_surr ' + F),
]


def fmt(v, spec):
    if spec == 'int':
        return str(int(round(float(v))))
    s = format(float(v), spec)
    return '0' + s[2:] if s.startswith('-0') and float(s) == 0 else s


def main(paper_dir):
    tex = {f: open(os.path.join(paper_dir, f), encoding='utf-8').read() for f in (MAIN, SUPP)}
    src_cache = {}
    def src(name):
        if name not in src_cache:
            p = os.path.join(ROOT, name) if '/' in name else os.path.join(NUM, name)
            src_cache[name] = open(p).read() if os.path.exists(p) else None
        return src_cache[name]

    n_ok = n_fail = 0
    for desc, tf, tre, sf, sre, spec in CHECKS:
        m = re.search(tre, tex[tf], re.S)
        s = src(sf)
        if not m:
            print(f'NOTFOUND {desc}: pattern not in {tf}'); n_fail += 1; continue
        if s is None:
            print(f'MISSING  {desc}: {sf} not generated'); n_fail += 1; continue
        ms = re.search(sre, s, re.M)
        if not ms:
            print(f'NOSOURCE {desc}: pattern not in {sf}'); n_fail += 1; continue
        paper, ours = m.group(1), fmt(ms.group(1), spec)
        if paper.lstrip('+') == ours.lstrip('+'):
            print(f'OK       {desc}: {paper}'); n_ok += 1
        else:
            print(f'MISMATCH {desc}: paper {paper}, outputs {ms.group(1)} -> {ours}  ({sf})'); n_fail += 1

    for desc, tf, tre, sf, sre in BOUNDS:
        m, s = re.search(tre, tex[tf], re.S), src(sf)
        ms = re.search(sre, s or '', re.M)
        if m and ms and float(ms.group(1)) < float(m.group(1)):
            print(f'OK       {desc}: {ms.group(1)} < {m.group(1)}'); n_ok += 1
        else:
            print(f'MISMATCH {desc}'); n_fail += 1

    for desc, tf, tre, sf, sre in WORD_CHECKS:
        m, s = re.search(tre, tex[tf], re.S), src(sf)
        ms = re.search(sre, s or '', re.S)
        if m and ms and WORDS.get(m.group(1).lower()) == int(ms.group(1)):
            print(f'OK       {desc}: {m.group(1)}'); n_ok += 1
        else:
            print(f'MISMATCH {desc}: paper {m.group(1) if m else "?"}, outputs {ms.group(1) if ms else "?"}'); n_fail += 1

    # Table 1: the generated LaTeX table must appear verbatim in the main text
    t1 = os.path.join(TAB, 'table1_surrogates.tex')
    if os.path.exists(t1):
        gen = open(t1).read().strip()
        body = [l.strip() for l in gen.splitlines() if '&' in l]
        missing = [l for l in body if l not in tex[MAIN]]
        if body and not missing:
            print(f'OK       Table 1: all {len(body)} rows verbatim in the main text'); n_ok += 1
        else:
            print(f'MISMATCH Table 1: {len(missing)} of {len(body)} rows differ'); n_fail += 1
            for l in missing: print('         ', l)
    else:
        print('MISSING  Table 1: results/tables/table1_surrogates.tex'); n_fail += 1

    print(f'\n{n_ok} passed, {n_fail} failed')
    return 1 if n_fail else 0


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
