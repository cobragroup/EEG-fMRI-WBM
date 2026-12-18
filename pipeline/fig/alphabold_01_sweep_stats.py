#!/usr/bin/env python3
"""Alpha-BOLD coupling across the one-at-a-time sweep (fresh noise seed for every simulation).

Per setting (200 runs; settings with fewer than 20 stable runs are skipped): median local alpha-BOLD coupling of the
superior occipital gyrus (SOG) with a bootstrap 95% CI, 5th-95th percentile, one-sided Wilcoxon signed-rank test
against zero (and the same for the mean local coupling of the five areas with the most negative empirical local
coupling), Benjamini-Hochberg FDR over all analyzed settings, the unpaired one-sided Mann-Whitney U test against the
optimum, the Spearman correlation of the occipital alpha map with the empirical map, and the group-level fits
(rFC, rSpec, rRelA) of the same runs.

Input:  data/derived/alphabold/{grid,sweep}.mat, data/empirical
Output: results/numbers/sens_results_fresh.txt (one row per analyzed setting, read by the figures)
        results/numbers/sens_counts_fresh.txt  (runs in total and stable runs of every setting)
"""
import os, sys
import numpy as np
from scipy.io import loadmat
from scipy.stats import spearmanr, wilcoxon, false_discovery_control, mannwhitneyu

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

D = os.path.join(C.DERIVED_DIR, 'alphabold')
G = loadmat(os.path.join(D, 'grid.mat'))
names = [str(np.asarray(n).ravel()[0]).strip() for n in G['names'].ravel()]; pidx = G['param_idx'].ravel(); sidx = G['step_idx'].ravel(); val = G['value'].ravel(); w = G['winner'].ravel()
picks = C.AAL_PICKS
ra = loadmat(os.path.join(C.EMPIRICAL_DIR, 'EEG_AlphaPowRelBroad_mean.mat'))['EEG_AlphaPowRelBroad'][picks].mean(1)
alphaI = np.argsort(ra)[-5:]
Cemp = loadmat(os.path.join(C.EMPIRICAL_DIR, 'alphaBOLD_bp.mat'))['EmpCorr_EEGBOLD_bp'][np.ix_(picks, picks)]
emp_map = Cemp[alphaI, :].mean(0)
occI = np.argsort(np.diag(Cemp))[:5]   # 5 most anticorrelated areas in the empirical local alpha-BOLD map
empFC = loadmat(os.path.join(C.EMPIRICAL_DIR, 'BOLD_FC_mean.mat'))['BOLD_FC_mean'][np.ix_(picks, picks)]; iu = np.triu_indices(41, 1)
empSpec = loadmat(os.path.join(C.EMPIRICAL_DIR, 'empirical_targets.mat'))['spec_obs'].ravel()   # mean spectrum over the alpha areas, 77 bins

S = loadmat(os.path.join(D, 'sweep.mat'))
assert np.array_equal(S['alpha_idx'].ravel(), alphaI) and np.array_equal(S['occ_idx'].ravel(), occI)
ks = S['k'].ravel(); n_all = S['n_all'].ravel(); n_stable = S['n_stable'].ravel()
run_k = S['run_k'].ravel(); run_sog = S['run_sog'].ravel(); run_occ = S['run_occ_diag']

with open(os.path.join(C.NUMBERS_DIR, 'sens_counts_fresh.txt'), 'w') as f:   # every setting with data: all runs and stable runs
    f.write('k param step value n_all n_stable\n')
    for k, na, ns in zip(ks, n_all, n_stable):
        f.write(f"{k} {names[pidx[k] - 1] if k else 'winner'} {sidx[k]} {val[k]:.5g} {na} {ns}\n")
rng = np.random.default_rng(0)
stat = {}
for i, k in enumerate(ks):
    sel = run_k == k; n = int(sel.sum())
    if n < 20: continue
    sog = run_sog[sel]; occ = np.array([np.mean(r) for r in run_occ[sel]])
    diagm = S['diag_mean'][i]
    boot = np.array([np.median(sog[rng.integers(0, n, n)]) for _ in range(1000)]); p5, p95 = np.percentile(sog, [5, 95])
    p0 = wilcoxon(sog, alternative='less').pvalue if n >= 10 else np.nan
    p0o = wilcoxon(occ, alternative='less').pvalue if n >= 10 else np.nan
    sp = S['spec_mean'][i]
    stat[k] = dict(n=n, n_all=n_all[i], p0=p0, p0occ=p0o, sogv=sog, p5=p5, p95=p95, sog=np.median(sog), sog_lo=np.percentile(boot, 2.5), sog_hi=np.percentile(boot, 97.5),
                   occ=np.median(occ), minreg=diagm.min(), minreg_idx=int(diagm.argmin()),
                   maprs=spearmanr(S['ab_median_alpha'][i].mean(0), emp_map).statistic,
                   rFC=np.corrcoef(S['fc_mean_iu'][i], empFC[iu])[0, 1], rRelA=np.corrcoef(S['apow_mean'][i], ra)[0, 1],
                   rSpec=(np.corrcoef(sp, empSpec)[0, 1] if np.all(np.isfinite(sp)) else np.nan))
win = stat.get(0)
# unpaired vs optimum (fresh seeds, Mann-Whitney U, one-sided less) + FDR over all settings
for k, v in stat.items():
    if win is None or k == 0: v['pw'] = np.nan; continue
    v['pw'] = mannwhitneyu(v['sogv'], win['sogv'], alternative='less').pvalue
ks_all = [k for k in stat if k != 0 and np.isfinite(stat[k]['p0'])]
if ks_all:
    q = false_discovery_control([stat[k]['p0'] for k in ks_all]); qo = false_discovery_control([stat[k]['p0occ'] for k in ks_all])
    for k, qq, qqo in zip(ks_all, q, qo): stat[k]['q0'] = qq; stat[k]['q0occ'] = qqo
kw = [k for k in stat if k != 0 and np.isfinite(stat[k].get('pw', np.nan))]
if kw:
    qw = false_discovery_control([stat[k]['pw'] for k in kw])
    for k, qq in zip(kw, qw): stat[k]['qw'] = qq
for k in stat: stat[k].setdefault('q0', np.nan); stat[k].setdefault('q0occ', np.nan); stat[k].setdefault('qw', np.nan)
print(f"setups with data: {len(stat)}/{len(pidx)}" + (f"; winner: SOG {win['sog']:+.3f} [{win['sog_lo']:+.3f},{win['sog_hi']:+.3f}] occ {win['occ']:+.3f} map r_s {win['maprs']:+.3f} (n={win['n']})" if win else ""))
lines = ["param step value n/n_all SOG_median CI_lo CI_hi occ_mean minreg_mean minreg_idx map_rs rFC rSpec rRelA p_zero q_FDR p_zero_occ q_FDR_occ p_unpaired_vs_winner q_FDR_unpaired p5 p95"]
for p in range(1, len(names) + 1):
    kp = [k for k in stat if pidx[k] == p]; kp.sort(key=lambda k: sidx[k])
    for k in kp:
        s = stat[k]; lines.append(f"{names[p-1]} {sidx[k]} {val[k]:.5g} {s['n']}/{s['n_all']} {s['sog']:+.4f} {s['sog_lo']:+.4f} {s['sog_hi']:+.4f} {s['occ']:+.4f} {s['minreg']:+.4f} {s['minreg_idx']} {s['maprs']:+.3f} {s['rFC']:+.3f} {s['rSpec']:+.3f} {s['rRelA']:+.3f} {s['p0']:.4f} {s['q0']:.4f} {s['p0occ']:.4f} {s['q0occ']:.4f} {s['pw']:.4f} {s['qw']:.4f} {s['p5']:+.4f} {s['p95']:+.4f}")
open(os.path.join(C.NUMBERS_DIR, 'sens_results_fresh.txt'), 'w').write("\n".join(lines) + "\n")
print("results/numbers/sens_results_fresh.txt and sens_counts_fresh.txt written")
