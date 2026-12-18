#!/usr/bin/env python3
"""Check that the data panels inside the Fig 5 composition are the panels made from data/derived.

Run pipeline/fig/fig5_knockout_panels.m first. For each of the six knockouts in Fig 5B and 5D:
  BOLD FC   the 41x41 image (rendered by MATLAB at 800x800) and the colour bar must be
            pixel-identical to the images embedded in figures_src/knockout/knockout_figure_final.svg;
  spectrum  the three curves (optimized model, knockout min-max band, knockout mean) must equal the
            curves in the composition up to the placement in the layout (a scale and shift per axis);
            the remaining difference must be below 1e-5 of the panel size (SVG coordinate rounding).
Exit code 0 = all checks pass.
"""
import base64, io, os, re, sys
import numpy as np
from xml.etree import ElementTree as ET
from PIL import Image

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
COMP = os.path.join(ROOT, 'figures_src', 'knockout', 'knockout_figure_final.svg')
PAN = os.path.join(ROOT, 'results', 'knockout_panels')
SVG = '{http://www.w3.org/2000/svg}'
TOL = 1e-5
# panel -> ids in the composition: FC image, spectrum min-max band, spectrum mean
LAYOUT = {
    'SC':                ('image91687', 'path114',    'path115-5'),
    'delays':            ('image107490', 'path116-6',  'path117'),
    'grad_PYR':          ('image114539', 'path116-1',  'path117-5'),
    'local_PVsup_PVsup': ('image121063', 'path116-8',  'path117-9'),
    'FF_Esup':           ('image150108',  'path115-59', 'path116-0'),
    'TH_Esup':           ('image156402', 'path66',     'path67'),
}
REF_IDS = ['path113', 'path115-4', 'path115-4-6', 'path115-54', 'path115-7', 'path114-2']   # optimized-model curve, one per panel
COLORBAR_IDS = ['image114573', 'image121097', 'image150142', 'image91721', 'image107524', 'image156436']


def png(b64):
    return np.asarray(Image.open(io.BytesIO(base64.b64decode(re.sub(r'\s', '', b64)))).convert('RGB'))


def points(d):
    toks = re.findall(r'[MmLlHhVvZz]|-?\d*\.?\d+(?:e-?\d+)?', d)
    pts, cur, cmd, i = [], np.zeros(2), None, 0
    while i < len(toks):
        t = toks[i]
        if t.isalpha():
            cmd = t; i += 1; continue
        if cmd in 'Hh':
            cur = np.array([float(t), cur[1]]) if cmd == 'H' else cur + [float(t), 0]; i += 1
        elif cmd in 'Vv':
            cur = np.array([cur[0], float(t)]) if cmd == 'V' else cur + [0, float(t)]; i += 1
        else:
            p = np.array([float(toks[i]), float(toks[i + 1])]); i += 2
            cur = p if cmd in 'ML' else cur + p
            cmd = {'M': 'L', 'm': 'l'}.get(cmd, cmd)
        pts.append(cur.copy())
    return np.array(pts)


def placement_residual(a, b):
    """Largest deviation of b from the best per-axis scale+shift of a, relative to b's extent."""
    if a.shape != b.shape:
        return np.inf
    r = 0.0
    for k in range(2):
        A = np.c_[a[:, k], np.ones(len(a))]
        c, *_ = np.linalg.lstsq(A, b[:, k], rcond=None)
        r = max(r, np.abs(b[:, k] - A @ c).max() / np.ptp(b[:, k]))
    return r


comp = ET.parse(COMP).getroot()
images = {e.get('id'): png(e.get('{http://www.w3.org/1999/xlink}href').split(',', 1)[1]) for e in comp.iter(SVG + 'image')}
paths = {e.get('id'): e.get('d', '') for e in comp.iter(SVG + 'path')}

fail = 0
def report(ok, msg):
    global fail
    print(('OK    ' if ok else 'FAIL  ') + msg)
    fail += not ok

for name, (img_id, band_id, mean_id) in LAYOUT.items():
    fc = os.path.join(PAN, name + '_fc.svg')
    sp = os.path.join(PAN, name + '_spectrum.svg')
    if not (os.path.exists(fc) and os.path.exists(sp)):
        report(False, f'{name}: panels missing, run pipeline/fig/fig5_knockout_panels.m'); continue
    gen = [png(m) for m in re.findall(r'data:image/png;base64,([A-Za-z0-9+/=\s]+)', open(fc).read())]
    report(np.array_equal(gen[0], images[img_id]), f'{name}: BOLD FC image identical to {img_id}')
    report(all(np.array_equal(gen[1], images[c]) for c in COLORBAR_IDS), f'{name}: colour bar identical')
    curves = [points(e.get('d', '')) for e in ET.parse(sp).getroot().iter(SVG + 'path')]
    curves = [c for c in curves if len(c) >= 60]          # reference (77), band (154), mean (77)
    ref, band, mean = curves
    r = max(placement_residual(ref, points(paths[i])) for i in REF_IDS)
    report(r < TOL, f'{name}: optimized-model spectrum matches all six copies (max deviation {r:.1e})')
    r = placement_residual(band, points(paths[band_id]))
    report(r < TOL, f'{name}: min-max band matches {band_id} (deviation {r:.1e})')
    r = placement_residual(mean, points(paths[mean_id]))
    report(r < TOL, f'{name}: knockout mean spectrum matches {mean_id} (deviation {r:.1e})')

print('ALL PASS' if not fail else f'{fail} FAILED')
sys.exit(1 if fail else 0)
