"""Step 7 (optional) -- interactive 3D view of the final glass structure.

Writes <run>/analysis/box_viewer.html: a self-contained web page (three.js
from a CDN, so it needs internet access to display) that shows the last
production frame with network bonds, Qn speciation of the network formers
and bridging / non-bridging oxygen. Open it in any browser.
"""

import json
import os

import numpy as np

from .analysis import periodic_pairs, read_dump

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'templates', 'box_viewer.html')
DEFAULT_FORMERS = ('Si', 'Al', 'P', 'B')


def _cutoff(summary, a, b, fallback_factor=1.3, default=3.0):
    """Cutoff used in the analysis, else a multiple of the first g(r) peak."""
    cuts = summary.get('cutoffs_A', {})
    for key in (f'{a}-{b}', f'{b}-{a}'):
        if cuts.get(key):
            return float(cuts[key])
    peaks = summary.get('first_peak_A', {})
    for key in (f'{a}-{b}', f'{b}-{a}'):
        if peaks.get(key):
            return fallback_factor * float(peaks[key])
    return default


def _production_T(cfg):
    for stage in reversed(cfg['simulation']['stages']):
        if stage['type'] == 'production':
            return stage.get('T', '?')
    return '?'


def visualize_run(run_dir, cfg):
    with open(os.path.join(run_dir, 'meta.json')) as fh:
        meta = json.load(fh)
    with open(os.path.join(run_dir, 'analysis', 'summary.json')) as fh:
        summary = json.load(fh)
    els = meta['elements']
    formers = [f for f in cfg['analysis'].get('qn', {}).get('formers', DEFAULT_FORMERS) if f in els]
    if not formers:
        formers = [f for f in DEFAULT_FORMERS if f in els]
    mods = [e for e in els if e != 'O' and e not in formers]

    last = None
    for last in read_dump(os.path.join(run_dir, 'traj.lammpstrj')):
        pass
    step, lo, L, ids, typ, xyz = last
    E = np.array(els)[typ - 1]
    wrapped = np.mod(xyz - lo, L)

    cut = {e: _cutoff(summary, e, 'O') for e in formers + mods}
    ij, d, dist = periodic_pairs(xyz, lo, L, max(cut.values()) if cut else 2.0)
    n = len(E)
    f_of = {i: [] for i in range(n)}          # former -> its O neighbours
    nf = np.zeros(n, int)                      # O -> number of formers
    nm = np.zeros(n, int)                      # O -> number of modifiers
    cn = np.zeros(n, int)                      # modifier -> number of O
    bonds = []
    for (i, j), dv, r in zip(ij, d, dist):
        a, b = E[i], E[j]
        if 'O' not in (a, b) or a == b:
            continue
        o, x = (i, j) if a == 'O' else (j, i)
        if r >= cut[E[x]]:
            continue
        if E[x] in formers:
            f_of[x].append(o)
            nf[o] += 1
            bonds.append([int(i), int(j)] + [round(float(v), 3) for v in dv])
        else:
            nm[o] += 1
            cn[x] += 1

    atoms = []
    for k in range(n):
        e = E[k]
        if e in formers:
            info = {'q': int(sum(nf[o] >= 2 for o in f_of[k])), 'cn': len(f_of[k])}
        elif e == 'O':
            info = {'nf': int(nf[k]), 'nm': int(nm[k])}
        else:
            info = {'cn': int(cn[k])}
        atoms.append([str(e)] + [round(float(v), 3) for v in wrapped[k]] + [info])

    data = {
        'tag': meta['tag'], 'mol': meta['real_mol_percent'], 'L': [round(float(v), 3) for v in L],
        'elements': els, 'formers': formers, 'atoms': atoms, 'bonds': bonds,
        'cuts': {f'{e}-O': round(c, 2) for e, c in cut.items()},
        'density': summary['density_g_cm3'], 'cn': summary.get('CN_mean', {}),
        'qn': summary.get('Qn', {}), 'oSpec': summary.get('O_speciation'),
        'nFrames': summary['n_frames'], 'T': _production_T(cfg),
        'potential': cfg['_potential'].get('name', 'force field'), 'step': int(step),
    }
    with open(TEMPLATE, encoding='utf-8') as fh:
        page = fh.read()
    page = page.replace('__TITLE__', f"{meta['tag']} glass box")
    page = page.replace('__DATA__', json.dumps(data, separators=(',', ':')))
    head, body = page.split('<div class="wrap">', 1)
    html = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
            '<style>body{margin:0} [hidden]{display:none!important}</style>\n'
            + head + '</head>\n<body>\n<div class="wrap">' + body + '\n</body>\n</html>\n')
    out = os.path.join(run_dir, 'analysis', 'box_viewer.html')
    with open(out, 'w', encoding='utf-8') as fh:
        fh.write(html)
    return out
