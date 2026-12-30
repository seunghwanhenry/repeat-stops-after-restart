# -*- coding: utf-8 -*-
"""Figure 3: stop rate after a restart in the five packaging machines, relative to the background.
Data: fig3_profile.csv and numbers_packaging.json from ../results. Nothing is typed in by hand except axis limits, label places and FALLBACK (used only while the json file is missing)."""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from style import *
FOLDERS = [os.path.join(HERE, '..', 'results')]
def src(n):
    """Path of a data file: final version first, early version else, None if there is neither."""
    p = next((os.path.normpath(os.path.join(d, n)) for d in FOLDERS if os.path.exists(os.path.join(d, n))), None); print('source of %s: %s' % (n, p)); return p
def number(key, J):
    """(value, lo, hi) of a key of numbers_packaging.json, at any depth; None if it is not there."""
    if not isinstance(J, dict): return None
    v = J.get(key)
    if isinstance(v, dict) and 'value' in v: ci = v.get('ci95') or (v.get('lo'), v.get('hi')); return (v['value'], ci[0], ci[1])
    return next((r for r in (number(key, x) for x in J.values() if isinstance(x, dict)) if r), None)
FALLBACK = {'window_s': dict(s_1=22.5, s_2=55.0, s_3=22.5, s_4=37.5, s_5=27.5),
    'ratio_10_30.same': dict(s_1=(5.33, 4.82, 5.83), s_2=(5.94, 5.30, 6.70), s_3=(3.29, 2.58, 4.25), s_4=(3.92, 3.35, 4.53), s_5=(3.38, 2.97, 3.90)),
    'ratio_10_30.other': dict(s_1=(1.10, .90, 1.32), s_2=(1.32, 1.12, 1.55), s_3=(.80, .49, 1.15), s_4=(2.96, 2.52, 3.49), s_5=(2.06, 1.69, 2.45))}
p = src('numbers_packaging.json'); NUM = json.load(open(p)) if p else {}
def get(kind, u):
    r = number('%s.%s' % (kind, u), NUM)
    if r is None: r = FALLBACK[kind][u]; r = r if isinstance(r, tuple) else (r, None, None); print('  early value used for %s.%s: %s' % (kind, u, r[0]))
    return r
def keys(J, out):
    for k, v in J.items():
        if isinstance(v, dict): (out.append((k, v['value'])) if 'value' in v else keys(v, out))
    return out
if NUM: print('for the captions:', [t for t in keys(NUM, []) if t[0].startswith('runs.') or 'day' in t[0].lower()])
prof = list(csv.DictReader(open(src('fig3_profile.csv')))); UNITS = sorted({r['unit'] for r in prof})

LAB, X0, XR, GAP = 1.7, 12.6, 175.2, 5.5                          # left edge of the panel labels, frame edges, gap between frames
WP = (XR-X0-2*GAP)/3; HP = 45.0; ROWS = (6.4, 65.6); H = 118.6
f = Fig(DOUBLE, H, 'Figure 3')
XT, YT = [0, 20, 40, 60, 80, 100, 120], [.05, .1, .2, .5, 1, 2, 5, 10, 20, 50]; YLIM = (.05, 70)
YN = (50*20)**.5, (20*10)**.5                                      # heights of notes and legend rows: midway between grid lines

SNAP = .5/U      # mm. draw.io moves every mark whose stroke rounds to 1 unit by half a unit (0.127 mm) right and down, but not the 1.25-pt lines (2 units); these are moved here by the same amount, so that they lie on their bands and on the axis

def series(ax, role, rows, val, lo, hi):
    """Band and line at the bin centres. A log axis has no place for 0: such bins are left out here and returned."""
    x = [(float(r['bin_left_s'])+float(r['bin_right_s']))/2 for r in rows]; v, l, h = ([float(r[k]) for r in rows] for k in (val, lo, hi)); keep = [i for i in range(len(x)) if v[i] > 0]
    cut = [x[i] for i in keep if l[i] < ax.yl[0] or h[i] > ax.yl[1] or not ax.yl[0] <= v[i] <= ax.yl[1]]
    if cut: print('  %s: drawn cut at the axis limit at %s s' % (role, cut))
    if keep != list(range(keep[0], keep[-1]+1)): print('  CHECK: zero ratio inside the %s curve, the line runs across it' % role)
    ax.ci(role, [x[i] for i in keep], [l[i] for i in keep], [h[i] for i in keep], edge=True)
    ax2 = QAxes(ax.f, ax.x+SNAP, ax.y+SNAP, ax.w, ax.h, ax.xl, ax.yl, ylog=True)
    return (lambda: ax2.line(role, [x[i] for i in keep], [v[i] for i in keep])), [x[i] for i in range(len(x)) if v[i] <= 0]

for i, u in enumerate(UNITS):
    L = 'abcde'[i]; f.layer('panel '+L); c, r = i % 3, i // 3; x = X0+c*(WP+GAP); rows = [q for q in prof if q['unit'] == u]
    a = QAxes(f, x, ROWS[r], WP, HP, (0, 120), YLIM, ylog=True); a.grid([v for v in YT if v not in (1, 2)])
    d1, z1 = series(a, 'other', rows, 'ratio_other', 'other_lo', 'other_hi'); d2, z2 = series(a, 'same', rows, 'ratio_same', 'same_lo', 'same_hi')
    W = get('window_s', u)[0]
    a.reference(1); a.limit(2); a.limit(W, axis='x'); d1(); d2()
    f.text('<i>W</i> = %.1f s' % W, a.X(W)+1.3, a.Y(YN[0]), size=NOTE, align='left', rich=True)
    a.finish(XT, YT, 'Run time since restart (s)', 'Rate ratio (log scale)' if c == 0 else None, ylab=c == 0)
    for role, zz in (('other', z1), ('same', z2)):
        if zz: print('  %s: %s ratio 0 at %s s, marked by an arrow to the lower edge' % (u, role, zz))
        for q in zz: f.line(a.X(q), a.y+a.h-4.6, a.X(q), a.y+a.h-.35, color=C[role], lw=LW['errorbar'], arrow=True, arrow_size=1.6)      # ratio 0: below any log axis
    panel(f, L, LAB if c == 0 else x, ROWS[r], u)
    if i == 0:
        xl = x+WP-23.0
        for role, s, v in (('same', 'Same alarm', YN[0]), ('other', 'Other alarm', YN[1])):       # legend() of style.py, with the 1.25-pt sample moved by SNAP
            f.rect(xl, a.Y(v)-1.1, 6, 2.2, fill=C[role], stroke='none', opacity=20); f.line(xl+SNAP, a.Y(v)+SNAP, xl+6+SNAP, a.Y(v)+SNAP, color=C[role], lw=LW[role], dash=DASH[role]); f.text(s, xl+7.3, a.Y(v), size=NOTE, align='left')

# ---------------------------------------------------------------- (f) 10 to 30 s
f.layer('panel f'); xf = X0+2*(WP+GAP)+(X0-LAB)
g = QAxes(f, xf, ROWS[1], XR-xf, HP, (.5, len(UNITS)+.5), (.4, 10), ylog=True); g.grid([.5, 2, 5]); g.reference(1); D = 1.15/(g.w/len(UNITS))   # half distance of the two marks: 1.15 mm
for i, u in enumerate(UNITS):
    for role, s in (('same', -1), ('other', 1)):
        v, lo, hi = get('ratio_10_30.'+role, u); g.estimate_y(role, i+1+s*D, v, lo, hi)
        if lo < g.yl[0] or hi > g.yl[1]: print('  CHECK: interval outside (f)', u, role)
g.finish(list(range(1, len(UNITS)+1)), [.5, 1, 2, 5, 10], 'Machine', 'Rate ratio, 10\u201330 s (log scale)', xtl=UNITS)
panel(f, 'f', xf-X0+LAB, ROWS[1])
legend(f, xf+g.w-19.6, ROWS[1]+3.3, [('same', 'Same alarm', 'marker'), ('other', 'Other alarm', 'marker')], sample=3)
f.save(os.path.join(HERE, 'Figure_3.drawio'))
