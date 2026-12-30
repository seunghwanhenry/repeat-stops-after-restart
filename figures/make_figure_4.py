# -*- coding: utf-8 -*-
"""Figure 4: why one return time is not enough in s_2 and s_4, and how the return window of each machine depends on the settings.
Data: model_gof.csv and fig5_windows.csv from ../results. Nothing is typed in by hand except axis limits, label places and the choice of settings."""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from style import *
FOLDERS = [os.path.join(HERE, '..', 'results')]
def src(n):
    """Path of a data file."""
    p = next(os.path.normpath(os.path.join(d, n)) for d in FOLDERS if os.path.exists(os.path.join(d, n))); print('source of %s: %s' % (n, p)); return p
def table(n): return list(csv.DictReader(open(src(n))))
GOF = table('model_gof.csv'); WIN = {(r['unit'], r['setting']): r for n in ('fig5_windows.csv', 'checks_strata.csv') for r in table(n)}; UNITS = sorted({k[0] for k in WIN})
# groups of settings: name in the file, name in the figure
SET = [[('base', 'Base setting')], [('background multiple 1.5', 'Threshold 1.5'), ('background multiple 3', 'Threshold 3')], [('background 60-180 s', 'Background 60\u2013180 s'), ('background 120-600 s', 'Background 120\u2013600 s')],
       [('strata of 8 h', 'Strata of 8 h'), ('strata of 4 h', 'Strata of 4 h'), ('strata of 1 h', 'Strata of 1 h'), ('strata of 30 min', 'Strata of 30 min')], [('slow states joined', 'Performance loss as running')], [('first half', 'First half of the days'), ('second half', 'Second half of the days')],
       [('one-component model, stratum background', 'Model, one return time'), ('two-component model, stratum background', 'Model, two return times')]]
used = {s for g in SET for s, _ in g}; print('settings in the file that are not drawn:', sorted({k[1] for k in WIN}-used)); print('settings not in the file:', sorted((u, s) for u in UNITS for s in used if (u, s) not in WIN))
LAB, X0, XR = 1.7, 12.6, 175.2; TITLE = X0-LAB; SNAP = .5/U        # SNAP: see make_figure_3.py

# rows of (c)
ROW, SEP, PAD = 3.3, 1.2, 2.2; Y1, H1, Y2 = 6.4, 36.0, 57.6; ys = []; seps = []; y = PAD
for k, g in enumerate(SET):
    if k: seps.append(y-ROW/2+SEP/2); y += SEP
    for s, name in g: ys.append((y, s, name)); y += ROW
H2 = y-ROW+PAD; H = Y2+H2+8.6
f = Fig(DOUBLE, H, 'Figure 4')

# ---------------------------------------------------------------- (a) s_2, (b) s_4: observed and fitted stop rate
XL, YL = (2.5, 1800), (.02, 7); XT, YT = [5, 10, 20, 50, 100, 200, 500, 1000], [.05, .1, .2, .5, 1, 2, 5]
GAP = 5.5; WA = (XR-X0-GAP)/2; MODELS = [('one, stratum background', 'One return time', '#000000', .75, DASH['model']), ('two, stratum background', 'Two return times', C['same'], 1.0, None)]
for i, u in enumerate(('s_2', 's_4')):
    L = 'ab'[i]; f.layer('panel '+L); x = X0+i*(WA+GAP); a = QAxes(f, x, Y1, WA, H1, XL, YL, xlog=True, ylog=True); a.grid(YT)
    for m, _, col, lw, dash in MODELS:
        rr = [r for r in GOF if r['unit'] == u and r['model'] == m]; E = [max(float(r['bin_left_s']), XL[0]) for r in rr]+[float(rr[-1]['bin_right_s'])]; v = [float(r['rate_fitted']) for r in rr]
        if min(v) < YL[0] or max(v) > YL[1]: print('  CHECK: fit outside', u, m)
        a.step(E, v, color=col, lw=lw, dash=dash)
        print('  %s %s: fitted over observed %s' % (u, m, ['%s-%s: %.2f' % (r['bin_left_s'], r['bin_right_s'], float(r['fitted'])/float(r['observed'])) for r in rr]))
    short = 0
    for r, l, h in zip(rr, E[:-1], E[1:]):
        v, n, X = float(r['rate_observed']), float(r['observed']), (l*h)**.5; lo, hi = v*math.exp(-1.96/n**.5), v*math.exp(1.96/n**.5)
        if a.Y(lo)-a.Y(v) > .95: a.errorbar_y(X, lo, hi, cap=1.4, color=C['same'], lw=LW['errorbar'])
        else: short += 1
        a.mk('same', [X], [v])
    print('  %s: %d of %d intervals shorter than the symbol; %d stops in all' % (u, short, len(rr), sum(float(r['observed']) for r in rr)))
    if i == 0:                                                    # key, before the frame is drawn
        kx, ky = x+WA-35.5, Y1+3.3; f.rect(kx-1, ky-1.75, x+WA-kx+0.4, 10.3, fill='#FFFFFF', stroke='none'); f.marker(kx+3, ky, kind='o', size=1.5, fill=C['same'], stroke=C['same'], lw=LW['edge']); f.text('Observed', kx+7.3, ky, size=NOTE, align='left')
        for j, (_, s, col, lw, dash) in enumerate(MODELS): f.line(kx, ky+3.4*(j+1), kx+6, ky+3.4*(j+1), color=col, lw=lw, dash=dash); f.text(s, kx+7.3, ky+3.4*(j+1), size=NOTE, align='left')
    a.finish(XT, YT, 'Run time since restart (s, log scale)', 'Stops per min (log scale)' if i == 0 else None, xm=[300, 400, 30, 40, 3, 4], ylab=i == 0); panel(f, L, x-(TITLE if i == 0 else 0), Y1, u)

# ---------------------------------------------------------------- (c) window of each machine under other settings
f.layer('settings'); XC, GC = 36.0, 3.6; WC = (XR-XC-4*GC)/5; LIM = (0, 80)
for y, s, name in ys: f.text(name, XC-1.6, Y2+y, size=NOTE, align='right')
for i, u in enumerate(UNITS):
    f.layer('panel c, '+u); x = XC+i*(WC+GC); c = QAxes(f, x, Y2, WC, H2, LIM, (H2, 0)); base = float(WIN[u, 'base']['window_s'])
    for v in seps: f.line(x, Y2+v, x+WC, Y2+v, color=C['grid'], lw=LW['grid'])
    c.vline(base, color=C['neutral'], lw=LW['reference'])
    for y, s, name in ys:
        r = WIN.get((u, s)); Y = Y2+y
        if r is None: continue
        w = float(r['window_s'])
        if r.get('note'):                                             # the slow component ran to its limit: not a return time, so no window is drawn
            left = c.X(base)+15.5 > x+WC; print('  no estimate: %s, %s (%s s in the file, note: %s)' % (u, s, r['window_s'], r['note'])); f.text('no estimate', c.X(base)+(-1.6 if left else 1.6), Y, size=NOTE, align='right' if left else 'left'); continue
        if w > LIM[1]: print('  CHECK: window beyond the axis, written as a number:', u, s, w); f.text('%.1f s' % w, x+WC-4.0, Y, size=NOTE, align='right'); f.line(x+WC-3.4, Y, x+WC-.4, Y, color=C['same'], lw=LW['errorbar'], arrow=True, arrow_size=1.6); continue
        lo, hi = float(r['lo']), float(r['hi'])
        if not lo <= w <= hi: print('  CHECK: estimate outside its interval: %s, %s: %s (%s-%s)' % (u, s, w, lo, hi))
        if max(c.X(w)-c.X(lo), c.X(hi)-c.X(w)) > .95:
            if hi > LIM[1]: print('  CHECK: interval cut at the axis limit:', u, s, hi); f.line(c.X(lo), Y, x+WC-.3, Y, color=C['same'], lw=LW['errorbar'], arrow=True, arrow_size=1.6); f.line(c.X(lo), Y-.7, c.X(lo), Y+.7, color=C['same'], lw=LW['errorbar'])
            else: c.errorbar_x(y, lo, hi, cap=1.4, color=C['same'], lw=LW['errorbar'])
        f.marker(c.X(w), Y, kind='o', size=1.5, fill='#FFFFFF' if 'model' in s else C['same'], stroke=C['same'], lw=LW['edge'])
    c.finish([0, 20, 40, 60, 80], None, None, None); f.text(u, x, Y2-1.2, size=AX, align='left', valign='bottom')
    if i == 2: f.text('Return window <i>W</i> (s)', x+WC/2, Y2+H2+6.0, size=AX, rich=True)
panel(f, 'c', LAB, Y2)
print('  height %.1f mm; base window %s' % (H, {u: WIN[u, 'base']['window_s'] for u in UNITS}))
f.save(os.path.join(HERE, 'Figure_4.drawio'))
