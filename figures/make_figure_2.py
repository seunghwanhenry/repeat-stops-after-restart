# -*- coding: utf-8 -*-
"""Figure 2: the ordinary and the corrected rate ratio, and the return window, on simulated logs in which the origin of each stop is known.
Data: fig4_simulation.csv and fig4_windows.csv from ../results. Nothing is typed in by hand except axis limits, label places and the choice of scenarios."""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from style import *
FOLDERS = [os.path.join(HERE, '..', 'results')]
def src(n):
    """Path of a data file."""
    p = next(os.path.normpath(os.path.join(d, n)) for d in FOLDERS if os.path.exists(os.path.join(d, n))); print('source of %s: %s' % (n, p)); return p
def table(n): return list(csv.DictReader(open(src(n))))
SIM = [r for r in table('fig4_simulation.csv') if r['alarm'] == 'same']; WIN = {(r['scenario'], r['rule']): r for r in table('fig4_windows.csv')}
SMALL = sorted({(float(r['runs_per_stratum']), r['scenario']) for r in SIM if 'runs per stratum' in r['scenario']})      # no return, four sizes of strata
BACK = [('25% return', '25% return'), ('10% return', '10% return'), ('25% slow return', '25% slow return')]              # scenario in the files, name in the figure
RULES = [('estimated', 'W'), ('30 s', '30'), ('60 s', '60'), ('180 s', '180'), ('300 s', '300')]
POOL = (0, 60)                                                   # s of run time summarised in (a): all of it before the background interval
# ordinary ratio: neutral role of the sheet (grey, dotted, triangle). corrected ratio: black, solid, circle. Navy and orange keep their meaning (same alarm, other alarm)
EST = dict(ordinary=dict(c=C['neutral'], lw=1.0, dash=DASH['neutral'], mk=('^', 1.6), name='Ordinary ratio'), corrected=dict(c='#000000', lw=1.25, dash=None, mk=('o', 1.5), name='Corrected ratio'))
MEAS = [('precision', 'Precision', '#000000', -1), ('recall', 'Recall', '#FFFFFF', 1)]
SNAP = .5/U                                                      # mm, see make_figure_3.py: draw.io sets 1.25-pt lines half a unit off all thinner ones

LAB, X0, XR = 1.7, 12.6, 175.2; TITLE = X0-LAB; WA = 36.0; GAP = 4.5; XB = X0+WA+13.4; WB = (XR-XB-2*GAP)/3
Y1, H1, Y2, H2 = 6.4, 42.0, 62.6, 36.0; H = 107.2
f = Fig(DOUBLE, H, 'Figure 2')
def rows(sc, e): return sorted((r for r in SIM if r['scenario'] == sc and r['estimator'] == e and float(r['bin_right_s'])-float(r['bin_left_s']) < 5), key=lambda r: float(r['bin_left_s']))
def col(rr, k): return [float(r[k]) for r in rr]
def mids(rr): return [(float(r['bin_left_s'])+float(r['bin_right_s']))/2 for r in rr]
def line(ax, e, xs, ys):
    s = EST[e]; q = SNAP if s['lw'] > 1.1 else 0; QAxes(f, ax.x+q, ax.y+q, ax.w, ax.h, ax.xl, ax.yl, xlog=ax.xlog, ylog=ax.ylog).plot(xs, ys, color=s['c'], lw=s['lw'], dash=s['dash'])
def mark(x, y, e): k, z = EST[e]['mk']; f.marker(x, y, kind=k, size=z, fill=EST[e]['c'], stroke=EST[e]['c'], lw=LW['edge'])
def band(ax, e, rr):
    x, lo, hi = mids(rr), col(rr, 'ratio_p5'), col(rr, 'ratio_p95')
    if min(lo) < ax.yl[0] or max(hi) > ax.yl[1]: print('  CHECK: band cut at the axis limit', rr[0]['scenario'], e, min(lo), max(hi))
    ax.band(x, lo, hi, fill=EST[e]['c'], opacity=20); [ax.plot(x, v, color=EST[e]['c'], lw=LW['band_edge'], dash=EST[e]['dash']) for v in (lo, hi)]
RY, RT = (.4, 1.7), [.4, .6, .8, 1, 1.2, 1.4, 1.6]; RL = ['%.1f' % v for v in RT]

# ---------------------------------------------------------------- (a) no return: ratio by size of strata
f.layer('panel a'); a = QAxes(f, X0, Y1, WA, H1, (1.5, 23), RY, xlog=True); a.grid([v for v in RT if v != 1]); a.reference(1)
def summary(sc, e):
    """Median and 5-95% range over the logs. Uses a row for the whole range POOL if the file has one, else the mean over its 2.5-s bins of the values of each bin."""
    w = [r for r in SIM if r['scenario'] == sc and r['estimator'] == e and (float(r['bin_left_s']), float(r['bin_right_s'])) == POOL]
    rr = w or [r for r in rows(sc, e) if POOL[0] <= float(r['bin_left_s']) and float(r['bin_right_s']) <= POOL[1]]
    return [sum(col(rr, k))/len(rr) for k in ('ratio_median', 'ratio_p5', 'ratio_p95')]+[len(rr)]
for e, side in (('ordinary', -1), ('corrected', 1)):
    P = [(a.X(n)+side*1.0, *summary(sc, e)) for n, sc in SMALL]; xs = [10**(math.log10(a.xl[0])+(p[0]-a.x)/a.w*math.log10(a.xl[1]/a.xl[0])) for p in P]
    line(a, e, xs, [p[1] for p in P])
    for x, (p, v, lo, hi, n) in zip(xs, P): a.errorbar_y(x, lo, hi, cap=1.4, color=EST[e]['c'], lw=LW['errorbar'])
    for p in P: mark(p[0], a.Y(p[1]), e)
    print('  (a) %s: %s' % (e, ['%.2f runs: %.3f (%.3f-%.3f), %d row(s)' % (n, *p[1:]) for (n, _), p in zip(SMALL, P)]))
    if min(p[2] for p in P) < RY[0] or max(p[3] for p in P) > RY[1]: print('  CHECK: interval outside (a)')
print('  (a) (n-1)/n at the mean size, not drawn:', ['%.3f' % ((n-1)/n) for n, _ in SMALL])
a.finish([2, 4, 8, 16], RT, 'Runs per stratum (log scale)', 'Rate ratio', ytl=RL); panel(f, 'a', LAB, Y1, 'No return')
for i, e in enumerate(('corrected', 'ordinary')):                 # key, for (a) to (c)
    x, y = X0+3.0, a.Y(1.5)-1.7+3.4*i; q = SNAP if e == 'corrected' else 0; s = EST[e]
    f.line(x+q, y+q, x+6+q, y+q, color=s['c'], lw=s['lw'], dash=s['dash']); mark(x+3, y, e); f.text(s['name'], x+7.3, y, size=NOTE, align='left')

# ---------------------------------------------------------------- (b) with returns: ratio by run time
YB, TB = (.5, 80), [.5, 1, 2, 5, 10, 20, 50]; XT = [0, 40, 80, 120]
for i, (sc, name) in enumerate(BACK):
    f.layer('panel b, '+name); x = XB+i*(WB+GAP); b = QAxes(f, x, Y1, WB, H1, (0, 120), YB, ylog=True); b.grid([v for v in TB if v not in (1, 2)])
    W = float(WIN[sc, 'estimated']['window_median_s']); band(b, 'corrected', rows(sc, 'corrected')); b.reference(1); b.limit(2); b.limit(W, axis='x')
    for e in ('corrected', 'ordinary'): rr = rows(sc, e); line(b, e, mids(rr), col(rr, 'ratio_median'))
    left = b.X(W)+14 > x+WB; f.text('<i>W</i> = %.1f s' % W, b.X(W)+(-1.3 if left else 1.3), b.Y((50*20)**.5), size=NOTE, align='right' if left else 'left', rich=True)
    b.finish(XT, TB, None, 'Rate ratio (log scale)' if i == 0 else None, ylab=i == 0)
    if i == 0: panel(f, 'b', x-TITLE, Y1, ''); f.text(name, x, Y1-1.2, size=AX, align='left', valign='bottom')
    else: f.text(name, x, Y1-1.2, size=AX, align='left', valign='bottom')
    if i == 1: b.xlabel('Run time since restart (s)', size=AX, off=6.0)
    o, c = rows(sc, 'ordinary'), rows(sc, 'corrected'); d = [float(p['ratio_median'])/float(q['ratio_median']) for p, q in zip(o, c) if float(q['ratio_median']) > 2]
    print('  (b) %s: W %.1f (%s-%s); ordinary over corrected median where that is above 2: %.3f to %.3f' % (name, W, WIN[sc, 'estimated']['window_p5'], WIN[sc, 'estimated']['window_p95'], min(d), max(d)))

# ---------------------------------------------------------------- (c) no return, smallest strata: ratio by run time
f.layer('panel c'); c = QAxes(f, X0, Y2, WA, H2, (0, 120), RY); c.grid([v for v in RT if v != 1]); c.reference(1); n0, s0 = SMALL[0]
for e in ('ordinary', 'corrected'): band(c, e, rows(s0, e))
for e in ('ordinary', 'corrected'): rr = rows(s0, e); line(c, e, mids(rr), col(rr, 'ratio_median'))
c.finish(XT, RT, 'Run time since restart (s)', 'Rate ratio', ytl=RL); panel(f, 'c', LAB, Y2, 'No return, %.1f runs per stratum' % n0)

# ---------------------------------------------------------------- (d) precision and recall of the joined stops
YD, TD = (.35, 1.07), [.4, .6, .8, 1]; short = []
for i, (sc, name) in enumerate(BACK):
    f.layer('panel d, '+name); x = XB+i*(WB+GAP); d = QAxes(f, x, Y2, WB, H2, (.4, len(RULES)+.6), YD); d.grid(TD)
    f.line(d.X(1.5), d.y, d.X(1.5), d.y+d.h, color=C['neutral'], lw=.35)
    for j, (r, _) in enumerate(RULES):
        for m, _, fl, s in MEAS:
            v, lo, hi = (float(WIN[sc, r][m+k]) for k in ('', '_p5', '_p95')); X = j+1+s*.95*(d.xl[1]-d.xl[0])/d.w
            if min(v, lo) < YD[0] or max(v, hi) > YD[1]: print('  CHECK: outside (d)', sc, r, m)
            if max(d.Y(lo)-d.Y(v), d.Y(v)-d.Y(hi)) > .95: d.errorbar_y(X, lo, hi, cap=1.4, color='#000000', lw=LW['errorbar'])
            else: short.append(max(v-lo, hi-v))
            f.marker(d.X(X), d.Y(v), kind='s', size=1.4, fill=fl, stroke='#000000', lw=LW['edge'])
    d.finish(list(range(1, len(RULES)+1)), TD, None, 'Precision, recall' if i == 0 else None, xtl=['\u00a0']+[t for _, t in RULES[1:]], ylab=i == 0, ytl=['%.1f' % v for v in TD])
    f.text('<i>W</i>', d.X(1), d.y+d.h+.9+.6, size=TK, valign='top', rich=True)
    if i == 0: panel(f, 'd', x-TITLE, Y2)
    f.text(name, x, Y2-1.2, size=AX, align='left', valign='bottom')
    if i == 1: d.xlabel('Window (s)', size=AX, off=6.0)
    if i == 0:
        for j, (m, s, fl, _) in enumerate(MEAS): xk, yk = d.X(1.5)+2.4, d.Y(.5)-1.7+3.4*j; f.marker(xk, yk, kind='s', size=1.4, fill=fl, stroke='#000000', lw=LW['edge']); f.text(s, xk+2.2, yk, size=NOTE, align='left')
print('  (d): intervals not drawn: %d of %d, longest half %.4f' % (len(short), len(BACK)*len(RULES)*2, max(short or [0])))
f.save(os.path.join(HERE, 'Figure_2.drawio'))
