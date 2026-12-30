# -*- coding: utf-8 -*-
"""Figure 5: what the way of counting does to MTBF, to the number of events and to the stop time that is covered, and how often a restart holds.
Data: fig6_accounting.csv and fig6_holds.csv from ../results. Nothing is typed in by hand except axis limits and label places."""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from style import *
FOLDERS = [os.path.join(HERE, '..', 'results')]
def src(n):
    """Path of a data file: final version first, early version else, None if there is neither."""
    p = next((os.path.normpath(os.path.join(d, n)) for d in FOLDERS if os.path.exists(os.path.join(d, n))), None); print('source of %s: %s' % (n, p)); return p
acc = {(r['unit'], r['measure']): r for r in csv.DictReader(open(src('fig6_accounting.csv')))}; UNITS = sorted({k[0] for k in acc})
hold = list(csv.DictReader(open(src('fig6_holds.csv'))))
# the three ways of counting: column name, words of Figure 1b, marker, size (mm), fill, outline. Black, white and grey, so that navy and orange keep their meaning (same alarm, other alarm)
WAYS = [('as_recorded', 'Every stop', 'o', 1.5, '#000000', '#000000'), ('joined_within_window', 'Stops joined within <i>W</i>', 'o', 1.5, '#FFFFFF', '#000000'), ('threshold_3min', 'Stops of at least 3 min', '^', 1.6, C['neutral'], C['neutral'])]
DODGE = 1.95                                                      # mm between two ways of one machine

H = 107.5; f = Fig(DOUBLE, H, 'Figure 5'); LAB, X0, XR = 1.7, 12.6, 175.2; TITLE = X0-LAB
GAP = 13.4; WA, WB = 57.4, 39.4; WC = XR-X0-2*GAP-WA-WB; YA, HA = 11.4, 38.0
def visible(ax, v, lo, hi, z):
    """True if one end of the interval lies outside a symbol of z mm. Shorter intervals are left out (their caps would only roughen the symbol) and named in the caption."""
    return max(ax.Y(lo)-ax.Y(v), ax.Y(v)-ax.Y(hi)) > z/2+.05
def dots(ax, val):
    """val(unit, column) gives (value, lo, hi); lo None: no interval in the data."""
    far, nb = (0, '', ''), 0
    for i, u in enumerate(UNITS):
        for j, (col, _, k, z, fl, e) in enumerate(WAYS):
            v, lo, hi = val(u, col); x = i+1+(j-1)*DODGE*len(UNITS)/ax.w
            if min(v, lo or v) < ax.yl[0] or max(v, hi or v) > ax.yl[1]: print('  CHECK: outside the axis', u, col)
            if lo is not None and hi > lo: far = max(far, (max(v/lo, hi/v)-1, u, col))
            if lo is not None and visible(ax, v, lo, hi, z): nb += 1; ax.errorbar_y(x, lo, hi, cap=1.4, color=e, lw=LW['errorbar'])
            f.marker(ax.X(x), ax.Y(v), kind=k, size=z, fill=fl, stroke=e, lw=LW['edge'])
    print('  intervals drawn: %d; limit farthest from its estimate: %.1f%% (%s, %s)' % (nb, 100*far[0], far[1], far[2]))
def row(m): return lambda u, c: tuple(float(acc[u, m][c+s]) for s in ('', '_lo', '_hi'))
XT = list(range(1, len(UNITS)+1)); XL = (.5, len(UNITS)+.5); SH = [0, .2, .4, .6, .8, 1]; SHL = ['%.1f' % v for v in SH]

f.layer('legend')
WID = [21.5, 34, 37]; x = X0+(XR-X0-sum(WID))/2+1
for (c, s, k, z, fl, e), w in zip(WAYS, WID):
    f.marker(x, 2.7, kind=k, size=z, fill=fl, stroke=e, lw=LW['edge']); f.text(s, x+2.2, 2.7-(.12 if '<i>' in s else 0), size=NOTE, align='left', rich='<i>' in s); x += w

# ---------------------------------------------------------------- (a) MTBF
f.layer('panel a'); a = QAxes(f, X0, YA, WA, HA, XL, (3, 300), ylog=True); a.grid([5, 10, 20, 50, 100, 200]); dots(a, row('MTBF_min'))
a.finish(XT, [5, 10, 20, 50, 100, 200], 'Machine', 'MTBF (min, log scale)', xtl=UNITS); panel(f, 'a', LAB, YA)

# ---------------------------------------------------------------- (b) number of events, (c) stop time
f.layer('panel b'); xb = X0+WA+GAP; b = QAxes(f, xb, YA, WB, HA, XL, (0, 1.08)); b.grid(SH[1:])
def share(u, c): n = float(acc[u, 'stops']['as_recorded']); return float(acc[u, 'stops'][c])/n, None, None
dots(b, share); b.finish(XT, SH, 'Machine', 'Events per recorded stop', xtl=UNITS, ytl=SHL); panel(f, 'b', xb-TITLE, YA)
f.layer('panel c'); xc = xb+WB+GAP; c = QAxes(f, xc, YA, WC, HA, XL, (0, 1.08)); c.grid(SH[1:]); dots(c, row('stop_time_covered'))
c.finish(XT, SH, 'Machine', 'Share of stop time covered', xtl=UNITS, ytl=SHL); panel(f, 'c', xc-TITLE, YA)
for u in UNITS: print('  %s share of stops: joined %.3f, 3 min %.3f; stop time covered %.3f' % (u, share(u, 'joined_within_window')[0], share(u, 'threshold_3min')[0], float(acc[u, 'stop_time_covered']['threshold_3min'])))

# ---------------------------------------------------------------- (d) share of restarts that hold, by alarm
f.layer('panel d'); YD, HD = 63.6, 36.0; ALWAYS = 'A_016'         # ALWAYS: labelled in the machine where it has most restarts
S = {u: sorted([r for r in hold if r['level'] == 'machine and alarm' and r['unit'] == u and int(r['restarts']) >= 200], key=lambda r: (float(r['share_holds']), int(r['restarts']))) for u in UNITS}
ALL = {r['unit']: r for r in hold if r['level'] == 'machine, all restarts'}
PAD = .75; n = sum(map(len, S.values()))+2*PAD*len(UNITS); lows = [float(r['lo']) for v in S.values() for r in v]
d = QAxes(f, X0, YD, XR-X0, HD, (0, n), (.23, 1.12)); d.grid([.4, .6, .8, 1.0])
if min(lows) < d.yl[0]: print('  CHECK: interval outside (d)')
best = max((int(r['restarts']), u) for u, v in S.items() for r in v if r['alarm'] == ALWAYS and float(r['share_holds']) == 1)[1]
x = 0; mids = []; short = []
for u in UNITS:
    w = len(S[u])+2*PAD; mids.append(x+w/2); q = float(ALL[u]['share_holds'])
    if x: f.line(d.X(x), d.y, d.X(x), d.y+d.h, color=C['neutral'], lw=.35)
    f.line(d.X(x+.2), d.Y(q), d.X(x+w-.2), d.Y(q), color=C['neutral'], lw=LW['neutral'], dash=DASH['neutral'])
    low = [r for r in S[u] if r['share_holds'] == S[u][0]['share_holds']]; print('  %s: %d alarms, all restarts %.4f, lowest %s' % (u, len(S[u]), q, [(r['alarm'], r['share_holds']) for r in low]))
    for i, r in enumerate(S[u]):
        X = x+PAD+.5+i; v, lo, hi = (float(r[k]) for k in ('share_holds', 'lo', 'hi'))
        if visible(d, v, lo, hi, MK['same'][1]): d.estimate_y('same', X, v, lo, hi)
        else: d.mk('same', [X], [v]); short.append((u, r['alarm'], round(max(v-lo, hi-v), 3)))
        if i == 0:                                                # name of the lowest alarm (all names if several are equal): right of the dot if there is room, else below its interval
            s = ', '.join(t['alarm'] for t in low); y = d.Y(float(r['share_holds'])); near = S[u][1:4]
            free = len(low) == 1 and all(d.Y(float(t['lo'])) < y-1.6 for t in near) and all(abs(d.Y(v)-y) > 1.4 for v in (.4, .6, .8, 1.0))
            if free: f.text(s, d.X(X)+1.5, y, size=NOTE, align='left')
            else: f.text(s, d.X(X)-1.0, d.Y(min(float(t['lo']) for t in low))+1.9, size=NOTE, align='left')
        if r['alarm'] == ALWAYS and u == best: f.text(ALWAYS, d.X(X), d.Y(1.0)-2.55, size=NOTE)
    x += w
print('  (d): intervals shorter than the symbol: %d, longest half %.3f' % (len(short), max(t[2] for t in short)))
kx, ky = X0+45, YD-2.8                                             # key of (d), in the row of its panel label
f.marker(kx, ky, kind='o', size=1.5, fill=C['same'], stroke=C['same'], lw=LW['edge']); f.text('One alarm, at least 200 restarts', kx+2.2, ky, size=NOTE, align='left')
f.line(kx+45, ky, kx+51, ky, color=C['neutral'], lw=LW['neutral'], dash=DASH['neutral']); f.text('All restarts of the machine', kx+52.3, ky, size=NOTE, align='left')
d.finish(mids, [.4, .6, .8, 1.0], 'Machine (alarms in order of the share)', 'Share of restarts that hold', xtl=UNITS, ytl=['0.4', '0.6', '0.8', '1.0']); panel(f, 'd', LAB, YD)
f.save(os.path.join(HERE, 'Figure_5.drawio'))
