# -*- coding: utf-8 -*-
"""Figure 1: the idea (schematic, no data). All times are invented for the drawing."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from style import *
H = 97.0
f = Fig(DOUBLE, H, 'Figure 1')
def rich(s, x, y, **k): return f.text(s, x, y-.25, rich=True, **k)      # rich text (italic symbols) is set about 0.25 mm lower than plain text
LAB, X0, XC = 1.7, 32.0, 169.0                                   # panel labels and row names; start of the time axis; centre of the count column
RUN = '#FFFFFF'; COL = dict(A=(TINT['same'], C['same']), B=(TINT['other'], C['other']))
W = 13.0                                                          # return window, mm on the schematic axis
# record: (kind, start, end) in mm from X0
seq = [('run', 22), ('A', 9.5), ('run', 4.5), ('A', 10), ('run', 9), ('A', 9.5), ('run', 26), ('B', 21), ('run', 19)]
rec, t = [], 0
for k, d in seq: rec.append((k, t, t+d)); t += d
END = t; stops = [r for r in rec if r[0] != 'run']; B = stops[-1]; XB = X0+(B[1]+B[2])/2

def block(y, h, t0, t1, alarm, s=''):
    fill, edge = COL[alarm]; f.rect(X0+t0, y, t1-t0, h, fill=fill, stroke=edge, lw=.75)
    if s: f.text(s, X0+(t0+t1)/2 if alarm == 'A' else X0+t0+5, y+h/2, size=NOTE)
def cut(y, h, over=.5):
    """Break in the time axis: white slanted gap between two strokes."""
    d, g = .5, .55; y0, y1 = y-over, y+h+over
    f.polygon([(XB-g+d, y0), (XB+g+d, y0), (XB+g-d, y1), (XB-g-d, y1)], fill='#FFFFFF')
    for q in (-g, g): f.line(XB+q+d, y0, XB+q-d, y1, lw=.6)

# ---------------------------------------------------------------- (a) one record of runs and stops
f.layer('panel a')
f.text('(a)', LAB, 4.6, size=PANEL, bold=True, align='left', valign='bottom')
YW, HW, YR, HR = 5.6, 4.0, 10.6, 6.0
rich('Return window <i>W</i>', LAB, YW+HW/2, size=NOTE, align='left')
f.text('Runs and stops', LAB, YR+HR/2, size=NOTE, align='left')
for a_, b_ in zip(rec[:-1], rec[1:]):
    if a_[0] != 'run':                                            # b_ is the run after a stop
        inside = b_[2]-b_[1] <= W and b_ is not rec[-1]
        f.rect(X0+b_[1], YW, W, HW, fill='#FFFFFF', stroke=C['warning'], lw=.75, dash=DASH['warning'])
        rich('stop in <i>W</i>', X0+b_[1]+W/2, YW+HW/2, size=NOTE) if inside else f.text('no stop', X0+b_[1]+W/2, YW+HW/2, size=NOTE)
        f.line(X0+b_[1], YR+HR+3.6, X0+b_[1], YR+HR+.5, lw=.75, arrow=True)
r1 = rec[2][1]; f.text('restart', X0+r1, YR+HR+5.0, size=NOTE)
for k, a_, b_ in sorted(rec, key=lambda r: r[0] != 'run'):         # runs first, so that the coloured outlines of the stops lie on top
    if k == 'run': f.rect(X0+a_, YR, b_-a_, HR, fill=RUN, lw=.6); (f.text('run', X0+(a_+b_)/2, YR+HR/2, size=NOTE) if b_-a_ > 5 else None)
    else: block(YR, HR, a_, b_, k, 'stop '+k)
f.text('≥ 3 min', X0+B[2]-4.9, YR+HR/2, size=NOTE); cut(YR, HR)

# ---------------------------------------------------------------- (b) three counts of the same record
f.layer('panel b')
YB, HB, ST = 29.0, 5.2, 7.4
f.text('(b)', LAB, YB-1.0, size=PANEL, bold=True, align='left', valign='bottom'); f.text('Count', XC, YB-1.2, size=NOTE, valign='bottom')
rows = [('Every stop', '4'), ('Stops joined within <i>W</i>', '2'), ('Stops of at least 3 min', '1')]
for i, (name, n) in enumerate(rows):
    y = YB+i*ST; (rich if '<i>' in name else f.text)(name, LAB, y+HB/2, size=NOTE, align='left'); f.text(n, XC, y+HB/2, size=BOX)
    f.rect(X0, y, END, HB, fill=RUN, lw=.6)
    if i == 0: [block(y, HB, a_, b_, k, str(j+1)) for j, (k, a_, b_) in enumerate(stops)]
    if i == 1: [block(y, HB, a_, b_, k, '1' if k == 'A' else '2') for k, a_, b_ in stops]      # stops of one event carry one number; the runs between them stay run time
    if i == 2: f.text('shorter stops counted as running time', X0+B[1]/2, y+HB/2, size=NOTE); block(y, HB, B[1], B[2], 'B', '1')
    cut(y, HB)
YT = YB+3*ST+.6; f.line(X0, YT, X0+END+3, YT, lw=.75, arrow=True); cut(YT-.5, 1, .3); f.text('Time', X0+END/2, YT+2.4, size=AX)

# ---------------------------------------------------------------- (c) own run and other runs
f.layer('panel c')
YC, HC = 65.0, 24.0; c = QAxes(f, 13.0, YC, 92.0, HC, (0, 300), (0, 3)); b0, b1 = 20, 40
f.rect(c.X(b0), YC, c.X(b1)-c.X(b0), HC, fill=TINT['same'], stroke='none'); f.rect(c.X(60), YC, c.X(300)-c.X(60), HC, fill=TINT['group'], stroke='none')
f.line(c.X(60), YC, c.X(60), YC+HC, color=C['neutral'], lw=.6, dash=DASH['group'])
rich('<i>b</i>', c.X((b0+b1)/2), YC-1.9, size=AX); f.text('background, 60 to 300 s', c.X(180), YC-1.9, size=NOTE)
ends = [31, 190, 300]; hb = 3.8
for i, T in enumerate(ends):
    y = c.Y(2.5-i); f.rect(c.X(0), y-hb/2, c.X(T)-c.X(0), hb, fill=RUN, lw=.6); f.text('Run %d' % (i+1), 13.0-1.6, y, size=NOTE, align='right')
    if T < 300: f.marker(c.X(T), y, kind='o', size=2.0, fill=C['same'], stroke=C['same'], lw=.6)
f.text('no background time', c.X(180), c.Y(2.5), size=NOTE); f.text('stop', c.X(190)+2, c.Y(1.5), size=NOTE, align='left')
f.line(c.X(262), c.Y(.5), c.X(293), c.Y(.5), lw=.75, arrow=True)
c.finish([0, 60, 120, 180, 240, 300], [], 'Run time since restart (s)')
panel(f, 'c', LAB, YC)
# pairs (i, j)
S, GX = 8.0, 129.5
for i in range(3):
    f.text(str(i+1), GX-2.0, YC+(i+.5)*S, size=NOTE); f.text(str(i+1), GX+(i+.5)*S, YC-1.9, size=NOTE)
    for j in range(3):
        f.rect(GX+j*S, YC+i*S, S, S, fill='#FFFFFF' if i == j else TINT['same'], lw=.6)
        if i == j: f.line(GX+j*S, YC+i*S, GX+(j+1)*S, YC+(i+1)*S, lw=.6); f.line(GX+(j+1)*S, YC+i*S, GX+j*S, YC+(i+1)*S, lw=.6)
rich('Run <i>j</i>, background', GX+1.5*S, YC-5.4, size=AX); rich('Run <i>i</i>, bin <i>b</i>', GX-5.6, YC+1.5*S, size=AX, rot=-90)
KX = GX+3*S+4
f.rect(KX, YC+S-2, 4, 4, fill=TINT['same'], lw=.6); f.text('used', KX+5.3, YC+S, size=NOTE, align='left')
f.rect(KX, YC+2*S-2, 4, 4, fill='#FFFFFF', lw=.6); f.line(KX, YC+2*S-2, KX+4, YC+2*S+2, lw=.6); f.line(KX+4, YC+2*S-2, KX, YC+2*S+2, lw=.6); f.text('own run', KX+5.3, YC+2*S, size=NOTE, align='left')
f.save(os.path.join(HERE, 'Figure_1.drawio'))
