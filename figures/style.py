# -*- coding: utf-8 -*-
"""Shared look of the figures, on top of drawio_writer.py. Sizes in mm and pt at print size."""
from drawio_writer import *
SINGLE, ONEHALF, DOUBLE = 84.7, 127.0, 177.8
C = dict(same='#0A3A6B', other='#DD7A0A', neutral='#737373', conveyor='#9CC9E3', warning='#A8152A', ink='#000000', grid='#E0E0E0')
TINT = dict(same='#CED8E1', other='#F8E4CE', neutral='#E3E3E3', conveyor='#EBF4F9', warning='#EED0D4', group='#F2F2F2')
LW = dict(same=1.25, other=1.25, neutral=1.0, model=.75, reference=.75, warning=.75, frame=.6, grid=.35, errorbar=.8, edge=.6, band_edge=.35, box=.75, arrow=.75, group=.6)
DASH = dict(same=None, other=(4, 2), neutral=(1, 1.6), model=(6, 1.8, 1.2, 1.8), warning=(2.4, 1.6), reference=None, group=(3, 2))
MK = dict(same=('o', 1.5, '#0A3A6B', '#0A3A6B'), other=('s', 1.4, '#FFFFFF', '#DD7A0A'), neutral=('^', 1.6, '#737373', '#737373'), conveyor=('D', 1.7, '#9CC9E3', '#000000'), warning=('x', 1.5, '#A8152A', '#A8152A'))
AX, TK, NOTE, PANEL, BOX = 8, 7, 7, 9, 8
class QAxes(Axes):
    """Axes with the sheet's frame, ticks and labels."""
    def __init__(s, *a, **k): k.setdefault('lw', LW['frame']); super().__init__(*a, **k)
    def line(s, role, xs, ys, step=False, **k):
        k = dict(color=C[role] if role in C else k.pop('color', '#000000'), lw=LW.get(role, .75), dash=DASH.get(role)) | k
        return (Axes.step if step else Axes.plot)(s, xs, ys, **k)
    def ci(s, role, xs, lo, hi, edge=False):
        s.band(xs, lo, hi, fill=C[role], opacity=20)
        if edge: [s.plot(xs, v, color=C[role], lw=LW['band_edge'], dash=DASH.get(role)) for v in (lo, hi)]
    def mk(s, role, xs, ys): k, z, f, e = MK[role]; s.points(xs, ys, kind=k, size=z, fill=f, stroke=e, lw=LW['edge'])
    def estimate_x(s, role, x, lo, hi, y): s.errorbar_x(y, lo, hi, cap=1.4, color=C[role] if role != 'conveyor' else '#000000', lw=LW['errorbar']); s.mk(role, [x], [y])
    def estimate_y(s, role, x, y, lo, hi): s.errorbar_y(x, lo, hi, cap=1.4, color=C[role] if role != 'conveyor' else '#000000', lw=LW['errorbar']); s.mk(role, [x], [y])
    def reference(s, v): s.hline(v, color=C['neutral'], lw=LW['reference'])
    def limit(s, v, axis='y', **k): (s.hline if axis == 'y' else s.vline)(v, **(dict(color=C['warning'], lw=LW['warning'], dash=DASH['warning']) | k))
    def finish(s, xt=None, yt=None, xl=None, yl=None, xlab=True, ylab=True, xtl=None, ytl=None, xm=(), ym=(), grid=False, yoff=9.0, xoff=6.0):
        """Frame, ticks, tick labels and axis titles. Call last. grid=True must be drawn first: call .grid(vals) before the data instead."""
        s.draw_frame(); 
        if xt is not None: s.xticks(xt, xtl, size=TK, length=.9, minor=xm, show=xlab)
        if yt is not None: s.yticks(yt, ytl, size=TK, length=.9, minor=ym, show=ylab)
        if xl: s.xlabel(xl, size=AX, off=xoff)
        if yl: s.ylabel(yl, size=AX, off=yoff)
    def grid(s, vals): [s.hline(v, color=C['grid'], lw=LW['grid']) for v in vals]
def panel(f, letter, x, y_frame_top, name=''):
    """(a) in bold 9 pt; its bottom 1.5 mm above the frame, x = left edge of the panel's y-axis title. name: optional group name after the letter, 8 pt regular."""
    f.text('(%s)' % letter, x, y_frame_top-1.2, size=PANEL, bold=True, align='left', valign='bottom')
    if name: f.text(name, x+6.0, y_frame_top-1.2, size=AX, align='left', valign='bottom')
def legend(f, x, y, items, row=3.4, sample=6, horizontal=False, widths=None):
    """items: (role, text) or (role, text, 'line'|'marker'|'both'|'band'|'bar'); x, y = left end and centre of the first row."""
    for i, it in enumerate(items):
        role, s, how = (tuple(it)+('line',))[:3]; X = x+(sum(widths[:i]) if horizontal else 0); Y = y+(0 if horizontal else i*row); col = C.get(role, '#000000')
        if how == 'band': f.rect(X, Y-1.1, sample, 2.2, fill=col, stroke='none', opacity=20)
        if how == 'bar': f.rect(X+1, Y-1.1, sample-2, 2.2, fill=col, lw=.6)
        if how in ('line', 'both', 'band'): f.line(X, Y, X+sample, Y, color=col, lw=LW.get(role, .75), dash=DASH.get(role))
        if how in ('marker', 'both'): k, z, fl, e = MK[role]; f.marker(X+sample/2, Y, kind=k, size=z, fill=fl, stroke=e, lw=LW['edge'])
        f.text(s, X+sample+1.3, Y, size=NOTE, align='left')
