# -*- coding: utf-8 -*-
"""Small writer for editable draw.io figures at journal size.
100 draw.io units = 1 inch (draw.io's own page scale), so sizes given here in mm and pt are true at print size.
Every mark is a native draw.io cell: text, line, edge with waypoints, polygon. Each panel is a draw.io layer."""
import html, math
U = 100/25.4            # units per mm
PT = 100/72.0           # units per pt
class Fig:
    def __init__(self, w_mm, h_mm, name='Figure', font='Arial'):
        self.w, self.h, self.name, self.font = w_mm*U, h_mm*U, name, font; self.cells = []; self.n = 1; self.layers = []
        self.layer('background'); self._v('', 0, 0, self.w, self.h, 'rounded=0;whiteSpace=wrap;fillColor=#FFFFFF;strokeColor=none;pointerEvents=0;', key='frame'); self.layer('main')
    def _id(self): self.n += 1; return 'c%d' % self.n
    def layer(self, name):
        i = self._id(); self.layers.append((i, name)); self.cells.append('<mxCell id="%s" value="%s" parent="0"/>' % (i, html.escape(name, True))); self.cur = i; return i
    def use(self, layer_id): self.cur = layer_id
    def _v(self, value, x, y, w, h, style, key=None):
        i = key or self._id(); self.cells.append('<mxCell id="%s" value="%s" style="%s" vertex="1" parent="%s"><mxGeometry x="%.3f" y="%.3f" width="%.3f" height="%.3f" as="geometry"/></mxCell>' % (i, html.escape(value, True), html.escape(style, True), self.cur, x, y, w, h)); return i
    # --- all coordinates below are in mm from the top left corner, sizes in pt
    def text(self, s, x, y, size=8, color='#000000', bold=False, italic=False, align='center', valign='middle', rot=0, rich=False, w=None, h=None, bg=None):
        """x, y = anchor point. align left/center/right and valign top/middle/bottom say which side of the text the anchor is. rot=-90 for a y-axis title. rich=True allows <sub>, <sup>, <i>, <b>, <br>."""
        W = (w or 60)*U; H = (h or max(4, size*0.45*(1+s.count('<br>')+s.count('\n'))))*U; X, Y = x*U, y*U
        if rich: Y += {'middle': .50, 'top': .34, 'bottom': .25}[valign]*size/8*U     # draw.io sets rich text slightly higher than plain text
        if rot in (-90, 90):
            bx, by = X-W/2, Y-H/2      # rotated about its centre: anchor is the centre
        else:
            bx = X if align == 'left' else X-W if align == 'right' else X-W/2; by = Y if valign == 'top' else Y-H if valign == 'bottom' else Y-H/2
        st = 'text;html=%d;strokeColor=none;fillColor=%s;align=%s;verticalAlign=%s;whiteSpace=%s;overflow=visible;rounded=0;spacing=0;spacingTop=%d;spacingBottom=%d;spacingLeft=0;spacingRight=0;fontFamily=%s;fontSize=%.2f;fontColor=%s;fontStyle=%d;' % (1 if rich else 0, bg or 'none', align, valign, 'wrap' if w else 'nowrap', -5 if valign == 'top' else 0, -1 if valign == 'bottom' else 0, self.font, size*PT, color, (1 if bold else 0)+(2 if italic else 0))
        if rot: st += 'rotation=%g;' % rot
        return self._v(s, bx, by, W, H, st)
    def rect(self, x, y, w, h, fill='none', stroke='#000000', lw=0.5, dash=None, radius=0, opacity=100, text='', size=8, color='#000000', bold=False, rich=False, align='center', valign='middle', hatch=False):
        st = 'rounded=%d;arcSize=%g;absoluteArcSize=1;whiteSpace=wrap;html=%d;fillColor=%s;strokeColor=%s;strokeWidth=%.3f;fontFamily=%s;fontSize=%.2f;fontColor=%s;fontStyle=%d;align=%s;verticalAlign=%s;spacing=2;' % (1 if radius else 0, radius*2*U, 1 if rich else 0, fill, stroke, lw*PT, self.font, size*PT, color, 1 if bold else 0, align, valign)
        if opacity < 100: st += 'fillOpacity=%g;' % opacity
        if dash: st += 'dashed=1;fixDash=1;dashPattern=%s;' % ' '.join('%.2f' % (d*PT) for d in dash)
        return self._v(text, x*U, y*U, w*U, h*U, st)
    def poly(self, pts, color='#000000', lw=0.75, dash=None, arrow=False, arrow_start=False, arrow_size=3.0, opacity=100, cap='round'):
        """Open line through pts (mm). arrow=True puts a filled head at the last point."""
        P = [(a*U, b*U) for a, b in pts]
        st = 'edgeStyle=none;html=1;rounded=0;curved=0;endArrow=%s;startArrow=%s;endFill=1;startFill=1;endSize=%g;startSize=%g;strokeColor=%s;strokeWidth=%.3f;' % ('blockThin' if arrow else 'none', 'blockThin' if arrow_start else 'none', arrow_size, arrow_size, color, lw*PT)
        if opacity < 100: st += 'strokeOpacity=%g;opacity=%g;' % (opacity, opacity)
        if dash: st += 'dashed=1;fixDash=1;dashPattern=%s;' % ' '.join('%.2f' % (d*PT) for d in dash)
        mid = ''.join('<mxPoint x="%.3f" y="%.3f"/>' % p for p in P[1:-1]); i = self._id()
        self.cells.append('<mxCell id="%s" value="" style="%s" edge="1" parent="%s"><mxGeometry relative="1" as="geometry"><mxPoint x="%.3f" y="%.3f" as="sourcePoint"/><mxPoint x="%.3f" y="%.3f" as="targetPoint"/>%s</mxGeometry></mxCell>' % (i, st, self.cur, *P[0], *P[-1], '<Array as="points">%s</Array>' % mid if mid else '')); return i
    def trace(self, P, color='#000000', lw=0.75, dash=None, opacity=100, flat=.02):
        """Dense open line (mm points) as one native polygon cell with polyline=1. draw.io drops edge waypoints closer than 0.25 mm, so data curves must not be edges.
        Sharp peaks get a flat top 0.04 mm wide so that mitred joins do not lengthen them."""
        Q = [P[0]]
        for (x0, y0), (x1, y1), (x2, y2) in zip(P[:-2], P[1:-1], P[2:]): Q += [(x1-flat, y1), (x1+flat, y1)] if (x0-x1)*(x2-x1)+(y0-y1)*(y2-y1) > 0 else [(x1, y1)]
        Q.append(P[-1]); X, Y = [p[0] for p in Q], [p[1] for p in Q]; x, y, w, h = min(X), min(Y), max(max(X)-min(X), 1e-3), max(max(Y)-min(Y), 1e-3)
        st = 'verticalLabelPosition=bottom;verticalAlign=top;html=1;shape=mxgraph.basic.polygon;polyCoords=[%s];polyline=1;fillColor=none;strokeColor=%s;strokeWidth=%.3f;' % (','.join('[%.6f,%.6f]' % ((p-x)/w, (q-y)/h) for p, q in Q), color, lw*PT)
        if opacity < 100: st += 'strokeOpacity=%g;' % opacity
        if dash: st += 'dashed=1;fixDash=1;dashPattern=%s;' % ' '.join('%.2f' % (d*PT) for d in dash)
        return self._v('', x*U, y*U, w*U, h*U, st)
    def line(self, x1, y1, x2, y2, **k): return self.poly([(x1, y1), (x2, y2)], **k)
    def polygon(self, pts, fill='#CCCCCC', stroke='none', lw=0.5, opacity=100):
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]; x0, y0, w, h = min(xs), min(ys), max(max(xs)-min(xs), 1e-3), max(max(ys)-min(ys), 1e-3)
        co = '[%s]' % ','.join('[%.4f,%.4f]' % ((a-x0)/w, (b-y0)/h) for a, b in pts)
        st = 'verticalLabelPosition=bottom;verticalAlign=top;html=1;shape=mxgraph.basic.polygon;polyCoords=%s;polyline=0;fillColor=%s;strokeColor=%s;strokeWidth=%.3f;fillOpacity=%g;' % (co, fill, stroke, lw*PT, opacity)
        return self._v('', x0*U, y0*U, w*U, h*U, st)
    def marker(self, x, y, kind='o', size=1.4, fill='#000000', stroke='#000000', lw=0.5):
        """kind o circle, s square, D diamond, ^ v triangles, | tick, x cross. size = full width in mm."""
        s = size; X, Y = (x-s/2)*U, (y-s/2)*U; b = 'fillColor=%s;strokeColor=%s;strokeWidth=%.3f;html=1;' % (fill, stroke, lw*PT)
        if kind == 'x': self.line(x-s/2, y-s/2, x+s/2, y+s/2, color=stroke, lw=lw*1.6); return self.line(x-s/2, y+s/2, x+s/2, y-s/2, color=stroke, lw=lw*1.6)
        if kind == '|': return self.line(x, y-s/2, x, y+s/2, color=stroke, lw=lw*1.6)
        sh = {'o': 'ellipse;', 's': 'rounded=0;', 'D': 'rhombus;', '^': 'triangle;direction=north;', 'v': 'triangle;direction=south;'}[kind]
        return self._v('', X, Y, s*U, s*U, sh+b)
    def panel_label(self, s, x, y, size=9, bold=True): return self.text(s, x, y, size=size, bold=bold, align='left', valign='top')
    def xml(self):
        return ('<mxfile host="app.diagrams.net" type="device"><diagram name="%s" id="%s"><mxGraphModel dx="1000" dy="700" grid="0" gridSize="10" guides="1" tooltips="1" connect="1" arrows="1" fold="1" page="1" pageScale="1" pageWidth="%d" pageHeight="%d" background="#ffffff" math="0" shadow="0"><root><mxCell id="0"/>%s</root></mxGraphModel></diagram></mxfile>' % (html.escape(self.name, True), html.escape(self.name.replace(' ', '_'), True), math.ceil(self.w), math.ceil(self.h), ''.join(self.cells)))
    def save(self, path): open(path, 'w', encoding='utf-8').write(self.xml()); return path
class Axes:
    """Plot area inside a Fig. x, y, w, h in mm; data limits xlim, ylim; xlog/ylog for log axes."""
    def __init__(self, fig, x, y, w, h, xlim, ylim, xlog=False, ylog=False, lw=0.6, frame='box', color='#000000'):
        self.f, self.x, self.y, self.w, self.h, self.xl, self.yl, self.xlog, self.ylog, self.lw, self.c, self.frame = fig, x, y, w, h, xlim, ylim, xlog, ylog, lw, color, frame
    def _t(self, v, lim, log): return (math.log10(v)-math.log10(lim[0]))/(math.log10(lim[1])-math.log10(lim[0])) if log else (v-lim[0])/(lim[1]-lim[0])
    def X(self, v): return self.x+self.w*self._t(v, self.xl, self.xlog)
    def Y(self, v): return self.y+self.h*(1-self._t(v, self.yl, self.ylog))
    def draw_frame(self):
        """Call after the data so that the frame lies on top."""
        if self.frame == 'box': return self.f.rect(self.x, self.y, self.w, self.h, fill='none', lw=self.lw, stroke=self.c)
        self.f.poly([(self.x, self.y), (self.x, self.y+self.h), (self.x+self.w, self.y+self.h)], color=self.c, lw=self.lw)
    def xticks(self, vals, labels=None, size=7, length=1.0, inside=False, minor=(), show=True):
        for v in minor: self.f.line(self.X(v), self.y+self.h, self.X(v), self.y+self.h+(-1 if inside else 1)*length*.6, color=self.c, lw=self.lw)
        for v, s in zip(vals, labels or ['%g' % v for v in vals]):
            self.f.line(self.X(v), self.y+self.h, self.X(v), self.y+self.h+(-1 if inside else 1)*length, color=self.c, lw=self.lw)
            if show: self.f.text(s, self.X(v), self.y+self.h+(0 if inside else length)+0.6, size=size, valign='top', w=None)
    def yticks(self, vals, labels=None, size=7, length=1.0, inside=False, minor=(), show=True, grid=None):
        for v in minor: self.f.line(self.x, self.Y(v), self.x-(-1 if inside else 1)*length*.6, self.Y(v), color=self.c, lw=self.lw)
        for v, s in zip(vals, labels or ['%g' % v for v in vals]):
            if grid: self.f.line(self.x, self.Y(v), self.x+self.w, self.Y(v), color=grid, lw=0.35)
            self.f.line(self.x, self.Y(v), self.x-(-1 if inside else 1)*length, self.Y(v), color=self.c, lw=self.lw)
            if show: self.f.text(s, self.x-(0 if inside else length)-0.7, self.Y(v), size=size, align='right')
    def xlabel(self, s, size=8, off=6.2, **k): self.f.text(s, self.x+self.w/2, self.y+self.h+off, size=size, **k)
    def ylabel(self, s, size=8, off=8.5, **k): self.f.text(s, self.x-off, self.y+self.h/2, size=size, rot=-90, **k)
    def clip(self, xs, ys):
        lo, hi = self.yl; return [(x, min(max(y, lo), hi)) for x, y in zip(xs, ys) if self.xl[0] <= x <= self.xl[1] and y == y]
    def plot(self, xs, ys, **k):
        p = [(self.X(a), self.Y(b)) for a, b in self.clip(xs, ys)]; return self.f.trace(p, **k) if len(p) > 2 else self.f.poly(p, **k)
    def step(self, edges, vals, **k):
        p = []
        for a, b, v in zip(edges[:-1], edges[1:], vals): p += [(a, v), (b, v)]
        return self.plot([q[0] for q in p], [q[1] for q in p], **k)
    def band(self, xs, lo, hi, **k): return self.f.polygon([(self.X(a), self.Y(b)) for a, b in self.clip(xs, lo)]+[(self.X(a), self.Y(b)) for a, b in reversed(self.clip(xs, hi))], **k)
    def points(self, xs, ys, **k):
        for a, b in self.clip(xs, ys): self.f.marker(self.X(a), self.Y(b), **k)
    def hline(self, v, **k): return self.f.line(self.x, self.Y(v), self.x+self.w, self.Y(v), **k)
    def vline(self, v, **k): return self.f.line(self.X(v), self.y, self.X(v), self.y+self.h, **k)
    def errorbar_x(self, y, lo, hi, cap=0.9, **k): self.f.line(self.X(lo), self.Y(y), self.X(hi), self.Y(y), **k); [self.f.line(self.X(v), self.Y(y)-cap/2, self.X(v), self.Y(y)+cap/2, **k) for v in (lo, hi)]
    def errorbar_y(self, x, lo, hi, cap=0.9, **k): self.f.line(self.X(x), self.Y(lo), self.X(x), self.Y(hi), **k); [self.f.line(self.X(x)-cap/2, self.Y(v), self.X(x)+cap/2, self.Y(v), **k) for v in (lo, hi)]
