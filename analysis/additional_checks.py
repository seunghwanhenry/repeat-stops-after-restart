# -*- coding: utf-8 -*-
"""Checks of the return window of machine stops: strata, ordinary ratio, fixed windows, slow states, alarms, groups, break of s_5, pairs of runs, simulations.

Usage:   python additional_checks.py --data raw_data.csv --out FOLDER [--parts 0,1,...,9,10a,10b,10c,11,12] [--boot 2000] [--reps 200]
         Parts can be run one at a time. Each part replaces its own keys in numbers_checks.json and its own checks_*.csv.
Data:    PIADE raw_data.csv (public, Zenodo record 7071747).
Output:  numbers_checks.json (key -> value, lo, hi, definition) and checks_*.csv in --out. If numbers_packaging.json lies in --out, part 0 compares the base values with it.
Needs:   numpy, pandas. All random numbers come from fixed seeds. This script was written independently of packaging_analysis.py and shares no code with it.

Terms.   stop: a row 'downtime'. run: a row 'production' directly after a stop, with adjoining records before and after it (gap below 1 s).
         same / other: the run ends in a stop with the same / a different alarm as the stop before it. Any other end censors the run.
         stratum: UTC calendar day of the restart x alarm of the stop before the run, inside one machine (part 1: shorter clock blocks instead of the day).
         k, e: stop (0/1) and run time of a run in the interval b; k0, e0: the same in the background, 60-300 s. K, E, K0, E0: their sums over a stratum of n runs.
         corrected ratio, Equation (2):  sum (K E0 - sum_i k e0)/n  over  sum (K0 E - sum_i k0 e)/n
         ordinary ratio, Equation (1):   sum w K E0  over  sum w K0 E,  w = 1/(E+E0)
         window W: bins of 2.5 s up to 120 s, numerator and denominator summed over three neighbouring bins (end bins repeated); from the peak below 40 s on, the
         left edge of the first of two bins in a row with a ratio of at most 2. 0: the peak is not above 2. 120: the ratio does not fall to 2 before 120 s.
         A stop is joined if the run before it lasted at most W. Limits: 2.5 and 97.5 percentiles; days drawn with replacement, separately in each machine;
         a day drawn twice counts as two sets of strata. W is held fixed in the limits of counts, MTBF and shares. A limit of null: not finite.
"""
import argparse, json, time
from pathlib import Path
import numpy as np
import pandas as pd

SEED, STEP, TMAX, BG = 20261231, 2.5, 120.0, (60.0, 300.0)
EDGES = np.arange(0, TMAX, STEP); BINS = [(a, a+STEP) for a in EDGES]; EARLY = (EDGES >= 10) & (EDGES < 30)
UNITS = ['s_1', 's_2', 's_3', 's_4', 's_5']
NUM = {}


def rng_for(*key): return np.random.default_rng(np.random.SeedSequence([SEED, *key]))


def put(key, value, definition, ci=None):
    f = lambda v: None if v is None or not np.isfinite(v) else (int(v) if float(v).is_integer() and abs(v) < 1e15 else round(float(v), 5))
    NUM[key] = dict(value=value if isinstance(value, (str, list)) else f(value), lo=f(ci[0]) if ci is not None else None, hi=f(ci[1]) if ci is not None else None, definition=definition)


def pct(x, p=(2.5, 97.5), grid=False):
    """Percentiles. Infinite values (resamples without any background stop) count as larger than all others; a limit that falls among them is infinite (null in the json file).
    grid=True: for windows, a value that occurs is returned, so that limits stay on the grid of the bins."""
    x = np.asarray(x, float); x = np.where(np.isinf(x), 1e300, x)[~np.isnan(x)]
    return tuple(np.inf if v > 1e200 else float(v) for v in np.percentile(x, p, method='nearest' if grid else 'linear')) if len(x) else (np.nan,)*len(p)


def day_draws(n, B, *key): return rng_for(*key).multinomial(n, np.full(n, 1/n), size=B).astype(float)


# ---------------------------------------------------------------- data
def load(path):
    d = pd.read_csv(path, usecols=['equipment_ID', 'alarm', 'type', 'start', 'end', 'elapsed']).sort_values(['equipment_ID', 'start'], kind='stable').reset_index(drop=True)
    d['T'] = d.elapsed/1000.0; d['day'] = (d.start//86400).astype(int); return d


def find_runs(d, slow=False):
    """Runs after a stop. slow=True: production and performance loss in unbroken sequence form one run. 'stop_row' and 'prev_row': rows of the stop after and before the run."""
    x = d[['equipment_ID', 'alarm', 'type', 'start', 'end', 'T', 'day']].copy(); x['first_row'] = x['last_row'] = np.arange(len(x))
    if slow:
        up = x.type.isin(['production', 'performance_loss']); m = x.equipment_ID
        chain = up & up.shift(1, fill_value=False) & (m == m.shift(1)) & ((x.start-x.end.shift(1)).abs() < 1)
        g = x.groupby((~chain).cumsum().values)
        x = g.agg(equipment_ID=('equipment_ID', 'first'), alarm=('alarm', 'first'), type=('type', 'first'), start=('start', 'first'), end=('end', 'last'), T=('T', 'sum'), day=('day', 'first'), first_row=('first_row', 'first'), last_row=('last_row', 'last')).reset_index(drop=True)
    g = x.groupby('equipment_ID'); before, after = g[['alarm', 'type', 'end']].shift(1), g[['alarm', 'type', 'start']].shift(-1)
    up = x.type.isin(['production', 'performance_loss'] if slow else ['production'])
    r = x[up & (before.type == 'downtime') & ((x.start-before.end).abs() < 1) & ((after.start-x.end).abs() < 1)].copy()
    r['prev'] = before.alarm[r.index]; r['next'] = after.alarm[r.index]; stop = after.type[r.index] == 'downtime'
    r['same'] = stop & (r.next == r.prev); r['other'] = stop & (r.next != r.prev); r['prev_row'] = r.first_row-1; r['stop_row'] = r.last_row+1
    return r


def strata(q, hours=24):
    return (q.start.values//(hours*3600)).astype(np.int64)*1000+pd.factorize(q.prev, sort=True)[0]


# ---------------------------------------------------------------- estimators
def day_sums(T, ev, strat, day, bins, kind='corrected'):
    """Numerator and denominator of the ratio per day (rows) and run-time bin (columns). kind: corrected, ordinary, unweighted (corrected without 1/n), selfpairs (weight 1/n, pairs of a run with itself left in)."""
    T = np.asarray(T, float); ev = np.asarray(ev, bool); s, si = np.unique(strat, return_inverse=True); dl, di = np.unique(day, return_inverse=True); m = len(s); ds = np.zeros(m, int); ds[si] = di
    S = lambda v: np.bincount(si, v, m); n = np.bincount(si, minlength=m).astype(float)
    k0 = (ev & (T >= BG[0]) & (T < BG[1])).astype(float); e0 = np.clip(T-BG[0], 0, BG[1]-BG[0]); K0, E0 = S(k0), S(e0); N = np.zeros((len(dl), len(bins))); M = N.copy()
    for j, (a, b) in enumerate(bins):
        k = (ev & (T >= a) & (T < b)).astype(float); e = np.clip(T-a, 0, b-a); K, E = S(k), S(e)
        if kind == 'ordinary': w = np.where(E+E0 > 0, 1/np.maximum(E+E0, 1e-12), 0); x, y = w*K*E0, w*K0*E
        elif kind == 'selfpairs': x, y = K*E0/n, K0*E/n
        else: w = 1/n if kind == 'corrected' else 1.0; x, y = w*(K*E0-S(k*e0)), w*(K0*E-S(k0*e))
        N[:, j] = np.bincount(ds, x, len(dl)); M[:, j] = np.bincount(ds, y, len(dl))
    return N, M


def smooth(x):
    x = np.atleast_2d(x); p = np.concatenate([x[:, :1], x, x[:, -1:]], 1); return p[:, :-2]+p[:, 1:-1]+p[:, 2:]


def windows(N, M, limit=2.0):
    """Window and left edge of the peak bin for each row of summed numerators and denominators."""
    R = smooth(N)/np.maximum(smooth(M), 1e-9); p = np.argmax(R[:, EDGES < 40], 1); low = R <= limit; two = low[:, :-1] & low[:, 1:] & (np.arange(R.shape[1]-1)[None, :] >= p[:, None])
    W = np.where(two.any(1), EDGES[np.argmax(two, 1)], TMAX); return np.where(R[np.arange(len(R)), p] <= limit, 0.0, W), EDGES[p]


def div(x, y):
    """x/y; infinite where y is 0 and x is not, empty where both are 0."""
    with np.errstate(all='ignore'): return np.where(y > 0, x/np.where(y > 0, y, 1), np.where(x > 0, np.inf, np.nan))


def early(N, M): return div(N[..., EARLY].sum(-1), M[..., EARLY].sum(-1))


def shape(N, M):
    """Shape of the ratio after a restart: ratio at 5-10 s over that at 0-5 s, and ratio at 30-60 s over that at 5-10 s."""
    r = lambda a, b: div(N[..., (EDGES >= a) & (EDGES < b)].sum(-1), M[..., (EDGES >= a) & (EDGES < b)].sum(-1))
    with np.errstate(all='ignore'): return r(5, 10)/r(0, 5), r(30, 60)/r(5, 10)


def estimate(T, ev, strat, day, B, key, kind='corrected'):
    """Ratio at 10-30 s (bins summed) and window, both with day-resampling limits."""
    N, M = day_sums(T, ev, strat, day, BINS, kind); C = day_draws(len(N), B, *key); n, m = C@N, C@M
    return dict(ratio=float(early(N.sum(0), M.sum(0))), ratio_ci=pct(early(n, m)), window=windows(N.sum(0), M.sum(0))[0][0], window_ci=pct(windows(n, m)[0], grid=True), N=N, M=M, n=n, m=m)


def share(num, den, day, B, key):
    """Share sum(num)/sum(den) with day-resampling limits."""
    di = np.unique(day, return_inverse=True)[1]; x, y = np.bincount(di, num.astype(float)), np.bincount(di, den.astype(float)); C = day_draws(len(x), B, *key)
    with np.errstate(all='ignore'): return x.sum()/y.sum(), pct((C@x)/(C@y))


def save(a, name, rows): pd.DataFrame(rows).round(4).to_csv(a.out/name, index=False)


# ---------------------------------------------------------------- parts
def part0(D, R, W, a):
    """Base values, for comparison with the paper."""
    ref = json.loads((a.out/'numbers_packaging.json').read_text(encoding='utf-8')) if (a.out/'numbers_packaging.json').exists() else {}; bad = 0
    def chk(k, v):
        nonlocal bad
        if k in ref: ok = abs(ref[k]['value']-v) < 6e-5*max(1, abs(v)); bad += not ok; print('' if ok else f'  MISMATCH {k}: {ref[k]["value"]} there, {v} here', end='' if ok else '\n')
    put('base.runs.all', len(R), 'runs directly after a stop with adjoining records on both sides'); chk('runs.all', len(R))
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]; put(f'base.runs.{u}', len(q), 'the same, one machine'); chk(f'runs.{u}', len(q))
        for ev in ('same', 'other'):
            z = estimate(q['T'], q[ev], strata(q), q.day, a.boot, (0, iu)); put(f'base.ratio_10_30.{ev}.{u}', z['ratio'], f'corrected ratio at 10-30 s, {ev} alarm, strata of one day', z['ratio_ci']); chk(f'ratio_10_30.{ev}.{u}', z['ratio'])
            if ev == 'same':
                put(f'base.window.{u}', z['window'], 'window (s), strata of one day', z['window_ci']); chk(f'window_s.{u}', z['window']); put(f'base.peak_bin.{u}', windows(z['N'].sum(0), z['M'].sum(0))[1][0], 'left edge of the bin with the highest smoothed same-alarm ratio (s), strata of one day', pct(windows(z['n'], z['m'])[1], grid=True))
                v, b = shape(z['N'].sum(0), z['M'].sum(0)), shape(z['n'], z['m']); put(f'base.rise.{u}', v[0], 'same-alarm ratio at 5-10 s over that at 0-5 s, strata of one day', pct(b[0])); put(f'base.fall.{u}', v[1], 'same-alarm ratio at 30-60 s over that at 5-10 s, strata of one day', pct(b[1]))
    put('base.mismatches_with_paper', bad, 'base values that differ from numbers_packaging.json by more than rounding')


def part1(D, R, W, a):
    """Strata of 1 h and of 30 min."""
    rows = []; oth = []
    for i, (lab, h) in enumerate([('strata of 1 h', 1), ('strata of 30 min', .5)]):
        for iu, u in enumerate(UNITS):
            q = R[R.equipment_ID == u]; st = strata(q, h); z = estimate(q['T'], q.same, st, q.day, a.boot, (1, i, iu)); y = estimate(q['T'], q.other, st, q.day, a.boot, (1, i, iu)); k = f'strata.{"1h" if h == 1 else "30min"}'
            pk = windows(z['N'].sum(0), z['M'].sum(0))[1][0]; rows.append(dict(unit=u, setting=lab, window_s=z['window'], lo=z['window_ci'][0], hi=z['window_ci'][1], ratio_same_10_30=z['ratio'], ratio_lo=z['ratio_ci'][0], ratio_hi=z['ratio_ci'][1]))
            oth.append(dict(unit=u, setting=lab, ratio_other_10_30=y['ratio'], ratio_lo=y['ratio_ci'][0], ratio_hi=y['ratio_ci'][1], peak_bin_left_s=pk, runs_per_stratum=len(q)/len(np.unique(st)), strata_with_one_run=np.mean(np.unique(st, return_counts=True)[1] == 1)))
            put(f'{k}.ratio_same.{u}', z['ratio'], f'corrected ratio at 10-30 s, same alarm, {lab} (clock blocks, UTC)', z['ratio_ci']); put(f'{k}.ratio_other.{u}', y['ratio'], f'corrected ratio at 10-30 s, other alarm, {lab}', y['ratio_ci'])
            put(f'{k}.window.{u}', z['window'], f'window (s), {lab}', z['window_ci']); put(f'{k}.peak_bin.{u}', pk, f'left edge of the bin with the highest same-alarm ratio (s), {lab}')
            put(f'{k}.runs_per_stratum.{u}', oth[-1]['runs_per_stratum'], f'mean number of runs per stratum, {lab}')
    save(a, 'checks_strata.csv', rows); save(a, 'checks_strata_other.csv', oth)


def part2(D, R, W, a):
    """Ordinary ratio, Equation (1)."""
    rows = []; tot = {}
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]
        for ev in ('same', 'other'):
            for how, bins in (('one bin of 20 s', [(10.0, 30.0)]), ('2.5-s bins summed', BINS)):
                N, M = day_sums(q['T'], q[ev], strata(q), q.day, bins, 'ordinary'); C = day_draws(len(N), a.boot, 2, iu); n, m = C@N, C@M; j = np.ones(1, bool) if len(bins) == 1 else EARLY; x = [N[:, j].sum(), M[:, j].sum(), n[:, j].sum(1), m[:, j].sum(1)]
                k = 'one_bin' if len(bins) == 1 else 'bins_summed'; ci = pct(x[2]/x[3]); put(f'ordinary.{k}.{ev}.{u}', x[0]/x[1], f'ordinary ratio, Equation (1), 10-30 s, {ev} alarm, {how} (the weight w depends on the length of the interval, so the two versions differ)', ci); r = dict(unit=u, alarm=ev, how=how, ratio_ordinary=x[0]/x[1], lo=ci[0], hi=ci[1], window_ordinary_s=np.nan, window_lo=np.nan, window_hi=np.nan)
                t = tot.setdefault((ev, how, k), [0, 0, 0, 0]); tot[ev, how, k] = [p+v for p, v in zip(t, x)]
                if ev == 'same' and len(bins) > 1: w = windows(N.sum(0), M.sum(0))[0][0]; wc = pct(windows(n, m)[0], grid=True); put(f'ordinary.window.{u}', w, 'window (s) by the same rule from the ordinary ratio', wc); r.update(window_ordinary_s=w, window_lo=wc[0], window_hi=wc[1])
                rows.append(r)
    for (ev, how, k), x in tot.items(): ci = pct(x[2]/x[3]); put(f'ordinary.{k}.{ev}.all', x[0]/x[1], f'ordinary ratio, 10-30 s, {ev} alarm, {how}, five machines together', ci); rows.append(dict(unit='all', alarm=ev, how=how, ratio_ordinary=x[0]/x[1], lo=ci[0], hi=ci[1]))
    save(a, 'checks_ordinary.csv', rows)


def daily(D, u):
    d = D[D.equipment_ID == u]; dl, di = np.unique(d.day, return_inverse=True); S = lambda v: np.bincount(di, np.asarray(v, float), len(dl)); stop = (d.type == 'downtime').values; T = d['T'].values
    return d, S, dict(n=S(stop), prod=S(np.where(d.type == 'production', T, 0))/60, slow=S(np.where(d.type == 'performance_loss', T, 0))/60, stop=S(np.where(stop, T, 0))/60, n3=S(stop & (T >= 180)), short=S(np.where(stop & (T < 180), T, 0))/60)


def joined(d, S, q, w): x = np.zeros(len(d)); pos = q.stop_row.values[(q.same & (q['T'] <= w)).values]-d.index[0]; x[pos] = 1; return S(x)


def part3(D, R, W, a):
    """Joining within fixed windows."""
    rows = []
    for iu, u in enumerate(UNITS):
        d, S, V = daily(D, u); q = R[R.equipment_ID == u]; C = day_draws(len(V['n']), a.boot, 3, iu); n = V['n'].sum(); P = V['prod'].sum(); nb = C@V['n']; Pb = C@V['prod']
        for lab, w in [('every stop', -1.0), ('estimated window', W[u])]+[(f'fixed {w} s', float(w)) for w in (10, 30, 60, 180)]:
            J = joined(d, S, q, w); ev = n-J.sum(); eb = nb-C@J; g = pct(100*(nb/eb-1)); mt = pct(Pb/eb); k = lab.replace(' ', '_'); rows.append(dict(unit=u, rule=lab, window_s=max(w, 0), events=int(ev), mtbf_min=P/ev, mtbf_lo=mt[0], mtbf_hi=mt[1], gain_pct=100*(n/ev-1), gain_lo=g[0], gain_hi=g[1]))
            put(f'join.events.{k}.{u}', ev, f'events, {lab}'+('' if w < 0 else ': same-alarm stops after a run of at most this length joined')); put(f'join.mtbf_min.{k}.{u}', P/ev, f'MTBF (min), production time over events, {lab}', mt); put(f'join.gain_pct.{k}.{u}', 100*(n/ev-1), f'MTBF against that of every stop (% more), {lab}', g)
    save(a, 'checks_joining.csv', rows)


def part4(D, R, W, a):
    """Performance loss counted as running time."""
    rows = []; RS = find_runs(D, slow=True)
    for iu, u in enumerate(UNITS):
        d, S, V = daily(D, u); q = R[R.equipment_ID == u]; s = RS[RS.equipment_ID == u]; C = day_draws(len(V['n']), a.boot, 4, iu); up = V['prod']+V['slow']; ws = estimate(s['T'], s.same, strata(s), s.day, a.boot, (4, 9, iu)); n = V['n']
        cases = {'every': ('every stop', n, up), 'joined': ('stops joined within the window of the paper, run time with performance loss', n-joined(d, S, s, W[u]), up), 'joined_own_window': ('the same with the window estimated from such runs', n-joined(d, S, s, ws['window']), up),
                 'joined_as_in_paper': ('joined exactly as in the paper (runs of production only)', n-joined(d, S, q, W[u]), up), 'three_min': ('stops of at least 3 min, shorter stops as run time', V['n3'], up+V['short'])}
        base = up.sum()/n.sum(); bb = (C@up)/(C@n); put(f'slow.window.{u}', ws['window'], 'window (s) if production and performance loss in unbroken sequence form one run', ws['window_ci']); put(f'slow.share_of_stops_with_restart.{u}', len(s)/n.sum(), 'share of stops followed directly by such a run'); put(f'slow.share_of_stops_with_production.{u}', len(q)/n.sum(), 'share of stops followed directly by a run of production (the runs of the paper)')
        put(f'slow.longer_pct.{u}', 100*(base/(V['prod'].sum()/n.sum())-1), 'MTBF of every stop with performance loss as run time against production only (% more)', pct(100*((C@up)/(C@V['prod'])-1)))
        for k, (lab, ev, t) in cases.items():
            v = t.sum()/ev.sum(); b = (C@t)/(C@ev); ci = pct(b); g = pct(100*(b/bb-1)); put(f'slow.mtbf_min.{k}.{u}', v, f'MTBF (min), performance loss as run time, {lab}', ci); put(f'slow.gain_pct.{k}.{u}', 100*(v/base-1), f'against every stop (% more), performance loss as run time, {lab}', g); rows.append(dict(unit=u, counting=k, events=int(ev.sum()), window_s={'joined': W[u], 'joined_own_window': ws['window'], 'joined_as_in_paper': W[u]}.get(k, np.nan), mtbf_min=v, lo=ci[0], hi=ci[1], gain_pct=100*(v/base-1), gain_lo=g[0], gain_hi=g[1]))
    save(a, 'checks_slow.csv', rows)


def part5(D, R, W, a):
    """Ratio, window and share of restarts that hold by alarm."""
    rows = []
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]; vc = q.prev.value_counts()
        for r_, (al, c) in enumerate(vc.items()):
            if c < 1000 and r_ >= 3: break
            y = q[q.prev == al]; z = estimate(y['T'], y.same, strata(y), y.day, a.boot, (5, iu, r_)); back = (y.same & (y['T'] <= W[u])).values; h, hc = share(~back, np.ones(len(y)), y.day, a.boot, (5, iu, r_, 1)); k0 = int((y.same & (y['T'] >= 60) & (y['T'] < 300)).sum())
            rows.append(dict(unit=u, alarm=al, runs=c, days=y.day.nunique(), same_stops_10_30s=int((y.same & (y['T'] >= 10) & (y['T'] < 30)).sum()), same_stops_60_300s=k0, ratio_same_10_30=z['ratio'], ratio_lo=z['ratio_ci'][0], ratio_hi=z['ratio_ci'][1], window_s=z['window'], window_lo=z['window_ci'][0], window_hi=z['window_ci'][1], machine_window_s=W[u], share_holds=h, hold_lo=hc[0], hold_hi=hc[1]))
            put(f'alarm.ratio.{u}.{al}', z['ratio'], 'corrected same-alarm ratio at 10-30 s, runs after this alarm'+('' if np.isfinite(z['ratio_ci'][1]) else f' (no upper limit: only {k0} same-alarm stops at 60-300 s, so many resamples hold none)'), z['ratio_ci']); put(f'alarm.window.{u}.{al}', z['window'], 'window (s), runs after this alarm (120: not below 2 before 120 s)', z['window_ci']); put(f'alarm.holds.{u}.{al}', h, 'share of restarts not followed by the same alarm within the window of the machine', hc)
    save(a, 'checks_alarms.csv', rows)


def part6(D, R, W, a):
    """Early repeat stops in strata without background time."""
    rows = []; tot = np.zeros(2)
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]; st = np.unique(strata(q), return_inverse=True)[1]; e0 = np.bincount(st, np.clip(q['T'].values-60, 0, 240)); zero = e0[st] == 0; x = (q.same & (q['T'] <= W[u])).values; v, ci = share(x & zero, x, q.day, a.boot, (6, iu)); tot += [(x & zero).sum(), x.sum()]
        put(f'nobackground.share_of_early_repeats.{u}', v, 'share of the same-alarm stops within W that lie in strata in which no run reaches 60 s (no weight in the corrected ratio)', ci); put(f'nobackground.early_repeats.{u}', (x & zero).sum(), 'their number'); put(f'nobackground.share_of_strata.{u}', (e0 == 0).mean(), 'share of strata in which no run reaches 60 s')
        rows.append(dict(unit=u, alarm='all', early_repeats=x.sum(), in_strata_without_background=(x & zero).sum(), share=v, lo=ci[0], hi=ci[1]))
        if u == 's_1':
            m = (q.prev == 'A_066').values; v, ci = share(x & zero & m, x & m, q.day, a.boot, (6, 9)); put('nobackground.share_of_early_repeats.s_1.A_066', v, 'the same share for the stops of A_066 in s_1', ci); put('nobackground.early_repeats.s_1.A_066', (x & zero & m).sum(), 'number of such stops of A_066 in s_1'); y, yc = share(x & zero & m, x & zero, q.day, a.boot, (6, 10)); put('nobackground.A_066_share_in_s_1', y, 'share of A_066 among all early repeats of s_1 in strata without background', yc)
            rows.append(dict(unit=u, alarm='A_066', early_repeats=(x & m).sum(), in_strata_without_background=(x & zero & m).sum(), share=v, lo=ci[0], hi=ci[1]))
    put('nobackground.share_of_early_repeats.all', tot[0]/tot[1], 'the same share, five machines together'); rows.append(dict(unit='all', alarm='all', early_repeats=tot[1], in_strata_without_background=tot[0], share=tot[0]/tot[1])); save(a, 'checks_zero_strata.csv', rows)


GROUPS = {'found on first half, applied to second': 'A_002 A_003 A_005 A_008 A_010 A_017 A_020 A_026'.split(), 'found on second half, applied to first': 'A_002 A_003 A_005 A_008 A_010 A_017 A_020'.split()}   # groups of the paper, pairs_group_members.csv


def part7(D, R, W, a, draws=200):
    """Random groups of alarms as control for the alarm groups of s_4."""
    q = R[R.equipment_ID == 's_4']; days = np.sort(q.day.unique()); first = q.day.isin(days[:len(days)//2]); rows = []
    for i, (lab, G) in enumerate(GROUPS.items()):
        qf, qa = (q[first], q[~first]) if i == 0 else (q[~first], q[first]); d = 'h2' if i == 0 else 'h1'; f = qf.prev.value_counts(); f = f.sort_index()
        def ratio(g, B=0):
            inside = (qa.prev.isin(g) & qa.next.isin(g) & qa.other); N, M = day_sums(qa['T'], qa.other & ~inside, strata(qa), qa.day, [(10.0, 30.0)]); ci = (np.nan, np.nan)
            if B: C = day_draws(len(N), B, 7, i); ci = pct((C@N)/(C@M))
            return N.sum()/M.sum(), inside.sum()/qa.other.sum(), ci
        s, g = ratio([], a.boot), ratio(G, a.boot); rg = rng_for(7, i, 1); v = np.array([ratio(list(rg.choice(f.index.values, len(G), replace=False, p=f.values/f.sum())))[:2] for _ in range(draws)]); m, lo, hi = pct(v[:, 0], (50, 5, 95)); below = (v[:, 0] <= g[0]).mean()
        put(f'randomgroups.separate.{d}', s[0], f'other-alarm ratio at 10-30 s in s_4, separate alarms; {lab}', s[2]); put(f'randomgroups.found_group.{d}', g[0], f'the same with the group of the paper treated as one alarm; {lab}', g[2]); put(f'randomgroups.random_median.{d}', m, f'the same with random groups of {len(G)} alarms, drawn without replacement with probability proportional to the number of runs after the alarm in the half in which the group was found; median of {draws} draws, lo and hi: 5th and 95th percentiles', (lo, hi)); put(f'randomgroups.share_of_draws_at_or_below_found.{d}', below, 'share of random groups with a ratio not above that of the group of the paper')
        rows += [dict(direction=lab, treatment=t, group_size=k, ratio_other_10_30=x, lo=c[0], hi=c[1], share_of_other_stops_inside=w) for t, k, x, c, w in (('separate alarms', 0, s[0], s[2], 0), ('group of the paper', len(G), g[0], g[2], g[1]), (f'random groups (median of {draws}, 5th-95th percentile)', len(G), m, (lo, hi), np.median(v[:, 1])))]
    save(a, 'checks_groups.csv', rows)


def part8(D, R, W, a):
    """s_5 before and after the longest break in its record."""
    day = lambda x: str(pd.Timestamp(int(x)*86400, unit='s').date()); dl = np.sort(D.day[D.equipment_ID == 's_5'].unique()); i = int(np.argmax(np.diff(dl))); last, nxt = dl[i], dl[i+1]; q = R[R.equipment_ID == 's_5']; rows = []
    put('s5.last_day_before_break', day(last), 'last day with records before the longest break in the log of s_5'); put('s5.first_day_after_break', day(nxt), 'first day with records after it'); put('s5.days_without_records', nxt-last-1, 'days without any record between them')
    for ip, (per, y) in enumerate((('before', q[q.day <= last]), ('after', q[q.day >= nxt]))):
        put(f's5.share_of_runs_after_A_101.{per}', (y.prev == 'A_101').mean(), f'share of the runs that follow A_101, {per} the break')
        for ia, (al, z) in enumerate((('all', y), ('A_101', y[y.prev == 'A_101']), ('all_but_A_101', y[y.prev != 'A_101']))):
            e = estimate(z['T'], z.same, strata(z), z.day, a.boot, (8, ip, ia)); t = z['T'].values; r = [60*(z.same.values & (t >= p) & (t < s)).sum()/np.clip(t-p, 0, s-p).sum() for p, s in ((10, 30), (60, 300))]
            put(f's5.ratio.{al}.{per}', e['ratio'], f'corrected same-alarm ratio at 10-30 s in s_5, {per} the break, runs: {al}', e['ratio_ci']); put(f's5.window.{al}.{per}', e['window'], f'window (s) in s_5, {per} the break, runs: {al}', e['window_ci']); put(f's5.rate_10_30.{al}.{per}', r[0], f'same-alarm stops per min of run time at 10-30 s, {per} the break, runs: {al}'); put(f's5.rate_60_300.{al}.{per}', r[1], f'the same at 60-300 s')
            rows.append(dict(period=per, alarm=al, days=z.day.nunique(), runs=len(z), ratio_same_10_30=e['ratio'], ratio_lo=e['ratio_ci'][0], ratio_hi=e['ratio_ci'][1], window_s=e['window'], window_lo=e['window_ci'][0], window_hi=e['window_ci'][1], rate_10_30_per_min=r[0], rate_60_300_per_min=r[1]))
    save(a, 'checks_s5.csv', rows)


def part9(D, R, W, a, near=4):
    """Corrected ratio at 10-30 s from pairs of runs at a given distance within the stratum (order of the restarts)."""
    rows = []; labs = ['all pairs', 'neighbours', '2-4 apart', '5 or more apart']; keys = ['all', 'neighbours', '2_to_4', '5_or_more']
    for ie, ev in enumerate(('same', 'other')):
        tot = None
        for iu, u in enumerate(UNITS):
            q = R[R.equipment_ID == u]; st = strata(q); o = np.lexsort((q.start.values, st)); T = q['T'].values[o]; x = q[ev].values[o]; si = np.unique(st[o], return_inverse=True)[1]; di = np.unique(q.day.values[o], return_inverse=True)[1]; nd = di.max()+1; n = np.bincount(si).astype(float)
            k, e, k0, e0 = (x & (T >= 10) & (T < 30)).astype(float), np.clip(T-10, 0, 20), (x & (T >= 60) & (T < 300)).astype(float), np.clip(T-60, 0, 240); A = np.zeros((4, 2, nd)); A[0] = [v[:, 0] for v in day_sums(T, x, si, di, [(10.0, 30.0)])]
            for l in range(1, near+1):
                i = np.arange(len(T)-l); i = i[si[i] == si[i+l]]; j = i+l; w = 1/n[si[i]]; c = 1 if l == 1 else 2; A[c, 0] += np.bincount(di[i], w*(k[i]*e0[j]+k[j]*e0[i]), nd); A[c, 1] += np.bincount(di[i], w*(e[i]*k0[j]+e[j]*k0[i]), nd)
            A[3] = A[0]-A[1]-A[2]; C = day_draws(nd, a.boot, 9, ie, iu); b = A@C.T; s = A.sum(2); tot = (s, b) if tot is None else (tot[0]+s, tot[1]+b)
            for c in range(4): ci = pct(b[c, 0]/b[c, 1]); put(f'pairs_of_runs.{ev}.{keys[c]}.{u}', s[c, 0]/s[c, 1], f'corrected ratio at 10-30 s, {ev} alarm, {labs[c]} within the stratum', ci); rows.append(dict(unit=u, alarm=ev, pairs=labs[c], ratio=s[c, 0]/s[c, 1], lo=ci[0], hi=ci[1]))
        for c in range(4): s, b = tot; ci = pct(b[c, 0]/b[c, 1]); put(f'pairs_of_runs.{ev}.{keys[c]}.all', s[c, 0]/s[c, 1], f'corrected ratio at 10-30 s, {ev} alarm, {labs[c]} within the stratum, five machines together', ci); rows.append(dict(unit='all', alarm=ev, pairs=labs[c], ratio=s[c, 0]/s[c, 1], lo=ci[0], hi=ci[1]))
    save(a, 'checks_pairs.csv', rows)


# ---- simulations
def sim_fixed_day(hours, S, rng, rho=5.0, cut=30.0, mean=.1/60, stop=60.0):
    """S strata of one alarm. Rate gamma with mean 0.1 per min and coefficient of variation 1; rho times that rate in the first 30 s of a run. Stops last 60 s on average (exponential).
    Runs start until the day is over; the run in progress is completed. Returns corrected ratio, ordinary ratio (one bin, 10-30 s), mean runs per stratum."""
    th = np.maximum(mean*rng.gamma(1.0, 1.0, S), 1e-9); t = np.zeros(S); Z = np.zeros((7, S)); on = np.arange(S); L = hours*3600
    while len(on):
        H = rng.exponential(1.0, len(on)); r = th[on]; c = r*rho*cut; T = np.where(H < c, H/(r*rho), cut+(H-c)/r); k = ((T >= 10) & (T < 30)).astype(float); e = np.clip(T-10, 0, 20); k0 = ((T >= 60) & (T < 300)).astype(float); e0 = np.clip(T-60, 0, 240)
        Z[:, on] += [k, e, k0, e0, k*e0, k0*e, np.ones(len(on))]; t[on] += T+rng.exponential(stop, len(on)); on = on[t[on] < L]
    K, E, K0, E0, s1, s2, n = Z; w = np.where(E+E0 > 0, 1/np.maximum(E+E0, 1e-12), 0); return ((K*E0-s1)/n).sum()/((K0*E-s2)/n).sum(), (w*K*E0).sum()/(w*K0*E).sum(), n.mean()


def sim_bad_spells(rng, bad, gap, days=300, hours=8, high=1/60, low=1/1200):
    """One alarm, no effect of the restart. Its rate is 1 per min in bad spells and 1 per 20 min otherwise; lengths of spells and of the gaps between them are exponential with means bad and gap (s). Stops take no time. Returns run time, start of the run, day."""
    T, S0, DY = [], [], []; L = hours*3600; end = L+7200
    for d in range(days):
        m = int(4*end/(bad+gap))+20; s = np.empty(2*m); first_bad = rng.random() < bad/(bad+gap); s[0::2] = rng.exponential(bad if first_bad else gap, m); s[1::2] = rng.exponential(gap if first_bad else bad, m); x = np.r_[0, np.cumsum(s)]; r = np.where((np.arange(2*m) % 2 == 0) == first_bad, high, low)
        A = np.r_[0, np.cumsum(s*r)]; top = np.interp(end, x, A); ev = np.interp(np.sort(rng.random(rng.poisson(top)))*top, A, x); z = np.r_[0, ev]; keep = z[:-1] < L; T.append(np.diff(z)[keep]); S0.append(z[:-1][keep]); DY.append(np.full(keep.sum(), d))
    return np.concatenate(T), np.concatenate(S0), np.concatenate(DY)


def sim_fixed_n(n, runs, rate, b, rng):
    """Strata of exactly n runs with one constant stop rate (per s). Only strata with a stop before 300 s matter; the other runs of such a stratum pass 300 s. Returns ordinary, self-pairs left in with weight 1/n, corrected."""
    S = runs//n; p = 1-np.exp(-rate*300); pos = np.flatnonzero(rng.random(S*n) < p); T = -np.log1p(-rng.random(len(pos))*p)/rate; h = b[1]-b[0]; s, si = np.unique(pos//n, return_inverse=True); c = lambda v: np.bincount(si, v, len(s))
    k = ((T >= b[0]) & (T < b[1])).astype(float); e = np.clip(T-b[0], 0, h); k0 = ((T >= 60) & (T < 300)).astype(float); e0 = np.clip(T-60, 0, 240); q = n-np.bincount(si); K, K0, E, E0 = c(k), c(k0), c(e)+q*h, c(e0)+q*240.0; w = np.where(E+E0 > 0, 1/np.maximum(E+E0, 1e-12), 0)
    return (w*K*E0).sum()/(w*K0*E).sum(), (K*E0).sum()/(K0*E).sum(), (K*E0-c(k*e0)).sum()/(K0*E-c(k0*e)).sum()


def rare_limit(n, h, B=240.0): return (n-1)*B*np.log(1+h/((n-1)*(B+h)))/(n*h*np.log(n*(B+h)/(n*h+(n-1)*B)))     # ordinary ratio for rare stops and an interval b of length h that ends at or before 60 s


def collector(a, sim):
    rows = []; note = f'median of {a.reps} simulated logs; lo and hi: 5th and 95th percentiles'
    def out(setting, quantity, v, key, text): m, lo, hi = pct(v, (50, 5, 95), grid='(s)' in quantity); put(key, m, f'{text}; {note}', (lo, hi)); rows.append(dict(simulation=sim, setting=setting, quantity=quantity, median=m, p5=lo, p95=hi))
    return rows, out


def part10a(D, R, W, a):
    """Simulation (a): fixed day length, true ratio 5 in the first 30 s."""
    rows, out = collector(a, 'a')
    for i, (h, lab) in enumerate(((.44, 4), (1.05, 8), (2.3, 16), (8.0, 54))):
        Z = np.array([sim_fixed_day(h, 2500, rng_for(10, 1, i, r)) for r in range(a.reps)]); s = f'about {lab} runs per stratum (days of {h} h)'; t = f'fixed day length of {h} h, 2,500 strata, true ratio 5 in the first 30 s'
        out(s, 'corrected ratio', Z[:, 0], f'sim_a.corrected.{lab}_runs', f'corrected ratio at 10-30 s, {t}'); out(s, 'ordinary ratio', Z[:, 1], f'sim_a.ordinary.{lab}_runs', f'ordinary ratio at 10-30 s, {t}'); out(s, 'runs per stratum', Z[:, 2], f'sim_a.runs_per_stratum.{lab}_runs', f'mean number of runs per stratum, {t}')
    save(a, 'checks_sim_fixed_day.csv', rows)


def part10b(D, R, W, a):
    """Simulation (b): bad spells without any effect of the restart."""
    rows, out = collector(a, 'b')
    for i, (bad, gap) in enumerate(((600, 6000), (180, 3600))):
        o = {h: [] for h in (24, 4, 1, .5)}
        for r in range(a.reps):
            T, s0, dy = sim_bad_spells(rng_for(10, 2, i, r), bad, gap)
            for h in o: N, M = day_sums(T, np.ones(len(T), bool), dy*1000+(s0//(h*3600)).astype(int), np.zeros(len(T), int), BINS); w, pk = windows(N, M); x, y = shape(N, M); o[h].append((early(N, M)[0], w[0], pk[0], x[0], y[0], len(T)))
        for h, v in o.items():
            v = np.array(v, float); hl = {24: '1 day', 4: '4 h', 1: '1 h', .5: '30 min'}[h]; k = f'{bad//60}min_per_{gap//60}min.{hl.replace(" ", "")}'; s = f'bad spells of {bad//60} min on average, {gap//60} min apart on average; strata of {hl}'; t = f'no effect of the restart, 1 stop per min in bad spells and 1 per 20 min otherwise, 300 days of 8 h; {s}'
            for c, (q_, n_, d_) in enumerate((('corrected ratio', 'ratio', 'corrected ratio at 10-30 s'), ('window (s)', 'window', 'window (s)'), ('left edge of the peak bin (s)', 'peak_bin', 'left edge of the bin with the highest smoothed ratio (s)'), ('ratio at 5-10 s over 0-5 s', 'rise', 'ratio at 5-10 s over that at 0-5 s'), ('ratio at 30-60 s over 5-10 s', 'fall', 'ratio at 30-60 s over that at 5-10 s'))): out(s, q_, v[:, c], f'sim_b.{n_}.{k}', f'{d_}, {t}')
            for q_, n_, x in (('share of logs with a window above 0', 'share_with_window', v[:, 1] > 0), ('share of logs whose peak bin begins at 5 s or later', 'share_peak_from_5s', v[:, 2] >= 5)): put(f'sim_b.{n_}.{k}', x.mean(), f'{q_} ({a.reps} logs), {t}'); rows.append(dict(simulation='b', setting=s, quantity=q_, median=x.mean()))
    save(a, 'checks_sim_bad_spells.csv', rows)


def part10c(D, R, W, a):
    """Simulation (c): strata of fixed size, true ratio 1."""
    rows, out = collector(a, 'c')
    for i, n in enumerate((2, 4, 8, 16)):
        f = 1/(n*np.log(n/(n-1))); put(f'sim_c.formula.n{n}', f, '1/[n ln(n/(n-1))], ordinary ratio for rare stops and a short interval b when the true ratio is 1'); put(f'sim_c.n_minus_1_over_n.n{n}', (n-1)/n, '(n-1)/n'); rows += [dict(simulation='c', setting=f'n = {n}', quantity='1/[n ln(n/(n-1))]', median=f), dict(simulation='c', setting=f'n = {n}', quantity='(n-1)/n', median=(n-1)/n)]
        for j, (lab, rate, b, runs) in enumerate((('rare', .005/60, (10.0, 12.5), 4_000_000), ('rare_20s', .005/60, (10.0, 30.0), 1_000_000), ('frequent', .05/60, (10.0, 12.5), 400_000))):
            Z = np.array([sim_fixed_n(n, runs, rate, b, rng_for(10, 3, i, j, r)) for r in range(a.reps)]); s = f'n = {n}, {rate*60:g} stops per min, b = {b[0]:g}-{b[1]:g} s'; t = f'strata of exactly n = {n} runs, constant rate of {rate*60:g} per min, b = {b[0]:g}-{b[1]:g} s, {runs:,} runs per log, true ratio 1'
            out(s, 'ordinary ratio', Z[:, 0], f'sim_c.ordinary.{lab}.n{n}', f'ordinary ratio, {t}'); out(s, 'weight 1/n, pairs of a run with itself left in', Z[:, 1], f'sim_c.selfpairs.{lab}.n{n}', f'Equation (2) with the pairs i = j left in, {t}'); out(s, 'corrected ratio', Z[:, 2], f'sim_c.corrected.{lab}.n{n}', f'corrected ratio, {t}')
            if lab != 'frequent': put(f'sim_c.rare_limit.{lab}.n{n}', rare_limit(n, b[1]-b[0]), f'ordinary ratio for rare stops with this length of b (integral), {t}'); rows.append(dict(simulation='c', setting=s, quantity='rare-stop limit for this b', median=rare_limit(n, b[1]-b[0])))
    save(a, 'checks_sim_fixed_n.csv', rows)


def part11(D, R, W, a):
    """Share of restarts that hold after a first stop and after a returned stop."""
    ref = json.loads((a.out/'numbers_packaging.json').read_text(encoding='utf-8')) if (a.out/'numbers_packaging.json').exists() else {}; rows = []; tot = {}
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]; back = (q.same & (q['T'] <= W[u])).values; ret = np.isin(q.prev_row.values, q.stop_row.values[back])
        for i, (k, m, p) in enumerate((('first', ~ret, 'hold.first'), ('after_return', ret, 'hold.after_return'))):
            v, ci = share(~back[m], np.ones(m.sum()), q.day.values[m], a.boot, (11, iu, i)); r = ref.get(f'{p}.{u}', {}).get('value'); put(f'hold.{k}.{u}', v, 'share of restarts not followed by the same alarm within W, '+('after a stop that was not joined to the one before it' if i == 0 else 'after a stop that was itself joined'), ci); rows.append(dict(unit=u, after=k, restarts=int(m.sum()), share_holds=v, lo=ci[0], hi=ci[1], numbers_packaging=r)); t = tot.setdefault(k, [0, 0]); tot[k] = [t[0]+(~back[m]).sum(), t[1]+m.sum()]
    for k, t in tot.items(): put(f'hold.{k}.all', t[0]/t[1], 'the same, five machines together'); rows.append(dict(unit='all', after=k, restarts=int(t[1]), share_holds=t[0]/t[1]))
    save(a, 'checks_hold.csv', rows)


def part12(D, R, W, a):
    """Further numbers: ratio without the weight 1/n, cut runs after A_066, stops per event, other joining rules, limits of W."""
    rows = []; add = lambda u, q_, v, ci=(np.nan, np.nan): rows.append(dict(unit=u, quantity=q_, value=v, lo=ci[0], hi=ci[1]))
    for iu, u in enumerate(UNITS):
        q = R[R.equipment_ID == u]; N, M = day_sums(q['T'], q.same, strata(q), q.day, [(10.0, 30.0)], 'unweighted'); A, B = day_sums(q['T'], q.same, strata(q), q.day, [(10.0, 30.0)]); C = day_draws(len(N), a.boot, 12, iu); x = (C@N/(C@M)).ravel(); y = (C@A/(C@B)).ravel()
        put(f'extra.ratio_without_weight.{u}', N.sum()/M.sum(), 'same-alarm ratio at 10-30 s over pairs of different runs without the factor 1/n', pct(x)); put(f'extra.ratio_without_over_with_weight.{u}', N.sum()/M.sum()/(A.sum()/B.sum()), 'that ratio over the corrected ratio (1 if the ratio is common to all strata)', pct(x/y)); add(u, 'ratio without the factor 1/n', N.sum()/M.sum(), pct(x)); add(u, 'quotient without / with the factor 1/n', N.sum()/M.sum()/(A.sum()/B.sum()), pct(x/y))
        d, S, V = daily(D, u); stop = np.flatnonzero((d.type == 'downtime').values); jn = np.zeros(len(d), bool); jn[q.stop_row.values[(q.same & (q['T'] <= W[u])).values]-d.index[0]] = True; c = np.bincount(np.cumsum(~jn[stop])-1); n = len(stop)
        for m in (2, 3): put(f'extra.events_with_{m}_or_more_stops.{u}', (c >= m).mean(), f'share of joined events that hold {m} or more recorded stops'); add(u, f'share of events with {m} or more stops', (c >= m).mean())
        ja = ((q.same | q.other) & (q['T'] <= W[u])).sum(); put(f'extra.gain_pct_any_alarm.{u}', 100*(n/(n-ja)-1), 'MTBF against every stop (% more) if stops of any alarm within W are joined'); add(u, 'gain % if any alarm is joined', 100*(n/(n-ja)-1))
        lo, hi = estimate(q['T'], q.same, strata(q), q.day, a.boot, (0, iu))['window_ci']; g = [100*(n/(n-(q.same & (q['T'] <= w)).sum())-1) for w in (lo, W[u], hi)]; put(f'extra.gain_pct_at_window_limits.{u}', g[1], f'MTBF against every stop (% more); lo and hi: the same with W at its lower ({lo:g} s) and upper ({hi:g} s) limit', (g[0], g[2])); add(u, 'gain % at W (lo, hi: at the limits of W)', g[1], (g[0], g[2]))
    q = R[(R.equipment_ID == 's_1') & (R.prev == 'A_066')].sort_values('T'); w = W['s_1']; e = (q.same & (q['T'] <= w)).values; cen = (~q.same & ~q.other & (q['T'] <= w)).values; oth = (q.other & (q['T'] <= w)).values; km = np.cumprod(1-q.same.values/np.arange(len(q), 0, -1))[np.searchsorted(q['T'].values, w, 'right')-1]
    for k, v, t in (('all_runs', 1-e.mean(), 'all runs, those cut short count as held'), ('kaplan_meier', km, 'runs cut short within W treated as censored (Kaplan-Meier)'), ('without_censored', 1-e.sum()/(~cen).sum(), 'runs that ended in another machine state within W left out'), ('without_all_cut_short', 1-e.sum()/(~cen & ~oth).sum(), 'runs that ended in another machine state or in another alarm within W left out')): put(f'extra.A_066_holds.{k}', v, f'share of restarts after A_066 in s_1 that hold, {t}'); add('s_1', f'A_066 share that holds: {t}', v)
    save(a, 'checks_extra.csv', rows)


PARTS = {'0': 'base.', '1': 'strata.', '2': 'ordinary.', '3': 'join.', '4': 'slow.', '5': 'alarm.', '6': 'nobackground.', '7': 'randomgroups.', '8': 's5.', '9': 'pairs_of_runs.', '10a': 'sim_a.', '10b': 'sim_b.', '10c': 'sim_c.', '11': 'hold.', '12': 'extra.'}     # part -> beginning of its keys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--data', type=Path, required=True); ap.add_argument('--out', type=Path, required=True); ap.add_argument('--parts', default=','.join(PARTS)); ap.add_argument('--boot', type=int, default=2000); ap.add_argument('--reps', type=int, default=200)
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True); t0 = time.time(); f = a.out/'numbers_checks.json'; D = load(a.data); R = find_runs(D); W = {}
    for u in UNITS: q = R[R.equipment_ID == u]; N, M = day_sums(q['T'], q.same, strata(q), q.day, BINS); W[u] = float(windows(N.sum(0), M.sum(0))[0][0])
    print('runs', len(R), 'windows', W, flush=True)
    for p in a.parts.split(','):
        NUM.clear(); globals()[f'part{p}'](D, R, W, a); old = json.loads(f.read_text(encoding='utf-8')) if f.exists() else {}; old = {k: v for k, v in old.items() if not k.startswith(PARTS[p])}; old.update(NUM)
        f.write_text(json.dumps(dict(sorted(old.items())), indent=1, ensure_ascii=False)+'\n', encoding='utf-8'); print(f'part {p}: {len(NUM)} numbers, {time.time()-t0:.0f} s', flush=True)


if __name__ == '__main__': main()
