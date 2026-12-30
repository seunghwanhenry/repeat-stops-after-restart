# -*- coding: utf-8 -*-
"""Return window of machine stops: every packaging-machine number and figure table of the paper.

Usage:   python packaging_analysis.py [--data raw_data.csv] [--out FOLDER] [--workers 6] [--boot 2000] [--model-boot 100] [--reps 50]
                                    [--stages describe,windows,account,pairs,extra,model,sim] [--minutes 0]
         The stages can be run one at a time; each updates numbers_packaging.json. Long stages keep finished pieces in cache/ and go on from there
         when the same command is given again (--minutes N stops after about N minutes). Delete cache/ to compute everything anew.
Data:    PIADE raw_data.csv (public, Zenodo record 7071747). Default: raw_data.csv in the current folder.
Output:  numbers_packaging.json and the fig*.csv tables in --out (default: ../results from this file).
Needs:   numpy, pandas, scipy. All random numbers come from fixed seeds; results do not depend on --workers.

Terms.   stop: a row of type 'downtime'. restart/run: a 'production' row that begins directly (gap < 1 s) after a stop.
         same / other: the run ends in a stop with the same / a different alarm as the stop before it; any other end censors the run.
         stratum: calendar day x alarm of the stop before the run, inside one machine.
         ratio: stop rate at a given run time over the background rate (run times 60-300 s) of the same stratum.
"""
import argparse, json, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import ndtr, digamma, gammaln

HERE = Path(__file__).resolve().parent
SEED = 20261230
BG, STEP, TMAX, MULT, EARLY, LONG = (60, 300), 2.5, 120, 2.0, (10, 30), 180.0
NUM = {}                                                   # flat result keys
_D = {}                                                    # data handed to the worker processes


def _init(d): _D.update(d)


def put(key, value, definition, ci=None):
    f = lambda v: None if v is None or not np.isfinite(v) else (int(v) if float(v).is_integer() and abs(v) < 1e15 else round(float(v), 5))
    NUM[key] = dict(value=value if isinstance(value, (str, list)) else f(value), lo=f(ci[0]) if ci is not None else None, hi=f(ci[1]) if ci is not None else None, definition=definition)


def ci95(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return tuple(np.percentile(x, [2.5, 97.5])) if len(x) else (np.nan, np.nan)


def cached(name, func, tasks, a, D=None):
    """func(task) for all tasks in parallel, each result kept as one line of cache/name.jsonl; finished tasks are not computed again."""
    f = a.out/'cache'/f'{name}.jsonl'; f.parent.mkdir(exist_ok=True); done = {}
    for line in (f.read_text(encoding='utf-8').splitlines() if f.exists() else []):
        try: k, v = json.loads(line); done[json.dumps(k)] = v
        except ValueError: pass                            # a line cut off when a run was stopped
    todo = [k for k in tasks if json.dumps(k) not in done]
    if todo:
        with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(D or {},)) as ex, open(f, 'a', encoding='utf-8') as h:
            for k, v in zip(todo, ex.map(func, todo)):
                h.write('\n'*0+json.dumps([k, v], default=lambda z: z.tolist())+'\n'); h.flush(); done[json.dumps(k)] = json.loads(json.dumps(v, default=lambda z: z.tolist()))
                if a.stop and time.time() > a.stop: ex.shutdown(cancel_futures=True); break
    left = sum(json.dumps(k) not in done for k in tasks); print(f'          {name}: {len(tasks)-left} of {len(tasks)} pieces done', flush=True)
    if left: raise SystemExit(f'time limit: run the same command again to go on with {name}')
    return [done[json.dumps(k)] for k in tasks]


def rng_for(*key):
    return np.random.default_rng(np.random.SeedSequence([SEED, *key]))


# ---------------------------------------------------------------- data
def load(path):
    pi = pd.read_csv(path)
    pi['t0'] = pd.to_datetime(pi.start, unit='s'); pi['dur'] = pi.elapsed/1000.0
    return pi.sort_values(['equipment_ID', 'start']).reset_index(drop=True)


def runs(pi, slow=False):
    """Runs that start directly after a stop. slow=True: production and performance_loss rows in unbroken sequence form one run."""
    d = pi.copy(); nx = d.groupby('equipment_ID'); d['row'] = np.arange(len(d))
    if slow:
        gap = (d.start-nx.end.shift(1)).abs(); up = d.type.isin(['production', 'performance_loss'])
        pu = up.groupby(d.equipment_ID).shift(1, fill_value=False); rid = (~(up & pu & (gap < 1))).cumsum(); g = d.assign(up=up).groupby(rid)
        d = pd.DataFrame(dict(equipment_ID=g.equipment_ID.first(), type=g.type.first(), alarm=g.alarm.first(), start=g.start.first(), end=g.end.last(), dur=g.dur.sum(), t0=g.t0.first(), up=g.up.first(), row=g.row.last())).reset_index(drop=True)
    else:
        d['up'] = d.type.eq('production')
    nx = d.groupby('equipment_ID'); d['gn'] = (nx.start.shift(-1)-d.end).abs(); d['gp'] = (d.start-nx.end.shift(1)).abs()
    for c in ['type', 'alarm', 'dur']:
        d['n_'+c] = nx[c].shift(-1); d['p_'+c] = nx[c].shift(1)
    q = d[d.up & (d.p_type == 'downtime') & (d.gn < 1) & (d.gp < 1)].copy()
    q['day'] = q.t0.dt.strftime('%Y%m%d'); q['same'] = (q.n_type == 'downtime') & (q.n_alarm == q.p_alarm); q['oth'] = (q.n_type == 'downtime') & (q.n_alarm != q.p_alarm)
    return q


def arrays(q, block_h=24):
    day = pd.factorize(q.day, sort=True)[0]; al = pd.factorize(q.p_alarm)[0]
    st = day*1000+al if block_h >= 24 else (day*24+q.t0.dt.hour.values//block_h)*1000+al
    return q.dur.values, q.same.values, q.oth.values, st, day


# ---------------------------------------------------------------- stratified rate ratio
def sums(t, e, strat, day, bg=BG, step=STEP, tmax=TMAX):
    """Ordinary stratified (Mantel-Haenszel) numerators and denominators per day and run-time bin."""
    s, si = np.unique(strat, return_inverse=True); d, di = np.unique(day, return_inverse=True); ds = np.zeros(len(s), int); ds[si] = di
    g = np.arange(0, tmax+step, step)
    ex = lambda a, b: np.bincount(si, (np.clip(t, None, b)-a).clip(0), len(s)); k = lambda a, b: np.bincount(si, ((t >= a) & (t < b) & e).astype(float), len(s))
    k0, e0 = k(*bg), ex(*bg); N = np.zeros((len(d), len(g)-1)); M = N.copy(); K = N.copy()
    for j, (a, b) in enumerate(zip(g[:-1], g[1:])):
        kj, ej = k(a, b), ex(a, b); w = ej+e0; ok = w > 0; w = np.where(ok, w, 1)
        N[:, j] = np.bincount(ds, np.where(ok, kj*e0/w, 0), len(d)); M[:, j] = np.bincount(ds, np.where(ok, k0*ej/w, 0), len(d)); K[:, j] = np.bincount(ds, kj, len(d))
    return g, N, M, K


def sums_loo(t, e, strat, day, bg=BG, step=STEP, tmax=TMAX, hole=None):
    """Corrected ratio: each run is compared with the background of the OTHER runs of its stratum (a run that stops early has no background exposure of its own)."""
    s, si = np.unique(strat, return_inverse=True); d, di = np.unique(day, return_inverse=True); ds = np.zeros(len(s), int); ds[si] = di; n = np.bincount(si, minlength=len(s)).astype(float)
    g = np.arange(0, tmax+step, step)
    ex = lambda a, b: (np.clip(t, None, b)-a).clip(0); cn = lambda a, b: ((t >= a) & (t < b) & e).astype(float); S = lambda v: np.bincount(si, v, len(s))
    e0i, k0i = ex(*bg), cn(*bg)
    if hole: e0i, k0i = e0i-ex(*hole), k0i-cn(*hole)      # run times left out of the background
    E0, K0 = S(e0i), S(k0i); N = np.zeros((len(d), len(g)-1)); M = N.copy(); K = N.copy()
    for j, (a, b) in enumerate(zip(g[:-1], g[1:])):
        ki, ei = cn(a, b), ex(a, b)
        N[:, j] = np.bincount(ds, (S(ki)*E0-S(ki*e0i))/n, len(d)); M[:, j] = np.bincount(ds, (K0*S(ei)-S(k0i*ei))/n, len(d)); K[:, j] = np.bincount(ds, S(ki), len(d))
    return g, N, M, K


def smooth(x):
    """Moving sum of three bins along the last axis, ends repeated."""
    x = np.asarray(x, float); p = np.concatenate([x[..., :1], x, x[..., -1:]], -1); return p[..., :-2]+p[..., 1:-1]+p[..., 2:]


def ratio(N, M):
    return smooth(N)/np.maximum(smooth(M), 1e-9)


def window(g, N, M, mult=MULT, need=2):
    """End of the last bin before the smoothed ratio stays at or below mult for `need` bins in a row, starting from its peak below 40 s."""
    r = ratio(N, M); i = int(np.argmax(r[g[:-1] < 40]))
    if r[i] <= mult: return 0.0, r
    while i < len(r)-need and not np.all(r[i:i+need] <= mult): i += 1
    return g[i], r


def excess(N, M, K, g, W):
    """Stops within W beyond what the background of the same stratum predicts."""
    r = N.sum(0)/np.maximum(M.sum(0), 1e-9); m = g[1:] <= W; return (K.sum(0)*(1-1/np.maximum(r, 1)))[m].sum()


def day_weights(n, B, *key):
    return rng_for(*key).multinomial(n, np.full(n, 1/n), size=B).astype(float)


def boot_window(g, N, M, B, key, mult=MULT):
    C = day_weights(len(N), B, *key); n, m = C@N, C@M
    return ci95([window(g, a, b, mult)[0] for a, b in zip(n, m)])


def early_ratio(g, N, M, early=EARLY):
    j = (g[:-1] >= early[0]) & (g[:-1] < early[1]); return N[..., j].sum(-1), M[..., j].sum(-1)


# ---------------------------------------------------------------- stages: base, windows
def st_base(Q, a):
    g0 = None; TOT = {}; prof = []; W = {}; units = sorted(Q.equipment_ID.unique())
    for iu, u in enumerate(units):
        q = Q[Q.equipment_ID == u]; t, e, o, st, day = arrays(q); g, N, M, K = sums_loo(t, e, st, day); _, No, Mo, Ko = sums_loo(t, o, st, day)
        w, r = window(g, N.sum(0), M.sum(0)); ro = ratio(No.sum(0), Mo.sum(0)); W[u] = w; C = day_weights(len(N), a.boot, 1, iu)
        put(f'window_s.{u}', w, 'return window: last run time before the smoothed same-alarm ratio stays at or below 2 (s)', ci95([window(g, x, y)[0] for x, y in zip(C@N, C@M)]))
        for lab, (A, B_) in dict(same=(N, M), other=(No, Mo)).items():
            n, m = early_ratio(g, A, B_); put(f'ratio_10_30.{lab}.{u}', n.sum()/m.sum(), f'{lab}-alarm stop rate at 10-30 s of run time over the background (60-300 s) of the same day and previous alarm, corrected ratio', ci95((C@n)/(C@m)))
            n2, m2 = early_ratio(g, A, B_, (0, 30)); put(f'ratio_0_30.{lab}.{u}', n2.sum()/m2.sum(), f'as ratio_10_30, for 0-30 s, {lab} alarm', ci95((C@n2)/(C@m2))); TOT.setdefault(lab, []).append((n, m))
        ex_ = excess(N, M, K, g, w); inw = K.sum(0)[g[1:] <= w].sum(); n_st = len(np.unique(st))
        put(f'returns_counted.{u}', inw, 'same-alarm stops within the window (runs that start directly after a stop)'); put(f'returns_excess.{u}', ex_, 'part of returns_counted beyond the background of the same stratum')
        jw = g[1:] <= w; Kb = C@K; eb = (Kb*(1-1/np.maximum((C@N)/np.maximum(C@M, 1e-9), 1)))[:, jw].sum(1); put(f'returns_share_beyond_background.{u}', ex_/inw, 'returns_excess over returns_counted: expected share of the joined stops that are returns and not new background stops (the real precision cannot be observed)', ci95(eb/Kb[:, jw].sum(1)))
        put(f'runs.{u}', len(t), 'runs that start directly after a stop'); put(f'runs_per_stratum.{u}', len(t)/n_st, 'mean number of runs per stratum'); put(f'single_run_strata.{u}', np.mean(np.unique(st, return_counts=True)[1] == 1), 'share of strata with one run (they carry no information in the corrected ratio)')
        R, Ro = ratio(C@N, C@M), ratio(C@No, C@Mo); ex = np.array([(np.clip(t, None, y)-x).clip(0).sum() for x, y in zip(g[:-1], g[1:])])
        prof.append(pd.DataFrame(dict(unit=u, bin_left_s=g[:-1], bin_right_s=g[1:], ratio_same=r, same_lo=np.percentile(R, 2.5, 0), same_hi=np.percentile(R, 97.5, 0), ratio_other=ro, other_lo=np.percentile(Ro, 2.5, 0), other_hi=np.percentile(Ro, 97.5, 0), n_same=K.sum(0).astype(int), n_other=Ko.sum(0).astype(int), exposure_min=ex/60, rate_same_per_min=K.sum(0)/ex*60, rate_other_per_min=Ko.sum(0)/ex*60)))
    for lab, L in TOT.items():
        s = [0.0, 0.0]
        for iu, (n, m) in enumerate(L):
            C = day_weights(len(n), a.boot, 2, iu); s[0] = s[0]+C@n; s[1] = s[1]+C@m
        put(f'ratio_10_30.{lab}.all', sum(x.sum() for x, _ in L)/sum(y.sum() for _, y in L), f'{lab}-alarm ratio 10-30 s against 60-300 s, five machines together', ci95(s[0]/s[1]))
    put('runs.all', len(Q), 'runs that start directly after a stop, all machines')
    pd.concat(prof).round(5).to_csv(a.out/'fig3_profile.csv', index=False); return W


def st_windows(Q, QL, a):
    rows = []; units = sorted(Q.equipment_ID.unique())
    def add(u, setting, w, ci=(np.nan, np.nan), same=np.nan, other=np.nan): rows.append(dict(unit=u, setting=setting, window_s=w, lo=ci[0], hi=ci[1], ratio_same_10_30=same, ratio_other_10_30=other))
    for iu, u in enumerate(units):
        q = Q[Q.equipment_ID == u]; ql = QL[QL.equipment_ID == u]
        def one(q_, setting, bh=24, bg=BG, mult=MULT, half=None, k=0):
            t, e, o, st, day = arrays(q_, bh); g, N, M, _ = sums_loo(t, e, st, day, bg=bg); _, No, Mo, _ = sums_loo(t, o, st, day, bg=bg)
            if half is not None: f = np.arange(len(N)) < len(N)//2; f = f if half == 0 else ~f; N, M, No, Mo = N[f], M[f], No[f], Mo[f]
            n, m = early_ratio(g, N, M); no, mo = early_ratio(g, No, Mo)
            add(u, setting, window(g, N.sum(0), M.sum(0), mult)[0], boot_window(g, N, M, a.boot, (3, iu, k), mult), n.sum()/m.sum(), no.sum()/mo.sum())
        one(q, 'base', k=0); one(q, 'background multiple 1.5', mult=1.5, k=1); one(q, 'background multiple 3', mult=3.0, k=2); one(q, 'background 60-180 s', bg=(60, 180), k=3); one(q, 'background 120-600 s', bg=(120, 600), k=4)
        t, e, o, st, day = arrays(q); g, _, _, K = sums(t, e, day, day); E = np.stack([np.bincount(day, (np.clip(t, None, y)-x).clip(0)) for x, y in zip(g[:-1], g[1:])], 1); k0 = np.bincount(day, ((t >= BG[0]) & (t < BG[1]) & e).astype(float)); e0 = np.bincount(day, (np.clip(t, None, BG[1])-BG[0]).clip(0))
        def pooled(c): kj, ej, k_, e_ = c@K, c@E, c@k0, c@e0; return window(g, kj*e_/(ej+e_), k_*ej/(ej+e_))[0]
        add(u, 'no strata (all runs pooled)', pooled(np.ones(len(k0))), ci95([pooled(c) for c in day_weights(len(k0), a.boot, 3, iu, 10)]))
        one(q, 'strata of 8 h', bh=8, k=5); one(q, 'strata of 4 h', bh=4, k=6); one(ql, 'slow states joined', k=7); one(q, 'first half', half=0, k=8); one(q, 'second half', half=1, k=9)
    return rows


# ---------------------------------------------------------------- return-time models
# Parameters x = [l1, l2, mu2, log s1, delta, log s2, log a, log b]
#   p1, p2 = softmax(l1, l2, 0), so p1+p2 < 1; medians exp(mu2-delta) (fast) and exp(mu2) (slow); background: gamma(a, rate b) rate, i.e. hazard a/(b+t).
#   Box limits keep the components apart: slow median 1.5 to 30 times the fast one and at most 120 s (it cannot become the background), both sigmas in 0.10-1.00 (no spike, no flat component), so they cannot swap or collapse.
#   One component: p2 = 0, x = [l1, mu, log s, log a, log b], median 3-120 s, sigma 0.10-1.50.
BOX2 = [(-9, 6), (-9, 6), (np.log(6), np.log(120)), (np.log(.1), 0.0), (np.log(1.5), np.log(30)), (np.log(.1), 0.0), (np.log(.02), np.log(60)), (np.log(5), np.log(1e6))]
BOX1 = [(-9, 6), (np.log(3), np.log(120)), (np.log(.1), np.log(1.5)), (np.log(.02), np.log(60)), (np.log(5), np.log(1e6))]
BOX2T = list(BOX2); BOX2T[2] = (np.log(6), np.log(45)); BOX2T[5] = (np.log(.1), np.log(.7))    # tight limits: nearly all slow returns end before the background interval starts at 60 s
START2 = [(-1.2, -2.5, 30, .4, 7), (-1.2, -2.0, 20, .4, 6), (-1.5, -1.5, 45, .3, 9), (-1.0, -3.0, 14, .3, 6), (-1.5, -2.5, 60, .5, 10)]
START1 = [(-1.5, 8, .5), (-1.0, 15, .5), (-2.5, 8, .4), (-1.5, 30, .6)]


def _comp(lt, t, mu, s):
    z = (lt-mu)/s; phi = np.exp(-z*z/2)/2.5066282746310002; f = phi/(s*t); return f, ndtr(-z), f*t, phi*z, f*z/s, f*(z*z-1)   # f, S, dS/dmu, dS/dlog s, df/dmu, df/dlog s


def _ret(x, t, lt):
    """R = sum p f, mix = 1-sum p(1-S), and their derivatives in the order of x (without a, b)."""
    if len(x) == 5:
        p = 1/(1+np.exp(-x[0])); f, S, Sm, Ss, fm, fs = _comp(lt, t, x[1], np.exp(x[2])); dp = p*(1-p)
        return p*f, 1-p+p*S, [dp*f, p*fm, p*fs], [dp*(S-1), p*Sm, p*Ss]
    w = np.exp([x[0], x[1]]); D = 1+w.sum(); p1, p2 = w/D; f, S, Sm, Ss, fm, fs = _comp(lt, t, x[2]-x[4], np.exp(x[3])); F, Z, Zm, Zs, Fm, Fs = _comp(lt, t, x[2], np.exp(x[5])); u, v = S-1, Z-1; q = p1*p2
    return p1*f+p2*F, 1+p1*u+p2*v, [p1*(1-p1)*f-q*F, p2*(1-p2)*F-q*f, p1*fm+p2*Fm, p1*fs, -p1*fm, p2*Fs], [p1*(1-p1)*u-q*v, p2*(1-p2)*v-q*u, p1*Sm+p2*Zm, p1*Ss, -p1*Sm, p2*Zs]


def nll_run(x, t, lt, e, w):
    """Background rate drawn anew for each run (gamma mixing per run, as in the one-component model). Weighted negative log-likelihood and gradient, per unit weight."""
    a, b = np.exp(x[-2]), np.exp(x[-1]); R, mix, dR, dm = _ret(x, t, lt); lam = a/(b+t); ls0 = -a*np.log1p(t/b); H = np.maximum(R+lam*mix, 1e-300); mix = np.maximum(mix, 1e-300); W = w.sum()
    ll = (w*(ls0+np.where(e, np.log(H), np.log(mix)))).sum(); g1 = w*np.where(e, 1/H, 0); g2 = w*np.where(e, lam/H, 1/mix)
    gr = [(g1*r+g2*m).sum() for r, m in zip(dR, dm)]+[(w*ls0+g1*mix*lam).sum(), (w*a*t/(b+t)-g1*mix*a*b/(b+t)**2).sum()]
    return -ll/W, -np.array(gr)/W


LGRID = np.arange(np.log(1e-7), np.log(.5), .1); GRID = np.exp(LGRID)


def nll_str(x, t, lt, e, w, st, ne, want='nll'):
    """Background rate shared by all runs of a stratum: gamma(a, rate b) rate per stratum, integrated on a log grid. st: stratum index 0..S-1 (runs sorted by stratum), ne: events per stratum, w: weight per stratum.
    Strata are taken in blocks of about 1,000 events so that the work arrays stay small."""
    a, b = np.exp(x[-2]), np.exp(x[-1]); R, mix, dR, dm = _ret(x, t, lt); mix = np.maximum(mix, 1e-300); nS = len(w); T = np.bincount(st, t, nS)
    ei = np.flatnonzero(e); Re, me = R[ei], mix[ei]; cum = np.r_[0, np.cumsum(ne)]; prior = (a*np.log(b)-gammaln(a)+a*LGRID-b*GRID)[None, :]; LL = np.empty(nS); EL = np.empty(nS); ELL = np.empty(nS); Ae = np.empty(len(ei)); Be = np.empty(len(ei)); s0 = 0
    while s0 < nS:
        s1 = min(max(int(np.searchsorted(cum, cum[s0]+1000, 'right'))-1, s0+1), nS, s0+1000); i0, i1 = cum[s0], cum[s1]; LP = prior-T[s0:s1, None]*GRID[None, :]
        if i1 > i0:
            H = np.maximum(Re[i0:i1, None]+GRID[None, :]*me[i0:i1, None], 1e-300); n_ = ne[s0:s1]; has = np.flatnonzero(n_); LP[has] += np.add.reduceat(np.log(H), cum[s0:s1][has]-i0, axis=0)
        mx = LP.max(1); P = np.exp(LP-mx[:, None]); Z = P.sum(1); P /= Z[:, None]; LL[s0:s1] = mx+np.log(Z*.1); EL[s0:s1] = P@GRID; ELL[s0:s1] = P@LGRID
        if i1 > i0: q_ = np.repeat(P, n_, axis=0)/H; Ae[i0:i1] = q_.sum(1); Be[i0:i1] = q_@GRID
        s0 = s1
    if want == 'post': return EL                            # posterior mean background rate per stratum
    LL += np.bincount(st, np.where(e, 0, np.log(mix)), nS); wi = w[st]; g1 = np.zeros(len(t)); g1[ei] = wi[ei]*Ae; g2 = wi/mix; g2[ei] = wi[ei]*Be; W = w.sum()
    gr = [(g1*r+g2*m).sum() for r, m in zip(dR, dm)]+[(w*a*(np.log(b)-digamma(a)+ELL)).sum(), (w*(a-b*EL)).sum()]
    return -(w*LL).sum()/W, -np.array(gr)/W


def fit(t, e, k=2, w=None, st=None, starts=None, box=None):
    """k components; st=None: gamma mixing per run, else shared background per stratum. Returns x, negative log-likelihood (sum), convergence flag."""
    t = np.maximum(np.asarray(t, float), 1e-3); lt = np.log(t); e = np.asarray(e, bool)
    if st is not None:
        o = np.argsort(st, kind='stable'); t, lt, e = t[o], lt[o], e[o]; u, si = np.unique(st[o], return_inverse=True); ne = np.bincount(si, e, len(u)).astype(int); w = np.ones(len(u)) if w is None else w; f = lambda x: nll_str(x, t, lt, e, w, si, ne); bg0 = (np.log(.7), np.log(300))
    else:
        w = np.ones(len(t)) if w is None else w; f = lambda x: nll_run(x, t, lt, e, w); bg0 = (np.log(.5), np.log(300))
    if starts is None:
        starts = [[l, np.log(m), np.log(s), *bg0] for l, m, s in START1] if k == 1 else [[l1, l2, np.log(m2), np.log(s), np.log(m2/m1), np.log(s), *bg0] for l1, l2, m2, s, m1 in START2]
    box = BOX1 if k == 1 else (box or BOX2); best = None
    for x0 in starts:
        x0 = np.clip(x0, [b[0]+1e-6 for b in box], [b[1]-1e-6 for b in box]); r = minimize(f, x0, jac=True, method='L-BFGS-B', bounds=box, options=dict(maxiter=500, ftol=1e-12, gtol=1e-7))
        if best is None or r.fun < best.fun: best = r
    return best.x, best.fun*w.sum(), bool(best.success)


def null_nll(t, e, w=None, st=None):
    """No return: background only."""
    t = np.maximum(t, 1e-3)
    if st is None:
        w = np.ones(len(t)) if w is None else w; f = lambda x: (np.exp(x[0])*(w*np.log1p(t/np.exp(x[1]))).sum()-(w[e]*np.log(np.exp(x[0])/(np.exp(x[1])+t[e]))).sum())
    else:
        u, si = np.unique(st, return_inverse=True); n = np.bincount(si, e, len(u)); T = np.bincount(si, t, len(u)); w = np.ones(len(u)) if w is None else w
        f = lambda x: -(w*(np.exp(x[0])*x[1]-gammaln(np.exp(x[0]))+gammaln(np.exp(x[0])+n)-(np.exp(x[0])+n)*np.log(np.exp(x[1])+T))).sum()
    return minimize(f, [np.log(.5), np.log(300)], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-6)).fun


def params(x):
    if len(x) == 5: return dict(p1=1/(1+np.exp(-x[0])), med1=np.exp(x[1]), s1=np.exp(x[2]), a=np.exp(x[3]), b=np.exp(x[4]))
    w = np.exp(x[:2]); p = w/(1+w.sum()); return dict(p1=p[0], p2=p[1], med1=np.exp(x[2]-x[4]), med2=np.exp(x[2]), s1=np.exp(x[3]), s2=np.exp(x[5]), a=np.exp(x[6]), b=np.exp(x[7]))


def hazards(x, t, lam=None):
    """Return hazard and background hazard at run time t. lam: background given from outside (shared-background model)."""
    t = np.maximum(np.asarray(t, float), 1e-3); R, mix, _, _ = _ret(x, t, np.log(t)); return R/np.maximum(mix, 1e-300), (np.exp(x[-2])/(np.exp(x[-1])+t) if lam is None else lam)


GW = np.arange(1, 181, .5)


def share_window(x, lam=None):
    """Last run time (0.5 s grid, up to 180 s) at which at least half of the same-alarm stops are returns; and whether the share dips below one half before it."""
    r, l = hazards(x, GW, lam); q = r/(r+l); i = np.flatnonzero(q >= .5); return (GW[i[-1]], bool((q[i[0]:i[-1]] < .5).any())) if len(i) else (0.0, False)


def risk_background(x, t, e, st, w=None):
    """Shared-background model: posterior mean background rate per run, and its mean over the runs still at risk at each grid time."""
    o = np.argsort(st, kind='stable'); u, si = np.unique(st[o], return_inverse=True); tt = np.maximum(t[o], 1e-3); ne = np.bincount(si, e[o], len(u)).astype(int); lam_s = nll_str(x, tt, np.log(tt), e[o], np.ones(len(u)), si, ne, 'post')
    lam = np.empty(len(t)); lam[o] = lam_s[si]; w = np.ones(len(t)) if w is None else w; s = np.argsort(t); cw = np.cumsum((w*lam)[s][::-1])[::-1]; cn = np.cumsum(w[s][::-1])[::-1]; j = np.clip(np.searchsorted(t[s], GW), 0, len(t)-1); return lam, cw[j]/np.maximum(cn[j], 1e-12)


def summary(x, t, e, st=None, w=None):
    """Parameters, model window, expected returns (sum over same-alarm stops of the probability that the stop is a return)."""
    d = params(x); ww = np.ones(len(t)) if w is None else w
    if st is None: d['window'], d['dip'] = share_window(x); r, l = hazards(x, t[e])
    else: lam, lg = risk_background(x, t, e, st, w); d['window'], d['dip'] = share_window(x, lg); r, l = hazards(x, t[e], lam[e])
    d['returns'] = (ww[e]*r/(r+l)).sum(); return d


GOF = [0, 5, 10, 15, 20, 30, 45, 60, 90, 120, 300, 1800]


def gof(x, t, e, st=None, sub=20):
    """Observed and fitted same-alarm stops and rates per running minute by run-time bin (fitted = summed hazard of the runs at risk)."""
    lam = None if st is None else risk_background(x, t, e, st)[0]; s = np.sort(t); out = []
    if lam is not None: o = np.argsort(t); cl = np.r_[np.cumsum(lam[o][::-1])[::-1], 0]
    for a, b in zip(GOF[:-1], GOF[1:]):
        h = (b-a)/sub; m = a+h*(np.arange(sub)+.5); j = np.searchsorted(s, m); n = len(t)-j; r, l = hazards(x, m); ret = (n*r*h).sum(); bg = (n*l*h).sum() if lam is None else (cl[j]*h).sum(); E = (np.clip(t, None, b)-a).clip(0).sum()/60; O = int(((t >= a) & (t < b) & e).sum())
        out.append(dict(bin_left_s=a, bin_right_s=b, observed=O, fitted=ret+bg, fitted_returns=ret, exposure_min=E, rate_observed=O/E, rate_fitted=(ret+bg)/E))
    return out


# ---- parallel tasks for the model stage
def _fit_task(k):
    """Full-data fit of one model version for one machine (all starting points)."""
    t, e, o, st, day = _D[k[0]]; n, sh, box = MODELS[k[1]]; x, f, ok = fit(t, e, n, None, st if sh else None, None, box); return x, f, ok


def _boot_task(k):
    """One day-bootstrap resample of one machine: refits all model versions from the full-data estimate and one further start. b = -1: unit weights, must give the full-data estimate back."""
    u, iu, b = k; t, e, st, day, X = _D[u]; n = day.max()+1; c = np.ones(n) if b < 0 else rng_for(4, iu, b).multinomial(n, np.full(n, 1/n)).astype(float); w = c[day]; us, si = np.unique(st, return_inverse=True); ws = np.zeros(len(us)); ws[si] = w; out = []
    for name, (kk, shared, box) in MODELS.items():
        x0 = X[name]; alt = [x0] if kk == 1 else [x0, np.r_[x0[0], -2.5, np.log(30), x0[3], np.log(30/7), np.log(.4), x0[6], x0[7]]]; x, f, ok = fit(t, e, kk, ws if shared else w, st if shared else None, alt, box); out.append(dict(unit=u, draw=b, model=name, nll=f, ok=ok, **summary(x, t, e, st if shared else None, w)))
    return out


MODELS = {'one, per-run background': (1, False, BOX1), 'two, per-run background': (2, False, BOX2), 'two, tight limits': (2, False, BOX2T), 'one, stratum background': (1, True, BOX1), 'two, stratum background': (2, True, BOX2)}
KEY = {'one, per-run background': 'one', 'two, per-run background': 'two', 'two, tight limits': 'two_tight', 'one, stratum background': 'one_stratum', 'two, stratum background': 'two_stratum'}


def sim_runs(x, st, C, shared, rng):
    """Known truth on the day-by-alarm layout of a machine: return times and background from the parameters x, other endings from the observed cumulative hazard C. Returns run time, same-alarm stop, true return, background rate of each run."""
    P = params(x); n = len(st); q = rng.random(n); p2 = P.get('p2', 0.0)
    ret = np.where(q < P['p1'], np.exp(rng.normal(np.log(P['med1']), P['s1'], n)), np.where(q < P['p1']+p2, np.exp(rng.normal(np.log(P.get('med2', 1.0)), P.get('s2', 1.0), n)), np.inf))
    lam = rng.gamma(P['a'], 1/P['b'], st.max()+1)[st] if shared else rng.gamma(P['a'], 1/P['b'], n); bg = rng.exponential(1/np.maximum(lam, 1e-12)); cen = np.minimum(np.interp(-np.log(rng.random(n)), C[1], C[0], right=np.inf), 36000)
    t = np.minimum(np.minimum(ret, bg), cen); e = np.minimum(ret, bg) <= cen; return t, e, (ret <= bg) & e, lam


def _limit_task(k):
    """Two components, per-run background, with other limits for the slow component."""
    u, cap, smax = k; t, e = _D[u][:2]; bx = list(BOX2); bx[2] = (BOX2[2][0], np.log(cap)); bx[5] = (BOX2[5][0], np.log(smax)); x, f, ok = fit(t, e, 2, box=bx); return dict(unit=u, slow_median_max_s=cap, slow_sigma_max=smax, nll=f, window_s=share_window(x)[0], returns=summary(x, t, e)['returns'], **params(x))


def _simfit_task(k):
    """One simulated data set (layout of s_2), fitted with one and with two components."""
    name, r = k; S = _D['simfit'][name]; x, st = S['x'], S['st']; t, e, z, lam = sim_runs(x, st, S['cens'], S['shared'], rng_for(5, S['i'], r)); o = dict(setting=name, rep=r, true_returns=int(z.sum()))
    j = np.argsort(t); c = np.cumsum(lam[j][::-1])[::-1]/np.arange(len(t), 0, -1); o['window_true'] = share_window(x, c[np.clip(np.searchsorted(t[j], GW), 0, len(t)-1)] if S['shared'] else None)[0]
    for lab, kk, sh in [('1', 1, False), ('2', 2, False)]+([('1s', 1, True), ('2s', 2, True)] if S['both'] else []):
        y, f, ok = fit(t, e, kk, None, st if sh else None); d = summary(y, t, e, st if sh else None); o.update({f'{c_}_{lab}': v for c_, v in d.items()}); o['nll_'+lab] = f
    o['dAIC'] = 2*(o['nll_1']-o['nll_2'])-6
    if S['both']: o['dAIC_s'] = 2*(o['nll_1s']-o['nll_2s'])-6
    g, N, M, _ = sums_loo(t, e, st, S['day']); o['window_rate'] = window(g, N.sum(0), M.sum(0))[0]
    return o


def _ratewin_task(k):
    """Rate-based window that the fitted model of a machine would produce."""
    u, iu, im, r = k; name = list(MODELS)[im]; t0, e0, st, day, X = _D[u]; us, si = np.unique(st, return_inverse=True); t, e, _, _ = sim_runs(X[name], si, _D['cens'][u], MODELS[name][1], rng_for(13, iu, im, r)); g, N, M, _ = sums_loo(t, e, st, day); return dict(unit=u, model=name, w=window(g, N.sum(0), M.sum(0))[0])


def cens_hazard(t, e):
    """Nelson-Aalen cumulative hazard of the endings that are not a same-alarm stop: (times, cumulative hazard)."""
    o = np.argsort(t); s = t[o]; c = (~e[o])/np.arange(len(t), 0, -1); return np.r_[0, s], np.r_[0, np.cumsum(c)]


def st_model(Q, a, win_rows):
    """Return-time models: estimates, day-bootstrap limits, fit check, sensitivity to the limits, recovery of known truth."""
    units = sorted(Q.equipment_ID.unique()); D = {}; FIT = {}; rows = []; G = []; LIM = []; D0 = {u: arrays(Q[Q.equipment_ID == u]) for u in units}
    tf = [(u, n) for u in units for n in MODELS]; PF = {k: (np.array(v[0]), v[1]) for k, v in zip(tf, cached('model_fits', _fit_task, tf, a, D0))}
    for iu, u in enumerate(units):
        t, e, o, st, day = D0[u]; X = {}
        for name, (k, sh, box) in MODELS.items():
            s_ = st if sh else None; x, f = PF[u, name]; X[name] = x; d = summary(x, t, e, s_); lam = risk_background(x, t, e, st)[1] if sh else hazards(x, GW)[1]
            d['bg_early'] = lam[(GW >= 10) & (GW < 30)].mean()/lam[(GW >= 60)].mean(); at = [] if k == 1 else [n for n, v, (l, h) in zip(['p1', 'p2', 'slow median', 'fast sigma', 'median ratio', 'slow sigma', 'a', 'b'], x, box) if min(v-l, h-v) < 1e-3]
            FIT[u, name] = (x, f, d, at); g_ = gof(x, t, e, s_); G += [dict(unit=u, model=name, **r) for r in g_]
        D[u] = (t, e, st, day, X)
    tasks = [(u, iu, b) for b in range(-1, a.model_boot) for iu, u in enumerate(units)]
    s2 = D['s_2']; ch = cens_hazard(s2[0], s2[1]); us, si = np.unique(s2[2], return_inverse=True)
    D['simfit'] = {n: dict(i=i, x=FIT['s_2', m][0], st=si, day=s2[3], cens=ch, shared=MODELS[m][1], both=MODELS[m][1]) for i, (n, m) in enumerate({'two components, per-run background': 'two, per-run background', 'one component, per-run background': 'one, per-run background', 'two components, stratum background': 'two, stratum background', 'one component, stratum background': 'one, stratum background'}.items())}
    simt = [(n, r) for n in D['simfit'] for r in range(a.reps)]; D['cens'] = {u: cens_hazard(D[u][0], D[u][1]) for u in units}; rwt = [(u, iu, im, r) for iu, u in enumerate(units) for im in range(len(MODELS)) for r in range(a.reps)]
    BT = pd.DataFrame([r for out in cached('model_resamples', _boot_task, tasks, a, D) for r in out]); C1 = BT[BT.draw < 0].set_index(['unit', 'model']); BT = BT[BT.draw >= 0]
    print('          refit with unit weights, largest difference to the full-data fit: window %.2f s, returns %.2f' % tuple(max(abs(C1.loc[k, c]-FIT[k][2][c]) for k in FIT) for c in ('window', 'returns')))
    RW = pd.DataFrame(cached('model_rate_windows', _ratewin_task, rwt, a, D)); SF = pd.DataFrame(cached('model_recovery', _simfit_task, simt, a, D))
    desc = dict(p1='probability of a fast return', p2='probability of a slow return', med1='median time of the fast (or only) return (s)', med2='median time of the slow return (s)', s1='log-sd of the fast (or only) return time', s2='log-sd of the slow return time', a='shape of the gamma background', b='rate parameter of the gamma background (s)', window='last run time with return share >= 0.5 (s, grid ends at 180)', returns='expected number of returns among the same-alarm stops')
    for u in units:
        t, e, st = D[u][:3]
        for name, (k, sh, box) in MODELS.items():
            x, f, d, at = FIT[u, name]; z = BT[(BT.unit == u) & (BT.model == name)]; key = KEY[name]; v = RW.w[(RW.unit == u) & (RW.model == name)]
            r = dict(unit=u, model=name, nll=f, at_limit='; '.join(at), share_dips_below_half=d['dip'], background_10_30_over_60_180=d['bg_early'], rate_window_expected=v.median(), rate_window_expected_p5=v.quantile(.05), rate_window_expected_p95=v.quantile(.95)); put(f'model.{key}.rate_window_expected.{u}', v.median(), f'rate-based window that data simulated from the fitted model would give, {name} (median; lo and hi: 5th and 95th percentiles)', (v.quantile(.05), v.quantile(.95))); put(f'model.{key}.background_early.{u}', d['bg_early'], f'background hazard at 10-30 s over that at 60-180 s in the fitted model, {name}')
            for c in desc:
                if c in d: ci = ci95(z[c]); r[c] = d[c]; r[c+'_lo'], r[c+'_hi'] = ci; put(f'model.{key}.{c}.{u}', d[c], f'{desc[c]}, {name}'+(f'; estimate at the limit of its range: {", ".join(at)}' if at else ''), ci)
            r['resamples_at_120s'] = np.nan if k == 1 else (z.med2 > 119).mean(); r['window_resample_median'] = z.window.median(); r['resamples'] = len(z); rows.append(r); g_ = pd.DataFrame([x_ for x_ in G if x_['unit'] == u and x_['model'] == name]); g_ = g_[g_.fitted > 0]; r['gof_chi2'] = ((g_.observed-g_.fitted)**2/g_.fitted).sum(); r['gof_max_rel_dev'] = (g_.observed/g_.fitted-1).abs().max()
            win_rows.append(dict(unit=u, setting=('one' if k == 1 else 'two')+'-component model'+(', stratum background' if sh else ', slow median at most 45 s' if name == 'two, tight limits' else ''), window_s=d['window'], lo=r['window_lo'], hi=r['window_hi'], note=('slow log-sd at the tight limit' if name == 'two, tight limits' else 'slow component at its limit: not a return time') if any(n in ('slow median', 'slow sigma') for n in at) else ''))
        for sfx, m1, m2, sh in [('', 'one, per-run background', 'two, per-run background', False), ('_tight', 'one, per-run background', 'two, tight limits', False), ('_stratum', 'one, stratum background', 'two, stratum background', True)]:
            put(f'model.dAIC_two_vs_one{sfx}.{u}', 2*(FIT[u, m1][1]-FIT[u, m2][1])-6, 'AIC of one minus AIC of two return components ('+('background shared by a stratum' if sh else 'background drawn per run')+')'); put(f'model.dAIC_one_vs_none{sfx}.{u}', 2*(null_nll(t, e, None, st if sh else None)-FIT[u, m1][1])-6, 'AIC without return minus AIC with one return component')
    lt_ = [(u, c, m) for u in units for c in (45, 60, 120, 240) for m in (.7, 1.0, 1.5)]                    # does the slow component have a place of its own, or does it follow the limit?
    LIM = [dict(r, dAIC_vs_one=2*(FIT[r['unit'], 'one, per-run background'][1]-r['nll'])-6) for r in cached('model_limits', _limit_task, lt_, a, D0)]
    pd.DataFrame(rows).round(4).to_csv(a.out/'model_fits.csv', index=False); pd.DataFrame(G).round(4).to_csv(a.out/'model_gof.csv', index=False); pd.DataFrame(LIM).round(4).to_csv(a.out/'model_limits.csv', index=False)
    # recovery of known truth
    out = []
    for n, z in SF.groupby('setting', sort=False):
        S = D['simfit'][n]; T = params(S['x']); T['window'] = z.window_true.median(); T['returns'] = z.true_returns.median()
        for lab in ['1', '2', '1s', '2s']:
            for c in ['p1', 'p2', 'med1', 'med2', 's1', 's2', 'a', 'b', 'window', 'returns']:
                v = z.get(f'{c}_{lab}')
                if v is not None and v.notna().any(): out.append(dict(truth=n, fitted={'1': 'one, per-run background', '2': 'two, per-run background', '1s': 'one, stratum background', '2s': 'two, stratum background'}[lab], quantity=c, true_value=T.get(c, np.nan), median=v.median(), p5=v.quantile(.05), p95=v.quantile(.95)))
        out.append(dict(truth=n, fitted='rate-based', quantity='window', true_value=T['window'], median=z.window_rate.median(), p5=z.window_rate.quantile(.05), p95=z.window_rate.quantile(.95)))
        for c, l in [('dAIC', 'per-run'), ('dAIC_s', 'stratum')]:
            if c in z and z[c].notna().any():
                out.append(dict(truth=n, fitted=f'two against one, {l} background', quantity='dAIC', true_value=np.nan, median=z[c].median(), p5=z[c].quantile(.05), p95=z[c].quantile(.95)))
                for thr in (0, 10): out.append(dict(truth=n, fitted=f'two against one, {l} background', quantity=f'share of replicates with dAIC > {thr}', true_value=np.nan, median=(z[c] > thr).mean(), p5=np.nan, p95=np.nan))
                nm = n.replace(' ', '_').replace(',', ''); put(f'simfit.second_component_found.{nm}.{l}', (z[c] > 10).mean(), f'share of {a.reps} simulated data sets (truth: {n}) in which two components win by more than 10 AIC units, {l} background fitted')
    pd.DataFrame(out).round(4).to_csv(a.out/'model_recovery.csv', index=False)


# ---------------------------------------------------------------- simulation of whole days
def sim_days(n_days, hours, n_alarm, base, cv, p, tau_med, tau_s, rng):
    """Whole days of stops. Each alarm has its own rate on each day (gamma, coefficient of variation cv); after a restart the same alarm returns with probability p after a lognormal time.
    Returns run time, same-alarm stop, other-alarm stop, stratum (day x alarm), day, true return."""
    T, SA, OT, ST, DY, Z = [], [], [], [], [], []
    for d in range(n_days):
        lam = base*rng.gamma(1/cv**2, cv**2, n_alarm); L = lam.sum(); pr = lam/L; c = 0.0; a = rng.choice(n_alarm, p=pr)
        while c < hours*3600:
            x = rng.exponential(1/L); b = rng.choice(n_alarm, p=pr); r = np.exp(rng.normal(np.log(tau_med), tau_s)) if rng.random() < p else np.inf
            z = r < x; t = min(r, x); nb = a if z else b; T.append(t); SA.append(nb == a); OT.append(nb != a); ST.append(d*1000+a); DY.append(d); Z.append(z); c += t; a = nb
    return tuple(map(np.array, (T, SA, OT, ST, DY, Z)))


def sim_blocks(n_days, hours, n_alarm, base, cv, cvb, block, rng):
    """No return, but the rate of each alarm changes every `block` hours within the day (day factor x block factor, both gamma with mean 1 and coefficients of variation cv and cvb). Also returns strata of one block."""
    T, SA, ST, SB, DY = [], [], [], [], []
    for d in range(n_days):
        nb_ = int(np.ceil(hours/block))+1; lam = base*rng.gamma(1/cv**2, cv**2, n_alarm)[None, :]*rng.gamma(1/cvb**2, cvb**2, (nb_, n_alarm)); c = 0.0; a = rng.choice(n_alarm, p=lam[0]/lam[0].sum())
        while c < hours*3600:
            s = c
            while True:
                j = min(int(c//(block*3600)), nb_-1); L = lam[j].sum(); x = rng.exponential(1/L); end = (j+1)*block*3600
                if c+x < end or j == nb_-1: c += x; b = rng.choice(n_alarm, p=lam[j]/L); break
                c = end
            T.append(c-s); SA.append(b == a); ST.append(d*1000+a); SB.append((d*50+int(s//(block*3600)))*1000+a); DY.append(d); a = b
    return tuple(map(np.array, (T, SA, ST, SB, DY)))


BASE = .012/60                                             # background rate per alarm and second in the simulation
SCEN = {'no return, equal days': (0, .3, 9, 8, 300), 'no return, uneven days': (0, 1.5, 9, 8, 300), '25% return': (.25, 1.5, 9, 8, 300), '10% return': (.10, 1.5, 9, 8, 300), '25% slow return': (.25, 1.5, 30, 8, 300),
        'no return, about 2 runs per stratum': (0, .3, 9, 2.2, 1091), 'no return, about 4 runs per stratum': (0, .3, 9, 5.5, 436), 'no return, about 8 runs per stratum': (0, .3, 9, 11.1, 216), 'no return, about 16 runs per stratum': (0, .3, 9, 22.2, 108),
        'no return, rates change every 2 h': 2, 'no return, rates change every 15 min': .25}
SIDE_SCEN = ['no return, rates change every 15 min']                # reported apart (stage extra), not in the figure tables
FIXED = (30, 60, 180, 300)


def _sim_task(k):
    name, r = k; i = list(SCEN).index(name); rng = rng_for(6, i, r); o = dict(scenario=name, rep=r)
    if not isinstance(SCEN[name], tuple):
        t, sa, st, sb, dy = sim_blocks(300, 8, 10, BASE, 1.0, 1.0, SCEN[name], rng); z = np.zeros(len(t), bool); ot = ~sa
        g, N, M, _ = sums_loo(t, sa, sb, dy); n, m = early_ratio(g, N, M); o['early_block'] = n.sum()/m.sum(); o['prof_block'] = ratio(N.sum(0), M.sum(0)); n, m = early_ratio(g, N, M, (0, 60)); o['p60_block'] = n.sum()/m.sum()
    else:
        p, cv, tm, h, nd = SCEN[name]; t, sa, ot, st, dy, z = sim_days(nd, h, 10, BASE, cv, p, tm, .45, rng)
    o['runs'] = len(t); o['rps'] = len(t)/len(np.unique(st)); nz = max(z.sum(), 1)
    for lab, f in [('ordinary', sums), ('corrected', sums_loo)]:
        g, N, M, K = f(t, sa, st, dy); w, ra = window(g, N.sum(0), M.sum(0)); n, m = early_ratio(g, N, M); o['prof_'+lab] = ra; o['early_'+lab] = n.sum()/m.sum(); o['w_'+lab] = w; n, m = early_ratio(g, N, M, (0, 60)); o['p60_'+lab] = n.sum()/m.sum()
    g, No, Mo, _ = sums_loo(t, ot, st, dy); n, m = early_ratio(g, No, Mo); o['early_other'] = n.sum()/m.sum(); o['prof_other'] = ratio(No.sum(0), Mo.sum(0)); n, m = early_ratio(g, No, Mo, (0, 60)); o['p60_other'] = n.sum()/m.sum(); o['excess_true'] = excess(N, M, K, g, w)/nz if z.any() else np.nan; o['returns'] = int(z.sum()); o['stops'] = int((sa | ot).sum())
    for lab, W in [('estimated', w)]+[(f'{x} s', x) for x in FIXED]:
        c = sa & (t <= W); hit = (c & z).sum(); o['prec '+lab] = hit/c.sum() if c.sum() else np.nan; o['rec '+lab] = hit/z.sum() if z.any() else np.nan; o['joined '+lab] = c.sum()/o['stops']; o['wrong '+lab] = (c & ~z).sum()/o['stops']; o['events '+lab] = (o['stops']-c.sum())/(o['stops']-z.sum())-1
    return o


def st_sim(a):
    S = pd.DataFrame(cached('simulation', _sim_task, [(n, r) for r in range(a.reps) for n in SCEN if n not in SIDE_SCEN], a)); S['o_'] = S.scenario.map(list(SCEN).index); S = S.sort_values(['o_', 'rep'])
    g = np.arange(0, TMAX+STEP, STEP); P = []; W = []; q = lambda v: np.percentile(v, [50, 5, 95], axis=0)
    for n, z in S.groupby('scenario', sort=False):
        for est in ['ordinary', 'corrected', 'other', 'block']:
            if 'prof_'+est not in z or z['prof_'+est].isna().any(): continue
            v = q(np.stack(z['prof_'+est].values)); co = dict(scenario=n, runs_per_stratum=round(z.rps.median(), 2), estimator={'other': 'corrected', 'block': 'corrected, strata of 2 h'}.get(est, est), alarm='other' if est == 'other' else 'same'); P.append(pd.DataFrame(dict(**co, kind='smoothed bin', bin_left_s=g[:-1], bin_right_s=g[1:], ratio_median=v[0], ratio_p5=v[1], ratio_p95=v[2])))
            v = q(z['p60_'+est]); P.append(pd.DataFrame([dict(**co, kind='pooled 0-60 s', bin_left_s=0, bin_right_s=60, ratio_median=v[0], ratio_p5=v[1], ratio_p95=v[2])]))
            m = q(z['early_'+est]); key = n.replace(' ', '_').replace(',', ''); put(f'sim.ratio_0_60.{est}.{key}', v[0], f'as sim.ratio_10_30, all run times 0-60 s together ({est}), scenario: {n}', v[1:]); put(f'sim.ratio_10_30.{est}.{key}', m[0], f'median over {a.reps} simulated data sets of the 10-30 s ratio ({est}; lo and hi are the 5th and 95th percentiles), scenario: {n}', m[1:])
        put(f'sim.runs_per_stratum.{key}', z.rps.median(), f'median number of runs per stratum, scenario: {n}')
        for lab in ['estimated']+[f'{x} s' for x in FIXED]:
            r = dict(scenario=n, rule=lab, window_median_s=z.w_corrected.median() if lab == 'estimated' else float(lab[:-2])); r['window_p5'], r['window_p95'] = z.w_corrected.quantile([.05, .95]) if lab == 'estimated' else (np.nan, np.nan); r['share_window_above_0'] = (z.w_corrected > 0).mean() if lab == 'estimated' else np.nan
            for c, nm in [('prec', 'precision'), ('rec', 'recall'), ('joined', 'share_of_stops_joined'), ('wrong', 'share_of_stops_joined_wrongly'), ('events', 'relative_error_of_event_count')]:
                v = z[f'{c} {lab}'].dropna(); r[nm], r[nm+'_p5'], r[nm+'_p95'] = q(v) if len(v) else (np.nan,)*3
                if c in ('prec', 'rec', 'events'): put(f'sim.{nm}.{lab.replace(" ", "_")}.{key}', r[nm], f'median {nm.replace("_", " ")} of joining same-alarm stops within the {lab} window (lo and hi: 5th and 95th percentiles), scenario: {n}', (r[nm+'_p5'], r[nm+'_p95']))
            W.append(r)
        put(f'sim.window.{key}', z.w_corrected.median(), f'median estimated window (s), scenario: {n}', z.w_corrected.quantile([.05, .95]).values); put(f'sim.false_window.{key}' if z.returns.sum() == 0 else f'sim.window_found.{key}', (z.w_corrected > 0).mean(), 'share of simulated data sets with an estimated window above 0')
        if z.returns.sum(): put(f'sim.excess_over_true.{key}', z.excess_true.median(), 'median of excess stops over true returns', z.excess_true.quantile([.05, .95]).values)
    pd.concat(P).round(4).to_csv(a.out/'fig4_simulation.csv', index=False); pd.DataFrame(W).round(4).to_csv(a.out/'fig4_windows.csv', index=False)


# ---------------------------------------------------------------- which alarm pairs carry the other-alarm excess
def pair_events(q, W=30.0, half=None):
    """One row per stop that counts, with its share in the corrected (leave-own-run-out) numerator or denominator for run times 0-W against the background 60-300 s of the same day and previous alarm."""
    t, same, oth, st, day = arrays(q); s, si = np.unique(st, return_inverse=True); n = np.bincount(si).astype(float); S = lambda v: np.bincount(si, v, len(s))
    e1 = np.clip(t, None, W); e0 = (np.clip(t, None, BG[1])-BG[0]).clip(0); stop = same | oth; early = stop & (t < W); late = stop & (t >= BG[0]) & (t < BG[1])
    x = pd.DataFrame(dict(pa=q.p_alarm.values, na=q.n_alarm.values, day=day, n1=np.where(early, S(e0)[si]/n[si], 0), m1=np.where(late, (S(e1)[si]-e1)/n[si], 0), k1=early.astype(int), k0=late.astype(int), same=same))
    return x[(x.k1 == 1) | (x.k0 == 1)]


def pair_table(x):
    """Excess per ordered pair = (N-M) x stops from the same previous alarm per unit of N, so that the pairs of one previous alarm add up."""
    y = x[~x.same]; c = y.groupby('pa')[['k1', 'n1']].sum(); c = (c.k1/c.n1.where(c.n1 > 0)).fillna(0); T = y.groupby(['pa', 'na'])[['k1', 'k0', 'n1', 'm1']].sum().reset_index()
    T['excess'] = (T.n1-T.m1)*T.pa.map(c); T['ratio'] = T.n1/T.m1.where(T.m1 > 0); return T.sort_values('excess', ascending=False).reset_index(drop=True), c


def links_from(T, share=.8, kmin=5):
    """Pairs that together hold `share` of the summed excess of a table, largest first, with at least kmin early stops."""
    if T.excess.sum() <= 0: return []
    z = T[(T.k1 >= kmin) & (T.excess > 0)]; j = int(np.searchsorted(z.excess.cumsum().values, share*T.excess.sum()))+1; return [tuple(v) for v in z[['pa', 'na']].values[:j]]


def groups_from(links):
    par = {}
    def find(v):
        par.setdefault(v, v)
        while par[v] != v: v = par[v]
        return v
    for p, q_ in links: par[find(p)] = find(q_)
    G = {}
    for v in list(par): G.setdefault(find(v), []).append(v)
    return sorted([sorted(v) for v in G.values()], key=lambda v: -len(v))


def regroup(q, links=None, groups=None):
    """Early ratios and window when linked alarms count as the same alarm. links: only the linked pairs themselves (either order); groups: all alarms of a group."""
    t, same, oth, st, day = arrays(q); p, n = q.p_alarm.values, q.n_alarm.values
    if groups is not None: gid = {v: i for i, z in enumerate(groups) for v in z}; m = np.array([gid.get(x, -1) == gid.get(y, -2) for x, y in zip(p, n)])
    else: L = set(links or []) | {(y, x) for x, y in (links or [])}; m = np.array([(x, y) in L for x, y in zip(p, n)]) if L else np.zeros(len(p), bool)
    s2 = same | (oth & m); o2 = oth & ~m; g, N, M, K = sums_loo(t, s2, st, day); _, No, Mo, Ko = sums_loo(t, o2, st, day); return g, N, M, K, No, Mo, Ko


def st_pairs(Q, a, win_rows):
    units = sorted(Q.equipment_ID.unique()); PT = []; GR = []; GL = []; ALL = {}
    for iu, u in enumerate(units):
        q = Q[Q.equipment_ID == u].copy(); days = np.sort(q.day.unique()); first = q.day.isin(days[:len(days)//2]); x = pair_events(q); T, c = pair_table(x); tot = T.excess.sum(); nd = len(days); some = lambda v: v if CLEAR else np.nan
        y = x[~x.same].copy(); y['k'] = y.pa+'>'+y.na; ks = (T.pa+'>'+T.na).tolist(); ix = {k: i for i, k in enumerate(ks)}; D_ = np.zeros((len(ks), nd)); NN = D_.copy(); MM = D_.copy(); i = y.k.map(ix).values; np.add.at(NN, (i, y.day.values), y.n1.values); np.add.at(MM, (i, y.day.values), y.m1.values)
        C = day_weights(nd, a.boot, 7, iu); BN, BM = C@NN.T, C@MM.T; cc = T.pa.map(c).values; BE = (BN-BM)*cc; CLEAR = np.percentile(BE.sum(1), 2.5) > 0; T['excess_lo'], T['excess_hi'] = np.percentile(BE, [2.5, 97.5], axis=0)
        with np.errstate(all='ignore'): R = np.where(BM > 0, BN/BM, np.inf); T['ratio_lo'], T['ratio_hi'] = np.percentile(R, 2.5, 0), np.percentile(R, 97.5, 0)
        ALL[u] = (links_from(T), T)
        x1, x2 = pair_events(q[first]), pair_events(q[~first]); T1, T2 = pair_table(x1)[0], pair_table(x2)[0]; h = T.merge(T1[['pa', 'na', 'excess', 'k1']].rename(columns=dict(excess='excess_h1', k1='k1_h1')), how='left', on=['pa', 'na']).merge(T2[['pa', 'na', 'excess', 'k1']].rename(columns=dict(excess='excess_h2', k1='k1_h2')), how='left', on=['pa', 'na']).fillna(dict(excess_h1=0, excess_h2=0, k1_h1=0, k1_h2=0))
        rv = {(p, n): (e, r, k) for p, n, e, r, k in zip(T.pa, T.na, T.excess, T.ratio, T.k1)}; h['reverse_excess'] = [rv.get((n, p), (0, np.nan, 0))[0] for p, n in zip(h.pa, h.na)]; h['reverse_ratio'] = [rv.get((n, p), (0, np.nan, 0))[1] for p, n in zip(h.pa, h.na)]; h['reverse_early_stops'] = [rv.get((n, p), (0, np.nan, 0))[2] for p, n in zip(h.pa, h.na)]
        h['rank'] = np.arange(1, len(h)+1); h['share_of_excess'] = h.excess/tot; h['cum_share'] = h.excess.cumsum()/tot; h['unit'] = u; PT.append(h)
        put(f'pairs.early_other_stops.{u}', T.k1.sum(), 'stops within 30 s after a restart with a different alarm'); put(f'pairs.excess.{u}', tot, 'part of them beyond the background of the same day and previous alarm', ci95(BE.sum(1))); put(f'pairs.n_pairs.{u}', int((T.k1 > 0).sum()), 'ordered alarm pairs with at least one such stop')
        for k in (1, 5, 10): put(f'pairs.top{k}_share.{u}', some(T.excess[:k].sum()/tot), f'share of the summed excess in the {k} largest ordered pairs (ranked and measured on the same days; signed sum, so it can pass 1); empty where the summed excess is not clearly above 0', ci95(BE[:, :k].sum(1)/BE.sum(1)) if CLEAR else None)
        big = h[(h.k1+h.k0) >= 20]; put(f'pairs.share_with_ratio_above_2.{u}', (big.n1 > 2*big.m1).mean(), 'share of ordered pairs with at least 20 early or background stops whose own ratio (0-30 s) is above 2'); put(f'pairs.n_frequent.{u}', len(big), 'ordered pairs with at least 20 early or background stops')
        put(f'pairs.half_rank_correlation.{u}', big[['excess_h1', 'excess_h2']].corr('spearman').iloc[0, 1], 'Spearman correlation of the pair excess between the first and the second half of the days (pairs with at least 20 stops)')
        a1 = set(zip(T1.pa[:10], T1.na[:10])); a2 = set(zip(T2.pa[:10], T2.na[:10])); put(f'pairs.top10_overlap.{u}', len(a1 & a2), 'pairs that are among the ten largest in both halves')
        for k in (5, 10): z = T2.set_index(['pa', 'na']).excess; put(f'pairs.top{k}_share_other_half.{u}', some(sum(z.get(tuple(v), 0) for v in T1[['pa', 'na']].values[:k])/T2.excess.sum()), f'share of the second-half excess in the {k} largest pairs of the first half (free of selection)')
        top = h[h['rank'] <= 10]; put(f'pairs.reverse_also_in_excess.{u}', int((top.reverse_excess > 0).sum()), 'of the ten largest pairs, how many have an excess in the reverse order too'); put(f'pairs.reverse_ratio_above_2.{u}', int((top.reverse_ratio > 2).sum()), 'of the ten largest pairs, how many have a reverse ratio above 2')
        # groups found on one half, applied to the other
        for lab, (qf, qa, Tf) in {'found on first half, applied to second': (q[first], q[~first], T1), 'found on second half, applied to first': (q[~first], q[first], T2)}.items():
            L = links_from(Tf); G = groups_from(L); GL += [dict(unit=u, direction=lab, group=i+1, size=len(v), alarms=' '.join(v), links=sum(1 for p, n in L if p in v), share_of_runs_after_these_alarms=round(float(qa.p_alarm.isin(v).mean()), 4), share_of_other_stops_inside_group=round(float((qa.oth & qa.p_alarm.isin(v) & qa.n_alarm.isin(v)).sum()/max(qa.oth.sum(), 1)), 4)) for i, v in enumerate(G)]; Ta = pair_table(pair_events(qa))[0]; hit = Ta.set_index(['pa', 'na']).excess
            for how, kw in {'separate alarms': {}, 'linked pairs count as same': dict(links=L), 'groups count as same': dict(groups=G)}.items():
                g, N, M, K, No, Mo, Ko = regroup(qa, **kw); C2 = day_weights(len(N), a.boot, 8, iu, int(lab.startswith('found on second'))); r = dict(unit=u, direction=lab, treatment=how, n_links=len(L), n_groups=len(G), largest_group=len(G[0]) if G else 0)
                for nm, (A, B_) in dict(same=(N, M), other=(No, Mo)).items():
                    for er in [(10, 30), (0, 30)]: n, m = early_ratio(g, A, B_, er); lo, hi = ci95((C2@n)/(C2@m)); r[f'ratio_{nm}_{er[0]}_{er[1]}'] = n.sum()/m.sum(); r[f'ratio_{nm}_{er[0]}_{er[1]}_lo'] = lo; r[f'ratio_{nm}_{er[0]}_{er[1]}_hi'] = hi
                r['window_s'] = window(g, N.sum(0), M.sum(0))[0]; r['window_lo'], r['window_hi'] = ci95([window(g, v, w_)[0] for v, w_ in zip(C2@N, C2@M)]); r['window_other_s'] = window(g, No.sum(0), Mo.sum(0))[0]; r['other_stops_0_30'] = Ko.sum(0)[g[1:] <= 30].sum(); r['joined_stops_in_window'] = K.sum(0)[g[1:] <= r['window_s']].sum(); GR.append(r)
                if how != 'linked pairs count as same' and lab.startswith('found on first') and L: win_rows.append(dict(unit=u, setting='second half, '+('alarm groups of first half' if how.startswith('groups') else 'separate alarms'), window_s=r['window_s'], lo=r['window_lo'], hi=r['window_hi'], ratio_same_10_30=r['ratio_same_10_30'], ratio_other_10_30=r['ratio_other_10_30']))
                k = {'separate alarms': 'separate', 'linked pairs count as same': 'links', 'groups count as same': 'groups'}[how]; d = 'h2' if lab.startswith('found on first') else 'h1'
                put(f'groups.ratio_other_10_30.{k}.{d}.{u}', r['ratio_other_10_30'], f'other-alarm ratio 10-30 s, {how}; {lab}', (r['ratio_other_10_30_lo'], r['ratio_other_10_30_hi'])); put(f'groups.window.{k}.{d}.{u}', r['window_s'], f'return window (s), {how}; {lab}', (r['window_lo'], r['window_hi']))
            # chance control: the same number of links drawn at random, in proportion to the background frequency of the pair
            pool = Tf[~pd.Series(list(zip(Tf.pa, Tf.na)), index=Tf.index).isin(L)]; rg = rng_for(9, iu, int(lab.startswith('found on second'))); v = []
            for _ in range(100):
                pr = (pool.m1+1e-9)/(pool.m1+1e-9).sum(); j = rg.choice(len(pool), size=min(len(L), (pool.m1 > 0).sum()), replace=False, p=pr.values); g, N, M, K, No, Mo, _k = regroup(qa, links=[tuple(z) for z in pool[['pa', 'na']].values[j]]); n, m = early_ratio(g, No, Mo); v.append(n.sum()/m.sum())
            GR.append(dict(unit=u, direction=lab, treatment='random links (median of 100)', n_links=len(L), ratio_other_10_30=np.median(v), ratio_other_10_30_lo=np.percentile(v, 5), ratio_other_10_30_hi=np.percentile(v, 95)))
    # groups learned on the other machines only: a pair counts (either order) if it is in the 80% list of at least two other machines
    SM = {}
    for iu, u in enumerate(units):
        q = Q[Q.equipment_ID == u]; cnt = {}
        for v in units:
            if v != u:
                for f in {frozenset(z) for z in ALL[v][0]}: cnt[f] = cnt.get(f, 0)+1
        L = [tuple(sorted(f)) for f, c_ in cnt.items() if c_ >= 2]; G = groups_from(L); T = ALL[u][1]; inside = [any(p in z and n in z for z in G) for p, n in zip(T.pa, T.na)]; GL += [dict(unit=u, direction='found on the other machines, applied to all days', group=i+1, size=len(v), alarms=' '.join(v), links=len(L), share_of_runs_after_these_alarms=round(float(q.p_alarm.isin(v).mean()), 4), share_of_other_stops_inside_group=round(float((q.oth & q.p_alarm.isin(v) & q.n_alarm.isin(v)).sum()/q.oth.sum()), 4)) for i, v in enumerate(G)]
        put(f'groups.other_machines.alarms.{u}', [' '.join(v) for v in G], 'alarm groups learned on the other machines only'); put(f'groups.other_machines.share_of_excess.{u}', T.excess[inside].sum()/T.excess.sum() if T.excess.sum() > 0 else np.nan, 'share of the summed other-alarm excess of this machine that lies inside those groups')
        for how, kw in {'separate alarms': {}, 'groups count as same': dict(groups=G)}.items():
            g, N, M, K, No, Mo, Ko = regroup(q, **kw); C = day_weights(len(N), a.boot, 14, iu); r = dict(unit=u, direction='found on the other machines, applied to all days', treatment=how, n_links=len(L), n_groups=len(G), largest_group=len(G[0]) if G else 0)
            for nm, (A, B_) in dict(same=(N, M), other=(No, Mo)).items():
                for er in [(10, 30), (0, 30)]: n, m = early_ratio(g, A, B_, er); r[f'ratio_{nm}_{er[0]}_{er[1]}'] = n.sum()/m.sum(); r[f'ratio_{nm}_{er[0]}_{er[1]}_lo'], r[f'ratio_{nm}_{er[0]}_{er[1]}_hi'] = ci95((C@n)/(C@m)); z = SM.setdefault((how, nm, er), [0, 0, 0, 0]); SM[how, nm, er] = [z[0]+n.sum(), z[1]+m.sum(), z[2]+C@n, z[3]+C@m]
            r['window_s'] = window(g, N.sum(0), M.sum(0))[0]; r['window_lo'], r['window_hi'] = ci95([window(g, v, w_)[0] for v, w_ in zip(C@N, C@M)]); r['window_other_s'] = window(g, No.sum(0), Mo.sum(0))[0]; r['other_stops_0_30'] = Ko.sum(0)[g[1:] <= 30].sum(); GR.append(r)
            if G and how.startswith('groups'): put(f'groups.other_machines.ratio_other_10_30.{u}', r['ratio_other_10_30'], 'other-alarm ratio 10-30 s when the groups learned on the other machines count as the same alarm', (r['ratio_other_10_30_lo'], r['ratio_other_10_30_hi'])); put(f'groups.other_machines.window.{u}', r['window_s'], 'return window (s) with those groups', (r['window_lo'], r['window_hi']))
    r = {}
    for (how, nm, er), z in SM.items(): k = f'ratio_{nm}_{er[0]}_{er[1]}'; r.setdefault(how, dict(unit='all', direction='found on the other machines, applied to all days', treatment=how)).update({k: z[0]/z[1], k+'_lo': ci95(z[2]/z[3])[0], k+'_hi': ci95(z[2]/z[3])[1]})
    GR += list(r.values()); v = r['groups count as same']; put('groups.other_machines.ratio_other_10_30.all', v['ratio_other_10_30'], 'the same, five machines together', (v['ratio_other_10_30_lo'], v['ratio_other_10_30_hi'])); put('groups.other_machines.ratio_same_10_30.all', v['ratio_same_10_30'], 'same-alarm (or same-group) ratio 10-30 s with those groups, five machines together', (v['ratio_same_10_30_lo'], v['ratio_same_10_30_hi']))
    P = pd.concat(PT)[['unit', 'rank', 'pa', 'na', 'k1', 'k0', 'ratio', 'ratio_lo', 'ratio_hi', 'excess', 'excess_lo', 'excess_hi', 'share_of_excess', 'cum_share', 'reverse_excess', 'reverse_ratio', 'reverse_early_stops', 'excess_h1', 'excess_h2', 'k1_h1', 'k1_h2']].rename(columns=dict(pa='previous_alarm', na='next_alarm', k1='stops_0_30s', k0='stops_60_300s'))
    P[P.stops_0_30s+P.stops_60_300s >= 5].round(4).to_csv(a.out/'pairs_excess.csv', index=False); pd.DataFrame(GR).round(4).to_csv(a.out/'pairs_groups.csv', index=False); pd.DataFrame(GL).to_csv(a.out/'pairs_group_members.csv', index=False)


# ---------------------------------------------------------------- accounting
def st_account(pi, Q, W, a):
    ret = np.zeros(len(pi), bool); w = Q.equipment_ID.map(W); back = Q.same & (Q.dur <= w); ret[Q.row[back].values+1] = True; jr = np.zeros(len(pi)); jr[Q.row[back].values] = Q.dur[back].values
    pi = pi.assign(ret=ret, jr=jr, day=pi.t0.dt.strftime('%Y%m%d')); Q = Q.assign(back=back.values, first=~ret[Q.row.values-1]); rows = []; top = []; hold = []; tot = None
    for iu, u in enumerate(sorted(W)):
        d = pi[pi.equipment_ID == u]; di, dl = pd.factorize(d.day, sort=True); nd = len(dl); s = (d.type == 'downtime').values; x = d.dur.values; S = lambda v: np.bincount(di, v, nd); lg = s & (x >= LONG)
        V = dict(P=S(np.where(d.type == 'production', x, 0)), n=S(s.astype(float)), S=S(np.where(s, x, 0)), n3=S(lg.astype(float)), S3=S(np.where(lg, x, 0)), m=S(d.ret.values.astype(float)), Sr=S(np.where(d.ret, x, 0)), R=S(d.jr.values)); C = day_weights(nd, a.boot, 10, iu)
        F = {'stops': (lambda v: v['n'], lambda v: v['n']-v['m'], lambda v: v['n3'], 'number of stop events'),
             'MTBF_min': (lambda v: v['P']/60/v['n'], lambda v: v['P']/60/(v['n']-v['m']), lambda v: (v['P']+v['S']-v['S3'])/60/v['n3'], 'production time per stop event (min); with the threshold, unlogged short stops count as up time'),
             'MTTR_s': (lambda v: v['S']/v['n'], lambda v: (v['S']+v['R'])/(v['n']-v['m']), lambda v: v['S3']/v['n3'], 'mean duration of a stop event (s); a joined event lasts from its first stop to the end of its last, short runs included'),
             'stop_time_covered': (lambda v: v['S']/v['S'], lambda v: v['S']/v['S'], lambda v: v['S3']/v['S'], 'share of all stop time inside the counted events'),
             'availability': (lambda v: v['P']/(v['P']+v['S']), lambda v: (v['P']-v['R'])/(v['P']+v['S']), lambda v: (v['P']+v['S']-v['S3'])/(v['P']+v['S']), 'production over production plus stop time as each version of the record shows it'),
             'MTBF_min_strict': (lambda v: v['P']/60/v['n'], lambda v: (v['P']-v['R'])/60/(v['n']-v['m']), lambda v: v['P']/60/v['n3'], 'as MTBF_min, but joined short runs are taken out of the up time and unlogged stops are not added to it')}
        A = {k: v.sum() for k, v in V.items()}; Bt = {k: C@v for k, v in V.items()}; tot = A if tot is None else {k: tot[k]+A[k] for k in A}
        for k, (*fs, de) in F.items():
            r = dict(unit=u, measure=k)
            for lab, f in zip(['as_recorded', 'joined_within_window', 'threshold_3min'], fs): ci = ci95(f(Bt)); r[lab] = f(A); r[lab+'_lo'], r[lab+'_hi'] = ci; put(f'acc.{k}.{lab}.{u}', f(A), f'{de}; {lab.replace("_", " ")}', ci)
            rows.append(r)
        put(f'acc.share_of_stops_joined.{u}', A['m']/A['n'], 'share of stops that become part of an earlier event', ci95(Bt['m']/Bt['n'])); put(f'acc.stop_time_in_returns.{u}', A['Sr']/A['S'], 'share of stop time in the joined (returning) stops', ci95(Bt['Sr']/Bt['S']))
        z = d[s]; cs = [z.alarm.value_counts(), z.alarm[~z.ret].value_counts(), z.alarm[z.dur >= LONG].value_counts()]
        for lab, v in zip(['as_recorded', 'joined_within_window', 'threshold_3min'], cs):
            top += [dict(unit=u, version=lab, rank=i+1, alarm=al, events=int(n), share=n/v.sum()) for i, (al, n) in enumerate(v.head(5).items())]; put(f'acc.top5.{lab}.{u}', v.index[:5].tolist(), f'five most frequent alarms, {lab.replace("_", " ")}')
            if lab != 'as_recorded':
                al = cs[0].index[cs[0] >= 20]; put(f'acc.top5_kept.{lab}.{u}', len(set(v.index[:5]) & set(cs[0].index[:5])), 'alarms of the recorded top five that stay in the top five'); put(f'acc.rank_correlation.{lab}.{u}', pd.DataFrame(dict(x=cs[0][al], y=v.reindex(al).fillna(0))).corr('spearman').iloc[0, 1], 'Spearman correlation of the alarm counts with the recorded ones (alarms with at least 20 stops)')
        q = Q[Q.equipment_ID == u]
        def H(z, name, k_):
            dy = pd.factorize(z.day, sort=True)[0]; b = np.bincount(dy, z.back); n = np.bincount(dy).astype(float); C_ = day_weights(len(n), a.boot, 11, iu, k_); t, e = z.dur.values, z.same.values; o = np.argsort(t); km = np.cumprod(1-e[o]/np.arange(len(t), 0, -1)); j = np.searchsorted(t[o], W[u], 'right')-1
            hold.append(dict(level=name[0], unit=u, alarm=name[1], restarts=len(z), window_s=W[u], share_holds=1-b.sum()/n.sum(), lo=ci95(1-(C_@b)/(C_@n))[0], hi=ci95(1-(C_@b)/(C_@n))[1], share_holds_if_not_cut_short=km[j] if j >= 0 else 1.0)); return hold[-1]
        r = H(q, ('machine, all restarts', 'all'), 0); put(f'hold.all.{u}', r['share_holds'], 'share of restarts after which the same alarm does not come back within the window', (r['lo'], r['hi'])); r = H(q[q['first']], ('machine, first restart of an event', 'all'), 1); put(f'hold.first.{u}', r['share_holds'], 'the same for the first restart after a new event', (r['lo'], r['hi']))
        r = H(q[~q['first']], ('machine, restart after a return', 'all'), 2); put(f'hold.after_return.{u}', r['share_holds'], 'the same for restarts after a stop that was itself a return', (r['lo'], r['hi']))
        vc = q.p_alarm.value_counts()
        for k_, al in enumerate(vc.index[vc >= 200]): H(q[q.p_alarm == al], ('machine and alarm', al), 100+k_)
    h = pd.DataFrame(hold); vc = Q.p_alarm.value_counts(); ex = []; Q['ud'] = Q.equipment_ID+Q.day
    for k_, al in enumerate(vc.index[vc >= 200]): z = Q[Q.p_alarm == al]; dy = pd.factorize(z.ud)[0]; b = np.bincount(dy, z.back); n = np.bincount(dy).astype(float); C_ = day_weights(len(n), a.boot, 12, k_); ci = ci95(1-(C_@b)/(C_@n)); ex.append(dict(level='alarm, all machines', unit='all', alarm=al, restarts=len(z), window_s=np.nan, share_holds=1-b.sum()/n.sum(), lo=ci[0], hi=ci[1], machines=z.equipment_ID.nunique())); put(f'hold.alarm.{al}', ex[-1]['share_holds'], f'share of restarts that hold after alarm {al}, all machines, window of each machine', ci)
    pd.concat([h, pd.DataFrame(ex)]).round(4).to_csv(a.out/'fig6_holds.csv', index=False); pd.DataFrame(rows).round(5).to_csv(a.out/'fig6_accounting.csv', index=False); pd.DataFrame(top).round(4).to_csv(a.out/'fig6_top5.csv', index=False)
    put('acc.stops.as_recorded.all', tot['n'], 'number of stops, all machines'); put('acc.stops.joined_within_window.all', tot['n']-tot['m'], 'number of events after joining, all machines'); put('acc.stops.threshold_3min.all', tot['n3'], 'number of stops of at least 3 min, all machines'); put('acc.share_of_stops_joined.all', tot['m']/tot['n'], 'share of stops joined, all machines'); put('acc.stop_time_covered.threshold_3min.all', tot['S3']/tot['S'], 'share of stop time in stops of at least 3 min, all machines')


# ---------------------------------------------------------------- description of the data
def st_describe(pi, Q, a):
    put('data.intervals', len(pi), 'rows (state intervals) in the event log'); put('data.machines', pi.equipment_ID.nunique(), 'machines'); put('data.first_day', str(pi.t0.min().date()), 'first day in the log (UTC)'); put('data.last_day', str(pi.t0.max().date()), 'last day in the log (UTC)'); s = pi.type == 'downtime'; put('data.alarm_codes', pi.alarm[s].nunique(), 'different alarm codes among the stops')
    put('data.machine_days', pi.assign(d=pi.t0.dt.date).groupby('equipment_ID').d.nunique().sum(), 'machine-days with at least one interval')
    for u, d in list(pi.groupby('equipment_ID'))+[('all', pi)]:
        z = d[d.type == 'downtime']; q = Q if u == 'all' else Q[Q.equipment_ID == u]; put(f'data.stops.{u}', len(z), 'stops (rows of type downtime)'); put(f'data.stop_hours.{u}', z.dur.sum()/3600, 'recorded stop time (h)'); put(f'data.production_hours.{u}', d.dur[d.type == 'production'].sum()/3600, 'recorded production time (h)'); put(f'data.slow_hours.{u}', d.dur[d.type == 'performance_loss'].sum()/3600, 'recorded time at reduced speed (performance_loss, h)')
        put(f'data.days.{u}', d.t0.dt.date.nunique(), 'days with at least one interval'); put(f'data.stops_under_3min.{u}', (z.dur < LONG).mean(), 'share of stops shorter than 3 min'); put(f'data.stop_time_under_3min.{u}', z.dur[z.dur < LONG].sum()/z.dur.sum(), 'share of stop time in stops shorter than 3 min'); put(f'data.stop_median_s.{u}', z.dur.median(), 'median stop duration (s)')
        if u != 'all': put(f'data.span.{u}', f'{d.t0.min().date()} to {d.t0.max().date()}', 'first and last day'); put(f'data.alarm_codes.{u}', z.alarm.nunique(), 'different alarm codes among the stops')
        nt = d.groupby('equipment_ID').type.shift(-1)[z.index]; put(f'data.stops_directly_to_production.{u}', len(q)/len(z), 'share of stops followed directly by a production run that enters the analysis'); put(f'data.stops_then_slow.{u}', (nt == 'performance_loss').mean(), 'share of stops followed by a reduced-speed state')
        put(f'data.run_median_s.{u}', q.dur.median(), 'median run time (s) of the runs that enter the analysis'); put(f'data.run_end.same_alarm.{u}', q.same.mean(), 'share of runs that end in a stop with the same alarm'); put(f'data.run_end.other_alarm.{u}', q.oth.mean(), 'share of runs that end in a stop with a different alarm')
        for k in ['performance_loss', 'scheduled_downtime', 'idle', 'production']: put(f'data.run_end.{k}.{u}', (q.n_type == k).mean(), f'share of runs that end in a row of type {k} (censored)')


# ---------------------------------------------------------------- two questions about single machines
def st_extra(Q, a):
    """(1) The second same-alarm peak of s_1 at 80-94 s. (2) The change of s_5 during the record."""
    cnt = lambda z, x, y, ev='same': (int(((z.dur >= x) & (z.dur < y) & z[ev]).sum()), (z.dur.clip(upper=y)-x).clip(lower=0).sum()/60)
    rate = lambda z, *w: (lambda r: r[0]/r[1] if r[1] > 0 else np.nan)(tuple(map(sum, zip(*[cnt(z, *v) for v in w]))))
    q = Q[Q.equipment_ID == 's_1'].copy(); days = np.sort(q.day.unique()); q['half'] = np.where(q.day.isin(days[:len(days)//2]), 'first half', 'second half'); PK = (80, 94); SIDE = [(62, 78), (98, 120)]; inpk = q[(q.dur >= PK[0]) & (q.dur < PK[1]) & q.same]; al = inpk.p_alarm.value_counts(); top = al.index[0]
    sets = {'all': q, top: q[q.p_alarm == top], f'all but {top}': q[q.p_alarm != top], f'{top}, first half': q[(q.p_alarm == top) & (q.half == 'first half')], f'{top}, second half': q[(q.p_alarm == top) & (q.half == 'second half')]}
    pd.DataFrame([dict(runs=n, bin_left_s=x, bin_right_s=x+2, same_stops=cnt(z, x, x+2)[0], exposure_min=cnt(z, x, x+2)[1], rate_per_min=rate(z, (x, x+2))) for n, z in sets.items() for x in range(0, 200, 2)]).round(4).to_csv(a.out/'extra_s1_profile.csv', index=False)
    put('s1_peak.alarm', top, 'alarm with most same-alarm stops at 80-94 s of run time in s_1'); put('s1_peak.share_of_alarm', al.iloc[0]/al.sum(), f'share of the same-alarm stops at 80-94 s in s_1 that carry {top}'); o = q[(q.dur >= 98) & (q.dur < 300) & q.same]; put('s1_peak.share_of_alarm_98_300', (o.p_alarm == top).mean(), f'the same share at 98-300 s'); put('s1_peak.stops', len(inpk), 'same-alarm stops at 80-94 s in s_1')
    for i, (n, z) in enumerate(sets.items()):
        d = pd.factorize(z.day, sort=True)[0]; m = np.zeros((d.max()+1, 4)); vals = [((z.dur >= PK[0]) & (z.dur < PK[1]) & z.same).astype(float), (z.dur.clip(upper=PK[1])-PK[0]).clip(lower=0), sum(((z.dur >= x) & (z.dur < y) & z.same).astype(float) for x, y in SIDE), sum((z.dur.clip(upper=y)-x).clip(lower=0) for x, y in SIDE)]
        for j, v in enumerate(vals): m[:, j] = np.bincount(d, v)
        b = day_weights(len(m), a.boot, 15, i)@m; put('s1_peak.ratio.'+n.replace(' ', '_').replace(',', ''), rate(z, PK)/rate(z, *SIDE), f'same-alarm stop rate at 80-94 s over that at 62-78 and 98-120 s, s_1, runs: {n}', ci95((b[:, 0]/b[:, 1])/(b[:, 2]/b[:, 3])))
    rows = []
    for n in ['all', top, f'all but {top}']:
        for lab, kw in {'60-300 s': {}, '120-600 s': dict(bg=(120, 600)), '60-300 s without 78-96 s': dict(hole=(78, 96))}.items():
            t, e, _, st, day = arrays(sets[n]); g, N, M, K = sums_loo(t, e, st, day, **kw); x, y = early_ratio(g, N, M); C = day_weights(len(N), a.boot, 16, 0); w, r = window(g, N.sum(0), M.sum(0)); mid = (g[:-1] >= 27.5) & (g[:-1] < 50); lo, hi = ci95((C@x)/(C@y)); wl, wh = boot_window(g, N, M, a.boot, (16, 1))
            rows.append(dict(runs=n, background=lab, ratio_same_10_30=x.sum()/y.sum(), lo=lo, hi=hi, window_s=w, window_lo=wl, window_hi=wh, ratio_27_50=N[:, mid].sum()/M[:, mid].sum())); k = n.replace(' ', '_')+'.'+lab.replace(' ', '_'); put(f's1_background.ratio.{k}', rows[-1]['ratio_same_10_30'], f'same-alarm ratio 10-30 s in s_1, runs: {n}, background {lab}', (lo, hi)); put(f's1_background.window.{k}', w, f'return window (s) in s_1, runs: {n}, background {lab}', (wl, wh)); put(f's1_background.ratio_27_50.{k}', rows[-1]['ratio_27_50'], f'same-alarm ratio 27.5-50 s in s_1, runs: {n}, background {lab}')
    pd.DataFrame(rows).round(4).to_csv(a.out/'extra_s1_background.csv', index=False)
    # s_5
    q = Q[Q.equipment_ID == 's_5'].copy(); days = np.sort(q.day.unique()); q['half'] = np.where(q.day.isin(days[:len(days)//2]), 1, 2); q['month'] = q.t0.dt.strftime('%Y-%m'); put('s5_change.half_boundary', str(days[len(days)//2]), 'first day of the second half of the recorded days of s_5'); rows = []
    def est(z, i):
        t, e, _, st, day = arrays(z); g, N, M, K = sums_loo(t, e, st, day); x, y = early_ratio(g, N, M); C = day_weights(len(N), a.boot, 17, i)
        with np.errstate(all='ignore'): lo, hi = ci95((C@x)/(C@y)); r = x.sum()/y.sum() if y.sum() > 0 else np.nan
        return dict(runs=len(z), days=len(N), ratio_same_10_30=r, lo=lo, hi=hi, window_s=window(g, N.sum(0), M.sum(0))[0], same_stops_10_30=cnt(z, 10, 30)[0], rate_10_30=rate(z, (10, 30)), rate_60_300=rate(z, (60, 300)))
    main_al = q.p_alarm.value_counts(); main_al = main_al.index[main_al >= 200]
    for i, (m, z) in enumerate(q.groupby('month')): rows.append(dict(part='month', period=m, alarm='all', **est(z, i), **{f'share_{k}': (z.p_alarm == k).mean() for k in main_al[:4]}))
    for h in (1, 2):
        z = q[q.half == h]; rows.append(dict(part='half', period=f'half {h}', alarm='all', **est(z, 50+h)))
        for j, k in enumerate(main_al): y = z[z.p_alarm == k]; rows += [dict(part='half', period=f'half {h}', alarm=k, **est(y, 60+10*j+h))] if len(y) >= 50 else []
        for j, k in enumerate(main_al[:4]): rows.append(dict(part='half', period=f'half {h}', alarm=f'all but {k}', **est(z[z.p_alarm != k], 200+10*j+h)))
    pd.DataFrame(rows).round(4).to_csv(a.out/'extra_s5_change.csv', index=False)
    for r in rows:
        if r['part'] == 'half': k = r['alarm'].replace(' ', '_')+'.'+r['period'].replace(' ', ''); put(f's5_change.ratio.{k}', r['ratio_same_10_30'], f'same-alarm ratio 10-30 s in s_5, {r["period"]}, alarm: {r["alarm"]}', (r['lo'], r['hi'])); put(f's5_change.window.{k}', r['window_s'], f'return window (s) in s_5, {r["period"]}, alarm: {r["alarm"]}')
    # one change point in the rate of early same-alarm stops (10-30 s), days in order: largest Poisson likelihood gain over all splits, days permuted for the null
    out = []
    for n, z in [('all', q)]+[(k, q[q.p_alarm == k]) for k in main_al[:4]]+[(f'all but {k}', q[q.p_alarm != k]) for k in main_al[:1]]:
        d = pd.factorize(z.day, sort=True)[0]; dl = np.sort(z.day.unique()); k_ = np.bincount(d, (z.dur >= 10) & (z.dur < 30) & z.same).astype(float); e_ = np.bincount(d, (z.dur.clip(upper=30)-10).clip(lower=0))/60; f_ = lambda k, e: np.where(k > 0, k*np.log(np.maximum(k, 1e-9)/np.maximum(e, 1e-9)), 0)
        def scan(k, e): ck, ce = np.cumsum(k), np.cumsum(e); g_ = f_(ck[:-1], ce[:-1])+f_(ck[-1]-ck[:-1], ce[-1]-ce[:-1])-f_(ck[-1:], ce[-1:]); lo = max(10, len(k)//20); i = lo+int(np.argmax(g_[lo:len(g_)-lo])); return g_[i], i
        G, i = scan(k_, e_); rg = rng_for(18, len(out)); nul = [scan(k_[p], e_[p])[0] for p in (rg.permutation(len(k_)) for _ in range(500))]; out.append(dict(alarm=n, change_after=dl[i], gain=G, p_permutation=(1+sum(v >= G for v in nul))/501, rate_before=k_[:i+1].sum()/e_[:i+1].sum(), rate_after=k_[i+1:].sum()/e_[i+1:].sum(), early_same_stops=int(k_.sum())))
        kk = n.replace(' ', '_'); put(f's5_change.day.{kk}', str(dl[i]), f'last day before the best single change of the early (10-30 s) same-alarm stop rate in s_5, alarm: {n}'); put(f's5_change.rate_before.{kk}', out[-1]['rate_before'], 'that rate before the change (stops per running minute)'); put(f's5_change.rate_after.{kk}', out[-1]['rate_after'], 'that rate after the change'); put(f's5_change.p.{kk}', out[-1]['p_permutation'], 'permutation p value of the change (days permuted, 500 times)')
    pd.DataFrame(out).round(5).to_csv(a.out/'extra_s5_changepoint.csv', index=False)
    # (3) rates that change within minutes: a limit of the method, not one machine
    n = SIDE_SCEN[0]; z = pd.DataFrame(cached('simulation_bursts', _sim_task, [(n, r) for r in range(a.reps)], a)); q3 = lambda v: np.percentile(v, [50, 5, 95])
    B_ = [dict(scenario=n, quantity=k, median=q3(z[c])[0], p5=q3(z[c])[1], p95=q3(z[c])[2]) for k, c in {'ratio 10-30 s, corrected, day strata': 'early_corrected', 'ratio 0-60 s, corrected, day strata': 'p60_corrected', 'ratio 10-30 s, corrected, strata of 15 min': 'early_block', 'estimated window (s)': 'w_corrected', 'runs per stratum': 'rps'}.items()]+[dict(scenario=n, quantity='share of logs with a window above 0', median=(z.w_corrected > 0).mean())]
    pd.DataFrame(B_).round(4).to_csv(a.out/'extra_sim_bursts.csv', index=False)
    for r in B_: put('sim_bursts.'+r['quantity'].replace(',', '').replace(' ', '_'), r['median'], f'{r["quantity"]}, simulated logs without returns whose alarm rates change every 15 min (median; lo and hi: 5th and 95th percentiles)', (r.get('p5'), r.get('p95')) if 'p5' in r else None)


STAGES = ['describe', 'windows', 'account', 'pairs', 'extra', 'model', 'sim']


def main():
    p = argparse.ArgumentParser(); p.add_argument('--data', type=Path, default=Path('raw_data.csv')); p.add_argument('--out', type=Path, default=HERE.parent/'results'); p.add_argument('--workers', type=int, default=6); p.add_argument('--boot', type=int, default=2000)
    p.add_argument('--model-boot', type=int, default=100); p.add_argument('--reps', type=int, default=50); p.add_argument('--stages', default=','.join(STAGES)); p.add_argument('--minutes', type=float, default=0); a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True); (a.out/'cache').mkdir(exist_ok=True); t0 = time.time(); a.stop = t0+60*a.minutes if a.minutes else 0; todo = [x for x in STAGES if x in a.stages.split(',')]; say = lambda s: print(f'{time.time()-t0:7.1f} s  {s}', flush=True)
    f = a.out/'numbers_packaging.json'
    if todo == STAGES and not any((a.out/'cache').iterdir()): f.unlink(missing_ok=True)
    def save():                                            # every stage updates the file at once; seeds are fixed per stage, so stage by stage gives the same result as one run
        old = json.loads(f.read_text(encoding='utf-8')) if f.exists() else {}; old.update(NUM); f.write_text(json.dumps(dict(sorted(old.items())), indent=1), encoding='utf-8'); return old
    pi = load(a.data); Q = runs(pi); say(f'{len(pi)} intervals, {len(Q)} runs'); W = st_base(Q, a); save(); say('base')
    for x in todo:
        wr = []
        if x == 'describe': st_describe(pi, Q, a)
        if x == 'windows': wr = st_windows(Q, runs(pi, slow=True), a)
        if x == 'account': st_account(pi, Q, W, a)
        if x == 'pairs': st_pairs(Q, a, wr)
        if x == 'extra': st_extra(Q, a)
        if x == 'model': st_model(Q, a, wr)
        if x == 'sim': st_sim(a)
        if wr:
            pd.DataFrame(wr).to_json(a.out/'cache'/f'rows_{x}.json', orient='records', double_precision=10); w = pd.concat([pd.read_json(a.out/'cache'/f'rows_{y}.json', orient='records').assign(o_=i) for i, y in enumerate(['windows', 'pairs', 'model']) if (a.out/'cache'/f'rows_{y}.json').exists()])
            w.sort_values(['unit', 'o_'], kind='stable').drop(columns='o_').round(4).to_csv(a.out/'fig5_windows.csv', index=False)
            for r in wr:
                if 'component' not in r['setting']: put('win.'+r['setting'].replace(' ', '_')+'.'+r['unit'], r['window_s'], f'return window (s), setting: {r["setting"]}', (r['lo'], r['hi']))
        NUM_ALL = save(); say(x)
    NUM.update(save()); say(f'{len(NUM)} numbers in the file')


if __name__ == '__main__':
    main()
