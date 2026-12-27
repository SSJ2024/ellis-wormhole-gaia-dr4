"""Phase 13 ultra-wide physical fitter (strict superset of locked `phase6_wide.Wide`).

Does NOT modify any frozen Phase 1-12b module. Changes relative to `phase6_wide.Wide`:
  1. Extends crossing-time bounds from [5, 1000] d to [5, 5000] d and grid durations
     with [1500, 2500, 4000] d to capture long-duration 10^6-10^7 km wormholes.
  2. Extends Einstein-radius bound THMAX from 40 mas to 100 mas.
  3. Increases local least-squares refinement budget (`max_nfev=250`, tighter tol
     `1e-7`), keeps top-4 diverse grid seeds + opposite-sign starts for top-2, and
     accepts optional `warm_starts` so subset refits (LOVO/L2VO/CV) do not collapse
     into suboptimal local basins.
"""
import numpy as np
from scipy.optimize import least_squares
import dev_fit as F

DUR_UW = [7, 15, 30, 60, 110, 200, 350, 500, 750, 1000, 1500, 2500]
TE_MIN_UW = 5.0
TE_MAX_UW = 3000.0
THMAX_UW = 100.0
PIE_MAX_UW = 3.0


class UltraWide:
    def __init__(self, s, te_max=TE_MAX_UW, thmax=THMAX_UW, pie_max=PIE_MAX_UW, durations=None):
        self.s = s
        self.thmax = float(thmax)
        self.te_max = float(te_max)
        self.durations = list(durations) if durations is not None else [d for d in DUR_UW if d <= self.te_max]
        if self.te_max not in self.durations and self.te_max > max(self.durations):
            self.durations.append(self.te_max)
        self.lo = np.r_[s.lo, 0.2]
        self.hi = np.r_[s.hi, 1.0]
        self.lo[1] = np.log(TE_MIN_UW)
        self.hi[1] = np.log(self.te_max)
        self.hi[4] = float(pie_max)
        self.grid = np.array([
            (t, np.log(te), np.log(b))
            for te in self.durations
            for t in np.linspace(
                s.lo[0], s.hi[0],
                int(np.ceil((s.hi[0] - s.lo[0]) / max(3 if te < 15 else 7, te / 3.0))) + 1,
            )
            for b in F.IMP
        ])
        t0, lt, lu = self.grid.T
        te = np.exp(lt)
        b = np.exp(lu)
        qp = (s.tp[None, :] - t0[:, None]) / te[:, None]
        qa = (s.ta[None, :] - t0[:, None]) / te[:, None]
        self.pre = {}
        for name, model in F.MODELS.items():
            mp, _ = model(np.hypot(qp, b[:, None]))
            ma, sc = model(np.hypot(qa, b[:, None]))
            res = []
            for frac in [1.0, 0.5]:
                A = (1.0 + frac * (mp - 1.0)) / s.sf
                A /= np.linalg.norm(A, axis=1)[:, None]
                weight = frac * ma / (1.0 - frac + frac * ma)
                parts = []
                for sign in [-1, 1]:
                    V1 = sc * (qa * s.s + sign * b[:, None] * s.c) * weight / s.sw
                    V2 = sc * (qa * s.c - sign * b[:, None] * s.s) * weight / s.sw
                    V1 -= V1 @ s.U @ s.U.T
                    V2 -= V2 @ s.U @ s.U.T
                    m11 = np.sum(V1 * V1, axis=1)
                    m22 = np.sum(V2 * V2, axis=1)
                    m12 = np.sum(V1 * V2, axis=1)
                    det = np.maximum(m11 * m22 - m12 * m12, 1e-20)
                    parts.append((sign, V1, V2, m11, m22, m12, det))
                res.append((frac, A, parts))
            self.pre[name] = res

    def fit(self, f, w, name, old=None, warm_starts=None, max_nfev=250, n_seeds=4):
        s = self.s
        model = F.MODELS[name]
        xf = f / s.sf
        ya = s.pro(w / s.sw)
        ent = []
        for frac, A, parts in self.pre[name]:
            g = xf @ xf - (A @ xf) ** 2
            for sign, B1, B2, m11, m22, m12, det in parts:
                v1 = B1 @ ya
                v2 = B2 @ ya
                b1 = (m22 * v1 - m12 * v2) / det
                b2 = (m11 * v2 - m12 * v1) / det
                theta = np.hypot(b1, b2)
                rate = np.minimum(1.0, self.thmax / np.maximum(theta, 1e-20))
                b1 *= rate
                b2 *= rate
                score = g + ya @ ya - 2 * (b1 * v1 + b2 * v2) + b1 * b1 * m11 + 2 * b1 * b2 * m12 + b2 * b2 * m22
                ang = np.arctan2(b2, b1)
                for ix in np.argsort(score)[:60]:
                    ent.append((float(score[ix]), int(ix), sign, float(ang[ix]), frac))
        ent.sort()
        seeds = []
        for _, ix, sg, ang, fra in ent:
            t0, lt, lu = self.grid[ix]
            if any(
                abs(t0 - x[0]) < max(6.0, np.exp(lt) * 0.17)
                and abs(lt - x[1]) < 0.35
                and sg == sign
                and abs(lu - x[2]) < 0.5
                for sign, x in seeds
            ):
                continue
            seeds.append((sg, np.array([t0, lt, lu, ang, 0.05, fra], dtype=float)))
            if len(seeds) >= n_seeds:
                break
        for sg, x in list(seeds[:2]):
            seeds.append((-sg, x.copy()))

        def calc(par, sign, details=False):
            x = par[:5]
            frac = par[5]
            _, _, u = F.track(s.tp, s.e, s.n, x, sign)
            mag, _ = model(u)
            m = (1.0 + frac * (mag - 1.0)) / s.sf
            f0 = (m @ xf) / max(m @ m, 1e-20)
            ue, un, u = F.track(s.ta, s.ae, s.an, x, sign)
            ma, sc = model(u)
            weight = frac * ma / (1.0 - frac + frac * ma)
            v = sc * (ue * s.s + un * s.c) * weight / s.sw
            k = s.pro(v)
            theta = np.clip((k @ ya) / max(k @ k, 1e-20), 0.0, self.thmax)
            rr = np.r_[xf - m * f0, ya - k * theta]
            return (rr, f0, theta) if details else rr

        best = None
        if old is not None:
            sg = float(np.sign(old[name + '_u0']) or 1.0)
            base = np.array([
                old[name + '_t0'], np.log(old[name + '_tE']),
                np.log(abs(old[name + '_u0'])), old[name + '_phi'],
                old[name + '_piE'], 1.0,
            ], dtype=float)
            q = calc(np.clip(base, self.lo + 1e-7, self.hi - 1e-7), sg)
            chi = float(q @ q)
            best = (chi, sg, np.clip(base, self.lo + 1e-7, self.hi - 1e-7), True)
            for frac in [0.5, 0.95]:
                xx = base.copy()
                xx[-1] = frac
                seeds.append((sg, xx))

        if warm_starts:
            for ws in warm_starts:
                sg = float(np.sign(ws[name + '_u0']) or 1.0)
                xx = np.array([
                    ws[name + '_t0'], np.log(max(ws[name + '_tE'], 1e-3)),
                    np.log(max(abs(ws[name + '_u0']), 1e-6)), ws[name + '_phi'],
                    ws[name + '_piE'], ws.get(name + '_frac', 1.0),
                ], dtype=float)
                seeds.append((sg, xx))

        for sign, x0 in seeds:
            init = np.clip(x0, self.lo + 1e-7, self.hi - 1e-7)
            q = calc(init, sign)
            c = float(q @ q)
            if best is None or c < best[0]:
                best = (c, sign, init.copy(), True)
            res = least_squares(
                lambda z: calc(z, sign),
                init,
                bounds=(self.lo, self.hi),
                max_nfev=max_nfev,
                x_scale=[100.0, 1.0, 1.0, 1.0, 0.3, 0.3],
                ftol=1e-7,
                xtol=1e-7,
                gtol=1e-7,
            )
            c = float(res.fun @ res.fun)
            if c < best[0]:
                best = (c, sign, res.x.copy(), bool(res.success))

        c, sign, x, ok = best
        _, f0, th = calc(x, sign, True)
        if old is not None and name + '_chi2' in old:
            assert c <= old[name + '_chi2'] + max(1e-3, abs(c) * 1e-7), (c, old[name + '_chi2'])
        return dict(
            chi2=float(c),
            improvement=float(sum(s.null(f, w)) - c),
            t0=float(x[0]),
            tE=float(np.exp(x[1])),
            u0=float(sign * np.exp(x[2])),
            phi=float(x[3]),
            piE=float(x[4]),
            frac=float(x[5]),
            thetaE=float(th),
            base_flux=float(f0),
            success=bool(ok),
            at_bound=bool(
                np.any(np.isclose(x[:5], self.lo[:5], atol=1e-5) | np.isclose(x[:5], self.hi[:5], atol=1e-5))
                or th > self.thmax - 1e-5
            ),
        )

    def compare(self, f, w, old=None, warm_starts=None, max_nfev=250, n_seeds=4):
        p = self.fit(f, w, 'point', old=old, warm_starts=warm_starts, max_nfev=max_nfev, n_seeds=n_seeds)
        e = self.fit(f, w, 'ellis', old=old, warm_starts=warm_starts, max_nfev=max_nfev, n_seeds=n_seeds)
        out = {f'{k}_{key}': v for k, r in [('point', p), ('ellis', e)] for key, v in r.items()}
        out['delta'] = float(p['chi2'] - e['chi2'])
        out['ellis_flag'] = bool(out['delta'] >= 15.0 and e['improvement'] >= 25.0)
        return out


def uw_evidence(s, f, w, q):
    """Per-transit G and AL chi2 breakdown for an UltraWide fit dictionary `q`."""
    import pandas as pd
    parts = {}
    for name, m in F.MODELS.items():
        x = np.array([
            q[name + '_t0'], np.log(q[name + '_tE']),
            np.log(abs(q[name + '_u0'])), q[name + '_phi'], q[name + '_piE'],
        ])
        sgn = np.sign(q[name + '_u0'])
        frac = q[name + '_frac']
        _, _, u = F.track(s.tp, s.e, s.n, x, sgn)
        mag, _ = m(u)
        ff = q[name + '_base_flux'] * (1.0 + frac * (mag - 1.0))
        ue, un, u = F.track(s.ta, s.ae, s.an, x, sgn)
        maga, sc = m(u)
        weight = frac * maga / (1.0 - frac + frac * maga)
        shift = q[name + '_thetaE'] * sc * (ue * s.s + un * s.c) * weight
        coeff = np.linalg.lstsq(s.Xw, (w - shift) / s.sw, rcond=None)[0]
        ww = s.X @ coeff + shift
        r = pd.DataFrame({'transit_id': s.p.transit_id, 'g': ((f - ff) / s.sf) ** 2}).merge(
            pd.DataFrame({'transit_id': s.a.transit_id, 'al': ((w - ww) / s.sw) ** 2}),
            on='transit_id', validate='one_to_one',
        )
        assert abs((r.g + r.al).sum() - q[name + '_chi2']) < max(1e-3, abs(q[name + '_chi2']) * 1e-7)
        parts[name] = r
    t = parts['point'].merge(parts['ellis'], on='transit_id', suffixes=('_p', '_e'), validate='one_to_one')
    t['gap'] = t.g_p + t.al_p - t.g_e - t.al_e
    assert abs(t.gap.sum() - q['delta']) < max(1e-3, abs(q['delta']) * 1e-7)
    return t


def uw_robust(s, sid, f, w, q):
    """Single-transit leave-one-out robustness check using UltraWide with warm start."""
    import pandas as pd
    r = dict(robust_flag=False, drop_transit='', refit_delta=np.nan, refit_improvement=np.nan)
    if not q['ellis_flag']:
        return r
    t = uw_evidence(s, f, w, q)
    drop = str(t.loc[t.gap.idxmax(), 'transit_id'])
    ss = F.Search(sid, 1.0, 1.0, drop_transit=drop)
    f1 = pd.Series(f, index=s.p.transit_id).loc[ss.p.transit_id].to_numpy()
    w1 = pd.Series(w, index=s.a.transit_id).loc[ss.a.transit_id].to_numpy()
    b = ss.compare(f1, w1, 'joint')
    a = UltraWide(ss).compare(f1, w1, old=b, warm_starts=[q], max_nfev=150, n_seeds=3)
    r.update(
        robust_flag=bool(a['ellis_flag']),
        drop_transit=drop,
        refit_delta=float(a['delta']),
        refit_improvement=float(a['ellis_improvement']),
    )
    return r
