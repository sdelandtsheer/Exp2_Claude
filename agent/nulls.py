"""Work order 5B (simulation bullet) and 4.6.3. Calibration of the inferential procedures by simulation.

Procedures scored
  screen/exact      two-sided 5% conditional test and 95% interval for the common odds ratio (primary cohort)
  screen/bootstrap  95% percentile interval of the excess per 1,000 pairs from resampled linked components
  paired/bootstrap  95% percentile interval of R(ERV) - R(control) from the same resamples (matched cohort)
  paired/rotation   chromosome-respecting circular shift of mouse residuals, two-sided 5% (matched cohort)

Generators (all keep the observed strata, cohort sizes and linked components)
  independent       mouse records permuted within strata: exchangeable null, margins exact
  blocks            probit model with block-level effects that are independent between species (rho = 0):
                    local autocorrelation without any cross-species link
  shared            the same model with gene- and block-level effects correlated between species (rho > 0)
                    acting on "neighborhood active in either arm"; which arm is marked is drawn independently
                    in each species, so ERV and control labels respond equally to the shared effect
  shared_swap       as `shared`, arm labels exchanged at random: identical arm probabilities, zero contrast
  shared_imbalance  as `shared`, control marks thinned by one half: larger imbalance between the arms
  or2               joint counts drawn from the noncentral hypergeometric law with odds ratio 2 (positive control)

A procedure is unreliable (work order) if a nominal 5% test rejects in more than 7.5% of datasets under a
plausible null, or if a 95% interval covers its target in fewer than 90%.
Seed 20261216. Run: python agent/nulls.py [n_sim]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import multivariate_normal, norm

from common import (OUT, RUN, conditional_test, dump, excess_per_1000, linked_components, matched_frame,
                    stratum_table)

SEED = 20261216
B = 1000                                                 # bootstrap draws inside each simulated dataset
N_SHIFT = 999                                            # rotations inside each simulated dataset


class Design:
    """Fixed structure of a cohort: strata, components and the sparse matrices used by the bootstrap."""

    def __init__(self, df):
        self.n = len(df)
        self.code, self.labels = pd.factorize(df.stratum, sort=True)   # same order as stratum_table
        self.S = sparse.csr_matrix((np.ones(self.n), (np.arange(self.n), self.code)))
        self.comp = linked_components(df)
        self.nc = int(self.comp.max()) + 1
        self.size = np.bincount(self.code)
        # rotation groups: mouse chromosome x stratum, rows in mouse genomic order
        self.groups = [g.mtss.sort_values().index.to_numpy() for _, g in df.groupby(["mchr", "stratum"])
                       if len(g) > 1]
        self.movable = sum(map(len, self.groups)) / self.n

    def weights(self, rng):
        d = rng.integers(self.nc, size=(B, self.nc))
        cnt = np.bincount((np.arange(B)[:, None] * self.nc + d).ravel(), minlength=B * self.nc)
        return cnt.reshape(B, self.nc)[:, self.comp].astype(np.float64)

    def boot_excess(self, W, u, v):
        """Excess per 1,000 pairs in every bootstrap draw (rows of W), margins re-estimated in each draw."""
        den = (self.S.T @ W.T).T
        a = (self.S.multiply(u[:, None]).T @ W.T).T
        b = (self.S.multiply(v[:, None]).T @ W.T).T
        return 1000 * (W @ (u * v) - (a * b / np.maximum(den, 1.0)).sum(1)) / W.sum(1)

    def excess(self, u, v):
        return excess_per_1000(self.code, np.ones(self.n), u, v)

    def resid(self, y):
        return y - (np.bincount(self.code, y) / self.size)[self.code]

    def rotation_p(self, rng, pairs):
        """Two-sided rotation p-value of sum_j sign_j * residual products; `pairs` = [(human, mouse, sign)]."""
        res = [(self.resid(h), self.resid(m), s) for h, m, s in pairs]
        obs, draws = 0.0, np.zeros(N_SHIFT)
        for ix in self.groups:
            val = np.zeros(len(ix))
            for h, m, s in res:
                val += s * np.fft.ifft(np.fft.fft(h[ix]) * np.conj(np.fft.fft(m[ix]))).real
            obs += val[0]
            draws += val[rng.integers(len(ix), size=N_SHIFT)]
        c = draws.mean()
        return (1 + (np.abs(draws - c) >= abs(obs - c) - 1e-10).sum()) / (1 + N_SHIFT)


# ------------------------------------------------------------------------------------------ generators
def permute_within(rng, code, *cols):
    """Permute whole records (all columns together) within strata."""
    order = np.lexsort((rng.random(len(code)), code))    # random order inside each stratum
    target = np.argsort(code, kind="stable")
    out = [np.empty_like(c) for c in cols]
    for o, c in zip(out, cols):
        o[target] = c[order]
    return out


class Latent:
    """Probit model for a binary gene-level outcome with gene- and block-level normal effects.

    P(Y = 1) in a stratum equals the observed stratum prevalence for any sigma because the threshold is
    scaled by sqrt(1 + sigma^2 + 1) (unit gene effect, unit noise, block effect of variance sigma^2).
    """

    def __init__(self, D, yh, ym, rng):
        self.D = D
        self.prev = [np.clip((np.bincount(D.code, y) / D.size), 0, 1) for y in (yh, ym)]
        self.obs_q = [self.q(yh), self.q(ym)]
        self.sig = [self._fit_sigma(k, rng) for k in (0, 1)]
        self.rho = 0.0

    def q(self, y):
        """Sum of within-block cross-products of stratum residuals (zero in expectation without blocks)."""
        r = self.D.resid(y.astype(float))
        return float((np.bincount(self.D.comp, r) ** 2).sum() - (r ** 2).sum())

    def thr(self, k, sig):
        return np.sqrt(2 + sig ** 2) * norm.ppf(self.prev[k])[self.D.code]

    def draw(self, rng, rho=None, sig=None):
        rho = self.rho if rho is None else rho
        sig = self.sig if sig is None else sig
        D, c = self.D, np.sqrt(1 - rho ** 2)
        z, g = rng.standard_normal(D.nc), rng.standard_normal(D.n)
        zm = rho * z + c * rng.standard_normal(D.nc)
        gm = rho * g + c * rng.standard_normal(D.n)
        yh = self.thr(0, sig[0]) + sig[0] * z[D.comp] + g + rng.standard_normal(D.n) > 0
        ym = self.thr(1, sig[1]) + sig[1] * zm[D.comp] + gm + rng.standard_normal(D.n) > 0
        return yh.astype(float), ym.astype(float)

    def _fit_sigma(self, k, rng, reps=40):
        """Block standard deviation matching the observed within-block clustering (bisection, common seeds)."""
        seeds = rng.integers(1 << 30, size=reps)

        def mean_q(s):
            sig = [s, s]
            return np.mean([self.q(self.draw(np.random.default_rng(x), 0.0, sig)[k]) for x in seeds])

        if self.obs_q[k] <= mean_q(0.0):
            return 0.0
        lo, hi = 0.0, 3.0
        for _ in range(12):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if mean_q(mid) < self.obs_q[k] else (lo, mid)
        return (lo + hi) / 2

    def fit_rho(self, target, rng, reps=40):
        """Cross-species correlation of the effects matching the observed excess per 1,000 pairs."""
        seeds = rng.integers(1 << 30, size=reps)

        def mean_r(r):
            return np.mean([self.D.excess(*self.draw(np.random.default_rng(x), r)) for x in seeds])

        lo, hi = 0.0, 0.95
        for _ in range(12):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if mean_r(mid) < target else (lo, mid)
        self.rho = (lo + hi) / 2
        return self.rho

    def population_joint(self):
        """P(both active) for each row from the bivariate normal orthant probability (verification)."""
        tot = [2 + s ** 2 for s in self.sig]
        r = self.rho * (self.sig[0] * self.sig[1] + 1) / np.sqrt(tot[0] * tot[1])
        a, b = norm.ppf(self.prev[0]), norm.ppf(self.prev[1])
        p = np.zeros(len(a))
        for i in range(len(a)):
            if np.isfinite(a[i]) and np.isfinite(b[i]):
                p[i] = multivariate_normal.cdf([a[i], b[i]], cov=[[1, r], [r, 1]])
            elif a[i] > 0 or b[i] > 0:                   # a prevalence of exactly one
                p[i] = min(self.prev[0][i], self.prev[1][i])
        return p[self.D.code], r


def arm_patterns(D, e, c):
    """Per-row probabilities of (ERV only, both) given that either arm is marked, by stratum; pooled when a
    stratum has fewer than five marked neighborhoods."""
    t = (e + c) > 0
    pooled = np.array([(e * (1 - c))[t].mean(), (e * c)[t].mean()])
    k = np.bincount(D.code, t, minlength=len(D.size))
    p10 = np.bincount(D.code, e * (1 - c), minlength=len(D.size)) / np.maximum(k, 1)
    p11 = np.bincount(D.code, e * c, minlength=len(D.size)) / np.maximum(k, 1)
    p10, p11 = np.where(k >= 5, p10, pooled[0]), np.where(k >= 5, p11, pooled[1])
    return p10[D.code], p11[D.code]


def assign_arms(rng, t, p10, p11):
    u = rng.random(len(t))
    both, erv_only = u < p11, (u >= p11) & (u < p11 + p10)
    return t * (both | erv_only), t * (~erv_only)        # ERV arm, control arm


def noncentral_counts(rng, tab, psi):
    """Joint count per stratum from Fisher's noncentral hypergeometric distribution with odds ratio psi."""
    from scipy.stats import hypergeom
    out = []
    for n, a, b in zip(tab.N, tab.H, tab.M):
        k = np.arange(max(0, a + b - n), min(a, b) + 1)
        w = hypergeom.pmf(k, n, a, b) * psi ** (k - k[0])
        out.append(rng.choice(k, p=w / w.sum()))
    return np.array(out)


# ------------------------------------------------------------------------------------------------ main
def summarise(rows, scenario, cohort, procedure, target, est, lo, hi, reject, null):
    est, lo, hi = map(np.asarray, (est, lo, hi))
    cover = float(((lo <= target) & (target <= hi)).mean()) if lo.size else None
    rej = float(np.mean(reject))
    bad = (null and rej > 0.075) or (cover is not None and cover < 0.90)
    rows.append(dict(scenario=scenario, cohort=cohort, procedure=procedure, target=target, n_sim=len(reject),
                     mean_estimate=float(np.nanmean(est)) if est.size else None,
                     bias=float(np.nanmean(est) - target) if est.size else None,
                     sd_estimate=float(np.nanstd(est, ddof=1)) if est.size else None, rejection_rate=rej,
                     coverage=cover, null_scenario=bool(null), verdict="unreliable" if bad else "passes"))


def main(n_sim=1000):
    rng = np.random.default_rng(SEED)
    rows, keep, info = [], {}, dict(seed=SEED, n_sim=n_sim, bootstrap_draws=B, rotations=N_SHIFT)

    # ---------------------------------------------------------------- regional screen, primary cohort
    P = pd.read_csv(RUN / "opportunities.tsv", sep="\t", dtype={"stratum": str})
    DP = Design(P)
    h, m = P.hpos.to_numpy(float), P.mpos.to_numpy(float)
    tabP = stratum_table(P)
    LP = Latent(DP, h, m, rng)
    info["primary"] = dict(rows=DP.n, components=DP.nc, largest=int(np.bincount(DP.comp).max()),
                           block_sd=LP.sig, movable=DP.movable, observed_excess=float(DP.excess(h, m)))
    order = np.argsort(DP.code, kind="stable")
    starts = np.r_[0, np.cumsum(DP.size)]
    for scen, null, psi in (("independent", True, 1.0), ("blocks", True, 1.0), ("or2", False, 2.0)):
        est, lo, hi, rej, ores, olo, ohi, orj = [], [], [], [], [], [], [], []
        for _ in range(n_sim):
            if scen == "blocks":
                yh, ym = LP.draw(rng, 0.0)
            else:
                yh = h.copy()
                if scen == "independent":
                    ym, = permute_within(rng, DP.code, m)
                else:                                    # realise a table with the drawn joint count
                    ym = np.zeros(DP.n)
                    for s, k in enumerate(noncentral_counts(rng, tabP, psi)):
                        ix = order[starts[s]:starts[s + 1]]
                        pos, neg = ix[yh[ix] == 1], ix[yh[ix] == 0]
                        nm = int(tabP.M.iloc[s])
                        ym[rng.choice(pos, k, replace=False)] = 1
                        ym[rng.choice(neg, nm - k, replace=False)] = 1
            d = pd.DataFrame({"hpos": yh.astype(int), "mpos": ym.astype(int), "stratum": P.stratum})
            t = conditional_test(stratum_table(d))
            orj.append(t["p_two"] < 0.05)
            ores.append(np.nan if t["OR"] is None else t["OR"])
            olo.append(0.0 if t["lo95"] is None else t["lo95"])
            ohi.append(np.inf if t["hi95"] is None else t["hi95"])
            bs = DP.boot_excess(DP.weights(rng), yh, ym)
            q = np.quantile(bs, [0.025, 0.975])
            est.append(DP.excess(yh, ym)); lo.append(q[0]); hi.append(q[1])
            rej.append(not (q[0] <= 0 <= q[1]))
        summarise(rows, scen, "primary", "screen/exact", psi, ores, olo, ohi, orj, null)
        truth = 0.0 if null else float(np.mean(est))     # the excess under odds ratio 2 has no closed form
        summarise(rows, scen, "primary", "screen/bootstrap", truth, est, lo, hi, rej, null)
        keep[f"primary_{scen}_excess"] = np.array(est)
        keep[f"primary_{scen}_or"] = np.array(ores)
        print(pd.DataFrame(rows).tail(2).to_string(), flush=True)

    # --------------------------------------------------------------------- paired contrast, matched cohort
    M = matched_frame()
    DM = Design(M)
    x = {k: M[k].to_numpy(float) for k in ("h_e", "m_e", "h_c", "m_c")}
    th, tm = np.maximum(x["h_e"], x["h_c"]), np.maximum(x["m_e"], x["m_c"])
    LM = Latent(DM, th, tm, rng)
    r_t = float(DM.excess(th, tm))
    rho = LM.fit_rho(r_t, rng)
    ph, pm = arm_patterns(DM, x["h_e"], x["h_c"]), arm_patterns(DM, x["m_e"], x["m_c"])
    joint, r_lat = LM.population_joint()
    # population contrast of the `shared` generator from cell probabilities (large-sample value)
    pe = [(ph[0] + ph[1]), (pm[0] + pm[1])]              # P(ERV arm marked | active)
    pc = [1 - ph[0], 1 - pm[0]]                          # P(control arm marked | active)
    prev = [LM.prev[0][DM.code], LM.prev[1][DM.code]]

    def population(pa, pb):
        obs = (joint * pa * pb).sum()
        a = np.bincount(DM.code, prev[0] * pa)
        b = np.bincount(DM.code, prev[1] * pb)
        return 1000 * (obs - (a * b / DM.size).sum()) / DM.n

    pop = dict(ERV=population(pe[0], pe[1]), control=population(pc[0], pc[1]))
    pop["direct"] = pop["ERV"] - pop["control"]
    info["matched"] = dict(rows=DM.n, components=DM.nc, largest=int(np.bincount(DM.comp).max()), block_sd=LM.sig,
                           rho=rho, latent_correlation=float(r_lat), observed_excess_either_arm=r_t,
                           movable=DM.movable, population_shared=pop,
                           observed=dict(ERV=float(DM.excess(x["h_e"], x["m_e"])),
                                         control=float(DM.excess(x["h_c"], x["m_c"]))))
    print(info, flush=True)

    def generate(scen):
        if scen == "independent":
            me, mc = permute_within(rng, DM.code, x["m_e"], x["m_c"])
            return x["h_e"], me, x["h_c"], mc
        yh, ym = LM.draw(rng, 0.0 if scen == "blocks" else rho)
        he, hc = assign_arms(rng, yh.astype(bool), *ph)
        me, mc = assign_arms(rng, ym.astype(bool), *pm)
        he, hc, me, mc = (v.astype(float) for v in (he, hc, me, mc))
        if scen == "shared_swap":
            s1, s2 = rng.random(DM.n) < 0.5, rng.random(DM.n) < 0.5
            he, hc = np.where(s1, hc, he), np.where(s1, he, hc)
            me, mc = np.where(s2, mc, me), np.where(s2, me, mc)
        if scen == "shared_imbalance":
            hc, mc = hc * (rng.random(DM.n) < 0.5), mc * (rng.random(DM.n) < 0.5)
        return he, me, hc, mc

    for scen in ("independent", "blocks", "shared", "shared_swap", "shared_imbalance"):
        E, C, lo, hi, prot = [], [], [], [], []
        for _ in range(n_sim):
            he, me, hc, mc = generate(scen)
            W = DM.weights(rng)
            d = DM.boot_excess(W, he, me) - DM.boot_excess(W, hc, mc)
            q = np.quantile(d, [0.025, 0.975])
            E.append(DM.excess(he, me)); C.append(DM.excess(hc, mc)); lo.append(q[0]); hi.append(q[1])
            prot.append(DM.rotation_p(rng, [(he, me, 1), (hc, mc, -1)]) < 0.05)
        E, C, lo, hi = map(np.array, (E, C, lo, hi))
        est = E - C
        # target: zero where the generator has exchangeable arms or no cross-species link; otherwise the
        # generator's own mean contrast (reported next to the large-sample population value)
        zero = scen in ("independent", "blocks", "shared_swap")
        target = 0.0 if zero else float(est.mean())
        summarise(rows, scen, "matched", "paired/bootstrap", target, est, lo, hi,
                  ~((lo <= target) & (target <= hi)), True)
        rows[-1].update(mean_ERV=float(E.mean()), mean_control=float(C.mean()),
                        rejection_of_zero=float((~((lo <= 0) & (0 <= hi))).mean()))
        # the rotation tests "no cross-species alignment"; under a shared effect that is not the question
        summarise(rows, scen, "matched", "paired/rotation", 0.0, [], [], [], prot, True)
        rows[-1].update(mean_ERV=float(E.mean()), mean_control=float(C.mean()))
        keep[f"matched_{scen}_direct"] = est
        print(pd.DataFrame(rows).tail(2).to_string(), flush=True)

    out = pd.DataFrame(rows)
    out.to_csv(OUT / "null_calibration.tsv", sep="\t", index=False)
    np.savez_compressed(OUT / "null_calibration_draws.npz", **keep)
    dump(OUT / "null_calibration.json", info)
    print(out.to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1000)
