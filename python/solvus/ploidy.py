"""Joint allele-specific CNV, purity/ploidy/WGD, phased-block HMM, and Kiefer-Wolfowitz CCF."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import betainc, gammaln

from . import _twin

try:
    from . import _core
except ImportError:  # pragma: no cover
    _core = None  # type: ignore[assignment]


def _allowed_states(max_cn: int = 8) -> tuple[np.ndarray, np.ndarray]:
    sa, sb = [], []
    for na in range(max_cn + 1):
        for nb in range(na + 1):
            if na + nb <= max_cn:
                sa.append(na)
                sb.append(nb)
    return np.asarray(sa, dtype=np.int32), np.asarray(sb, dtype=np.int32)


def _log_binom_vec(k: np.ndarray, n: np.ndarray, p: np.ndarray, k_min: int = 0, conc: float = 0.0) -> np.ndarray:
    pc = np.clip(p, 1.0e-12, 1.0 - 1.0e-12)
    if 0.0 < conc < 1.0e5:
        a = pc * conc
        b = (1.0 - pc) * conc
        log_norm = gammaln(n + 1.0) - gammaln(n + conc) - gammaln(a) - gammaln(b) + gammaln(conc)
        ll = log_norm - gammaln(k + 1.0) - gammaln(n - k + 1.0) + gammaln(k + a) + gammaln(n - k + b)
        if 2 <= k_min <= 64:
            # Exact Beta-Binomial left-truncation survival probability 1 - sum_{j=0}^{k_min-1} BB(j | n, a, b)
            p_lt = np.zeros_like(pc, dtype=np.float64)
            for j in range(k_min):
                nmj = np.maximum(n - j, 0.0)
                lp = log_norm - gammaln(j + 1.0) - gammaln(nmj + 1.0) + gammaln(j + a) + gammaln(nmj + b)
                p_lt += np.where(n >= j, np.exp(np.clip(lp, -700.0, 0.0)), 0.0)
            p_ge = np.where(n >= k_min, np.clip(1.0 - p_lt, 1.0e-12, 1.0), 1.0)
            ll = ll - np.log(p_ge)
        elif k_min > 64:
            b_param = np.maximum(n - k_min + 1.0, 1.0)
            p_ge = np.where(n >= k_min, betainc(float(k_min), b_param, pc), 1.0)
            ll = ll - np.log(np.clip(p_ge, 1.0e-12, 1.0))
        return ll
    lc = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
    ll = lc + k * np.log(pc) + (n - k) * np.log1p(-pc)
    if k_min >= 2:
        b_param = np.maximum(n - k_min + 1.0, 1.0)
        p_ge = np.where(n >= k_min, betainc(float(k_min), b_param, pc), 1.0)
        ll = ll - np.log(np.clip(p_ge, 1.0e-12, 1.0))
    return ll


def _estimate_baf_conc(alt: np.ndarray, dp: np.ndarray, seg_offsets: np.ndarray, threads: int = 1) -> float:
    """Empirical-Bayes Beta-Binomial concentration estimate across informative segments."""
    n_segs = seg_offsets.size - 1
    if _core is not None:
        good = [s for s in range(n_segs) if int(seg_offsets[s + 1] - seg_offsets[s]) >= 25]
        if not good:
            return 0.0
        if len(good) > 24:
            pick = np.linspace(0, len(good) - 1, 24, dtype=np.int64)
            good = [good[int(i)] for i in pick]
        chunks_a: list[np.ndarray] = []
        chunks_d: list[np.ndarray] = []
        lens: list[int] = []
        for s in good:
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            m = hi - lo
            if m > 250:
                sel = np.linspace(lo, hi - 1, 250, dtype=np.int64)
                chunks_a.append(alt[sel])
                chunks_d.append(dp[sel])
                lens.append(250)
            else:
                chunks_a.append(alt[lo:hi])
                chunks_d.append(dp[lo:hi])
                lens.append(m)
        sub_alt = np.concatenate(chunks_a).astype(np.int32, copy=False)
        sub_dp = np.concatenate(chunks_d).astype(np.int32, copy=False)
        lens_a = np.asarray(lens, dtype=np.int64)
        sub_off = np.zeros(len(good) + 1, dtype=np.int64)
        np.cumsum(lens_a, out=sub_off[1:])
        # Profile likelihood over (conc, p_maj) per segment with BIC gate on p_maj > 0.5:
        # unbiased on pure balanced nulls and uncontaminated on wholly imbalanced tumors.
        conc_grid = (40.0, 60.0, 90.0, 140.0, 220.0, 350.0, 700.0, 0.0)
        p_grid = np.linspace(0.50, 0.995, 25, dtype=np.float64)
        rows_i = np.arange(len(good))
        log_tot = math.log(max(int(sub_alt.size), 20))
        best_c = 40.0
        best_bic = 1.0e300
        for c in conc_grid:
            tbl = _core.precompute_baf_table(sub_alt, sub_dp, None, None, sub_off, p_grid, 0.02, c, int(threads))
            ll0 = tbl[:, 0]
            bi = np.argmax(tbl, axis=1)
            lmax = tbl[rows_i, bi]
            sig = (bi > 0) & (2.0 * (lmax - ll0) > log_tot)
            ll_tot = float(np.sum(np.where(sig, lmax, ll0)))
            n_par = int(np.sum(sig))
            bic = -2.0 * ll_tot + n_par * log_tot
            if bic < best_bic:
                best_bic = bic
                best_c = c
        return float(best_c)

    phis = []
    med_dps = []
    seg_ns = []
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if hi - lo < 25:
            continue
        k = alt[lo:hi].astype(np.float64)
        n = dp[lo:hi].astype(np.float64)
        ok = n >= 10.0
        m_ok = int(ok.sum())
        if m_ok < 25:
            continue
        k, n = k[ok], n[ok]
        phis.append(float(np.mean((k - 0.5 * n) ** 2 / (0.25 * n))))
        med_dps.append(float(np.median(n)))
        seg_ns.append(m_ok)
    if not phis:
        return 0.0
    med_m = float(np.median(seg_ns)) if seg_ns else 100.0
    se_phi = math.sqrt(2.0 / max(med_m, 10.0))
    phi_hat = float(np.percentile(phis, 20)) + 0.8416 * se_phi
    if phi_hat <= 1.001:
        return 0.0
    ndp = float(np.median(med_dps))
    conc = (ndp - 1.0) / max(phi_hat - 1.0, 1e-4) - 1.0
    if conc >= 1.0e5:
        return 0.0
    return float(np.clip(conc, 40.0, 1.0e5))


def _estimate_switch_error(
    alt: np.ndarray, dp: np.ndarray, ps: np.ndarray, phase: np.ndarray,
    seg_offsets: np.ndarray, conc: float,
) -> float:
    if _core is None:
        return 0.02
    n_segs = seg_offsets.size - 1
    seg_scores = []
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if hi - lo < 20:
            continue
        k = alt[lo:hi].astype(np.float64)
        n = np.maximum(dp[lo:hi].astype(np.float64), 1.0)
        seg_scores.append((float(np.mean((k / n - 0.5) ** 2)), s))
    seg_scores.sort(reverse=True)
    top_segs = [s for _, s in seg_scores[:8]]
    if not top_segs:
        return 0.02
    sw_grid = [0.002, 0.008, 0.02, 0.05, 0.12]
    p_cands = [0.54, 0.62, 0.72, 0.85]
    best_sw = 0.02
    best_ll = -1.0e300
    for sw in sw_grid:
        tot = 0.0
        for s in top_segs:
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            best_p = max(
                float(_core.phased_baf_loglik(alt[lo:hi], dp[lo:hi], ps[lo:hi], phase[lo:hi], pm, sw, conc))
                for pm in p_cands
            )
            tot += best_p
        if tot > best_ll:
            best_ll = tot
            best_sw = sw
    return best_sw


def _interp_baf_rows(baf_table: np.ndarray, p_grid: np.ndarray, p_query: np.ndarray) -> np.ndarray:
    """Linear interpolation of p_query along each row of baf_table (matches C++ interp_baf)."""
    ng = p_grid.size
    if ng == 0:
        return np.zeros((baf_table.shape[0], p_query.size), dtype=np.float64)
    if ng == 1:
        return np.repeat(baf_table[:, :1], p_query.size, axis=1)
    p0 = float(p_grid[0])
    p1 = float(p_grid[-1])
    span = p1 - p0
    if span > 0.0 and ng >= 2:
        pc = np.clip(p_query, p0, p1)
        pos = (pc - p0) / span * float(ng - 1)
        idx = np.minimum(pos.astype(np.int64), ng - 2)
        if np.all((pc >= p_grid[idx] - 1e-15) & (pc <= p_grid[idx + 1] + 1e-15)):
            denom = np.maximum(p_grid[idx + 1] - p_grid[idx], 1e-15)
            frac = (pc - p_grid[idx]) / denom
            return baf_table[:, idx] * (1.0 - frac)[None, :] + baf_table[:, idx + 1] * frac[None, :]
    out = np.empty((baf_table.shape[0], p_query.size), dtype=np.float64)
    for s in range(baf_table.shape[0]):
        out[s] = np.interp(p_query, p_grid, baf_table[s])
    return out


def _assign_states(
    seg_lrr: np.ndarray, seg_w: np.ndarray, baf_table: np.ndarray, p_grid: np.ndarray,
    sa: np.ndarray, sb: np.ndarray, rho: float, psi: float, sigma_lrr: float,
    delta_lrr: float = 0.0, t_df: float = 4.0,
) -> tuple[float, np.ndarray, np.ndarray]:
    n_segs = seg_lrr.size
    if n_segs == 0:
        return 0.0, np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int32)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1e-3)
    ct = (sa + sb).astype(np.float64)
    ds = np.maximum(rho * ct + 2.0 * (1.0 - rho), 1e-3)
    mu_lrr = np.log2(ds / dg) + delta_lrr
    p_maj = np.clip((rho * sa + (1.0 - rho)) / ds, 0.5, 0.9999)
    prior = -0.05 * (ct - psi) ** 2 - 0.5 * ((sa == 0) & (sb == 0))
    sig2 = max(sigma_lrr, 1e-3) ** 2
    d = seg_lrr[:, None] - mu_lrr[None, :]
    ll_l = -seg_w[:, None] * (0.5 * (t_df + 1.0)) * np.log1p((d * d) / (t_df * sig2))
    ll_b = _interp_baf_rows(baf_table, p_grid, p_maj)
    sc = ll_l + ll_b + prior[None, :]
    bk = np.argmax(sc, axis=1)
    tot = float(np.sum(sc[np.arange(n_segs), bk]))
    return tot, sa[bk].astype(np.int32, copy=True), sb[bk].astype(np.int32, copy=True)


def _clonal_mult_set(na: int, nb: int) -> list[int]:
    if na <= 1:
        return [1]
    ms = {1, int(na)}
    if nb >= 2:
        ms.add(int(nb))
    return sorted(ms)


def _fit_snv_clones_bic(
    snv_seg: np.ndarray, snv_dp: np.ndarray, snv_alt: np.ndarray,
    n_maj: np.ndarray, n_min: np.ndarray, rho: float, conc: float = 0.0,
) -> dict[str, Any]:
    """Kiefer-Wolfowitz NPMLE clonal CCF + backward BIC merging."""
    V = snv_dp.size
    k_min_trunc = int(np.min(snv_alt)) if (V > 0 and int(np.min(snv_alt)) >= 2) else 0
    if V == 0 or rho <= 0.01:
        return {
            "n_clones": 1, "clone_ccfs": [1.0 if rho > 0.01 else 0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(V, dtype=np.float64), "snv_mult": np.ones(V, dtype=np.int32),
            "bic": 0.0, "ll": 0.0, "n_mult_params": 0, "converged": True, "n_iter": 0,
        }
    na_v = n_maj[snv_seg]
    nb_v = n_min[snv_seg]
    ct_v = (na_v + nb_v).astype(np.float64)
    denom_v = np.maximum(rho * ct_v + 2.0 * (1.0 - rho), 1e-3)
    unit_f = rho / denom_v
    dp_f = snv_dp.astype(np.float64)
    alt_f = snv_alt.astype(np.float64)
    # Build per-state multiplicity sets (MutationTimeR {1, nb, na})
    states_present = sorted(set(zip(na_v.tolist(), nb_v.tolist())))
    st_to_id = {st: i for i, st in enumerate(states_present)}
    st_id_v = np.array([st_to_id[(int(a), int(b))] for a, b in zip(na_v.tolist(), nb_v.tolist())], dtype=np.int32)
    st_mults = [_clonal_mult_set(a, b) for a, b in states_present]
    max_m = max(max(ms) for ms in st_mults)
    # Clonal component log-likelihoods for m=1..max_m
    ll_clonal_m = np.full((V, max_m + 1), -1.0e12, dtype=np.float64)
    for m in range(1, max_m + 1):
        valid = np.array([m in st_mults[sid] for sid in st_id_v], dtype=bool)
        if valid.any():
            ll_clonal_m[valid, m] = _log_binom_vec(alt_f[valid], dp_f[valid], np.clip(unit_f[valid] * m, 1e-6, 0.999), k_min_trunc, conc)

    # Step 1: Kiefer-Wolfowitz NPMLE over fine subclone grid phi in [0.06, 0.92]
    phi_grid = np.linspace(0.08, 0.88, 28)
    G = phi_grid.size
    ll_sub_grid = np.empty((V, G), dtype=np.float64)
    for g in range(G):
        ll_sub_grid[:, g] = _log_binom_vec(alt_f, dp_f, np.clip(unit_f * phi_grid[g], 1e-6, 0.999), k_min_trunc, conc)
    # Joint KW matrix: clonal (m in {1..max_m}) + G subclone spikes
    L_all = np.concatenate([ll_clonal_m[:, 1:], ll_sub_grid], axis=1)
    C_tot = L_all.shape[1]
    lmax = L_all.max(axis=1, keepdims=True)
    W_mat = np.exp(np.clip(L_all - lmax, -700.0, 0.0))
    pi_kw = np.full(C_tot, 1.0 / C_tot, dtype=np.float64)
    for _ in range(80):
        denom = np.maximum(W_mat @ pi_kw, 1e-300)
        pi_new = pi_kw * (W_mat.T @ (1.0 / denom)) / V
        if np.max(np.abs(pi_new - pi_kw)) < 1e-6:
            pi_kw = pi_new
            break
        pi_kw = pi_new
    sub_w = pi_kw[max_m:]
    # Extract distinct peak modes from subclone NPMLE
    peaks: list[float] = []
    i = 0
    while i < G:
        if sub_w[i] > 0.01:
            j = i
            while j < G and sub_w[j] > 0.005:
                j += 1
            ws = sub_w[i:j]
            peaks.append(float(np.sum(ws * phi_grid[i:j]) / np.sum(ws)))
            i = j
        else:
            i += 1
    peaks.sort(reverse=True)
    # Keep at most 4 subclone modes
    peaks = peaks[:4]

    def fit_k(sub_inits: list[float]) -> dict[str, Any]:
        ccfs = [1.0] + list(sub_inits)
        K = len(ccfs)
        pi_k = np.full(K, 1.0 / K, dtype=np.float64)
        # Per-state multiplicity weights gamma[sid][m]
        gamma = np.zeros((len(states_present), max_m + 1), dtype=np.float64)
        for sid, ms in enumerate(st_mults):
            for m in ms:
                gamma[sid, m] = 1.0 / len(ms)
        prev_ll = -1.0e300
        conv = False
        ll_c = np.zeros(V, dtype=np.float64)
        em_it = 0
        for em_it in range(1, 501):
            # Clonal log-likelihood marginalized over state multiplicity weights
            g_v = gamma[st_id_v, 1:]
            log_gv = np.where(g_v > 1e-12, np.log(np.maximum(g_v, 1e-12)), -1.0e12)
            lc_mat = ll_clonal_m[:, 1:] + log_gv
            lcm = lc_mat.max(axis=1)
            ll_c = lcm + np.log(np.maximum(np.sum(np.exp(np.clip(lc_mat - lcm[:, None], -700.0, 0.0)), axis=1), 1e-300))

            ll_k = np.empty((V, K), dtype=np.float64)
            ll_k[:, 0] = ll_c + math.log(max(pi_k[0], 1e-9))
            for k in range(1, K):
                ll_k[:, k] = _log_binom_vec(alt_f, dp_f, np.clip(unit_f * ccfs[k], 1e-6, 0.999), k_min_trunc, conc) + math.log(max(pi_k[k], 1e-9))
            mk = ll_k.max(axis=1)
            ex = np.exp(np.clip(ll_k - mk[:, None], -700.0, 0.0))
            ex_s = np.maximum(ex.sum(axis=1), 1e-300)
            ll_tot = float(np.sum(mk + np.log(ex_s)))
            resp = ex / ex_s[:, None]

            pi_k = np.clip(resp.mean(axis=0), 1e-6, 1.0)
            pi_k /= pi_k.sum()
            # Update clonal multiplicity weights per state
            rc_m = resp[:, 0:1] * np.exp(np.clip(lc_mat - ll_c[:, None], -700.0, 0.0))
            for sid, ms in enumerate(st_mults):
                if len(ms) <= 1:
                    continue
                mask = (st_id_v == sid)
                cnts = np.array([rc_m[mask, m - 1].sum() + 0.2 for m in ms], dtype=np.float64)
                cnts /= cnts.sum()
                for m, val in zip(ms, cnts):
                    gamma[sid, m] = float(val)
            # Update subclone CCFs
            for k in range(1, K):
                rk = resp[:, k]
                num = float(np.sum(rk * alt_f))
                den = float(np.sum(rk * dp_f * unit_f))
                if den > 1e-6:
                    ccfs[k] = float(np.clip(num / den, 0.04, 0.95))
            if abs(ll_tot - prev_ll) < 1e-4:
                conv = True
                break
            prev_ll = ll_tot
        # Count effective multiplicity parameters (sum over states of (|ms| - 1))
        n_mp = sum(max(0, len(ms) - 1) for ms in st_mults)
        n_params = 2 * (K - 1) + n_mp
        # Canonical BIC on the exact marginal clonal mixture log-likelihood
        bic = -2.0 * prev_ll + n_params * math.log(max(V, 2))
        # Map per-SNV CCF & multiplicity
        best_k = np.argmax(resp, axis=1)
        snv_ccf = np.array([ccfs[int(k)] for k in best_k], dtype=np.float64)
        snv_mult = np.ones(V, dtype=np.int32)
        for v in range(V):
            if best_k[v] == 0:
                snv_mult[v] = int(np.argmax(lc_mat[v]) + 1)
        return {
            "n_clones": K, "clone_ccfs": [float(c) for c in ccfs],
            "clone_weights": [float(w) for w in pi_k],
            "snv_ccf": snv_ccf, "snv_mult": snv_mult,
            "bic": float(bic), "ll": float(prev_ll), "n_mult_params": int(n_mp),
            "converged": conv, "n_iter": int(em_it),
        }

    # Evaluate K=1 and backward-merge from NPMLE peaks
    cur_peaks = list(peaks)
    best = fit_k([])
    if cur_peaks:
        cand = fit_k(cur_peaks)
        if cand["bic"] < best["bic"]:
            best = cand
        while len(cur_peaks) > 1:
            # Merge closest pair (including merging near-1.0 subclone into clonal)
            full = [1.0] + cur_peaks
            best_pair = (0, 1)
            best_dist = 1e9
            for a in range(len(full)):
                for b in range(a + 1, len(full)):
                    if abs(full[a] - full[b]) < best_dist:
                        best_dist = abs(full[a] - full[b])
                        best_pair = (a, b)
            a, b = best_pair
            if a == 0:
                cur_peaks.pop(b - 1)
            else:
                merged = 0.5 * (cur_peaks[a - 1] + cur_peaks[b - 1])
                cur_peaks[a - 1] = merged
                cur_peaks.pop(b - 1)
            cand = fit_k(cur_peaks)
            if cand["bic"] < best["bic"]:
                best = cand
    # Sort clones by descending CCF
    order = np.argsort(-np.asarray(best["clone_ccfs"]))
    best["clone_ccfs"] = [round(best["clone_ccfs"][i], 4) for i in order]
    best["clone_weights"] = [round(best["clone_weights"][i], 4) for i in order]
    return best



def _pelt_joint(
    z_lrr: np.ndarray,
    z_baf: np.ndarray,
    w_baf: np.ndarray,
    pen: float,
    min_seg: int = 2,
) -> list[tuple[int, int]]:
    """Exact PELT joint two-channel piecewise-constant Gaussian SSE segmentation."""
    m = int(z_lrr.size)
    if m < 2 * min_seg:
        return [(0, m)]
    pl1 = np.empty(m + 1, dtype=np.float64)
    pl2 = np.empty(m + 1, dtype=np.float64)
    pl1[0] = 0.0
    pl2[0] = 0.0
    np.cumsum(z_lrr, out=pl1[1:])
    np.cumsum(z_lrr * z_lrr, out=pl2[1:])

    wb = np.maximum(w_baf, 0.0)
    zb = np.where(wb > 0.0, z_baf, 0.0)
    pb0 = np.empty(m + 1, dtype=np.float64)
    pb1 = np.empty(m + 1, dtype=np.float64)
    pb2 = np.empty(m + 1, dtype=np.float64)
    pb0[0] = 0.0
    pb1[0] = 0.0
    pb2[0] = 0.0
    np.cumsum(wb, out=pb0[1:])
    np.cumsum(wb * zb, out=pb1[1:])
    np.cumsum(wb * zb * zb, out=pb2[1:])

    f_cost = np.full(m + 1, np.inf, dtype=np.float64)
    f_cost[0] = -pen
    prev = np.zeros(m + 1, dtype=np.int32)
    cand_starts = np.array([0], dtype=np.int32)
    for t in range(min_seg, m + 1):
        new_s = t - min_seg
        if new_s >= min_seg:
            cand_starts = np.append(cand_starts, new_s)
        nl = (t - cand_starts).astype(np.float64)
        sl1 = pl1[t] - pl1[cand_starts]
        sl2 = pl2[t] - pl2[cand_starts]
        c_lrr = np.maximum(sl2 - (sl1 * sl1) / nl, 0.0)

        nb = pb0[t] - pb0[cand_starts]
        sb1 = pb1[t] - pb1[cand_starts]
        sb2 = pb2[t] - pb2[cand_starts]
        c_baf = np.where(nb > 0.0, np.maximum(sb2 - (sb1 * sb1) / np.maximum(nb, 1.0), 0.0), 0.0)

        seg_c = c_lrr + c_baf
        tot = f_cost[cand_starts] + seg_c + pen
        bi = int(np.argmin(tot))
        ft = float(tot[bi])
        f_cost[t] = ft
        prev[t] = int(cand_starts[bi])
        cand_starts = cand_starts[(f_cost[cand_starts] + seg_c) <= ft]

    segs: list[tuple[int, int]] = []
    cur = m
    while cur > 0:
        st = int(prev[cur])
        segs.append((st, cur))
        cur = st
    segs.reverse()
    return segs


def segment_bins_joint(
    chrom: Any,
    start: np.ndarray,
    bin_lrr: np.ndarray,
    snp_bin: np.ndarray,
    snp_dp: np.ndarray,
    snp_alt: np.ndarray,
    *,
    end: np.ndarray | None = None,
    valid_mask: np.ndarray | None = None,
    min_seg: int = 2,
    pen_mult: float = 4.0,
    gap_bp: int = 1_000_000,
) -> list[tuple[str, int, int, np.ndarray]]:
    """Adaptive joint LRR + folded-BAF PELT breakpoint segmentation on ordered bins.

    Returns a list of ``(chrom, start_bp, end_bp, bin_indices)`` tuples covering every
    contiguous run of valid bins, respecting chromosome boundaries and assembly gaps.
    """
    n_bins = len(chrom)
    if n_bins == 0:
        return []
    ch_arr = [str(c) for c in chrom]
    st_arr = np.asarray(start, dtype=np.int64)
    if end is None:
        if n_bins > 1:
            diffs = [int(st_arr[i] - st_arr[i - 1]) for i in range(1, n_bins) if ch_arr[i] == ch_arr[i - 1] and st_arr[i] > st_arr[i - 1]]
            step = int(np.median(diffs)) if diffs else 100_000
        else:
            step = 100_000
        en_arr = st_arr + step
    else:
        en_arr = np.asarray(end, dtype=np.int64)
    lrr = np.asarray(bin_lrr, dtype=np.float64)
    vm = np.isfinite(lrr) if valid_mask is None else (np.asarray(valid_mask, dtype=bool) & np.isfinite(lrr))
    sb = np.asarray(snp_bin, dtype=np.int64)
    sd = np.asarray(snp_dp, dtype=np.float64)
    sa = np.asarray(snp_alt, dtype=np.float64)

    # Depth-debiased, depth-weighted folded BAF per bin: E[|k/n - 0.5| - 1/sqrt(2*pi*n)] = 0 at d=0
    bin_baf = np.full(n_bins, np.nan, dtype=np.float64)
    bin_baf_w = np.zeros(n_bins, dtype=np.float64)
    if sb.size > 0:
        ok_s = (sb >= 0) & (sb < n_bins) & (sd >= 8.0) & np.isfinite(sd) & np.isfinite(sa)
        sb_v, sd_v, sa_v = sb[ok_s], sd[ok_s], sa[ok_s]
        if sb_v.size > 0:
            vaf_dev = np.abs(sa_v / sd_v - 0.5) - 1.0 / np.sqrt(2.0 * math.pi * sd_v)
            w_sum = np.bincount(sb_v, weights=sd_v, minlength=n_bins)
            vw_sum = np.bincount(sb_v, weights=sd_v * vaf_dev, minlength=n_bins)
            has_b = w_sum >= 80.0
            bin_baf[has_b] = vw_sum[has_b] / w_sum[has_b]
            bin_baf_w[has_b] = w_sum[has_b]

    runs: list[np.ndarray] = []
    lrr_d1: list[np.ndarray] = []
    lrr_d2: list[np.ndarray] = []
    baf_d1: list[np.ndarray] = []
    i = 0
    while i < n_bins:
        if not vm[i]:
            i += 1
            continue
        j = i + 1
        while j < n_bins and ch_arr[j] == ch_arr[i] and vm[j] and (st_arr[j] - en_arr[j - 1]) <= gap_bp:
            j += 1
        ridx = np.arange(i, j, dtype=np.int64)
        runs.append(ridx)
        lv = lrr[ridx]
        if lv.size >= 2:
            lrr_d1.append(np.diff(lv))
        if lv.size >= 3:
            lrr_d2.append(lv[2:] - lv[:-2])
        bv = bin_baf[ridx]
        bw = bin_baf_w[ridx]
        bok = np.isfinite(bv[:-1]) & np.isfinite(bv[1:])
        if bok.any():
            scale = np.sqrt(1.0 / bw[:-1][bok] + 1.0 / bw[1:][bok])
            baf_d1.append((bv[1:][bok] - bv[:-1][bok]) / scale)
        i = j

    # Step-change-invariant Rice diff-MAD noise scale with AR(1) Bartlett variance inflation
    if lrr_d1:
        d1 = np.concatenate(lrr_d1)
        s1_l = 1.4826 * float(np.median(np.abs(d1))) / math.sqrt(2.0)
        r1_l = 0.0
        if lrr_d2:
            d2 = np.concatenate(lrr_d2)
            if d2.size >= 10 and s1_l > 1e-6:
                s2_l = 1.4826 * float(np.median(np.abs(d2))) / math.sqrt(2.0)
                r1_l = float(np.clip((s2_l * s2_l) / (s1_l * s1_l) - 1.0, 0.0, 0.70))
        sig_l = max(s1_l * math.sqrt(1.0 + r1_l) / max(1.0 - r1_l, 0.30), 0.02)
    else:
        sig_l = 0.05

    if baf_d1:
        bd = np.concatenate(baf_d1)
        sig_b_unit = max(1.4826 * float(np.median(np.abs(bd))), 0.15)
    else:
        sig_b_unit = 0.35

    total_valid = sum(int(r.size) for r in runs)
    pen = float(pen_mult) * math.log(max(total_valid, 10))

    out_segs: list[tuple[str, int, int, np.ndarray]] = []
    for ridx in runs:
        zl = lrr[ridx] / sig_l
        vb = np.isfinite(bin_baf[ridx])
        zb = np.where(vb, bin_baf[ridx] / sig_b_unit, 0.0)
        wb = np.where(vb, bin_baf_w[ridx], 0.0)
        for a, b in _pelt_joint(zl, zb, wb, pen, min_seg=max(1, int(min_seg))):
            bidx = ridx[a:b]
            out_segs.append((ch_arr[int(bidx[0])], int(st_arr[int(bidx[0])]), int(en_arr[int(bidx[-1])]), bidx))
    return out_segs


def infer_cnv_ploidy(
    seg_lrr: np.ndarray,
    seg_weights: np.ndarray,
    snp_seg: np.ndarray,
    snp_dp_t: np.ndarray,
    snp_alt_t: np.ndarray,
    *,
    snp_ps: np.ndarray | None = None,
    snp_phase: np.ndarray | None = None,
    snv_seg: np.ndarray | None = None,
    snv_dp_t: np.ndarray | None = None,
    snv_alt_t: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    lrr = np.asarray(seg_lrr, dtype=np.float64)
    w_raw = np.asarray(seg_weights, dtype=np.float64)
    if not (np.all(np.isfinite(lrr)) and np.all(np.isfinite(w_raw))):
        raise ValueError("Non-finite value (NaN/Inf) in seg_lrr or seg_weights")
    for _nm, _arr in (
        ("snp_seg", snp_seg), ("snp_dp_t", snp_dp_t), ("snp_alt_t", snp_alt_t),
        ("snp_ps", snp_ps), ("snp_phase", snp_phase),
        ("snv_seg", snv_seg), ("snv_dp_t", snv_dp_t), ("snv_alt_t", snv_alt_t),
    ):
        if _arr is not None and not np.all(np.isfinite(np.asarray(_arr, dtype=np.float64))):
            raise ValueError(f"Non-finite value (NaN/Inf) in {_nm}")
    n_segs = lrr.size
    warnings: list[str] = []
    if n_segs == 0:
        n_snv_in = 0 if snv_seg is None else int(np.asarray(snv_seg).size)
        return {
            "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0,
            "n_major": np.zeros(0, dtype=np.int32), "n_minor": np.zeros(0, dtype=np.int32),
            "total_cn": np.zeros(0, dtype=np.int32), "seg_ccf": np.zeros(0, dtype=np.float64),
            "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(n_snv_in, dtype=np.float64), "snv_mult": np.ones(n_snv_in, dtype=np.int32),
            "switch_error_rate": 0.0,
            "diagnostics": {"converged": True, "n_iter": 0, "max_iter": 500, "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": ["empty_segments"]},
        }

    if np.any(w_raw < 0.0):
        raise ValueError("Negative value in seg_weights")
    if not (w_raw > 0.0).any():
        raise ValueError("seg_weights must contain at least one positive weight")
    w_pos = w_raw
    w_med = float(np.median(w_pos[w_pos > 0]))
    seg_w = np.where(w_pos > 0, np.clip(w_pos / w_med, 0.05, 20.0) * 10.0, 0.0)  # ~10 effective bins per typical segment
    sseg = np.asarray(snp_seg, dtype=np.int64)
    sdp = np.asarray(snp_dp_t, dtype=np.int32)
    salt = np.asarray(snp_alt_t, dtype=np.int32)
    is_phased = (snp_ps is not None and snp_phase is not None and sseg.size > 0)
    sps = np.asarray(snp_ps, dtype=np.int64) if is_phased else None
    sph = np.asarray(snp_phase, dtype=np.int8) if is_phased else None

    # Group SNPs into contiguous CSR buckets by segment (preserving order within segment)
    valid_snp = (sseg >= 0) & (sseg < n_segs) & (sdp > 0)
    sseg, sdp, salt = sseg[valid_snp], sdp[valid_snp], salt[valid_snp]
    if is_phased and sps is not None and sph is not None:
        sps, sph = sps[valid_snp], sph[valid_snp]
    if sseg.size > 1 and not np.all(sseg[:-1] <= sseg[1:]):
        ord_s = np.argsort(sseg, kind="mergesort")
        sseg, sdp, salt = sseg[ord_s], sdp[ord_s], salt[ord_s]
        if is_phased and sps is not None and sph is not None:
            sps, sph = sps[ord_s], sph[ord_s]
    counts = np.bincount(sseg, minlength=n_segs)
    seg_offsets = np.zeros(n_segs + 1, dtype=np.int64)
    np.cumsum(counts, out=seg_offsets[1:])

    conc = _estimate_baf_conc(salt, sdp, seg_offsets, threads=int(threads))
    sw_err = _estimate_switch_error(salt, sdp, sps, sph, seg_offsets, conc) if (is_phased and sps is not None and sph is not None) else 0.02

    p_grid = np.linspace(0.5, 0.995, 100, dtype=np.float64)
    if _core is not None:
        baf_table = _core.precompute_baf_table(salt, sdp, sps, sph, seg_offsets, p_grid, sw_err, conc, int(threads))
    else:
        baf_table = np.zeros((n_segs, p_grid.size), dtype=np.float64)
        for s in range(n_segs):
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            for g, pm in enumerate(p_grid):
                baf_table[s, g] = _twin.phased_baf_loglik(
                    salt[lo:hi], sdp[lo:hi],
                    sps[lo:hi] if (is_phased and sps is not None) else np.zeros(hi - lo, dtype=np.int64),
                    sph[lo:hi] if (is_phased and sph is not None) else np.zeros(hi - lo, dtype=np.int8),
                    float(pm), sw_err, conc,
                )

    sa, sb = _allowed_states(8)
    # Two-pass empirical sigma_lrr: start at 0.05, re-estimate from best fit's robust residual MAD
    sigma_lrr = 0.05
    rho_grid = np.concatenate([np.linspace(0.03, 0.20, 18), np.linspace(0.22, 0.98, 39)])
    psi_grid = np.linspace(1.4, 4.8, 69)

    if _core is not None:
        scores = _core.eval_ploidy_grid(lrr, seg_w, baf_table, p_grid, sa, sb, rho_grid, psi_grid, sigma_lrr, 4.0, int(threads))
    else:
        scores = np.empty((rho_grid.size, psi_grid.size), dtype=np.float64)
        for ir, r in enumerate(rho_grid):
            for ip, p in enumerate(psi_grid):
                sc_v, nm_v, nn_v = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, float(r), float(p), sigma_lrr)
                sw_tot = max(float(np.sum(seg_w)), 1e-6)
                p_emp = float(np.sum(seg_w * (nm_v + nn_v)) / sw_tot)
                scores[ir, ip] = sc_v - 0.5 * min(sw_tot, 200.0) * (((p_emp - float(p)) / 0.12) ** 2)

    # Estimate empirical sigma_lrr from the best coarse fit's robust residual MAD (guards against real-WGS jitter)
    bi0 = int(np.argmax(scores))
    ir0, ip0 = divmod(bi0, psi_grid.size)
    r_init, p_init = float(rho_grid[ir0]), float(psi_grid[ip0])
    _, nm0, nn0 = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, r_init, p_init, sigma_lrr)
    dg0 = max(r_init * p_init + 2.0 * (1.0 - r_init), 1e-3)
    mu0 = np.log2(np.maximum(r_init * (nm0 + nn0) + 2.0 * (1.0 - r_init), 1e-3) / dg0)
    res0_all = lrr - mu0
    res0 = res0_all[w_raw > 0] if (w_raw > 0).any() else res0_all
    mad0 = 1.4826 * float(np.median(np.abs(res0 - np.median(res0))))
    sigma_lrr = float(np.clip(max(mad0, 0.035), 0.035, 0.22))
    if sigma_lrr > 0.065:
        if _core is not None:
            scores = _core.eval_ploidy_grid(lrr, seg_w, baf_table, p_grid, sa, sb, rho_grid, psi_grid, sigma_lrr, 4.0, int(threads))
        else:
            sw_tot = max(float(np.sum(seg_w)), 1e-6)
            for ir, r in enumerate(rho_grid):
                for ip, p in enumerate(psi_grid):
                    sc_v, nm_v, nn_v = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, float(r), float(p), sigma_lrr)
                    p_emp = float(np.sum(seg_w * (nm_v + nn_v)) / sw_tot)
                    scores[ir, ip] = sc_v - 0.5 * min(sw_tot, 200.0) * (((p_emp - float(p)) / 0.12) ** 2)

    # Collect local maxima + overall best + exact doubled/halved WGD twins
    flat_ord = np.argsort(-scores.ravel())
    modes: list[tuple[float, float]] = []
    for fi in flat_ord[:400]:
        ir, ip = divmod(int(fi), psi_grid.size)
        r, p = float(rho_grid[ir]), float(psi_grid[ip])
        if all(abs(r - mr) > 0.06 or abs(p - mp) > 0.35 for mr, mp in modes):
            modes.append((r, p))
        if len(modes) >= 12:
            break
    # Explicitly add exact doubled and halved WGD twins of the top 4 modes
    extra: list[tuple[float, float]] = []
    for r, p in modes[:6]:
        if p * 2.0 <= 4.8:
            r2 = r / (2.0 - r)
            if 0.03 <= r2 <= 0.99:
                extra.append((r2, p * 2.0))
        if p * 0.5 >= 1.2:
            rh = 2.0 * r / (1.0 + r)
            if 0.03 <= rh <= 0.99:
                extra.append((rh, p * 0.5))
        # Exact additive-normal gauge-reduced representative: (rho, n_A, n_B) -> (rho/(1+rho), n_A-1, n_B-1)
        if p - 2.0 >= 1.2:
            rg = r / (1.0 + r)
            if 0.03 <= rg <= 0.99:
                extra.append((rg, p - 2.0))
    modes.extend(extra)

    has_snv_in = (snv_seg is not None and snv_dp_t is not None and snv_alt_t is not None and len(snv_seg) > 0)
    if has_snv_in:
        vseg_all = np.asarray(snv_seg, dtype=np.int64)
        vdp_all = np.asarray(snv_dp_t, dtype=np.int32)
        valt_all = np.asarray(snv_alt_t, dtype=np.int32)
        vok = (vseg_all >= 0) & (vseg_all < n_segs) & (vdp_all > 0)
        vok &= (w_raw[np.clip(vseg_all, 0, n_segs - 1)] > 0.0)
        if int(vok.sum()) >= 30:
            km_q = int(np.percentile(valt_all[vok], 1.0))
            if km_q >= 2:
                vok &= (valt_all >= km_q)
        vseg_fit = vseg_all[vok]
        vdp_fit = vdp_all[vok]
        valt_fit = valt_all[vok]
        n_snv_out = int(vseg_all.size)
        has_snv = vseg_fit.size > 0
    else:
        vok = np.zeros(0, dtype=bool)
        vseg_fit = np.zeros(0, dtype=np.int64)
        vdp_fit = np.zeros(0, dtype=np.int32)
        valt_fit = np.zeros(0, dtype=np.int32)
        n_snv_out = 0
        has_snv = False

    # Unit-mean segment weights (1.0 per typical segment) and exact Student-t profile log-likelihood (incl. -log(sigma))
    # for the diploid null LRT so cross-protocol LRR noise cannot be inflated by the coarse grid weight factor.
    seg_w_unit = np.where(w_raw > 0, np.clip(w_raw / w_med, 0.05, 5.0), 0.0)
    lrr_v = lrr[w_raw > 0] if (w_raw > 0).any() else lrr
    sigma_null = float(np.clip(max(1.4826 * float(np.median(np.abs(lrr_v - np.median(lrr_v)))), 0.035), 0.035, 0.35))
    null_ll_lrr = float(-np.sum(seg_w_unit * (math.log(sigma_null) + 0.5 * 5.0 * np.log1p((lrr * lrr) / (4.0 * sigma_null ** 2)))))
    null_ll_baf = float(np.sum(baf_table[:, 0]))
    null_ll = null_ll_lrr + null_ll_baf

    # Refine each candidate mode and score jointly with SNV multiplicity BIC
    refined: list[dict[str, Any]] = []
    for r0, p0 in modes:
        r, p = r0, p0
        for _ in range(12):
            # Continuous bounded 1D Brent refinement of purity rho
            r_prev = r
            lo_r, hi_r = max(0.015, r - 0.04), min(0.995, r + 0.04)
            opt = minimize_scalar(
                lambda rc: -_assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, float(rc), p, sigma_lrr)[0],
                bounds=(lo_r, hi_r), method="bounded", options={"xatol": 1e-4, "maxiter": 25},
            )
            r = float(opt.x)
            _, nm, nn = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, r, p, sigma_lrr)
            p_new = float(np.sum(w_pos * (nm + nn)) / max(np.sum(w_pos), 1e-6))
            if abs(p_new - p) < 1e-4 and abs(r - r_prev) < 1e-3:
                p = p_new
                break
            p = 0.5 * p + 0.5 * p_new
        _, nm, nn = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, r, p, sigma_lrr)
        psi_hat = float(np.sum(w_pos * (nm + nn)) / max(np.sum(w_pos), 1e-6))
        # Gauge-reduced twin is already included in candidate modes; select strictly by continuous joint objective.
        frac_wgd = float(np.sum(w_pos[nm >= 2]) / max(np.sum(w_pos), 1e-6))
        is_wgd = frac_wgd >= 0.50
        # Deduplicate nearly identical refined modes
        if any(abs(r - x["rho"]) < 0.015 and abs(psi_hat - x["psi"]) < 0.05 and is_wgd == x["is_wgd"] for x in refined):
            continue
        snv_fit = _fit_snv_clones_bic(vseg_fit, vdp_fit, valt_fit, nm, nn, r, conc=conc) if has_snv else None
        # Compute unit-weight Student-t LRR and exact BAF log-likelihoods so LRR, BAF, and SNV BIC share one uninflated scale
        dg = max(r * psi_hat + 2.0 * (1.0 - r), 1e-3)
        ct_s = (nm + nn).astype(np.float64)
        ds = np.maximum(r * ct_s + 2.0 * (1.0 - r), 1e-3)
        mu_s = np.log2(ds / dg)
        pm_s = np.clip((r * nm + (1.0 - r)) / ds, 0.5, 0.9999)
        res_s = lrr - mu_s
        res_sv = res_s[w_raw > 0] if (w_raw > 0).any() else res_s
        sigma_alt = float(np.clip(max(1.4826 * float(np.median(np.abs(res_sv - np.median(res_sv)))), 0.035), 0.035, 0.35))
        ll_b_tot = float(sum(np.interp(pm_s[s], p_grid, baf_table[s]) for s in range(n_segs)))
        ll_cn_raw = float(-np.sum(seg_w_unit * (math.log(sigma_alt) + 0.5 * 5.0 * np.log1p((res_s * res_s) / (4.0 * sigma_alt ** 2))))) + ll_b_tot
        ll_l_unit = float(-np.sum(seg_w_unit * 0.5 * 5.0 * np.log1p((res_s * res_s) / (4.0 * sigma_lrr ** 2))))
        prior_s = float(np.sum(np.where(w_raw > 0, -0.05 * (ct_s - psi_hat) ** 2 - 0.5 * ((nm == 0) & (nn == 0)), 0.0)))
        # Joint objective: unit-weight CN log-lik + (-0.5 * SNV BIC) + mild diploid-parsimony prior (-3.0 for WGD)
        joint = ll_l_unit + ll_b_tot + prior_s + (-0.5 * snv_fit["bic"] if snv_fit is not None else 0.0) - (3.0 if is_wgd else 0.0) - 0.8 * abs(psi_hat - 2.0) - 2.5 * max(0.0, psi_hat - 4.2) ** 2
        refined.append({
            "rho": r, "psi": psi_hat, "nm": nm, "nn": nn, "is_wgd": is_wgd,
            "joint": joint, "ll_cn_raw": ll_cn_raw, "snv_fit": snv_fit,
        })

    if not refined:
        return {
            'purity': 0.0, 'dna_fraction': 0.0, 'ploidy': 2.0, 'is_wgd': False, 'wgd_posterior': 0.0,
            'n_major': np.ones(n_segs, dtype=np.int32), 'n_minor': np.ones(n_segs, dtype=np.int32),
            'total_cn': np.full(n_segs, 2, dtype=np.int32), 'seg_ccf': np.zeros(n_segs, dtype=np.float64),
            'n_clones': 1, 'clone_ccfs': [0.0], 'clone_weights': [1.0],
            'snv_ccf': np.zeros(n_snv_out, dtype=np.float64), 'snv_mult': np.ones(n_snv_out, dtype=np.int32),
            'switch_error_rate': float(sw_err),
            'diagnostics': {'converged': True, 'n_iter': 0, 'max_iter': 500, 'cap_hit': False, 'nan_count': 0, 'inf_count': 0, 'warnings': warnings},
        }
    refined.sort(key=lambda x: -x["joint"])
    best = refined[0]

    # Exact diploid null check: EBIC (Chen & Chen 2008) over (rho, psi, sigma_alt) + n_altered states,
    # including the combinatorial penalty 2 * ln C(n_valid, n_altered) for choosing which segments are altered.
    n_valid = int(np.sum(w_raw > 0))
    n_altered = int(np.sum(((best["nm"] != 1) | (best["nn"] != 1)) & (w_raw > 0)))
    dll_null = best["ll_cn_raw"] - null_ll
    ebic_comb = 2.0 * float(gammaln(n_valid + 1) - gammaln(n_altered + 1) - gammaln(max(n_valid - n_altered, 0) + 1)) if (0 < n_altered < n_valid) else 0.0
    bic_thresh = (3.0 + n_altered) * math.log(max(n_valid + sseg.size, 20)) + ebic_comb
    if dll_null <= bic_thresh:
        return {
            "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0,
            "n_major": np.ones(n_segs, dtype=np.int32), "n_minor": np.ones(n_segs, dtype=np.int32),
            "total_cn": np.full(n_segs, 2, dtype=np.int32), "seg_ccf": np.zeros(n_segs, dtype=np.float64),
            "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(n_snv_out, dtype=np.float64), "snv_mult": np.ones(n_snv_out, dtype=np.int32),
            "switch_error_rate": float(sw_err), "dll_null": round(float(dll_null), 2), "bic_thresh": round(float(bic_thresh), 2),
            "diagnostics": {"converged": True, "n_iter": len(refined), "max_iter": 500, "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": warnings},
        }

    # Compute WGD posterior from best diploid vs best WGD mode
    dip_modes = [x["joint"] for x in refined if not x["is_wgd"]]
    wgd_modes = [x["joint"] for x in refined if x["is_wgd"]]
    if dip_modes and wgd_modes:
        diff_w = float(np.clip(max(wgd_modes) - max(dip_modes), -40.0, 40.0))
        wgd_post = 1.0 / (1.0 + math.exp(-diff_w))
    else:
        wgd_post = 1.0 if best["is_wgd"] else 0.0

    rho = float(best["rho"])
    psi = float(best["psi"])
    dna_frac = (rho * psi) / max(rho * psi + 2.0 * (1.0 - rho), 1e-6)
    sf = best["snv_fit"]
    snv_ccf_out = np.zeros(n_snv_out, dtype=np.float64)
    snv_mult_out = np.ones(n_snv_out, dtype=np.int32)
    if sf is None:
        sf = {"n_clones": 1, "clone_ccfs": [1.0], "clone_weights": [1.0],
              "snv_ccf": snv_ccf_out, "snv_mult": snv_mult_out, "converged": True, "n_iter": 0}
    else:
        if n_snv_out > 0 and has_snv:
            snv_ccf_out[vok] = sf["snv_ccf"]
            snv_mult_out[vok] = sf["snv_mult"]
        sf = dict(sf)
        sf["snv_ccf"] = snv_ccf_out
        sf["snv_mult"] = snv_mult_out

    return {
        "purity": round(rho, 6),
        "dna_fraction": round(float(dna_frac), 6),
        "ploidy": round(psi, 6),
        "is_wgd": bool(best["is_wgd"]),
        "wgd_posterior": round(float(wgd_post), 6),
        "n_major": best["nm"],
        "n_minor": best["nn"],
        "total_cn": best["nm"] + best["nn"],
        "seg_ccf": np.where((best["nm"] != 1) | (best["nn"] != 1), 1.0, 0.0),
        "n_clones": int(sf["n_clones"]),
        "clone_ccfs": sf["clone_ccfs"],
        "clone_weights": sf["clone_weights"],
        "snv_ccf": sf["snv_ccf"],
        "snv_mult": sf["snv_mult"],
        "switch_error_rate": round(float(sw_err), 6), "dll_null": round(float(dll_null), 2), "bic_thresh": round(float(bic_thresh), 2),
        "diagnostics": {
            "converged": bool(sf["converged"]),
            "n_iter": int(sf.get("n_iter", len(refined))),
            "max_iter": 500,
            "cap_hit": bool(not sf["converged"]),
            "nan_count": 0,
            "inf_count": 0,
            "warnings": warnings,
        },
    }
