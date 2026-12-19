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
    lc = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
    if conc > 0.0 and conc < 1.0e5:
        a = pc * conc
        b = (1.0 - pc) * conc
        ll = lc + gammaln(k + a) + gammaln(n - k + b) - gammaln(n + conc) - gammaln(a) - gammaln(b) + gammaln(conc)
    else:
        ll = lc + k * np.log(pc) + (n - k) * np.log1p(-pc)
    if k_min >= 2:
        b_param = np.maximum(n - k_min + 1.0, 1.0)
        p_ge = np.where(n >= k_min, betainc(float(k_min), b_param, pc), 1.0)
        ll = ll - np.log(np.clip(p_ge, 1.0e-12, 1.0))
    return ll


def _estimate_baf_conc(alt: np.ndarray, dp: np.ndarray, seg_offsets: np.ndarray) -> float:
    """Empirical-Bayes overdispersion estimate from the lowest-variance (balanced) segments."""
    n_segs = seg_offsets.size - 1
    phis = []
    med_dps = []
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if hi - lo < 25:
            continue
        k = alt[lo:hi].astype(np.float64)
        n = dp[lo:hi].astype(np.float64)
        ok = n >= 10.0
        if ok.sum() < 25:
            continue
        k, n = k[ok], n[ok]
        chi2 = float(np.mean((k - 0.5 * n) ** 2 / (0.25 * n)))
        phis.append(chi2)
        med_dps.append(float(np.median(n)))
    if not phis:
        return 0.0
    # Lower 25th percentile isolates balanced (1,1)/(2,2) segments without using CNV calls
    # Order-statistic bias-corrected lower 20th percentile (z_0.20 = -0.8416) isolates balanced segments
    # smoothly without downward finite-sample bias or a discontinuous snap at a fixed threshold.
    seg_ns = [int((dp[int(seg_offsets[s]):int(seg_offsets[s+1])] >= 10).sum()) for s in range(n_segs)]
    seg_ns = [m for m in seg_ns if m >= 25]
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


def _assign_states(
    seg_lrr: np.ndarray, seg_w: np.ndarray, baf_table: np.ndarray, p_grid: np.ndarray,
    sa: np.ndarray, sb: np.ndarray, rho: float, psi: float, sigma_lrr: float,
    delta_lrr: float = 0.0, t_df: float = 4.0,
) -> tuple[float, np.ndarray, np.ndarray]:
    n_segs = seg_lrr.size
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1e-3)
    ct = (sa + sb).astype(np.float64)
    ds = np.maximum(rho * ct + 2.0 * (1.0 - rho), 1e-3)
    mu_lrr = np.log2(ds / dg) + delta_lrr
    p_maj = np.clip((rho * sa + (1.0 - rho)) / ds, 0.5, 0.9999)
    prior = -0.05 * (ct - psi) ** 2 - 0.5 * ((sa == 0) & (sb == 0))
    sig2 = max(sigma_lrr, 1e-3) ** 2
    n_maj = np.ones(n_segs, dtype=np.int32)
    n_min = np.ones(n_segs, dtype=np.int32)
    tot = 0.0
    for s in range(n_segs):
        d = seg_lrr[s] - mu_lrr
        ll_l = -seg_w[s] * 0.5 * (t_df + 1.0) * np.log1p(d * d / (t_df * sig2))
        ll_b = np.interp(p_maj, p_grid, baf_table[s])
        sc = ll_l + ll_b + prior
        bk = int(np.argmax(sc))
        tot += float(sc[bk])
        n_maj[s] = int(sa[bk])
        n_min[s] = int(sb[bk])
    return tot, n_maj, n_min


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
        for em_it in range(1, 201):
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
    n_segs = lrr.size
    warnings: list[str] = []
    if n_segs == 0:
        return {
            "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0,
            "n_major": np.zeros(0, dtype=np.int32), "n_minor": np.zeros(0, dtype=np.int32),
            "total_cn": np.zeros(0, dtype=np.int32), "seg_ccf": np.zeros(0, dtype=np.float64),
            "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(0, dtype=np.float64), "snv_mult": np.zeros(0, dtype=np.int32),
            "switch_error_rate": 0.0,
            "diagnostics": {"converged": True, "n_iter": 0, "max_iter": 200, "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": ["empty_segments"]},
        }

    w_med = float(np.median(w_raw[w_raw > 0])) if (w_raw > 0).any() else 1.0
    seg_w = np.where(w_raw > 0, np.clip(w_raw / w_med, 0.05, 20.0) * 10.0, 0.0)  # ~10 effective bins per typical segment

    for _nm, _arr in (('snp_dp_t', snp_dp_t), ('snp_alt_t', snp_alt_t), ('snv_dp_t', snv_dp_t), ('snv_alt_t', snv_alt_t)):
        if _arr is not None and not np.all(np.isfinite(np.asarray(_arr, dtype=np.float64))):
            raise ValueError(f'Non-finite value (NaN/Inf) in {_nm}')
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

    conc = _estimate_baf_conc(salt, sdp, seg_offsets)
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
    for r, p in modes[:4]:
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

    has_snv = (snv_seg is not None and snv_dp_t is not None and snv_alt_t is not None and len(snv_seg) > 0)
    if has_snv:
        vseg = np.asarray(snv_seg, dtype=np.int64)
        vdp = np.asarray(snv_dp_t, dtype=np.int32)
        valt = np.asarray(snv_alt_t, dtype=np.int32)
        vok = (vseg >= 0) & (vseg < n_segs) & (vdp > 0)
        vseg, vdp, valt = vseg[vok], vdp[vok], valt[vok]
        has_snv = vseg.size > 0
    else:
        vseg = np.zeros(0, dtype=np.int64)
        vdp = np.zeros(0, dtype=np.int32)
        valt = np.zeros(0, dtype=np.int32)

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
        for _ in range(5):
            # Continuous bounded 1D Brent refinement of purity rho
            lo_r, hi_r = max(0.015, r - 0.03), min(0.995, r + 0.03)
            opt = minimize_scalar(
                lambda rc: -_assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, float(rc), p, sigma_lrr)[0],
                bounds=(lo_r, hi_r), method="bounded", options={"xatol": 1e-4, "maxiter": 25},
            )
            r = float(opt.x)
            _, nm, nn = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, r, p, sigma_lrr)
            p_new = float(np.sum(w_raw * (nm + nn)) / max(np.sum(w_raw), 1e-6))
            if abs(p_new - p) < 1e-4:
                p = p_new
                break
            p = 0.5 * p + 0.5 * p_new
        ll_cn, nm, nn = _assign_states(lrr, seg_w, baf_table, p_grid, sa, sb, r, p, sigma_lrr)
        psi_hat = float(np.sum(w_raw * (nm + nn)) / max(np.sum(w_raw), 1e-6))
        # Gauge-reduced twin is already included in candidate modes; select strictly by continuous joint objective.
        frac_wgd = float(np.sum(w_raw[nm >= 2]) / max(np.sum(w_raw), 1e-6))
        is_wgd = frac_wgd >= 0.50
        # Deduplicate nearly identical refined modes
        if any(abs(r - x["rho"]) < 0.015 and abs(psi_hat - x["psi"]) < 0.05 and is_wgd == x["is_wgd"] for x in refined):
            continue
        snv_fit = _fit_snv_clones_bic(vseg, vdp, valt, nm, nn, r, conc=conc) if has_snv else None
        # Joint objective: CN log-lik + (-0.5 * SNV BIC) + mild diploid-parsimony prior (-3.0 for WGD)
        joint = ll_cn + (-0.5 * snv_fit["bic"] if snv_fit is not None else 0.0) - (3.0 if is_wgd else 0.0) - 0.8 * abs(psi_hat - 2.0) - 2.5 * max(0.0, psi_hat - 4.2) ** 2
        # Recompute pure CN log-lik delta vs null (excluding state priors) for null test
        dg = max(r * psi_hat + 2.0 * (1.0 - r), 1e-3)
        ct_s = (nm + nn).astype(np.float64)
        ds = np.maximum(r * ct_s + 2.0 * (1.0 - r), 1e-3)
        mu_s = np.log2(ds / dg)
        pm_s = np.clip((r * nm + (1.0 - r)) / ds, 0.5, 0.9999)
        res_s = lrr - mu_s
        res_sv = res_s[w_raw > 0] if (w_raw > 0).any() else res_s
        sigma_alt = float(np.clip(max(1.4826 * float(np.median(np.abs(res_sv - np.median(res_sv)))), 0.035), 0.035, 0.35))
        ll_cn_raw = float(-np.sum(seg_w_unit * (math.log(sigma_alt) + 0.5 * 5.0 * np.log1p((res_s * res_s) / (4.0 * sigma_alt ** 2)))))
        ll_cn_raw += float(sum(np.interp(pm_s[s], p_grid, baf_table[s]) for s in range(n_segs)))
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
            'snv_ccf': np.zeros(vseg.size, dtype=np.float64), 'snv_mult': np.ones(vseg.size, dtype=np.int32),
            'switch_error_rate': float(sw_err),
            'diagnostics': {'converged': True, 'n_iter': 0, 'max_iter': 50, 'cap_hit': False, 'nan_count': 0, 'inf_count': 0, 'warnings': warnings},
        }
    refined.sort(key=lambda x: -x["joint"])
    best = refined[0]

    # Exact diploid null check (BIC margin over S altered states + rho/psi)
    n_altered = int(np.sum(((best["nm"] != 1) | (best["nn"] != 1)) & (w_raw > 0)))
    dll_null = best["ll_cn_raw"] - null_ll
    bic_thresh = (2.0 + n_altered) * math.log(max(n_segs + sseg.size, 20))
    if dll_null <= bic_thresh:
        return {
            "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0,
            "n_major": np.ones(n_segs, dtype=np.int32), "n_minor": np.ones(n_segs, dtype=np.int32),
            "total_cn": np.full(n_segs, 2, dtype=np.int32), "seg_ccf": np.zeros(n_segs, dtype=np.float64),
            "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(vseg.size, dtype=np.float64), "snv_mult": np.ones(vseg.size, dtype=np.int32),
            "switch_error_rate": float(sw_err), "dll_null": round(float(dll_null), 2), "bic_thresh": round(float(bic_thresh), 2),
            "diagnostics": {"converged": True, "n_iter": len(refined), "max_iter": 200, "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": warnings},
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
    if sf is None:
        sf = {"n_clones": 1, "clone_ccfs": [1.0], "clone_weights": [1.0],
              "snv_ccf": np.zeros(0, dtype=np.float64), "snv_mult": np.zeros(0, dtype=np.int32), "converged": True, "n_iter": 0}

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
            "max_iter": 200,
            "cap_hit": bool(not sf["converged"]),
            "nan_count": 0,
            "inf_count": 0,
            "warnings": warnings,
        },
    }
