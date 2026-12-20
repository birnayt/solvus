"""Joint allele-specific CNV, purity/ploidy/WGD, phased-block HMM, and Kiefer-Wolfowitz CCF."""
from __future__ import annotations

import hashlib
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

# Canonical hierarchical CNV/ploidy constants (all dimensionless, continuous, and self-normalizing)
_MAX_TOTAL_CN = 8
_LRR_T_DF = 4.0  # Student-t degrees of freedom for segment-level LRR residuals
_SIGMA_SEG_GRID = np.concatenate([[0.0], np.geomspace(0.002, 0.35, 36)])  # Shared H0/H1 segment-level LRR residual SD grid
_SIGMA_SEG_GRID.setflags(write=False)
_OUTLIER_T_DF = 3.0  # Broad heavy-tailed LRR outlier component (shared under H0 and H1)
_OUTLIER_SIGMA_FLOOR = 0.35  # Minimum log2-ratio scale for the shared outlier/polymorphic component
_OUTLIER_FRAC = 0.02  # Prior fraction of polymorphic/paralogous outlier segments (shared under H0 and H1)
_SIGMA_LRR_FLOOR = 0.004  # Guard against degenerate zero-variance LRR singularity when se == 0
_HOMDEL_PRIOR_W = 0.02  # Relative prior weight on whole-segment homozygous deletion (0, 0)
_SIGMA_P_GRID = (0.0, 0.004, 0.008, 0.014, 0.022, 0.035, 0.055)  # Segment-level BAF random-effect SDs
_BAF_P_GRID = np.linspace(0.5, 0.998, 100, dtype=np.float64)
_NULL_BIC_PARAMS = 5.0  # BIC penalty DOF for marginalized H1 vs nested H0 (sigma_seg, sigma_p, delta_lrr, conc shared)
_CONC_MIN = 15.0  # Lower bound on Beta-Binomial concentration so high-imbalance samples reach interior MLE
_CONC_MAX = 5000.0
_SIGMA_DELTA_LRR = 0.12  # Weakly informative Gaussian prior SD on global log2-ratio offset delta_lrr (~8.7% depth shift)
_DELTA_LRR_BOUND = 0.5  # Search-window half-width for global log2-ratio offset optimization (> 4 * _SIGMA_DELTA_LRR)
_DELTA_COARSE_OFFSETS = (-0.16, -0.08, 0.0, 0.08, 0.16)  # Coarse offset search grid around sample depth-ratio center
_LOG_W0X = math.log(0.75)  # Mild diploid-parsimony prior (75% undoubled / 25% WGD)
_LOG_W2X = math.log(0.25)


def _logsumexp(a: np.ndarray, axis: int = -1, keepdims: bool = False) -> np.ndarray:
    """Numerically stable log-sum-exp without importing scipy.special.logsumexp overhead."""
    m = np.max(a, axis=axis, keepdims=True)
    m_safe = np.where(np.isfinite(m), m, 0.0)
    s = np.sum(np.exp(np.clip(a - m_safe, -700.0, 0.0)), axis=axis, keepdims=True)
    out = m_safe + np.log(np.maximum(s, 1.0e-300))
    if not keepdims:
        out = np.squeeze(out, axis=axis)
    return out


def _allowed_states(max_cn: int = _MAX_TOTAL_CN) -> tuple[np.ndarray, np.ndarray]:
    sa, sb = [], []
    for na in range(max_cn + 1):
        for nb in range(na + 1):
            if na + nb <= max_cn:
                sa.append(na)
                sb.append(nb)
    a_arr = np.asarray(sa, dtype=np.int32)
    b_arr = np.asarray(sb, dtype=np.int32)
    order = np.lexsort((a_arr - b_arr, a_arr + b_arr))
    return a_arr[order], b_arr[order]


def _build_baf_kernel(p_grid: np.ndarray, sigma_p: float) -> np.ndarray | None:
    """Reflected-Gaussian transition kernel K(g_out, g_in) on folded p_major in [0.5, 1)."""
    if sigma_p <= 1.0e-6:
        return None
    d1 = (p_grid[None, :] - p_grid[:, None]) / sigma_p
    d2 = ((1.0 - p_grid[None, :]) - p_grid[:, None]) / sigma_p
    k = np.exp(np.clip(-0.5 * d1 * d1, -700.0, 0.0)) + np.exp(np.clip(-0.5 * d2 * d2, -700.0, 0.0))
    k /= np.maximum(k.sum(axis=1, keepdims=True), 1.0e-300)
    return k


_BAF_KERNELS: dict[float, np.ndarray | None] = {
    sp: _build_baf_kernel(_BAF_P_GRID, sp) for sp in _SIGMA_P_GRID
}
_SIGMA_P_CONC_GRID = _SIGMA_P_GRID + (0.09, 0.16, 0.30)  # Extended segment-SD grid for hierarchical conc MLE
_BAF_CONC_P_GRID = np.linspace(0.5, 0.998, 40, dtype=np.float64)
_BAF_CONC_KERNEL_ROWS: dict[float, np.ndarray] = {
    sp: k[0].copy() for sp in _SIGMA_P_CONC_GRID if (k := _build_baf_kernel(_BAF_CONC_P_GRID, sp)) is not None
}


def _convolve_baf_table(baf_table: np.ndarray, p_grid: np.ndarray, sigma_p: float) -> np.ndarray:
    """Marginalize segment BAF log-likelihood rows over a reflected-Gaussian random effect."""
    if sigma_p <= 1.0e-6 or baf_table.size == 0:
        return baf_table
    k = _BAF_KERNELS.get(sigma_p) if p_grid is _BAF_P_GRID else _build_baf_kernel(p_grid, sigma_p)
    if k is None:
        return baf_table
    m = np.max(baf_table, axis=1, keepdims=True)
    eb = np.exp(np.clip(baf_table - m, -700.0, 0.0))
    out = m + np.log(np.maximum(eb @ k.T, 1.0e-300))
    flat = m[:, 0] == np.min(baf_table, axis=1)
    if np.any(flat):
        out[flat] = m[flat]
    return out


def _log_binom_vec(k: np.ndarray, n: np.ndarray, p: np.ndarray, k_min: int = 0, conc: float = 0.0) -> np.ndarray:
    llu, lpd, _, _ = _log_binom_and_trunc(k, n, p, k_min=k_min, conc=conc)
    return llu - lpd


def _log_binom_and_trunc(
    k: np.ndarray, n: np.ndarray, p: np.ndarray, k_min: int = 0, conc: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (ll_untrunc, log_p_det, p_lt, ek_lt) for exact left-truncated (Beta-)Binomial EM."""
    pc = np.clip(p, 1.0e-12, 1.0 - 1.0e-12)
    is_bb = 0.0 < conc < 1.0e5
    if is_bb:
        a = pc * conc
        b = (1.0 - pc) * conc
        log_norm = gammaln(n + 1.0) - gammaln(n + conc) - gammaln(a) - gammaln(b) + gammaln(conc)
        llu = log_norm - gammaln(k + 1.0) - gammaln(n - k + 1.0) + gammaln(k + a) + gammaln(n - k + b)
    else:
        lc = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
        llu = lc + k * np.log(pc) + (n - k) * np.log1p(-pc)
    if k_min < 2:
        z = np.zeros_like(pc, dtype=np.float64)
        return llu, z, z, z
    p_lt = np.zeros_like(pc, dtype=np.float64)
    ek_lt = np.zeros_like(pc, dtype=np.float64)
    if k_min <= 64:
        log_n1 = gammaln(n + 1.0)
        log_pc = np.log(pc)
        log_1mpc = np.log1p(-pc)
        for j in range(k_min):
            nmj = np.maximum(n - j, 0.0)
            if is_bb:
                lp = log_norm - gammaln(j + 1.0) - gammaln(nmj + 1.0) + gammaln(j + a) + gammaln(nmj + b)
            else:
                lp = log_n1 - gammaln(j + 1.0) - gammaln(nmj + 1.0) + float(j) * log_pc + nmj * log_1mpc
            pj = np.where(n >= j, np.exp(np.clip(lp, -700.0, 0.0)), 0.0)
            p_lt += pj
            ek_lt += pj * float(j)
    else:
        b_param = np.maximum(n - k_min + 1.0, 1.0)
        p_ge_raw = np.where(n >= k_min, betainc(float(k_min), b_param, pc), 1.0)
        p_lt = np.clip(1.0 - p_ge_raw, 0.0, 1.0)
        ek_lt = p_lt * np.minimum(n * pc, float(k_min - 1))
    p_ge = np.where(n >= k_min, np.clip(1.0 - p_lt, 1.0e-12, 1.0), 1.0)
    p_lt_c = np.where(n >= k_min, np.clip(p_lt, 0.0, 1.0 - 1.0e-12), 0.0)
    return llu, np.log(p_ge), p_lt_c, np.where(n >= k_min, ek_lt, 0.0)


def _estimate_baf_conc_pair(
    alt: np.ndarray, dp: np.ndarray, seg_offsets: np.ndarray, threads: int = 1,
) -> tuple[float, float]:
    """Empirical-Bayes Beta-Binomial concentration estimates: (conc_alt, conc_null)."""
    n_segs = seg_offsets.size - 1
    if _core is not None:
        good_keys: list[tuple[tuple[int, int, int, int, int, int], int]] = []
        for s in range(n_segs):
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            m = hi - lo
            if m < 25:
                continue
            d_s = dp[lo:hi].astype(np.uint64, copy=False) if int(np.min(dp[lo:hi])) >= 0 else dp[lo:hi].astype(np.int64, copy=False)
            a_s = np.clip(alt[lo:hi], 0, dp[lo:hi]).astype(np.uint64, copy=False) if d_s.dtype == np.uint64 else alt[lo:hi].astype(np.int64, copy=False)
            key = (
                m,
                int(np.sum(d_s)),
                int(np.sum(a_s)),
                int(np.sum(d_s * d_s)),
                int(np.sum(a_s * a_s)),
                int(np.sum(d_s * a_s)),
            )
            good_keys.append((key, s))
        if not good_keys:
            return 0.0, 0.0
        # Sort by content-invariant moments (tie-break equal tuples via digest of sorted (dp, alt))
        good_keys.sort(key=lambda x: x[0])
        ti = 0
        while ti < len(good_keys):
            tj = ti + 1
            while tj < len(good_keys) and good_keys[tj][0] == good_keys[ti][0]:
                tj += 1
            if tj - ti > 1:
                tied = []
                for tk in range(ti, tj):
                    s_t = good_keys[tk][1]
                    lo_t, hi_t = int(seg_offsets[s_t]), int(seg_offsets[s_t + 1])
                    ds_t = dp[lo_t:hi_t]
                    as_t = alt[lo_t:hi_t]
                    od_t = np.lexsort((as_t, ds_t))
                    dig = hashlib.blake2b(ds_t[od_t].tobytes() + as_t[od_t].tobytes(), digest_size=16).digest()
                    tied.append((dig, good_keys[tk]))
                tied.sort(key=lambda x: x[0])
                for tk in range(ti, tj):
                    good_keys[tk] = tied[tk - ti][1]
            ti = tj
        good = [s for _, s in good_keys]
        if len(good) > 64:
            pick = np.linspace(0, len(good) - 1, 64, dtype=np.int64)
            good = [good[int(i)] for i in pick]
        chunks_a: list[np.ndarray] = []
        chunks_d: list[np.ndarray] = []
        lens: list[int] = []
        per_seg_cap = max(500, 65536 // max(len(good), 1))
        for s in good:
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            m = hi - lo
            ds_s = dp[lo:hi]
            as_s = alt[lo:hi]
            od_s = np.lexsort((as_s, ds_s))
            ds_s = ds_s[od_s]
            as_s = as_s[od_s]
            if m > per_seg_cap:
                sel = np.linspace(0, m - 1, per_seg_cap, dtype=np.int64)
                chunks_a.append(as_s[sel])
                chunks_d.append(ds_s[sel])
                lens.append(per_seg_cap)
            else:
                chunks_a.append(as_s)
                chunks_d.append(ds_s)
                lens.append(m)
        sub_alt = np.concatenate(chunks_a).astype(np.int32, copy=False)
        sub_dp = np.concatenate(chunks_d).astype(np.int32, copy=False)
        lens_a = np.asarray(lens, dtype=np.int64)
        sub_off = np.zeros(len(good) + 1, dtype=np.int64)
        np.cumsum(lens_a, out=sub_off[1:])
        nt = int(threads)

        # Outlier-robust hierarchical H0 marginal MLE jointly over (conc, sigma_p),
        # separating within-segment Beta-Binomial overdispersion from between-segment imbalance
        # without a hard per-segment significance threshold.
        p_grid = _BAF_CONC_P_GRID
        log_ng = math.log(float(p_grid.size))

        def _hier_ll(c: float) -> float:
            tbl = _core.precompute_baf_table(sub_alt, sub_dp, None, None, sub_off, p_grid, 0.02, c, nt)
            ll_unif = _logsumexp(tbl, axis=1) - log_ng
            m_row = np.max(tbl, axis=1, keepdims=True)
            eb = np.exp(np.clip(tbl - m_row, -700.0, 0.0))
            best_ll = -1.0e300
            for sp in _SIGMA_P_CONC_GRID:
                ll_in = tbl[:, 0] if sp <= 1.0e-6 else (m_row[:, 0] + np.log(np.maximum(eb @ _BAF_CONC_KERNEL_ROWS[sp], 1.0e-300)))
                val = float(np.sum(np.logaddexp(_LOG_INLIER + ll_in, _LOG_OUTLIER + ll_unif)))
                if val > best_ll:
                    best_ll = val
            return best_ll

        conc_grid = [float(x) for x in np.geomspace(_CONC_MIN, _CONC_MAX, 10)] + [0.0]
        vals = [_hier_ll(c) for c in conc_grid]
        bi = int(np.argmax(vals))
        best_c = conc_grid[bi]
        best_v = vals[bi]
        if best_c > 0.0:
            lo_lc = math.log(conc_grid[bi - 1]) if bi > 0 else math.log(_CONC_MIN)
            hi_lc = math.log(conc_grid[bi + 1]) if (bi + 1 < len(conc_grid) - 1) else math.log(_CONC_MAX)
            opt = minimize_scalar(
                lambda lc: -_hier_ll(math.exp(lc)),
                bounds=(lo_lc, hi_lc),
                method="bounded",
                options={"xatol": 0.05, "maxiter": 6},
            )
            if -float(opt.fun) > best_v:
                best_c = math.exp(float(opt.x))
        return float(best_c), float(best_c)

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
        return 0.0, 0.0
    med_m = float(np.median(seg_ns)) if seg_ns else 100.0
    se_phi = math.sqrt(2.0 / max(med_m, 10.0))
    phi_hat = float(np.percentile(phis, 20)) + 0.8416 * se_phi
    if phi_hat <= 1.001:
        return 0.0, 0.0
    ndp = float(np.median(med_dps))
    conc = (ndp - 1.0) / max(phi_hat - 1.0, 1.0e-4) - 1.0
    if conc >= 1.0e5:
        return 0.0, 0.0
    c_val = float(np.clip(conc, _CONC_MIN, 1.0e5))
    return c_val, c_val


def _estimate_baf_conc(alt: np.ndarray, dp: np.ndarray, seg_offsets: np.ndarray, threads: int = 1) -> float:
    """Empirical-Bayes Beta-Binomial concentration estimate across informative segments."""
    return _estimate_baf_conc_pair(alt, dp, seg_offsets, threads=threads)[0]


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
        seg_scores.append((float(np.mean((k / n - 0.5) ** 2)), hi - lo, int(np.sum(dp[lo:hi], dtype=np.int64)), int(np.sum(alt[lo:hi], dtype=np.int64)), s))
    seg_scores.sort(key=lambda x: (-x[0], -x[1], -x[2], -x[3]))
    top_segs = [x[4] for x in seg_scores[:8]]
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


class _StatePriorTable:
    """Cached normalized karyotype log-priors: undoubled (0x) and doubled (2x WGD)."""

    def __init__(self, sa: np.ndarray, sb: np.ndarray) -> None:
        self.sa = sa
        self.sb = sb
        self.ct = (sa + sb).astype(np.float64)
        self.is_even = (sa % 2 == 0) & (sb % 2 == 0)
        self.is_homdel = (sa == 0) & (sb == 0)
        self.log_fact_ct = gammaln(self.ct + 1.0)
        self.log_part_ct = np.log((sa + sb) // 2 + 1.0)
        ch = self.ct * 0.5
        self.ch = ch
        self.log_fact_ch = gammaln(ch + 1.0)
        self.log_part_ch = np.log((sa + sb) // 4 + 1.0)
        self.log_hd_w = math.log(_HOMDEL_PRIOR_W)
        # Freeze state descriptors and precompute exact total-CN groups for _sigma_seg_profile.
        self.ct.setflags(write=False)
        self.is_even.setflags(write=False)
        ct_u, ct_inv = np.unique(self.ct, return_inverse=True)
        ct_u.setflags(write=False)
        self._ct_u = ct_u
        self._ct_groups = tuple(np.flatnonzero(ct_inv == c) for c in range(ct_u.size))
        self._even_ct_idx = np.asarray(
            [c for c, cols in enumerate(self._ct_groups) if np.any(self.is_even[cols])],
            dtype=np.int64,
        )
        self._even_ct_groups = tuple(
            cols[self.is_even[cols]] for cols in (self._ct_groups[int(c)] for c in self._even_ct_idx)
        )
        self._even_is_slice2 = bool(
            self._even_ct_idx.size > 0
            and np.array_equal(self._even_ct_idx, np.arange(0, ct_u.size, 2))
        )

    def log_prior_0x(self, psi: float) -> np.ndarray:
        """Analytical Poisson(c; psi) / (floor(c/2) + 1) prior (unbiased by max_cn truncation)."""
        ps = max(psi, 1.0e-3)
        lp = self.ct * math.log(ps) - ps - self.log_fact_ct - self.log_part_ct
        return np.where(self.is_homdel, lp + self.log_hd_w, lp)

    def log_prior_2x(self, psi: float) -> np.ndarray:
        """Exact doubled-karyotype prior (2*n_A, 2*n_B) matching Poisson(psi/2) without truncation bias."""
        psi_half = max(0.5 * psi, 0.5)
        lp = np.where(
            self.is_even,
            self.ch * math.log(psi_half) - psi_half - self.log_fact_ch - self.log_part_ch,
            -1.0e30,
        )
        return np.where(self.is_homdel, lp + self.log_hd_w, lp)


_STUDENT_T_C = float(gammaln(0.5 * (_LRR_T_DF + 1.0)) - gammaln(0.5 * _LRR_T_DF) - 0.5 * math.log(_LRR_T_DF * math.pi))
_OUTLIER_T_C = float(gammaln(0.5 * (_OUTLIER_T_DF + 1.0)) - gammaln(0.5 * _OUTLIER_T_DF) - 0.5 * math.log(_OUTLIER_T_DF * math.pi))
_LOG_INLIER = math.log(1.0 - _OUTLIER_FRAC)
_LOG_OUTLIER = math.log(_OUTLIER_FRAC)


def _eval_marginal_cn(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_seg: float,
    ll_baf_out: np.ndarray,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact marginalized CN log-likelihood over discrete states and {0x, 2x} karyotype classes."""
    sig = np.sqrt(se * se + sig_seg * sig_seg + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    d = lrr[:, None] - mu[None, :]
    ll_l = _STUDENT_T_C - np.log(sig[:, None]) - 0.5 * (_LRR_T_DF + 1.0) * np.log1p((d * d) / (_LRR_T_DF * sig[:, None] ** 2))
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)
    ll_emit = ll_l + ll_b

    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    ll_out = _OUTLIER_T_C - np.log(sig_out) - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((lrr * lrr) / (_OUTLIER_T_DF * sig_out * sig_out)) + ll_baf_out

    lp0 = priors.log_prior_0x(psi)
    lp2 = priors.log_prior_2x(psi)
    comp0 = lp0[None, :] + ll_emit
    comp2 = lp2[None, :] + ll_emit
    ll_s0 = np.logaddexp(_LOG_INLIER + _logsumexp(comp0, axis=1), _LOG_OUTLIER + ll_out)
    ll_s2 = np.logaddexp(_LOG_INLIER + _logsumexp(comp2, axis=1), _LOG_OUTLIER + ll_out)
    tot0 = float(np.sum(ll_s0))
    tot2 = float(np.sum(ll_s2))
    tot = float(np.logaddexp(_LOG_W0X + tot0, _LOG_W2X + tot2))
    pick_2x = (_LOG_W2X + tot2) > (_LOG_W0X + tot0)
    best_lp = lp2 if pick_2x else lp0
    best_comp = comp2 if pick_2x else comp0
    return tot, best_comp, best_lp


def _group_logsumexp(mat: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Row-wise logsumexp over a column subset, preserving -inf for all--inf rows."""
    if cols.size == 1:
        return mat[:, cols[0]]
    sub = mat[:, cols]
    lse = _logsumexp(sub, axis=1)
    rmax = np.max(sub, axis=1)
    if np.any(np.isneginf(rmax)):
        return np.where(np.isneginf(rmax), -np.inf, lse)
    return lse


def _sigma_seg_profile(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_grid: np.ndarray,
    ll_baf_out: np.ndarray,
) -> np.ndarray:
    """Exact profile log-likelihood over sig_grid, collapsing states with identical total CN."""
    n_s = lrr.size
    n_m = sig_grid.size
    if n_s == 0:
        return np.zeros(n_m, dtype=np.float64)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)  # (S, K)
    lp0 = priors.log_prior_0x(psi)
    lp2 = priors.log_prior_2x(psi)

    # Collapse states sharing total CN (identical Student-t LRR term) before profiling sigma_seg.
    ct_u = priors._ct_u
    n_c = ct_u.size
    b0_all = ll_b + lp0[None, :]
    b2_all = ll_b + lp2[None, :]
    b0 = np.empty((n_s, n_c), dtype=np.float64)
    for c, cols in enumerate(priors._ct_groups):
        b0[:, c] = _group_logsumexp(b0_all, cols)

    even_ok = bool(priors._even_ct_idx.size > 0 and np.all(lp2[~priors.is_even] < -1.0e20))
    if even_ok:
        even_c = priors._even_ct_idx
        even_groups = priors._even_ct_groups
        use_slice2 = priors._even_is_slice2
    else:
        even_c = None
        even_groups = priors._ct_groups
        use_slice2 = False
    n_e = len(even_groups)
    b2 = np.empty((n_s, n_e), dtype=np.float64)
    for j, cols in enumerate(even_groups):
        b2[:, j] = _group_logsumexp(b2_all, cols)

    ds_u = np.maximum(rho * ct_u + 2.0 * (1.0 - rho), 1.0e-3)
    mu_u = np.log2(ds_u / dg)
    d2 = (lrr[:, None] - mu_u[None, :]) ** 2  # (S, C)
    se_sq = se * se
    sig_sq = sig_grid * sig_grid + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR
    half_df1 = 0.5 * (_LRR_T_DF + 1.0)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)
    inlier_c = _LOG_INLIER + _STUDENT_T_C
    outlier_c = _LOG_OUTLIER + _OUTLIER_T_C
    use_df4 = _LRR_T_DF == 4.0

    chunk = 64
    tot0 = np.zeros(n_m, dtype=np.float64)
    tot2 = np.zeros(n_m, dtype=np.float64)

    if use_df4:
        m0 = np.max(b0, axis=1)
        m0_s = np.where(np.isfinite(m0), m0, 0.0)
        w0 = np.exp(np.clip(b0 - m0_s[:, None], -700.0, 0.0))
        m2 = np.max(b2, axis=1)
        m2_s = np.where(np.isfinite(m2), m2, 0.0)
        w2 = np.exp(np.clip(b2 - m2_s[:, None], -700.0, 0.0))
        buf_s = min(chunk, n_s)
        buf = np.empty((n_m, buf_s, n_c), dtype=np.float64)
        buf2 = np.empty((n_m, buf_s, n_c), dtype=np.float64)
        buf_e = np.empty((n_m, buf_s, n_e), dtype=np.float64)

    for s0 in range(0, n_s, chunk):
        s1 = min(n_s, s0 + chunk)
        sc = s1 - s0
        sig = np.sqrt(se_sq[None, s0:s1] + sig_sq[:, None])  # (M, sc)
        log_sig = np.log(sig)
        inv_df_s2 = 1.0 / (_LRR_T_DF * sig * sig)
        sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
        lrr_c = lrr[s0:s1]
        lo_c = (
            outlier_c
            - np.log(sig_out)
            - half_odf1 * np.log1p((lrr_c[None, :] ** 2) / (_OUTLIER_T_DF * sig_out * sig_out))
            + ll_baf_out[None, s0:s1]
        )
        base = inlier_c - log_sig
        b0_blk = b0[s0:s1, :]
        b2_blk = b2[s0:s1, :]
        d2_blk = d2[s0:s1, :]

        if use_df4:
            # Exact df=4 identity: (1 + x)^(-5/2) = inv_t^2 * sqrt(inv_t), avoiding log1p/exp in the 3D kernel.
            kv = buf[:, :sc, :]
            tmp = buf2[:, :sc, :]
            ke = buf_e[:, :sc, :]
            np.multiply(d2_blk[None, :, :], inv_df_s2[:, :, None], out=kv)
            kv += 1.0
            np.reciprocal(kv, out=kv)
            np.sqrt(kv, out=tmp)
            kv *= kv
            kv *= tmp
            kv_e = kv[:, :, ::2] if use_slice2 else (kv if even_c is None else kv[:, :, even_c])
            np.multiply(kv_e, w2[None, s0:s1, :], out=ke)
            s_in2 = np.sum(ke, axis=2)
            np.multiply(kv, w0[None, s0:s1, :], out=kv)
            s_in0 = np.sum(kv, axis=2)

            log_s0 = m0_s[None, s0:s1] + np.log(np.maximum(s_in0, 1.0e-300))
            log_s2 = m2_s[None, s0:s1] + np.log(np.maximum(s_in2, 1.0e-300))
            # Per-(m, s) log-space fallback prevents underflow drift on extreme LRR outliers.
            bad0 = ~np.isfinite(s_in0) | (s_in0 <= 1.0e-250)
            if np.any(bad0):
                rm, cs = np.nonzero(bad0)
                x_sel = d2_blk[cs, :] * inv_df_s2[rm, cs, None]
                log_s0[rm, cs] = _logsumexp(-half_df1 * np.log1p(x_sel) + b0_blk[cs, :], axis=1)
            bad2 = ~np.isfinite(s_in2) | (s_in2 <= 1.0e-250)
            if np.any(bad2):
                rm, cs = np.nonzero(bad2)
                d2_e = d2_blk[:, ::2] if use_slice2 else (d2_blk if even_c is None else d2_blk[:, even_c])
                x_sel = d2_e[cs, :] * inv_df_s2[rm, cs, None]
                log_s2[rm, cs] = _logsumexp(-half_df1 * np.log1p(x_sel) + b2_blk[cs, :], axis=1)
            in0 = base + log_s0
            in2 = base + log_s2
        else:
            ll_k = -half_df1 * np.log1p(d2_blk[None, :, :] * inv_df_s2[:, :, None])
            ll_k_e = ll_k[:, :, ::2] if use_slice2 else (ll_k if even_c is None else ll_k[:, :, even_c])
            in0 = base + _logsumexp(ll_k + b0_blk[None, :, :], axis=2)
            in2 = base + _logsumexp(ll_k_e + b2_blk[None, :, :], axis=2)

        tot0 += np.sum(np.logaddexp(in0, lo_c), axis=1)
        tot2 += np.sum(np.logaddexp(in2, lo_c), axis=1)
    return np.logaddexp(_LOG_W0X + tot0, _LOG_W2X + tot2)


def _best_sigma_seg(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_grid: np.ndarray,
    ll_baf_out: np.ndarray,
) -> float:
    """Exact vectorized profile maximization of segment-level excess LRR SD sigma_seg."""
    tot = _sigma_seg_profile(lrr, se, baf_conv, p_grid, priors, rho, psi, sig_grid, ll_baf_out)
    return float(sig_grid[int(np.argmax(tot))])


def _delta_lrr_center(lrr: np.ndarray, weights: np.ndarray | None = None) -> float:
    """Depth-ratio weighted mean log2 offset (0 when already mean-ratio normalized)."""
    lin = np.power(2.0, np.clip(lrr, -3.0, 3.0))
    if weights is not None:
        w_sum = float(np.sum(weights))
        if w_sum > 0.0:
            mean_r = float(np.sum(weights * lin) / w_sum)
            return float(np.clip(math.log2(max(mean_r, 1.0e-4)), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))
    mean_r = float(np.mean(lin)) if lin.size > 0 else 1.0
    return float(np.clip(math.log2(max(mean_r, 1.0e-4)), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))


def _eval_diploid_null(
    lrr: np.ndarray,
    se: np.ndarray,
    ll_baf0: np.ndarray,
    ll_baf_out: np.ndarray,
    sigma_delta: float | None = None,
) -> float:
    """Profile-maximized diploid null H0: state (1, 1) with free sigma_seg >= 0 and delta_lrr ~ N(0, sigma_delta^2)."""
    sd = _SIGMA_DELTA_LRR if sigma_delta is None else float(sigma_delta)
    sig_grid = _SIGMA_SEG_GRID
    sig = np.sqrt(se[:, None] ** 2 + sig_grid[None, :] ** 2 + _SIGMA_LRR_FLOOR ** 2)
    log_sig = np.log(sig)
    inv_df_s2 = 1.0 / (_LRR_T_DF * sig * sig)
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    log_so = np.log(sig_out)
    inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_out * sig_out)
    half_df1 = 0.5 * (_LRR_T_DF + 1.0)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)

    def _at_delta(dl: float) -> float:
        r2 = (lrr - dl) ** 2
        ll_in = _STUDENT_T_C - log_sig - half_df1 * np.log1p(r2[:, None] * inv_df_s2) + ll_baf0[:, None]
        ll_out = _OUTLIER_T_C - log_so - half_odf1 * np.log1p(r2[:, None] * inv_odf_s2) + ll_baf_out[:, None]
        pen = -0.5 * (dl / sd) ** 2 if sd > 0.0 else 0.0
        return float(np.max(np.sum(np.logaddexp(_LOG_INLIER + ll_in, _LOG_OUTLIER + ll_out), axis=0))) + pen

    if sd <= 0.0 or lrr.size == 0:
        return _at_delta(0.0)
    med = float(np.median(lrr))
    dgrid = np.unique(np.clip(np.concatenate([
        np.linspace(-_DELTA_LRR_BOUND, _DELTA_LRR_BOUND, 21),
        np.linspace(med - 0.12, med + 0.12, 25),
        [0.0, med],
    ]), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))
    vals = [_at_delta(float(dl)) for dl in dgrid]
    bi = int(np.argmax(vals))
    best = vals[bi]
    step = 0.015
    lo = max(-_DELTA_LRR_BOUND, float(dgrid[bi]) - step)
    hi = min(_DELTA_LRR_BOUND, float(dgrid[bi]) + step)
    for dl in np.linspace(lo, hi, 11):
        v = _at_delta(float(dl))
        if v > best:
            best = v
    return best


def _best_delta_lrr(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_seg: float,
    ll_baf_out: np.ndarray, d_cur: float = 0.0, wide: bool = False,
) -> float:
    """Two-stage vectorized profile maximization of global LRR offset delta_lrr ~ N(0, _SIGMA_DELTA_LRR^2)."""
    sd = float(_SIGMA_DELTA_LRR)
    if sd <= 0.0 or lrr.size == 0:
        return 0.0
    sig = np.sqrt(se * se + sig_seg * sig_seg + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)
    lp0 = priors.log_prior_0x(psi)
    lp2 = priors.log_prior_2x(psi)
    log_sig = np.log(sig)
    inv_df_s2 = 1.0 / (_LRR_T_DF * sig * sig)
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    log_so = np.log(sig_out)
    inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_out * sig_out)
    half_df1 = 0.5 * (_LRR_T_DF + 1.0)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)
    n_s = lrr.size

    def _eval_grid(dgrid: np.ndarray) -> np.ndarray:
        t0 = np.zeros(dgrid.size, dtype=np.float64)
        t2 = np.zeros(dgrid.size, dtype=np.float64)
        for s0 in range(0, n_s, 128):
            s1 = min(n_s, s0 + 128)
            ld = lrr[None, s0:s1] - dgrid[:, None]
            r = ld[:, :, None] - mu[None, None, :]
            ll_l = _STUDENT_T_C - log_sig[None, s0:s1, None] - half_df1 * np.log1p(r * r * inv_df_s2[None, s0:s1, None])
            emit = ll_l + ll_b[None, s0:s1, :]
            in0 = _logsumexp(emit + lp0[None, None, :], axis=2)
            in2 = _logsumexp(emit + lp2[None, None, :], axis=2)
            ll_out = _OUTLIER_T_C - log_so[None, s0:s1] - half_odf1 * np.log1p(ld * ld * inv_odf_s2[None, s0:s1]) + ll_baf_out[None, s0:s1]
            lo_c = _LOG_OUTLIER + ll_out
            t0 += np.sum(np.logaddexp(_LOG_INLIER + in0, lo_c), axis=1)
            t2 += np.sum(np.logaddexp(_LOG_INLIER + in2, lo_c), axis=1)
        return np.logaddexp(_LOG_W0X + t0, _LOG_W2X + t2) - 0.5 * (dgrid / sd) ** 2

    span = max(0.16, 2.5 * sd) if wide else 0.04
    n_pts = 17 if wide else 9
    g1 = np.linspace(max(-_DELTA_LRR_BOUND, d_cur - span), min(_DELTA_LRR_BOUND, d_cur + span), n_pts, dtype=np.float64)
    v1 = _eval_grid(g1)
    bi = int(np.argmax(v1))
    step = float(g1[1] - g1[0]) if g1.size > 1 else 0.01
    g2 = np.linspace(max(-_DELTA_LRR_BOUND, float(g1[bi]) - step), min(_DELTA_LRR_BOUND, float(g1[bi]) + step), 9, dtype=np.float64)
    v2 = _eval_grid(g2)
    return float(g2[int(np.argmax(v2))])


def _coarse_marginal_grid(
    lrr: np.ndarray, se: np.ndarray, baf_convs: dict[float, np.ndarray], p_grid: np.ndarray,
    priors: _StatePriorTable, rho_grid: np.ndarray, psi_grid: np.ndarray, ll_baf_out: np.ndarray,
    weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Chunked vectorized marginalized 2D (rho, psi) grid over noise scales and coarse delta_lrr offsets."""
    n_r, n_p, n_s = rho_grid.size, psi_grid.size, lrr.size
    best_sc = np.full((n_r, n_p), -1.0e300, dtype=np.float64)
    best_dc = np.zeros((n_r, n_p), dtype=np.float64)
    sd = float(_SIGMA_DELTA_LRR)
    if sd > 0.0 and n_s > 0:
        d0 = _delta_lrr_center(lrr, weights)
        d_coarse = np.unique(np.clip(d0 + np.asarray(_DELTA_COARSE_OFFSETS, dtype=np.float64), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))
        prior_d = -0.5 * (d_coarse / sd) ** 2
    else:
        d_coarse = np.array([0.0], dtype=np.float64)
        prior_d = np.array([0.0], dtype=np.float64)
    n_d = d_coarse.size
    p0, p1 = float(p_grid[0]), float(p_grid[-1])
    ng = p_grid.size
    scale_g = float(ng - 1) / max(p1 - p0, 1.0e-12)
    ds = np.maximum(rho_grid[:, None] * priors.ct[None, :] + 2.0 * (1.0 - rho_grid[:, None]), 1.0e-3)
    p_maj = np.clip((rho_grid[:, None] * priors.sa[None, :] + (1.0 - rho_grid[:, None])) / ds, p0, p1)
    pos = (p_maj - p0) * scale_g
    idx = np.minimum(pos.astype(np.int64), ng - 2)
    frac = pos - idx
    log2_ds = np.log2(ds)
    log2_dgs = np.log2(np.maximum(rho_grid[:, None] * psi_grid[None, :] + 2.0 * (1.0 - rho_grid[:, None]), 1.0e-3))
    lps = np.stack([priors.log_prior_0x(float(p)) for p in psi_grid], axis=0)
    half_df1 = 0.5 * (_LRR_T_DF + 1.0)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)
    for ss_c, sp_c in ((0.008, _SIGMA_P_GRID[0]), (0.025, _SIGMA_P_GRID[3]), (0.060, _SIGMA_P_GRID[4])):
        bc = baf_convs[sp_c]
        sig = np.sqrt(se * se + ss_c * ss_c + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
        inv_df_s2 = 1.0 / (_LRR_T_DF * sig * sig)
        log_sig = np.log(sig)
        sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
        log_so = np.log(sig_out)
        inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_out * sig_out)
        accs = np.zeros((n_d, n_r, n_p), dtype=np.float64)
        for s0 in range(0, n_s, 128):
            s1 = min(n_s, s0 + 128)
            lv_c = lrr[s0:s1]
            ls_c = log_sig[s0:s1]
            is2_c = inv_df_s2[s0:s1]
            lso_c = log_so[s0:s1]
            ios2_c = inv_odf_s2[s0:s1]
            bo_c = ll_baf_out[s0:s1]
            ll_b = bc[s0:s1, idx] * (1.0 - frac)[None, :, :] + bc[s0:s1, idx + 1] * frac[None, :, :]
            for id_ in range(n_d):
                ld_c = lv_c - float(d_coarse[id_])
                lo_c = (_LOG_OUTLIER + _OUTLIER_T_C - lso_c - half_odf1 * np.log1p(ld_c * ld_c * ios2_c) + bo_c)[:, None]
                for ip in range(n_p):
                    mu = log2_ds - log2_dgs[:, ip:ip + 1]
                    d = ld_c[:, None, None] - mu[None, :, :]
                    ll_l = _STUDENT_T_C - ls_c[:, None, None] - half_df1 * np.log1p((d * d) * is2_c[:, None, None])
                    ll_in = _logsumexp(lps[ip][None, None, :] + ll_l + ll_b, axis=2)
                    accs[id_, :, ip] += np.sum(np.logaddexp(_LOG_INLIER + ll_in, lo_c), axis=0)
        for id_ in range(n_d):
            acc = accs[id_] + float(prior_d[id_])
            better = acc > best_sc
            best_sc = np.where(better, acc, best_sc)
            best_dc = np.where(better, float(d_coarse[id_]), best_dc)
    return best_sc, best_dc


def _extract_candidate_modes(scores: np.ndarray, rho_grid: np.ndarray, psi_grid: np.ndarray) -> list[tuple[float, float]]:
    """Extract strict 2D local maxima first, then top separated points, plus WGD and gauge twins."""
    n_r, n_p = scores.shape
    peaks: list[tuple[float, int, int]] = []
    for ir in range(n_r):
        r_lo, r_hi = max(0, ir - 1), min(n_r, ir + 2)
        for ip in range(n_p):
            p_lo, p_hi = max(0, ip - 1), min(n_p, ip + 2)
            v = float(scores[ir, ip])
            if v >= float(np.max(scores[r_lo:r_hi, p_lo:p_hi])):
                peaks.append((v, ir, ip))
    peaks.sort(key=lambda x: (-x[0], x[1], x[2]))
    modes: list[tuple[float, float]] = []
    for _, ir, ip in peaks:
        r, p = float(rho_grid[ir]), float(psi_grid[ip])
        if all(abs(r - mr) > 0.04 or abs(p - mp) > 0.28 for mr, mp in modes):
            modes.append((r, p))
        if len(modes) >= 14:
            break
    if len(modes) < 14:
        flat_ord = np.argsort(-scores.ravel(), kind="mergesort")
        for fi in flat_ord[:500]:
            ir, ip = divmod(int(fi), n_p)
            r, p = float(rho_grid[ir]), float(psi_grid[ip])
            if all(abs(r - mr) > 0.04 or abs(p - mp) > 0.28 for mr, mp in modes):
                modes.append((r, p))
            if len(modes) >= 14:
                break
    # Explicitly add exact doubled, halved, and additive-normal gauge twins of the top 6 modes
    extra: list[tuple[float, float]] = []
    for r, p in modes[:6]:
        if p * 2.0 <= 4.8:
            r2 = r / (2.0 - r)
            if 0.015 <= r2 <= 0.99:
                extra.append((r2, p * 2.0))
        if p * 0.5 >= 1.25:
            rh = 2.0 * r / (1.0 + r)
            if 0.015 <= rh <= 0.99:
                extra.append((rh, p * 0.5))
        if p - 2.0 >= 1.25:
            rg = r / (1.0 + r)
            if 0.015 <= rg <= 0.99:
                extra.append((rg, p - 2.0))
        if p + 2.0 <= 4.8 and r < 0.5:
            rg2 = r / (1.0 - r)
            if 0.015 <= rg2 <= 0.99:
                extra.append((rg2, p + 2.0))
    modes.extend(extra)
    return modes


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
    max_iter: int = 2000,
) -> dict[str, Any]:
    """Exact left-truncated mixture EM with Dirichlet(1)-marginalized multiplicities and VDM splitting."""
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
    denom_v = np.maximum(rho * ct_v + 2.0 * (1.0 - rho), 1.0e-3)
    unit_f = rho / denom_v
    dp_f = snv_dp.astype(np.float64)
    alt_f = snv_alt.astype(np.float64)

    states_present = sorted(set(zip(na_v.tolist(), nb_v.tolist())))
    n_st = len(states_present)
    st_to_id = {st: i for i, st in enumerate(states_present)}
    st_id_v = np.array([st_to_id[(int(a), int(b))] for a, b in zip(na_v.tolist(), nb_v.tolist())], dtype=np.int32)
    st_mults = [_clonal_mult_set(a, b) for a, b in states_present]
    max_m = max(max(ms) for ms in st_mults)

    valid_m_st = np.zeros((n_st, max_m), dtype=bool)
    for sid, ms in enumerate(st_mults):
        for m in ms:
            valid_m_st[sid, m - 1] = True
    llu_cm = np.full((V, max_m), -1.0e12, dtype=np.float64)
    lpd_cm = np.full((V, max_m), -1.0e12, dtype=np.float64)
    plt_cm = np.zeros((V, max_m), dtype=np.float64)
    for m in range(1, max_m + 1):
        valid = valid_m_st[st_id_v, m - 1]
        if valid.any():
            llu, lpd, plt, _ = _log_binom_and_trunc(
                alt_f[valid], dp_f[valid], np.clip(unit_f[valid] * m, 1.0e-6, 0.999), k_min_trunc, conc,
            )
            llu_cm[valid, m - 1] = llu
            lpd_cm[valid, m - 1] = lpd
            plt_cm[valid, m - 1] = plt

    phi_grid = np.linspace(0.08, 0.88, 25, dtype=np.float64)
    llu_sg = np.empty((V, phi_grid.size), dtype=np.float64)
    lpd_sg = np.empty((V, phi_grid.size), dtype=np.float64)
    for gi, g in enumerate(phi_grid):
        llu, lpd, _, _ = _log_binom_and_trunc(alt_f, dp_f, np.clip(unit_f * float(g), 1.0e-6, 0.999), k_min_trunc, conc)
        llu_sg[:, gi] = llu
        lpd_sg[:, gi] = lpd

    def fit_k(sub_inits: list[float]) -> dict[str, Any]:
        ccfs = [1.0] + list(sub_inits)
        K = len(ccfs)
        pi_k = np.full(K, 1.0 / K, dtype=np.float64)
        gamma = np.where(valid_m_st, 1.0, 0.0)
        gamma /= np.maximum(gamma.sum(axis=1, keepdims=True), 1.0)
        prev_ll = -1.0e300
        best_ll = -1.0e300
        best_snap: tuple[list[float], np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None
        conv = False
        em_it = 0
        zeros_v = np.zeros(V, dtype=np.float64)
        for em_it in range(1, max_iter + 1):
            g_v = gamma[st_id_v]
            lg_v = np.where(g_v > 1.0e-12, np.log(np.maximum(g_v, 1.0e-12)), -1.0e12)
            lc_mat = llu_cm + lg_v
            lpd_cmat = lpd_cm + lg_v
            ll_c = _logsumexp(lc_mat, axis=1)
            lpd_c = _logsumexp(lpd_cmat, axis=1)

            ll_k = np.empty((V, K), dtype=np.float64)
            lpd_k = np.empty((V, K), dtype=np.float64)
            plt_k = np.zeros((V, K), dtype=np.float64)
            ek_k = np.zeros((V, K), dtype=np.float64)
            lp0 = math.log(max(pi_k[0], 1.0e-9))
            ll_k[:, 0] = ll_c + lp0
            lpd_k[:, 0] = lpd_c + lp0
            for k in range(1, K):
                llu_s, lpd_s, plt_s, ek_s = _log_binom_and_trunc(
                    alt_f, dp_f, np.clip(unit_f * ccfs[k], 1.0e-6, 0.999), k_min_trunc, conc,
                )
                lpk = math.log(max(pi_k[k], 1.0e-9))
                ll_k[:, k] = llu_s + lpk
                lpd_k[:, k] = lpd_s + lpk
                plt_k[:, k] = plt_s
                ek_k[:, k] = ek_s

            log_num = _logsumexp(ll_k, axis=1)
            log_den = _logsumexp(lpd_k, axis=1) if k_min_trunc >= 2 else zeros_v
            ll_tot = float(np.sum(log_num - log_den))
            resp = np.exp(np.clip(ll_k - log_num[:, None], -700.0, 0.0))
            if ll_tot >= best_ll:
                best_ll = ll_tot
                best_snap = (list(ccfs), pi_k.copy(), resp.copy(), lc_mat.copy(), ll_c.copy(), log_num.copy(), log_den.copy())
            if abs(ll_tot - prev_ll) < 1.0e-4:
                conv = True
                break
            prev_ll = ll_tot

            pi_old = pi_k.copy()
            if k_min_trunc >= 2:
                inv_pdet = np.exp(np.clip(-log_den, 0.0, 12.0))
                r_miss_cm = pi_old[0] * g_v * plt_cm * inv_pdet[:, None]
                r_tot = resp.copy()
                r_tot[:, 0] += r_miss_cm.sum(axis=1)
                for k in range(1, K):
                    r_tot[:, k] += pi_old[k] * plt_k[:, k] * inv_pdet
            else:
                inv_pdet = zeros_v
                r_miss_cm = None
                r_tot = resp
            pi_new = np.clip(r_tot.sum(axis=0), 1.0e-6, None)
            pi_k = pi_new / pi_new.sum()

            rc_m = resp[:, 0:1] * np.exp(np.clip(lc_mat - ll_c[:, None], -700.0, 0.0))
            if r_miss_cm is not None:
                rc_m = rc_m + r_miss_cm
            st_rc = np.zeros((n_st, max_m), dtype=np.float64)
            np.add.at(st_rc, st_id_v, rc_m)
            st_rc_p = np.where(valid_m_st, st_rc + 0.5, 0.0)
            gamma = st_rc_p / np.maximum(st_rc_p.sum(axis=1, keepdims=True), 1.0e-12)

            for k in range(1, K):
                rk = resp[:, k]
                num = float(np.sum(rk * alt_f + (pi_old[k] * ek_k[:, k] * inv_pdet if k_min_trunc >= 2 else 0.0)))
                den = float(np.sum(r_tot[:, k] * dp_f * unit_f))
                if den > 1.0e-6:
                    ccfs[k] = float(np.clip(num / den, 0.04, 0.95))

        assert best_snap is not None
        ccfs, pi_k, resp, lc_mat, ll_c, log_num, log_den = best_snap
        rc_obs = resp[:, 0:1] * np.exp(np.clip(lc_mat - ll_c[:, None], -700.0, 0.0))
        st_obs = np.zeros((n_st, max_m), dtype=np.float64)
        np.add.at(st_obs, st_id_v, rc_obs)
        # Exact Dirichlet(1)-marginalized Occam penalty per populated state
        occam_mult = 0.0
        n_mp = 0
        for sid, ms in enumerate(st_mults):
            if len(ms) <= 1:
                continue
            n_s = float(st_obs[sid].sum())
            if n_s < 1.0:
                continue
            n_mp += len(ms) - 1
            rs = np.array([st_obs[sid, m - 1] for m in ms], dtype=np.float64)
            gs = np.maximum(rs / n_s, 1.0e-12)
            log_dm = float(gammaln(float(len(ms))) - gammaln(n_s + float(len(ms))) + np.sum(gammaln(rs + 1.0)))
            log_mle = float(np.sum(rs * np.log(gs)))
            occam_mult += max(0.0, log_mle - log_dm)
        bic = -2.0 * best_ll + 2 * (K - 1) * math.log(max(V, 2)) + 2.0 * occam_mult
        best_k = np.argmax(resp, axis=1)
        snv_ccf = np.array([ccfs[int(k)] for k in best_k], dtype=np.float64)
        snv_mult = np.where(best_k == 0, np.argmax(lc_mat, axis=1) + 1, 1).astype(np.int32)
        return {
            "n_clones": K, "clone_ccfs": [float(c) for c in ccfs],
            "clone_weights": [float(w) for w in pi_k],
            "snv_ccf": snv_ccf, "snv_mult": snv_mult,
            "bic": float(bic), "ll": float(best_ll), "n_mult_params": int(n_mp),
            "converged": conv, "n_iter": int(em_it),
            "_log_num": log_num, "_log_den": log_den,
        }

    # Exact vertex-direction-method (VDM) forward addition + symmetric subclone split up to K = 5
    best = fit_k([])
    cur = best
    while cur["n_clones"] < 5:
        term1 = np.exp(np.clip(llu_sg - cur["_log_num"][:, None], -50.0, 50.0))
        term2 = np.exp(np.clip(lpd_sg - cur["_log_den"][:, None], -50.0, 50.0)) if k_min_trunc >= 2 else 1.0
        d_phi = np.mean(term1 - term2, axis=0)
        bi = int(np.argmax(d_phi))
        if float(d_phi[bi]) <= 0.015:
            break
        cands = [cur["clone_ccfs"][1:] + [float(phi_grid[bi])]]
        if cur["n_clones"] >= 2:
            si = int(np.argmax(cur["clone_weights"][1:]))
            sc = cur["clone_ccfs"][1 + si]
            other = [c for j, c in enumerate(cur["clone_ccfs"][1:]) if j != si]
            cands.append(other + [max(0.08, sc - 0.15), min(0.88, sc + 0.15)])
        best_next = min((fit_k(init) for init in cands), key=lambda x: x["bic"])
        if best_next["bic"] < cur["bic"]:
            cur = best_next
            best = best_next
        else:
            break

    order = np.argsort(-np.asarray(best["clone_ccfs"]), kind="mergesort")
    best["clone_ccfs"] = [round(best["clone_ccfs"][int(i)], 4) for i in order]
    best["clone_weights"] = [round(best["clone_weights"][int(i)], 4) for i in order]
    best.pop("_log_num", None)
    best.pop("_log_den", None)
    return best

def _null_snv_bic(
    snv_seg: np.ndarray, snv_dp: np.ndarray, snv_alt: np.ndarray,
    n_segs: int, conc: float, ref_rho: float,
) -> float:
    """Diploid all-(1,1) SNV mixture BIC profiled over free clonal purity rho0 and subclones."""
    if snv_dp.size == 0:
        return 0.0
    ones = np.ones(n_segs, dtype=np.int32)
    vaf = snv_alt.astype(np.float64) / np.maximum(snv_dp.astype(np.float64), 1.0)
    qs = np.quantile(vaf, (0.5, 0.75, 0.85, 0.92, 0.97)) * 2.0
    # Restrict candidate rho0 to the solver's valid clonal purity interval [0.015, 0.99]
    grid = np.unique(np.round(np.clip(
        np.concatenate((np.geomspace(0.02, 0.96, 14), qs, np.array([ref_rho], dtype=np.float64))),
        0.015, 0.99,
    ), 4))
    best_bic = 1.0e300
    best_r0 = float(grid[0])
    for r0 in grid:
        fit = _fit_snv_clones_bic(snv_seg, snv_dp, snv_alt, ones, ones, float(r0), conc=conc, max_iter=100)
        if fit["bic"] < best_bic:
            best_bic = float(fit["bic"])
            best_r0 = float(r0)
    for dr in (-0.015, -0.008, -0.004, 0.004, 0.008, 0.015):
        r0 = float(min(0.99, max(0.015, best_r0 + dr)))
        fit = _fit_snv_clones_bic(snv_seg, snv_dp, snv_alt, ones, ones, r0, conc=conc, max_iter=150)
        if fit["bic"] < best_bic:
            best_bic = float(fit["bic"])
    return best_bic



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
    """Adaptive joint LRR + folded-BAF PELT breakpoint segmentation on ordered bins."""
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

    # Step-change-invariant diff-MAD noise scale with AR(1) Bartlett variance inflation
    if lrr_d1:
        d1 = np.concatenate(lrr_d1)
        s1_l = 1.4826 * float(np.median(np.abs(d1))) / math.sqrt(2.0)
        r1_l = 0.0
        if lrr_d2:
            d2 = np.concatenate(lrr_d2)
            if d2.size >= 10 and s1_l > 1.0e-6:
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


def _diploid_result(
    n_segs: int, n_snv_out: int, sw_err: float, warnings: list[str],
    n_iter: int = 0, dll_null: float | None = None, bic_thresh: float | None = None,
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0, "delta_lrr": 0.0,
        "n_major": np.ones(n_segs, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "n_minor": np.ones(n_segs, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "total_cn": np.full(n_segs, 2, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "seg_ccf": np.zeros(n_segs, dtype=np.float64),
        "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
        "snv_ccf": np.zeros(n_snv_out, dtype=np.float64),
        "snv_mult": np.ones(n_snv_out, dtype=np.int32),
        "switch_error_rate": round(float(sw_err), 6),
        "diagnostics": {
            "converged": True, "n_iter": int(n_iter), "max_iter": 2000,
            "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": warnings,
        },
    }
    if dll_null is not None:
        out["dll_null"] = round(float(dll_null), 2)
    if bic_thresh is not None:
        out["bic_thresh"] = round(float(bic_thresh), 2)
    return out


def _infer_cnv_ploidy_impl(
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
    seg_lrr_se: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Internal hierarchical marginalized joint CNV/ploidy/WGD/CCF solver."""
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
    n_snv_in = 0 if snv_seg is None else int(np.asarray(snv_seg).size)
    warnings: list[str] = []
    if n_segs == 0:
        return _diploid_result(0, n_snv_in, 0.0, ["empty_segments"])

    if seg_lrr_se is not None:
        se_all = np.asarray(seg_lrr_se, dtype=np.float64)
        if se_all.shape != (n_segs,) or not np.all(np.isfinite(se_all)):
            raise ValueError("seg_lrr_se must be finite and match seg_lrr length")
        se_all = np.maximum(se_all, 0.0)
    else:
        se_all = np.zeros(n_segs, dtype=np.float64)

    if np.any(w_raw < 0.0):
        raise ValueError("Negative value in seg_weights")
    if not (w_raw > 0.0).any():
        raise ValueError("seg_weights must contain at least one positive weight")
    ok_seg = w_raw > 0.0
    n_valid = int(np.sum(ok_seg))
    if n_valid < 2:
        return _diploid_result(n_segs, n_snv_in, 0.0, warnings)
    sseg = np.asarray(snp_seg, dtype=np.int64)
    sdp = np.asarray(snp_dp_t, dtype=np.int32)
    salt = np.asarray(snp_alt_t, dtype=np.int32)
    is_phased = snp_ps is not None and snp_phase is not None and sseg.size > 0
    sps = np.asarray(snp_ps, dtype=np.int64) if is_phased else None
    sph = np.asarray(snp_phase, dtype=np.int8) if is_phased else None

    valid_snp = (sseg >= 0) & (sseg < n_segs) & (sdp > 0)
    sseg, sdp, salt = sseg[valid_snp], sdp[valid_snp], salt[valid_snp]
    if is_phased and sps is not None and sph is not None:
        sps, sph = sps[valid_snp], sph[valid_snp]
        if sseg.size > 1 and not np.all(sseg[:-1] <= sseg[1:]):
            ord_s = np.argsort(sseg, kind="mergesort")
            sseg, sdp, salt = sseg[ord_s], sdp[ord_s], salt[ord_s]
            sps, sph = sps[ord_s], sph[ord_s]
    elif sseg.size > 1:
        ord_s = np.lexsort((salt, sdp, sseg))
        sseg, sdp, salt = sseg[ord_s], sdp[ord_s], salt[ord_s]
    counts = np.bincount(sseg, minlength=n_segs)
    seg_offsets = np.zeros(n_segs + 1, dtype=np.int64)
    np.cumsum(counts, out=seg_offsets[1:])

    nt = max(1, int(threads))
    conc, conc_null = _estimate_baf_conc_pair(salt, sdp, seg_offsets, threads=nt)
    sw_err = _estimate_switch_error(salt, sdp, sps, sph, seg_offsets, conc) if (is_phased and sps is not None and sph is not None) else 0.02

    p_grid = _BAF_P_GRID
    if _core is not None:
        baf_table = _core.precompute_baf_table(salt, sdp, sps, sph, seg_offsets, p_grid, sw_err, conc, nt)
    else:
        baf_table = np.zeros((n_segs, p_grid.size), dtype=np.float64)
        for s in range(n_segs):
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            ps_s = sps[lo:hi] if (is_phased and sps is not None) else np.zeros(hi - lo, dtype=np.int64)
            ph_s = sph[lo:hi] if (is_phased and sph is not None) else np.zeros(hi - lo, dtype=np.int8)
            for g, pm in enumerate(p_grid):
                baf_table[s, g] = _twin.phased_baf_loglik(salt[lo:hi], sdp[lo:hi], ps_s, ph_s, float(pm), sw_err, conc)

    # Order valid segments deterministically by content key for exact zero-drift shuffle invariance
    ok_idx = np.flatnonzero(ok_seg)
    v_order = [
        (
            float(lrr[s]),
            float(w_raw[s]),
            float(se_all[s]),
            int(counts[s]),
            float(baf_table[s, 0]) if p_grid.size > 0 else 0.0,
            float(baf_table[s, -1]) if p_grid.size > 0 else 0.0,
            hashlib.blake2b(np.ascontiguousarray(baf_table[s]).tobytes(), digest_size=16).digest(),
            int(s),
        )
        for s in ok_idx.tolist()
    ]
    v_order.sort()
    v_ord = np.array([x[-1] for x in v_order], dtype=np.int64)
    seg_rank = np.full(n_segs, -1, dtype=np.int64)
    seg_rank[v_ord] = np.arange(n_valid, dtype=np.int64)

    lv = lrr[v_ord]
    wv = w_raw[v_ord]
    w_sum = max(float(np.sum(wv)), 1.0e-6)
    sev = se_all[v_ord]
    btv = baf_table[v_ord]
    ll_bo_raw = _logsumexp(btv, axis=1) - math.log(float(p_grid.size))

    baf_convs = {sp: _convolve_baf_table(btv, p_grid, sp) for sp in _SIGMA_P_GRID}
    # Model-level nested diploid null H0 profiled symmetrically over sigma_seg >= 0,
    # sigma_p in _SIGMA_P_GRID, and delta_lrr ~ N(0, _SIGMA_DELTA_LRR^2) at shared conc.
    del conc_null
    null_ll = max(_eval_diploid_null(lv, sev, baf_convs[sp][:, 0], ll_bo_raw) for sp in _SIGMA_P_GRID)
    sa, sb = _allowed_states(_MAX_TOTAL_CN)
    priors = _StatePriorTable(sa, sb)

    rho_grid = np.concatenate([np.linspace(0.02, 0.20, 19), np.linspace(0.22, 0.98, 39)])
    psi_grid = np.linspace(1.35, 4.80, 36)
    scores, best_dc = _coarse_marginal_grid(lv, sev, baf_convs, p_grid, priors, rho_grid, psi_grid, ll_bo_raw, weights=wv)
    modes = _extract_candidate_modes(scores, rho_grid, psi_grid)

    has_snv_in = snv_seg is not None and snv_dp_t is not None and snv_alt_t is not None and len(snv_seg) > 0
    if has_snv_in:
        vseg_all = np.asarray(snv_seg, dtype=np.int64)
        vdp_all = np.asarray(snv_dp_t, dtype=np.int32)
        valt_all = np.asarray(snv_alt_t, dtype=np.int32)
        vok = (vseg_all >= 0) & (vseg_all < n_segs) & (vdp_all > 0)
        vok &= w_raw[np.clip(vseg_all, 0, n_segs - 1)] > 0.0
        if int(vok.sum()) >= 30:
            km_q = int(np.percentile(valt_all[vok], 1.0))
            if km_q >= 2:
                vok &= valt_all >= km_q
        vseg_fit = vseg_all[vok]
        vdp_fit = vdp_all[vok]
        valt_fit = valt_all[vok]
        n_snv_out = int(vseg_all.size)
        has_snv = vseg_fit.size > 0
        if has_snv:
            v_ord_idx = np.lexsort((valt_fit, vdp_fit, seg_rank[vseg_fit]))
            v_inv = np.empty(v_ord_idx.size, dtype=np.int64)
            v_inv[v_ord_idx] = np.arange(v_ord_idx.size, dtype=np.int64)
            vs_s = seg_rank[vseg_fit[v_ord_idx]]
            vd_s = vdp_fit[v_ord_idx]
            va_s = valt_fit[v_ord_idx]
        else:
            v_inv = np.zeros(0, dtype=np.int64)
            vs_s = np.zeros(0, dtype=np.int64)
            vd_s = np.zeros(0, dtype=np.int32)
            va_s = np.zeros(0, dtype=np.int32)
    else:
        vok = np.zeros(0, dtype=bool)
        v_inv = np.zeros(0, dtype=np.int64)
        vs_s = np.zeros(0, dtype=np.int64)
        vd_s = np.zeros(0, dtype=np.int32)
        va_s = np.zeros(0, dtype=np.int32)
        n_snv_out = 0
        has_snv = False

    sd_lrr = float(_SIGMA_DELTA_LRR)
    cn_modes: list[dict[str, Any]] = []
    for r0, p0 in modes:
        r, p = r0, p0
        ir = int(np.argmin(np.abs(rho_grid - r0)))
        ip = int(np.argmin(np.abs(psi_grid - p0)))
        dl = float(best_dc[ir, ip])
        lv_d = lv - dl
        best_sp_init = max(
            (_SIGMA_P_GRID[0], _SIGMA_P_GRID[3], _SIGMA_P_GRID[5]),
            key=lambda sp_c: _eval_marginal_cn(lv_d, sev, baf_convs[sp_c], p_grid, priors, r, p, 0.02, ll_bo_raw)[0],
        )
        sp = best_sp_init
        ss = _best_sigma_seg(lv_d, sev, baf_convs[sp], p_grid, priors, r, p, _SIGMA_SEG_GRID, ll_bo_raw)
        if sd_lrr > 0.0:
            dl = _best_delta_lrr(lv, sev, baf_convs[sp], p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=True)
            lv_d = lv - dl
        for _ in range(8):
            sp = max(
                _SIGMA_P_GRID,
                key=lambda sp_c: _eval_marginal_cn(lv_d, sev, baf_convs[sp_c], p_grid, priors, r, p, ss, ll_bo_raw)[0],
            )
            bc = baf_convs[sp]
            ss = _best_sigma_seg(lv_d, sev, bc, p_grid, priors, r, p, _SIGMA_SEG_GRID, ll_bo_raw)
            if sd_lrr > 0.0:
                dl = _best_delta_lrr(lv, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=False)
                lv_d = lv - dl
            r_prev, p_prev = r, p
            lo_r, hi_r = max(0.01, r - 0.05), min(0.995, r + 0.05)
            opt = minimize_scalar(
                lambda rc: -_eval_marginal_cn(lv_d, sev, bc, p_grid, priors, float(rc), p, ss, ll_bo_raw)[0],
                bounds=(lo_r, hi_r), method="bounded", options={"xatol": 2.0e-4, "maxiter": 20},
            )
            r = float(opt.x)
            _, comp, _ = _eval_marginal_cn(lv_d, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw)
            post = np.exp(np.clip(comp - _logsumexp(comp, axis=1, keepdims=True), -700.0, 0.0))
            p_new = float(np.clip(np.sum(wv * (post @ priors.ct)) / w_sum, 1.0, 6.0))
            if abs(p_new - p_prev) < 1.0e-4 and abs(r - r_prev) < 1.0e-3:
                p = p_new
                break
            p = 0.5 * p + 0.5 * p_new

        bc = baf_convs[sp]
        if sd_lrr > 0.0:
            dl = _best_delta_lrr(lv, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=False)
            lv_d = lv - dl
        ll_cn, comp, best_lp = _eval_marginal_cn(lv_d, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw)
        if sd_lrr > 0.0:
            ll_cn -= 0.5 * (dl / sd_lrr) ** 2
        bk = np.argmax(comp, axis=1)
        nm_v, nn_v = sa[bk].astype(np.int32), sb[bk].astype(np.int32)
        psi_hat = float(np.sum(wv * (nm_v + nn_v)) / w_sum)
        is_wgd = float(np.sum(wv[nm_v >= 2]) / w_sum) >= 0.50
        if any(abs(r - x["rho"]) < 0.015 and abs(psi_hat - x["psi"]) < 0.05 and is_wgd == x["is_wgd"] for x in cn_modes):
            continue
        cn_modes.append({
            "rho": r, "psi": psi_hat, "psi_marg": p, "ss": ss, "sp": sp, "dl": dl,
            "ll_cn": ll_cn, "is_wgd": is_wgd, "nm_v": nm_v, "nn_v": nn_v, "lp": best_lp,
        })

    if not cn_modes:
        return _diploid_result(n_segs, n_snv_out, sw_err, warnings)

    cn_modes.sort(key=lambda x: (-x["ll_cn"], x["psi"], x["rho"]))
    # Score every deduplicated CN mode jointly with SNVs so low-purity modes are not truncated
    # behind near-zero-purity CN-only modes before SNV multiplicity evidence is evaluated.
    cand_modes = list(cn_modes)

    snv_conc = conc
    refined: list[dict[str, Any]] = []
    for x in cand_modes:
        snv_fit = None
        if has_snv:
            snv_fit = _fit_snv_clones_bic(vs_s, vd_s, va_s, x["nm_v"], x["nn_v"], x["rho"], conc=snv_conc, max_iter=200)
        joint = x["ll_cn"] + (-0.5 * snv_fit["bic"] if snv_fit is not None else 0.0)
        entry = dict(x)
        entry["snv_fit"] = snv_fit
        entry["joint"] = joint
        refined.append(entry)

    refined.sort(key=lambda x: (-x["joint"], x["psi"], x["rho"]))
    best = refined[0]

    # Exact canonical BIC test against the strictly nested diploid null H0.
    # When somatic SNVs are present, form the equal-weight Bayesian model average over
    # CN-only (H1_cn x H0_snv) and CN-coupled SNV multiplicity (H1_cn x H1_snv) against H0_cn x H0_snv.
    max_ll_cn = max(x["ll_cn"] for x in cn_modes)
    dll_cn = max_ll_cn - null_ll
    if has_snv and best["snv_fit"] is not None:
        null_snv = _null_snv_bic(vs_s, vd_s, va_s, n_valid, snv_conc, float(best["rho"]))
        dll_joint = (float(best["ll_cn"]) - 0.5 * float(best["snv_fit"]["bic"])) - (null_ll - 0.5 * null_snv)
        dll_null = float(np.logaddexp(dll_cn, dll_joint)) - math.log(2.0)
    else:
        dll_null = dll_cn
    bic_thresh = 0.5 * _NULL_BIC_PARAMS * math.log(max(n_valid, 20))
    if dll_null <= bic_thresh:
        return _diploid_result(n_segs, n_snv_out, sw_err, warnings, n_iter=len(refined), dll_null=dll_null, bic_thresh=bic_thresh)

    # Re-run winning mode's SNV EM up to 2000 iterations if it did not converge in the 200-iter ranking pass
    sf = best["snv_fit"]
    rho = float(best["rho"])
    psi = float(best["psi"])
    dl_best = float(best["dl"])
    # Final per-segment MAP state assignment across ALL segments (including w == 0)
    bc_all = _convolve_baf_table(baf_table, p_grid, best["sp"])
    sig_all = np.sqrt(se_all * se_all + best["ss"] ** 2 + _SIGMA_LRR_FLOOR ** 2)
    dg = max(rho * best["psi_marg"] + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu_all = np.log2(ds / dg) + dl_best
    pm_all = np.clip((rho * sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    d_all = lrr[:, None] - mu_all[None, :]
    ll_l_all = _STUDENT_T_C - np.log(sig_all[:, None]) - 0.5 * (_LRR_T_DF + 1.0) * np.log1p((d_all * d_all) / (_LRR_T_DF * sig_all[:, None] ** 2))
    ll_b_all = _interp_baf_rows(bc_all, p_grid, pm_all)
    bk_all = np.argmax(best["lp"][None, :] + ll_l_all + ll_b_all, axis=1)
    nm_out = sa[bk_all].astype(np.int32, copy=True)
    nn_out = sb[bk_all].astype(np.int32, copy=True)
    if sf is not None and not sf["converged"]:
        sf = _fit_snv_clones_bic(vs_s, vd_s, va_s, nm_out[v_ord], nn_out[v_ord], rho, conc=snv_conc, max_iter=2000)

    dip_modes = [x["joint"] for x in refined if not x["is_wgd"]]
    wgd_modes = [x["joint"] for x in refined if x["is_wgd"]]
    if dip_modes and wgd_modes:
        diff_w = float(np.clip(max(wgd_modes) - max(dip_modes), -40.0, 40.0))
        wgd_post = 1.0 / (1.0 + math.exp(-diff_w))
    else:
        wgd_post = 1.0 if best["is_wgd"] else 0.0

    dna_frac = (rho * psi) / max(rho * psi + 2.0 * (1.0 - rho), 1.0e-6)
    snv_ccf_out = np.zeros(n_snv_out, dtype=np.float64)
    snv_mult_out = np.ones(n_snv_out, dtype=np.int32)
    if sf is None:
        sf = {
            "n_clones": 1, "clone_ccfs": [1.0], "clone_weights": [1.0],
            "snv_ccf": snv_ccf_out, "snv_mult": snv_mult_out, "converged": True, "n_iter": 0,
        }
    else:
        if n_snv_out > 0 and has_snv:
            snv_ccf_out[vok] = sf["snv_ccf"][v_inv]
            snv_mult_out[vok] = sf["snv_mult"][v_inv]
        sf = dict(sf)
        sf["snv_ccf"] = snv_ccf_out
        sf["snv_mult"] = snv_mult_out

    return {
        "purity": round(rho, 6),
        "dna_fraction": round(float(dna_frac), 6),
        "ploidy": round(psi, 6),
        "is_wgd": bool(best["is_wgd"]),
        "wgd_posterior": round(float(wgd_post), 6),
        "delta_lrr": round(dl_best, 6),
        "n_major": nm_out,
        "n_minor": nn_out,
        "total_cn": nm_out + nn_out,
        "seg_ccf": np.where((nm_out != 1) | (nn_out != 1), 1.0, 0.0),
        "n_clones": int(sf["n_clones"]),
        "clone_ccfs": sf["clone_ccfs"],
        "clone_weights": sf["clone_weights"],
        "snv_ccf": sf["snv_ccf"],
        "snv_mult": sf["snv_mult"],
        "switch_error_rate": round(float(sw_err), 6),
        "dll_null": round(float(dll_null), 2),
        "bic_thresh": round(float(bic_thresh), 2),
        "diagnostics": {
            "converged": bool(sf["converged"]),
            "n_iter": int(sf.get("n_iter", len(refined))),
            "max_iter": 2000,
            "cap_hit": bool(not sf["converged"]),
            "nan_count": 0,
            "inf_count": 0,
            "warnings": warnings,
        },
    }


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
    """Joint hierarchical marginalized allele-specific CNV, purity, ploidy, WGD, and CCF inference."""
    return _infer_cnv_ploidy_impl(
        seg_lrr, seg_weights, snp_seg, snp_dp_t, snp_alt_t,
        snp_ps=snp_ps, snp_phase=snp_phase,
        snv_seg=snv_seg, snv_dp_t=snv_dp_t, snv_alt_t=snv_alt_t,
        seg_lrr_se=None, threads=threads,
    )
