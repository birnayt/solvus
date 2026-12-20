"""Regression tests ensuring H0 and H1 share the exact same segment-noise grid."""
from __future__ import annotations

import numpy as np
import pytest

import solvus
from solvus import ploidy as ploidy_mod

pytestmark = pytest.mark.filterwarnings("error")


class _NormalizedStatePriorTable(ploidy_mod._StatePriorTable):
    """Test helper normalizing {0x, 2x} state log-priors to sum to 1 for exact nesting checks."""

    def log_prior_0x(self, psi: float) -> np.ndarray:
        lp = super().log_prior_0x(psi)
        return lp - float(ploidy_mod._logsumexp(lp))

    def log_prior_2x(self, psi: float) -> np.ndarray:
        lp = super().log_prior_2x(psi)
        return lp - float(ploidy_mod._logsumexp(lp))


def _make_cnv_fixture(seed: int = 123, n_segs: int = 40, snps_per_seg: int = 120):
    rng = np.random.default_rng(seed)
    states = [(1, 1), (2, 1), (1, 0), (2, 0), (2, 2)]
    rho = 0.40
    na = np.array([states[i % len(states)][0] for i in range(n_segs)], dtype=np.float64)
    nb = np.array([states[i % len(states)][1] for i in range(n_segs)], dtype=np.float64)
    ct = na + nb
    psi = float(np.mean(ct))
    ds = rho * ct + 2.0 * (1.0 - rho)
    dg = rho * psi + 2.0 * (1.0 - rho)
    lrr = np.log2(ds / dg) + rng.normal(0.0, 0.015, n_segs)
    w = np.ones(n_segs, dtype=np.float64)
    ss = np.repeat(np.arange(n_segs, dtype=np.int32), snps_per_seg)
    dp = rng.poisson(40, ss.size).astype(np.int32)
    pm = (rho * na + (1.0 - rho)) / ds
    alt = rng.binomial(dp, np.where(rng.random(ss.size) < 0.5, pm[ss], 1.0 - pm[ss])).astype(np.int32)
    return lrr, w, ss, dp, alt


def _capture_h1_grids(monkeypatch: pytest.MonkeyPatch, lrr, w, ss, dp, alt) -> list[np.ndarray]:
    captured: list[np.ndarray] = []
    orig_best = ploidy_mod._best_sigma_seg

    def _spy(*args, **kwargs):
        captured.append(np.array(args[7], dtype=np.float64, copy=True))
        return orig_best(*args, **kwargs)

    with monkeypatch.context() as mp:
        mp.setattr(ploidy_mod, "_best_sigma_seg", _spy)
        solvus.infer_cnv_ploidy(lrr, w, ss, dp, alt, threads=1)
    assert captured, "Expected H1 refinement to invoke _best_sigma_seg"
    return captured


def test_h0_and_h1_use_identical_sigma_seg_grid(monkeypatch: pytest.MonkeyPatch):
    """H0 and H1 dynamically share the exact 37-point [0.0] + geomspace(0.002, 0.35, 36) grid."""
    expected = np.concatenate([[0.0], np.geomspace(0.002, 0.35, 36)])
    lrr, w, ss, dp, alt = _make_cnv_fixture()

    captured = _capture_h1_grids(monkeypatch, lrr, w, ss, dp, alt)
    for grid in captured:
        assert np.array_equal(grid, expected)
        assert np.array_equal(grid, ploidy_mod._SIGMA_SEG_GRID)

    # Confirm both H0 and H1 read the module-level _SIGMA_SEG_GRID dynamically rather than copying literals.
    sentinel_grid = np.array([0.0, 0.05, 0.35], dtype=np.float64)
    monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", sentinel_grid)
    captured_sentinel = _capture_h1_grids(monkeypatch, lrr, w, ss, dp, alt)
    for grid in captured_sentinel:
        assert np.array_equal(grid, sentinel_grid)

    se = np.full(8, 0.005, dtype=np.float64)
    lrr_hi = np.array([0.40, -0.40] * 4, dtype=np.float64)
    zeros = np.zeros(8, dtype=np.float64)
    h0_sentinel = ploidy_mod._eval_diploid_null(lrr_hi, se, zeros, zeros, sigma_delta=0.0)
    monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", np.array([0.0], dtype=np.float64))
    h0_zero = ploidy_mod._eval_diploid_null(lrr_hi, se, zeros, zeros, sigma_delta=0.0)
    monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", np.array([0.35], dtype=np.float64))
    h0_single = ploidy_mod._eval_diploid_null(lrr_hi, se, zeros, zeros, sigma_delta=0.0)
    assert h0_zero < h0_single - 1.0
    assert h0_sentinel == pytest.approx(h0_single, rel=0.0, abs=1.0e-12)


def test_diploid_null_nested_in_alternative_at_every_grid_point(monkeypatch: pytest.MonkeyPatch):
    """At rho=0, psi=2, every H0 sigma_seg grid point is present in H1 with exact equality under normalized priors."""
    expected = np.concatenate([[0.0], np.geomspace(0.002, 0.35, 36)])
    lrr_cnv, w, ss, dp, alt = _make_cnv_fixture()
    captured = _capture_h1_grids(monkeypatch, lrr_cnv, w, ss, dp, alt)
    h1_grid = captured[0]
    assert np.array_equal(h1_grid, expected)

    rng = np.random.default_rng(456)
    n_segs = 32
    lrr = rng.normal(0.0, 0.08, n_segs)
    lrr[0] = 0.85  # Exercise the shared outlier component as well.
    lrr[1] = -0.90
    se = rng.uniform(0.003, 0.02, n_segs)
    p_grid = ploidy_mod._BAF_P_GRID
    btv = rng.normal(-2.0, 0.3, (n_segs, p_grid.size))
    ll_bo = rng.normal(-1.5, 0.2, n_segs)
    sa, sb = ploidy_mod._allowed_states(ploidy_mod._MAX_TOTAL_CN)
    priors = ploidy_mod._StatePriorTable(sa, sb)
    norm_priors = _NormalizedStatePriorTable(sa, sb)
    lse0 = float(ploidy_mod._logsumexp(priors.log_prior_0x(2.0)))
    lse2 = float(ploidy_mod._logsumexp(priors.log_prior_2x(2.0)))
    sd = float(ploidy_mod._SIGMA_DELTA_LRR)

    orig_grid = np.array(ploidy_mod._SIGMA_SEG_GRID, dtype=np.float64, copy=True)
    for sp in ploidy_mod._SIGMA_P_GRID:
        bc = ploidy_mod._convolve_baf_table(btv, p_grid, sp)
        for dl in (0.0, 0.06, -0.05):
            pen = -0.5 * (dl / sd) ** 2
            lrr_d = lrr - dl
            for s in orig_grid:
                s_f = float(s)
                assert np.any(h1_grid == s_f), f"H0 grid point {s_f} missing from H1 grid"
                monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", np.array([s_f], dtype=np.float64))
                h0_s = ploidy_mod._eval_diploid_null(lrr_d, se, bc[:, 0], ll_bo, sigma_delta=0.0) + pen

                h1_norm = ploidy_mod._eval_marginal_cn(
                    lrr_d, se, bc, p_grid, norm_priors, 0.0, 2.0, s_f, ll_bo
                )[0] + pen
                assert h1_norm == pytest.approx(h0_s, rel=0.0, abs=1.0e-11)

                # With the unnormalized repository state prior (total mass < 1), H1 stays nested <= H0
                # and matches the exact closed-form emission + prior-mass shift at every grid point.
                h1_raw = ploidy_mod._eval_marginal_cn(
                    lrr_d, se, bc, p_grid, priors, 0.0, 2.0, s_f, ll_bo
                )[0] + pen
                assert h1_raw <= h0_s + 1.0e-12

                sig = np.sqrt(se * se + s_f * s_f + ploidy_mod._SIGMA_LRR_FLOOR ** 2)
                ll_in = (
                    ploidy_mod._STUDENT_T_C
                    - np.log(sig)
                    - 0.5 * (ploidy_mod._LRR_T_DF + 1.0) * np.log1p((lrr_d * lrr_d) / (ploidy_mod._LRR_T_DF * sig * sig))
                    + bc[:, 0]
                )
                sig_out = np.maximum(ploidy_mod._OUTLIER_SIGMA_FLOOR, 3.0 * sig)
                ll_out = (
                    ploidy_mod._OUTLIER_T_C
                    - np.log(sig_out)
                    - 0.5 * (ploidy_mod._OUTLIER_T_DF + 1.0)
                    * np.log1p((lrr_d * lrr_d) / (ploidy_mod._OUTLIER_T_DF * sig_out * sig_out))
                    + ll_bo
                )
                t0 = float(np.sum(np.logaddexp(ploidy_mod._LOG_INLIER + ll_in + lse0, ploidy_mod._LOG_OUTLIER + ll_out)))
                t2 = float(np.sum(np.logaddexp(ploidy_mod._LOG_INLIER + ll_in + lse2, ploidy_mod._LOG_OUTLIER + ll_out)))
                expected_raw = float(np.logaddexp(ploidy_mod._LOG_W0X + t0, ploidy_mod._LOG_W2X + t2)) + pen
                assert h1_raw == pytest.approx(expected_raw, rel=0.0, abs=1.0e-11)


def test_h1_reaches_upper_sigma_seg_grid_tail(monkeypatch: pytest.MonkeyPatch):
    """Above the old 0.30 H1 cap, _best_sigma_seg saturates at the shared 0.35 upper boundary matching H0."""
    lrr_cnv, w, ss, dp, alt = _make_cnv_fixture()
    h1_grid = _capture_h1_grids(monkeypatch, lrr_cnv, w, ss, dp, alt)[0]

    n_segs = 40
    lrr_hi = np.array([0.40, -0.40] * (n_segs // 2), dtype=np.float64)
    se = np.full(n_segs, 0.005, dtype=np.float64)
    p_grid = ploidy_mod._BAF_P_GRID
    btv = np.zeros((n_segs, p_grid.size), dtype=np.float64)
    ll_bo = np.zeros(n_segs, dtype=np.float64)
    sa, sb = ploidy_mod._allowed_states(ploidy_mod._MAX_TOTAL_CN)
    norm_priors = _NormalizedStatePriorTable(sa, sb)

    orig_grid = np.array(ploidy_mod._SIGMA_SEG_GRID, dtype=np.float64, copy=True)
    h0_scores = []
    for s in orig_grid:
        monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", np.array([float(s)], dtype=np.float64))
        h0_scores.append(ploidy_mod._eval_diploid_null(lrr_hi, se, btv[:, 0], ll_bo, sigma_delta=0.0))
    h0_best_s = float(orig_grid[int(np.argmax(h0_scores))])
    h1_best_s = ploidy_mod._best_sigma_seg(lrr_hi, se, btv, p_grid, norm_priors, 0.0, 2.0, h1_grid, ll_bo)

    assert h0_best_s == pytest.approx(0.35, rel=0.0, abs=1.0e-12)
    assert h1_best_s == pytest.approx(h0_best_s, rel=0.0, abs=1.0e-12)


def _uncollapsed_sigma_seg_profile_ref(lrr, se, baf_conv, p_grid, priors, rho, psi, sig_grid, ll_baf_out) -> np.ndarray:
    """Reference uncollapsed K-state log-space profile matching the original _best_sigma_seg."""
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = ploidy_mod._interp_baf_rows(baf_conv, p_grid, p_maj)
    lp0 = priors.log_prior_0x(psi)
    lp2 = priors.log_prior_2x(psi)
    d2 = (lrr[:, None] - mu[None, :]) ** 2
    sig = np.sqrt(se[None, :] ** 2 + sig_grid[:, None] ** 2 + ploidy_mod._SIGMA_LRR_FLOOR ** 2)
    log_sig = np.log(sig)
    inv_df_s2 = 1.0 / (ploidy_mod._LRR_T_DF * sig * sig)
    sig_out = np.maximum(ploidy_mod._OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    ll_out = (
        ploidy_mod._OUTLIER_T_C
        - np.log(sig_out)
        - 0.5 * (ploidy_mod._OUTLIER_T_DF + 1.0)
        * np.log1p((lrr[None, :] ** 2) / (ploidy_mod._OUTLIER_T_DF * sig_out * sig_out))
        + ll_baf_out[None, :]
    )
    half_df1 = 0.5 * (ploidy_mod._LRR_T_DF + 1.0)
    tot0 = np.zeros(sig_grid.size, dtype=np.float64)
    tot2 = np.zeros(sig_grid.size, dtype=np.float64)
    for s0 in range(0, lrr.size, 128):
        s1 = min(lrr.size, s0 + 128)
        ll_l = (
            ploidy_mod._STUDENT_T_C
            - log_sig[:, s0:s1, None]
            - half_df1 * np.log1p(d2[None, s0:s1, :] * inv_df_s2[:, s0:s1, None])
        )
        emit = ll_l + ll_b[None, s0:s1, :]
        in0 = ploidy_mod._logsumexp(emit + lp0[None, None, :], axis=2)
        in2 = ploidy_mod._logsumexp(emit + lp2[None, None, :], axis=2)
        lo_c = ploidy_mod._LOG_OUTLIER + ll_out[:, s0:s1]
        tot0 += np.sum(np.logaddexp(ploidy_mod._LOG_INLIER + in0, lo_c), axis=1)
        tot2 += np.sum(np.logaddexp(ploidy_mod._LOG_INLIER + in2, lo_c), axis=1)
    return np.logaddexp(ploidy_mod._LOG_W0X + tot0, ploidy_mod._LOG_W2X + tot2)


class _OddMassStatePriorTable(ploidy_mod._StatePriorTable):
    """Test helper placing nonzero 2x prior mass on odd states to verify the non-even fallback."""

    def log_prior_2x(self, psi: float) -> np.ndarray:
        return self.log_prior_0x(psi)


def _assert_profile_matches_ref(lrr, se, bc, p_grid, priors, rho, psi, sig_grid, ll_bo):
    got_tot = ploidy_mod._sigma_seg_profile(lrr, se, bc, p_grid, priors, rho, psi, sig_grid, ll_bo)
    ref_tot = _uncollapsed_sigma_seg_profile_ref(lrr, se, bc, p_grid, priors, rho, psi, sig_grid, ll_bo)
    np.testing.assert_allclose(got_tot, ref_tot, rtol=1.0e-12, atol=1.0e-9)
    if sig_grid.size >= 2 and np.all(np.isfinite(ref_tot)):
        top2 = np.partition(ref_tot, -2)[-2:]
        if float(top2[1] - top2[0]) > 1.0e-6:
            assert ploidy_mod._best_sigma_seg(lrr, se, bc, p_grid, priors, rho, psi, sig_grid, ll_bo) == (
                float(sig_grid[int(np.argmax(ref_tot))])
            )


def test_best_sigma_seg_exact_parity_and_edge_cases(monkeypatch: pytest.MonkeyPatch):
    """Collapsed algebraic _sigma_seg_profile matches the uncollapsed reference across regimes and fallbacks."""
    rng = np.random.default_rng(777)
    p_grid = ploidy_mod._BAF_P_GRID
    sig_grid = ploidy_mod._SIGMA_SEG_GRID
    assert not sig_grid.flags.writeable
    sa, sb = ploidy_mod._allowed_states(ploidy_mod._MAX_TOTAL_CN)
    priors = ploidy_mod._StatePriorTable(sa, sb)
    assert not priors.ct.flags.writeable
    assert not priors.is_even.flags.writeable
    norm_priors = _NormalizedStatePriorTable(sa, sb)
    odd_priors = _OddMassStatePriorTable(sa, sb)

    # Normal, chunk-boundary, nonzero SE, normalized priors, and custom odd-mass 2x priors.
    for n_segs in (0, 1, 63, 64, 65, 128, 129, 200):
        lrr = rng.normal(0.0, 0.08, n_segs) if n_segs else np.zeros(0, dtype=np.float64)
        se = rng.uniform(0.0, 0.02, n_segs) if n_segs else np.zeros(0, dtype=np.float64)
        bc = rng.normal(-15.0, 2.0, (n_segs, p_grid.size)) if n_segs else np.zeros((0, p_grid.size), dtype=np.float64)
        ll_bo = rng.normal(-18.0, 1.5, n_segs) if n_segs else np.zeros(0, dtype=np.float64)
        for pr, rho, psi in ((priors, 0.35, 2.8), (norm_priors, 0.0, 2.0), (odd_priors, 0.25, 2.4)):
            _assert_profile_matches_ref(lrr, se, bc, p_grid, pr, rho, psi, sig_grid, ll_bo)

    # Extreme LRR values exercising the per-(m, s) log-space underflow guard without warnings.
    lrr_ext = np.array([1.0e60, -1.0e60, 0.0, 0.05, -0.04, 1.0e140], dtype=np.float64)
    se_ext = np.array([0.0, 0.005, 0.0, 0.01, 0.002, 0.0], dtype=np.float64)
    bc_ext = rng.normal(-5.0, 1.0, (lrr_ext.size, p_grid.size))
    bc_ext[0, 0] = -1000.0
    ll_bo_ext = np.full(lrr_ext.size, -8.0, dtype=np.float64)
    _assert_profile_matches_ref(lrr_ext, se_ext, bc_ext, p_grid, priors, 0.2, 2.0, sig_grid, ll_bo_ext)

    # All--inf ct group must stay -inf (not -690.78 from _logsumexp on an all--inf subset).
    grp_mat = np.array([[-np.inf, -np.inf], [-1000.0, -np.inf]], dtype=np.float64)
    grp_out = ploidy_mod._group_logsumexp(grp_mat, np.array([0, 1], dtype=np.int64))
    assert np.isneginf(grp_out[0])
    assert grp_out[1] == pytest.approx(-1000.0, rel=0.0, abs=1.0e-12)
    orig_interp = ploidy_mod._interp_baf_rows
    with monkeypatch.context() as mp:
        def _interp_with_neginf(bt, pg, pq):
            out = orig_interp(bt, pg, pq)
            out = out.copy()
            out[0, :] = -1000.0
            out[0, priors.ct == 8.0] = -np.inf
            return out
        mp.setattr(ploidy_mod, "_interp_baf_rows", _interp_with_neginf)
        _assert_profile_matches_ref(lrr_ext[:2], se_ext[:2], bc_ext[:2], p_grid, priors, 0.2, 2.0, sig_grid, ll_bo_ext[:2])

    # Non-df=4 fallback when _LRR_T_DF is changed.
    lrr_df = rng.normal(0.0, 0.05, 80)
    se_df = rng.uniform(0.0, 0.01, 80)
    bc_df = rng.normal(-10.0, 1.5, (80, p_grid.size))
    ll_bo_df = np.full(80, -12.0, dtype=np.float64)
    monkeypatch.setattr(ploidy_mod, "_LRR_T_DF", 6.0)
    _assert_profile_matches_ref(lrr_df, se_df, bc_df, p_grid, priors, 0.3, 2.2, sig_grid, ll_bo_df)
