"""Regression tests for cell-integrated Half-Cauchy prior on diploid tau0 in sccnv."""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.special import logsumexp

from solvus import sccnv as sc


def _sim_cross_lineage_diploid(
    n_chr: int,
    gpc_list: int | list[int],
    base_lam: float,
    cross_sd_log2: float,
    seed: int,
    n_cells: int = 120,
    mults: list[float] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    gpc = [gpc_list] * n_chr if isinstance(gpc_list, int) else list(gpc_list)
    gchr = np.concatenate([[f"chr{i + 1}"] * gpc[i] for i in range(n_chr)])
    gpos = np.concatenate([np.arange(1, gpc[i] + 1) * 10000 for i in range(n_chr)])
    drift = np.exp(rng.normal(0.0, cross_sd_log2 * math.log(2.0), size=n_chr))
    cm = mults if mults is not None else [1.0] * n_chr
    m_vec = np.concatenate([[cm[i] * drift[i]] * gpc[i] for i in range(n_chr)])
    Xr = rng.poisson(base_lam, size=(n_cells, gchr.size)).astype(np.float64)
    Xq = rng.poisson(base_lam * m_vec, size=(n_cells, gchr.size)).astype(np.float64)
    return Xq, Xr, gchr, gpos


def test_sccnv_half_cauchy_no_false_calls_high_depth_drift_null() -> None:
    """High-depth diploid cross-lineage drift (sd=0.05 and 0.08 log2) must not trigger false CNA calls."""
    for sd, seeds in ((0.05, range(109000, 109010)), (0.08, range(109100, 109110))):
        for seed in seeds:
            Xq, Xr, gchr, gpos = _sim_cross_lineage_diploid(22, 40, 100.0, sd, seed)
            res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
            calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
            assert not calls, f"sd={sd} seed={seed} emitted false CNA calls: {calls} (p_any={res['diagnostics']['p_any_cna']})"
            assert int(np.sum(res["cell_aneuploid"])) == 0


def test_sccnv_half_cauchy_no_false_calls_small_c_and_unequal_gene_counts() -> None:
    """Small chromosome count (C=6) and unequal gene counts must stay clean under diploid drift."""
    for seed in range(783000, 783010):
        Xq, Xr, gchr, gpos = _sim_cross_lineage_diploid(6, 40, 100.0, 0.05, seed)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
        assert not calls, f"C=6 seed={seed} emitted false CNA calls: {calls}"
        assert int(np.sum(res["cell_aneuploid"])) == 0

    het_gpc = [10] * 6 + [40] * 10 + [120] * 6
    for seed in range(784000, 784010):
        Xq, Xr, gchr, gpos = _sim_cross_lineage_diploid(22, het_gpc, 100.0, 0.05, seed)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
        assert not calls, f"het seed={seed} emitted false CNA calls: {calls}"
        assert int(np.sum(res["cell_aneuploid"])) == 0


def test_sccnv_half_cauchy_detects_single_gain_under_drift() -> None:
    """Single-copy 1.5x gain on chr1 must be detected reliably with low background FPs under sd=0.05 drift."""
    mults = [1.5] + [1.0] * 21
    hits = 0
    bg_fps = 0
    for seed in range(785000, 785010):
        Xq, Xr, gchr, gpos = _sim_cross_lineage_diploid(22, 40, 100.0, 0.05, seed, mults=mults)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        cs = res["chrom_scores"]
        hits += cs["chr1"]["call"] == "gain"
        bg_fps += sum(1 for k, v in cs.items() if k != "chr1" and v["call"] != "diploid")
    assert hits >= 9, f"detected only {hits}/10 chr1 1.5x gains under sd=0.05 drift"
    # v0.5.1 Half-Normal emits 30 background FPs on these seeds; capped Half-Cauchy emits 4.
    assert bg_fps <= 6, f"emitted {bg_fps} background FPs across 10 single-gain runs under sd=0.05 drift"


@pytest.mark.parametrize("scale", [1e-6, 1e-4, 1e-3, 1e-2, 1.0])
def test_log_tau0_prior_exact_cdf_and_density_monotone_across_scales(scale: float) -> None:
    """Cell-integrated Half-Cauchy prior must normalize, match analytic CDF, and decrease in density."""
    upper = sc._TAU0_MAX_FRAC * sc._LOG2_SINGLE_GAIN
    t_grid = np.linspace(0.0, upper, sc._TAU0_GRID_N)
    edges = np.concatenate([[0.0], 0.5 * (t_grid[1:] + t_grid[:-1]), [upper]])
    widths = np.diff(edges)
    log_p = sc._log_tau0_prior(t_grid, scale)
    assert np.all(np.isfinite(log_p))
    assert abs(float(logsumexp(log_p))) < 1e-12
    # Exact truncated Half-Cauchy CDF mass per cell
    analytic = (np.arctan(edges[1:] / scale) - np.arctan(edges[:-1] / scale)) / np.arctan(upper / scale)
    assert np.allclose(np.exp(log_p), analytic, rtol=1e-12, atol=1e-14)
    # Average density on each cell must be non-increasing
    avg_density = np.exp(log_p) / widths
    assert np.all(np.diff(avg_density) <= 1e-15)


def _sim_12chr_dilution(
    rate: float,
    cross_sd_log2: float,
    seed: int,
    m1: float = 1.5,
    m2: float = 1.65,
    n_t: int = 200,
    n_n: int = 100,
    n_r: int = 120,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    gpc, n_chr = 40, 22
    G = gpc * n_chr
    gchr = np.repeat([f"chr{i + 1}" for i in range(n_chr)], gpc)
    gpos = np.tile(np.arange(1, gpc + 1) * 10000, n_chr)
    drift = np.exp(rng.normal(0.0, cross_sd_log2 * math.log(2.0), size=n_chr)) if cross_sd_log2 > 0.0 else np.ones(n_chr)
    Xr = rng.poisson(rate, size=(n_r, G)).astype(np.float64)
    mult = np.ones(n_chr)
    mult[:6] = m1
    mult[6:12] = m2
    Xt = rng.poisson(rate * np.repeat(mult * drift, gpc), size=(n_t, G)).astype(np.float64)
    Xn = rng.poisson(rate * np.repeat(drift, gpc), size=(n_n, G)).astype(np.float64)
    return np.vstack([Xt, Xn]), Xr, gchr, gpos


@pytest.mark.parametrize(
    ("rate", "cross_sd_log2", "seed_base", "min_gain_tp"),
    [
        # Identical TP counts on v0.5.1 Half-Normal and capped Half-Cauchy (96, 120, 88 / 120);
        # 2/10 (rate=0.4) and 3/10 (rate=10, sd=0.05) runs invert the diploid baseline on both.
        (0.4, 0.0, 40000, 84),
        (0.7, 0.0, 41000, 115),
        (10.0, 0.05, 42000, 75),
    ],
)
def test_sccnv_half_cauchy_preserves_same_direction_12gain_dilution(
    rate: float, cross_sd_log2: float, seed_base: int, min_gain_tp: int
) -> None:
    """Heavily altered same-direction 12-gain / 22-chr dilution fixtures must recover true gains."""
    lost = 0
    total_gain_tp = 0
    for offset in range(10):
        Xq, Xr, gchr, gpos = _sim_12chr_dilution(rate, cross_sd_log2, seed_base + offset)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        cs = res["chrom_scores"]
        if all(v["call"] == "diploid" for v in cs.values()):
            lost += 1
        total_gain_tp += sum(1 for i in range(1, 13) if cs[f"chr{i}"]["call"] == "gain")
    assert lost == 0, f"rate={rate} sd={cross_sd_log2} lost {lost}/10 same-direction 12-gain runs"
    assert total_gain_tp >= min_gain_tp, (
        f"rate={rate} sd={cross_sd_log2} recovered only {total_gain_tp}/120 true gains"
    )


@pytest.mark.parametrize(
    ("rate", "cross_sd_log2", "seed_base"),
    [
        (0.4, 0.0, 76000),
        (0.7, 0.0, 77000),
        (10.0, 0.05, 78000),
    ],
)
def test_sccnv_half_cauchy_preserves_balanced_6gain_6loss(
    rate: float, cross_sd_log2: float, seed_base: int
) -> None:
    """Balanced 6-gain / 6-loss 22-chr dilution fixtures must recover true gains and losses with low FPs."""
    total_bg_fp = 0
    for offset in range(5):
        Xq, Xr, gchr, gpos = _sim_12chr_dilution(rate, cross_sd_log2, seed_base + offset, m1=1.5, m2=0.5)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        cs = res["chrom_scores"]
        gain_tp = sum(1 for i in range(1, 7) if cs[f"chr{i}"]["call"] == "gain")
        loss_tp = sum(1 for i in range(7, 13) if cs[f"chr{i}"]["call"] == "loss")
        total_bg_fp += sum(1 for i in range(13, 23) if cs[f"chr{i}"]["call"] != "diploid")
        assert gain_tp == 6 and loss_tp == 6, (
            f"rate={rate} sd={cross_sd_log2} off={offset} recovered {gain_tp}/6 gains and {loss_tp}/6 losses"
        )
    max_bg_fp = 0 if cross_sd_log2 == 0.0 else 8
    assert total_bg_fp <= max_bg_fp, (
        f"rate={rate} sd={cross_sd_log2} emitted {total_bg_fp} diploid background FPs across 5 runs"
    )


def test_sccnv_half_cauchy_preserves_weaker_12gain_14x_rate04() -> None:
    """Weaker same-direction 12-gain (1.4x, rate=0.4) must retain the v0.5.1 level of gain recovery (pins _TAU0_MAX_FRAC < 0.25)."""
    lost = 0
    total_gain_tp = 0
    for offset in range(10):
        Xq, Xr, gchr, gpos = _sim_12chr_dilution(0.4, 0.0, 72000 + offset, m1=1.4, m2=1.4)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        cs = res["chrom_scores"]
        if all(v["call"] == "diploid" for v in cs.values()):
            lost += 1
        total_gain_tp += sum(1 for i in range(1, 13) if cs[f"chr{i}"]["call"] == "gain")
    assert lost == 0, f"1.4x rate=0.4 lost {lost}/10 same-direction 12-gain runs"
    # Matches v0.5.1 Half-Normal (36/120 true gains; 7/10 baseline-inverted); _TAU0_MAX_FRAC=0.25 drops to 12/120 (2/10 lost).
    assert total_gain_tp >= 24, f"1.4x rate=0.4 recovered only {total_gain_tp}/120 true gains"


def test_sccnv_half_cauchy_no_false_calls_sd12_drift_null() -> None:
    """High-drift diploid null (sd=0.12 log2, lam=100) must stay clean (pins _TAU0_MAX_FRAC above 1/6)."""
    for seed in range(14000, 14010):
        Xq, Xr, gchr, gpos = _sim_cross_lineage_diploid(22, 40, 100.0, 0.12, seed)
        res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
        calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
        assert not calls, f"sd=0.12 seed={seed} emitted false CNA calls: {calls}"


def test_fit_bayesian_ard_tau0_bounded_below_single_gain() -> None:
    """_fit_bayesian_ard must detect 12/22 same-direction gains with tau_bma within the capped support."""
    upper = sc._TAU0_MAX_FRAC * sc._LOG2_SINGLE_GAIN
    mus = np.array([sc._LOG2_SINGLE_GAIN] * 12 + [0.0] * 10, dtype=np.float64)
    vs = np.full(22, 0.002, dtype=np.float64)
    scale = max(float(np.median(np.sqrt(vs))), sc._EPS)
    log_bf, p_h1, p_chrom, _, tau_bma = sc._fit_bayesian_ard(mus, vs, tau0_prior_scale=scale)
    assert math.isfinite(log_bf) and p_h1 > 0.99
    assert 0.0 <= tau_bma <= upper + 1e-12
    assert int(np.sum(p_chrom[:12] >= 0.5)) == 12


@pytest.mark.parametrize("v_val", [1e-8, 1e-6, 1e-4, 1e-2])
def test_fit_bayesian_ard_half_cauchy_finite_and_null_calibrated(v_val: float) -> None:
    """Direct _fit_bayesian_ard check across very tight (SE=1e-4) to wide (SE=1e-1) scales."""
    mus = np.array([-0.04, -0.02, 0.0, 0.02, 0.04, 0.01])
    vs = np.full(6, v_val)
    scale = max(float(np.median(np.sqrt(vs))), sc._EPS)
    out = sc._fit_bayesian_ard(mus, vs, tau0_prior_scale=scale)
    assert all(np.all(np.isfinite(x)) for x in out)
    assert out[1] < 0.5
