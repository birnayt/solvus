"""Unit, differential-twin, contract, security, and regression tests for SOLVUS v0.2.0."""
from __future__ import annotations

import gzip
import inspect
import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _core, _twin, ploidy as ploidy_mod

pytestmark = pytest.mark.filterwarnings("error")


def test_version_and_zero_knob_api():
    assert solvus.__version__ == "0.2.0"
    allowed = {
        "call_somatic": {
            "tumor_bam", "ref_fasta", "out_dir", "normal_bam", "region", "regions_bed",
            "phased_vcf", "germline_vcf", "pon_vcf", "threads", "device", "verbose",
        },
        "infer_cnv_ploidy": {
            "seg_lrr", "seg_weights", "snp_seg", "snp_dp_t", "snp_alt_t",
            "snp_ps", "snp_phase", "snv_seg", "snv_dp_t", "snv_alt_t", "threads",
        },
        "call_sc_cnv": {
            "X_query", "X_ref", "gene_chr", "gene_pos",
            "allele_chr", "allele_dp", "allele_alt", "ref_clusters", "threads",
        },
    }
    for name, ok_params in allowed.items():
        sig = inspect.signature(getattr(solvus, name))
        for pn, p in sig.parameters.items():
            assert p.kind not in (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD)
            assert pn in ok_params, f"Unexpected parameter {pn} on solvus.{name}"


def test_twin_parity_all_kernels_and_negative_ps():
    rng = np.random.default_rng(7)
    extremes = [(0, 0, 1.0, 1.0), (0, 100, 1e-6, 100.0), (100, 100, 1.0, 1e-6),
                (5, 10000, 0.01, 1000.0), (1, 100000, 1e-4, 1e4)]
    for _ in range(120):
        n = int(rng.integers(0, 5000))
        k = int(rng.integers(0, n + 1)) if n > 0 else 0
        extremes.append((k, n, float(10.0 ** rng.uniform(-5, 4)), float(10.0 ** rng.uniform(-5, 4))))
    for k, n, a, b in extremes:
        vt = float(_twin.log_betabinom(k, n, a, b))
        vc = float(_core.log_betabinom(k, n, a, b))
        assert math.isfinite(vt) and math.isfinite(vc)
        assert abs(vt - vc) / max(1.0, abs(vt)) <= 1e-10

    # Regression: negative PS sentinels must remain unphased (not masked to +2^31-1)
    dp_p = np.array([40, 40, 40, 40], dtype=np.int32)
    alt_p = np.array([35, 5, 35, 5], dtype=np.int32)
    ph_p = np.zeros(4, dtype=np.int8)
    v_neg = float(_core.phased_baf_loglik(alt_p, dp_p, np.full(4, -1, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    v_zero = float(_core.phased_baf_loglik(alt_p, dp_p, np.zeros(4, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    v_tw = float(_twin.phased_baf_loglik(alt_p, dp_p, np.full(4, -1, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    assert math.isclose(v_neg, v_zero, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(v_neg, v_tw, rel_tol=1e-11, abs_tol=1e-11)
    # Regression: 64-bit PS > 2^31-1 must not truncate in _twin
    ps_big = np.full(4, 3_000_000_000, dtype=np.int64)
    assert math.isclose(float(_core.phased_baf_loglik(alt_p, dp_p, ps_big, ph_p, 0.85, 0.01, 0.0)), float(_twin.phased_baf_loglik(alt_p, dp_p, ps_big, ph_p, 0.85, 0.01, 0.0)), rel_tol=1e-11)

    # Regression: score_somatic_locus twin parity with custom pi_som_indel, vaf_alpha, vaf_beta
    lc = {
        "is_indel": True, "has_normal": True, "t_ss_ref": 40, "t_ss_alt": 5,
        "k_q3_f1r2": 3, "n_q3_f1r2": 23, "k_q3_f2r1": 2, "n_q3_f2r1": 22,
        "t_alt_f1r2": 3, "t_alt_f2r1": 2, "t_ref_f1r2": 20, "t_ref_f2r1": 20,
        "t_alt_fwd": 3, "t_alt_rev": 2, "t_ref_fwd": 20, "t_ref_rev": 20,
        "end_ref": [0, 0, 40], "end_alt": [0, 0, 5], "clip_ref": [0, 0, 40], "clip_alt": [0, 0, 5],
        "bq_ref": [0, 0, 40], "bq_alt": [0, 0, 5], "mq_ref": [0, 0, 40], "mq_alt": [0, 0, 5],
        "nm_ref": [0, 0, 40], "nm_alt": [0, 0, 5], "n_dp": 40, "n_alt": 0,
    }
    ch = {"pi_som": 1e-4, "pi_som_indel": 2e-5, "vaf_alpha": 1.2, "vaf_beta": 6.5}
    sc_c = _core.score_somatic_locus(lc, ch)
    sc_t = _twin.score_somatic_locus(lc, ch)
    assert math.isclose(sc_c[1], sc_t[1], rel_tol=1e-10, abs_tol=1e-12)


def test_ploidy_pure_python_fallback_no_core():
    orig = ploidy_mod._core
    ploidy_mod._core = None
    try:
        res = ploidy_mod.infer_cnv_ploidy(
            np.zeros(4), np.ones(4),
            np.repeat(np.arange(4, dtype=np.int32), 20),
            np.full(80, 30, dtype=np.int32),
            np.full(80, 15, dtype=np.int32),
        )
        assert res["purity"] == 0.0 and res["ploidy"] == 2.0
    finally:
        ploidy_mod._core = orig


def test_cli_exit_codes_nonfinite_and_pickle_rejection(tmp_path: Path):
    # Missing .fai and .bai -> exit 2
    fa = tmp_path / "r.fa"
    fa.write_text(">chr1\n" + "ACGT" * 10 + "\n")
    tb = tmp_path / "t.bam"
    tb.write_bytes(b"\x1f\x8b\x08\x04" + b"\x00" * 24)
    assert subprocess.run(["solvus", "call", "--tumor", str(tmp_path / "none.bam"), "--ref", str(fa), "--out", str(tmp_path / "o0")], capture_output=True).returncode == 2
    assert subprocess.run(["solvus", "call", "--tumor", str(tb), "--ref", str(fa), "--out", str(tmp_path / "o1")], capture_output=True).returncode == 2
    (tmp_path / "r.fa.fai").write_text("chr1\t40\t6\t40\t41\n")
    assert subprocess.run(["solvus", "call", "--tumor", str(tb), "--ref", str(fa), "--out", str(tmp_path / "o2")], capture_output=True).returncode == 2

    # Symlink refusal -> exit 4 without modifying victim
    victim = tmp_path / "victim.txt"
    victim.write_text("SAFE")
    so = tmp_path / "sym_out"
    so.mkdir()
    os.symlink(victim, so / "summary.json")
    assert subprocess.run(["solvus", "call", "--tumor", str(tb), "--ref", str(fa), "--out", str(so)], capture_output=True).returncode == 4
    assert victim.read_text() == "SAFE"

    # Non-finite input -> exit 3
    nan_npz = tmp_path / "nan.npz"
    np.savez(nan_npz, seg_lrr=np.array([0.0, np.nan]), seg_weights=np.ones(2),
             snp_seg=np.zeros(0, dtype=np.int32), snp_dp_t=np.zeros(0, dtype=np.int32), snp_alt_t=np.zeros(0, dtype=np.int32))
    assert subprocess.run(["solvus", "ploidy", "--input", str(nan_npz), "--out", str(tmp_path / "p.json")], capture_output=True).returncode == 3

    with pytest.raises(ValueError):
        solvus.call_sc_cnv(np.array([[1.0, np.nan]]), np.ones((2, 2)), np.array(["chr1", "chr2"]), np.array([1, 2]))
    with pytest.raises(ValueError):
        solvus.infer_cnv_ploidy([0.0], [1.0], [0], [np.nan], [0])
    with pytest.raises(ValueError):
        solvus.call_sc_cnv(np.ones((2, 2)), np.ones((2, 2)), np.array(["chr1", "chr2"]), np.array([1, 2]), allele_chr=np.array(["chr1"]), allele_dp=np.array([[np.nan], [1.0]]), allele_alt=np.array([[0], [0]]))

    # Crafted pickled NPZ -> refused (allow_pickle=False), never executes payload
    evil_npz = tmp_path / "evil.npz"
    np.savez(evil_npz, X_query=np.array([{"a": 1}], dtype=object), X_ref=np.ones((2, 2)),
             gene_chr=np.array(["chr1", "chr2"]), gene_pos=np.array([1, 2]))
    assert subprocess.run(["solvus", "sccnv", "--input", str(evil_npz), "--out", str(tmp_path / "s.json")], capture_output=True).returncode != 0


def test_gauge_invariance_diploid_null_and_loh_free_wgd():
    # Exact algebraic additive-normal gauge symmetry
    rho = 0.40
    rho_p = rho / (1.0 - rho)
    states = [(2, 0), (2, 1), (2, 2), (3, 0), (1, 1)]
    psi = np.mean([a + b for a, b in states])
    dg = (1 - rho) * 2 + rho * psi
    dg_p = (1 - rho_p) * 2 + rho_p * (psi + 2.0)
    for na, nb in states:
        ds = (1 - rho) * 2 + rho * (na + nb)
        ds_p = (1 - rho_p) * 2 + rho_p * (na + nb + 2)
        assert math.isclose(ds / dg, ds_p / dg_p, rel_tol=1e-12)
        assert math.isclose(((1 - rho) + rho * na) / ds, ((1 - rho_p) + rho_p * (na + 1)) / ds_p, rel_tol=1e-12)
        assert math.isclose(rho / ds, rho_p / ds_p, rel_tol=1e-12)

    # Pure diploid null
    rng = np.random.default_rng(11)
    S = 30
    lrr = rng.normal(0.0, 0.015, size=S)
    snp_seg = np.repeat(np.arange(S, dtype=np.int32), 200)
    dp = rng.poisson(40, size=snp_seg.size).astype(np.int32)
    alt = rng.binomial(dp, 0.5).astype(np.int32)
    res_null = solvus.infer_cnv_ploidy(lrr, np.full(S, 10.0), snp_seg, dp, alt)
    assert res_null["purity"] == 0.0 and res_null["ploidy"] == 2.0 and res_null["is_wgd"] is False and res_null["n_clones"] == 1

    # Regression: LOH-free WGD resolved via m=n_maj/m=1 SNV multiplicity (no hard gauge veto!)
    r = np.random.default_rng(123)
    w_states = [(2, 2)] * 20 + [(3, 2)] * 12 + [(2, 1)] * 8
    nt = np.array([a + b for a, b in w_states])
    pl_t = float(nt.mean())
    rho_t = 0.60
    lrr_w = np.log2(((1 - rho_t) * 2 + rho_t * nt) / ((1 - rho_t) * 2 + rho_t * pl_t)) + r.normal(0, 0.02, len(w_states))
    ss = np.repeat(np.arange(len(w_states), dtype=np.int32), 400)
    nA = np.array([w_states[s][0] for s in ss]); nB = np.array([w_states[s][1] for s in ss])
    hap = r.integers(0, 2, ss.size)
    p = ((1 - rho_t) + rho_t * np.where(hap == 0, nA, nB)) / ((1 - rho_t) * 2 + rho_t * (nA + nB))
    dp_w = r.poisson(50, ss.size).astype(np.int32); alt_w = r.binomial(dp_w, p).astype(np.int32)
    vs = r.integers(0, len(w_states), 600).astype(np.int32)
    vdp = r.poisson(60, 600).astype(np.int32)
    vm = np.array([w_states[s][0] if r.random() < 0.5 else 1 for s in vs])
    valt = r.binomial(vdp, (rho_t * vm) / ((1 - rho_t) * 2 + rho_t * nt[vs])).astype(np.int32)
    rw = solvus.infer_cnv_ploidy(lrr_w, np.full(len(w_states), 10.0), ss, dp_w, alt_w, snv_seg=vs, snv_dp_t=vdp, snv_alt_t=valt)
    assert abs(rw["purity"] - rho_t) < 0.03 and abs(rw["ploidy"] - pl_t) < 0.05 and rw["is_wgd"] is True


def test_sccnv_null_focal_spike_immunity_and_cnloh():
    rng = np.random.default_rng(101)
    n_ref, n_q, n_chr, g_per = 300, 300, 12, 120
    G = n_chr * g_per
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per)
    gpos = np.tile(np.arange(1, g_per + 1, dtype=np.int64) * 10_000, n_chr)
    base_mu = rng.uniform(0.3, 4.0, size=G)
    Xr = rng.poisson(base_mu, size=(n_ref, G)).astype(np.float32)
    Xq = rng.poisson(base_mu, size=(n_q, G)).astype(np.float32)
    Xq[:, 5 * g_per + 10 : 5 * g_per + 20] = rng.poisson(base_mu[5 * g_per + 10 : 5 * g_per + 20] * 20.0, size=(n_q, 10))
    assert len(solvus.call_sc_cnv(Xq, Xr, gchr, gpos)["calls"]) == 0
    assert len(solvus.call_sc_cnv(Xq[rng.permutation(n_q)], Xr, gchr, gpos)["calls"]) == 0

    Xq_c = Xq.copy()
    Xq_c[150:, 2 * g_per : 3 * g_per] = rng.poisson(base_mu[2 * g_per : 3 * g_per] * 1.8, size=(150, g_per))
    achr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], 80)
    adp = rng.poisson(0.25, size=(n_q, n_chr * 80)).astype(np.int32)
    pa = np.full_like(adp, 0.5, dtype=np.float64)
    pa[150:, achr == "chr7"] = 0.99
    aalt = rng.binomial(adp, pa).astype(np.int32)
    rc = solvus.call_sc_cnv(Xq_c, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)
    found = {(c["chrom"], c["type"]) for c in rc["calls"]}
    assert ("chr3", "gain") in found and ("chr7", "cnloh") in found and rc["diagnostics"]["converged"] is True


def test_phased_vcf_loader(tmp_path: Path):
    from solvus.somatic import _load_phased_vcf
    pv = tmp_path / "ph.vcf"
    pv.write_text(
        "##fileformat=VCFv4.3\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:PS\t1|0:100\n"
        "chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:100\n"
        "chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT:PS\t0/1:.\n"
    )
    m = _load_phased_vcf(str(pv))
    assert m[("chr1", 99)] == (100, 0) and m[("chr1", 199)] == (100, 1) and ("chr1", 299) not in m


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_mini_bam_end_to_end_65bp_del_and_truncated_bam(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(55)
    L = 30_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "A"; sl[9000] = "C"; sl[13000] = "G"; sl[20000] = "T"
    seq = "".join(sl)
    fa = tmp_path / "mini.fa"
    fa.write_text(f">chrM\n{seq}\n")
    (tmp_path / "mini.fa.fai").write_text(f"chrM\t{L}\t6\t{L}\t{L+1}\n")

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": L}]})
    def mk_bam(path: Path, is_tum: bool):
        reads = []
        for si, (pos0, alt, kind) in enumerate([(5000, "G", "true"), (9000, "T", "oxog"), (13000, "T", "germ"), (20000, "DEL65", "del65")]):
            for ri in range(80):
                st = pos0 - 60
                f1 = (ri % 2 == 0)
                r1 = ((ri // 2) % 2 == 0)
                cigar = [(0, 180)]
                rs = list(seq[st : st + 180])
                if kind == "true" and is_tum and ri < 24:
                    rs[60] = alt
                elif kind == "oxog" and is_tum and ri < 20:
                    rs[60] = alt; f1 = True
                elif kind == "germ" and ri < 40:
                    rs[60] = alt
                elif kind == "del65" and is_tum and ri < 28:
                    rs = list(seq[st : st + 61]) + list(seq[st + 61 + 65 : st + 61 + 65 + 119])
                    cigar = [(0, 61), (2, 65), (0, 119)]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"s{si}_r{ri}"
                a.reference_id = 0
                a.reference_start = st
                a.query_sequence = "".join(rs)
                a.query_qualities = pysam.qualitystring_to_array("D" * len(rs))
                a.mapping_quality = 60
                a.cigar = cigar
                is_rev = (not r1) if f1 else r1
                a.flag = 0x1 | 0x2 | (0x10 if is_rev else 0x20) | (0x40 if r1 else 0x80)
                reads.append(a)
        reads.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for r in reads:
                out.write(r)
        pysam.index(str(path))

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True); mk_bam(nb, False)
    o1, o4 = tmp_path / "o1", tmp_path / "o4"
    s1 = solvus.call_somatic(str(tb), str(fa), str(o1), normal_bam=str(nb), region="chrM:1-30000", threads=1)
    s4 = solvus.call_somatic(str(tb), str(fa), str(o4), normal_bam=str(nb), region="chrM:1-30000", threads=4)
    assert json.dumps(s1, sort_keys=True) == json.dumps(s4, sort_keys=True)
    assert 200.0 <= s1["channel_summary"]["mean_kappa_sub"] <= 25000.0
    v1 = gzip.open(o1 / "somatic.vcf.gz", "rb").read()
    assert v1 == gzip.open(o4 / "somatic.vcf.gz", "rb").read()
    passes = [ln.split("\t") for ln in v1.decode().splitlines() if not ln.startswith("#") and ln.split("\t")[6] == "PASS"]
    assert any(int(p[1]) == 5001 and p[3] == "A" and p[4] == "G" for p in passes)
    assert not any(int(p[1]) == 9001 for p in passes)
    assert not any(int(p[1]) == 13001 for p in passes)
    # Regression: 65 bp deletion must be collected and called
    assert any(abs(int(p[1]) - 20001) <= 2 and len(p[3]) - len(p[4]) == 65 for p in passes)

    # Regression: truncated BAM must exit 3 (not silently emit partial calls)
    trunc = tmp_path / "trunc.bam"
    raw = tb.read_bytes()
    trunc.write_bytes(raw[: len(raw) // 2])
    (tmp_path / "trunc.bam.bai").write_bytes((tmp_path / "t.bam.bai").read_bytes())
    assert subprocess.run(["solvus", "call", "--tumor", str(trunc), "--ref", str(fa), "--region", "chrM:1-30000", "--out", str(tmp_path / "ot")], capture_output=True).returncode == 3


def test_twin_parity_v020_grid_and_eb_priors():
    rng = np.random.default_rng(2026)
    for _ in range(250):
        is_indel = bool(rng.random() < 0.3)
        has_normal = bool(rng.random() < 0.85)
        use_grid = bool(rng.random() < 0.75)
        n_q = rng.integers(0, 8, size=3).tolist()
        k_q = [int(rng.integers(0, n + 1)) for n in n_q]
        n_f1_g = rng.integers(0, 12, size=9).tolist() if use_grid else [0] * 9
        k_f1_g = [int(rng.integers(0, n + 1)) for n in n_f1_g] if use_grid else [0] * 9
        n_f2_g = rng.integers(0, 12, size=9).tolist() if use_grid else [0] * 9
        k_f2_g = [int(rng.integers(0, n + 1)) for n in n_f2_g] if use_grid else [0] * 9
        nf1 = sum(n_f1_g) if use_grid else int(rng.integers(0, 35))
        kf1 = sum(k_f1_g) if use_grid else int(rng.integers(0, nf1 + 1))
        nf2 = sum(n_f2_g) if use_grid else int(rng.integers(0, 35))
        kf2 = sum(k_f2_g) if use_grid else int(rng.integers(0, nf2 + 1))
        t_ss_alt = sum(k_q) + kf1 + kf2
        t_ss_ref = sum(n_q) + nf1 + nf2 - t_ss_alt
        ndup = int(rng.integers(0, 8)) if rng.random() < 0.25 else 0
        kdup = int(rng.integers(0, ndup + 1))
        ndp = int(rng.integers(0, 80)) if has_normal else 0
        nalt = int(rng.integers(0, min(ndp, 10) + 1)) if has_normal else 0
        lc = {
            "is_indel": is_indel, "is_del": bool(rng.random() < 0.5), "has_normal": has_normal,
            "ref_idx": int(rng.integers(0, 4)), "alt_idx": int(rng.integers(0, 4)), "rep_bin": int(rng.integers(0, 4)),
            "k_q": k_q, "n_q": n_q, "k_q3_f1r2": kf1, "n_q3_f1r2": nf1, "k_q3_f2r1": kf2, "n_q3_f2r1": nf2,
            "k_q3_f1_g": k_f1_g, "n_q3_f1_g": n_f1_g, "k_q3_f2_g": k_f2_g, "n_q3_f2_g": n_f2_g,
            "t_ss_ref": t_ss_ref, "t_ss_alt": t_ss_alt, "t_other_alt": int(rng.integers(0, 4)),
            "t_alt_f1r2": kf1, "t_alt_f2r1": kf2, "t_ref_f1r2": nf1 - kf1, "t_ref_f2r1": nf2 - kf2,
            "t_alt_fwd": t_ss_alt // 2, "t_alt_rev": t_ss_alt - t_ss_alt // 2,
            "t_ref_fwd": t_ss_ref // 2, "t_ref_rev": t_ss_ref - t_ss_ref // 2,
            "end_ref": rng.integers(0, 20, 3).tolist(), "end_alt": rng.integers(0, 5, 3).tolist(),
            "clip_ref": rng.integers(0, 20, 3).tolist(), "clip_alt": rng.integers(0, 5, 3).tolist(),
            "bq_ref": rng.integers(0, 20, 3).tolist(), "bq_alt": rng.integers(0, 5, 3).tolist(),
            "mq_ref": rng.integers(0, 20, 3).tolist(), "mq_alt": rng.integers(0, 5, 3).tolist(),
            "nm_ref": rng.integers(0, 20, 3).tolist(), "nm_alt": rng.integers(0, 5, 3).tolist(),
            "t_n_dup": ndup, "t_k_dup": kdup, "t_k_disc": int(rng.integers(0, 3)), "t_n_dup_tot": ndup + 3,
            "n_dp": ndp, "n_alt": nalt, "n_nearby_indel": nalt + int(rng.integers(0, 3)),
        }
        ch = {
            "eps_f1r2": (10.0 ** rng.uniform(-5, -2, 12)).tolist(),
            "eps_f2r1": (10.0 ** rng.uniform(-5, -2, 12)).tolist(),
            "kappa_sub": (10.0 ** rng.uniform(2, 4.5, 12)).tolist(),
            "eps_n": (10.0 ** rng.uniform(-4.5, -2, 12)).tolist(),
            "kappa_n": (10.0 ** rng.uniform(2, 4.3, 12)).tolist(),
            "log_prior_orient_f1r2": rng.uniform(-17, -9, 12).tolist(),
            "log_prior_orient_f2r1": rng.uniform(-17, -9, 12).tolist(),
            "end_err_mult": [float(rng.uniform(1.0, 12.0)), float(rng.uniform(1.0, 4.0)), 1.0],
            "bq_err_mult": [float(rng.uniform(1.0, 20.0)), float(rng.uniform(0.5, 5.0)), float(rng.uniform(0.3, 1.0))],
            "eps_q20": float(10.0 ** rng.uniform(-3.7, -1.5)),
            "tin_fraction": float(rng.uniform(0.0, 0.1)) if rng.random() < 0.3 else 0.0,
            "pi_som": float(10.0 ** rng.uniform(-6.5, -3.0)),
            "pi_som_indel": float(10.0 ** rng.uniform(-6.5, -4.0)),
            "pi_art_base": float(10.0 ** rng.uniform(-8, -6)),
            "pi_art_orient": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_strand": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_end": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_shared": float(10.0 ** rng.uniform(-7, -3.5)),
            "pi_art_shared_indel": float(10.0 ** rng.uniform(-7, -5)),
            "vaf_alpha": float(rng.uniform(0.4, 8.0)),
            "vaf_beta": float(rng.uniform(0.8, 40.0)),
        }
        sc = _core.score_somatic_locus(lc, ch)
        st = _twin.score_somatic_locus(lc, ch)
        for a, b in zip(sc, st):
            if math.isinf(a) and math.isinf(b) and a == b:
                continue
            assert math.isfinite(a) and math.isfinite(b)
            scale = max(1.0, abs(b), abs(st[2]) if math.isfinite(st[2]) else 1.0, abs(st[3]) if math.isfinite(st[3]) else 1.0)
            assert abs(a - b) / scale <= 1e-10


def test_empty_segments_rejects_nan_snps_and_adaptive_pelt():
    with pytest.raises(ValueError):
        solvus.infer_cnv_ploidy([], [], [0], [np.nan], [0])
    # Adaptive 2-channel PELT on diploid null vs sharp focal gain
    rng = np.random.default_rng(77)
    n = 120
    chrs = np.array(["chr1"] * n)
    starts = np.arange(n, dtype=np.int64) * 100_000
    ends = starts + 100_000
    s_bin = np.repeat(np.arange(n, dtype=np.int32), 50)
    dp = rng.poisson(40, s_bin.size).astype(np.int32)
    alt_null = rng.binomial(dp, 0.5).astype(np.int32)
    lrr_null = rng.normal(0.0, 0.08, n)
    segs_null = ploidy_mod.segment_bins_joint(chrs, starts, lrr_null, s_bin, dp, alt_null, end=ends)
    assert len(segs_null) == 1
    lrr_gain = lrr_null.copy()
    lrr_gain[40:48] += 0.90
    segs_gain = ploidy_mod.segment_bins_joint(chrs, starts, lrr_gain, s_bin, dp, alt_null, end=ends)
    bps = sorted({int(s[1]) for s in segs_gain} | {int(s[2]) for s in segs_gain})
    assert 4_000_000 in bps and 4_800_000 in bps
