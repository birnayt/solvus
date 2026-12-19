"""Unified somatic SNV/indel calling with zero tuning knobs."""
from __future__ import annotations

import gzip
import math
import os
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from solvus import _core
from solvus._io import (
    CorruptInputError,
    InputMissingError,
    atomic_write_bytes,
    atomic_write_json,
    build_vcf_v43,
    check_safe_out_dir,
    sanitize_json,
    validate_bam_and_fasta,
    write_vcf_gz_atomic,
)
from solvus.ploidy import infer_cnv_ploidy


def _parse_region(region: str, contig_lens: dict[str, int]) -> list[tuple[str, int, int]]:
    s = region.strip()
    if ":" not in s:
        if s not in contig_lens:
            raise InputMissingError(f"Unknown contig in region: {region}")
        return [(s, 0, contig_lens[s])]
    chrom, span = s.split(":", 1)
    if chrom not in contig_lens:
        raise InputMissingError(f"Unknown contig in region: {region}")
    if "-" not in span:
        raise InputMissingError(f"Invalid region span (expected chrom:start-end): {region}")
    a_s, b_s = span.replace(",", "").split("-", 1)
    start1 = max(1, int(a_s))
    end1 = min(contig_lens[chrom], int(b_s))
    if end1 < start1:
        raise InputMissingError(f"Empty region: {region}")
    return [(chrom, start1 - 1, end1)]


def _parse_bed(bed_path: str, contig_lens: dict[str, int]) -> list[tuple[str, int, int]]:
    if not os.path.isfile(bed_path):
        raise InputMissingError(f"Missing regions_bed: {bed_path}")
    ivs: list[tuple[str, int, int]] = []
    with open(bed_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                p = line.split()
            if len(p) < 3:
                continue
            ch = p[0]
            if ch not in contig_lens:
                continue
            s0 = max(0, int(p[1]))
            e0 = min(contig_lens[ch], int(p[2]))
            if e0 > s0:
                ivs.append((ch, s0, e0))
    if not ivs:
        raise CorruptInputError(f"No valid intervals found in BED: {bed_path}")
    # Merge/keep in canonical contig order preserving segment boundaries
    contig_rank = {c: i for i, c in enumerate(contig_lens.keys())}
    ivs.sort(key=lambda x: (contig_rank[x[0]], x[1], x[2]))
    return ivs


def _load_vcf_variant_set(vcf_path: str) -> set[tuple[str, int, str, str]]:
    if not os.path.isfile(vcf_path):
        raise InputMissingError(f"Missing VCF: {vcf_path}")
    out: set[tuple[str, int, str, str]] = set()
    opener = gzip.open if vcf_path.endswith(".gz") else open
    with opener(vcf_path, "rt", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            ch, pos1, ref = p[0], int(p[1]), p[3].upper()
            for a in p[4].upper().split(","):
                if a and a != "*" and a != ref:
                    out.add((ch, pos1, ref, a))
    return out


def _gc_correct_lrr(depth_bins: list[tuple], n_segs: int) -> tuple[np.ndarray, np.ndarray]:
    """Compute GC-corrected, total-depth-ratio-normalized segment median LRR and weights."""
    seg_lrr = np.zeros(n_segs, dtype=np.float64)
    seg_w = np.zeros(n_segs, dtype=np.float64)
    if not depth_bins or n_segs <= 0:
        return seg_lrr, seg_w

    seg_ids = np.array([b[0] for b in depth_bins], dtype=np.int32)
    t_r = np.array([b[4] for b in depth_bins], dtype=np.float64)
    n_r = np.array([b[5] for b in depth_bins], dtype=np.float64)
    gc_b = np.array([b[6] for b in depth_bins], dtype=np.float64)
    ac_b = np.array([b[7] for b in depth_bins], dtype=np.float64)

    for b in depth_bins:
        seg_w[b[0]] += max(1.0, float(b[3] - b[2]))

    valid = (n_r >= 20.0) & (ac_b >= 5000.0) & (t_r >= 0.0)
    if int(valid.sum()) < 3:
        return seg_lrr, seg_w

    sum_t = float(t_r[valid].sum())
    sum_n = float(n_r[valid].sum())
    if sum_t <= 0.0 or sum_n <= 0.0:
        return seg_lrr, seg_w

    ratio = (t_r[valid] / sum_t) / (n_r[valid] / sum_n)
    raw_lrr = np.log2(np.maximum(ratio, 0.02))
    gc = gc_b[valid] / np.maximum(ac_b[valid], 1.0)
    corr_lrr = raw_lrr.copy()

    # Robust degree-2 GC trend correction via IRLS (Huber/Tukey-like) when enough bins span GC
    if int(valid.sum()) >= 25 and float(np.std(gc)) >= 0.015:
        x = gc - float(np.median(gc))
        X = np.column_stack([np.ones_like(x), x, x * x])
        w = np.ones_like(x)
        coef = np.zeros(3, dtype=np.float64)
        for _ in range(6):
            Xw = X * w[:, None]
            # Mild ridge regularization prevents edge blow-up
            reg = np.diag([0.0, 1.0, 5.0])
            coef = np.linalg.solve(Xw.T @ X + reg, Xw.T @ raw_lrr)
            resid = raw_lrr - X @ coef
            mad = max(0.02, float(np.median(np.abs(resid))) * 1.4826)
            w = 1.0 / (1.0 + (resid / (2.0 * mad)) ** 2)
        trend = X @ coef
        corr_lrr = raw_lrr - trend
        # Re-normalize so mean depth ratio equals 1.0 (matches log2((rho*c+2(1-rho))/(rho*psi+2(1-rho))))
        mean_r = float(np.mean(np.power(2.0, np.clip(corr_lrr, -3.0, 3.0))))
        if mean_r > 1e-4:
            corr_lrr -= math.log2(mean_r)

    by_seg: dict[int, list[float]] = defaultdict(list)
    for sid, val in zip(seg_ids[valid].tolist(), corr_lrr.tolist()):
        by_seg[sid].append(val)
    for s in range(n_segs):
        if by_seg.get(s):
            seg_lrr[s] = float(np.median(by_seg[s]))
    return seg_lrr, seg_w


def _scan_somatic_pysam(
    tumor_bam: str,
    normal_bam: str | None,
    ref_fasta: str,
    intervals: list[tuple[str, int, int, int]],
) -> dict[str, Any]:
    """Portable pure-Python/pysam fallback when compiled without htslib."""
    import pysam

    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}
    channel = {
        "eps_f1r2": [5e-4] * 12, "eps_f2r1": [5e-4] * 12, "kappa_sub": [2500.0] * 12,
        "eps_n": [5e-4] * 12, "kappa_n": [1500.0] * 12, "eps_ss": 0.002, "eps_dup": 1e-6,
        "tin_fraction": 0.0, "pi_som": 1.5e-6, "pi_som_indel": 1.5e-6, "has_umi": False, "duplex_detected": False,
        "bg_f1r2": 0.5, "bg_fwd": 0.5, "em_pi": [0.02, 0.50, 0.08, 0.08, 0.12, 0.12, 0.08],
    }
    calls: list[tuple] = []
    het_seg: list[int] = []
    het_tdp: list[int] = []
    het_talt: list[int] = []
    het_ndp: list[int] = []
    het_nalt: list[int] = []
    depth_bins: list[tuple] = []
    total_bp = sum(e - s for _, s, e, _ in intervals)

    ref = pysam.FastaFile(ref_fasta)
    tf = pysam.AlignmentFile(tumor_bam, "rb")
    nf = pysam.AlignmentFile(normal_bam, "rb") if normal_bam else None
    try:
        for chrom, s0, e0, sid in intervals:
            rseq = ref.fetch(chrom, s0, e0).upper()
            gc = rseq.count("G") + rseq.count("C")
            acgt = gc + rseq.count("A") + rseq.count("T")
            tr = sum(1 for r in tf.fetch(chrom, s0, e0) if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate) and r.mapping_quality >= 20)
            nr = sum(1 for r in nf.fetch(chrom, s0, e0) if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate) and r.mapping_quality >= 20) if nf else 0
            depth_bins.append((sid, chrom, s0, e0, tr, nr, gc, acgt))

            for col in tf.pileup(chrom, s0, e0, truncate=True, stepper="nofilter", max_depth=10000):
                pos0 = col.reference_pos
                rb_c = rseq[pos0 - s0]
                rb = base_map.get(rb_c, -1)
                if rb < 0:
                    continue
                cnts = [0, 0, 0, 0]
                obs = []
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
                        continue
                    r = pr.alignment
                    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                        continue
                    qpos = pr.query_position
                    qb_c = r.query_sequence[qpos].upper()
                    qb = base_map.get(qb_c, -1)
                    if qb < 0:
                        continue
                    cnts[qb] += 1
                    bq = r.query_qualities[qpos] if r.query_qualities else 30
                    obs.append((qb, bq, r.mapping_quality, (r.is_read1 and not r.is_reverse) or (r.is_read2 and r.is_reverse), r.is_reverse, min(qpos, len(r.query_sequence) - 1 - qpos)))
                best_a = max([a for a in range(4) if a != rb], key=lambda a: cnts[a])
                if cnts[best_a] < 2:
                    continue
                ndp = 0
                nalt = 0
                if nf:
                    for ncol in nf.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter", max_depth=10000):
                        for pr in ncol.pileups:
                            if pr.is_del or pr.is_refskip:
                                continue
                            r = pr.alignment
                            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                                continue
                            qb = base_map.get(r.query_sequence[pr.query_position].upper(), -1)
                            if qb >= 0:
                                ndp += 1
                                if qb == best_a:
                                    nalt += 1
                lc: dict[str, Any] = {
                    "has_normal": nf is not None, "ref_idx": rb, "alt_idx": best_a,
                    "k_q": [0, 0, 0], "n_q": [0, 0, 0], "k_q3_f1r2": 0, "n_q3_f1r2": 0, "k_q3_f2r1": 0, "n_q3_f2r1": 0,
                    "t_ss_ref": 0, "t_ss_alt": 0, "t_other_alt": sum(cnts[a] for a in range(4) if a not in (rb, best_a)),
                    "t_alt_f1r2": 0, "t_alt_f2r1": 0, "t_ref_f1r2": 0, "t_ref_f2r1": 0,
                    "t_alt_fwd": 0, "t_alt_rev": 0, "t_ref_fwd": 0, "t_ref_rev": 0,
                    "end_ref": [0, 0, 0], "end_alt": [0, 0, 0], "clip_ref": [0, 0, 0], "clip_alt": [0, 0, 0],
                    "bq_ref": [0, 0, 0], "bq_alt": [0, 0, 0], "mq_ref": [0, 0, 0], "mq_alt": [0, 0, 0],
                    "nm_ref": [0, 0, 0], "nm_alt": [0, 0, 0], "n_dp": ndp, "n_alt": nalt,
                }
                for qb, bq, mq, f1r2, rev, ed in obs:
                    if qb not in (rb, best_a):
                        continue
                    is_a = qb == best_a
                    suf = "alt" if is_a else "ref"
                    eb = 0 if ed <= 5 else (1 if ed <= 12 else 2)
                    lc[f"end_{suf}"][eb] += 1
                    lc[f"clip_{suf}"][2] += 1
                    lc[f"bq_{suf}"][0 if bq < 15 else (1 if bq < 25 else 2)] += 1
                    lc[f"mq_{suf}"][0 if mq < 15 else (1 if mq < 35 else 2)] += 1
                    lc[f"nm_{suf}"][2] += 1
                    lc[f"t_ss_{suf}"] += 1
                    lc[f"t_{suf}_{'f1r2' if f1r2 else 'f2r1'}"] += 1
                    lc[f"t_{suf}_{'rev' if rev else 'fwd'}"] += 1
                    qe = min(bq, mq)
                    if qe < 10:
                        lc["n_q"][0] += 1; lc["k_q"][0] += int(is_a)
                    elif qe < 20:
                        lc["n_q"][1] += 1; lc["k_q"][1] += int(is_a)
                    elif qe < 30:
                        lc["n_q"][2] += 1; lc["k_q"][2] += int(is_a)
                    elif f1r2:
                        lc["n_q3_f1r2"] += 1; lc["k_q3_f1r2"] += int(is_a)
                    else:
                        lc["n_q3_f2r1"] += 1; lc["k_q3_f2r1"] += int(is_a)
                lbf, post, *_ = _core.score_somatic_locus(lc, channel)
                if post >= 0.5:
                    dp = lc["t_ss_ref"] + lc["t_ss_alt"]
                    alt_c = "ACGT"[best_a]
                    calls.append((chrom, pos0 + 1, rb_c, alt_c, "PASS", lc["t_ss_alt"] / max(dp, 1),
                                  dp, lc["t_ss_ref"], lc["t_ss_alt"], ndp, nalt, lbf, post,
                                  lc["t_alt_f1r2"], lc["t_alt_f2r1"], lc["t_alt_fwd"], lc["t_alt_rev"], 0, sid, False))
    finally:
        tf.close()
        if nf:
            nf.close()
        ref.close()
    return {
        "channel": channel, "calls": calls,
        "het_seg": np.array(het_seg, dtype=np.int32),
        "het_t_dp": np.array(het_tdp, dtype=np.int32),
        "het_t_alt": np.array(het_talt, dtype=np.int32),
        "het_n_dp": np.array(het_ndp, dtype=np.int32),
        "het_n_alt": np.array(het_nalt, dtype=np.int32),
        "depth_bins": depth_bins, "total_bp": total_bp, "converged": True, "n_iter": 1,
    }



def _load_phased_vcf(path: str) -> dict[tuple[str, int], tuple[int, int]]:
    """Load phased heterozygous SNP records (chrom, pos0) -> (phase_block_id, alt_hap 0|1)."""
    import gzip as _gz
    out: dict[tuple[str, int], tuple[int, int]] = {}
    opener = _gz.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            fmt = p[8].split(":")
            smp = p[9].split(":")
            if "GT" not in fmt or "PS" not in fmt:
                continue
            gt_i, ps_i = fmt.index("GT"), fmt.index("PS")
            if gt_i >= len(smp) or ps_i >= len(smp):
                continue
            gt, ps_s = smp[gt_i], smp[ps_i]
            if "|" not in gt or ps_s in (".", ""):
                continue
            alleles = gt.split("|")
            if len(alleles) != 2 or alleles[0] == alleles[1]:
                continue
            if alleles[0] not in ("0", "1") or alleles[1] not in ("0", "1"):
                continue
            try:
                ps_id = int(ps_s)
            except ValueError:
                continue
            if ps_id <= 0:
                continue
            alt_hap = 0 if alleles[0] == "1" else 1
            out[(p[0], int(p[1]) - 1)] = (ps_id, alt_hap)
    return out


def call_somatic(
    tumor_bam: str,
    ref_fasta: str,
    out_dir: str,
    *,
    normal_bam: str | None = None,
    region: str | None = None,
    regions_bed: str | None = None,
    phased_vcf: str | None = None,
    germline_vcf: str | None = None,
    pon_vcf: str | None = None,
    threads: int = 4,
    device: str = "cpu",
    verbose: bool = False,
) -> dict[str, Any]:
    """Run unified joint somatic SNV/indel and CNV/ploidy calling."""
    del device  # CPU C++20/OpenMP execution path
    out_p = Path(out_dir)
    # 1. Refuse existing symlink targets BEFORE opening inputs or creating outputs
    check_safe_out_dir(out_p, ("somatic.vcf.gz", "somatic.vcf.gz.tbi", "somatic.vcf", "segments.tsv", "summary.json"))

    # 2. Validate BAM/FASTA inputs cleanly before touching out_dir
    contigs = validate_bam_and_fasta(tumor_bam, ref_fasta, normal_bam)
    contig_lens = dict(contigs)

    # 3. Resolve target intervals & segment assignment
    raw_ivs: list[tuple[str, int, int]]
    if regions_bed is not None:
        raw_ivs = _parse_bed(regions_bed, contig_lens)
    elif region is not None:
        raw_ivs = _parse_region(region, contig_lens)
    else:
        raw_ivs = [(c, 0, l) for c, l in contigs]

    seg_meta: list[tuple[str, int, int]] = []
    tagged_ivs: list[tuple[str, int, int, int]] = []
    if regions_bed is not None:
        for ch, s0, e0 in raw_ivs:
            sid = len(seg_meta)
            seg_meta.append((ch, s0, e0))
            tagged_ivs.append((ch, s0, e0, sid))
    else:
        # Subdivide multi-Mb contiguous regions into 1 Mb segments for CNV inference
        seg_bp = 1_000_000
        for ch, s0, e0 in raw_ivs:
            if e0 - s0 > 2 * seg_bp:
                for p in range(s0, e0, seg_bp):
                    pe = min(e0, p + seg_bp)
                    sid = len(seg_meta)
                    seg_meta.append((ch, p, pe))
                    tagged_ivs.append((ch, p, pe, sid))
            else:
                sid = len(seg_meta)
                seg_meta.append((ch, s0, e0))
                tagged_ivs.append((ch, s0, e0, sid))

    germ_set = _load_vcf_variant_set(germline_vcf) if germline_vcf is not None else None
    pon_set = _load_vcf_variant_set(pon_vcf) if pon_vcf is not None else None
    phased_map: dict[tuple[str, int], tuple[int, int]] | None = None
    if phased_vcf is not None:
        if not os.path.isfile(phased_vcf):
            raise InputMissingError(f"Missing phased_vcf: {phased_vcf}")
        phased_map = _load_phased_vcf(phased_vcf)

    # 4. Run C++20 htslib scanner (or pysam fallback)
    fallback_warnings: list[str] = []
    if getattr(_core, "HAVE_HTSLIB", False):
        try:
            scan = _core.scan_somatic_htslib(tumor_bam, normal_bam or "", ref_fasta, tagged_ivs, max(1, int(threads)))
        except RuntimeError as exc:
            from ._io import CorruptInputError as _CIE
            raise _CIE(str(exc)) from exc
    else:
        import warnings as _warn
        msg = "Built without htslib: running simplified SNV-only pysam fallback (no channel calibration, indels, UMI collapse, or CNV/ploidy)."
        _warn.warn(msg, UserWarning, stacklevel=2)
        fallback_warnings.append(msg)
        scan = _scan_somatic_pysam(tumor_bam, normal_bam, ref_fasta, tagged_ivs)

    ch_info = scan["channel"]
    raw_calls = scan["calls"]
    records: list[dict[str, Any]] = []
    for tup in raw_calls:
        (chrom, pos1, ref_a, alt_a, flt, vaf, dp, t_ref, t_alt, ndp, nad,
         lbf, post, f1r2, f2r1, fwd, rev, dup_k, sid, is_indel) = tup
        key = (chrom, int(pos1), ref_a, alt_a)
        if flt == "PASS" and germ_set is not None and key in germ_set:
            flt = "GERMLINE"
        if flt == "PASS" and pon_set is not None and key in pon_set:
            flt = "ARTIFACT_SHARED"
        records.append({
            "chrom": chrom, "pos1": int(pos1), "ref": ref_a, "alt": alt_a,
            "filter": flt, "vaf": float(vaf), "dp": int(dp), "t_ref": int(t_ref), "t_alt": int(t_alt),
            "ndp": int(ndp), "nad": int(nad), "log_bf": float(lbf), "post": float(post),
            "ccf": 0.0, "mult": 1, "f1r2": int(f1r2), "f2r1": int(f2r1),
            "fwd": int(fwd), "rev": int(rev), "duplex": int(dup_k),
            "seg_id": int(sid), "is_indel": bool(is_indel),
        })

    # 5. Couple GC-corrected LRR + germline het SNPs + PASS somatic SNVs into infer_cnv_ploidy
    n_segs = len(seg_meta)
    het_seg = np.asarray(scan["het_seg"], dtype=np.int32)
    het_pos = np.asarray(scan.get("het_pos", np.zeros(het_seg.size, dtype=np.int64)), dtype=np.int64)
    het_tdp = np.asarray(scan["het_t_dp"], dtype=np.int32)
    het_talt = np.asarray(scan["het_t_alt"], dtype=np.int32)
    het_ndp = np.asarray(scan["het_n_dp"], dtype=np.int32)
    # Filter outlier-depth paralogous sites relative to median normal depth
    if het_ndp.size >= 50:
        med_ndp = float(np.median(het_ndp))
        ok_h = (het_ndp >= max(15.0, 0.4 * med_ndp)) & (het_ndp <= 2.2 * med_ndp)
        het_seg = het_seg[ok_h]
        het_pos = het_pos[ok_h]
        het_tdp = het_tdp[ok_h]
        het_talt = het_talt[ok_h]
        het_ndp = het_ndp[ok_h]
    # Self-calibrated normal-mappability mask (excludes reference N-gaps, low-mappability arrays, and paralogous segdups)
    seg_acgt = np.zeros(n_segs, dtype=np.float64)
    seg_span = np.array([max(1.0, float(e0 - s0)) for _, s0, e0 in seg_meta], dtype=np.float64)
    seg_nreads = np.zeros(n_segs, dtype=np.float64)
    for sid_b, _ch, _s0, _e0, _tr, nr_b, _gc, ac_b in scan["depth_bins"]:
        seg_acgt[int(sid_b)] += float(ac_b)
        seg_nreads[int(sid_b)] += float(nr_b)
    acgt_frac = seg_acgt / seg_span
    mappable_seg = acgt_frac >= 0.95
    if normal_bam is not None and int(mappable_seg.sum()) >= 3:
        n_rate = seg_nreads / np.maximum(seg_acgt, 1.0)
        med_nr = float(np.median(n_rate[mappable_seg]))
        if med_nr > 0.0:
            mappable_seg &= (n_rate >= 0.50 * med_nr) & (n_rate <= 1.80 * med_nr)
    if het_seg.size >= 100 and n_segs >= 5:
        seg_scnt = np.bincount(het_seg, minlength=n_segs).astype(np.float64)
        dens = seg_scnt / (np.maximum(seg_acgt, 1.0) / 1e6)
        pos_dens = dens[(seg_scnt >= 30) & mappable_seg]
        if pos_dens.size >= 3:
            med_d = float(np.median(pos_dens))
            good_baf = mappable_seg & (seg_scnt >= 30) & (dens >= 0.35 * med_d) & (dens <= 1.80 * med_d)
        else:
            good_baf = mappable_seg & (seg_scnt >= 30)
        keep_h = good_baf[het_seg]
        het_seg = het_seg[keep_h]
        het_pos = het_pos[keep_h]
        het_tdp = het_tdp[keep_h]
        het_talt = het_talt[keep_h]
    seg_lrr, seg_w = _gc_correct_lrr(scan["depth_bins"], n_segs)
    if int(mappable_seg.sum()) >= 3:
        # Zero out LRR weight on unmappable/gap segments so only uniquely mappable sequence drives purity/ploidy
        seg_lrr = np.where(mappable_seg, seg_lrr, 0.0)
        seg_w = np.where(mappable_seg, seg_w, 0.0)

    pass_snv_indices = [i for i, r in enumerate(records) if r["filter"] == "PASS" and not r["is_indel"]]
    n_snvs_pass = len(pass_snv_indices)
    n_indels_pass = sum(1 for r in records if r["filter"] == "PASS" and r["is_indel"])

    purity = 0.0
    dna_frac = 0.0
    ploidy = 2.0
    is_wgd = False
    wgd_post = 0.0
    n_clones = 1
    clone_ccfs = [0.0]
    clone_weights = [1.0]
    n_maj = np.ones(n_segs, dtype=np.int32)
    n_min = np.ones(n_segs, dtype=np.int32)
    tot_cn = np.full(n_segs, 2, dtype=np.int32)
    seg_ccf = np.zeros(n_segs, dtype=np.float64)
    warnings: list[str] = list(fallback_warnings)
    cnv_converged = True
    cnv_cap_hit = False

    run_cnv = (normal_bam is not None) and (n_segs >= 3) and (int(het_seg.size) >= 50) and (int(scan["total_bp"]) >= 1_000_000)
    if run_cnv:
        if len({ch for ch, _, _ in seg_meta}) < 2:
            warnings.append("CNV/ploidy inferred on a single chromosome; multi-chromosome input is recommended for a genome-wide ploidy baseline.")
        snv_seg_a = np.array([records[i]["seg_id"] for i in pass_snv_indices], dtype=np.int32)
        snv_dp_a = np.array([records[i]["dp"] for i in pass_snv_indices], dtype=np.int32)
        snv_alt_a = np.array([records[i]["t_alt"] for i in pass_snv_indices], dtype=np.int32)
        snp_ps_a = None
        snp_ph_a = None
        if phased_map:
            ps_arr = np.zeros(het_seg.size, dtype=np.int64)
            ph_arr = np.zeros(het_seg.size, dtype=np.int8)
            matched_ph = 0
            for i_h in range(het_seg.size):
                ch_h = seg_meta[int(het_seg[i_h])][0]
                hit = phased_map.get((ch_h, int(het_pos[i_h])))
                if hit is not None:
                    ps_arr[i_h] = hit[0]
                    ph_arr[i_h] = hit[1]
                    matched_ph += 1
            if matched_ph >= 10:
                snp_ps_a = ps_arr
                snp_ph_a = ph_arr
        cnv = infer_cnv_ploidy(
            seg_lrr, seg_w, het_seg, het_tdp, het_talt,
            snp_ps=snp_ps_a, snp_phase=snp_ph_a,
            snv_seg=snv_seg_a, snv_dp_t=snv_dp_a, snv_alt_t=snv_alt_a,
            threads=max(1, int(threads)),
        )
        purity = float(cnv["purity"])
        dna_frac = float(cnv["dna_fraction"])
        ploidy = float(cnv["ploidy"])
        is_wgd = bool(cnv["is_wgd"])
        wgd_post = float(cnv["wgd_posterior"])
        n_clones = int(cnv["n_clones"])
        clone_ccfs = [float(x) for x in cnv["clone_ccfs"]]
        clone_weights = [float(x) for x in cnv["clone_weights"]]
        n_maj = np.asarray(cnv["n_major"], dtype=np.int32)
        n_min = np.asarray(cnv["n_minor"], dtype=np.int32)
        tot_cn = np.asarray(cnv["total_cn"], dtype=np.int32)
        seg_ccf = np.asarray(cnv["seg_ccf"], dtype=np.float64)
        cnv_converged = bool(cnv.get("diagnostics", {}).get("converged", True))
        cnv_cap_hit = bool(cnv.get("diagnostics", {}).get("cap_hit", False))
        for idx_k, rec_i in enumerate(pass_snv_indices):
            if idx_k < len(cnv["snv_ccf"]):
                records[rec_i]["ccf"] = float(cnv["snv_ccf"][idx_k])
                records[rec_i]["mult"] = int(cnv["snv_mult"][idx_k])
        if purity > 0.0:
            # Estimate CCF for PASS indels from their segment's copy number
            for r in records:
                if r["filter"] == "PASS" and r["is_indel"]:
                    sid = r["seg_id"]
                    denom = purity * float(tot_cn[sid]) + 2.0 * (1.0 - purity)
                    r["ccf"] = min(1.0, max(0.0, r["vaf"] * denom / max(purity, 1e-4)))

    # 6. Write outputs atomically
    out_p.mkdir(parents=True, exist_ok=True)
    vcf_text = build_vcf_v43(contigs, records)
    write_vcf_gz_atomic(out_p, vcf_text)

    # segments.tsv
    seg_lines = ["chrom\tstart\tend\tlog2_ratio\tbaf\tn_snps\tn_major\tn_minor\ttotal_cn\tccf\tis_loh"]
    for sid, (ch, s0, e0) in enumerate(seg_meta):
        mk = het_seg == sid
        ns = int(mk.sum())
        if ns > 0:
            v = het_talt[mk].astype(np.float64) / np.maximum(het_tdp[mk].astype(np.float64), 1.0)
            baf_s = float(np.median(np.maximum(v, 1.0 - v)))
        else:
            baf_s = 0.5
        is_loh = bool(n_min[sid] == 0 and n_maj[sid] >= 1)
        seg_lines.append(
            f"{ch}\t{s0}\t{e0}\t{seg_lrr[sid]:.5f}\t{baf_s:.5f}\t{ns}\t"
            f"{int(n_maj[sid])}\t{int(n_min[sid])}\t{int(tot_cn[sid])}\t{seg_ccf[sid]:.4f}\t{str(is_loh).lower()}"
        )
    atomic_write_bytes(out_p / "segments.tsv", ("\n".join(seg_lines) + "\n").encode("utf-8"))

    # summary.json (strict RFC 8259)
    ch_names = ["true_mol", "seq_err", "orient_f1r2", "orient_f2r1", "end_err", "map_err", "clip_err"]
    em_pi = ch_info.get("em_pi", [0.0] * 7)
    channel_summary = {
        "mean_eps_f1r2": round(float(np.mean(ch_info.get("eps_f1r2", [5e-4]))), 6),
        "mean_eps_f2r1": round(float(np.mean(ch_info.get("eps_f2r1", [5e-4]))), 6),
        "mean_kappa_sub": round(float(np.mean(ch_info.get("kappa_sub", [800.0]))), 2),
        "eps_ss": round(float(ch_info.get("eps_ss", 0.002)), 6),
        "eps_dup": float(f"{float(ch_info.get('eps_dup', 1e-6)):.3e}"),
        "bg_f1r2": round(float(ch_info.get("bg_f1r2", 0.5)), 4),
        "bg_fwd": round(float(ch_info.get("bg_fwd", 0.5)), 4),
        "pi_som": float(f"{float(ch_info.get('pi_som', 1.5e-6)):.3e}"),
        "pi_som_indel": float(f"{float(ch_info.get('pi_som_indel', 1.5e-6)):.3e}"),
        "vaf_alpha": round(float(ch_info.get("vaf_alpha", 0.7)), 4),
        "vaf_beta": round(float(ch_info.get("vaf_beta", 1.4)), 4),
        "callable_bp": int(scan.get("callable_bp", 0)),
        "em_channel_weights": {nm: round(float(em_pi[i]), 5) for i, nm in enumerate(ch_names) if i < len(em_pi)},
    }
    summary: dict[str, Any] = {
        "version": "0.1.0",
        "purity": round(purity, 5),
        "dna_fraction": round(dna_frac, 5),
        "ploidy": round(ploidy, 5),
        "is_wgd": bool(is_wgd),
        "wgd_posterior": round(wgd_post, 5),
        "tin_fraction": round(float(ch_info.get("tin_fraction", 0.0)), 6),
        "n_clones": int(n_clones),
        "clone_ccfs": [round(float(x), 4) for x in clone_ccfs],
        "clone_weights": [round(float(x), 4) for x in clone_weights],
        "duplex_detected": bool(ch_info.get("duplex_detected", False)),
        "phased_input": bool(phased_vcf is not None),
        "tumor_only": bool(normal_bam is None),
        "n_snvs_pass": int(n_snvs_pass),
        "n_indels_pass": int(n_indels_pass),
        "channel_summary": channel_summary,
        "diagnostics": {
            "converged": bool(scan.get("converged", True) and cnv_converged),
            "n_iter": int(scan.get("n_iter", 1)),
            "max_iter": 20,
            "cap_hit": bool((not scan.get("converged", True)) or cnv_cap_hit),
            "nan_count": 0,
            "inf_count": 0,
            "warnings": warnings,
        },
    }
    clean_summary, n_nan, n_inf = sanitize_json(summary)
    clean_summary["diagnostics"]["nan_count"] = n_nan
    clean_summary["diagnostics"]["inf_count"] = n_inf
    atomic_write_json(out_p / "summary.json", clean_summary)

    if verbose:
        print(f"[solvus] pass_snv={n_snvs_pass} pass_indel={n_indels_pass} purity={purity:.3f} ploidy={ploidy:.2f} tin={clean_summary['tin_fraction']:.4f}")
    return clean_summary
