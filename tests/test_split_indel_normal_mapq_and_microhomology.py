"""Regression tests for normal raw-MAPQ in split-read/realign, microhomology deletion realign, and large-insertion augmentation."""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _core

pytestmark = pytest.mark.filterwarnings("error")


def _balanced_flag(i: int) -> int:
    m = i % 4
    if m == 0:
        return 0x1 | 0x2 | 0x40 | 0x20  # R1 fwd (F1R2)
    if m == 1:
        return 0x1 | 0x2 | 0x80 | 0x10  # R2 rev (F1R2)
    if m == 2:
        return 0x1 | 0x2 | 0x40 | 0x10  # R1 rev (F2R1)
    return 0x1 | 0x2 | 0x80 | 0x20  # R2 fwd (F2R1)


def _write_bam(path: Path, hdr, reads: list):
    import pysam

    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))


def _parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for tok in info.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def _read_pass_calls(out_dir: Path) -> list[dict]:
    out = []
    with gzip.open(out_dir / "somatic.vcf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if p[6] == "PASS":
                out.append({"pos1": int(p[1]), "ref": p[3], "alt": p[4], "info": _parse_info(p[7])})
    return out


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_germline_indels_with_normal_as_eq_xs_not_called_somatic(tmp_path: Path):
    """Normal reads with raw MAPQ=40 and AS==XS must still provide germline evidence in scan_lclips and realign_bam."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(501)
    L = 30_000
    seq = "".join(rng.choice(list("ACGT"), size=L))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})

    p_del50 = 6_000
    p_del6 = 14_000
    p_ins40 = 22_000
    ins40 = "".join(rng.choice(list("ACGT"), size=40))

    def mk_bam(path: Path, is_tum: bool):
        reads = []
        # 1) Germline 50bp deletion via left soft-clips (normal has MAPQ=40, AS==XS)
        rbp50 = p_del50 + 1 + 50
        for i in range(40):
            st = p_del50 - 60 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"d50_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 160]
            a.query_qualities = pysam.qualitystring_to_array("I" * 160)
            a.mapping_quality = 60
            a.cigar = [(0, 160)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        for i in range(20):
            qseq = seq[p_del50 + 1 - 40 : p_del50 + 1] + seq[rbp50 : rbp50 + 110]
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"d50_alt_{i}"
            a.reference_id = 0
            a.reference_start = rbp50
            a.query_sequence = qseq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
            a.mapping_quality = 60 if is_tum else 40
            a.cigar = [(4, 40), (0, 110)]
            a.flag = _balanced_flag(i)
            if not is_tum:
                a.set_tag("AS", 110)
                a.set_tag("XS", 110)
            reads.append(a)

        # 2) Germline 6bp deletion (tumor CIGAR 6D, normal short 12S clip + MAPQ=40, AS==XS -> realign_bam path)
        for i in range(40):
            st = p_del6 - 60 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"d6_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 160]
            a.query_qualities = pysam.qualitystring_to_array("I" * 160)
            a.mapping_quality = 60
            a.cigar = [(0, 160)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        for i in range(18):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"d6_alt_{i}"
            a.reference_id = 0
            a.flag = _balanced_flag(i)
            if is_tum:
                st = p_del6 - 60
                qseq = seq[st : p_del6 + 1] + seq[p_del6 + 7 : p_del6 + 97]
                a.reference_start = st
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 60
                a.cigar = [(0, 61), (2, 6), (0, 90)]
            else:
                st = p_del6 - 80
                qseq = seq[st : p_del6 + 1] + seq[p_del6 + 7 : p_del6 + 19]
                a.reference_start = st
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 40
                a.cigar = [(0, 81), (4, 12)]
                a.set_tag("AS", 81)
                a.set_tag("XS", 81)
            reads.append(a)

        # 3) Germline 40bp insertion (tumor CIGAR 40I, normal left soft-clip + MAPQ=40, AS==XS)
        for i in range(40):
            st = p_ins40 - 60 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"i40_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 160]
            a.query_qualities = pysam.qualitystring_to_array("I" * 160)
            a.mapping_quality = 60
            a.cigar = [(0, 160)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        for i in range(20):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"i40_alt_{i}"
            a.reference_id = 0
            a.flag = _balanced_flag(i)
            if is_tum:
                st = p_ins40 - 60
                qseq = seq[st : p_ins40 + 1] + ins40 + seq[p_ins40 + 1 : p_ins40 + 61]
                a.reference_start = st
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 60
                a.cigar = [(0, 61), (1, 40), (0, 60)]
            else:
                qseq = seq[p_ins40 + 1 - 30 : p_ins40 + 1] + ins40 + seq[p_ins40 + 1 : p_ins40 + 91]
                a.reference_start = p_ins40 + 1
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 40
                a.cigar = [(4, 70), (0, 90)]
                a.set_tag("AS", 90)
                a.set_tag("XS", 90)
            reads.append(a)

        # 4) Positive-control true somatic 6bp deletion at pos 26000 (absent in normal; MUST PASS)
        p_som = 26_000
        for i in range(40):
            st = p_som - 50 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"som6_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 120]
            a.query_qualities = pysam.qualitystring_to_array("I" * 120)
            a.mapping_quality = 60
            a.cigar = [(0, 120)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        if is_tum:
            for i in range(12):
                st = p_som - 50 + (i % 6)
                pre = (p_som + 1) - st
                post = 120 - pre
                qseq = seq[st : p_som + 1] + seq[p_som + 7 : p_som + 7 + post]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"som6_alt_{i}"
                a.reference_id = 0
                a.reference_start = st
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 60
                a.cigar = [(0, pre), (2, 6), (0, post)]
                a.flag = _balanced_flag(i)
                reads.append(a)

        _write_bam(path, hdr, reads)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True)
    mk_bam(nb, False)
    out = tmp_path / "out"
    solvus.call_somatic(str(tb), str(fa), str(out), normal_bam=str(nb), region=f"chrT:1-{L}", threads=1)
    passes = _read_pass_calls(out)
    # Positive-control somatic 6bp deletion must PASS, while all 3 germline indels (with normal AS==XS) are vetoed
    assert len(passes) == 1, f"Expected only the somatic control call, got: {passes}"
    assert abs(passes[0]["pos1"] - 26_001) <= 10
    assert len(passes[0]["ref"]) - len(passes[0]["alt"]) == 6
    assert passes[0]["info"]["NAD"] == "0"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_somatic_microhomology_del_realign_and_large_ins_split_merge(tmp_path: Path):
    """20% VAF 50bp somatic deletion with 8bp microhomology must survive realignment,
    and 40bp somatic insertion must merge lone left-clipped reads with right-clipped reads.
    """
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(502)
    L = 26_000
    sl = list(rng.choice(list("ACGT"), size=L))

    # Plant 50bp deletion with 8bp exact microhomology at pos 8000
    del_pos = 8_000
    dlen = 50
    mh = list("ACGTGCAT")
    sl[del_pos + 1 : del_pos + 1 + len(mh)] = mh
    sl[del_pos + 1 + dlen : del_pos + 1 + dlen + len(mh)] = mh
    sl[del_pos] = "A"
    sl[del_pos + dlen] = "T"
    # Guarantee exact 8bp microhomology (force mismatch at +9 vs +59)
    sl[del_pos + 1 + len(mh)] = "C"
    sl[del_pos + 1 + dlen + len(mh)] = "G"

    # Plant 40bp insertion at pos 18000
    ins_pos = 18_000
    ins40 = "".join(rng.choice(list("ACGT"), size=40))

    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})

    def mk_bam(path: Path, is_tum: bool):
        reads = []
        # 1) 48 ref + 12 microhomology-shifted left-clipped alt reads (20% VAF)
        for i in range(48):
            st = del_pos - 60 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"mh_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 160]
            a.query_qualities = pysam.qualitystring_to_array("I" * 160)
            a.mapping_quality = 60
            a.cigar = [(0, 160)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        if is_tum:
            rbp_shifted = del_pos + 1 + dlen + len(mh)
            for i in range(12):
                qseq = seq[del_pos + 1 + len(mh) - 40 : del_pos + 1 + len(mh)] + seq[rbp_shifted : rbp_shifted + 110]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"mh_alt_{i}"
                a.reference_id = 0
                a.reference_start = rbp_shifted
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 60
                a.cigar = [(5, 10), (4, 40), (0, 110)] if i == 0 else [(4, 40), (0, 110)]
                a.flag = _balanced_flag(i)
                reads.append(a)

        # 2) 40 ref + 6 right-clipped + 1 lone left-clipped alt read for 40bp insertion
        for i in range(40):
            st = ins_pos - 60 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"ins_ref_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 160]
            a.query_qualities = pysam.qualitystring_to_array("I" * 160)
            a.mapping_quality = 60
            a.cigar = [(0, 160)]
            a.flag = _balanced_flag(i)
            reads.append(a)
        if is_tum:
            for i in range(6):
                st = ins_pos - 79
                qseq = seq[st : ins_pos + 1] + ins40 + seq[ins_pos + 1 : ins_pos + 31]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"ins_rclip_{i}"
                a.reference_id = 0
                a.reference_start = st
                a.query_sequence = qseq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                a.mapping_quality = 60
                a.cigar = [(0, 80), (4, 70)]
                a.flag = _balanced_flag(i)
                reads.append(a)
            # Single left-clipped read at ins_pos+1 (below lclip_cands >= 2 threshold; must be augmented!)
            qseq = seq[ins_pos + 1 - 30 : ins_pos + 1] + ins40 + seq[ins_pos + 1 : ins_pos + 91]
            a = pysam.AlignedSegment(hdr)
            a.query_name = "ins_lclip_lone"
            a.reference_id = 0
            a.reference_start = ins_pos + 1
            a.query_sequence = qseq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
            a.mapping_quality = 60
            a.cigar = [(4, 70), (0, 90)]
            a.flag = _balanced_flag(0)
            reads.append(a)

        _write_bam(path, hdr, reads)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True)
    mk_bam(nb, False)
    out = tmp_path / "out"
    solvus.call_somatic(str(tb), str(fa), str(out), normal_bam=str(nb), region=f"chrT:1-{L}", threads=1)
    passes = _read_pass_calls(out)

    del_hits = [c for c in passes if abs(c["pos1"] - (del_pos + 1)) <= 10 and len(c["ref"]) - len(c["alt"]) == dlen]
    ins_hits = [c for c in passes if abs(c["pos1"] - (ins_pos + 1)) <= 10 and len(c["alt"]) - len(c["ref"]) == 40]
    assert len(del_hits) == 1, f"Microhomology deletion was lost: {passes}"
    assert del_hits[0]["info"]["AD"] == "48,12", f"Expected all 12 microhomology del reads (AD=48,12), got {del_hits[0]['info']}"
    assert len(ins_hits) == 1, f"Split-read insertion was lost: {passes}"
    assert ins_hits[0]["info"]["AD"] == "40,7", f"Expected lone left-clip to merge (AD=40,7), got {ins_hits[0]['info']}"
