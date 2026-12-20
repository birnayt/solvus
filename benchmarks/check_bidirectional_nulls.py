#!/usr/bin/env python3
"""Run SOLVUS on every normal-vs-normal pair in both orders (A vs B and B vs A)
and report exact purity, ploidy, is_wgd, and dll_null.

Usage:
    python3 benchmarks/check_bidirectional_nulls.py --manifest pairs.json --ref GRCh38.fa --out bidir.json --threads 8

Manifest JSON shape:
    [{"name": "pair1", "bam_a": "N1.bam", "bam_b": "N2.bam", "region": "chr22:20000001-35000000", "regions_bed": null}]
"""
import argparse, json, sys, tempfile
from pathlib import Path
import solvus, solvus.somatic as smod


def run_one(tbam: str, nbam: str, ref: str, region: str | None, bed: str | None, threads: int) -> dict:
    dll, thr = None, None
    orig = smod._infer_cnv_ploidy_impl

    def _hook(*args, **kwargs):
        nonlocal dll, thr
        res = orig(*args, **kwargs)
        dll, thr = res.get("dll_null"), res.get("bic_thresh")
        return res

    smod._infer_cnv_ploidy_impl = _hook
    try:
        with tempfile.TemporaryDirectory() as td:
            sm = solvus.call_somatic(tbam, ref, td, normal_bam=nbam, region=region, regions_bed=bed, threads=threads)
    finally:
        smod._infer_cnv_ploidy_impl = orig
    return {
        "purity": float(sm["purity"]),
        "ploidy": float(sm["ploidy"]),
        "is_wgd": bool(sm["is_wgd"]),
        "wgd_posterior": float(sm["wgd_posterior"]),
        "dll_null": None if dll is None else round(float(dll), 3),
        "bic_thresh": None if thr is None else round(float(thr), 3),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    pairs = json.loads(Path(args.manifest).read_text())
    rows = []
    n_fp = 0
    for item in pairs:
        for ori, tb, nb in [("fwd", item["bam_a"], item["bam_b"]), ("rev", item["bam_b"], item["bam_a"])]:
            res = run_one(tb, nb, args.ref, item.get("region"), item.get("regions_bed"), args.threads)
            row = {"name": item["name"], "orientation": ori, "tumor_arg": tb, "normal_arg": nb, **res}
            rows.append(row)
            if res["purity"] > 0.0 or res["is_wgd"]:
                n_fp += 1
            print(f"{item['name']:24s} {ori}: purity={res['purity']:.5f} ploidy={res['ploidy']:.3f} is_wgd={res['is_wgd']} dll={res['dll_null']}")
    Path(args.out).write_text(json.dumps({"version": solvus.__version__, "n_runs": len(rows), "n_false_calls": n_fp, "rows": rows}, indent=2) + "\n")
    return 1 if n_fp > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
