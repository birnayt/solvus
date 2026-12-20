"""Single-cell allele-specific CNV inference via variational Student-t + ARD + phased allele model."""
from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
from scipy.special import gammaln, logsumexp


def _chrom_sort_key(ch: str) -> tuple[int, str]:
    s = str(ch)
    m = re.match(r"^(?:chr)?(\d+)$", s, re.I)
    if m:
        return (int(m.group(1)), s)
    return (1000, s)


def _student_t_loc_em(y: np.ndarray, sigma: float, nu: float = 3.0, n_iter: int = 20) -> tuple[float, float, np.ndarray]:
    """Variational EM for 1D Student-t location with fixed robust scale sigma (downweights focal DE bursts)."""
    if y.size == 0:
        return 0.0, 1.0, np.empty(0, dtype=np.float64)
    s2 = max(sigma * sigma, 1e-4)
    mu = float(np.median(y))
    u = np.ones_like(y, dtype=np.float64)
    for _ in range(n_iter):
        u = (nu + 1.0) / (nu + ((y - mu) ** 2) / s2)
        new_mu = float(np.sum(u * y) / max(float(np.sum(u)), 1e-9))
        if abs(new_mu - mu) < 1e-6:
            mu = new_mu
            break
        mu = new_mu
    var_mu = s2 / max(float(np.sum(u)), 1.0)
    return mu, var_mu, u


def _log_betabinom_vec(k: np.ndarray, n: np.ndarray, a: float, b: float) -> float:
    comb = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
    t1 = gammaln(k + a) - gammaln(a)
    t2 = gammaln(n - k + b) - gammaln(b)
    t3 = gammaln(n + a + b) - gammaln(a + b)
    return float(np.sum(comb + t1 + t2 - t3))


def _choose_cn_state(lam: float, p_maj: float | None, call_type: str) -> list[int]:
    if call_type == "cnloh":
        return [2, 0]
    if call_type == "loss":
        return [1, 0]
    cands = [[2, 1], [2, 2], [3, 1], [3, 2], [4, 1], [4, 2]]
    best = [2, 1]
    best_d = 1e9
    lfc = math.log2(max(lam, 0.1))
    for na, nb in cands:
        cn = na + nb
        d = (math.log2(cn / 2.0) - lfc) ** 2
        if p_maj is not None:
            d += 4.0 * ((na / float(cn)) - p_maj) ** 2
        if d < best_d:
            best_d = d
            best = [na, nb]
    return best


def call_sc_cnv(
    X_query: np.ndarray,
    X_ref: np.ndarray,
    gene_chr: np.ndarray,
    gene_pos: np.ndarray,
    *,
    allele_chr: np.ndarray | None = None,
    allele_dp: np.ndarray | None = None,
    allele_alt: np.ndarray | None = None,
    ref_clusters: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Infer chromosome-level and per-cell CNVs via robust variational ARD + phased allele balance."""
    del threads
    Xq = np.asarray(X_query, dtype=np.float64)
    Xr = np.asarray(X_ref, dtype=np.float64)
    gchr = np.asarray(gene_chr, dtype=str).ravel()
    gpos = np.asarray(gene_pos, dtype=np.float64).ravel()
    if not (np.all(np.isfinite(Xq)) and np.all(np.isfinite(Xr)) and np.all(np.isfinite(gpos))):
        raise ValueError("Non-finite value (NaN/Inf) in call_sc_cnv input arrays")
    if np.any(Xq < 0.0) or np.any(Xr < 0.0):
        raise ValueError("Negative count value in X_query or X_ref")
    nq, G = Xq.shape
    nr = Xr.shape[0]
    if nq == 0 or nr == 0 or G == 0:
        return {
            "calls": [],
            "cell_aneuploid": np.zeros(nq, dtype=bool),
            "cell_posterior": np.zeros(nq, dtype=np.float64),
            "chrom_scores": {},
            "diagnostics": {"converged": True, "nan_count": 0, "inf_count": 0, "cap_hit": False, "warnings": ["empty_input"]},
        }

    # Strictly cell-permutation-invariant library-size normalization
    lq = np.maximum(Xq.sum(axis=1, keepdims=True), 1.0)
    lr = np.maximum(Xr.sum(axis=1, keepdims=True), 1.0)
    Xq_n = (Xq / lq) * 1e4
    Xr_n = (Xr / lr) * 1e4
    mq = Xq_n.mean(axis=0)
    mr = Xr_n.mean(axis=0)

    keep = (mr > 0.1) & (mq > 0.1) & np.isfinite(mr) & np.isfinite(mq)
    if int(keep.sum()) < 200:
        keep = ((mr > 0.02) | (mq > 0.02)) & np.isfinite(mr) & np.isfinite(mq)

    # Optional reference-cluster variance downweighting of highly lineage-specific genes
    gene_extra_var = np.zeros(G, dtype=np.float64)
    if ref_clusters is not None:
        rc = np.asarray(ref_clusters).ravel()
        uniq_c = np.unique(rc)
        if uniq_c.size >= 2:
            c_means = []
            for uc in uniq_c:
                mk = rc == uc
                if int(mk.sum()) >= 5:
                    c_means.append(np.log2(Xr_n[mk].mean(axis=0) + 0.1))
            if len(c_means) >= 2:
                gene_extra_var = np.var(np.vstack(c_means), axis=0)

    pseudo = 0.1
    lfc = np.log2((mq + pseudo) / (mr + pseudo))

    chroms = sorted(set(gchr.tolist()), key=_chrom_sort_key)
    if allele_chr is not None:
        achr = np.asarray(allele_chr, dtype=str).ravel()
        adp = np.asarray(allele_dp, dtype=np.float64) if allele_dp is not None else None
        aalt = np.asarray(allele_alt, dtype=np.float64) if allele_alt is not None else None
        if (adp is not None and not np.all(np.isfinite(adp))) or (aalt is not None and not np.all(np.isfinite(aalt))):
            raise ValueError("Non-finite value (NaN/Inf) in allele_dp or allele_alt")
        if (adp is not None and np.any(adp < 0.0)) or (aalt is not None and np.any(aalt < 0.0)):
            raise ValueError("Negative count value in allele_dp or allele_alt")
        if adp is not None and aalt is not None and np.any(aalt > adp):
            raise ValueError("allele_alt exceeds allele_dp")
        for c in set(achr.tolist()):
            if c not in chroms:
                chroms.append(c)
        chroms.sort(key=_chrom_sort_key)
    else:
        achr, adp, aalt = None, None, None

    # Robust pooled within-chromosome gene dispersion (MAD)
    chr_mads: list[float] = []
    chr_meds: list[float] = []
    chr_gene_idx: dict[str, np.ndarray] = {}
    for ch in chroms:
        idx = np.where((gchr == ch) & keep)[0]
        if idx.size > 0:
            ord_g = np.lexsort((idx, gpos[idx]))
            idx = idx[ord_g]
        chr_gene_idx[ch] = idx
        if idx.size >= 15:
            v = lfc[idx]
            med = float(np.median(v))
            mad = float(np.median(np.abs(v - med))) * 1.4826
            chr_meds.append(med)
            if mad > 1e-4:
                chr_mads.append(mad)

    sigma_gene = float(np.median(chr_mads)) if chr_mads else 0.25
    sigma_gene = max(sigma_gene, 0.05)
    base_med = float(np.median(chr_meds)) if chr_meds else 0.0
    lfc_c = lfc - base_med

    # Variational Student-t location EM per chromosome (downweights focal lineage DE bursts)
    mu_map: dict[str, float] = {}
    var_map: dict[str, float] = {}
    u_weights = np.zeros(G, dtype=np.float64)
    expr_chroms: list[str] = []
    for ch in chroms:
        idx = chr_gene_idx[ch]
        if idx.size < 10:
            mu_map[ch] = 0.0
            var_map[ch] = 1.0
            continue
        mu_c, var_c, u_c = _student_t_loc_em(lfc_c[idx], sigma_gene, nu=3.0)
        if ref_clusters is not None:
            u_c = u_c * (sigma_gene ** 2) / (sigma_gene ** 2 + gene_extra_var[idx])
            usum = max(float(np.sum(u_c)), 1e-9)
            mu_c = float(np.sum(u_c * lfc_c[idx]) / usum)
            var_c = (sigma_gene ** 2) / max(usum, 1.0)
        mu_map[ch] = mu_c
        var_map[ch] = var_c
        u_weights[idx] = u_c
        expr_chroms.append(ch)

    # Spike-and-slab variational ARD across chromosomes (absorbs cross-lineage chromosome covariance)
    post_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    stat_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    if len(expr_chroms) >= 4:
        mus = np.array([mu_map[c] for c in expr_chroms], dtype=np.float64)
        vs = np.array([var_map[c] for c in expr_chroms], dtype=np.float64)
        med_mu = float(np.median(mus))
        mad_chr = float(np.median(np.abs(mus - med_mu))) * 1.4826
        tau_prior = 0.14 * sigma_gene
        tau_c = min(mad_chr, 0.25 * sigma_gene)
        tau0 = max(0.008, math.sqrt(0.7 * (tau_c ** 2) + 0.3 * (tau_prior ** 2)))
        tau_slab = 0.45
        pi_cna = 0.12
        r_c = np.full(len(expr_chroms), pi_cna, dtype=np.float64)
        dip_center = med_mu
        for _ in range(25):
            mc = mus - dip_center
            v0 = vs + tau0 ** 2
            v1 = vs + tau0 ** 2 + tau_slab ** 2
            ll0 = -0.5 * (np.log(v0) + (mc ** 2) / v0) + math.log(max(1.0 - pi_cna, 1e-6))
            ll1 = -0.5 * (np.log(v1) + (mc ** 2) / v1) + math.log(max(pi_cna, 1e-6))
            r_new = np.exp(ll1 - np.logaddexp(ll0, ll1))
            w_dip = np.maximum(1.0 - r_new, 1e-6)
            dip_center = float(np.sum(w_dip * mus) / np.sum(w_dip))
            mc = mus - dip_center
            res_dip = float(np.sum(w_dip * np.maximum(0.0, mc ** 2 - vs)))
            n_dip = float(np.sum(w_dip))
            tau0_sq = (4.0 * (tau_prior ** 2) + res_dip) / (4.0 + n_dip)
            tau0 = math.sqrt(float(np.clip(tau0_sq, 0.008 ** 2, (0.28 * sigma_gene) ** 2)))
            n_alt = float(np.sum(r_new))
            if n_alt > 0.5:
                s_alt = float(np.sum(r_new * (mc ** 2)))
                tau_slab = math.sqrt(float(np.clip((1.0 * 0.40 ** 2 + s_alt) / (1.0 + n_alt), 0.18 ** 2, 1.5 ** 2)))
            pi_cna = float(np.clip((n_alt + 1.0) / (len(expr_chroms) + 10.0), 0.02, 0.65))
            if float(np.max(np.abs(r_new - r_c))) < 1e-6:
                r_c = r_new
                break
            r_c = r_new

        mc_final = mus - dip_center
        se_final = np.sqrt(vs + tau0 ** 2)
        for i, ch in enumerate(expr_chroms):
            mu_map[ch] = float(mc_final[i])
            stat_expr_map[ch] = float(mc_final[i] / se_final[i])
            post_expr_map[ch] = float(r_c[i])

    # Phased allele Beta-Binomial model (recovers CN-LOH and low-fold-change imbalance)
    baf_dev_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    post_al_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    al_p_hat_map: dict[str, float] = {ch: 0.5 for ch in chroms}
    if achr is not None and adp is not None and aalt is not None and adp.size > 0:
        snp_dp_tot = adp.sum(axis=0)
        snp_alt_tot = aalt.sum(axis=0)
        rho_al_list: list[float] = []
        for ch in chroms:
            mk = (achr == ch) & (snp_dp_tot >= 10)
            if int(mk.sum()) < 10:
                continue
            d = snp_dp_tot[mk]
            k = np.clip(snp_alt_tot[mk], 0, d)
            pm = float(np.clip(k.sum() / d.sum(), 0.05, 0.95))
            f = k / d
            obs_v = float(np.mean((f - pm) ** 2))
            exp_v = pm * (1.0 - pm) * float(np.mean(1.0 / d))
            rho_al_list.append((obs_v - exp_v) / max(1e-6, pm * (1.0 - pm)))
        med_ra = float(np.median(rho_al_list)) if rho_al_list else 0.0
        kap_sc = 1e5 if med_ra <= 1e-3 else float(np.clip((1.0 - min(med_ra, 0.2)) / min(med_ra, 0.2), 20.0, 1e5))
        p_al_grid = np.linspace(0.05, 0.95, 37)
        for ch in chroms:
            mk = (achr == ch) & (snp_dp_tot > 0)
            if int(mk.sum()) < 5:
                continue
            d = snp_dp_tot[mk]
            k = np.clip(snp_alt_tot[mk], 0, d)
            if float(d.sum()) < 50:
                continue
            phat = float(k.sum() / d.sum())
            al_p_hat_map[ch] = phat
            baf_dev_map[ch] = abs(phat - 0.5)
            ll0 = _log_betabinom_vec(k, d, 0.5 * kap_sc, 0.5 * kap_sc)
            lls = np.array([_log_betabinom_vec(k, d, p * kap_sc, (1.0 - p) * kap_sc) for p in p_al_grid], dtype=np.float64)
            ll1 = float(logsumexp(lls) - math.log(len(p_al_grid)))
            lbf = ll1 - ll0
            lo = lbf + math.log(0.05 / 0.95)
            post_al_map[ch] = float(1.0 / (1.0 + math.exp(-max(-700.0, min(700.0, lo)))))

    # Jointly classify chromosomes
    raw_calls: list[dict[str, Any]] = []
    chrom_scores: dict[str, dict[str, Any]] = {}
    for ch in chroms:
        pe = post_expr_map[ch]
        pa = post_al_map[ch]
        mu = mu_map[ch]
        bd = baf_dev_map[ch]
        call_type = "diploid"
        p_joint = max(pe, pa)
        if pe >= 0.95 and abs(mu) >= 0.08:
            call_type = "gain" if mu > 0 else "loss"
        elif pa >= 0.95 and bd >= 0.04:
            if pe >= 0.50 and mu >= 0.12:
                call_type = "gain"
            elif pe >= 0.50 and mu <= -0.12:
                call_type = "loss"
            else:
                call_type = "cnloh"
        chrom_scores[ch] = {
            "log2_fc": round(float(mu), 5),
            "baf_dev": round(float(bd), 5),
            "stat": round(float(stat_expr_map[ch]), 4),
            "posterior": round(float(p_joint), 6),
            "call": call_type,
        }
        if call_type != "diploid":
            raw_calls.append({
                "chrom": ch,
                "type": call_type,
                "state": [2, 1] if call_type == "gain" else ([1, 0] if call_type == "loss" else [2, 0]),
                "log2_fc": float(mu),
                "baf_dev": float(bd),
                "posterior": float(p_joint),
                "cell_fraction": 0.0,
            })

    if not raw_calls:
        return {
            "calls": [],
            "cell_aneuploid": np.zeros(nq, dtype=bool),
            "cell_posterior": np.zeros(nq, dtype=np.float64),
            "chrom_scores": chrom_scores,
            "diagnostics": {
                "converged": True, "nan_count": 0, "inf_count": 0, "cap_hit": False,
                "warnings": [], "sigma_gene": round(sigma_gene, 4),
            },
        }

    # Per-cell 2-component variational EM (diploid vs aneuploid)
    alt_expr_chrs = [c["chrom"] for c in raw_calls if c["type"] in ("gain", "loss")]
    alt_al_chrs = [c["chrom"] for c in raw_calls if post_al_map[c["chrom"]] >= 0.90]
    dip_chrs = [ch for ch in expr_chroms if chrom_scores[ch]["call"] == "diploid"]
    if not dip_chrs:
        dip_chrs = expr_chroms

    dip_mask = np.isin(gchr, dip_chrs) & (u_weights > 0)
    ref_dip_tot = max(float((mr[dip_mask] * u_weights[dip_mask]).sum()), 1e-6)
    raw_dip = np.maximum((Xq[:, dip_mask] * u_weights[dip_mask][None, :]).sum(axis=1), 1.0)

    obs_e = []
    exp_e0 = []
    lam_init = []
    for ch in alt_expr_chrs:
        idx = chr_gene_idx[ch]
        wg = u_weights[idx]
        obs_c = (Xq[:, idx] * wg[None, :]).sum(axis=1)
        ref_ratio = max(float((mr[idx] * wg).sum()) / ref_dip_tot, 1e-6)
        e0 = np.maximum(raw_dip * ref_ratio, 0.5)
        obs_e.append(obs_c)
        exp_e0.append(e0)
        mu = mu_map[ch]
        lam_init.append(float(np.clip(2.0 ** (mu / 0.5), 0.35, 3.5)))
    obs_e_arr = np.vstack(obs_e) if obs_e else np.empty((0, nq))
    exp_e0_arr = np.vstack(exp_e0) if exp_e0 else np.empty((0, nq))
    lam = np.array(lam_init, dtype=np.float64)

    obs_adp = []
    obs_aalt = []
    p1_init = []
    if achr is not None and adp is not None and aalt is not None:
        for ch in alt_al_chrs:
            mk = achr == ch
            d_c = adp[:, mk].sum(axis=1)
            k_c = np.clip(aalt[:, mk].sum(axis=1), 0.0, d_c)
            obs_adp.append(d_c)
            obs_aalt.append(k_c)
            ph = al_p_hat_map[ch]
            p1_init.append(float(np.clip(0.5 + 1.8 * (ph - 0.5), 0.02, 0.98)))
    adp_arr = np.vstack(obs_adp) if obs_adp else np.empty((0, nq))
    aalt_arr = np.vstack(obs_aalt) if obs_aalt else np.empty((0, nq))
    p1 = np.array(p1_init, dtype=np.float64)

    r_nb = 12.0

    def _nb_ll(y: np.ndarray, mu: np.ndarray) -> np.ndarray:
        mc = np.maximum(mu, 1e-4)
        return r_nb * np.log(r_nb / (r_nb + mc)) + y * np.log(mc / (r_nb + mc))

    pi_a = 0.5
    resp = np.full(nq, 0.5, dtype=np.float64)
    conv_em = False
    for _ in range(50):
        ll0 = np.full(nq, math.log(max(1.0 - pi_a, 1e-6)), dtype=np.float64)
        ll1 = np.full(nq, math.log(max(pi_a, 1e-6)), dtype=np.float64)
        for ci in range(len(alt_expr_chrs)):
            ll0 += _nb_ll(obs_e_arr[ci], exp_e0_arr[ci])
            ll1 += _nb_ll(obs_e_arr[ci], exp_e0_arr[ci] * lam[ci])
        for ci in range(len(alt_al_chrs)):
            d_c = adp_arr[ci]
            k_c = aalt_arr[ci]
            ll0 += k_c * math.log(0.5) + (d_c - k_c) * math.log(0.5)
            pc = float(np.clip(p1[ci], 0.01, 0.99))
            ll1 += k_c * math.log(pc) + (d_c - k_c) * math.log1p(-pc)
        r_new = np.exp(ll1 - np.logaddexp(ll0, ll1))
        pi_new = float(np.clip(r_new.mean(), 0.02, 0.99))
        for ci in range(len(alt_expr_chrs)):
            num = float(np.sum(r_new * obs_e_arr[ci])) + 1.0
            den = float(np.sum(r_new * exp_e0_arr[ci])) + 1.0
            raw_lam = num / den
            if mu_map[alt_expr_chrs[ci]] > 0:
                lam[ci] = float(np.clip(raw_lam, 1.10, 4.0))
            else:
                lam[ci] = float(np.clip(raw_lam, 0.25, 0.90))
        for ci in range(len(alt_al_chrs)):
            num = float(np.sum(r_new * aalt_arr[ci])) + 0.5
            den = float(np.sum(r_new * adp_arr[ci])) + 1.0
            p1[ci] = float(np.clip(num / den, 0.01, 0.99))
        if float(np.max(np.abs(r_new - resp))) < 1e-5:
            resp = r_new
            pi_a = pi_new
            conv_em = True
            break
        resp = r_new
        pi_a = pi_new

    lam_by_chr = {ch: float(lam[i]) for i, ch in enumerate(alt_expr_chrs)}
    p1_by_chr = {ch: max(float(p1[i]), 1.0 - float(p1[i])) for i, ch in enumerate(alt_al_chrs)}
    for c in raw_calls:
        ch = c["chrom"]
        c["cell_fraction"] = round(float(pi_a), 4)
        c["log2_fc"] = round(float(c["log2_fc"]), 5)
        c["baf_dev"] = round(float(c["baf_dev"]), 5)
        c["posterior"] = round(float(c["posterior"]), 6)
        c["state"] = _choose_cn_state(lam_by_chr.get(ch, 1.0), p1_by_chr.get(ch), c["type"])

    return {
        "calls": raw_calls,
        "cell_aneuploid": (resp >= 0.5).astype(bool),
        "cell_posterior": resp.astype(np.float64),
        "chrom_scores": chrom_scores,
        "diagnostics": {
            "converged": bool(conv_em), "nan_count": 0, "inf_count": 0, "cap_hit": bool(not conv_em),
            "warnings": [], "sigma_gene": round(sigma_gene, 4),
        },
    }
