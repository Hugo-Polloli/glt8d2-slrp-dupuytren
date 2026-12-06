"""Reproduce all headline genetics, COJO, height-residual, proteomics, and scRNA-seq statistics.

Run from the release root:
    uv run python scripts/reproduce_all.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def ivw_fe(betas: list[float], ses: list[float]) -> tuple[float, float, float]:
    w = np.array([1.0 / (s * s) for s in ses], dtype=float)
    b = np.array(betas, dtype=float)
    b_meta = float(np.sum(w * b) / np.sum(w))
    se_meta = float(np.sqrt(1.0 / np.sum(w)))
    p_meta = float(2.0 * stats.norm.sf(abs(b_meta / se_meta)))
    return b_meta, se_meta, p_meta


def cojo_2snp(b1: float, se1: float, p1: float, b2: float, se2: float, p2: float, r: float) -> dict[str, float]:
    h1 = 2.0 * p1 * (1.0 - p1)
    h2 = 2.0 * p2 * (1.0 - p2)
    b1_c = (b1 - r * np.sqrt(h2 / h1) * b2) / (1.0 - r * r)
    se1_c = se1 / np.sqrt(1.0 - r * r)
    p1_c = float(2.0 * stats.norm.sf(abs(b1_c / se1_c)))
    b2_c = (b2 - r * np.sqrt(h1 / h2) * b1) / (1.0 - r * r)
    se2_c = se2 / np.sqrt(1.0 - r * r)
    p2_c = float(2.0 * stats.norm.sf(abs(b2_c / se2_c)))
    # Joint 2-df Wald chi2 under LD correlation r
    z = np.array([b1 / se1, b2 / se2])
    R = np.array([[1.0, r], [r, 1.0]])
    chi2_joint = float(z @ np.linalg.inv(R) @ z)
    p_joint = float(stats.chi2.sf(chi2_joint, df=2))
    return {
        "b1_c": b1_c, "se1_c": se1_c, "p1_c": p1_c,
        "b2_c": b2_c, "se2_c": se2_c, "p2_c": p2_c,
        "chi2_joint": chi2_joint, "p_joint": p_joint,
    }


def main() -> None:
    al = pd.read_csv(DATA / "glt8d2_allelic_series_3cohort.csv").set_index("variant")
    hmr = pd.read_csv(DATA / "height_bmi_dupuytren_mr.csv")
    phe = pd.read_csv(DATA / "y24c_proteome_phewas.csv")
    cis = pd.read_csv(DATA / "slrp_pathway_cis_mr_summary.csv")
    sc = pd.read_csv(DATA / "gse173252_glt8d2_slrp_trajectory.csv").set_index("gene")

    print("=" * 78)
    print("1. THREE-COHORT DUPUYTREN META-ANALYSIS (Riesmeijer + FinnGen R12 + MVP EUR)")
    print("=" * 78)
    meta_cache = {}
    for var in ["12_104015054_T_C", "12_104021466_C_T", "12_91104254_G_A", "12_104015016_C_T", "12_103753429_A_G"]:
        row = al.loc[var]
        bs, ses = [], []
        for c in ["DUP_Riesmeijer", "DUP_FinnGenR12", "DUP_MVP_EUR"]:
            if pd.notna(row[f"b_{c}"]) and pd.notna(row[f"se_{c}"]):
                bs.append(float(row[f"b_{c}"]))
                ses.append(float(row[f"se_{c}"]))
        bm, sem, pm = ivw_fe(bs, ses)
        meta_cache[var] = (bm, sem, pm)
        fs_str = f"FS={row['b_FrozenShoulder_FG']:+.4f} (p={row['p_FrozenShoulder_FG']:.2e})" if pd.notna(row["b_FrozenShoulder_FG"]) else "FS=NA"
        cts_str = f"CTS={row['b_CTS_FinnGenR12']:+.4f} (p={row['p_CTS_FinnGenR12']:.2e})" if pd.notna(row["b_CTS_FinnGenR12"]) else "CTS=NA"
        print(f"{row['rsid']:12s} | {var:16s} | DUP_Meta b={bm:+.4f} (SE={sem:.4f}, OR={np.exp(bm):.3f}, p={pm:.2e}) | {fs_str} | {cts_str}")

    print("\n" + "=" * 78)
    print("2. EXACT 2-SNP GCTA-COJO CONDITIONAL ANALYSIS (Y24C vs rs11553764)")
    print("=" * 78)
    b1, se1, _ = meta_cache["12_104015054_T_C"]
    b2, se2, _ = meta_cache["12_104021466_C_T"]
    p1_dup = float(np.mean([al.loc["12_104015054_T_C", f"eaf_DUP_{c}"] for c in ["Riesmeijer", "FinnGenR12", "MVP_EUR"]]))
    p2_dup = float(np.mean([al.loc["12_104021466_C_T", f"eaf_DUP_{c}"] for c in ["Riesmeijer", "FinnGenR12", "MVP_EUR"]]))
    r_max_dup = float(np.sqrt((p1_dup * (1.0 - p2_dup)) / (p2_dup * (1.0 - p1_dup))))

    for label, r in [("Unconditional (r=0.00)", 0.0), ("1000G EUR ceiling (r=+0.10, r2=0.01)", 0.10), (f"Math ceiling D'=+1 (r={r_max_dup:+.3f})", r_max_dup)]:
        res = cojo_2snp(b1, se1, p1_dup, b2, se2, p2_dup, r)
        print(
            f"DUP Meta | {label:38s} | Y24C|comm={res['b1_c']:+.4f} (p={res['p1_c']:.2e}) | "
            f"comm|Y24C={res['b2_c']:+.4f} (p={res['p2_c']:.2e}) | p_joint={res['p_joint']:.2e}"
        )

    omd1 = phe[(phe["variant"] == "12_104015054_T_C") & (phe["study_id"] == "UKB_PPP_EUR_OMD")].iloc[0]
    omd2 = phe[(phe["variant"] == "12_104021466_C_T") & (phe["study_id"] == "UKB_PPP_EUR_OMD")].iloc[0]
    r_max_omd = float(np.sqrt((omd1["eaf"] * (1.0 - omd2["eaf"])) / (omd2["eaf"] * (1.0 - omd1["eaf"]))))
    for label, r in [("Unconditional (r=0.00)", 0.0), ("1000G EUR ceiling (r=+0.10, r2=0.01)", 0.10), (f"Math ceiling D'=+1 (r={r_max_omd:+.3f})", r_max_omd)]:
        res = cojo_2snp(omd1["beta"], omd1["se"], omd1["eaf"], omd2["beta"], omd2["se"], omd2["eaf"], r)
        print(
            f"UKB OMD  | {label:38s} | Y24C|comm={res['b1_c']:+.4f} (p={res['p1_c']:.2e}) | "
            f"comm|Y24C={res['b2_c']:+.4f} (p={res['p2_c']:.2e}) | p_joint={res['p_joint']:.2e}"
        )

    print("\n" + "=" * 78)
    print("3. HEIGHT & BMI MR + HEIGHT-ADJUSTED RESIDUAL KILL TEST")
    print("=" * 78)
    for exp, out in [
        ("Height_Yengo2022", "DUP_3Cohort_Meta"),
        ("Height_Yengo2022", "CTS_FinnGenR12"),
        ("Height_Yengo2022", "FrozenShoulder_FG"),
        ("BMI_Huang2022", "DUP_Riesmeijer"),
        ("BMI_Huang2022", "DUP_MVP_EUR"),
        ("BMI_Huang2022", "CTS_FinnGenR12"),
    ]:
        r = hmr[(hmr["exposure"] == exp) & (hmr["outcome"] == out)].iloc[0]
        print(f"{exp:18s} -> {out:18s} | n={int(r['n_ivs']):4d} | b_IVW={r['b_ivw']:+.4f} (OR={r['or_ivw']:.3f}, p_RE={r['p_ivw_re']:.2e})")

    h_yengo = hmr[(hmr["exposure"] == "Height_Yengo2022") & (hmr["outcome"] == "DUP_3Cohort_Meta")].iloc[0]
    h_fg = hmr[(hmr["exposure"] == "Height_FG_R12") & (hmr["outcome"] == "DUP_FinnGenR12")].iloc[0]

    for vname, var, study_h, slope_row, slope_lbl in [
        ("GLT8D2 Y24C", "12_104015054_T_C", "GCST90691864", h_yengo, "Yengo2022_Meta"),
        ("GLT8D2 Y24C", "12_104015054_T_C", "FINNGEN_R12_HEIGHT_IRN", h_yengo, "Yengo2022_Meta"),
        ("LUM R310C", "12_91104254_G_A", "FINNGEN_R12_HEIGHT_IRN", h_yengo, "Yengo2022_Meta"),
        ("LUM R310C", "12_91104254_G_A", "FINNGEN_R12_HEIGHT_IRN", h_fg, "FG_Height_IRN"),
    ]:
        hr = phe[(phe["variant"] == var) & (phe["study_id"] == study_h)].iloc[0]
        b_dd, se_dd, _ = meta_cache[var]
        b_exp = hr["beta"] * slope_row["b_ivw"]
        se_exp = float(np.sqrt((hr["beta"] * slope_row["se_ivw_re"]) ** 2 + (slope_row["b_ivw"] * hr["se"]) ** 2))
        resid = b_dd - b_exp
        se_resid = float(np.sqrt(se_dd ** 2 + se_exp ** 2))
        z_res = resid / se_resid
        p_res = float(2.0 * stats.norm.sf(abs(z_res)))
        print(
            f"{vname:11s} vs {study_h:22s} ({slope_lbl:14s}) | exp={b_exp:+.5f}, obs={b_dd:+.4f} "
            f"({b_dd/b_exp:4.1f}x) | resid_Z={z_res:+.2f}, resid_p={p_res:.2e}"
        )

    print("\n" + "=" * 78)
    print("4. PATHWAY CIS-MR (TOP HITS & NULL CONTROLS) + GSE173252 SINGLE-CELL")
    print("=" * 78)
    for exp in [
        "GLT8D2|eqtl|GTEx-v10|CL_0000057",
        "GLT8D2|pqtl|UKB_PPP_EUR|UBERON_0001969",
        "TPST2|eqtl|GTEx-v10|CL_0000057",
        "SPPL3|eqtl|GTEx-v10|CL_0000057",
        "CHST6|eqtl|GTEx-v10|CL_0000057",
        "B3GNT7|pqtl|UKB_PPP_EUR|UBERON_0001969",
    ]:
        r = cis[cis["exposure"] == exp].iloc[0]
        print(f"{exp:40s} | b_DUP_Meta={r['b_DUP_Meta']:+.4f} (p={r['p_DUP_Meta']:.2e}) | CTS p={r['p_CTS_FinnGenR12']:.3f}")

    print("\nGSE173252 mesenchymal induction & DD_Myofib co-expression:")
    for g in ["GLT8D2", "GLT8D1", "TPST2", "SPPL3", "LUM", "OMD", "FMOD"]:
        r = sc.loc[g]
        co_str = f"coexpr OR={r['coexpr_or_ddmyo']:.2f}" if pd.notna(r["coexpr_or_ddmyo"]) else "-"
        rp_str = f"resid_p={r['coexpr_resid_p_ddmyo']:.2e}" if pd.notna(r["coexpr_resid_p_ddmyo"]) else "-"
        print(
            f"  {g:7s} | SF_Fib={r['sf_fib_pct']:4.1f}% -> DD_Myofib={r['dd_myofib_pct']:4.1f}% "
            f"(lfc={r['myofib_vs_sffib_lfc']:+.3f}, padj={r['myofib_vs_sffib_padj']:.4f}) | {co_str:14s} | {rp_str}"
        )


if __name__ == "__main__":
    main()
