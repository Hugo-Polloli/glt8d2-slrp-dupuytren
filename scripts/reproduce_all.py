"""Reproduce all headline genetics, 2-SNP conditional sensitivity, height-residual, proteomics, and scRNA-seq statistics.

Note on cohort independence: Riesmeijer 2024 (GCST90301252, n=11,320 cases) includes FinnGen R6.
To avoid double-counting overlapping FinnGen participants, this script computes strictly
non-overlapping fixed-effect meta-analyses:
  - Primary non-overlapping pair A: FinnGen R12 (6,766) + MVP EUR (7,037) = 13,803 cases
  - Secondary non-overlapping pair B: Riesmeijer 2024 (11,320) + MVP EUR (7,037) = 18,357 cases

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


def conditional_2snp(b1: float, se1: float, p1: float, b2: float, se2: float, p2: float, r: float) -> dict[str, float]:
    """Analytical 2-SNP conditional sensitivity approximation under assumed LD correlation r."""
    h1 = 2.0 * p1 * (1.0 - p1)
    h2 = 2.0 * p2 * (1.0 - p2)
    b1_c = (b1 - r * np.sqrt(h2 / h1) * b2) / (1.0 - r * r)
    se1_c = se1 / np.sqrt(1.0 - r * r)
    p1_c = float(2.0 * stats.norm.sf(abs(b1_c / se1_c)))
    b2_c = (b2 - r * np.sqrt(h1 / h2) * b1) / (1.0 - r * r)
    se2_c = se2 / np.sqrt(1.0 - r * r)
    p2_c = float(2.0 * stats.norm.sf(abs(b2_c / se2_c)))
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

    print("=" * 84)
    print("1. STRICTLY NON-OVERLAPPING DUPUYTREN META-ANALYSES (Riesmeijer incl. FG R6 separated)")
    print("=" * 84)
    fg_mvp_cache = {}
    rm_mvp_cache = {}
    for var in ["12_104015054_T_C", "12_104021466_C_T", "12_91104254_G_A", "12_104015016_C_T", "12_103753429_A_G"]:
        row = al.loc[var]
        bs_fm, ses_fm = [], []
        for c in ["DUP_FinnGenR12", "DUP_MVP_EUR"]:
            if pd.notna(row[f"b_{c}"]) and pd.notna(row[f"se_{c}"]):
                bs_fm.append(float(row[f"b_{c}"]))
                ses_fm.append(float(row[f"se_{c}"]))
        bm_fm, sem_fm, pm_fm = ivw_fe(bs_fm, ses_fm)
        fg_mvp_cache[var] = (bm_fm, sem_fm, pm_fm)

        bs_rm, ses_rm = [], []
        for c in ["DUP_Riesmeijer", "DUP_MVP_EUR"]:
            if pd.notna(row[f"b_{c}"]) and pd.notna(row[f"se_{c}"]):
                bs_rm.append(float(row[f"b_{c}"]))
                ses_rm.append(float(row[f"se_{c}"]))
        rm_str = "NA"
        if bs_rm:
            bm_rm, sem_rm, pm_rm = ivw_fe(bs_rm, ses_rm)
            rm_mvp_cache[var] = (bm_rm, sem_rm, pm_rm)
            rm_str = f"b={bm_rm:+.4f} (SE={sem_rm:.4f}, p={pm_rm:.2e})"
        print(
            f"{row['rsid']:12s} | {var:16s} | FG12+MVP: b={bm_fm:+.4f} (SE={sem_fm:.4f}, OR={np.exp(bm_fm):.3f}, p={pm_fm:.2e}) "
            f"| Ries+MVP: {rm_str}"
        )

    print("\n" + "=" * 84)
    print("2. 2-SNP CONDITIONAL SENSITIVITY ANALYSIS (Y24C vs rs11553764; 1000G EUR r^2 < 0.01)")
    print("=" * 84)
    p1_dup = float(np.mean([al.loc["12_104015054_T_C", f"eaf_DUP_{c}"] for c in ["FinnGenR12", "MVP_EUR"]]))
    p2_dup = float(np.mean([al.loc["12_104021466_C_T", f"eaf_DUP_{c}"] for c in ["FinnGenR12", "MVP_EUR"]]))
    r_max_dup = float(np.sqrt((p1_dup * (1.0 - p2_dup)) / (p2_dup * (1.0 - p1_dup))))

    for pair_name, cache in [("FG12+MVP (non-overlapping, 13.8k)", fg_mvp_cache), ("Ries+MVP (non-overlapping, 18.4k)", rm_mvp_cache)]:
        b1, se1, _ = cache["12_104015054_T_C"]
        b2, se2, _ = cache["12_104021466_C_T"]
        for label, r in [("r=0.00", 0.0), ("1000G ceiling r=+0.10 (r2=0.01)", 0.10), (f"Math ceiling D'=+1 (r={r_max_dup:+.3f})", r_max_dup)]:
            res = conditional_2snp(b1, se1, p1_dup, b2, se2, p2_dup, r)
            print(
                f"{pair_name} | {label:32s} | Y24C|comm={res['b1_c']:+.4f} (p={res['p1_c']:.2e}) | "
                f"comm|Y24C={res['b2_c']:+.4f} (p={res['p2_c']:.2e}) | p_joint={res['p_joint']:.2e}"
            )

    omd1 = phe[(phe["variant"] == "12_104015054_T_C") & (phe["study_id"] == "UKB_PPP_EUR_OMD")].iloc[0]
    omd2 = phe[(phe["variant"] == "12_104021466_C_T") & (phe["study_id"] == "UKB_PPP_EUR_OMD")].iloc[0]
    r_max_omd = float(np.sqrt((omd1["eaf"] * (1.0 - omd2["eaf"])) / (omd2["eaf"] * (1.0 - omd1["eaf"]))))
    for label, r in [("r=0.00", 0.0), ("1000G ceiling r=+0.10 (r2=0.01)", 0.10), (f"Math ceiling D'=+1 (r={r_max_omd:+.3f})", r_max_omd)]:
        res = conditional_2snp(omd1["beta"], omd1["se"], omd1["eaf"], omd2["beta"], omd2["se"], omd2["eaf"], r)
        print(
            f"UKB-PPP OMD                       | {label:32s} | Y24C|comm={res['b1_c']:+.4f} (p={res['p1_c']:.2e}) | "
            f"comm|Y24C={res['b2_c']:+.4f} (p={res['p2_c']:.2e}) | p_joint={res['p_joint']:.2e}"
        )

    print("\n" + "=" * 84)
    print("3. HEIGHT & BMI MR + HEIGHT-ADJUSTED RESIDUAL CHECK (NON-OVERLAPPING FG12+MVP)")
    print("=" * 84)
    for exp, out in [
        ("Height_Yengo2022", "DUP_FinnGenR12"),
        ("Height_Yengo2022", "DUP_MVP_EUR"),
        ("Height_Yengo2022", "CTS_FinnGenR12"),
        ("Height_Yengo2022", "FrozenShoulder_FG"),
        ("BMI_Huang2022", "DUP_Riesmeijer"),
        ("BMI_Huang2022", "DUP_MVP_EUR"),
        ("BMI_Huang2022", "CTS_FinnGenR12"),
    ]:
        sub = hmr[(hmr["exposure"] == exp) & (hmr["outcome"] == out)]
        if len(sub):
            r = sub.iloc[0]
            print(f"{exp:18s} -> {out:18s} | n={int(r['n_ivs']):4d} | b_IVW={r['b_ivw']:+.4f} (OR={r['or_ivw']:.3f}, p_RE={r['p_ivw_re']:.2e})")

    h_fg = hmr[(hmr["exposure"] == "Height_FG_R12") & (hmr["outcome"] == "DUP_FinnGenR12")].iloc[0]
    h_yengo_fg = hmr[(hmr["exposure"] == "Height_Yengo2022") & (hmr["outcome"] == "DUP_FinnGenR12")].iloc[0]

    for vname, var, study_h, slope_row, slope_lbl in [
        ("GLT8D2 Y24C", "12_104015054_T_C", "GCST90691864", h_yengo_fg, "Yengo2022->FG12"),
        ("GLT8D2 Y24C", "12_104015054_T_C", "FINNGEN_R12_HEIGHT_IRN", h_fg, "FG_Height->FG12"),
        ("LUM R310C", "12_91104254_G_A", "FINNGEN_R12_HEIGHT_IRN", h_fg, "FG_Height->FG12"),
    ]:
        hr = phe[(phe["variant"] == var) & (phe["study_id"] == study_h)].iloc[0]
        b_dd, se_dd, _ = fg_mvp_cache[var]
        b_exp = hr["beta"] * slope_row["b_ivw"]
        se_exp = float(np.sqrt((hr["beta"] * slope_row["se_ivw_re"]) ** 2 + (slope_row["b_ivw"] * hr["se"]) ** 2))
        resid = b_dd - b_exp
        se_resid = float(np.sqrt(se_dd ** 2 + se_exp ** 2))
        z_res = resid / se_resid
        p_res = float(2.0 * stats.norm.sf(abs(z_res)))
        print(
            f"{vname:11s} vs {study_h:22s} ({slope_lbl:15s}) | exp={b_exp:+.5f}, obs={b_dd:+.4f} "
            f"({b_dd/b_exp:4.1f}x) | resid_Z={z_res:+.2f}, resid_p={p_res:.2e}"
        )

    print("\n" + "=" * 84)
    print("4. GSE173252 MESENCHYMAL INDUCTION & DD_MYOFIB CO-EXPRESSION")
    print("=" * 84)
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
