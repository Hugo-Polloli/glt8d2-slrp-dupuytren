# Candidate Pathway: GLT8D2 Intra-Golgi Loss-of-Function and Class II Keratan-Sulfate SLRPs in Dupuytren's Disease

Two independent genetic alleles (`r^2 < 0.01`) at the poorly characterized Golgi glycosyltransferase `GLT8D2` (`12q23.3`) are associated with Dupuytren's disease across strictly non-overlapping European cohorts (FinnGen R12 + MVP EUR, 13,803 cases; Riesmeijer 2024 + MVP EUR, 18,357 cases) while selectively depleting circulating Class II keratan-sulfate small leucine-rich proteoglycans (`OMD`, `LUM`, `FMOD`) across both Olink and SomaScan platforms. Structural topology and transmembrane biophysics suggest that the rare coding allele `Y24C` (`rs117801489`) destabilizes the luminal membrane-exit residue of the `GLT8D2` Type II Golgi signal-anchor (`+0.70 kcal/mol` Wimley-White POPC interface penalty), consistent with accelerated ectodomain shedding into plasma (`p = 1.1e-114`) and CSF (`p = 2.0e-46`) and phenocopying a common fibroblast regulatory loss-of-function haplotype (`rs11553764`). Together with single-cell co-expression in human palmar myofibroblasts (`GSE173252`) and independent genetic signals in `LUM` (`R310C`) and `TPST2`, these observations nominate `GLT8D2` as a candidate post-translational modifier of Class II SLRPs in palmar and corneal collagenous stroma.

![Figure 1: GLT8D2 allelic series, Class II SLRP proteome specificity, and palmar myofibroblast co-expression](figures/figure1_glt8d2_slrp.png)

## 1. Two-Allele Genetic Series and Height Independence

Because Riesmeijer 2024 (`GCST90301252`, n=11,320 cases) includes FinnGen R6, we do not combine Riesmeijer 2024 with FinnGen R12 (`M13_DUPUTRYEN`, n=6,766). Instead, we report two strictly non-overlapping meta-analyses paired with MVP EUR (`GCST90476245`, n=7,037): **FinnGen R12 + MVP EUR** (13,803 cases) and **Riesmeijer 2024 + MVP EUR** (18,357 cases). Two independent `GLT8D2` alleles (`r^2 < 0.01` in 1000G EUR, 6.4 kb apart) replicate with concordant direction:

- **`Y24C` (`12_104015054_T_C`, `rs117801489`, EAF 1.6-4.0%):** Non-overlapping FinnGen R12 + MVP EUR `beta = +0.1600` (`OR = 1.174`, `p = 4.06e-5`; FinnGen `+0.160`, `p = 2.9e-4`; MVP `+0.161`, `p = 0.05`); non-overlapping Riesmeijer + MVP EUR `beta = +0.1566` (`p = 3.65e-3`; Riesmeijer `+0.153`, `p = 0.03`). Also associated with Frozen Shoulder (`+0.1118`, `p = 8.54e-3`) and Corneal Resistance Factor (`+0.0177`, `p = 1.02e-6`, `PIP = 0.993`), with opposite direction in Carpal Tunnel Syndrome (`-0.0512`, `p = 0.021`).
- **Common fibroblast sQTL/eQTL haplotype (`12_104021466_C_T`, `rs11553764`, EAF 14.2-17.1%):** Switches 5' fibroblast splicing (`p = 5.93e-82`), lowers fibroblast `GLT8D2` (`ENST00000550816`, `beta = -0.541`, `p = 1.24e-20`), lowers plasma `OMD` (`-0.0674`, `p = 4.72e-23`), increases Corneal Resistance Factor (`+0.0261`, `p = 9.61e-14`) and CCT (`+3.55 um`, `p = 2.00e-17`), and replicates Dupuytren's in both non-overlapping pairs: FinnGen R12 + MVP EUR `beta = +0.0611` (`p = 3.89e-4`) and Riesmeijer + MVP EUR `beta = +0.0658` (`p = 7.90e-5`; CTS null `p = 0.708`).
- **2-SNP conditional sensitivity analysis (1000G EUR `r^2 < 0.01`):** Using an analytical 2-SNP conditional approximation across assumed LD correlations up to the 1000G EUR ceiling (`r = +0.10`, `r^2 = 0.01`), both alleles remain associated in FinnGen R12 + MVP EUR (`Y24C|common p = 1.57e-4`; `common|Y24C p = 1.70e-3`; joint 2-df `p = 1.53e-6`, or `4.07e-7` at `r = 0`) and in UKB-PPP `OMD` (`Y24C|common p = 7.03e-36`; `common|Y24C p = 2.17e-21`). Benign coding control `A37T` (`rs17035120`, `p = 0.68`) and neighboring `STAB2` (`rs3751198`, `p = 0.53-0.81`) are null.
- **Height independence:** Genome-wide MR shows taller stature modestly increases Dupuytren's (FinnGen `beta = +0.1744/SD`, `p = 1.56e-6`; MVP `+0.1435`, `p = 2.38e-4`) and is null for Frozen Shoulder (`p = 0.558`). `GLT8D2 Y24C` (FinnGen R12 + MVP) sits **15.9x-52.4x above** the height-expected slope (residual `Z = +3.84 to +4.02`, `p <= 1.24e-4`), and `LUM R310C` (`rs191692991`, FinnGen `OR = 2.05`, `p = 7.35e-11`, `AlphaMissense = 0.965`) sits **16.9x above** it (`Z = +6.11`, `p = 1.01e-9`).

## 2. Class II SLRP Proteome Specificity and `Y24C` TMD/SPPL3 Biophysics

Across all 86 Open Targets 26.09 credible sets containing `Y24C`, its proteomic footprint is restricted to `GLT8D2` shedding (plasma `beta = +0.125`, `p = 1.10e-114`; CSF `+1.687`, `p = 2.00e-46`) and **exclusively Class II keratan-sulfate SLRPs**: `OMD` (Olink `-0.088`, `p = 7.40e-58`; SomaScan `-0.558`, `p = 6.00e-24`), `LUM` (`-0.430`, `p = 3.00e-15`), and `FMOD` (`-0.412`, `p = 6.00e-15`), with zero credible-set hits on lipids, ApoB, NAFLD, cytokines, or ~2,900 other UKB-PPP proteins.

In UniProt `Q9H1C3` (`GL8D2_HUMAN`), `Tyr24` is the luminal-exit residue of the Type II Golgi transmembrane helix (`7-24`, `INQVLLFLLIVTLCVIL[Y24]`). Mutating `Y24C` imposes a `+0.70 kcal/mol` Wimley-White POPC interface penalty (flipping exit window `21-27` from `+0.31` to `+1.01 kcal/mol`), `+0.30 kcal/mol` Hessa translocon penalty, and `+0.15 kcal/mol` Pace-Scholtz helix destabilization, while creating a same-face `C20-X3-C24` pair (`CA-CA = 5.85 A`). This is consistent with the helical-instability hypothesis for Golgi intramembrane shedding by `SPPL3` (`PMID:36470941`), offering a testable explanation for why `Y24C` raises shed plasma/CSF `GLT8D2` while mimicking a loss-of-function expression allele on `OMD` and Dupuytren's.

## 3. Catalytic Pocket Architecture (`AF-Q9H1C3-F1`)

Foldseek places `AF-Q9H1C3-F1` (`pLDDT = 87.88`) closest to human `GLT8D1` (`47.5%` seqId, `1.65 A` catalytic RMSD, experimentally characterized UDP-Gal galactosyltransferase) and solved retaining galactosyltransferases `LgtC` (`1GA8`, `UDP-2F-Gal + Mn2+`, `E = 4.67e-15`) and `WbbM` (`6U4B`). The `D156-D157-D158` `DxD` motif, `R139` pyrophosphate clamp, and `N227-P228-G229` sugar loop align 1:1 (`64.3%` pocket identity to `GLT8D1`), suggesting `UDP-Gal` (or `UDP-Glc`) as a candidate donor. Excluding `D156-D158`, the acceptor cleft within `18 A` of `D156` carries a **net `+6` basic patch** (`14` basic vs `8` acidic residues), electrostatically compatible with the polyanionic N-terminal tyrosine-sulfated tails and sulfated N-linked keratan-sulfate I (`KS-I`) chains shared by Class II SLRPs.

## 4. Palmar Myofibroblast Co-Expression and `TPST2` Convergence

In human palmar fascia scRNA-seq (`GSE173252`, 34,625 singlets), `GLT8D2` is mesenchymal and upregulated in pathogenic myofibroblasts (`59.6%` positive, `1.33` CP10k; `log2FC = +1.08`, `padj = 0.012` vs `SF_Fib`; paired `+0.67`, `padj = 0.008` vs `DD_Fib`; replicating in `GSE75152` `+2.09` and `GSE140731` `+0.52`), whereas paralog `GLT8D1` is flat (`padj = 0.77`). Inside individual `DD_Myofib` cells (`n = 3,962`, depth + donor residualized), `GLT8D2` co-expresses with `LUM` (`96.9%`, `OR = 3.63`, `p = 1.12e-15`) and `OMD` (`OR = 2.23`, `p = 1.95e-7`), alongside co-induced `CHST6` (`+3.51`), `TPST2` (`+3.54`), and constitutive `SPPL3` (`33.0%`). Note that `OMD` mRNA is highest in resting fascia fibroblasts (`33.2%`) and drops in terminal myofibroblasts (`3.5%`), consistent with early/pre-myofibroblast secretion rather than terminal myofibroblast induction. Two-instrument GTEx fibroblast `TPST2` cis-MR also shows a nominal concordant signal (`p = 6.45e-4`; CTS null `p = 0.751`).

## Honest Caveats

Four limitations remain open: (1) after strictly separating overlapping Riesmeijer 2024 (which includes FinnGen R6) and FinnGen R12 cohorts, Dupuytren's associations are sub-genome-wide (`p = 4.06e-5` and `3.89e-4` in FinnGen R12 + MVP; joint 2-df `p = 1.53e-6` at `r = 0.10`), so larger non-overlapping genetic replication is needed; (2) Frozen Shoulder replicates on `Y24C` (`p = 8.54e-3`) but is null on `rs11553764` (`p = 0.940`); (3) `GLT8D2` has zero exome-wide significant `gene_burden` hits in Open Targets UKB 450k (`LOEUF = 1.30`), so nominal rare pLoF burden on Dupuytren's and `OMD` remains unchecked; and (4) `SPPL3`-mediated `Y24C` shedding and direct enzymatic modification of `OMD`/`LUM`/`FMOD` by `GLT8D2` are computational hypotheses requiring wet-lab proof.

## Immediate 1-2 Week Wet-Lab Tests

- **De-orphaning (`OMD`/`LUM`/`FMOD` substrate check):** Co-express tagged `OMD`, `LUM`, `FMOD` (vs Class I control `DCN`) in `GLT8D2` KO vs WT, `Y24C`, and catalytic-dead `D156A/D158A` HEK293 cells; measure media secretion and PNGase F / endo-beta-galactosidase N-glycan shifts.
- **`SPPL3` TMD-shedding test:** Express tagged `GLT8D2` WT, `Y24C`, and benign `A37T` in WT vs `SPPL3` KO HEK293 cells; quantify shed ectodomain / Golgi-retained ratio and test whether `SPPL3` KO rescues `Y24C` retention.
- **Palmar fibroblast mechanics:** Knock down `GLT8D2` in paired primary human `SF_Fib`/`DD_Fib` 3D collagen lattices; test whether intra-Golgi `GLT8D2` loss reduces mature `OMD`/`LUM`/`FMOD` and accelerates 3D gel contraction.

## Reproducibility

Derived summary tables in `data/` reproduce all calculations and Figure 1 in under 5 seconds (raw GWAS, Open Targets 26.09, and `GSE173252` files are publicly accessible under their listed accessions):

```bash
uv run python scripts/reproduce_all.py
uv run python scripts/make_figure1.py
```
