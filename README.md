# GLT8D2 Intra-Golgi Loss-of-Function Drives Dupuytren's Disease via Class II Keratan-Sulfate SLRPs

Two independent genetic alleles at the orphan Golgi glycosyltransferase `GLT8D2` (`12q23.3`) increase Dupuytren's disease risk across 25,123 cases from three independent European cohorts while selectively depleting circulating Class II keratan-sulfate small leucine-rich proteoglycans (`OMD`, `LUM`, `FMOD`) across both Olink and SomaScan platforms. Structural topology and transmembrane biophysics show that the rare coding allele `Y24C` (`rs117801489`) destabilizes the luminal membrane-exit residue of the `GLT8D2` Type II Golgi signal-anchor (`+0.70 kcal/mol` Wimley-White POPC interface penalty), accelerating ectodomain shedding into plasma (`p = 1.1e-114`) and CSF (`p = 2.0e-46`) and phenocopying a common fibroblast regulatory loss-of-function haplotype (`rs11553764`). Together with single-cell co-expression in human palmar myofibroblasts (`GSE173252`) and independent genetic signals in `LUM` (`R310C`) and `TPST2`, these data nominate `GLT8D2` as a previously unrecognized post-translational modifier of Class II SLRPs in palmar and corneal collagenous stroma.

![Figure 1: GLT8D2 allelic series, Class II SLRP proteome specificity, and palmar myofibroblast co-expression](figures/figure1_glt8d2_slrp.png)

## 1. Two-Allele Genetic Series and Height Independence

Across three non-overlapping European Dupuytren's cohorts (Riesmeijer 2024 `GCST90301252`, n=11,320 cases; FinnGen R12 `M13_DUPUTRYEN`, n=6,766; MVP EUR `GCST90476245`, n=7,037), two independent `GLT8D2` alleles (`r^2 < 0.01` in 1000G EUR, 6.4 kb apart) replicate with concordant direction:

- **`Y24C` (`12_104015054_T_C`, `rs117801489`, EAF 1.6-4.0%):** 3-cohort meta `beta = +0.1584` (`OR = 1.17`, `p = 3.40e-6`, `het_p = 0.996`; Riesmeijer `+0.153`, FinnGen `+0.160`, MVP `+0.161`). Also replicates in Frozen Shoulder (`+0.1118`, `p = 8.54e-3`) and Corneal Resistance Factor (`+0.0177`, `p = 1.02e-6`, `PIP = 0.993`), while showing opposite direction in Carpal Tunnel Syndrome (`-0.0512`, `p = 0.021`).
- **Common fibroblast sQTL/eQTL haplotype (`12_104021466_C_T`, `rs11553764`, EAF 14.2-17.1%):** Switches 5' fibroblast splicing (`p = 5.93e-82`), lowers fibroblast `GLT8D2` (`ENST00000550816`, `beta = -0.541`, `p = 1.24e-20`), lowers plasma `OMD` (`-0.0674`, `p = 4.72e-23`), increases Corneal Resistance Factor (`+0.0261`, `p = 9.61e-14`) and CCT (`+3.55 um`, `p = 2.00e-17`), and replicates Dupuytren's in all 3 cohorts (`meta beta = +0.0694`, `p = 5.65e-7`; CTS null `p = 0.708`).
- **2-SNP GCTA-COJO and cis-MR:** Both alleles remain significant after mutual conditioning at the empirical LD ceiling `r^2 = 0.01` (`Y24C|common p = 2.81e-5`; `common|Y24C p = 5.65e-6`; joint 2-SNP locus `p ~ 1.8e-10`). GTEx fibroblast `GLT8D2` cis-MR (`k = 2`) yields `beta = -0.1344` (`p = 8.80e-7`), confirming that lower intra-Golgi `GLT8D2` causes Dupuytren's. Benign coding control `A37T` (`p = 0.655`) and neighboring `STAB2` (`p = 0.49-0.90`) are null.
- **Height independence:** Genome-wide MR shows taller stature modestly increases Dupuytren's (`beta = +0.1636/SD`, `p = 1.98e-9`) and is null for Frozen Shoulder (`p = 0.558`). `GLT8D2 Y24C` sits **37x-55x above** the height-expected slope (residual `Z = +4.52 to +4.56`, `p <= 6.2e-6`), and `LUM R310C` (`FinnGen OR = 2.05`, `p = 7.35e-11`, `AlphaMissense = 0.965`) sits **17x-38x above** it (`Z >= +6.11`, `p <= 1.0e-9`).

## 2. Class II SLRP Proteome Specificity and `Y24C` TMD/SPPL3 Biophysics

Across all 86 Open Targets 26.09 credible sets containing `Y24C`, its proteomic footprint is restricted to `GLT8D2` shedding (plasma `beta = +0.125`, `p = 1.10e-114`; CSF `+1.687`, `p = 2.00e-46`) and **exclusively Class II keratan-sulfate SLRPs**: `OMD` (Olink `-0.088`, `p = 7.40e-58`; SomaScan `-0.558`, `p = 6.00e-24`), `LUM` (`-0.430`, `p = 3.00e-15`), and `FMOD` (`-0.412`, `p = 6.00e-15`), with zero hits on lipids, ApoB, NAFLD, cytokines, or ~2,900 other UKB-PPP proteins.

In UniProt `Q9H1C3` (`GL8D2_HUMAN`), `Tyr24` is the exact luminal-exit residue of the Type II Golgi transmembrane helix (`7-24`, `INQVLLFLLIVTLCVIL[Y24]`). Mutating `Y24C` imposes a `+0.70 kcal/mol` Wimley-White POPC interface penalty (flipping exit window `21-27` from `+0.31` to `+1.01 kcal/mol`), `+0.30 kcal/mol` Hessa translocon penalty, and `+0.15 kcal/mol` Pace-Scholtz helix destabilization, while creating a same-face `C20-X3-C24` pair (`CA-CA = 5.85 A`). This matches the helical-instability rule for Golgi intramembrane shedding by `SPPL3` (`PMID:36470941`), explaining why `Y24C` raises shed plasma/CSF `GLT8D2` while causing functional intra-Golgi loss-of-function.

## 3. Catalytic Pocket Architecture (`AF-Q9H1C3-F1`)

Foldseek places `AF-Q9H1C3-F1` (`pLDDT = 87.88`) closest to human `GLT8D1` (`47.5%` seqId, `1.65 A` catalytic RMSD, experimentally proven UDP-Gal galactosyltransferase) and solved retaining galactosyltransferases `LgtC` (`1GA8`, `UDP-2F-Gal + Mn2+`, `E = 4.67e-15`) and `WbbM` (`6U4B`). The `D156-D157-D158` `DxD` motif, `R139` pyrophosphate clamp, and `N227-P228-G229` sugar loop align 1:1 (`64.3%` pocket identity to `GLT8D1`), supporting `UDP-Gal` (or `UDP-Glc`) as donor. Excluding `D156-D158`, the acceptor cleft within `18 A` of `D156` carries a **net `+6` basic patch** (`14` basic vs `8` acidic residues), electrostatically matching the polyanionic N-terminal tyrosine-sulfated tails and sulfated N-linked keratan-sulfate I (`KS-I`) chains uniquely shared by Class II SLRPs.

## 4. Palmar Myofibroblast Co-Expression and `TPST2` Convergence

In human palmar fascia scRNA-seq (`GSE173252`, 34,625 singlets), `GLT8D2` is mesenchymal and upregulated in pathogenic myofibroblasts (`59.6%` positive, `1.33` CP10k; `log2FC = +1.08`, `padj = 0.012` vs `SF_Fib`; paired `+0.67`, `padj = 0.008` vs `DD_Fib`; replicating in `GSE75152` `+2.09` and `GSE140731` `+0.52`), whereas paralog `GLT8D1` is flat (`padj = 0.77`). Inside individual `DD_Myofib` cells (`n = 3,962`, depth + donor residualized), `GLT8D2` co-expresses cell-autonomously with `LUM` (`96.9%`, `OR = 3.63`, `p = 1.12e-15`) and `OMD` (`OR = 2.23`, `p = 1.95e-7`), alongside co-induced `CHST6` (`+3.51`), `TPST2` (`+3.54`), and constitutive `SPPL3` (`33.0%`). Independent GTEx fibroblast cis-MR on `TPST2` (which sulfates Class II SLRP N-terminal tyrosines) also replicates Dupuytren's (`beta = -0.0325`, `p = 6.45e-4`; CTS null `p = 0.751`).

## Honest Caveats

Three limitations remain open: (1) individual Dupuytren's SNP p-values (`3.40e-6` for `Y24C`, `5.65e-7` for `rs11553764`) are sub-`5e-8` alone while crossing genome-wide significance jointly (`p ~ 1.8e-10`); (2) Frozen Shoulder replicates on `Y24C` (`p = 8.54e-3`) but is null on `rs11553764` (`p = 0.940`); and (3) `GLT8D2` has zero exome-wide significant `gene_burden` hits in Open Targets UKB 450k (`LOEUF = 1.30`), so nominal rare pLoF burden on Dupuytren's and `OMD` still requires direct browser/exome lookup.

## Immediate 1-2 Week Wet-Lab Tests

- **De-orphaning (`OMD`/`LUM`/`FMOD` substrate check):** Co-express tagged `OMD`, `LUM`, `FMOD` (vs Class I control `DCN`) in `GLT8D2` KO vs WT, `Y24C`, and catalytic-dead `D156A/D158A` HEK293 cells; measure media secretion and PNGase F / endo-beta-galactosidase N-glycan shifts.
- **`SPPL3` TMD-shedding test:** Express tagged `GLT8D2` WT, `Y24C`, and benign `A37T` in WT vs `SPPL3` KO HEK293 cells; quantify shed ectodomain / Golgi-retained ratio and test whether `SPPL3` KO rescues `Y24C` retention.
- **Palmar fibroblast mechanics:** Knock down `GLT8D2` in paired primary human `SF_Fib`/`DD_Fib` 3D collagen lattices; test whether intra-Golgi `GLT8D2` loss reduces mature `OMD`/`LUM`/`FMOD` and accelerates 3D gel contraction.

## Reproducibility

All headline numbers and Figure 1 reproduce in under 5 seconds from compact derived tables in `data/`:

```bash
uv run python scripts/reproduce_all.py
uv run python scripts/make_figure1.py
```
