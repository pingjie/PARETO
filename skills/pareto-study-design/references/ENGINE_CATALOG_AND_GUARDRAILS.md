# PARETO 11-Domain & 70-Engine Catalog and Verification Tier Reference

Use `pareto_search_procedures` with `procedureId: "<id>"` (or `node scripts/pareto-cli.mjs search --procedure <id>`) to inspect full parameter bounds, default values, and enum options for any engine below before calling `pareto_evaluate_design`.

## Verification Evidence Tiers (50 Benchmarks Across 39/70 Engines)
- **`live_r_package_output` (9 benchmark cases across 6 engines)**: Verified directly against live-executed R package outputs (`Bioconductor RNASeqPower 1.54.0` [3], `CRAN pwr` [3], `CRAN PowerTOST` [2], and `scPower::power.de` / `MKmisc 2.0` matched-parameter DE kernel [1, $\Delta\text{power} < 0.01$]).
- **`published_value_or_formula` (41 benchmark cases across 33 engines)**: Verified against published peer-reviewed numerical tables, package documentation values (`GeneticsDesign::GPC`, `pmsampsize`, `epiR::epi.sscc`), and analytical formulas.
- **`exported_script_crosscheck` (31 engines)**: Covered by automated 70-engine grid/KaTeX/code-generation regression tests and self-contained R/Bioconductor & Python (`scipy`) verification scripts.

---

## Domain 01: Multi-Omics & Statistical Genetics (`domain-omics-genetics`, 12 Engines — 12/12 Benchmarked)

| `procedureId` | Method & Primary Reference | Evidence Tier | Key Guardrails |
| :--- | :--- | :--- | :--- |
| `rnaseq-nb-de` | Bulk RNA-Seq Negative Binomial Count DE (Hart et al. 2013 `RNASeqPower`; Bi & Liu 2016 BH-FDR + Rust/WASM NB MC) | `live_r_package_output` (`RNASeqPower 1.54.0`) | Use `testScale="nb_bh_fdr"` for transcriptome-wide DE (`totalGenes`, `deGenes`); `cvBio2=0` means equal CV across arms (`cv2 = cv1`). |
| `scrnaseq-pseudobulk-design` | Multi-Donor scRNA-Seq Pseudobulk & Iso-Budget Allocation (Schmid et al. 2021 `scPower`; Zimmerman et al. 2021) | `live_r_package_output` (`scPower::power.de` kernel $\Delta < 0.01$ + Schmid Eq. 2) | `n1`/`n2` are **biological donors per arm**, never cells; inspect `cellTypeFreq`, `cellsPerDonor`, `readsPerCell`, `cvDonorBio`. |
| `microarray-rnaseq-fdr` | Normalized Transcriptomics / Proteomics BH-FDR Exact $t$/$Z$ (Jung 2005 *Bioinformatics*) | `published_value_or_formula` (Jung 2005 Table 1) | Specify `totalGenes` ($m$), `deGenes` ($m_1$), standardized `foldEffectD` ($\Delta/\sigma$), and FDR `alpha`. |
| `msstats-proteomics-design` | Quantitative Proteomics DIA/DDA & TMTpro Mixed-Effects Design (Choi et al. 2014 `MSstats`; Huang et al. 2020 `MSstatsTMT`) | `published_value_or_formula` (Choi 2014 / Jung BH-FDR) | Decompose `sdBioLog2`, `sdTechLog2`, `sdPeptideLog2`, `peptidesPerProtein`, `techRunsPerSample`, and `missingnessRate`. |
| `spatial-scopit-fov-design` | Spatial Transcriptomics & Single-Cell Rare Subpopulation Capture (`SCOPIT`, Davis et al. 2019) & Multi-Specimen FOV Power (Baker et al. 2023) | `published_value_or_formula` (Davis 2019 exact multinomial) | Use `scopit_rare_subpop` for cells/sample to capture $K$ rare types (`numRarePopulationsK`), or `spatial_fov_roi` for biological specimens (`n1`, `n2`) across `fovsPerSpecimen`. |
| `ewas-methylation-power` | Epigenome-Wide DNA Methylation Array EWAS (Mansell et al. 2019 EPIC; Tsai & Bell 2015; Graw et al. 2019 `pwrEWAS`) | `published_value_or_formula` (Mansell 2019 EPIC formula) | Use `alpha=9e-8` for Illumina EPIC/EPICv2 (`2.4e-7` for 450K) and account for `r2ExposureCellComp` collinearity. |
| `gwas-association-power` | GWAS 2-Locus LD Cochran-Armitage Trend (Purcell et al. 2003 / `GPC`) & Quantitative QTL (`GWAPower`) | `published_value_or_formula` (Purcell/GPC & Feng 2011) | Use `alpha=5e-8` for genome-wide discovery; include indirect tag-SNP LD (`ldDprime` or `ldR2`). |
| `rare-variant-burden-skat` | WES/WGS Gene-Region Rare-Variant Burden & 4-Cumulant Liu SKAT (Lee, Wu & Lin 2012; Liu et al. 2009) | `published_value_or_formula` (Lee 2012 / Liu 2009) | Use `alpha=2.5e-6` for exome-wide (~20k genes); use `regionTest="skat"` when `protectiveFraction > 0`. |
| `greml-prs-heritability` | SNP-Heritability (`GCTA-GREML`, Visscher et al. 2014) & Polygenic Risk Score Validation (`AVENGEME`, Dudbridge 2013) | `published_value_or_formula` (Visscher 2014 Eq. 4 & 11) | GREML precision scales with $N^2 v_G$ (`varGrmOffDiag`=2e-5 unrelated); case-control liability requires disease prevalence and sampling fraction. |
| `mendelian-randomization-mrnd` | 1-Sample 2SLS Continuous MR (Brion et al. 2013 `mRnd`) & 2-Sample Binary MR (Burgess 2014) | `published_value_or_formula` (Brion Table 1 & Burgess Eq. 4) | Check `extraMetrics` first-stage instrument $F$-statistic ($F \ge 10$ required to avoid weak-IV bias). |
| `crispr-pooled-screen-power` | Pooled CRISPR-Cas9/CRISPRi Screen (`MAGeCK`, Li et al. 2014) & Single-Cell Perturb-seq (Dixit et al. 2016) | `published_value_or_formula` (Li 2014 NB guide-aggregation) | Account for `guidesPerGene`, `guideEfficacy`, `cvGuideOverdisp`, and in Perturb-seq (`screenModality="perturb_seq_sc"`) Poisson `lentiviralMoi`. |
| `microbiome-permanova-dmm` | Pairwise-Distance Beta-Diversity PERMANOVA $\omega^2$ (Kelly et al. 2015) & Dirichlet-Multinomial (La Rosa et al. 2012) | `published_value_or_formula` (Kelly 2015 non-central $F$) | Choose `communityModel="permanova_omega2"` or `"dirichlet_multinomial"` (accounting for overdispersion $\theta$). |

---

## Domains 02–11: Translational & Clinical Biostatistics (58 Engines)

- **02. Continuous & Rank Comparisons (`domain-continuous`, 5 Engines)**:
  - `one-sample-mean` (`exported_script_crosscheck`), `paired-means` (`published_value_or_formula`), `two-sample-means` (`published_value_or_formula` + WASM Welch MC), `one-way-anova` (`live_r_package_output` via `pwr`), `nonparametric-mann-whitney` (`exported_script_crosscheck`).
- **03. Proportions & Categorical Contingency (`domain-proportions`, 7 Engines)**:
  - `one-proportion` (`published_value_or_formula`, A'Hern exact binomial), `paired-proportions-mcnemar` (`exported_script_crosscheck`), `matched-case-control-dupont` (`published_value_or_formula`, Dupont 1988 / `epiR::epi.sscc`), `two-proportions` (`published_value_or_formula`, Pooled/Wald/Yates/Farrington-Manning), `ordinal-proportional-odds` (`published_value_or_formula`, Whitehead 1993 `Hmisc::posamsize`), `chi-square-proportions` (`live_r_package_output` via `pwr`), `stratified-cmh-proportions` (`exported_script_crosscheck`).
- **04. Survival, Event Rates & Hierarchical Composites (`domain-survival-rates`, 8 Engines)**:
  - `logrank-survival` (`published_value_or_formula`, Schoenfeld/Freedman/Lachin-Foulkes), `competing-risks-fine-gray` (`published_value_or_formula`, Latouche et al. 2004 `cmprsk`), `rmst-nonph-survival` (`published_value_or_formula`, Royston & Parmar 2013 / Luo 2019 `SSRMST`), `mixture-cure-survival` (`published_value_or_formula`, Wang, Zhang & Lu 2012 `NPHMC`), `two-poisson-rates` (`exported_script_crosscheck`), `negative-binomial-rates` (`exported_script_crosscheck`), `win-ratio-composite` (`exported_script_crosscheck`), `co-primary-multiple-endpoints` (`published_value_or_formula`, Sozu 2015).
- **05. Cross-Over, Bioequivalence & Nonlinear Kinetics (`domain-crossover-pk`, 4 Engines)**:
  - `crossover-2x2-be` (`live_r_package_output` via `PowerTOST` + Diletti 1991), `higher-order-crossover` (`live_r_package_output` via `PowerTOST`, `2x2x4`/`2x2x3`/`2x3x3`/Williams), `crossover-binary-proportions` (`exported_script_crosscheck`), `michaelis-menten-kinetics` (`exported_script_crosscheck`).
- **06. Sequential, Adaptive, Bayesian & MRCT (`domain-adaptive-bayesian`, 7 Engines)**:
  - `simon-two-stage-phase2` (`published_value_or_formula`, Simon 1989 Optimal/Minimax & Jung 2004 Admissible), `group-sequential`, `conditional-power-ssr`, `mams-platform-design`, `bayesian-assurance`, `bayesian-crm-and-posterior` (`exported_script_crosscheck`), `bridging-study-iche5` (`published_value_or_formula`, Quan 2010).
- **07. Cluster-Randomized, Longitudinal & N-of-1 (`domain-clustered-longitudinal`, 5 Engines)**:
  - `cluster-randomized`, `stepped-wedge-crd`, `longitudinal-gee-mixed`, `single-case-abk-design` (`exported_script_crosscheck`), `smart-mrt-adaptive-design` (`published_value_or_formula`, Murphy 2005 / Oetting 2011 SMART & Liao 2016 `MRTSampleSize`).
- **08. Regression, Generalized Models & Mediation (`domain-regression-mediation`, 7 Engines)**:
  - `prediction-model-riley` (`published_value_or_formula`, Riley et al. 2019–2024 `pmsampsize` & `pmvalsampsize`), `propensity-score-iptw-power` (`published_value_or_formula`, Austin 2021 & Li, Thomas & Li 2019 IPTW/Overlap weighting), `linear-regression` (`published_value_or_formula`), `logistic-regression` (`exported_script_crosscheck`), `cox-regression` (`exported_script_crosscheck`), `mediation-indirect-effect` (`published_value_or_formula`, Fritz & MacKinnon 2007), `two-part-semicontinuous` (`exported_script_crosscheck`).
- **09. Diagnostic Accuracy, ROC & Agreement (`domain-diagnostic-agreement`, 8 Engines)**:
  - `roc-auc`, `diagnostic-sensitivity-specificity`, `bland-altman`, `cohen-kappa-agreement`, `cronbach-alpha` (`exported_script_crosscheck`), `ccc-and-mrmc-diagnostic` (`published_value_or_formula`, Lin 1989/1992 CCC & Obuchowski-Rockette-Hillis MRMC), `pearson-correlation` (`live_r_package_output` via `pwr`), `icc-agreement` (`published_value_or_formula`, Walter 1998).
- **10. Precision, Reference Intervals & Safety Surveillance (`domain-precision-intervals`, 3 Engines)**:
  - `confidence-intervals-precision` (`exported_script_crosscheck`), `intervals-tolerance-exponential-pilot` (`published_value_or_formula`, Wilks 1941), `variance-and-rare-events` (`published_value_or_formula`, Hanley Rule-of-Three).
- **11. Meta-Analysis, Distribution QC & Experimental Design (`domain-evidence-qc-doe`, 4 Engines)**:
  - `meta-analysis`, `normality-tests-simulation` (+ WASM JB MC), `quality-control-cpk`, `doe-factorial-and-randomization` (`exported_script_crosscheck`).
