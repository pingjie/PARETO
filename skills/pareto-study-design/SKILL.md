---
name: pareto-study-design
description: >-
  Deterministic statistical power, sample-size, minimum detectable effect-size (MDES),
  and experimental resource evaluation across 11 methodology domains, 70 engines, and
  390 presets using PARETO (bulk RNA-seq Negative Binomial / BH-FDR, multi-donor
  single-cell RNA-seq pseudobulk scPower, MSstats/TMT quantitative proteomics, SCOPIT
  spatial omics cell-capture & FOV power, EPICv2/450K DNA methylation EWAS, GCTA-GREML
  SNP-heritability & PRS power, MAGeCK pooled CRISPR/Perturb-seq screens, GWAS LD trend
  & QTL, WES/WGS rare-variant Burden & SKAT, Mendelian Randomization, microbiome
  PERMANOVA & Dirichlet-Multinomial, Riley prediction-model sample size, Simon two-stage
  Phase II oncology, Fine-Gray competing risks, RMST/cure non-PH survival, IPTW/overlap
  propensity-score causal inference, SMART/MRT digital health, Lin CCC / Obuchowski MRMC,
  and 48 additional clinical trial & translational biostatistics designs). Use when
  designing studies, calculating cohort or donor sample sizes, evaluating statistical
  power, running multi-parameter sensitivity grids, converting effect sizes, generating
  permuted-block randomization schedules, or drafting reproducible R/Bioconductor and
  Python sample-size justifications.
---

# PARETO Deterministic Study-Design & Power Evaluation Skill

Use PARETO's deterministic IEEE-754 mathematical engines and Rust/WebAssembly Monte Carlo accelerator whenever a user asks for sample-size estimation, statistical power analysis, minimum detectable effect size (MDES), sequencing/donor resource allocation, effect-size conversion, or randomization schedules across genomics, multi-omics, and clinical trials.

> **Core Rule — Never Approximate Special Functions by Hand:**
> Do **not** guess or hand-approximate non-central $t$, non-central $F$, non-central $\chi^2$, Owen-Phillips TOST integrals, Negative Binomial incomplete-beta tails, 4-cumulant Liu-Tang-Zhang SKAT distributions, SCOPIT multinomial rare-cell recurrences, Simon exact two-stage binomial enumerations, Riley shrinkage equations, or Benjamini-Hochberg self-consistent $\alpha^*$ thresholds in prose. Always execute PARETO deterministically via its **MCP tools** (preferred when connected) or via [`scripts/pareto-cli.mjs`](./scripts/pareto-cli.mjs).

---

## Execution Modes (MCP Tools vs. Bundled CLI)

1. **If PARETO MCP tools are available in your toolset**, call them directly:
   - `pareto_search_procedures`
   - `pareto_evaluate_design`
   - `pareto_export_verification`
   - `pareto_design_toolbox`
2. **If MCP is not configured in the current environment**, invoke the zero-dependency bundled CLI script [`scripts/pareto-cli.mjs`](./scripts/pareto-cli.mjs) with `node`:
   ```bash
   # 1. Search catalog or inspect full parameter schema for one procedureId
   node <path/to/this/skill>/scripts/pareto-cli.mjs search --query "proteomics"
   node <path/to/this/skill>/scripts/pareto-cli.mjs search --procedure msstats-proteomics-design

   # 2. Evaluate single point or multi-parameter Cartesian sensitivity grid (+ optional --mc WASM simulation)
   node <path/to/this/skill>/scripts/pareto-cli.mjs evaluate \
     --procedure rnaseq-nb-de \
     --target sample_size \
     --params '{"testScale":"nb_bh_fdr","readDepth":"20, 50","cvBio1":"0.35, 0.45","foldChange":2,"alpha":0.05,"power":0.8}' \
     --mc

   # 3. Export draft statistical methods paragraph, citations, benchmark tier, and R/Python verification scripts
   node <path/to/this/skill>/scripts/pareto-cli.mjs verify \
     --procedure prediction-model-riley \
     --params '{"modelStage":"binary_development","prevalencePhi":0.174,"candidateParamsP":24,"r2Anticipated":0.288}' \
     --row 0

   # 4. Toolbox: effect-size converter, permuted-block randomization CSV, or natural-language candidate parser
   node <path/to/this/skill>/scripts/pareto-cli.mjs toolbox --mode effect_size_converter --cohen-d 0.5 --p-treat 0.70 --p-ctrl 0.50
   node <path/to/this/skill>/scripts/pareto-cli.mjs toolbox --mode permuted_block_randomization --subjects 60 --strata 2 --seed 20261231
   ```

For the full 11-domain / 70-engine directory and key parameters, read [`references/ENGINE_CATALOG_AND_GUARDRAILS.md`](./references/ENGINE_CATALOG_AND_GUARDRAILS.md).

---

## Mandatory 5-Step Statistical Design Protocol

### Step 1: Discover Exact `procedureId` & Inspect Parameter Bounds First
- Call `pareto_search_procedures` (with `query` or `procedureId`) before calling `pareto_evaluate_design`.
- PARETO strictly rejects unknown parameter names and out-of-range values to prevent silent fallback to defaults. Always use the exact camelCase keys returned by the schema.
- If the user omitted critical nuisance parameters (such as biological `CV`, within-subject `CV_w`, cluster `ICC`, baseline control event rate, subpopulation frequency $\pi$, instrument $R_{ZX}^2$, or dropout rate), **do not silently invent a single point value**—either ask the user or explicitly state literature-typical ranges and evaluate a multi-value sensitivity grid.

### Step 2: Enforce Domain-Specific Biostatistical Guardrails
- **Multi-Donor Single-Cell & Spatial Omics (`scrnaseq-pseudobulk-design`, `spatial-scopit-fov-design`)**:
  - In multi-donor scRNA-seq and multi-specimen spatial FOV/ROI studies (`designMode: "spatial_fov_roi"`), biological donors/specimens (`n1`, `n2`) are the independent unit of replication—**never** treat cell count or FOV count per donor as sample size $N$.
  - For single-sample cell-capture planning (`designMode: "scopit_rare_subpop"`), specify both the rarest subpopulation frequency (`rareFreqPi`) and the number of subpopulations $K$ at or near that rarity (`numRarePopulationsK`).
- **Bulk RNA-Seq, Quantitative Proteomics & Pooled CRISPR Screens (`rnaseq-nb-de`, `msstats-proteomics-design`, `crispr-pooled-screen-power`, `microarray-rnaseq-fdr`)**:
  - Default to proteome/transcriptome/genome-wide Benjamini-Hochberg FDR control (`testScale: "nb_bh_fdr"` or `fdrMode: "proteome_bh_fdr"`, specifying total features and expected true hits).
  - In `msstats-proteomics-design`, decompose biological $\log_2$ SD (`sdBioLog2`), technical run SD (`sdTechLog2`), peptide error (`sdPeptideLog2`), `peptidesPerProtein`, and run-level missingness (`missingnessRate`) rather than collapsing into a single naive t-test SD.
  - In `crispr-pooled-screen-power` (`screenModality: "perturb_seq_sc"`), account for Poisson lentiviral MOI (`lentiviralMoi`) so multi-guide doublets are excluded from usable single-guide cell counts.
- **GWAS, Epigenome-Wide EWAS, WES/WGS Rare-Variant & GREML/PRS (`gwas-association-power`, `ewas-methylation-power`, `rare-variant-burden-skat`, `greml-prs-heritability`)**:
  - Enforce multiple-testing thresholds: genome-wide $\alpha = 5 \times 10^{-8}$ for GWAS, array-wide $\alpha = 9 \times 10^{-8}$ for Illumina EPIC/EPICv2 EWAS ($\alpha = 2.4 \times 10^{-7}$ for 450K), and exome-wide $\alpha = 2.5 \times 10^{-6}$ for gene-region Burden/SKAT.
  - Prefer `regionTest: "skat"` over unidirectional `"burden"` whenever protective and deleterious rare variants coexist (`protectiveFraction > 0`).
  - In `greml-prs-heritability`, remember that GREML variance scales quadratically with sample size ($\text{Var}(\hat{h}_G^2) \approx \frac{2}{N^2 v_G}$).
- **Mendelian Randomization & Observational Propensity-Score Weighting (`mendelian-randomization-mrnd`, `propensity-score-iptw-power`)**:
  - In MR, always report the first-stage instrument $F$-statistic in `extraMetrics` and warn of weak-instrument bias if $F < 10$.
  - In IPTW / Target Trial Emulation, compare raw `iptw_ate` against `overlap_ato` when propensity-score overlap is poor (`psCStatistic > 0.80`) and report Kish Effective Sample Size (`effectiveSampleSizeEss`).
- **Clinical Prediction Models, Phase II Oncology, Non-PH Survival & MRMC Imaging**:
  - *Multivariable prediction / clinical AI (`prediction-model-riley`)*: never use the legacy "10 EPV" rule of thumb; evaluate Riley Criteria 1–3 (`pmsampsize`) counting **all** candidate predictor degrees of freedom (`candidateParamsP`, including splines, dummy variables, and interactions), or use `modelStage: "binary_external_validation"` (`pmvalsampsize`) for O/E, calibration slope, and C-statistic precision.
  - *Single-arm two-stage Phase II (`simon-two-stage-phase2`)*: report exact Stage 1 (`r1/n1`), total (`r/n`), expected sample size under futility (`EN_p0`), and early-termination probability (`PET_p0`).
  - *Clinical non-inferiority & PK bioequivalence*: default to one-sided $\alpha = 0.025$ for non-inferiority (ICH E9) and one-sided $\alpha = 0.05$ (90% CI) for 80%–125% PK TOST (`crossover-2x2-be`, `higher-order-crossover`).
  - *Survival (`logrank-survival`, `rmst-nonph-survival`, `mixture-cure-survival`, `competing-risks-fine-gray`)*: use RMST or mixture-cure engines when immuno-oncology delayed separation or cured fractions violate proportional hazards, and Fine-Gray subdistribution hazards when competing mortality precludes the event of interest.
  - *Multi-reader imaging (`ccc-and-mrmc-diagnostic`)*: in `studyModality: "mrmc_obuchowski_roc"`, inspect `maxPowerInfiniteCasesAtJ`; if asymptotic power at $N \to \infty$ is below target power, advise increasing the number of readers (`numReadersJ`).

### Step 3: Run Sensitivity Grids & Optional WASM Monte Carlo Cross-Checks
- Supply comma-separated lists or range syntax on uncertain parameters (e.g. `"cvBio1": "0.30, 0.40, 0.50"`, `"sdBioLog2": "0.40, 0.50, 0.60"`, `"dropoutRate": 0.15`, `"power": "0.80, 0.90"`) in `pareto_evaluate_design` so investigators see how sample size scales across assumptions.
- On `rnaseq-nb-de`, `two-sample-means`, and `normality-tests-simulation`, set `runMonteCarlo: true` (`--mc`) when finite-sample simulation cross-verification is helpful.

### Step 4: Attach Reproducible R / Bioconductor & Python Verification
- Always call `pareto_export_verification` (`verify`) for the primary recommended row and present:
  1. **Summary table**: per-group $n$, total evaluable $N$, dropout-adjusted enrollment $N_{\text{enrolled}}$, achieved power, and $\alpha$ / BH-FDR;
  2. **Draft statistical methods paragraph** and primary peer-reviewed citation(s);
  3. **Stratified benchmark evidence tier** (state accurately whether the engine is verified against *live-executed R package outputs* [`RNASeqPower 1.54.0`, `pwr`, `PowerTOST`, `scPower::power.de` DE kernel], *published peer-reviewed numerical tables/analytical formulas*, or *exported R/Python verification scripts*—never overclaim live package verification where `benchmarkEvidence.tier` is `published_value_or_formula` or `exported_script_crosscheck`);
  4. **Runnable R / Bioconductor or Python (`scipy`) verification script** so the researcher or biostatistician can reproduce the exact calculation independently.

### Step 5: Preserve License & Research-Use Disclaimers
- Note that outputs are generated by **PARETO** (free for academic, educational, and noncommercial research under `PolyForm-Noncommercial-1.0.0`; commercial use requires a separate written license) and are provided **"AS IS" as a research study-design aid** without warranty or guarantee of IRB/regulatory acceptance.
