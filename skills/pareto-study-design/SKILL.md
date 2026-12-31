---
name: pareto-study-design
description: >-
  Deterministic statistical power, sample-size, minimum detectable effect-size (MDES),
  and experimental resource evaluation across 11 methodology domains, 55 engines, and
  296 presets using PARETO (bulk RNA-seq Negative Binomial / BH-FDR, multi-donor
  single-cell RNA-seq pseudobulk scPower, GWAS LD trend & QTL, WES/WGS rare-variant
  Burden & SKAT, Mendelian Randomization, microbiome PERMANOVA & Dirichlet-Multinomial,
  and 48 clinical trial & translational biostatistics designs). Use when designing
  studies, calculating cohort or donor sample sizes, evaluating statistical power,
  running multi-parameter sensitivity grids, converting effect sizes, generating
  permuted-block randomization schedules, or drafting reproducible R/Bioconductor and
  Python sample-size justifications.
---

# PARETO Deterministic Study-Design & Power Evaluation Skill

Use PARETO's deterministic IEEE-754 mathematical engines and Rust/WebAssembly Monte Carlo accelerator whenever a user asks for sample-size estimation, statistical power analysis, minimum detectable effect size (MDES), sequencing/donor resource allocation, effect-size conversion, or randomization schedules across genomics, multi-omics, and clinical trials.

> **Core Rule — Never Approximate Special Functions by Hand:**
> Do **not** guess or hand-approximate non-central $t$, non-central $F$, non-central $\chi^2$, Owen-Phillips TOST integrals, Negative Binomial incomplete-beta tails, 4-cumulant Liu-Tang-Zhang SKAT distributions, or Benjamini-Hochberg self-consistent $\alpha^*$ thresholds in prose. Always execute PARETO deterministically via its **MCP tools** (preferred when connected) or via [`scripts/pareto-cli.mjs`](./scripts/pareto-cli.mjs).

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
   node <path/to/this/skill>/scripts/pareto-cli.mjs search --query "scRNA-seq"
   node <path/to/this/skill>/scripts/pareto-cli.mjs search --procedure scrnaseq-pseudobulk-design

   # 2. Evaluate single point or multi-parameter Cartesian sensitivity grid (+ optional --mc WASM simulation)
   node <path/to/this/skill>/scripts/pareto-cli.mjs evaluate \
     --procedure rnaseq-nb-de \
     --target sample_size \
     --params '{"testScale":"nb_bh_fdr","readDepth":"20, 50","cvBio1":"0.35, 0.45","foldChange":2,"alpha":0.05,"power":0.8}' \
     --mc

   # 3. Export draft statistical methods paragraph, citations, benchmark tier, and R/Python verification scripts
   node <path/to/this/skill>/scripts/pareto-cli.mjs verify \
     --procedure rnaseq-nb-de \
     --params '{"testScale":"nb_bh_fdr","readDepth":20,"cvBio1":0.4,"foldChange":2}' \
     --row 0

   # 4. Toolbox: effect-size converter, permuted-block randomization CSV, or natural-language candidate parser
   node <path/to/this/skill>/scripts/pareto-cli.mjs toolbox --mode effect_size_converter --cohen-d 0.5 --p-treat 0.70 --p-ctrl 0.50
   node <path/to/this/skill>/scripts/pareto-cli.mjs toolbox --mode permuted_block_randomization --subjects 60 --strata 2 --seed 20261231
   ```

For the full 11-domain / 55-engine directory and key parameters, read [`references/ENGINE_CATALOG_AND_GUARDRAILS.md`](./references/ENGINE_CATALOG_AND_GUARDRAILS.md).

---

## Mandatory 5-Step Statistical Design Protocol

### Step 1: Discover Exact `procedureId` & Inspect Parameter Bounds First
- Call `pareto_search_procedures` (with `query` or `procedureId`) before calling `pareto_evaluate_design`.
- PARETO strictly rejects unknown parameter names and out-of-range values to prevent silent fallback to defaults. Always use the exact camelCase keys returned by the schema.
- If the user omitted critical nuisance parameters (such as biological `CV`, within-subject `CV_w`, cluster `ICC`, baseline control event rate, subpopulation frequency $\pi$, instrument $R_{ZX}^2$, or dropout rate), **do not silently invent a single point value**—either ask the user or explicitly state literature-typical ranges and evaluate a multi-value sensitivity grid.

### Step 2: Enforce Domain-Specific Biostatistical Guardrails
- **Multi-Donor Single-Cell RNA-Seq (`scrnaseq-pseudobulk-design`)**:
  - Biological donors (`n1`, `n2`) are the independent unit of replication—**never** treat cell count per donor as sample size $N$ (single-cell pseudoreplication).
  - Account jointly for cell-type frequency (`cellTypeFreq`), cells profiled per donor (`cellsPerDonor`), reads per cell (`readsPerCell`), and between-donor biological CV (`cvDonorBio`).
- **Bulk RNA-Seq & High-Dimensional Omics (`rnaseq-nb-de`, `microarray-rnaseq-fdr`)**:
  - Default to transcriptome-wide Benjamini-Hochberg FDR control (`testScale: "nb_bh_fdr"`, specifying `totalGenes` and `deGenes`). Reserve unadjusted `testScale: "hart_single"` (`RNASeqPower::rnapower`) for single pre-specified biomarkers or pre-adjusted $\alpha$.
- **GWAS & WES/WGS Rare-Variant Sequencing (`gwas-association-power`, `rare-variant-burden-skat`)**:
  - Enforce genome-wide significance $\alpha = 5 \times 10^{-8}$ for discovery GWAS (accounting for tag-SNP linkage disequilibrium $D'$ or $r^2$) and exome-wide $\alpha = 2.5 \times 10^{-6}$ (~20,000 protein-coding genes) for gene-region rare-variant scans unless testing a pre-specified candidate locus.
  - Prefer `regionTest: "skat"` over unidirectional `"burden"` whenever protective and deleterious rare variants may coexist (`protectiveFraction > 0`).
- **Mendelian Randomization (`mendelian-randomization-mrnd`)**:
  - Always inspect and report the first-stage instrument $F$-statistic returned in `extraMetrics` and warn of weak-instrument bias if $F < 10$.
- **Clinical Non-Inferiority, Bioequivalence TOST & Time-to-Event Survival**:
  - *Non-inferiority / superiority-by-margin*: default to one-sided $\alpha = 0.025$ (ICH E9); for two independent proportions, prefer Farrington-Manning RMLE score (`testMethod: "farrington_manning"`).
  - *Pharmacokinetic bioequivalence (`crossover-2x2-be`, `higher-order-crossover` `2x2x4` / `2x2x3` / `2x3x3`)*: use one-sided $\alpha = 0.05$ (corresponding to a 90% confidence interval) with exact Owen-Phillips TOST on `0.80`–`1.25` limits.
  - *Survival (`logrank-survival`)*: report **both** required total events ($D$) and required total enrolled subjects ($N$) under the specified accrual period, minimum follow-up duration, control median survival, and dropout rate.

### Step 3: Run Sensitivity Grids & Optional WASM Monte Carlo Cross-Checks
- Supply comma-separated lists or range syntax on uncertain parameters (e.g. `"cvBio1": "0.30, 0.40, 0.50"`, `"dropoutRate": 0.15`, `"power": "0.80, 0.90"`) in `pareto_evaluate_design` so investigators see how sample size scales across assumptions.
- On `rnaseq-nb-de`, `two-sample-means`, and `normality-tests-simulation`, set `runMonteCarlo: true` (`--mc`) when finite-sample simulation cross-verification is helpful.

### Step 4: Attach Reproducible R / Bioconductor & Python Verification
- Always call `pareto_export_verification` (`verify`) for the primary recommended row and present:
  1. **Summary table**: per-group $n$, total evaluable $N$, dropout-adjusted enrollment $N_{\text{enrolled}}$, achieved power, and $\alpha$ / BH-FDR;
  2. **Draft statistical methods paragraph** and primary peer-reviewed citation(s);
  3. **Stratified benchmark evidence tier** (state accurately whether the engine is verified against *live-executed R package outputs* [`RNASeqPower 1.54.0`, `pwr`, `PowerTOST`, `scPower::power.de` DE kernel], *published peer-reviewed numerical tables/analytical formulas*, or *exported R/Python verification scripts*—never overclaim live package verification where `benchmarkEvidence.tier` is `published_value_or_formula` or `exported_script_crosscheck`);
  4. **Runnable R / Bioconductor or Python (`scipy`) verification script** so the researcher or biostatistician can reproduce the exact calculation independently.

### Step 5: Preserve License & Research-Use Disclaimers
- Note that outputs are generated by **PARETO** (free for academic, educational, and noncommercial research under `PolyForm-Noncommercial-1.0.0`; commercial use requires a separate written license) and are provided **"AS IS" as a research study-design aid** without warranty or guarantee of IRB/regulatory acceptance.
