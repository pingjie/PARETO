# OUP *Bioinformatics* Application Note — Working Manuscript Draft (`PARETO v0.2.0`)

> [!IMPORTANT]
> **Pre-Submission Author Checklist (Do Not Finalize Before Confirming)**:
> 1. **Institutional IP & Copyright Holder Confirmation**: Verify university/employer IP ownership and funding acknowledgements before finalizing the copyright holder line and Conflict of Interest statement.
> 2. **Zenodo Archival DOI**: Archive the `v0.2.0` GitHub Release on Zenodo and replace `10.5281/zenodo.XXXXXXX` in *Availability and implementation* and [`CITATION.cff`](../CITATION.cff).
> 3. **Submission Category**: Select **Gene expression** or **Genetic and population analysis** (or **Systems biology**) in the OUP *Bioinformatics* ScholarOne portal. Target length: 2–4 typeset pages (~1,800–2,400 words + 1 multi-panel figure + 1 benchmark table).

---

## Title Options

- **Option A (*Genetic and population analysis* / *Gene expression*)**:
  **PARETO: a browser-native WebAssembly and MCP suite for power, sample-size, and resource evaluation across trials and multi-omics research**
- **Option B (*Concise Application Note style*)**:
  **PARETO: Power And Resource Evaluation for Trials and Omics**

**Author**: Jie Ping¹*
¹ *[Affiliation to be inserted by author]*
*To whom correspondence should be addressed: `pingjie811@gmail.com`

---

## Abstract

**Motivation:** Designing adequately powered genomic and translational studies requires navigating fragmented R/Bioconductor packages, command-line scripts, and legacy web calculators across bulk RNA-seq, multi-donor single-cell RNA-seq (scRNA-seq), genome-wide association studies (GWAS), rare-variant sequencing tests, Mendelian randomization (MR), microbiome community profiling, and clinical follow-up endpoints. Existing browser calculators frequently rely on ephemeral server backends, lack multi-parameter Cartesian sensitivity grids, or omit self-contained verification scripts, while general-purpose large language models (LLMs) frequently hallucinate special-function power calculations when queried directly.

**Results:** We present **PARETO** (*Power And Resource Evaluation for Trials and Omics*, `v0.2.0`), a zero-backend, cross-browser web workstation, local Model Context Protocol (MCP) server, and Agent Skill (`pareto-study-design`) providing deterministic power and sample-size evaluation across **55 statistical engines** and **296 study-design presets** organized into **11 orthogonal methodology domains**. PARETO's dedicated Multi-Omics & Statistical Genetics domain implements Negative Binomial count bulk RNA-seq power with Benjamini-Hochberg false discovery rate (BH-FDR) control and a 32 KB compiled Rust/WebAssembly Gamma-Poisson Monte Carlo simulator, hierarchical multi-donor scRNA-seq pseudobulk and iso-budget resource allocation (`scPower` decomposition), two-locus linkage disequilibrium GWAS Cochran-Armitage trend and QTL tests, 4-cumulant Liu-Tang-Zhang rare-variant Burden and SKAT quadratic-form power, continuous and binary Mendelian randomization with weak-instrument $F$-statistic checks, and pairwise-distance microbiome PERMANOVA / Dirichlet-Multinomial models alongside 48 clinical biostatistics engines. All calculations execute locally in IEEE-754 double precision without data upload, satisfy a 30-case stratified benchmark suite (9 cases verified directly against live-executed R package outputs and 21 against published peer-reviewed tables and analytical formulas), and export reproducible R/Bioconductor and Python (`scipy`) verification scripts.

**Availability and implementation:** PARETO is implemented in TypeScript, React, and Rust/WebAssembly (`wasm32-unknown-unknown`) and runs in all modern standard browsers (Chrome, Firefox, Safari, and Edge) at https://pingjie.github.io/PARETO/, as well as locally in Node.js (`>=20`) as a zero-dependency `stdio` MCP server and CLI (`mcp/pareto-mcp.mjs`). Source code is freely available for academic and noncommercial research under the PolyForm Noncommercial License 1.0.0 at https://github.com/pingjie/PARETO and archived at Zenodo (`https://doi.org/10.5281/zenodo.XXXXXXX`); commercial use requires a separate written license.

**Contact:** `pingjie811@gmail.com`

**Supplementary information:** Architectural specifications and full 30-case benchmark reproduction scripts are available in the repository documentation (`docs/ARCHITECTURE_AND_ROADMAP.md` and `src/validation/literatureBenchmarks.ts`).

---

## 1 Introduction

Sample size, statistical power, and sequencing/cohort resource estimation are foundational to reproducible experimental design in genomics and translational medicine. Underpowered transcriptomic or genetic cohorts inflate false non-discovery rates and the winner's curse, whereas naive cell-level power calculations in multi-donor single-cell experiments suffer from severe pseudoreplication (Zimmerman *et al.*, 2021; Schmid *et al.*, 2021). In practice, investigators designing translational multi-omics cohorts—for example, pairing bulk or single-cell transcriptomics with genetic association, Mendelian randomization validation, and clinical survival or biomarker ROC follow-up—must stitch together disparate tools such as Bioconductor `RNASeqPower` (Hart *et al.*, 2013), `scPower` (Schmid *et al.*, 2021), `GeneticsDesign::GPC` (Purcell *et al.*, 2003), `SKAT` (Lee *et al.*, 2012), `mRnd` (Brion *et al.*, 2013), `micropower` (Kelly *et al.*, 2015), and clinical trial packages (`PowerTOST`, `gsDesign`). Many existing web interfaces depend on hosted R/Shiny or CGI servers that go offline over time, restrict multi-parameter grid sweeps, or require uploading sensitive study assumptions.

PARETO (`v0.2.0`) addresses this gap by compiling exact and asymptotic statistical distributions alongside a zero-dependency Rust/WebAssembly simulation kernel directly into both a static, offline-capable browser application and a local Model Context Protocol (MCP) server + Agent Skill, while generating self-contained R/Bioconductor and Python scripts for every calculation row so results remain transparently auditable.

---

## 2 Methods and Implementation

### 2.1 Orthogonal 11-Domain Architecture and Universal Grid Solver

PARETO organizes **55 statistical engines** and **296 deduplicated presets** along two orthogonal axes: (i) 11 mutually exclusive outcome and correlation domains (led by Domain 01: *Multi-Omics & Statistical Genetics* with 7 engines and 39 presets, followed by 10 clinical and translational biostatistics domains), and (ii) 5 hypothesis framings (*Inequality*, *Non-Inferiority*, *Equivalence/TOST*, *Superiority by a Margin*, and *Precision/CI*). A universal root-finding dispatcher (`universalSolver.ts`) evaluates Cartesian multi-parameter sensitivity grids (e.g. `readDepth = "20, 50"`, `foldChange = "1.5, 2.0"`, or `alpha = "5e-8, 2.5e-6, 0.05"`), solving forward for integer sample size $N$ (via monotone bracketing with discrete local downward scan for non-monotone exact binomial sawtooth tails), achieved power $1 - \beta$, or minimum detectable effect size (Brent's method).

### 2.2 Multi-Omics and Statistical Genetics Kernels

1. **Bulk RNA-Seq Negative Binomial Counts (`rnaseq-nb-de`)**: Implements both the per-gene Negative Binomial score variance $(\mu^{-1} + \text{CV}^2)/n$ of Hart *et al.* (2013) (`RNASeqPower`) and transcriptome-wide Benjamini-Hochberg FDR control across $m$ tested genes with $m_1$ true differentially expressed genes by solving the self-consistent per-gene threshold $\alpha^* = \frac{q m_1 (1 - \beta(\alpha^*))}{(m - m_1)(1 - q)}$ (Jung, 2005; Bi and Liu, 2016). A compiled `wasm32-unknown-unknown` Rust routine (`wasm_simulate_rnaseq_nb_power`) executes 10,000 Gamma-Poisson Negative Binomial count simulations in `<15 ms` to cross-check finite-sample behavior.
2. **Multi-Donor scRNA-Seq Pseudobulk & Iso-Budget Frontier (`scrnaseq-pseudobulk-design`)**: Aggregates UMI counts at the donor × cell-type level to respect biological replication, factoring overall detection power into $P_{\text{overall}} = P_{\text{expr}}(C_{\min}, \mu_{\text{pb}}, \phi_{\text{bio}}) \times P_{\text{DE}}(\alpha_{\text{BH}}^*)$ via exact regularized incomplete-beta Negative Binomial and Binomial tails (Schmid *et al.*, 2021) while sweeping candidate `(cells/donor, reads/cell)` allocations under an equal sequencing + library preparation budget.
3. **GWAS LD Trend & QTL (`gwas-association-power`)**: Reconstructs the $2 \times 2$ disease-marker haplotype matrix under linkage disequilibrium $D'$, penetrances $(f_0, f_1, f_2)$, and Bayes case/control genotype frequencies to evaluate the exact 1-df non-central $\chi^2$ Cochran-Armitage trend test (Purcell *et al.*, 2003), alongside quantitative-trait/eQTL heritability models at $\alpha = 5 \times 10^{-8}$.
4. **Rare-Variant Burden & SKAT (`rare-variant-burden-skat`)**: Evaluates Beta(MAF; 1, 25)-weighted gene-region variance-component statistics $Q = \sum_{j=1}^J \lambda_j \chi_1^2(\delta_j)$ under bidirectional protective/deleterious mixtures via 4-cumulant Liu-Tang-Zhang (2009) non-central $\chi_l^2(\delta^*)$ matching (analytical Liu *et al.*, 2009 formula; Lee *et al.*, 2012).
5. **Mendelian Randomization (`mendelian-randomization-mrnd`) and Microbiome Profiling (`microbiome-permanova-dmm`)**: Implements 2SLS continuous MR accounting for observational confounding ($\beta_{\text{OLS}} \ne \beta_{YX}$; Brion *et al.*, 2013), two-sample binary MR (Burgess, 2014) with first-stage $F = \frac{(N - K - 1) R_{ZX}^2}{K(1 - R_{ZX}^2)}$ diagnostics, pairwise-distance PERMANOVA $\omega^2$ non-central $F_{G-1, N-G}(\lambda)$ power (Kelly *et al.*, 2015), and overdispersed Dirichlet-Multinomial Wald $\chi_{K-1}^2$ power (La Rosa *et al.*, 2012).

### 2.3 Cross-Browser Workstation, MCP Server, Agent Skill & Verification Workflow

All mathematical engines execute client-side without external server calls across desktop and mobile Chrome, Firefox, Safari, and Edge. An interactive **Tutorial & Docs** dialog supplies six one-click multi-omics, genetics, and clinical example workflows. Every output row generates (i) publication-ready Okabe-Ito colorblind-safe vector SVG curves and CSV tables, (ii) draft statistical methods paragraphs (English by default, with optional 9-language translation), and (iii) standalone R/Bioconductor and Python (`scipy`) scripts. For AI-assisted bioinformatics workflows, PARETO also ships a zero-dependency Node.js `stdio` **Model Context Protocol (MCP) server** (`mcp/pareto-mcp.mjs`, exposing `pareto_search_procedures`, `pareto_evaluate_design`, `pareto_export_verification`, and `pareto_design_toolbox` with strict parameter schema validation) paired with a methodological guardrail **Agent Skill** (`skills/pareto-study-design/SKILL.md`), ensuring LLM agents delegate all special-function calculations to the deterministic solver rather than approximating numbers in prose.

---

## 3 Validation Against Executed Reference Packages and Published Tables

PARETO embeds an automated 30-case benchmark suite (`npm test` and in-app *Literature Benchmarks* dialog) spanning 24 of the 55 engines, including **100% (`7/7`) of the Multi-Omics & Statistical Genetics engines** (Table 1), stratified into 9 cases verified directly against live-executed R packages (`RNASeqPower` 1.54.0 [3], `pwr` [3], `PowerTOST` [2], and `scPower::power.de` / `MKmisc` 2.0 [1]) and 21 cases verified against published numerical values and analytical formulas.

| Engine (`procedureId`) | Benchmark Case & Verification Evidence Tier | Reference Value | PARETO `v0.2.0` |
| :--- | :--- | :--- | :--- |
| `rnaseq-nb-de` | Live Bioconductor `RNASeqPower 1.54.0`: `rnapower(20, cv=0.4, effect=2, alpha=0.05, power=0.8)` | `n = 6.861294 -> 7`/arm | **`7`/arm** |
| `rnaseq-nb-de` | Live Bioconductor `RNASeqPower 1.54.0`: `rnapower(50, cv=0.6, effect=2, n=12, alpha=0.05)` | `Power = 0.7864965` | **`0.786497`** |
| `scrnaseq-pseudobulk-design` | Schmid *et al.* (2021) Eq. (2) + live `scPower::power.de` (`MKmisc` 2.0: `n=13`: `0.769` vs `0.760`; `n=14`: `0.813` vs `0.809`) | `n = 14` donors/arm | **`14`/arm** |
| `gwas-association-power` | Purcell *et al.* (2003) formula / published `GeneticsDesign::GPC` reference value ($D' = 0.90$, $500/500$) | `Power = 0.396312` | **`0.396312`** |
| `gwas-association-power` | Quantitative GWAS analytical non-central $\chi_1^2$ at $\alpha = 5 \times 10^{-8}$, $h^2 = 1\%$, Power = 80% (`GWAPower`) | `N = 3,921` | **`3,921`** |
| `rare-variant-burden-skat` | Analytical SKAT / Liu-Tang-Zhang (2009) non-central $\chi_{10}^2(\lambda = 48.902)$ at $\alpha = 2.5 \times 10^{-6}$ (50% protective) | `Power = 0.834051` | **`0.834051`** |
| `mendelian-randomization-mrnd` | Published Brion *et al.* (2013) `mRnd` Table 1 / formula ($N = 10{,}000$, $R_{ZX}^2 = 0.01$, $\beta_{YX} = 0.30$) | `Power = 0.854` (`0.85`) | **`0.854322`** |
| `mendelian-randomization-mrnd` | Published Burgess (2014) Eq. (4) binary MR ($R_{ZX}^2 = 2\%$, $K = 50\%$, $\text{OR} = 1.30$, Power = 80%) | `N = 22,805` | **`22,805`** |
| `microbiome-permanova-dmm` | Published Kelly *et al.* (2015) PERMANOVA exact $F_{1, N-2}(\lambda = N\omega^2/(1-\omega^2))$ ($\omega^2 = 0.05$) | `n = 76`/group (`N = 152`) | **`76`/group** |
| `microarray-rnaseq-fdr` | Published Jung (2005) *Bioinformatics* Table 1 ($m = 4{,}000$, $m_1 = 40$, FDR = 1%, Power = 60%) | `n = 34`/arm | **`34`/arm** |
| `higher-order-crossover` | Live CRAN `PowerTOST`: `sampleN.TOST(design="2x2x4", CV=0.30, theta0=0.95)` | `N = 20` | **`20`** |

---

## Statements & Declarations (Draft Placeholders)

- **Conflict of interest:** J.P. is the developer of PARETO and retains commercial licensing rights outside the academic and noncommercial grant of the PolyForm Noncommercial License 1.0.0. *[Confirm with institutional policy before submission.]*
- **Funding:** *[Insert funding source or "None declared" after institutional IP review.]*
- **AI-assisted development disclosure:** *[Disclose AI coding/editing assistance per OUP Author Guidelines prior to submission, confirming all statistical formulas and numerical benchmarks were independently verified against reference software and primary literature.]*
