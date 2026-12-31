# PARETO — Power And Resource Evaluation for Trials and Omics

> **AI-assisted power and sample-size evaluation for trials and omics research**

**PARETO** (*Power And Resource Evaluation for Trials and Omics*) is a cross-platform (Web + WebAssembly + Tauri Desktop + MCP Server) bioinformatics, statistical genetics, and biostatistical power, sample-size, and experimental resource evaluation suite built from published statistical methodology, source-available and free for noncommercial and academic use.

- **Live Web Workstation (GitHub Pages)**: https://pingjie.github.io/PARETO/

## Core Highlights (`v0.3.0`)

- **11-Domain Trials & Multi-Omics Methodology Taxonomy (70 Statistical Engines / 390 Design Presets)**:
  - Organized into 11 non-overlapping study-design domains with hypothesis-type filtering (*Inequality, Non-Inferiority, Equivalence / TOST, Superiority by a Margin, Precision & Estimation*) and zero unimplemented placeholders:
    1. **Multi-Omics & Statistical Genetics (12 Engines / 72 Presets)**:
       - **Bulk RNA-Seq Negative Binomial Count DE (`rnaseq-nb-de`)**: Exact Hart, Therneau et al. (2013) Bioconductor `RNASeqPower::rnapower` depth × biological CV score model (verified against live-executed `RNASeqPower` 1.54.0 outputs) + transcriptome-wide Benjamini-Hochberg FDR control (Bi & Liu 2016) + compiled **Rust/WebAssembly 10,000× Gamma-Poisson Negative Binomial Monte Carlo simulator**.
       - **Multi-Donor Single-Cell RNA-Seq Pseudobulk & Iso-Budget Resource Allocation (`scrnaseq-pseudobulk-design`)**: Hierarchical donor-level Negative Binomial pseudobulk model avoiding single-cell pseudoreplication (Schmid et al. 2021 *Nat Commun* `scPower`; Zimmerman et al. 2021), decomposing expression detection probability × conditional BH-FDR power (matched-parameter DE kernel agrees with live `scPower::power.de` / `MKmisc` 2.0 within $\Delta\text{power} < 0.01$) with iso-budget Pareto `donors × cells/donor × reads/cell` resource allocation.
       - **Microarray & Normalized Omics BH-FDR (`microarray-rnaseq-fdr`)**: Jung (2005) *Bioinformatics* exact non-central $t$ / Normal-$Z$ BH-FDR sample size solver.
       - **Quantitative Proteomics DIA/DDA & TMTpro Mixed-Effects Design (`msstats-proteomics-design`)**: Linear mixed-effects protein variance decomposition ($\sigma_{\text{bio}}, \sigma_{\text{tech}}, \sigma_{\text{pep}}$, technical runs $R$, peptides per protein $F$, run-level missingness $\eta$) with proteome-wide Jung BH-FDR and exact non-central $t$ single-protein inference (Choi et al. 2014 *Bioinformatics* `MSstats`; Huang et al. 2020 `MSstatsTMT`; Kohler et al. 2023).
       - **Spatial Transcriptomics & Single-Cell Rare Subpopulation Capture & FOV Power (`spatial-scopit-fov-design`)**: Exact multinomial rare cell-subpopulation capture probability (`SCOPIT` dynamic recurrence for $K$ rare types at frequency $\pi$ requiring $\ge c_{\min}$ cells each; Davis, Gao & Navin 2019 *BMC Bioinformatics*) and multi-specimen spatial omics FOV/ROI niche differential-abundance power accounting for within-tissue spatial patchiness (Baker et al. 2023 *Nature Methods*).
       - **Epigenome-Wide DNA Methylation Array EWAS (`ewas-methylation-power`)**: Illumina EPICv2 ($\alpha = 9 \times 10^{-8}$, Mansell et al. 2019 *BMC Genomics*) and 450K ($\alpha = 2.4 \times 10^{-7}$) case-control and paired/twin longitudinal EWAS with baseline $\beta_0 \to \Delta M$ variance mapping, technical array measurement noise, and Houseman cell-type deconvolution collinearity $R_{\text{cell}}^2$ (Tsai & Bell 2015; Graw et al. 2019 `pwrEWAS`).
       - **GWAS Case-Control LD Trend, Quantitative QTL & Rare Low-Frequency Variant Power (`gwas-association-power`)**: Two-locus haplotype linkage disequilibrium ($D'$) Cochran-Armitage linear trend test (matching the published Purcell et al. 2003 two-locus LD trend formula and published `GeneticsDesign::GPC` reference value `0.396312`) and quantitative-trait / molecular eQTL/pQTL heritability ($h^2 \cdot r_{\text{LD}}^2$) power at $\alpha = 5 \times 10^{-8}$.
       - **WES/WGS Gene-Region Rare-Variant Burden & SKAT (`rare-variant-burden-skat`)**: Collapsing Burden test vs. Sequence Kernel Association Test (Lee, Wu & Lin 2012 *Biostatistics*) via the analytical 4-cumulant Liu-Tang-Zhang (2009) non-central $\chi_l^2(\delta^*)$ quadratic-form formula under bidirectional protective/deleterious variant mixtures at exome-wide $\alpha = 2.5 \times 10^{-6}$.
       - **SNP-Heritability (`GCTA-GREML`) & Polygenic Risk Score Validation (`greml-prs-heritability`)**: Unrelated quantitative and ascertained case-control liability-scale GREML SNP-heritability power ($\text{Var}(\hat{h}_G^2) \approx \frac{2}{N^2 v_G}$, $v_G = 2 \times 10^{-5}$; Visscher et al. 2014 *PLOS Genetics*) plus out-of-sample Polygenic Risk Score target-cohort validation power (`AVENGEME`, Dudbridge 2013 *PLOS Genetics*).
       - **Mendelian Randomization (`mendelian-randomization-mrnd`)**: One-sample 2SLS continuous MR with observational confounding adjustment (Brion, Shakhbazov & Visscher 2013 *Int J Epidemiol* `mRnd`) and two-sample binary-outcome MR (Burgess 2014) with automatic first-stage weak-instrument $F$-statistic checks ($F \ge 10$).
       - **Pooled CRISPR-Cas9 / CRISPRi Screen & Single-Cell Perturb-Seq (`crispr-pooled-screen-power`)**: Genome-wide pooled CRISPR Negative Binomial guide-to-gene aggregation with guide cleavage efficiency and BH-FDR control (`MAGeCK`, Li et al. 2014 *Genome Biology*; Hart et al. 2014 *Molecular Systems Biology*), plus single-cell Perturb-seq cells/sgRNA accounting for Poisson lentiviral MOI single-guide capture $\frac{\text{MOI}\cdot e^{-\text{MOI}}}{1 - e^{-\text{MOI}}}$ (Dixit et al. 2016 *Cell*).
       - **Microbiome & Spatial Omics Beta-Diversity PERMANOVA & Dirichlet-Multinomial (`microbiome-permanova-dmm`)**: Pairwise-distance PERMANOVA $\omega^2$ non-central $F$ solver (Kelly et al. 2015 *Bioinformatics* `micropower`) and overdispersed Dirichlet-Multinomial taxonomic composition Wald $\chi_{K-1}^2$ solver (La Rosa et al. 2012 *PLOS ONE* `HMP`).
    2. **Continuous & Rank Comparisons (5 Engines / 45 Presets)**: One-Sample / Paired / Two-Sample Exact & Welch $t$-tests, One-Way Non-Central $F$ ANOVA, and Noether Mann-Whitney-Wilcoxon Rank-Sum tests.
    3. **Proportions & Categorical Contingency (7 Engines / 49 Presets)**: Exact Binomial Enumeration & Normal $Z$ Single-Proportion tests, McNemar Matched-Pair Binary tests, **Exact $1:M$ Matched Case-Control Correlated Exposure OR (`matched-case-control-dupont`, Dupont 1988 *Biometrics* / `epiR::epi.sscc`)**, Two Independent Proportions (Pooled $Z$, Unpooled Wald, Yates CC, Farrington & Manning 1990 RMLE Score), **Ordered Categorical Proportional-Odds Cumulative Logit (`ordinal-proportional-odds`, Whitehead 1993 `Hmisc::posamsize` for mRS / WHO / Likert scales)**, $R \times C$ Non-Central $\chi^2$ Contingency tests, and Stratified Cochran-Mantel-Haenszel (CMH) tests.
    4. **Survival, Event Rates & Hierarchical Composites (8 Engines / 46 Presets)**: Schoenfeld / Freedman / Lachin-Foulkes Logrank & Cox PH Survival, **Competing-Risks Fine-Gray Subdistribution Hazards (`competing-risks-fine-gray`, Latouche et al. 2004 `cmprsk`)**, **Restricted Mean Survival Time $\Delta\text{RMST}(\tau)$ under Delayed Immuno-Oncology Separation (`rmst-nonph-survival`, Royston & Parmar 2013; Luo et al. 2019 `SSRMST`)**, **Proportional-Hazards Mixture Cure Survival (`mixture-cure-survival`, Wang, Zhang & Lu 2012 `NPHMC`)**, Poisson Event Rates & Vaccine Efficacy ($VE = 1 - RR$), Overdispersed Negative Binomial Rates (Zhu & Lakkis 2014), Yu & Ganju (2022) Win-Ratio Composite Endpoints, and Sozu et al. (2015) Multivariate Normal Co-Primary & Multiple Primary Endpoints.
    5. **Cross-Over, Bioequivalence & Nonlinear Kinetics (4 Engines / 27 Presets)**: $2 \times 2$ Cross-Over PK Bioequivalence (Exact Owen-Phillips TOST), Higher-Order & Replicated Cross-Over (`2×2×4`, `2×2×3`, `2×3×3`, `3×6×3` & `4×4` Williams, `3×3` Latin Square), Lui-Cumberland Cross-Over Binary Proportions, and Michaelis-Menten $2 \times 2$ Fisher Information Matrix Kinetics (Equispaced & Dette-Wong D-Optimal).
    6. **Sequential, Adaptive, Bayesian & MRCT (7 Engines / 36 Presets)**: **Simon Optimal, Minimax & Jung Admissible Two-Stage Phase II Oncology (`simon-two-stage-phase2`, Simon 1989; Jung et al. 2004)**, Lan-DeMets Group-Sequential Interim Boundaries (O'Brien-Fleming, Pocock, Hwang-Shih-DeCani), Conditional Power & Promising-Zone Sample Size Reestimation (SSR), Multi-Arm Multi-Stage (MAMS) Dunnett-Sequential Platform Trials, Prior-Integrated Bayesian Assurance, Conjugate Posterior Decision & Phase I Continual Reassessment Method (CRM) Dose-Finding, and ICH E5/E17 MRCT Regional Consistency (Quan et al. 2010).
    7. **Cluster-Randomized, Longitudinal & N-of-1 (5 Engines / 25 Presets)**: Parallel Cluster-Randomized Trials (with ICC and cluster-size CV), Hussey-Hughes Stepped-Wedge CRTs, Longitudinal Repeated-Measures Mixed Models / GEE, Rochon $(AB)^K$ Single-Case / N-of-1 AR(1) Phase-Reversal Designs, and **Two-Stage SMART Dynamic Treatment Regimes & mHealth Micro-Randomized Trials (`smart-mrt-adaptive-design`, Murphy 2005; Oetting et al. 2011; Liao et al. 2016 `MRTSampleSize`)**.
    8. **Regression, Generalized Models & Mediation (7 Engines / 30 Presets)**: **Multivariable Clinical Prediction / AI Model Development & External Validation (`prediction-model-riley`, Riley et al. 2019–2024 *BMJ* / *Stat Med* `pmsampsize` Criteria 1–4 & `pmvalsampsize` O/E, calibration slope, and C-statistic precision)**, **Propensity-Score IPTW, Overlap Weighting & Target Trial Emulation (`propensity-score-iptw-power`, Austin 2021; Li, Thomas & Li 2019 Kish VIF/ESS)**, Multiple Linear Regression Non-Central $F$, Hsieh Multivariable Logistic Regression, Hsieh-Lavori Cox PH Regression, Fritz & MacKinnon Joint-Significance & Sobel Mediation ($a \cdot b$), and Lachenbruch Zero-Inflated Two-Part Semicontinuous Models.
    9. **Diagnostic Accuracy, ROC & Agreement (8 Engines / 26 Presets)**: Hanley-McNeil ROC AUC, Buderer Prevalence-Adjusted Joint Sensitivity & Specificity, Bland-Altman Limits of Agreement (Lu et al. 2016), **Lin's Concordance Correlation Coefficient ($\rho_c$) & Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) Imaging ROC (`ccc-and-mrmc-diagnostic`, Lin 1989, 1992; Obuchowski 2000; Hillis 2007)**, Fisher-$z$ Pearson Correlation, Walter Exact-$F$ Intraclass Correlation (ICC), Cohen's Kappa Inter-Rater Agreement, and Bonett Cronbach's $\alpha$.
    10. **Precision, Reference Intervals & Safety Surveillance (3 Engines / 19 Presets)**: Confidence Interval Precision (Expected Half-Width & Coverage Probability), Howe Normal Tolerance / Wilks-CLSI Nonparametric Reference Intervals / Exponential Lifetime $\chi^2_{2d}$ CIs / Browne Pilot SD Upper Bounds, and Exact $\chi^2$ Variance & Post-Marketing Rare Adverse Event Detection.
    11. **Meta-Analysis, Distribution QC & Experimental Design (4 Engines / 15 Presets)**: Fixed & Random-Effects ($I^2$) Meta-Analysis Power, Rust/WASM Monte Carlo Skewness-Kurtosis Normality Power, Bissell Process Capability ($C_p / C_{pk}$), and $2^{k-p}$ Full & Fractional Factorial Design of Experiments (DOE).
- **Deterministic Numerical Kernel + 32 KB Rust WebAssembly Accelerator**:
  - Pure IEEE-754 TypeScript special functions (Lanczos Gamma, Lentz continued-fraction Incomplete Beta/Gamma, Negative Binomial tails, Lenth AS 243 Non-Central $t$, Phillips/Owen's $Q$ TOST integral, Non-Central $F$ and $\chi^2$, Liu 4-cumulant quadratic forms, 32-point Gauss-Legendre quadrature) paired with a zero-dependency compiled `wasm32-unknown-unknown` Rust Monte Carlo kernel (`wasm-kernel/` -> `public/pareto_kernel.wasm`) running across all modern desktop and mobile browsers without server uploads.
- **Built-In Tutorial, 1-Click Live Examples, Multi-Parameter Grid Sweep & SVG Power Curves**:
  - Top-bar **Tutorial & Docs** dialog provides a step-by-step guide, 6 one-click multi-omics/genetics/clinical example datasets, and a live 11-domain reference table. Supports multi-value grids (`0.80, 0.90`, `10 to 50 by 10`, `5e-8, 9e-8, 2.5e-6`) with Cartesian evaluation, CSV export, and Okabe-Ito colorblind-safe SVG vector curve export.
- **Draft Statistical Methods Statements, 9-Language UI & Reproducible R / Bioconductor & Python Code**:
  - Generates English draft sample-size justification paragraphs with on-demand UI translation across 9 languages (`English`, `简体中文`, `繁體中文`, `日本語`, `한국어`, `Español`, `Français`, `Deutsch`, `Português`), literature citations, and self-contained **R / Bioconductor** and **Python (`scipy`)** scripts so every calculation can be independently verified.
- **Optional AI Study-Design Assistant & Design Toolbox**:
  - Offline rule-based study-design parser (covering all clinical, translational, multi-omics, and statistical genetics study descriptions) + optional on-device browser AI (Chrome Prompt API / WebGPU WebLLM using permissive Apache-2.0 / MIT model presets) + optional user-configured BYOK LLM (Gemini defaulting to Free-Tier `gemini-3.8-flash`, OpenAI-compatible, or local Ollama), plus an interactive **Permuted-Block Stratified Randomization Generator (CSV)** and **Effect-Size Converter (`d / f / r / η² / OR / RR / NNT`)**. AI suggestions populate input parameters for user review and never alter deterministic solver math.
- **Stratified Literature & Reference Software Benchmark Suite**:
  - `npm test` runs **50 benchmark cases covering 39 of the 70 statistical engines—including 100% (`12/12`) of the Multi-Omics & Statistical Genetics engines**, explicitly stratified by verification tier alongside automated grid-execution, taxonomy-integrity, and KaTeX/code-generation checks across all **70 statistical engines** and **390 design presets**:
    - **Verified against live-executed R package outputs (9 cases)**: Bioconductor `RNASeqPower` 1.54.0 (`3` cases: `n = 6.861294 -> 7/arm`, `n = 20.05164 -> 21/arm`, `power = 0.7864965`), CRAN `pwr` (`3` cases: one-way ANOVA, contingency $\chi^2$, and Fisher-$z$ Pearson $r$), CRAN `PowerTOST` (`2` cases: $2 \times 2$ and $2 \times 2 \times 4$ replicate crossover BE TOST), and `scPower::power.de` (`MKmisc` 2.0) DE kernel (`1` case: matched parameters agree within $\Delta\text{power} < 0.01$—`n = 13`: `0.769` vs `0.760`; `n = 14`: `0.813` vs `0.809`, both yielding `14`/arm).
    - **Verified against published numerical values and analytical formulas (41 cases)**: Choi et al. (2014) `MSstats`, Davis, Gao & Navin (2019) `SCOPIT` exact multinomial recurrence, Mansell et al. (2019) EPIC EWAS, Visscher et al. (2014) `GCTA-GREML` Table 1 (`0.885379`), Li et al. (2014) `MAGeCK` Negative Binomial guide aggregation, Purcell et al. (2003) two-locus LD trend formula / published `GeneticsDesign::GPC` reference value (`0.396312`), Lee, Wu & Lin (2012) `SKAT` / Liu-Tang-Zhang (2009) non-central $\chi^2$ formula, Feng et al. (2011) `GWAPower`, Brion et al. (2013) `mRnd` Table 1, Burgess (2014) Eq. (4), Kelly et al. (2015) PERMANOVA non-central $F$, Jung (2005) Table 1, Riley et al. (2019/2020) `pmsampsize` worked examples (`662` binary, `918` continuous, `5143` survival), Simon (1989) Table 1 Optimal (`1/10, 5/29`) & Minimax (`1/15, 5/25`), Whitehead (1993) `Hmisc::posamsize`, Latouche et al. (2004) Fine-Gray, Royston & Parmar (2013) / Luo et al. (2019) RMST, Wang, Zhang & Lu (2012) `NPHMC`, Dupont (1988) / `epiR::epi.sscc` (`81` 1:1 & `51` 1:3 matched cases), Austin (2021) / Li et al. (2019) Overlap weighting, Murphy (2005) / Oetting et al. (2011) SMART, Liao et al. (2016) `MRTSampleSize`, Lin (1989, 1992) CCC, Diletti et al. (1991) Table 1, Cohen (1988), Zar (2010), Chow et al. (2018), Farrington & Manning (1990), A'Hern (2001) Table I, Schoenfeld (1983), Walter et al. (1998) Table II, Sozu et al. (2015) Table 2.1, Fritz & MacKinnon (2007) Table 3, Quan et al. (2010) Table II, Wilks (1941) / Hahn & Meeker (1991) Table A.14, and Hanley & Lippman-Hand (1983).
- **Model Context Protocol (MCP) Server, Standalone CLI & Agent Skill (`pareto-study-design`)**:
  - Ships a zero-dependency Node.js `stdio` MCP server ([`mcp/pareto-mcp.mjs`](./mcp/pareto-mcp.mjs), supporting both newline-delimited and `Content-Length` JSON-RPC 2.0 framing and loading the `32 KB` Rust/WASM Monte Carlo accelerator) paired with a biostatistical guardrail Agent Skill ([`skills/pareto-study-design/SKILL.md`](./skills/pareto-study-design/SKILL.md), auto-discovered via [`.agents/skills.json`](./.agents/skills.json)) so AI research and coding agents invoke deterministic special-function solvers rather than approximating power/sample-size math in prose.

## Quick Start & Reproducing Verification Tests

```bash
npm ci            # Install exact locked dependencies (Node.js >= 20)
npm test          # Run Vitest suite (50 benchmarks + 70-engine sweep + MCP/CLI/Skill integration tests)
npm run dev       # Start local workstation dev server
npm run build     # Type-check, build static web bundle (dist/), and bundle mcp/pareto-mcp.mjs
npm run lint      # Run Oxlint static analysis
```

## MCP Server, CLI & Agent Skill Integration

PARETO exposes **4 orthogonal read-only MCP tools** (`pareto_search_procedures`, `pareto_evaluate_design`, `pareto_export_verification`, `pareto_design_toolbox`), **3 MCP resources** (`pareto://catalog/domains`, `pareto://validation/benchmarks`, `pareto://license/notice`), and **1 study-design MCP prompt** (`pareto-study-design-review`).

### 1. Connect as an MCP Server (Antigravity / Claude Desktop / Claude Code / Cursor)

- **Opt-in local configuration**: `.mcp.json` is not tracked in git by default; copy [`mcp/mcp_config.example.json`](./mcp/mcp_config.example.json) to `.mcp.json` at the repository root (or add the entry below to your client's `mcp_config.json` / `claude_desktop_config.json`, replacing `/ABSOLUTE/PATH/TO/PARETO` with your local path) to enable MCP tools:

```json
{
  "mcpServers": {
    "pareto": {
      "command": "node",
      "args": ["/ABSOLUTE/PATH/TO/PARETO/mcp/pareto-mcp.mjs", "mcp"]
    }
  }
}
```

### 2. Use the `pareto-study-design` Agent Skill

- **In this workspace**: [`.agents/skills.json`](./.agents/skills.json) automatically registers [`skills/pareto-study-design/SKILL.md`](./skills/pareto-study-design/SKILL.md) (with progressive-disclosure catalog & guardrails in [`ENGINE_CATALOG_AND_GUARDRAILS.md`](./skills/pareto-study-design/references/ENGINE_CATALOG_AND_GUARDRAILS.md)).
- **Global agent installation**: Copy or symlink `skills/pareto-study-design` into `~/.gemini/config/skills/` or `~/.claude/skills/`.

### 3. Run Directly from the Command Line (Zero `node_modules` Needed at Runtime)

```bash
# Inspect engine parameter bounds & benchmark evidence tier
node mcp/pareto-mcp.mjs search --procedure msstats-proteomics-design

# Evaluate a multi-parameter sensitivity grid + 10,000x Rust/WASM Monte Carlo check
node mcp/pareto-mcp.mjs evaluate \
  --procedure rnaseq-nb-de \
  --params '{"testScale":"nb_bh_fdr","readDepth":"20, 50","cvBio1":"0.35, 0.45","foldChange":2}' \
  --mc

# Export draft statistical methods paragraph, citations, and runnable R/Bioconductor + Python scripts
node mcp/pareto-mcp.mjs verify \
  --procedure prediction-model-riley \
  --params '{"modelStage":"binary_development","prevalencePhi":0.174,"candidateParamsP":24,"r2Anticipated":0.288}'

# Run all 50 stratified benchmarks from CLI
node mcp/pareto-mcp.mjs benchmarks
```

### Recompiling the Rust WebAssembly Accelerator

```bash
rustc --target wasm32-unknown-unknown -C opt-level=3 -C lto=fat -C codegen-units=1 -C strip=symbols \
  --crate-type=cdylib wasm-kernel/src/lib.rs -o public/pareto_kernel.wasm
```

## Architecture & Methodology Reference

See [`docs/ARCHITECTURE_AND_ROADMAP.md`](./docs/ARCHITECTURE_AND_ROADMAP.md) for the mathematical specification of the 11 methodology domains, 70 core statistical engines, numerical solver architecture, and benchmark coverage matrix.

## Disclaimer & Intended Use

PARETO is a **research study-design and educational exploration tool**. It is **not** a medical device, Software as a Medical Device (SaMD), or clinical decision support tool, and must not be used for individual patient diagnosis, monitoring, or treatment decisions.

PARETO is provided **"AS IS", without warranty of any kind**, express or implied (see [`LICENSE`](LICENSE)). Outputs—including sample size and power calculations, heuristic design checks, AI-assisted parameter suggestions, and draft statistical methods paragraphs—**do not constitute statistical, regulatory, or legal advice and do not guarantee acceptance** by any Institutional Review Board (IRB), ethics committee, journal, or regulatory authority (such as FDA, EMA, NMPA, or PMDA). Users are solely responsible for independently verifying all assumptions and results with a qualified biostatistician and independent statistical software (e.g., the exported R or Python verification scripts) prior to protocol finalization, ethics review, grant submission, or regulatory filing.

---

**免责声明与预期用途**：PARETO 仅作为**科研方案设计与教学探索工具**提供，**不属于**医疗器械或个体临床诊疗决策支持软件，不得用于个体患者的诊断或治疗决策。本软件按“原样（AS IS）”提供，不附带任何明示或暗示担保。软件输出的样本量/把握度计算结果、参数启发式检查、AI 辅助参数建议及统计方法草案**不构成统计审评或法规意见，亦不保证通过伦理委员会（IRB/EC）、学术期刊或药监机构（FDA/EMA/NMPA/PMDA）审评**。在定稿研究方案、提交伦理审查或注册申报前，用户须由具备资质的生物统计师并使用独立统计软件（如导出的 R / Python 验证脚本）进行独立复核。

## Citation

If you use PARETO in your research, please cite (see [`CITATION.cff`](CITATION.cff)):

> Ping J. *PARETO: Power And Resource Evaluation for Trials and Omics* (Version 0.3.0). https://github.com/pingjie/PARETO

## License

PARETO is source-available and free for noncommercial use under the [PolyForm Noncommercial License 1.0.0](LICENSE). Personal research, academic and educational use, and use by noncommercial organizations are permitted at no charge.

**Commercial use requires a separate written license from the copyright holder.** This includes selling PARETO or a derivative work, offering it as a paid or hosted service, and using it in or for a commercial product, service, or for-profit operation. For commercial licensing, contact pingjie811@gmail.com.

Third-party components remain under their own licenses; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

---

PARETO 为源码可见，依据 [PolyForm Noncommercial License 1.0.0](LICENSE) 对非商业用途免费，包括个人研究、学术与教育用途及非商业组织使用。**商业使用（包括出售、收费托管服务、用于商业产品或营利性机构的业务）须事先取得版权持有人的书面商业授权**，联系 pingjie811@gmail.com。
