# PARETO 系统架构与 11 大生物信息学及生物统计方法域（55 核心引擎 / 296 设计预设）技术说明

> [!IMPORTANT]
> **独立方法学设计说明**：PARETO（*Power And Resource Evaluation for Trials and Omics*）全部统计分布、渐近近似、精确枚举及蒙特卡洛模拟算法均依据公开发表的生物信息学、统计遗传学与生物统计学原始论文及教科书（如 *Hart et al. 2013; Schmid et al. 2021; Purcell et al. 2003; Lee, Wu & Lin 2012; Brion et al. 2013; Burgess 2014; Kelly et al. 2015; Jung 2005; Cohen 1988; Chow, Shao, Wang & Lokhnygina 2018; Farrington & Manning 1990; Diletti et al. 1991; Schoenfeld 1983; Jennison & Turnbull 2000; Hussey & Hughes 2007; Sozu et al. 2015*）独立实现。本软件仅供科研方案设计与教学探索参考，按“原样（AS IS）”提供，不附带任何担保。

---

## 1. 正交方法学解耦：11 大独立方法域 + 假设类型正交筛选

为使生物信息学（转录组、单细胞、GWAS、测序罕见变异、孟德尔随机化、微生物组）与转化临床生物统计学设计在统一求解框架内无缝协同，PARETO `v0.2.0` 采用独立的 **二维正交分类体系**：

1. **主轴（11 大互不重叠的方法学域 `METHOD_DOMAINS`）**：按研究结局分布族与实验相关性结构，将 **55 个核心统计计算引擎（Engines）** 与 **296 个无重复设计预设（Presets）** 严格划分为 11 个互斥域（每个引擎与每个预设恰好归属唯一方法域，零跨类重复挂载、零孤儿条目）。
2. **副轴（假设检验类型筛选器 `HYPOTHESIS_FILTERS`）**：将差异性检验（`inequality`）、非劣效检验（`non_inferiority`）、双单侧等效检验（`equivalence` / TOST）、优效界值检验（`superiority`）与区间精度/参数估计（`estimation`）作为正交筛选维度。

```mermaid
flowchart LR
  A["1. 多组学与统计遗传学\n(Bulk RNA-Seq / scPower / GWAS / SKAT / MR / PERMANOVA)"] --> E["PARETO v0.2.0 确定性计算内核\n(11 方法域 · 55 引擎 · 296 无重复预设)"]
  B["2. 临床与转化统计分布族\n(连续 / 比例 / 生存 / 交叉 BE / 复合终点)"] --> E
  C["3. 正交假设筛选与网格扫描\n(差异 / 非劣效 / 等效 TOST / 优效界值 / 区间精度)"] --> E
  D["4. 本地核验与 AI Agent 工具层\n(32 KB Rust/WASM + MCP Server/Skill + 30 项分级基准 + R/Python 脚本)"] --> E
```

底层求解架构由 6 个可组合模块构成：
1. **通用求根与笛卡尔网格求解器（`universalSolver.ts`）**：支持样本量 `N`（离散单调二分 + 精确二项锯齿局部向下扫描 + 脱落率上取整膨胀）、统计把握度 `Power` 与最小可检出效应 `MDES`（Brent 求根），并支持 `"0.80, 0.90"`、`"10 to 50 by 10"`、`"5e-8, 2.5e-6, 0.05"` 多参数网格扫描。
2. **高精度 IEEE-754 特殊函数库（`distributions.ts`）**：Lanczos Gamma、连分数不完全 Beta/Gamma、精确负二项尾概率、Lenth AS 243 非中心 $t$、Owen-Phillips 精确双单侧 $t$（TOST）积分、非中心 $F$ 与非中心 $\chi^2$、Liu-Tang-Zhang 四阶累积量二次型分布、32 节点 Gauss-Legendre 数值求积。
3. **Rust / WebAssembly 蒙特卡洛加速器（`wasm-kernel/`）**：零依赖编译为 `32 KB` `wasm32-unknown-unknown`（`public/pareto_kernel.wasm`），在浏览器与 Node.js（MCP/CLI）两端同步启用 **Gamma-Poisson 负二项计数 Bulk RNA-Seq 差异表达**、**不等方差 Welch $t$** 与**偏度-峰度联合正态性检验**的蒙特卡洛模拟。
4. **交互式使用教程、统计方法草案与可复现验证脚本生成器**：内置 `TutorialHelpModal`（含 6 项多组学/遗传/临床一键示例数据集与 11 域总览），并为全部 55 个引擎输出带程序实际版本号与免责声明的研究方案统计方法草案（默认英文，支持 9 语种按需翻译）以及可独立运行的 **R / Bioconductor** 与 **Python (`scipy`)** 验证脚本。
5. **可选 AI 研究设计辅助层（`biostatCopilot.ts` / `onDeviceLlm.ts`）**：提供零配置离线规则解析（支持临床与多组学/统计遗传学场景识别）与启发式参数检查，并可选接入桌面浏览器端侧模型或用户自备密钥（BYOK，Gemini 模式默认预填具备 Google AI Studio 免费层的 `gemini-3.8-flash`）外部接口。AI 仅填充表单候选参数供用户审阅，绝不静默改动确定性统计算子的数学计算。
6. **原生 MCP Server、独立 CLI 与生物统计护栏 Agent Skill（`src/mcp/paretoMcpCore.ts`、`mcp/pareto-mcp.mjs`、`skills/pareto-study-design/SKILL.md`）**：零外部依赖编译为单文件可执行脚本，通过标准 JSON-RPC 2.0 `stdio` 协议（同时兼容换行分隔与 `Content-Length` 帧）向 Antigravity、Claude Desktop、Claude Code、Cursor 等科研 Agent 暴露 4 个确定性工具（`pareto_search_procedures`、`pareto_evaluate_design`、`pareto_export_verification`、`pareto_design_toolbox`）与严格参数防幻觉校验，消除大模型手算特殊函数的数值错误。

---

## 2. 11 大方法域与 55 个统计引擎清单及分级基准覆盖矩阵

当前自动化测试套件（`npm test`）包含：
- **30 项按证据等级分层的基准算例**，精确覆盖 **55 个统计引擎中的 24 个**（其中 **01. 多组学与统计遗传学域 7/7 引擎实现 100% 基准全覆盖**）：
  - **第一级（与实跑 R/Bioconductor/CRAN 软件输出一致，9 项）**：Bioconductor `RNASeqPower` 1.54.0（3 项：`n = 6.861294 -> 7`、`20.05164 -> 21`、`power = 0.7864965`）、CRAN `pwr`（3 项：ANOVA、$\chi^2$、Pearson $r$）、CRAN `PowerTOST`（2 项：$2 \times 2$ 与 $2 \times 2 \times 4$ 重复交叉 TOST），以及 `scPower::power.de`（`MKmisc` 2.0）DE 内核（1 项：匹配参数下 $\Delta\text{power} < 0.01$，样本量同为 `14`/组）；
  - **第二级（与已发表论文表值、文档参考值或解析公式一致，21 项）**：`GeneticsDesign::GPC` 文档参考值 / Purcell *et al.* (2003) 公式、`SKAT` / Liu *et al.* (2009)、`GWAPower`、Brion *et al.* (2013)、Burgess (2014)、Kelly *et al.* (2015)、Jung (2005)、Diletti *et al.* (1991)、Cohen (1988)、Zar (2010)、Chow *et al.* (2018)、Farrington & Manning (1990)、A'Hern (2001)、Schoenfeld (1983)、Walter *et al.* (1998)、Sozu *et al.* (2015)、Fritz & MacKinnon (2007)、Quan *et al.* (2010)、Wilks (1941) / Hahn & Meeker (1991)、Hanley & Lippman-Hand (1983)；
- 对**全部 55 个统计引擎与 296 个预设**执行自动化网格求解、KaTeX 公式渲染、报告与 R/Python 脚本生成、以及分类唯一性（零孤儿/零重复）回归测试。

| 方法域 | 引擎 ID | 统计模型与主要参考文献 | 验证覆盖状态 |
| :--- | :--- | :--- | :--- |
| **01. 多组学与统计遗传学设计**<br>`domain-omics-genetics` (7 引擎 / 39 预设) | `rnaseq-nb-de` | Bulk RNA-Seq 负二项计数差异表达（Hart et al. 2013 `RNASeqPower` & Bi & Liu 2016 BH-FDR + Rust/WASM 模拟） | **实跑软件输出一致** (`RNASeqPower` 1.54.0, 3 项: `fc2`, `fc15`, `manual-exact-pwr`) |
| | `scrnaseq-pseudobulk-design` | 多供体 scRNA-Seq Pseudobulk 分层负二项与等预算资源分配（Schmid et al. 2021 `scPower`） | **已发表公式 + DE 内核实跑对表** (`scPower::power.de` $\Delta\text{power} < 0.01$, `14`/组) |
| | `microarray-rnaseq-fdr` | 高通量转录组 / 蛋白质组 BH-FDR 控制精确样本量（Jung 2005 *Bioinformatics*） | **已发表表值一致** (`bench-jung-2005-fdr`) |
| | `gwas-association-power` | GWAS 双位点 LD Cochran-Armitage 趋势检验（Purcell et al. 2003 / `GPC` 文档值）与数量性状/eQTL（`GWAPower`） | **已发表数值/公式一致** (2 项: `bench-gpc-purcell-bioc-ld-exact`, `bench-gwas-qtl-genomewide-5e8`) |
| | `rare-variant-burden-skat` | 外显子/全基因组罕见变异 Burden 与 SKAT 四阶累积量非中心 $\chi^2$ 核检验（Lee et al. 2012; Liu et al. 2009） | **已发表解析公式一致** (`bench-skat-lee-2012-bidirectional`) |
| | `mendelian-randomization-mrnd` | 单样本 2SLS 连续结局（Brion et al. 2013 `mRnd`）与两样本二分类结局孟德尔随机化（Burgess 2014） | **已发表表值/公式一致** (2 项: `bench-mrnd-brion-2013-table1`, `bench-mr-burgess-2014-binary`) |
| | `microbiome-permanova-dmm` | 微生物组/空间组学成对距离 PERMANOVA $\omega^2$（Kelly et al. 2015）与 Dirichlet-Multinomial（La Rosa et al. 2012） | **已发表解析公式一致** (`bench-permanova-kelly-2015`) |
| **02. 连续指标与非参数秩比较**<br>`domain-continuous` (5 引擎 / 45 预设) | `one-sample-mean` | 单样本均值精确非中心 $t$ / $Z$（差异/非劣效/优效/TOST, Chow et al. 2018） | 自动化回归 + R/Python 脚本 |
| | `paired-means` | 配对均值精确非中心 $t$（$\sigma_d$ 或前后测相关 $\rho$, Zar 2010） | **已发表公式一致** (`bench-paired-t-d05`) |
| | `two-sample-means` | 两独立均值等方差非中心 $t$ / Welch $t$ / $Z$（Cohen 1988; Chow et al. 2018） | **已发表表值/公式一致** (2 项: `bench-two-means-cohen-d05`, `bench-two-means-ni`) |
| | `one-way-anova` | 单因素多组方差分析精确非中心 $F$（Cohen 1988） | **实跑软件输出一致** (CRAN `pwr`, `bench-anova-cohen`) |
| | `nonparametric-mann-whitney` | Mann-Whitney-Wilcoxon 秩和检验（Noether 1987） | 自动化回归 + R/Python 脚本 |
| **03. 比例与分类列联表**<br>`domain-proportions` (5 引擎 / 39 预设) | `one-proportion` | 单样本比例精确二项枚举与正态 $Z$（A'Hern 2001; Fleiss et al. 2003） | **已发表表值一致** (`bench-ahern-2001-phase2-exact`) |
| | `paired-proportions-mcnemar` | 配对二分类 McNemar 非条件检验（Connor 1987） | 自动化回归 + R/Python 脚本 |
| | `two-proportions` | 两独立比例 Pooled/Wald/Yates $Z$ 与 Farrington-Manning (1990) 得分法 | **已发表公式一致** (2 项: `bench-farrington-manning-1990`, `bench-chow-wald-ni-prop`) |
| | `chi-square-proportions` | 列联表与拟合优度精确非中心 $\chi^2$（Cohen 1988） | **实跑软件输出一致** (CRAN `pwr`, `bench-chisq-cohen`) |
| | `stratified-cmh-proportions` | 分层 Cochran-Mantel-Haenszel 共同 OR 检验（Woolson et al. 1986） | 自动化回归 + R/Python 脚本 |
| **04. 生存时间、事件率与复合终点**<br>`domain-survival-rates` (5 引擎 / 26 预设) | `logrank-survival` | Logrank / Cox 比例风险（Schoenfeld 1983; Freedman 1982; Lachin & Foulkes 1986） | **已发表公式一致** (`bench-schoenfeld-1983`) |
| | `two-poisson-rates` | 两泊松事件发生率与疫苗保护效力 $VE = 1 - RR$ | 自动化回归 + R/Python 脚本 |
| | `negative-binomial-rates` | 过离散负二项复发事件率比（Zhu & Lakkis 2014 Method 3） | 自动化回归 + R/Python 脚本 |
| | `win-ratio-composite` | 分层复合终点 Win-Ratio 渐近检验（Yu & Ganju 2022） | 自动化回归 + R/Python 脚本 |
| | `co-primary-multiple-endpoints` | 共同主要终点与多重主要终点多维正态积分（Sozu et al. 2015） | **已发表表值一致** (`bench-sozu-coprimary-2015`) |
| **05. 交叉设计、生物等效性与动力学**<br>`domain-crossover-pk` (4 引擎 / 27 预设) | `crossover-2x2-be` | $2 \times 2$ 交叉生物等效性精确 Owen-Phillips TOST（Diletti et al. 1991） | **实跑软件输出 + 已发表表值一致** (CRAN `PowerTOST` & Diletti 1991, `bench-be-diletti-1991`) |
| | `higher-order-crossover` | 高阶重复交叉（`2×2×4`/`2×2×3`/`2×3×3`）与 Williams 交叉（PowerTOST） | **实跑软件输出一致** (CRAN `PowerTOST`, `bench-be-2x2x4-replicate`) |
| | `crossover-binary-proportions` | $2 \times 2$ 交叉二分类周期校正检验（Lui & Cumberland 2001） | 自动化回归 + R/Python 脚本 |
| | `michaelis-menten-kinetics` | 米氏酶动力学 $2 \times 2$ Fisher 信息矩阵与 Dette-Wong D-最优设计 | 自动化回归 + R/Python 脚本 |
| **06. 序贯、适应性、贝叶斯与多中心桥接**<br>`domain-adaptive-bayesian` (6 引擎 / 29 预设) | `group-sequential` | Lan-DeMets 成组序贯期中边界（O'Brien-Fleming / Pocock / HSD） | 自动化回归 + R/Python 脚本 |
| | `conditional-power-ssr` | 期中条件把握度与有望区自适应样本量重估（Mehta & Pocock 2011） | 自动化回归 + R/Python 脚本 |
| | `mams-platform-design` | 多臂多阶段共享对照平台试验 MAMS（Magirr, Jaki & Whitehead 2012） | 自动化回归 + R/Python 脚本 |
| | `bayesian-assurance` | 先验分布 Gauss-Legendre 积分无条件成功概率（O'Hagan & Stevens 2001） | 自动化回归 + R/Python 脚本 |
| | `bayesian-crm-and-posterior` | 共轭后验决策（Spiegelhalter 2004）与 I 期 CRM 剂量探索（Cheung 2013） | 自动化回归 + R/Python 脚本 |
| | `bridging-study-iche5` | 国际多中心区域亚组疗效保留一致性（Quan et al. 2010 Table II） | **已发表表值一致** (`bench-quan-iche17-bridging`) |
| **07. 整群随机、纵向混合模型与单病例**<br>`domain-clustered-longitudinal` (4 引擎 / 18 预设) | `cluster-randomized` | 平行整群随机试验（含 ICC 与簇大小变异系数 CV 修正） | 自动化回归 + R/Python 脚本 |
| | `stepped-wedge-crd` | 阶梯楔形整群随机试验（Hussey & Hughes 2007） | 自动化回归 + R/Python 脚本 |
| | `longitudinal-gee-mixed` | 纵向重复测量混合效应模型 / GEE（Diggle et al. 2002） | 自动化回归 + R/Python 脚本 |
| | `single-case-abk-design` | 单病例 / N-of-1 $(AB)^K$ 自相关 AR(1) 交替设计（Rochon 1990） | 自动化回归 + R/Python 脚本 |
| **08. 回归模型、两部分模型与中介路径**<br>`domain-regression-mediation` (5 引擎 / 18 预设) | `linear-regression` | 多重线性回归精确非中心 $F$ 检验（Cohen 1988） | **已发表公式一致** (`bench-linear-reg-f2`) |
| | `logistic-regression` | 多因素 Logistic 回归样本量与共线性 VIF 修正（Hsieh et al. 1998） | 自动化回归 + R/Python 脚本 |
| | `cox-regression` | 多因素 Cox 比例风险回归样本量（Hsieh & Lavori 2000） | 自动化回归 + R/Python 脚本 |
| | `mediation-indirect-effect` | 中介效应联合显著性与 Sobel 检验（Fritz & MacKinnon 2007） | **已发表表值一致** (`bench-fritz-mackinnon-mediation`) |
| | `two-part-semicontinuous` | 零膨胀半连续数据两部分 $\chi^2_2$ 检验（Lachenbruch 2001） | 自动化回归 + R/Python 脚本 |
| **09. 诊断准确性、ROC 与一致性评价**<br>`domain-diagnostic-agreement` (7 引擎 / 21 预设) | `roc-auc` | 诊断试验 ROC 曲线下面积 AUC 检验（Hanley & McNeil 1982） | 自动化回归 + R/Python 脚本 |
| | `diagnostic-sensitivity-specificity` | 纳入患病率的灵敏度与特异度联合样本量（Buderer 1996） | 自动化回归 + R/Python 脚本 |
| | `bland-altman` | Bland-Altman 95% 一致性界限精确检验（Lu et al. 2016） | 自动化回归 + R/Python 脚本 |
| | `pearson-correlation` | Pearson 相关系数 Fisher-$z$ 变换检验 | **实跑软件输出一致** (CRAN `pwr`, `bench-pearson-corr`) |
| | `icc-agreement` | 组内相关系数 ICC 精确 $F$ 分布信度检验（Walter et al. 1998） | **已发表表值一致** (`bench-walter-icc-1998`) |
| | `cohen-kappa-agreement` | 评价者间一致性 Cohen's Kappa 检验（Flack et al. 1988; Cantor 1996） | 自动化回归 + R/Python 脚本 |
| | `cronbach-alpha` | 量表内部一致性 Cronbach's $\alpha$ 检验（Bonett 2002） | 自动化回归 + R/Python 脚本 |
| **10. 区间精度、参考值范围与安全监测**<br>`domain-precision-intervals` (3 引擎 / 19 预设) | `confidence-intervals-precision` | 均值置信区间（含 Kupper-Hafner 宽度覆盖概率）与比例 Wilson 半宽设计 | 自动化回归 + R/Python 脚本 |
| | `intervals-tolerance-exponential-pilot` | Howe 正态容忍区间、Wilks 非参数参考值范围、指数寿命 $\chi^2_{2d}$ 区间、Browne 先导 SD 上界 | **已发表表值一致** (`bench-wilks-clsi-ref-interval`) |
| | `variance-and-rare-events` | 单总体方差精确 $\chi^2$ 检验与罕见不良事件检出概率 $1-(1-p)^N$ | **已发表公式一致** (`bench-rule-of-three-surveillance`) |
| **11. 荟萃分析、分布质控与实验设计**<br>`domain-evidence-qc-doe` (4 引擎 / 15 预设) | `meta-analysis` | 固定效应与随机效应（异质性 $I^2$）Meta 分析把握度（Hedges & Pigott 2001） | 自动化回归 + R/Python 脚本 |
| | `normality-tests-simulation` | Rust/WASM 蒙特卡洛偏度-峰度联合正态性检验把握度 | 自动化回归 + R/Python 脚本 |
| | `quality-control-cpk` | 过程能力指数 $C_p / C_{pk}$ 检验（Bissell 1990） | 自动化回归 + R/Python 脚本 |
| | `doe-factorial-and-randomization` | $2^{k-p}$ 全析因/部分析因非中心 $F$ 设计（附分层区组随机化与效应量换算工具箱） | 自动化回归 + R/Python 脚本 |

> **注**：上表中共有 **24 个独立引擎**由 `src/validation/literatureBenchmarks.ts` 中的 **30 项分级基准算例**（9 项实跑软件包对表 + 21 项已发表数值/公式对表）实时核对（其中 `rnaseq-nb-de` 含 3 项，`gwas-association-power`、`mendelian-randomization-mrnd`、`two-sample-means`、`two-proportions` 各含 2 项，其余 19 个引擎各含 1 项，合计 $3 + 4 \times 2 + 19 = 30$ 项）。
