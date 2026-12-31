import {
  chiSquareCdf,
  chiSquareQuantile,
  fDistCdf,
  fDistQuantile,
  normalCdf,
  normalQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

export const SPECIALIZED_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'cox-regression',
    categoryId: 'regression',
    crossCategories: ['survival-analysis'],
    nameEn: 'Cox Proportional Hazards Regression (Hsieh & Lavori 2000 — Multivariable VIF)',
    nameZh: '多因素 Cox 比例风险回归（Hsieh & Lavori 2000 — 连续/二分类协变量与共线性校正）',
    summaryEn:
      'Power and sample size for multivariable Cox PH regression testing hazard ratio per 1-SD (or binary exposure) accounting for overall event rate and covariate R².',
    summaryZh:
      '用于生存队列研究或生物标志物多因素 Cox 回归（Hsieh & Lavori 2000），纳入结局总事件发生概率与自变量共线性 R² 膨胀因子。',
    formulaLatex:
      'D = \\frac{(z_{1-\\alpha/2} + z_{1-\\beta})^2}{\\sigma_X^2 [\\ln(\\text{HR})]^2 (1 - R^2)}, \\quad N = \\frac{D}{P_{\\text{event}}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'hazardRatio',
    effectSearchBounds: () => [1.02, 10.0],
    minN1: 15,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Target power',
        hintZh: '目标把握度',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Alpha (α)',
        labelZh: '双侧检验水准 (α)',
        hintEn: '0.05 two-sided',
        hintZh: '双侧检验水准',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Total Cohort Size (N)',
        labelZh: '队列总样本量 (N)',
        hintEn: 'Total cohort subjects',
        hintZh: '队列总人数 N',
        type: 'number',
        defaultValue: 300,
        min: 15,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'hazardRatio',
        labelEn: 'Hazard Ratio per Unit X (HR)',
        labelZh: '自变量每变化 1 单位的风险比 (HR)',
        hintEn: 'HR ≠ 1, e.g. 1.50',
        hintZh: '目标 HR，支持多值输入 "1.3, 1.5, 1.8"',
        type: 'number',
        defaultValue: 1.5,
        min: 0.05,
        max: 20,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'sdX',
        labelEn: 'SD of Predictor X (σ_X; use 0.5 for 1:1 binary X)',
        labelZh: '自变量标准差 σ_X（标准化连续变量填 1；1:1 二分类填 0.5）',
        hintEn: '1.0 for standardized continuous X; sqrt(p(1-p)) for binary X',
        hintZh: '标准化连续变量填 1.0；二分类暴露填 sqrt(p*(1-p))',
        type: 'number',
        defaultValue: 1.0,
        min: 0.05,
        max: 100,
        step: 0.1,
      },
      {
        key: 'eventRate',
        labelEn: 'Overall Cohort Event Rate (P_event)',
        labelZh: '队列总体终点事件发生比例 (P_event)',
        hintEn: 'Proportion experiencing the event (0.01 to 1.0)',
        hintZh: '随访期内发生终点事件的比例（0.01 ~ 1.0）',
        type: 'number',
        defaultValue: 0.3,
        min: 0.005,
        max: 1,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'r2Other',
        labelEn: 'Covariate R² (X1 Regressed on Other Covariates)',
        labelZh: '与其他协变量的多重决定系数 R²',
        hintEn: '0 for univariate; 0.20 inflates N by 1.25x',
        hintZh: '单因素填 0；多因素共线性校正 R²',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期失访率',
        hintEn: '0 to 0.80',
        hintZh: '预期失访率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (totalN, params) => {
      const hr = Math.max(0.02, Number(params.hazardRatio ?? 1.5));
      const sdX = Math.max(1e-4, Number(params.sdX ?? 1.0));
      const pEv = Math.min(1, Math.max(0.001, Number(params.eventRate ?? 0.3)));
      const r2 = Math.min(0.98, Math.max(0, Number(params.r2Other ?? 0.15)));
      const alpha = Number(params.alpha ?? 0.05);
      const eventsD = totalN * pEv;
      const zMean = Math.sqrt(eventsD * (1 - r2)) * sdX * Math.abs(Math.log(hr));
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
      return {
        power: Math.min(1, Math.max(0, power)),
        n1: totalN,
        totalN,
        effectSize: hr,
        effectLabelEn: 'Hazard Ratio',
        effectLabelZh: '风险比 HR',
        extraMetrics: { requiredEvents: Math.ceil(eventsD), vif: Number((1 / (1 - r2)).toFixed(3)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多因素 Cox 比例风险回归样本量说明】依据 Hsieh & Lavori (2000) 公式，设自变量标准差 σ_X = ${row.params.sdX}、目标风险比 HR = ${row.effectSize}、总体事件发生率 ${row.params.eventRate}、协变量多重相关 R² = ${row.params.r2Other}，双侧 α = ${row.alpha} 下需总样本 N = ${row.totalN} 例（包含预期事件 ${row.extraMetrics?.requiredEvents} 例），把握度 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Hsieh & Lavori's (2000) multivariable Cox regression formula (HR = ${row.effectSize}, σ_X = ${row.params.sdX}, event rate = ${row.params.eventRate}, R² = ${row.params.r2Other}, two-sided α = ${row.alpha}), N = ${row.totalN} subjects (${row.extraMetrics?.requiredEvents} events) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Hsieh & Lavori (2000) Multivariable Cox Regression Verification
N <- ${row.totalN}; hr <- ${row.effectSize}; sdx <- ${row.params.sdX}; pev <- ${row.params.eventRate}; r2 <- ${row.params.r2Other}; alpha <- ${row.alpha}
D <- N * pev; z_mean <- sqrt(D * (1 - r2)) * sdx * abs(log(hr))
power <- 1 - pnorm(qnorm(1 - alpha/2) - z_mean)
cat(sprintf("Total N=%d, Events=%.1f, Power=%.5f\\n", N, D, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, hr, sdx, pev, r2, alpha = ${row.totalN}, ${row.effectSize}, ${row.params.sdX}, ${row.params.eventRate}, ${row.params.r2Other}, ${row.alpha}
D = N * pev; z_mean = math.sqrt(D * (1 - r2)) * sdx * abs(math.log(hr))
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - z_mean)
print(f"Total N={N}, Events={D:.1f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Hsieh, F. Y., & Lavori, P. W.',
        year: 2000,
        title: 'Sample-size calculations for the Cox proportional hazards regression model with nonbinary covariates',
        journal: 'Controlled Clinical Trials, 21(6), 552-560',
      },
    ],
  },

  {
    id: 'cronbach-alpha',
    categoryId: 'correlation',
    nameEn: "Cronbach's Coefficient Alpha Reliability Test (Bonett 2002)",
    nameZh: '量表信度 Cronbach’s α 系数检验（Bonett 2002 精确对数变换法）',
    summaryEn:
      'Power and sample size for questionnaire/scale validation testing Cronbach’s α1 against a minimum acceptable reliability α0 across k scale items (Bonett 2002).',
    summaryZh:
      '问卷与临床量表研制专用（Bonett 2002）：检验包含 k 个条目的量表内部一致性系数 Cronbach’s α1 是否显著高于最低信度标准 α0（如 0.70）。',
    formulaLatex:
      'Z = \\frac{\\ln[(1 - \\alpha_0)/(1 - \\alpha_1)]}{\\sqrt{2k / [(k - 1)(N - 2)]}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 6,
    parameters: [
      {
        key: 'kItems',
        labelEn: 'Number of Scale Items (k ≥ 2)',
        labelZh: '量表条目数 (k ≥ 2)',
        hintEn: 'Number of items in the questionnaire/domain',
        hintZh: '量表或维度的题目数量',
        type: 'number',
        defaultValue: 10,
        min: 2,
        max: 200,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Target power',
        hintZh: '目标把握度',
        type: 'number',
        defaultValue: 0.9,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Significance Level (α)',
        labelZh: '双侧检验水准 (α)',
        hintEn: '0.05 two-sided',
        hintZh: '双侧检验水准',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '受试者例数 (N)',
        hintEn: 'Respondents N',
        hintZh: '调查对象例数',
        type: 'number',
        defaultValue: 80,
        min: 6,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'ca0',
        labelEn: 'Null Benchmark Cronbach Alpha (CA0)',
        labelZh: '最低可接受信度基准 (CA0)',
        hintEn: 'Typically 0.70',
        hintZh: '常用最低信度标准 0.70',
        type: 'number',
        defaultValue: 0.7,
        min: 0.1,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'ca1',
        labelEn: 'Expected True Cronbach Alpha (CA1)',
        labelZh: '预期真实 Cronbach α (CA1)',
        hintEn: 'Expected reliability > CA0, e.g. 0.80 or 0.85',
        hintZh: '预期量表达到的信度，如 "0.80, 0.85"',
        type: 'number',
        defaultValue: 0.82,
        min: 0.2,
        max: 0.99,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Invalid Questionnaire Rate',
        labelZh: '预计无效问卷率',
        hintEn: '0 to 0.80',
        hintZh: '预计无效问卷比例',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const k = Math.max(2, Math.round(Number(params.kItems ?? 10)));
      const ca0 = Math.min(0.98, Math.max(0.01, Number(params.ca0 ?? 0.7)));
      const ca1 = Math.min(0.995, Math.max(ca0 + 0.005, Number(params.ca1 ?? 0.82)));
      const alpha = Number(params.alpha ?? 0.05);
      // Bonett (2002) exact F-distribution equivalent: F_stat ~ F(df1 = N - 1, df2 = (N - 1)*(k - 1))
      const df1 = n - 1;
      const df2 = (n - 1) * (k - 1);
      const ratio = (1 - ca1) / (1 - ca0);
      const fCrit = fDistQuantile(1 - alpha / 2, df1, df2);
      const power = 1 - fDistCdf(ratio * fCrit, df1, df2);
      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: ca1,
        effectLabelEn: "Cronbach's α1",
        effectLabelZh: "预期信度 α1",
        extraMetrics: { kItems: k, df1, df2 },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【量表信度 Cronbach's α 样本量说明】依据 Bonett (2002) 公式，对于包含 k = ${row.params.kItems} 个条目的量表，为检验其内部一致性 Cronbach's α1 = ${row.effectSize} 显著高于基准值 α0 = ${row.params.ca0}（双侧 α = ${row.alpha}），共需有效问卷 N = ${row.totalN} 份，把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Bonett's (2002) Cronbach's alpha reliability test for a k = ${row.params.kItems}-item scale (H0: α = ${row.params.ca0} vs H1: α = ${row.effectSize}, two-sided α = ${row.alpha}), N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Bonett (2002) Exact F-Test for Cronbach's Alpha Verification
N <- ${row.totalN}; k <- ${row.params.kItems}; ca0 <- ${row.params.ca0}; ca1 <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- N - 1; df2 <- (N - 1) * (k - 1)
power <- 1 - pf(((1 - ca1)/(1 - ca0)) * qf(1 - alpha/2, df1, df2), df1, df2)
cat(sprintf("N=%d, Items k=%d, Power=%.5f\\n", N, k, power))`,
    generatePythonCode: (row) => `from scipy import stats
N, k, ca0, ca1, alpha = ${row.totalN}, ${row.params.kItems}, ${row.params.ca0}, ${row.effectSize}, ${row.alpha}
df1, df2 = N - 1, (N - 1) * (k - 1)
power = 1.0 - stats.f.cdf(((1 - ca1)/(1 - ca0)) * stats.f.ppf(1 - alpha/2, df1, df2), df1, df2)
print(f"N={N}, Items k={k}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Bonett, D. G.',
        year: 2002,
        title: "Sample size requirements for testing and estimating coefficient alpha",
        journal: 'Journal of Educational and Behavioral Statistics, 27(4), 335-340',
      },
    ],
  },

  {
    id: 'meta-analysis',
    categoryId: 'meta-analysis',
    nameEn: 'Meta-Analysis Power & Required Studies (Fixed & Random Effects — Hedges & Pigott 2001)',
    nameZh: 'Meta 荟萃分析把握度与纳入研究数估算（固定/随机效应异质性模型 — Hedges & Pigott 2001）',
    summaryEn:
      'Statistical power and required number of primary studies K in a fixed-effect or random-effects meta-analysis accounting for average study size n and between-study heterogeneity I².',
    summaryZh:
      '系统评价与荟萃分析规划专用（Hedges & Pigott 2001）：结合平均单个研究每组例数 n 与研究间异质性 I²，估算达到目标把握度所需纳入的独立临床研究篇数 K。',
    formulaLatex:
      'V_{\\text{RE}} = \\frac{V_{\\text{within}}}{K (1 - I^2)}, \\quad Z = \\frac{|d|}{\\sqrt{V_{\\text{RE}}}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 2, // n1 = number of studies K
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Meta-Analysis Power (1 - β)',
        labelZh: '目标荟萃分析把握度 (1 - β)',
        hintEn: 'Target power',
        hintZh: '目标把握度',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Alpha (α)',
        labelZh: '双侧检验水准 (α)',
        hintEn: '0.05 two-sided',
        hintZh: '双侧检验水准',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Number of Included Studies (K)',
        labelZh: '纳入独立研究数量 (K 篇)',
        hintEn: 'Number of studies in meta-analysis',
        hintZh: '纳入 Meta 分析的独立研究篇数 K',
        type: 'number',
        defaultValue: 8,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'perArmStudyN',
        labelEn: 'Average Per-Group Sample Size per Study (n_study)',
        labelZh: '平均每篇研究的单组样本量 (n_study)',
        hintEn: 'Mean subjects per arm in each primary trial',
        hintZh: '单个原始研究中每组的平均受试者例数',
        type: 'number',
        defaultValue: 40,
        min: 5,
        step: 5,
        allowGrid: true,
      },
      {
        key: 'pooledEffectD',
        labelEn: "Expected Pooled Standardized Mean Diff (SMD / Cohen's d)",
        labelZh: '预期合并标准化均数差 (SMD / d)',
        hintEn: 'e.g. 0.30',
        hintZh: '预期合并效应量 SMD，如 "0.25, 0.35"',
        type: 'number',
        defaultValue: 0.3,
        min: 0.02,
        max: 3,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'heterogeneityI2',
        labelEn: 'Between-Study Heterogeneity I² (0 = Fixed Effect, 0.25 Low, 0.50 Mod, 0.75 High)',
        labelZh: '研究间异质性 I²（0 = 固定效应；0.25 低；0.50 中；0.75 高）',
        hintEn: '0 to 0.90; supports grid "0, 0.50, 0.75"',
        hintZh: '支持多值对比 "0, 0.50, 0.75"',
        type: 'number',
        defaultValue: 0.5,
        min: 0,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
    ],
    evaluatePower: (kStudies, params) => {
      const nArm = Math.max(4, Number(params.perArmStudyN ?? 40));
      const d = Math.abs(Number(params.pooledEffectD ?? 0.3));
      const i2 = Math.min(0.96, Math.max(0, Number(params.heterogeneityI2 ?? 0.5)));
      const alpha = Number(params.alpha ?? 0.05);

      const vWithin = 2 / nArm + (d * d) / (4 * nArm);
      const tau2 = (i2 / (1 - i2)) * vWithin;
      const varMeta = (vWithin + tau2) / kStudies;
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = 1 - normalCdf(zCrit - d / Math.sqrt(varMeta));

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: kStudies,
        totalN: kStudies * 2 * nArm,
        effectSize: d,
        effectLabelEn: 'Pooled SMD (d)',
        effectLabelZh: '合并效应量 SMD',
        extraMetrics: {
          kStudies,
          tauSquared: Number(tau2.toFixed(4)),
          i2Percent: `${(i2 * 100).toFixed(0)}%`,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【Meta 分析把握度估算（Hedges & Pigott 2001）】假定单个原始研究平均每组例数 n = ${row.params.perArmStudyN}、研究间异质性 I² = ${row.extraMetrics?.i2Percent}（τ² = ${row.extraMetrics?.tauSquared}）、预期合并效应量 SMD = ${row.effectSize}，在双侧 α = ${row.alpha} 下共需纳入 K = ${row.n1} 篇独立研究（累计受试者 ${row.totalN} 例），随机效应合并检验把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Hedges & Pigott's (2001) random-effects meta-analysis power method with mean per-arm study size n = ${row.params.perArmStudyN}, heterogeneity I² = ${row.extraMetrics?.i2Percent} (τ² = ${row.extraMetrics?.tauSquared}), and pooled SMD = ${row.effectSize} at two-sided α = ${row.alpha}, K = ${row.n1} studies (${row.totalN} total subjects) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Hedges & Pigott (2001) Random-Effects Meta-Analysis Power Verification
K <- ${row.n1}; n_arm <- ${row.params.perArmStudyN}; d <- ${row.effectSize}; i2 <- ${row.params.heterogeneityI2}; alpha <- ${row.alpha}
v_within <- 2 / n_arm + d^2 / (4 * n_arm)
tau2 <- (i2 / (1 - i2)) * v_within
se_meta <- sqrt((v_within + tau2) / K)
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(d) / se_meta)
cat(sprintf("Studies K=%d (Total Patients=%d), tau2=%.4f, Power=%.5f\\n", K, K*2*n_arm, tau2, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
K, n_arm, d, i2, alpha = ${row.n1}, ${row.params.perArmStudyN}, ${row.effectSize}, ${row.params.heterogeneityI2}, ${row.alpha}
v_within = 2 / n_arm + d**2 / (4 * n_arm)
tau2 = (i2 / (1 - i2)) * v_within
se_meta = math.sqrt((v_within + tau2) / K)
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(d) / se_meta)
print(f"Studies K={K} (Total Patients={K*2*n_arm}), tau2={tau2:.4f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Hedges, L. V., & Pigott, T. D.',
        year: 2001,
        title: 'The power of statistical tests in meta-analysis',
        journal: 'Psychological Methods, 6(3), 203-217',
      },
    ],
  },

  {
    id: 'variance-and-rare-events',
    categoryId: 'variances',
    crossCategories: ['post-marketing-surveillance'],
    nameEn: 'Tests for One Variance (Exact χ²) & Post-Marketing Rare Adverse Event Detection',
    nameZh: '单总体方差精确 χ² 检验 & 上市后罕见不良反应检出样本量（Rule of Three）',
    summaryEn:
      'Exact chi-square variance testing (H0: σ² = σ0² vs σ1²) and post-marketing pharmacovigilance sample size for detecting ≥ k rare adverse events of incidence p.',
    summaryZh:
      '涵盖单样本方差精确 χ² 检验（质控与精密度验证）以及药物上市后安全性监测（IV 期临床检出发生率为 p 的罕见不良事件所需样本量）。',
    formulaLatex:
      'P(\\text{Detect } \\ge 1 \\text{ ADR}) = 1 - (1 - p)^N \\ge 1 - \\beta \\implies N = \\left\\lceil \\frac{\\ln(\\beta)}{\\ln(1 - p)} \\right\\rceil',
    supportedTargets: ['sample_size', 'power'],
    minN1: 4,
    parameters: [
      {
        key: 'subMode',
        labelEn: 'Analysis Sub-Procedure',
        labelZh: '子模块类型',
        hintEn: 'One Variance Exact Chi-Square Test or Post-Marketing Rare Event Detection',
        hintZh: '单样本方差精确 χ² 检验，或上市后罕见不良事件检出概率法',
        type: 'select',
        defaultValue: 'rare_event',
        options: [
          { value: 'rare_event', labelEn: 'Post-Marketing Surveillance (Detect ≥ 1 Rare Event)', labelZh: '上市后安全性监测 (检出至少1例罕见不良反应)' },
          { value: 'one_variance', labelEn: 'Test for One Variance (Exact χ² Test)', labelZh: '单总体方差精确 χ² 检验 (H0: σ = σ0)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Detection Probability / Power (1 - β)',
        labelZh: '目标检出把握度 (1 - β)',
        hintEn: 'e.g. 0.95 for 95% probability of observing ≥ 1 event',
        hintZh: '如 0.95（即 famous "Rule of 3"：p=0.001 时 N≈3000）',
        type: 'number',
        defaultValue: 0.95,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'rareIncidence',
        labelEn: 'True Rare Adverse Event Incidence (p)',
        labelZh: '罕见不良事件真实发生率 (p)',
        hintEn: 'e.g. 0.001 (1 in 1,000); supports grid "0.001, 0.005, 0.01"',
        hintZh: '如 0.001（千分之一），支持多值输入 "0.001, 0.005, 0.01"',
        type: 'number',
        defaultValue: 0.001,
        min: 0.00001,
        max: 0.5,
        step: 0.001,
        allowGrid: true,
        visibleWhen: (v) => String(v.subMode ?? 'rare_event') === 'rare_event',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: 'Used for One-Variance test',
        hintZh: '方差检验水准',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
        visibleWhen: (v) => String(v.subMode ?? 'rare_event') === 'one_variance',
      },
      {
        key: 'sd0',
        labelEn: 'Null Benchmark SD (σ0)',
        labelZh: '原假设基准标准差 (σ0)',
        hintEn: 'Benchmark SD',
        hintZh: '基准标准差 σ0',
        type: 'number',
        defaultValue: 10,
        min: 0.001,
        step: 0.5,
        visibleWhen: (v) => String(v.subMode ?? 'rare_event') === 'one_variance',
      },
      {
        key: 'sd1',
        labelEn: 'Alternative True SD (σ1)',
        labelZh: '备择假设真实标准差 (σ1)',
        hintEn: 'Alternative SD ≠ σ0',
        hintZh: '真实标准差 σ1',
        type: 'number',
        defaultValue: 14,
        min: 0.001,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.subMode ?? 'rare_event') === 'one_variance',
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '样本量 (N)',
        hintEn: 'Subjects N',
        hintZh: '样本量 N',
        type: 'number',
        defaultValue: 2995,
        min: 4,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
    ],
    evaluatePower: (n, params) => {
      if (String(params.subMode ?? 'rare_event') === 'rare_event') {
        const p = Math.min(0.99, Math.max(1e-7, Number(params.rareIncidence ?? 0.001)));
        const prob = 1 - Math.exp(n * Math.log(1 - p));
        return {
          power: Math.min(1, Math.max(0, prob)),
          n1: n,
          totalN: n,
          effectSize: p,
          effectLabelEn: 'Incidence p',
          effectLabelZh: '发生率 p',
          extraMetrics: { expectedCases: Number((n * p).toFixed(2)) },
        };
      }
      const sd0 = Math.max(1e-6, Number(params.sd0 ?? 10));
      const sd1 = Math.max(1e-6, Number(params.sd1 ?? 14));
      const alpha = Number(params.alpha ?? 0.05);
      const df = n - 1;
      const ratioVar = (sd0 * sd0) / (sd1 * sd1);
      const upperCrit = chiSquareQuantile(1 - alpha / 2, df);
      const lowerCrit = chiSquareQuantile(alpha / 2, df);
      const power =
        1 -
        chiSquareCdf(upperCrit * ratioVar, df) +
        chiSquareCdf(lowerCrit * ratioVar, df);
      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: Number((sd1 / sd0).toFixed(4)),
        effectLabelEn: 'SD Ratio (σ1/σ0)',
        effectLabelZh: '标准差比 (σ1/σ0)',
        extraMetrics: { df },
      };
    },
    generateReport: (row, lang) =>
      row.params.subMode === 'rare_event'
        ? lang === 'zh'
          ? `【上市后安全性监测（罕见不良反应检出）样本量说明】对于真实发生率为 p = ${row.effectSize} 的不良事件，纳入 N = ${row.totalN} 例受试者至少观察到 1 例事件的概率（检出把握度）为 ${(row.achievedPower * 100).toFixed(2)}%（预期平均发生 ${row.extraMetrics?.expectedCases} 例）。`
          : `In a post-marketing safety surveillance study, N = ${row.totalN} subjects provide a ${(row.achievedPower * 100).toFixed(2)}% probability of detecting at least one adverse event with true incidence p = ${row.effectSize}.`
        : lang === 'zh'
          ? `【单总体方差精确 χ² 检验样本量说明】为检验真实标准差 σ1 = ${row.params.sd1} 与基准值 σ0 = ${row.params.sd0} 的差异（双侧 α = ${row.alpha}），需样本 N = ${row.totalN} 例，把握度 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `Testing H0: σ = ${row.params.sd0} vs H1: σ = ${row.params.sd1} with an exact two-sided chi-square variance test at α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) =>
      row.params.subMode === 'rare_event'
        ? `N <- ${row.totalN}; p <- ${row.effectSize}\npower <- 1 - (1 - p)^N\ncat(sprintf("N=%d, Detection Prob=%.5f\\n", N, power))`
        : `N <- ${row.totalN}; df <- N - 1; r <- (${row.params.sd0}/${row.params.sd1})^2; a <- ${row.alpha}\npower <- 1 - pchisq(qchisq(1-a/2, df)*r, df) + pchisq(qchisq(a/2, df)*r, df)\ncat(sprintf("N=%d, Variance Test Power=%.5f\\n", N, power))`,
    generatePythonCode: (row) =>
      row.params.subMode === 'rare_event'
        ? `N, p = ${row.totalN}, ${row.effectSize}\nprint(f"N={N}, Detection Prob={1 - (1 - p)**N:.5f}")`
        : `from scipy import stats\nN, df, r, a = ${row.totalN}, ${row.totalN - 1}, (${row.params.sd0}/${row.params.sd1})**2, ${row.alpha}\npwr = 1 - stats.chi2.cdf(stats.chi2.ppf(1-a/2, df)*r, df) + stats.chi2.cdf(stats.chi2.ppf(a/2, df)*r, df)\nprint(f"N={N}, Variance Test Power={pwr:.5f}")`,
    references: [
      {
        authors: 'Hanley, J. A., & Lippman-Hand, A.',
        year: 1983,
        title: 'If nothing goes wrong, is everything all right? Interpreting zero numerators',
        journal: 'JAMA, 249(13), 1743-1745',
      },
    ],
  },
];
