import {
  fDistCdf,
  fDistQuantile,
  nonCentralFCdf,
  normalCdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

/** Hanley & McNeil (1982) exponential ROC AUC variance components Q1, Q2 */
function hanleyMcNeilVar(auc: number, nPos: number, nNeg: number): number {
  const a = Math.min(0.999, Math.max(0.5001, auc));
  const q1 = a / (2 - a);
  const q2 = (2 * a * a) / (1 + a);
  return (
    (a * (1 - a) + (nPos - 1) * (q1 - a * a) + (nNeg - 1) * (q2 - a * a)) /
    (nPos * nNeg)
  );
}

export const REGRESSION_DIAGNOSTIC_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'linear-regression',
    categoryId: 'regression',
    nameEn: 'Multiple & Simple Linear Regression (Exact Non-Central F-Test for R² / ΔR²)',
    nameZh: '简单与多重线性回归（R² / 偏决定系数 ΔR² 精确非中心 F 检验）',
    summaryEn:
      'Exact non-central F-test power and sample size for testing u focal predictors controlling for v covariates in multiple linear regression (Cohen’s f² = ΔR² / (1 - R²_full)).',
    summaryZh:
      '基于精确非中心 F 分布，计算控制 v 个协变量后检验 u 个核心自变量显著性（效应量 f² = ΔR² / (1 - R²_full)）所需的总样本量。',
    formulaLatex:
      'F \\sim F_{u,\\, N - u - v - 1}(\\lambda), \\quad \\lambda = N f^2 = N \\frac{\\Delta R^2}{1 - R_{\\text{full}}^2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'f2',
    effectSearchBounds: () => [0.002, 4.0],
    minN1: 10,
    parameters: [
      {
        key: 'uPredictors',
        labelEn: 'Tested Predictors Count (u)',
        labelZh: '待检验核心自变量个数 (u)',
        hintEn: '1 for simple slope or single focal predictor',
        hintZh: '简单线性回归或检验单个斜率时填 1',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 50,
        step: 1,
      },
      {
        key: 'vCovariates',
        labelEn: 'Controlled Covariates Count (v)',
        labelZh: '控制协变量个数 (v)',
        hintEn: '0 for simple/unadjusted model',
        hintZh: '无其他控制变量时填 0',
        type: 'number',
        defaultValue: 3,
        min: 0,
        max: 100,
        step: 1,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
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
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: 'Type I error',
        hintZh: '检验水准 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Total Sample Size (N)',
        labelZh: '总样本量 (N)',
        hintEn: 'Total subjects',
        hintZh: '总受试者例数',
        type: 'number',
        defaultValue: 55,
        min: 10,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'f2',
        labelEn: "Effect Size (Cohen's f² = ΔR² / (1 - R²))",
        labelZh: "效应量 (Cohen's f² = ΔR² / (1 - R²))",
        hintEn: '0.02 = small, 0.15 = medium, 0.35 = large',
        hintZh: 'Cohen 基准：0.02 小，0.15 中，0.35 大；支持序列输入',
        type: 'number',
        defaultValue: 0.15,
        min: 0.001,
        max: 10,
        step: 0.02,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.90',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (totalN, params) => {
      const u = Math.max(1, Math.round(Number(params.uPredictors ?? 1)));
      const v = Math.max(0, Math.round(Number(params.vCovariates ?? 0)));
      const f2 = Math.max(1e-6, Number(params.f2 ?? 0.15));
      const alpha = Number(params.alpha ?? 0.05);
      const df2 = totalN - u - v - 1;
      if (df2 <= 1) {
        return {
          power: 0,
          n1: totalN,
          totalN,
          effectSize: f2,
          effectLabelEn: "Cohen's f²",
          effectLabelZh: "效应量 f²",
        };
      }
      const lambda = totalN * f2;
      const fCrit = fDistQuantile(1 - alpha, u, df2);
      const power = 1 - nonCentralFCdf(fCrit, u, df2, lambda);
      return {
        power,
        n1: totalN,
        totalN,
        effectSize: f2,
        effectLabelEn: "Cohen's f²",
        effectLabelZh: "效应量 f²",
        extraMetrics: { df1: u, df2, impliedPartialR2: Number((f2 / (1 + f2)).toFixed(4)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多重线性回归样本量说明】在控制 v = ${row.params.vCovariates} 个协变量后检验 u = ${row.params.uPredictors} 个核心自变量（效应量 Cohen's f² = ${row.effectSize}，α = ${row.alpha}），精确非中心 F 检验表明总有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。`
        : `Testing u = ${row.params.uPredictors} predictor(s) controlling for v = ${row.params.vCovariates} covariate(s) in linear regression with Cohen's f² = ${row.effectSize} at α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Linear Regression Non-Central F Verification (Matches pwr::pwr.f2.test)
N <- ${row.totalN}; u <- ${row.params.uPredictors}; v <- ${row.params.vCovariates}; f2 <- ${row.effectSize}; alpha <- ${row.alpha}
df2 <- N - u - v - 1
power <- 1 - pf(qf(1 - alpha, u, df2), u, df2, ncp = N * f2)
cat(sprintf("Total N=%d, df=(%d, %d), Power=%.5f\\n", N, u, df2, power))`,
    generatePythonCode: (row) => `from scipy import stats
N, u, v, f2, alpha = ${row.totalN}, ${row.params.uPredictors}, ${row.params.vCovariates}, ${row.effectSize}, ${row.alpha}
df2 = N - u - v - 1
power = 1.0 - stats.ncf.cdf(stats.f.ppf(1 - alpha, u, df2), u, df2, N * f2)
print(f"Total N={N}, df=({u}, {df2}), Power={power:.5f}")`,
    references: [
      {
        authors: 'Cohen, J.',
        year: 1988,
        title: 'Statistical Power Analysis for the Behavioral Sciences (2nd ed.), Chapter 9',
        journal: 'Erlbaum',
      },
    ],
  },

  {
    id: 'logistic-regression',
    categoryId: 'regression',
    nameEn: 'Logistic Regression (Hsieh, Bloch & Larsen 1998 — Continuous or Binary X with VIF)',
    nameZh: 'Logistic 回归样本量（Hsieh, Bloch & Larsen 1998 — 支持连续/二分类 X 与多重共线性修正）',
    summaryEn:
      'Power and sample size for multivariable logistic regression testing an Odds Ratio for a continuous (per 1-SD increase) or binary predictor with VIF inflation 1 / (1 - R²_X).',
    summaryZh:
      '医学观察性研究与生物标志物研究高频模块：基于 Hsieh, Bloch & Larsen (1998) 公式，支持连续自变量或二分类暴露的 OR 值检验，并通过 R²_other 自动进行多因素方差膨胀（VIF）校正。',
    formulaLatex:
      'N_{\\text{multi}} = \\frac{N_{\\text{uni}}}{1 - R_{X \\mid Z}^2}, \\quad Z = \\frac{\\sqrt{N p_0(1-p_0)(1-R^2)}|\\ln(\\text{OR})|}{\\dots}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'oddsRatio',
    effectSearchBounds: () => [1.02, 15.0],
    minN1: 15,
    parameters: [
      {
        key: 'predictorType',
        labelEn: 'Focal Predictor Type (X1)',
        labelZh: '核心自变量类型 (X1)',
        hintEn: 'Standardized continuous predictor (OR per 1-SD) or Binary predictor (X = 0/1)',
        hintZh: '连续型变量（每增加 1 个标准差的 OR）或二分类暴露变量（X = 0/1）',
        type: 'select',
        defaultValue: 'continuous',
        options: [
          { value: 'continuous', labelEn: 'Continuous Predictor (OR per 1 SD)', labelZh: '连续型自变量 (每 1 SD 的 OR)' },
          { value: 'binary', labelEn: 'Binary Predictor (X = 1 vs X = 0)', labelZh: '二分类暴露变量 (X = 1 vs 0)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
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
        hintZh: '双侧检验水准 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Total Sample Size (N)',
        labelZh: '总样本量 (N)',
        hintEn: 'Total subjects',
        hintZh: '总样本量 N',
        type: 'number',
        defaultValue: 250,
        min: 15,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'p0',
        labelEn: 'Baseline Event Probability P(Y=1 | X=Mean or X=0)',
        labelZh: '基线结局发生率 P(Y=1)',
        hintEn: 'Event rate at mean X (continuous) or X=0 (binary)',
        hintZh: '自变量取均值或 X=0 时的事件发生率',
        type: 'number',
        defaultValue: 0.2,
        min: 0.005,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'oddsRatio',
        labelEn: 'Target Odds Ratio (OR)',
        labelZh: '预期比值比 (Odds Ratio, OR)',
        hintEn: 'e.g. 1.50 or "1.4, 1.6, 1.8"',
        hintZh: '目标 OR 值，支持多值输入如 "1.4, 1.6, 1.8"',
        type: 'number',
        defaultValue: 1.5,
        min: 0.05,
        max: 30,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'propX1',
        labelEn: 'Prevalence of X = 1 (B)',
        labelZh: '二分类暴露比例 P(X = 1)',
        hintEn: 'Proportion with X = 1',
        hintZh: '暴露组占总人群比例',
        type: 'number',
        defaultValue: 0.5,
        min: 0.02,
        max: 0.98,
        step: 0.05,
        visibleWhen: (v) => String(v.predictorType ?? 'continuous') === 'binary',
      },
      {
        key: 'r2Other',
        labelEn: 'R² of X1 Regressed on Other Covariates (VIF = 1/(1-R²))',
        labelZh: 'X1 与其他协变量的多重决定系数 R²（共线性校正）',
        hintEn: '0 for univariate; e.g. 0.20 inflates N by 1.25x',
        hintZh: '单因素填 0；多因素如 0.20 将使所需样本量膨胀 1/(1-0.2)=1.25 倍',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (totalN, params) => {
      const p0 = Math.min(0.995, Math.max(0.005, Number(params.p0 ?? 0.2)));
      const or = Math.max(0.02, Number(params.oddsRatio ?? 1.5));
      const r2 = Math.min(0.98, Math.max(0, Number(params.r2Other ?? 0.1)));
      const alpha = Number(params.alpha ?? 0.05);
      const effN = totalN * (1 - r2);
      const beta = Math.abs(Math.log(or));
      const zCrit = normalQuantile(1 - alpha / 2);

      let power: number;
      if (String(params.predictorType ?? 'continuous') === 'continuous') {
        // Hsieh, Bloch & Larsen (1998) Eq. 1
        const zStat = Math.sqrt(effN * p0 * (1 - p0)) * beta;
        power = normalCdf(zStat - zCrit);
      } else {
        // Hsieh, Bloch & Larsen (1998) Eq. 2 (Whittemore / Fleiss binary covariate)
        const B = Math.min(0.98, Math.max(0.02, Number(params.propX1 ?? 0.5)));
        const odds1 = (p0 / (1 - p0)) * or;
        const p1 = odds1 / (1 + odds1);
        const pBar = (1 - B) * p0 + B * p1;
        const v0 = 1 / ((1 - B) * pBar * (1 - pBar)) + 1 / (B * pBar * (1 - pBar));
        const v1 = 1 / ((1 - B) * p0 * (1 - p0)) + 1 / (B * p1 * (1 - p1));
        power = normalCdf((Math.sqrt(effN) * Math.abs(Math.log(or)) - zCrit * Math.sqrt(v0)) / Math.sqrt(v1));
      }

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: totalN,
        totalN,
        effectSize: or,
        effectLabelEn: 'Odds Ratio (OR)',
        effectLabelZh: '比值比 (OR)',
        extraMetrics: { vif: Number((1 / (1 - r2)).toFixed(3)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多因素 Logistic 回归样本量说明】依据 Hsieh, Bloch & Larsen (1998) 方法，假定基线事件发生率 P0 = ${row.params.p0}，目标自变量比值比 OR = ${row.effectSize}，与其他协变量的多重相关平方 R² = ${row.params.r2Other}（VIF = ${row.extraMetrics?.vif}），在双侧 α = ${row.alpha} 下共需有效样本 N = ${row.totalN} 例，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Hsieh, Bloch, & Larsen's (1998) multivariable logistic regression formula with baseline event rate P0 = ${row.params.p0}, OR = ${row.effectSize}, and covariate R² = ${row.params.r2Other} at two-sided α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Hsieh, Bloch & Larsen (1998) Logistic Regression Verification
N <- ${row.totalN}; p0 <- ${row.params.p0}; OR <- ${row.effectSize}; r2 <- ${row.params.r2Other}; alpha <- ${row.alpha}
eff_N <- N * (1 - r2); z_crit <- qnorm(1 - alpha / 2)
power <- pnorm(sqrt(eff_N * p0 * (1 - p0)) * abs(log(OR)) - z_crit)
cat(sprintf("Total N=%d, Effective N=%.1f, Power=%.5f\\n", N, eff_N, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, p0, OR, r2, alpha = ${row.totalN}, ${row.params.p0}, ${row.effectSize}, ${row.params.r2Other}, ${row.alpha}
eff_N = N * (1 - r2)
power = stats.norm.cdf(math.sqrt(eff_N * p0 * (1 - p0)) * abs(math.log(OR)) - stats.norm.ppf(1 - alpha/2))
print(f"Total N={N}, Effective N={eff_N:.1f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Hsieh, F. Y., Bloch, D. A., & Larsen, M. D.',
        year: 1998,
        title: 'A simple method of sample size calculation for linear and logistic regression',
        journal: 'Statistics in Medicine, 17(14), 1623-1634',
      },
    ],
  },

  {
    id: 'pearson-correlation',
    categoryId: 'correlation',
    nameEn: "Pearson's Correlation Test (Fisher's z Transformation, H0: ρ = ρ0)",
    nameZh: 'Pearson 相关系数检验（Fisher z 变换法，支持非零原假设 ρ0）',
    summaryEn:
      'Power and sample size for testing a single Pearson correlation ρ1 against any null reference ρ0 (including ρ0 = 0) via Fisher’s arctanh variance-stabilizing transformation.',
    summaryZh:
      '基于 Fisher 反双曲正切 z 变换检验相关系数 ρ1 与基准值 ρ0（默认 0）的差异。',
    formulaLatex:
      'Z = \\sqrt{N - 3}\\left(\\operatorname{arctanh}(\\rho_1) - \\operatorname{arctanh}(\\rho_0)\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'rho1',
    effectSearchBounds: (p) => [Math.min(0.98, Number(p.rho0 ?? 0) + 0.01), 0.995],
    minN1: 6,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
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
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '样本量 (N)',
        hintEn: 'Number of XY pairs',
        hintZh: '观测样本例数',
        type: 'number',
        defaultValue: 85,
        min: 6,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'rho0',
        labelEn: 'Null Correlation (ρ0)',
        labelZh: '原假设相关系数 (ρ0)',
        hintEn: '0 for standard test of zero correlation',
        hintZh: '常规检验相关是否为 0 时填 0',
        type: 'number',
        defaultValue: 0,
        min: -0.95,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'rho1',
        labelEn: 'Alternative Correlation (ρ1)',
        labelZh: '预期真实相关系数 (ρ1)',
        hintEn: '0.10 = small, 0.30 = medium, 0.50 = large',
        hintZh: '0.10 小，0.30 中，0.50 大；支持序列如 "0.25, 0.30, 0.40"',
        type: 'number',
        defaultValue: 0.3,
        min: -0.99,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const r0 = Math.min(0.995, Math.max(-0.995, Number(params.rho0 ?? 0)));
      const r1 = Math.min(0.995, Math.max(-0.995, Number(params.rho1 ?? 0.3)));
      const alpha = Number(params.alpha ?? 0.05);
      const z0 = Math.atanh(r0);
      const z1 = Math.atanh(r1);
      const delta = Math.sqrt(Math.max(1, n - 3)) * Math.abs(z1 - z0);
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = 1 - normalCdf(zCrit - delta) + normalCdf(-zCrit - delta);
      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: r1,
        effectLabelEn: 'Correlation ρ1',
        effectLabelZh: '相关系数 ρ1',
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【Pearson 相关分析样本量说明】采用 Fisher z 变换双侧检验（α = ${row.alpha}），检验相关系数 ρ1 = ${row.effectSize} 与原假设 ρ0 = ${row.params.rho0} 的差异，需有效样本 N = ${row.totalN} 例，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `A sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to detect a Pearson correlation of ρ1 = ${row.effectSize} versus H0: ρ0 = ${row.params.rho0} using a two-sided Fisher's z test at α = ${row.alpha}.`,
    generateRCode: (row) => `# Pearson Correlation Fisher-z Verification (Matches pwr::pwr.r.test)
N <- ${row.totalN}; r0 <- ${row.params.rho0}; r1 <- ${row.effectSize}; alpha <- ${row.alpha}
delta <- sqrt(N - 3) * abs(atanh(r1) - atanh(r0))
z_crit <- qnorm(1 - alpha / 2)
power <- 1 - pnorm(z_crit - delta) + pnorm(-z_crit - delta)
cat(sprintf("N=%d, Power=%.5f\\n", N, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, r0, r1, alpha = ${row.totalN}, ${row.params.rho0}, ${row.effectSize}, ${row.alpha}
delta = math.sqrt(N - 3) * abs(math.atanh(r1) - math.atanh(r0))
z_crit = stats.norm.ppf(1 - alpha / 2)
power = 1.0 - stats.norm.cdf(z_crit - delta) + stats.norm.cdf(-z_crit - delta)
print(f"N={N}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Guenther, W. C.',
        year: 1977,
        title: 'Desk calculation of probabilities for the distribution of the sample correlation coefficient',
        journal: 'The American Statistician, 31(1), 45-48',
      },
    ],
  },

  {
    id: 'icc-agreement',
    categoryId: 'correlation',
    nameEn: 'Intraclass Correlation Coefficient (ICC Reliability — Walter, Eliasziw & Donner 1998)',
    nameZh: '组内相关系数（ICC 重测信度/评价者间一致性 — Walter, Eliasziw & Donner 1998）',
    summaryEn:
      'Exact F-distribution power and sample size for reliability studies testing H0: ICC = ρ0 vs H1: ICC = ρ1 across k repeated measurements/raters per subject.',
    summaryZh:
      '量表/影像学重测信度与多评价者一致性经典方法（Walter, Eliasziw & Donner 1998 精确 F 分布法），检验 ICC 是否显著高于最低可接受阈值 ρ0。',
    formulaLatex:
      'C_0 = \\frac{1 + k \\rho_0/(1 - \\rho_0)}{1 + k \\rho_1/(1 - \\rho_1)}, \\quad \\text{Power} = 1 - F_{N-1,\\, N(k-1)}(C_0 F_{1-\\alpha})',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'kRaters',
        labelEn: 'Observations / Raters per Subject (k)',
        labelZh: '每位受试者重复测量次数/评价者人数 (k)',
        hintEn: 'k ≥ 2 (e.g. 2 or 3 raters)',
        hintZh: 'k ≥ 2（如 2 名医师独立阅片填 2）',
        type: 'number',
        defaultValue: 2,
        min: 2,
        max: 50,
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
        defaultValue: 0.8,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Alpha (α)',
        labelZh: '单侧检验水准 (α)',
        hintEn: '0.05 one-sided (Walter et al. 1998 standard) or 0.025',
        hintZh: 'Walter 等 (1998) 信度研究常规采用单侧 0.05 或 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Number of Subjects (N)',
        labelZh: '受试者例数 (N)',
        hintEn: 'Number of subjects',
        hintZh: '需纳入的受试者例数',
        type: 'number',
        defaultValue: 46,
        min: 5,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'icc0',
        labelEn: 'Minimally Acceptable Null ICC (ρ0)',
        labelZh: '最低可接受原假设 ICC (ρ0)',
        hintEn: 'e.g. 0.50 or 0.60',
        hintZh: '如 0.60（低于该值认为一致性不足）',
        type: 'number',
        defaultValue: 0.6,
        min: 0,
        max: 0.98,
        step: 0.05,
      },
      {
        key: 'icc1',
        labelEn: 'Expected True ICC (ρ1)',
        labelZh: '预期真实 ICC (ρ1)',
        hintEn: 'ρ1 > ρ0, e.g. 0.80',
        hintZh: '预期达到的 ICC（须大于 ρ0，如 0.80）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.05,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const k = Math.max(2, Math.round(Number(params.kRaters ?? 2)));
      const r0 = Math.min(0.99, Math.max(0, Number(params.icc0 ?? 0.6)));
      const r1 = Math.min(0.999, Math.max(r0 + 0.005, Number(params.icc1 ?? 0.8)));
      const alpha = Number(params.alpha ?? 0.05);
      const df1 = n - 1;
      const df2 = n * (k - 1);
      const c0 = (1 + (k * r0) / (1 - r0)) / (1 + (k * r1) / (1 - r1));
      const fCrit = fDistQuantile(1 - alpha, df1, df2);
      const power = 1 - fDistCdf(c0 * fCrit, df1, df2);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: r1,
        effectLabelEn: 'Expected ICC (ρ1)',
        effectLabelZh: '预期 ICC (ρ1)',
        extraMetrics: { nullIcc: r0, kRaters: k, totalMeasurements: n * k },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【组内相关系数（ICC）信度研究样本量说明】依据 Walter, Eliasziw & Donner (1998) 精确 F 分布法，每名受试者接受 k = ${row.params.kRaters} 次评估，为检验真实 ICC ρ1 = ${row.effectSize} 显著高于最低阈值 ρ0 = ${row.params.icc0}（单侧 α = ${row.alpha}），共需纳入 N = ${row.totalN} 例受试者（总计 ${row.extraMetrics?.totalMeasurements} 人次测量），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Walter, Eliasziw, & Donner's (1998) exact F-test for intraclass correlation with k = ${row.params.kRaters} observations per subject to test H0: ICC = ${row.params.icc0} vs H1: ICC = ${row.effectSize} at one-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Walter, Eliasziw & Donner (1998) Exact ICC Power Verification
N <- ${row.totalN}; k <- ${row.params.kRaters}; r0 <- ${row.params.icc0}; r1 <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- N - 1; df2 <- N * (k - 1)
c0 <- (1 + k * r0 / (1 - r0)) / (1 + k * r1 / (1 - r1))
power <- 1 - pf(c0 * qf(1 - alpha, df1, df2), df1, df2)
cat(sprintf("Subjects N=%d, k=%d, Exact ICC Power=%.5f\\n", N, k, power))`,
    generatePythonCode: (row) => `from scipy import stats
N, k, r0, r1, alpha = ${row.totalN}, ${row.params.kRaters}, ${row.params.icc0}, ${row.effectSize}, ${row.alpha}
df1, df2 = N - 1, N * (k - 1)
c0 = (1 + k * r0 / (1 - r0)) / (1 + k * r1 / (1 - r1))
power = 1.0 - stats.f.cdf(c0 * stats.f.ppf(1 - alpha, df1, df2), df1, df2)
print(f"Subjects N={N}, k={k}, Exact ICC Power={power:.5f}")`,
    references: [
      {
        authors: 'Walter, S. D., Eliasziw, M., & Donner, A.',
        year: 1998,
        title: 'Sample size and optimal designs for reliability studies',
        journal: 'Statistics in Medicine, 17(1), 101-110',
      },
    ],
  },

  {
    id: 'roc-auc',
    categoryId: 'roc-curves',
    crossCategories: ['sensitivity-specificity', 'non-inferiority'],
    nameEn: 'ROC Curve Area Under Curve (AUC) Tests (Hanley & McNeil 1982)',
    nameZh: '诊断试验 ROC 曲线下面积（AUC）检验（Hanley & McNeil 1982）',
    summaryEn:
      'Power and sample size for testing a diagnostic biomarker or AI model ROC AUC against a null benchmark AUC0 (e.g. 0.70 or 0.50), accounting for case-control prevalence ratio.',
    summaryZh:
      '医学人工智能/生物标志物诊断试验核心模块：基于 Hanley & McNeil (1982) 方差公式，检验单诊断指标 AUC1 是否显著优于基准值 AUC0（支持设定阴性与阳性病例比 R）。',
    formulaLatex:
      'Z = \\frac{\\widehat{\\text{AUC}} - \\text{AUC}_0}{\\sqrt{\\operatorname{Var}_0(\\widehat{\\text{AUC}})}}, \\quad Q_1 = \\frac{A}{2-A}, \\; Q_2 = \\frac{2A^2}{1+A}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5, // n1 = disease positive cases
    parameters: [
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧',
        hintEn: 'One-sided (typical for diagnostic target AUC > AUC0) or two-sided',
        hintZh: '诊断指标优于目标基准通常用单侧 0.025 或双侧 0.05',
        type: 'select',
        defaultValue: 'one_sided',
        options: [
          { value: 'one_sided', labelEn: 'One-Sided (AUC1 > AUC0)', labelZh: '单侧检验 (AUC1 > AUC0)' },
          { value: 'two_sided', labelEn: 'Two-Sided (AUC1 ≠ AUC0)', labelZh: '双侧检验' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '目标把握度',
        type: 'number',
        defaultValue: '0.80, 0.90',
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.025 one-sided or 0.05 two-sided',
        hintZh: '单侧推荐 0.025，双侧推荐 0.05',
        type: 'number',
        defaultValue: 0.025,
        min: 0.001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Positive (Disease+) Cases (n+)',
        labelZh: '金标准阳性组例数 (n+)',
        hintEn: 'Number of diseased subjects',
        hintZh: '阳性病例数 n+',
        type: 'number',
        defaultValue: 60,
        min: 5,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Negative-to-Positive Ratio (R = n- / n+)',
        labelZh: '阴性与阳性例数比 (R = n- / n+)',
        hintEn: '1.0 for equal cases/controls; e.g. 3.0 if prevalence is 25%',
        hintZh: '1.0 为 1:1 病例对照；若患病率 25% 自然入组则 R = 3',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 50,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'auc0',
        labelEn: 'Null / Benchmark AUC (AUC0)',
        labelZh: '原假设基准 AUC (AUC0)',
        hintEn: 'e.g. 0.70 (clinical utility benchmark) or 0.50 (chance)',
        hintZh: '如 0.70（临床可接受下限）或 0.50（随机猜测水平）',
        type: 'number',
        defaultValue: 0.7,
        min: 0.5,
        max: 0.98,
        step: 0.05,
      },
      {
        key: 'auc1',
        labelEn: 'Expected True AUC (AUC1)',
        labelZh: '预期真实 AUC (AUC1)',
        hintEn: 'Expected AUC > AUC0, e.g. "0.80, 0.85"',
        hintZh: '预期新模型/标志物达到的 AUC，支持多值输入 "0.80, 0.85"',
        type: 'number',
        defaultValue: 0.82,
        min: 0.51,
        max: 0.999,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Indeterminate / Exclusion Rate',
        labelZh: '预计剔除/样本不合格率',
        hintEn: '0 to 0.80',
        hintZh: '预计无法评价样本比例',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (nPos, params) => {
      const r = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const nNeg = Math.max(5, Math.ceil(nPos * r));
      const auc0 = Math.min(0.98, Math.max(0.5, Number(params.auc0 ?? 0.7)));
      const auc1 = Math.min(0.999, Math.max(auc0 + 0.005, Number(params.auc1 ?? 0.82)));
      const alpha = Number(params.alpha ?? 0.025);
      const twoSided = String(params.alternative ?? 'one_sided') === 'two_sided';

      const sd0 = Math.sqrt(hanleyMcNeilVar(auc0, nPos, nNeg));
      const sd1 = Math.sqrt(hanleyMcNeilVar(auc1, nPos, nNeg));
      const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
      const power = normalCdf((Math.abs(auc1 - auc0) - zCrit * sd0) / sd1);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: nPos,
        n2: nNeg,
        totalN: nPos + nNeg,
        effectSize: auc1,
        effectLabelEn: 'Expected AUC1',
        effectLabelZh: '预期 AUC1',
        extraMetrics: { benchmarkAuc0: auc0, deltaAuc: Number((auc1 - auc0).toFixed(4)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【诊断试验 ROC AUC 样本量估算】依据 Hanley & McNeil (1982) 方法，为证明待评价指标的 ROC 曲线下面积 AUC1 = ${row.effectSize} 显著优于临床基准值 AUC0 = ${row.params.auc0}（${row.params.alternative === 'one_sided' ? '单侧' : '双侧'} α = ${row.alpha}，阴阳性样本比 1:${row.params.allocationRatio}），需纳入阳性组 n+ = ${row.n1} 例、阴性对照组 n- = ${row.n2} 例（合计有效受试者 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Hanley & McNeil's (1982) ROC AUC variance formula to test H0: AUC = ${row.params.auc0} vs H1: AUC = ${row.effectSize} (${row.params.alternative}, α = ${row.alpha}), n+ = ${row.n1} positive cases and n- = ${row.n2} negative controls (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Hanley & McNeil (1982) Single ROC AUC Power Verification
npos <- ${row.n1}; nneg <- ${row.n2}; a0 <- ${row.params.auc0}; a1 <- ${row.effectSize}; alpha <- ${row.alpha}
hm_var <- function(a, np, nn) {
  q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a)
  (a*(1 - a) + (np - 1)*(q1 - a^2) + (nn - 1)*(q2 - a^2)) / (np * nn)
}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
power <- pnorm((abs(a1 - a0) - z_crit * sqrt(hm_var(a0, npos, nneg))) / sqrt(hm_var(a1, npos, nneg)))
cat(sprintf("n+=%d, n-=%d, Total N=%d, Power=%.5f\\n", npos, nneg, npos+nneg, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
npos, nneg, a0, a1, alpha = ${row.n1}, ${row.n2}, ${row.params.auc0}, ${row.effectSize}, ${row.alpha}
def hm_var(a, np, nn):
    q1, q2 = a / (2 - a), 2 * a**2 / (1 + a)
    return (a*(1 - a) + (np - 1)*(q1 - a**2) + (nn - 1)*(q2 - a**2)) / (np * nn)
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
power = stats.norm.cdf((abs(a1 - a0) - z_crit * math.sqrt(hm_var(a0, npos, nneg))) / math.sqrt(hm_var(a1, npos, nneg)))
print(f"n+={npos}, n-={nneg}, Total N={npos+nneg}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Hanley, J. A., & McNeil, B. J.',
        year: 1982,
        title: 'The meaning and use of the area under a receiver operating characteristic (ROC) curve',
        journal: 'Radiology, 143(1), 29-36',
      },
      {
        authors: 'Obuchowski, N. A., & McClish, D. K.',
        year: 1997,
        title: 'Sample size determination for diagnostic accuracy studies involving binormal ROC curve indices',
        journal: 'Statistics in Medicine, 16(13), 1529-1542',
      },
    ],
  },

  {
    id: 'bland-altman',
    categoryId: 'bland-altman',
    crossCategories: ['confidence-intervals'],
    nameEn: 'Bland-Altman Limits of Agreement (Method Comparison — Lu et al. 2016)',
    nameZh: 'Bland-Altman 一致性界限法（两种测量方法一致性评价 — Lu et al. 2016）',
    summaryEn:
      'Power and sample size for assessing agreement between two clinical measurement instruments within maximum allowable difference ±δ using Lu et al. (2016).',
    summaryZh:
      '依据 Lu et al. (2016) Bland-Altman 一致性界限精确把握度方法，评价两种测量手段/仪器的 95% 一致性界限（LoA = μ ± 1.96σ）是否落在最大允许误差 ±δ 之内。',
    formulaLatex:
      '\\text{SE}_{\\text{LoA}} = \\sigma_d \\sqrt{\\frac{1}{n} + \\frac{z_{1-\\gamma/2}^2}{2(n - 1)}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 8,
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
        labelEn: 'Type I Error (α, Two-Sided CI = 1 - 2α)',
        labelZh: '单侧检验水准 α（对应 LoA 95% CI 时设 0.025）',
        hintEn: '0.025 corresponds to two-sided 95% CI on the Limits of Agreement',
        hintZh: 'Lu et al. (2016) 检验上下界限均落在 ±δ 内，通常设单侧 α = 0.025',
        type: 'number',
        defaultValue: 0.025,
        min: 0.005,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Paired Measurements Sample Size (N)',
        labelZh: '配对测量受试者例数 (N)',
        hintEn: 'Subjects measured by both methods',
        hintZh: '同时接受两种方法测量的例数',
        type: 'number',
        defaultValue: 110,
        min: 8,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'meanBias',
        labelEn: 'Expected Mean Bias (μd)',
        labelZh: '预期系统偏倚均值 (μd)',
        hintEn: 'Expected mean difference between methods',
        hintZh: '两种方法平均差值（无偏时为 0）',
        type: 'number',
        defaultValue: 0.2,
        step: 0.1,
      },
      {
        key: 'sdDiff',
        labelEn: 'SD of Differences (σd)',
        labelZh: '测量差值标准差 (σd)',
        hintEn: 'SD of method differences',
        hintZh: '差值的标准差 σd',
        type: 'number',
        defaultValue: 1.0,
        min: 0.001,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'maxAllowableDiff',
        labelEn: 'Maximum Clinically Allowable Difference (δ > |μd| + 1.96σd)',
        labelZh: '临床最大允许误差上限 (δ，须大于 |μd| + 1.96σd)',
        hintEn: 'Must exceed |μd| + 1.96*σd',
        hintZh: '临床可接受界值 δ（必须大于预期 95% LoA 上限）',
        type: 'number',
        defaultValue: 2.6,
        min: 0.01,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const mu = Number(params.meanBias ?? 0.2);
      const sd = Math.max(1e-6, Number(params.sdDiff ?? 1.0));
      const delta = Math.max(1e-5, Number(params.maxAllowableDiff ?? 2.6));
      const alpha = Number(params.alpha ?? 0.025);
      const zLoA = 1.96; // 95% LoA
      const seLoA = sd * Math.sqrt(1 / n + (zLoA * zLoA) / (2 * (n - 1)));
      const tCrit = studentTQuantile(1 - alpha, n - 1);

      const tau1 = (delta - mu - zLoA * sd) / seLoA;
      const tau2 = (delta + mu - zLoA * sd) / seLoA;
      if (tau1 <= 0 || tau2 <= 0) {
        return {
          power: 0,
          n1: n,
          totalN: n,
          effectSize: delta,
          effectLabelEn: 'Max Allowable δ',
          effectLabelZh: '最大允许误差 δ',
        };
      }
      // Lu et al. (2016) Eq. 7
      const beta1 = 1 - normalCdf(tau1 - tCrit);
      const beta2 = 1 - normalCdf(tau2 - tCrit);
      const power = Math.max(0, 1 - beta1 - beta2);
      return {
        power: Math.min(1, power),
        n1: n,
        totalN: n,
        effectSize: delta,
        effectLabelEn: 'Allowable Limit ±δ',
        effectLabelZh: '最大允许误差 ±δ',
        extraMetrics: {
          expectedLowerLoA: Number((mu - 1.96 * sd).toFixed(3)),
          expectedUpperLoA: Number((mu + 1.96 * sd).toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【Bland-Altman 一致性评价样本量说明】依据 Lu et al. (2016) 方法，假定两种方法测量差值均值 μd = ${row.params.meanBias}、标准差 σd = ${row.params.sdDiff}（预期 95% 一致性界限为 [${row.extraMetrics?.expectedLowerLoA}, ${row.extraMetrics?.expectedUpperLoA}]），临床最大允许误差界限设定为 ±${row.effectSize}（单侧 α = ${row.alpha}）。纳入 N = ${row.totalN} 例配对样本可获得 ${(row.achievedPower * 100).toFixed(2)}% 的统计把握度。`
        : `Using Lu et al.'s (2016) Bland-Altman method comparison formula assuming mean bias = ${row.params.meanBias}, SD of differences = ${row.params.sdDiff} (expected 95% LoA [${row.extraMetrics?.expectedLowerLoA}, ${row.extraMetrics?.expectedUpperLoA}]), and maximum allowable clinical difference ±${row.effectSize} at one-sided α = ${row.alpha}, N = ${row.totalN} paired subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Lu et al. (2016, Int J Biostat) Bland-Altman LoA Power Verification
n <- ${row.totalN}; mu <- ${row.params.meanBias}; sd_d <- ${row.params.sdDiff}; delta <- ${row.effectSize}; alpha <- ${row.alpha}
se_loa <- sd_d * sqrt(1/n + 1.96^2 / (2 * (n - 1)))
t_crit <- qt(1 - alpha, df = n - 1)
b1 <- 1 - pnorm((delta - mu - 1.96 * sd_d)/se_loa - t_crit)
b2 <- 1 - pnorm((delta + mu - 1.96 * sd_d)/se_loa - t_crit)
power <- max(0, 1 - b1 - b2)
cat(sprintf("N=%d, Bland-Altman Agreement Power=%.5f\\n", n, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n, mu, sd_d, delta, alpha = ${row.totalN}, ${row.params.meanBias}, ${row.params.sdDiff}, ${row.effectSize}, ${row.alpha}
se_loa = sd_d * math.sqrt(1/n + 1.96**2 / (2 * (n - 1)))
t_crit = stats.t.ppf(1 - alpha, n - 1)
b1 = 1 - stats.norm.cdf((delta - mu - 1.96 * sd_d)/se_loa - t_crit)
b2 = 1 - stats.norm.cdf((delta + mu - 1.96 * sd_d)/se_loa - t_crit)
power = max(0.0, 1.0 - b1 - b2)
print(f"N={n}, Bland-Altman Agreement Power={power:.5f}")`,
    references: [
      {
        authors: 'Lu, M. J., Zhong, W. H., Liu, Y. X., Miao, H. Z., Li, Y. C., & Ji, M. H.',
        year: 2016,
        title: 'Sample size for assessing agreement between two methods of measurement by Bland-Altman method',
        journal: 'The International Journal of Biostatistics, 12(2)',
      },
    ],
  },
];
