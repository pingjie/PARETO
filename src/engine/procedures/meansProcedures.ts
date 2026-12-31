import {
  exactTostPower,
  fDistQuantile,
  nonCentralFCdf,
  nonCentralTCdf,
  normalCdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import type { ComputedRow, Language, ProcedureDefinition } from '../types';

function evalTTestHypothesisPower(opts: {
  trueEffect: number;
  se: number;
  df: number;
  alpha: number;
  hypothesis: string;
  alternative: string;
  margin: number;
  upperMargin?: number;
  useZ?: boolean;
}): number {
  const {
    trueEffect,
    se,
    df,
    alpha,
    hypothesis,
    alternative,
    margin,
    upperMargin,
    useZ = false,
  } = opts;

  if (se <= 0 || df <= 0) return 0;

  if (hypothesis === 'equivalence') {
    const loM = -Math.abs(margin);
    const hiM = upperMargin !== undefined ? Math.abs(upperMargin) : Math.abs(margin);
    const deltaLower = (trueEffect - loM) / se;
    const deltaUpper = (hiM - trueEffect) / se;
    if (useZ) {
      const zCrit = normalQuantile(1 - alpha);
      return Math.max(0, normalCdf(deltaUpper - zCrit) - normalCdf(-deltaLower + zCrit));
    }
    return exactTostPower(deltaLower, deltaUpper, df, alpha);
  }

  if (hypothesis === 'non_inferiority') {
    // H0: diff <= -|margin| (or margin if negative) vs H1: diff > margin_bound
    const niBound = margin <= 0 ? margin : -margin;
    const ncp = (trueEffect - niBound) / se;
    if (useZ) {
      const zCrit = normalQuantile(1 - alpha);
      return 1 - normalCdf(zCrit - ncp);
    }
    const tCrit = studentTQuantile(1 - alpha, df);
    return 1 - nonCentralTCdf(tCrit, df, ncp);
  }

  if (hypothesis === 'superiority_margin') {
    const smBound = Math.abs(margin);
    const ncp = (trueEffect - smBound) / se;
    if (useZ) {
      const zCrit = normalQuantile(1 - alpha);
      return 1 - normalCdf(zCrit - ncp);
    }
    const tCrit = studentTQuantile(1 - alpha, df);
    return 1 - nonCentralTCdf(tCrit, df, ncp);
  }

  // Standard inequality test (H0: effect = margin0, default 0)
  const ncp = (trueEffect - margin) / se;
  if (alternative === 'one_sided') {
    const dirNcp = Math.abs(ncp);
    if (useZ) {
      return 1 - normalCdf(normalQuantile(1 - alpha) - dirNcp);
    }
    const tCrit = studentTQuantile(1 - alpha, df);
    return 1 - nonCentralTCdf(tCrit, df, dirNcp);
  }

  // Two-sided inequality
  if (useZ) {
    const zCrit = normalQuantile(1 - alpha / 2);
    return 1 - normalCdf(zCrit - ncp) + normalCdf(-zCrit - ncp);
  }
  const tCrit = studentTQuantile(1 - alpha / 2, df);
  return Math.min(
    1,
    Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))
  );
}

export const MEANS_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'two-sample-means',
    categoryId: 'means-two-independent',
    crossCategories: ['non-inferiority', 'superiority-by-margin', 'equivalence'],
    nameEn: 'Two-Sample T-Tests (Equal / Welch Unequal Variance, NI, Equivalence)',
    nameZh: '两独立样本均值 t 检验（等方差 / Welch 不等方差 / 非劣效 / 等效）',
    summaryEn:
      'Exact non-central t and Owen-Phillips TOST power and sample size for comparing two independent group means across inequality, non-inferiority, superiority by a margin, and equivalence designs.',
    summaryZh:
      '基于精确非中心 t 分布与 Owen-Phillips 双单侧（TOST）积分，计算两独立样本均值在差异性、非劣效、优效界值与等效设计下的样本量、把握度与最小可检出效应量。',
    formulaLatex:
      'T \\sim t_{\\nu}(\\delta), \\quad \\delta = \\frac{(\\mu_1 - \\mu_2) - \\Delta_0}{\\sqrt{\\sigma_1^2/n_1 + \\sigma_2^2/n_2}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'meanDiff',
    effectSearchBounds: (p) => {
      const hyp = String(p.hypothesis ?? 'inequality');
      const m = Math.abs(Number(p.margin ?? 0));
      if (hyp === 'equivalence') return [0, Math.max(1e-5, m * 0.999)];
      if (hyp === 'non_inferiority') return [-m + 1e-4, Math.max(50, Number(p.sd1 ?? 10) * 10)];
      if (hyp === 'superiority_margin') return [m + 1e-4, m + Number(p.sd1 ?? 10) * 10];
      return [1e-4, Number(p.sd1 ?? 10) * 12];
    },
    minN1: 2,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设检验类型',
        hintEn: 'Inequality, Non-Inferiority, Superiority by Margin, or Equivalence (TOST)',
        hintZh: '选择常规差异性、非劣效、优效界值或等效（TOST）检验',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (H0: μ1 - μ2 = 0)', labelZh: '差异性检验 (Inequality)' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority (H1: μ1 - μ2 > -Δ)', labelZh: '非劣效检验 (Non-Inferiority)' },
          { value: 'superiority_margin', labelEn: 'Superiority by a Margin (H1: μ1 - μ2 > Δ)', labelZh: '优效界值检验 (Superiority by Margin)' },
          { value: 'equivalence', labelEn: 'Equivalence — TOST (-Δ < μ1 - μ2 < +Δ)', labelZh: '等效检验 (Equivalence TOST)' },
        ],
      },
      {
        key: 'varianceAssumption',
        labelEn: 'Variance & Test Statistic',
        labelZh: '方差假设与统计量',
        hintEn: 'Pooled Equal-Variance Student t, Welch-Satterthwaite Unequal-Variance t, or Z-Test',
        hintZh: '等方差合并 Student t、不等方差 Welch-Satterthwaite t 或正态 Z 检验',
        type: 'select',
        defaultValue: 'equal_t',
        options: [
          { value: 'equal_t', labelEn: 'Equal Variance (Exact Student t)', labelZh: '等方差精确 Student t 检验' },
          { value: 'unequal_welch', labelEn: 'Unequal Variance (Welch-Satterthwaite t)', labelZh: '不等方差 Welch t 检验' },
          { value: 'z_known', labelEn: 'Known Variance (Normal Z-Test)', labelZh: '已知方差正态 Z 检验' },
        ],
      },
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧设定',
        hintEn: 'Two-sided or One-sided (NI/Superiority use one-sided automatically)',
        hintZh: '双侧或单侧（非劣效/优效界值/TOST 自动按对应单侧自由度计算）',
        type: 'select',
        defaultValue: 'two_sided',
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') === 'inequality',
        options: [
          { value: 'two_sided', labelEn: 'Two-Sided (H1: μ1 ≠ μ2)', labelZh: '双侧检验 (Two-Sided)' },
          { value: 'one_sided', labelEn: 'One-Sided (H1: μ1 > μ2)', labelZh: '单侧检验 (One-Sided)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Supports multi-value grid, e.g. "0.80, 0.90"',
        hintZh: '支持多值网格输入，如 "0.80, 0.90"',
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
        hintEn: '0.05 for two-sided inequality; 0.025 for one-sided NI/Superiority; 0.05 for 90% CI TOST',
        hintZh: '双侧常用 0.05；非劣效/优效单侧常用 0.025；生物等效 TOST 常用 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Group 1 Sample Size (n1)',
        labelZh: '第 1 组样本量 (n1)',
        hintEn: 'Supports grid like "20 to 100 by 20"',
        hintZh: '支持范围语法，如 "20 to 100 by 20"',
        type: 'number',
        defaultValue: 50,
        min: 2,
        max: 1000000,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: '1.0 = equal group sizes; 2.0 = twice as many in Group 2',
        hintZh: '1.0 表示 1:1 等比例分配；2.0 表示 n2 = 2×n1',
        type: 'number',
        defaultValue: 1,
        min: 0.05,
        max: 20,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'meanDiff',
        labelEn: 'True Mean Difference (μ1 - μ2)',
        labelZh: '预期真实均值差 (μ1 - μ2)',
        hintEn: 'Expected difference under alternative H1 (e.g. "5" or "4, 5, 6")',
        hintZh: '备择假设下的真实均值差（等效或非劣效通常可填 0；支持多值如 "4, 5, 6"）',
        type: 'number',
        defaultValue: 5,
        step: 0.5,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'margin',
        labelEn: 'Margin Magnitude (|Δ|)',
        labelZh: '界值大小 (|Δ|)',
        hintEn: 'Margin |Δ| > 0 for Non-Inferiority (-Δ), Superiority (+Δ), or Equivalence (±Δ)',
        hintZh: '非劣效(-Δ)、优效(+Δ)或等效(±Δ)的临床界值绝对值',
        type: 'number',
        defaultValue: 2,
        min: 0,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'sd1',
        labelEn: 'Standard Deviation σ1 (or Common σ)',
        labelZh: '标准差 σ1（或共同标准差 σ）',
        hintEn: 'Population/estimated SD; supports grid like "10, 12"',
        hintZh: '总体或历史估计标准差；支持序列输入如 "10, 12"',
        type: 'number',
        defaultValue: 10,
        min: 0.0001,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'sd2',
        labelEn: 'Group 2 Standard Deviation (σ2)',
        labelZh: '第 2 组标准差 (σ2)',
        hintEn: 'Used when Welch unequal variance is selected',
        hintZh: '仅在不等方差模式下单独生效',
        type: 'number',
        defaultValue: 10,
        min: 0.0001,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.varianceAssumption ?? 'equal_t') !== 'equal_t',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate (0 - 0.90)',
        labelZh: '预期脱落/失访率 (0 - 0.90)',
        hintEn: 'e.g. 0.15 for 15% dropout -> inflates required enrollment N / (1 - d)',
        hintZh: '如 0.15 代表 15% 脱落率，自动按 N / (1 - d) 向上取整计算需入组总例数',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const ratio = Math.max(0.05, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(2, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const diff = Number(params.meanDiff ?? 5);
      const sd1 = Math.max(1e-9, Number(params.sd1 ?? 10));
      const varMode = String(params.varianceAssumption ?? 'equal_t');
      const sd2 = varMode === 'equal_t' ? sd1 : Math.max(1e-9, Number(params.sd2 ?? sd1));
      const alpha = Number(params.alpha ?? 0.05);
      const hypothesis = String(params.hypothesis ?? 'inequality');
      const alternative = String(params.alternative ?? 'two_sided');
      const margin = hypothesis === 'inequality' ? 0 : Math.abs(Number(params.margin ?? 0));

      let se: number;
      let df: number;
      if (varMode === 'equal_t') {
        se = sd1 * Math.sqrt(1 / n1 + 1 / n2);
        df = n1 + n2 - 2;
      } else {
        const v1 = (sd1 * sd1) / n1;
        const v2 = (sd2 * sd2) / n2;
        se = Math.sqrt(v1 + v2);
        df =
          ((v1 + v2) * (v1 + v2)) /
          ((v1 * v1) / Math.max(1, n1 - 1) + (v2 * v2) / Math.max(1, n2 - 1));
      }

      const power = evalTTestHypothesisPower({
        trueEffect: diff,
        se,
        df,
        alpha,
        hypothesis,
        alternative,
        margin,
        useZ: varMode === 'z_known',
      });

      const pooledSd = Math.sqrt(0.5 * (sd1 * sd1 + sd2 * sd2));
      const cohensD = diff / pooledSd;

      return {
        power,
        n1,
        n2,
        totalN,
        effectSize: Number(diff.toFixed(4)),
        effectLabelEn: 'μ1 - μ2',
        effectLabelZh: '均值差 (μ1 - μ2)',
        extraMetrics: {
          cohensD: Number(cohensD.toFixed(4)),
          df: Number(df.toFixed(2)),
        },
      };
    },
    generateReport: (row: ComputedRow, lang: Language) => {
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const sd1 = Number(row.params.sd1 ?? 10);
      const varMode = String(row.params.varianceAssumption ?? 'equal_t');
      const sd2 = varMode === 'equal_t' ? sd1 : Number(row.params.sd2 ?? sd1);
      const margin = Math.abs(Number(row.params.margin ?? 0));
      const pwrPct = (row.achievedPower * 100).toFixed(2);
      const dropPct = (row.dropoutRate * 100).toFixed(1);

      if (lang === 'zh') {
        const hypText =
          hyp === 'non_inferiority'
            ? `非劣效性检验（非劣效界值 Δ = -${margin}，单侧检验水准 α = ${row.alpha}）`
            : hyp === 'superiority_margin'
              ? `优效界值检验（优效界值 Δ = +${margin}，单侧检验水准 α = ${row.alpha}）`
              : hyp === 'equivalence'
                ? `双单侧等效性检验（TOST，等效区间 [-${margin}, +${margin}]，单侧 α = ${row.alpha}）`
                : `${row.params.alternative === 'one_sided' ? '单侧' : '双侧'}差异性检验（检验水准 α = ${row.alpha}）`;
        return `【样本量与把握度估算说明】本研究采用两独立样本均值比较设计，统计检验方法为${varMode === 'unequal_welch' ? '不等方差 Welch-Satterthwaite t 检验' : varMode === 'z_known' ? '正态 Z 检验' : '等方差双样本精确非中心 t 检验'}，实施${hypText}。假定组间真实均值差 μ1 - μ2 = ${row.effectSize}，标准差 σ1 = ${sd1}${varMode !== 'equal_t' ? `，σ2 = ${sd2}` : ''}，两组分配比例为 1:${row.params.allocationRatio}。计算表明：第 1 组需有效样本 ${row.n1} 例，第 2 组需 ${row.n2} 例（合计有效可评价样本 N = ${row.totalN} 例），可达到 ${pwrPct}% 的统计把握度（目标把握度 ${(row.targetPower * 100).toFixed(0)}%）。${row.dropoutRate > 0 ? `考虑 ${dropPct}% 的预期脱落/失访率，实际共需入组受试者至少 ${row.dropoutAdjustedN} 例。` : ''}（参考文献：Chow, Shao, Wang, & Lokhnygina, 2018.）`;
      }

      const hypEn =
        hyp === 'non_inferiority'
          ? `a one-sided non-inferiority test with margin -${margin} at alpha = ${row.alpha}`
          : hyp === 'superiority_margin'
            ? `a one-sided superiority-by-margin test with margin +${margin} at alpha = ${row.alpha}`
            : hyp === 'equivalence'
              ? `Two One-Sided Tests (TOST) of equivalence with bounds [-${margin}, +${margin}] at alpha = ${row.alpha}`
              : `a ${row.params.alternative === 'one_sided' ? 'one-sided' : 'two-sided'} inequality test at alpha = ${row.alpha}`;
      return `Sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total evaluable N = ${row.totalN}, allocation ratio 1:${row.params.allocationRatio}) achieve ${pwrPct}% power using ${varMode === 'unequal_welch' ? "Welch's unequal-variance t-test" : varMode === 'z_known' ? 'a two-sample Z-test' : 'an exact equal-variance two-sample non-central t-test'} (${hypEn}), assuming a true mean difference of ${row.effectSize} and standard deviation(s) σ1 = ${sd1}${varMode !== 'equal_t' ? `, σ2 = ${sd2}` : ''}.${row.dropoutRate > 0 ? ` Accounting for an anticipated ${dropPct}% dropout rate, a total of ${row.dropoutAdjustedN} subjects should be enrolled.` : ''} (Reference: Chow, Shao, Wang, & Lokhnygina, 2018.)`;
    },
    generateRCode: (row: ComputedRow) => {
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const sd1 = Number(row.params.sd1 ?? 10);
      const varMode = String(row.params.varianceAssumption ?? 'equal_t');
      const sd2 = varMode === 'equal_t' ? sd1 : Number(row.params.sd2 ?? sd1);
      const margin = Math.abs(Number(row.params.margin ?? 0));
      return `# PARETO Reproducible Verification Script (Base R)
n1 <- ${row.n1}; n2 <- ${row.n2}
diff <- ${row.effectSize}; sd1 <- ${sd1}; sd2 <- ${sd2}
alpha <- ${row.alpha}
se <- ${varMode === 'equal_t' ? 'sd1 * sqrt(1/n1 + 1/n2)' : 'sqrt(sd1^2/n1 + sd2^2/n2)'}
df <- ${varMode === 'equal_t' ? 'n1 + n2 - 2' : '(sd1^2/n1 + sd2^2/n2)^2 / ((sd1^2/n1)^2/(n1-1) + (sd2^2/n2)^2/(n2-1))'}
${
  hyp === 'non_inferiority'
    ? `ncp <- (diff - (-${margin})) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)`
    : hyp === 'superiority_margin'
      ? `ncp <- (diff - ${margin}) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)`
      : hyp === 'equivalence'
        ? `# Exact Phillips (1990) / PowerTOST Owen's Q integral (or PowerTOST::power.TOST)\ntcrit <- qt(1 - alpha, df)\ndelta_l <- (diff - (-${margin})) / se; delta_u <- (${margin} - diff) / se\nintegrand <- function(u) {\n  p <- pnorm(delta_u - tcrit * u) - pnorm(-delta_l + tcrit * u)\n  pmax(0, p) * 2 * (df/2)^(df/2) / gamma(df/2) * u^(df - 1) * exp(-df * u^2 / 2)\n}\npower <- integrate(integrand, lower = 0, upper = (delta_l + delta_u)/(2*tcrit))$value`
        : row.params.alternative === 'one_sided'
          ? `ncp <- abs(diff) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)`
          : `ncp <- diff / se\ntcrit <- qt(1 - alpha/2, df)\npower <- 1 - pt(tcrit, df = df, ncp = ncp) + pt(-tcrit, df = df, ncp = ncp)`
}
cat(sprintf("n1=%d, n2=%d, Total N=%d, Achieved Power=%.5f\\n", n1, n2, n1 + n2, power))`;
    },
    generatePythonCode: (row: ComputedRow) => {
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const sd1 = Number(row.params.sd1 ?? 10);
      const varMode = String(row.params.varianceAssumption ?? 'equal_t');
      const sd2 = varMode === 'equal_t' ? sd1 : Number(row.params.sd2 ?? sd1);
      const margin = Math.abs(Number(row.params.margin ?? 0));
      return `# PARETO Reproducible Verification Script (Python / SciPy)
import math
from scipy import stats, integrate

n1, n2 = ${row.n1}, ${row.n2}
diff, sd1, sd2, alpha = ${row.effectSize}, ${sd1}, ${sd2}, ${row.alpha}
se = ${varMode === 'equal_t' ? 'sd1 * math.sqrt(1/n1 + 1/n2)' : 'math.sqrt(sd1**2/n1 + sd2**2/n2)'}
df = ${varMode === 'equal_t' ? 'n1 + n2 - 2' : '(sd1**2/n1 + sd2**2/n2)**2 / ((sd1**2/n1)**2/(n1-1) + (sd2**2/n2)**2/(n2-1))'}
${
  hyp === 'non_inferiority'
    ? `ncp = (diff - (-${margin})) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)`
    : hyp === 'superiority_margin'
      ? `ncp = (diff - ${margin}) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)`
      : hyp === 'equivalence'
        ? `tcrit = stats.t.ppf(1 - alpha, df)\ndelta_l, delta_u = (diff + ${margin}) / se, (${margin} - diff) / se\nu_max = max(0.0, (delta_l + delta_u) / (2 * tcrit))\ndef integrand(u):\n    p = max(0.0, stats.norm.cdf(delta_u - tcrit * u) - stats.norm.cdf(-delta_l + tcrit * u))\n    dens = math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)\n    return p * dens\npower, _ = integrate.quad(integrand, 1e-8, u_max)`
        : row.params.alternative === 'one_sided'
          ? `ncp = abs(diff) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)`
          : `ncp = diff / se\ntcrit = stats.t.ppf(1 - alpha / 2, df)\npower = 1.0 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)`
}
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Achieved Power={power:.5f}")`;
    },
    references: [
      {
        authors: 'Chow, S.-C., Shao, J., Wang, H., & Lokhnygina, Y.',
        year: 2018,
        title: 'Sample Size Calculations in Clinical Research (3rd ed.)',
        journal: 'Chapman & Hall/CRC Biostatistics Series',
      },
      {
        authors: 'Phillips, K. F.',
        year: 1990,
        title: 'Power of the two one-sided tests procedure in bioequivalence',
        journal: 'Journal of Pharmacokinetics and Biopharmaceutics, 18(2), 137-144',
      },
    ],
  },

  {
    id: 'one-sample-mean',
    categoryId: 'means-one',
    crossCategories: ['non-inferiority', 'equivalence'],
    nameEn: 'One-Sample T-Tests / Z-Tests (Inequality, NI, Equivalence)',
    nameZh: '单样本均值 t / Z 检验（差异 / 非劣效 / 等效）',
    summaryEn:
      'Power and sample size for testing a single population mean against a reference value μ0 across exact Student t or Z distributions.',
    summaryZh:
      '检验单总体均值与参考基准值 μ0 的差异性、非劣效性、优效界值及双单侧等效性。',
    formulaLatex: 'T = \\frac{\\bar{X} - \\mu_0}{S / \\sqrt{n}} \\sim t_{n-1}\\left(\\frac{\\mu_1 - \\mu_0}{\\sigma / \\sqrt{n}}\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'meanDiff',
    effectSearchBounds: (p) => {
      const sd = Number(p.sd ?? 10);
      if (String(p.hypothesis) === 'equivalence') {
        return [0, Math.max(1e-5, Math.abs(Number(p.margin ?? 2)) * 0.999)];
      }
      return [1e-4, sd * 10];
    },
    minN1: 3,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设类型',
        hintEn: 'Inequality, Non-Inferiority, Superiority by Margin, or Equivalence',
        hintZh: '选择差异性、非劣效、优效界值或等效（TOST）',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (H0: μ = μ0)', labelZh: '差异性检验' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority', labelZh: '非劣效检验' },
          { value: 'superiority_margin', labelEn: 'Superiority by a Margin', labelZh: '优效界值检验' },
          { value: 'equivalence', labelEn: 'Equivalence (TOST)', labelZh: '等效检验 (TOST)' },
        ],
      },
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧',
        hintEn: 'Two-sided or One-sided',
        hintZh: '双侧或单侧',
        type: 'select',
        defaultValue: 'two_sided',
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') === 'inequality',
        options: [
          { value: 'two_sided', labelEn: 'Two-Sided', labelZh: '双侧检验' },
          { value: 'one_sided', labelEn: 'One-Sided', labelZh: '单侧检验' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '支持多值网格，如 "0.80, 0.90"',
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
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: 'Type I error rate',
        hintZh: '一类错误概率 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '样本量 (N)',
        hintEn: 'Number of subjects',
        hintZh: '受试者例数',
        type: 'number',
        defaultValue: 35,
        min: 3,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'meanDiff',
        labelEn: 'Mean Difference from Null (μ1 - μ0)',
        labelZh: '与目标基准值的均值差 (μ1 - μ0)',
        hintEn: 'Difference under alternative hypothesis',
        hintZh: '备择假设下真实均值与原假设基准之差',
        type: 'number',
        defaultValue: 3,
        step: 0.5,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'margin',
        labelEn: 'Margin Magnitude (|Δ|)',
        labelZh: '界值 (|Δ|)',
        hintEn: 'Clinical margin for NI / Superiority / Equivalence',
        hintZh: '非劣效/优效/等效临床界值绝对值',
        type: 'number',
        defaultValue: 2,
        min: 0,
        step: 0.5,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'sd',
        labelEn: 'Standard Deviation (σ)',
        labelZh: '标准差 (σ)',
        hintEn: 'Population standard deviation',
        hintZh: '标准差估计值',
        type: 'number',
        defaultValue: 6,
        min: 0.0001,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.90',
        hintZh: '如 0.10 表示 10%',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const sd = Math.max(1e-9, Number(params.sd ?? 6));
      const diff = Number(params.meanDiff ?? 3);
      const alpha = Number(params.alpha ?? 0.05);
      const hypothesis = String(params.hypothesis ?? 'inequality');
      const alternative = String(params.alternative ?? 'two_sided');
      const margin = hypothesis === 'inequality' ? 0 : Math.abs(Number(params.margin ?? 0));
      const se = sd / Math.sqrt(n1);
      const df = n1 - 1;
      const power = evalTTestHypothesisPower({
        trueEffect: diff,
        se,
        df,
        alpha,
        hypothesis,
        alternative,
        margin,
      });

      return {
        power,
        n1,
        totalN: n1,
        effectSize: Number(diff.toFixed(4)),
        effectLabelEn: 'μ1 - μ0',
        effectLabelZh: '均值差 (μ1 - μ0)',
        extraMetrics: { cohensD: Number((diff / sd).toFixed(4)), df },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【样本量估算说明】采用单样本精确非中心 t 检验（α = ${row.alpha}），当真实均值与基准值之差 μ1 - μ0 = ${row.effectSize}、标准差 σ = ${row.params.sd} 时，需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `按 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率校正后需入组 ${row.dropoutAdjustedN} 例。` : ''}`
        : `A single-group sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to detect a mean difference μ1 - μ0 = ${row.effectSize} assuming σ = ${row.params.sd} using an exact one-sample t-test at α = ${row.alpha}.${row.dropoutRate > 0 ? ` With ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ''}`,
    generateRCode: (row) => `# Base R One-Sample T-Test Power Verification
n <- ${row.totalN}; diff <- ${row.effectSize}; sd <- ${row.params.sd}; alpha <- ${row.alpha}
df <- n - 1; ncp <- diff / (sd / sqrt(n))
tcrit <- qt(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'}, df)
power <- ${row.params.alternative === 'one_sided' ? '1 - pt(tcrit, df, abs(ncp))' : '1 - pt(tcrit, df, ncp) + pt(-tcrit, df, ncp)'}
cat(sprintf("N=%d, Power=%.5f\\n", n, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n, diff, sd, alpha = ${row.totalN}, ${row.effectSize}, ${row.params.sd}, ${row.alpha}
df = n - 1; ncp = diff / (sd / math.sqrt(n))
tcrit = stats.t.ppf(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'}, df)
power = ${row.params.alternative === 'one_sided' ? '1 - stats.nct.cdf(tcrit, df, abs(ncp))' : '1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)'}
print(f"N={n}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Zar, J. H.',
        year: 2010,
        title: 'Biostatistical Analysis (5th ed.)',
        journal: 'Prentice Hall',
      },
    ],
  },

  {
    id: 'paired-means',
    categoryId: 'means-paired',
    crossCategories: ['non-inferiority', 'equivalence'],
    nameEn: 'Paired / Correlated T-Tests (Direct SD of Diff or Pre-Post Correlation ρ)',
    nameZh: '配对样本均值 t 检验（支持直接输入差值 SD 或前后测相关系数 ρ）',
    summaryEn:
      'Exact non-central t power and sample size for paired pre-post or matched-pair continuous data, supporting either SD of paired differences or (σ1, σ2, ρ) parameterization.',
    summaryZh:
      '针对自身前后对照或配对连续终点设计，支持直接输入配对差值标准差 σd 或由前后测标准差 (σ1, σ2) 与组内相关系数 ρ 自动合成。',
    formulaLatex: '\\sigma_d = \\sqrt{\\sigma_1^2 + \\sigma_2^2 - 2\\rho\\sigma_1\\sigma_2}, \\quad T \\sim t_{n-1}\\left(\\frac{\\mu_d - \\Delta_0}{\\sigma_d / \\sqrt{n}}\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'meanDiff',
    effectSearchBounds: (p) => [1e-4, Number(p.sdDiff ?? 8) * 10],
    minN1: 3,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设类型',
        hintEn: 'Inequality, Non-Inferiority, Superiority by Margin, or Equivalence',
        hintZh: '差异、非劣效、优效界值或等效（TOST）',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality', labelZh: '差异性检验' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority', labelZh: '非劣效检验' },
          { value: 'superiority_margin', labelEn: 'Superiority by a Margin', labelZh: '优效界值检验' },
          { value: 'equivalence', labelEn: 'Equivalence (TOST)', labelZh: '等效检验 (TOST)' },
        ],
      },
      {
        key: 'sdInputMode',
        labelEn: 'SD Input Parameterization',
        labelZh: '差值标准差输入方式',
        hintEn: 'Enter SD of paired differences directly, or compute from (σ1, σ2, ρ)',
        hintZh: '可直接输入差值标准差 σd，或输入前后测 σ1、σ2 与相关系数 ρ',
        type: 'select',
        defaultValue: 'direct_sdd',
        options: [
          { value: 'direct_sdd', labelEn: 'Direct SD of Paired Differences (σd)', labelZh: '直接输入配对差值标准差 (σd)' },
          { value: 'from_corr', labelEn: 'From Pre/Post SDs and Correlation (σ1, σ2, ρ)', labelZh: '由前后测 σ1, σ2 与相关系数 ρ 推算' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '支持序列网格，如 "0.80, 0.90"',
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
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Number of Pairs (N)',
        labelZh: '配对对数 (N)',
        hintEn: 'Number of matched pairs / subjects',
        hintZh: '配对数（或自身前后对照受试者例数）',
        type: 'number',
        defaultValue: 34,
        min: 3,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'meanDiff',
        labelEn: 'Mean Paired Difference (μd)',
        labelZh: '预期配对均值差 (μd)',
        hintEn: 'Mean difference under H1',
        hintZh: '备择假设下配对差值均值',
        type: 'number',
        defaultValue: 4,
        step: 0.5,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'margin',
        labelEn: 'Margin Magnitude (|Δ|)',
        labelZh: '界值 (|Δ|)',
        hintEn: 'Clinical margin for NI / Superiority / Equivalence',
        hintZh: '临床界值绝对值',
        type: 'number',
        defaultValue: 2,
        min: 0,
        step: 0.5,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'sdDiff',
        labelEn: 'SD of Paired Differences (σd)',
        labelZh: '配对差值标准差 (σd)',
        hintEn: 'Standard deviation of X1 - X2',
        hintZh: '差值变量 D = X1 - X2 的标准差',
        type: 'number',
        defaultValue: 8,
        min: 0.0001,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.sdInputMode ?? 'direct_sdd') === 'direct_sdd',
      },
      {
        key: 'sd1',
        labelEn: 'Time 1 SD (σ1)',
        labelZh: '基线/前测标准差 (σ1)',
        hintEn: 'SD of first measurement',
        hintZh: '第一次测量标准差',
        type: 'number',
        defaultValue: 8,
        min: 0.0001,
        step: 0.5,
        visibleWhen: (v) => String(v.sdInputMode ?? 'direct_sdd') === 'from_corr',
      },
      {
        key: 'sd2',
        labelEn: 'Time 2 SD (σ2)',
        labelZh: '随访/后测标准差 (σ2)',
        hintEn: 'SD of second measurement',
        hintZh: '第二次测量标准差',
        type: 'number',
        defaultValue: 8,
        min: 0.0001,
        step: 0.5,
        visibleWhen: (v) => String(v.sdInputMode ?? 'direct_sdd') === 'from_corr',
      },
      {
        key: 'corr',
        labelEn: 'Within-Pair Correlation (ρ)',
        labelZh: '配对相关系数 (ρ)',
        hintEn: 'Correlation between paired observations (-0.99 to 0.99)',
        hintZh: '前后测相关系数，支持多值对比，如 "0.3, 0.5, 0.7"',
        type: 'number',
        defaultValue: 0.5,
        min: -0.99,
        max: 0.99,
        step: 0.1,
        allowGrid: true,
        visibleWhen: (v) => String(v.sdInputMode ?? 'direct_sdd') === 'from_corr',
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
    evaluatePower: (n1, params) => {
      const mode = String(params.sdInputMode ?? 'direct_sdd');
      let sdd = Math.max(1e-9, Number(params.sdDiff ?? 8));
      if (mode === 'from_corr') {
        const s1 = Number(params.sd1 ?? 8);
        const s2 = Number(params.sd2 ?? 8);
        const rho = Math.min(0.9999, Math.max(-0.9999, Number(params.corr ?? 0.5)));
        sdd = Math.sqrt(Math.max(1e-12, s1 * s1 + s2 * s2 - 2 * rho * s1 * s2));
      }
      const diff = Number(params.meanDiff ?? 4);
      const alpha = Number(params.alpha ?? 0.05);
      const hypothesis = String(params.hypothesis ?? 'inequality');
      const margin = hypothesis === 'inequality' ? 0 : Math.abs(Number(params.margin ?? 0));
      const power = evalTTestHypothesisPower({
        trueEffect: diff,
        se: sdd / Math.sqrt(n1),
        df: n1 - 1,
        alpha,
        hypothesis,
        alternative: 'two_sided',
        margin,
      });

      return {
        power,
        n1,
        totalN: n1,
        effectSize: Number(diff.toFixed(4)),
        effectLabelEn: 'μd',
        effectLabelZh: '配对均值差 μd',
        extraMetrics: {
          computedSdDiff: Number(sdd.toFixed(4)),
          standardizedDz: Number((diff / sdd).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const sdd = row.extraMetrics?.computedSdDiff ?? row.params.sdDiff;
      return lang === 'zh'
        ? `【配对设计样本量说明】采用配对样本精确 t 检验（α = ${row.alpha}），在预期配对均值差 μd = ${row.effectSize}、配对差值标准差 σd = ${sdd} 的假定下，共需有效配对受试者 N = ${row.totalN} 对（例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后，需入组 ${row.dropoutAdjustedN} 例。` : ''}`
        : `A paired design with N = ${row.totalN} pairs achieves ${(row.achievedPower * 100).toFixed(2)}% power using an exact paired t-test at α = ${row.alpha}, assuming a mean paired difference μd = ${row.effectSize} and SD of paired differences σd = ${sdd}.${row.dropoutRate > 0 ? ` Inflated for ${(row.dropoutRate * 100).toFixed(1)}% dropout: ${row.dropoutAdjustedN} pairs.` : ''}`;
    },
    generateRCode: (row) => `# Paired T-Test Power Verification (Base R)
n <- ${row.totalN}; diff <- ${row.effectSize}; sdd <- ${row.extraMetrics?.computedSdDiff ?? row.params.sdDiff}; alpha <- ${row.alpha}
tcrit <- qt(1 - alpha/2, df = n - 1)
ncp <- diff / (sdd / sqrt(n))
power <- 1 - pt(tcrit, n - 1, ncp) + pt(-tcrit, n - 1, ncp)
cat(sprintf("Pairs N=%d, Power=%.5f\\n", n, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n, diff, sdd, alpha = ${row.totalN}, ${row.effectSize}, ${row.extraMetrics?.computedSdDiff ?? row.params.sdDiff}, ${row.alpha}
tcrit = stats.t.ppf(1 - alpha / 2, n - 1)
ncp = diff / (sdd / math.sqrt(n))
power = 1 - stats.nct.cdf(tcrit, n - 1, ncp) + stats.nct.cdf(-tcrit, n - 1, ncp)
print(f"Pairs N={n}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Chow, S.-C., Shao, J., Wang, H., & Lokhnygina, Y.',
        year: 2018,
        title: 'Sample Size Calculations in Clinical Research (3rd ed.), Chapter 3',
        journal: 'Chapman & Hall/CRC',
      },
    ],
  },

  {
    id: 'crossover-2x2-be',
    categoryId: 'means-crossover-2x2',
    crossCategories: ['crossover-designs', 'equivalence'],
    nameEn: '2×2 Cross-Over Bioequivalence & Equivalence (Log-Normal Ratio 80%-125% / Difference)',
    nameZh: '2×2 交叉设计生物等效性（BE 80%–125% AUC/Cmax 对数正态比值与均值差）',
    summaryEn:
      'Exact Diletti-Hauschke-Steinijans (1991) Owen-Phillips TOST sample size for 2×2 cross-over bioequivalence designs (such as 0.80–1.25 geometric mean ratio equivalence using intra-subject CV) and additive difference tests.',
    summaryZh:
      '依据 Diletti, Hauschke & Steinijans (1991) 精确双单侧 t 分布积分（常用于 80%–125% 几何均值比生物等效性设计），利用个体内变异系数（Intra-subject CV%）计算 2×2 交叉试验总例数。',
    formulaLatex:
      '\\sigma_w = \\sqrt{\\ln(1 + \\text{CV}_w^2)}, \\quad \\text{SE}_{\\ln(\\mu_T/\\mu_R)} = \\sigma_w \\sqrt{\\frac{2}{N_{\\text{total}}}}, \\quad \\nu = N_{\\text{total}} - 2',
    supportedTargets: ['sample_size', 'power'],
    minN1: 2, // n1 = subjects per sequence (total N = 2 * n1)
    parameters: [
      {
        key: 'scaleMode',
        labelEn: 'Scale & Endpoint Type',
        labelZh: '尺度与终点类型',
        hintEn: 'Log-normal Ratio (Bioequivalence AUC/Cmax 0.80-1.25) or Additive Mean Difference',
        hintZh: '药代动力学 AUC/Cmax 对数正态几何均值比（80%–125%）或普通正态差值等效',
        type: 'select',
        defaultValue: 'log_ratio_be',
        options: [
          { value: 'log_ratio_be', labelEn: 'Log-Normal Ratio (PK Bioequivalence 0.80 - 1.25)', labelZh: '对数正态几何均值比 (PK 生物等效 0.80–1.25)' },
          { value: 'normal_diff', labelEn: 'Additive Normal Difference (-Δ to +Δ)', labelZh: '普通正态均值差等效 (-Δ 至 +Δ)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Typically 0.80 or 0.90 in BE trials',
        hintZh: 'BE 试验常用 0.80 或 0.90，支持 "0.80, 0.90"',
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
        labelEn: 'One-Sided Significance Level (α)',
        labelZh: '单侧检验水准 (α)',
        hintEn: '0.05 corresponds to standard 90% Bioequivalence CI',
        hintZh: '0.05 对应标准 90% 生物等效置信区间',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Subjects per Sequence (n_seq, Total N = 2 × n_seq)',
        labelZh: '每序列例数 (n_seq，总例数 N = 2 × n_seq)',
        hintEn: 'Subjects in TR and RT sequences respectively',
        hintZh: 'TR 与 RT 每个给药序列的受试者人数',
        type: 'number',
        defaultValue: 12,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'gmr',
        labelEn: 'True Geometric Mean Ratio (GMR = μT / μR)',
        labelZh: '预期几何均值比 (GMR = μT / μR)',
        hintEn: 'Typically 0.95 or 1.00; supports grid "0.95, 1.00"',
        hintZh: '仿制药 BE 常用 0.95 或 1.00；支持序列输入 "0.95, 1.00"',
        type: 'number',
        defaultValue: 0.95,
        min: 0.7,
        max: 1.4,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'log_ratio_be',
      },
      {
        key: 'cvWithin',
        labelEn: 'Intra-Subject Coefficient of Variation (CV, e.g. 0.20 = 20%)',
        labelZh: '个体内变异系数 (CVw，如 0.20 代表 20%)',
        hintEn: 'Within-subject CV as proportion, e.g. "0.20, 0.25"',
        hintZh: '个体内变异系数小数形式，支持多值对比 "0.20, 0.25"',
        type: 'number',
        defaultValue: 0.2,
        min: 0.01,
        max: 1.5,
        step: 0.02,
        allowGrid: true,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'log_ratio_be',
      },
      {
        key: 'lowerBeLimit',
        labelEn: 'Lower BE Ratio Limit (θL)',
        labelZh: '等效下限比值 (θL)',
        hintEn: '0.80 for standard BE; 0.90 for narrow therapeutic index (NTID)',
        hintZh: '常规 BE 为 0.80；窄治疗窗药物可设 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.99,
        step: 0.05,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'log_ratio_be',
      },
      {
        key: 'upperBeLimit',
        labelEn: 'Upper BE Ratio Limit (θU)',
        labelZh: '等效上限比值 (θU)',
        hintEn: '1.25 for standard BE; 1.1111 for NTID',
        hintZh: '常规 BE 为 1.25；窄治疗窗药物可设 1.1111',
        type: 'number',
        defaultValue: 1.25,
        min: 1.01,
        max: 2.0,
        step: 0.05,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'log_ratio_be',
      },
      {
        key: 'trueDiff',
        labelEn: 'True Difference (μT - μR)',
        labelZh: '真实均值差 (μT - μR)',
        hintEn: 'Expected difference on additive scale',
        hintZh: '加性尺度下预期均值差',
        type: 'number',
        defaultValue: 0,
        step: 0.5,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'normal_diff',
      },
      {
        key: 'marginDiff',
        labelEn: 'Equivalence Margin (±Δ)',
        labelZh: '等效界值 (±Δ)',
        hintEn: 'Half-width of additive equivalence zone',
        hintZh: '加性等效界值绝对值',
        type: 'number',
        defaultValue: 5,
        min: 0.01,
        step: 0.5,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'normal_diff',
      },
      {
        key: 'sdWithin',
        labelEn: 'Within-Subject SD (σw)',
        labelZh: '个体内标准差 (σw)',
        hintEn: 'Intra-subject standard deviation',
        hintZh: '交叉设计个体内残差标准差',
        type: 'number',
        defaultValue: 4,
        min: 0.001,
        step: 0.5,
        visibleWhen: (v) => String(v.scaleMode ?? 'log_ratio_be') === 'normal_diff',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.90',
        hintZh: '预期脱落率（常设 0.15 ~ 0.20）',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (nSeq, params) => {
      const totalN = 2 * nSeq;
      const df = totalN - 2;
      const alpha = Number(params.alpha ?? 0.05);
      const scaleMode = String(params.scaleMode ?? 'log_ratio_be');

      if (scaleMode === 'log_ratio_be') {
        const gmr = Math.max(0.01, Number(params.gmr ?? 0.95));
        const cv = Math.max(0.001, Number(params.cvWithin ?? 0.2));
        const thetaL = Number(params.lowerBeLimit ?? 0.8);
        const thetaU = Number(params.upperBeLimit ?? 1.25);
        const sigmaW = Math.sqrt(Math.log(1 + cv * cv));
        // In 2x2 crossover with nSeq per sequence (totalN = 2*nSeq), Var(log(T/R)_hat) = 2 * sigmaW^2 / totalN = sigmaW^2 / nSeq
        const seLog = sigmaW * Math.sqrt(2 / totalN);
        const logRatio = Math.log(gmr);
        const deltaLower = (logRatio - Math.log(thetaL)) / seLog;
        const deltaUpper = (Math.log(thetaU) - logRatio) / seLog;
        const power = exactTostPower(deltaLower, deltaUpper, df, alpha);

        return {
          power,
          n1: nSeq,
          n2: nSeq,
          totalN,
          effectSize: gmr,
          effectLabelEn: 'GMR (μT/μR)',
          effectLabelZh: '几何均值比 GMR',
          extraMetrics: {
            cvPercent: `${(cv * 100).toFixed(1)}%`,
            sigmaLog: Number(sigmaW.toFixed(4)),
            df,
          },
        };
      }

      const trueDiff = Number(params.trueDiff ?? 0);
      const margin = Math.abs(Number(params.marginDiff ?? 5));
      const sdW = Math.max(1e-9, Number(params.sdWithin ?? 4));
      const se = sdW * Math.sqrt(2 / totalN);
      const power = exactTostPower(
        (trueDiff + margin) / se,
        (margin - trueDiff) / se,
        df,
        alpha
      );
      return {
        power,
        n1: nSeq,
        n2: nSeq,
        totalN,
        effectSize: trueDiff,
        effectLabelEn: 'μT - μR',
        effectLabelZh: '均值差 μT - μR',
        extraMetrics: { df },
      };
    },
    generateReport: (row, lang) => {
      if (String(row.params.scaleMode ?? 'log_ratio_be') === 'log_ratio_be') {
        const cvPct = (Number(row.params.cvWithin ?? 0.2) * 100).toFixed(1);
        return lang === 'zh'
          ? `【2×2 交叉生物等效性（BE）样本量估算】采用标准双序列双周期（2×2）交叉设计评价受试制剂（T）与参比制剂（R）的生物等效性。等效标准设定为主要药代动力学参数几何均值比的 90% 置信区间（对应双单侧检验 TOST 单侧 α = ${row.alpha}）落在 ${(Number(row.params.lowerBeLimit) * 100).toFixed(0)}%–${(Number(row.params.upperBeLimit) * 100).toFixed(2)}% 范围内。假定个体内变异系数 CVw = ${cvPct}%，预期几何均值比 GMR = ${row.effectSize}，每序列需完成有效受试者 ${row.n1} 例（两序列合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后，建议入组至少 ${row.dropoutAdjustedN} 例（按两序列等分向上取整）。` : ''}（参考文献：Diletti, Hauschke, & Steinijans, 1991.）`
          : `In a 2×2 cross-over bioequivalence design with ${row.n1} subjects per sequence (total evaluable N = ${row.totalN}), Two One-Sided Tests (TOST) at one-sided α = ${row.alpha} (90% CI within [${row.params.lowerBeLimit}, ${row.params.upperBeLimit}]) achieve ${(row.achievedPower * 100).toFixed(2)}% power assuming an intra-subject CV of ${cvPct}% and true geometric mean ratio GMR = ${row.effectSize}.${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ''} (Reference: Diletti, Hauschke, & Steinijans, 1991.)`;
      }
      return lang === 'zh'
        ? `2×2 交叉等效试验每序列 ${row.n1} 例（总有效 N = ${row.totalN}），双单侧等效界值 ±${row.params.marginDiff}，把握度 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `A 2×2 cross-over equivalence trial with N = ${row.totalN} (${row.n1}/sequence) achieves ${(row.achievedPower * 100).toFixed(2)}% power for bounds ±${row.params.marginDiff} at α = ${row.alpha}.`;
    },
    generateRCode: (row) => `# 2x2 Cross-Over Bioequivalence Verification (Matches CRAN PowerTOST::sampleN.TOST)
total_N <- ${row.totalN}; df <- total_N - 2; alpha <- ${row.alpha}
cv <- ${row.params.cvWithin ?? 0.2}; gmr <- ${row.params.gmr ?? 0.95}
theta1 <- ${row.params.lowerBeLimit ?? 0.8}; theta2 <- ${row.params.upperBeLimit ?? 1.25}
sw <- sqrt(log(1 + cv^2)); se <- sw * sqrt(2 / total_N)
tcrit <- qt(1 - alpha, df)
dl <- (log(gmr) - log(theta1)) / se; du <- (log(theta2) - log(gmr)) / se
integrand <- function(u) {
  pmax(0, pnorm(du - tcrit * u) - pnorm(-dl + tcrit * u)) *
    2 * (df/2)^(df/2) / gamma(df/2) * u^(df - 1) * exp(-df * u^2 / 2)
}
power <- integrate(integrand, 0, (dl + du)/(2*tcrit))$value
cat(sprintf("Total N=%d (%d/seq), Exact TOST Power=%.5f\\n", total_N, total_N/2, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
total_n = ${row.totalN}; df = total_n - 2; alpha = ${row.alpha}
cv, gmr = ${row.params.cvWithin ?? 0.2}, ${row.params.gmr ?? 0.95}
theta1, theta2 = ${row.params.lowerBeLimit ?? 0.8}, ${row.params.upperBeLimit ?? 1.25}
sw = math.sqrt(math.log(1 + cv**2)); se = sw * math.sqrt(2 / total_n)
tcrit = stats.t.ppf(1 - alpha, df)
dl, du = (math.log(gmr) - math.log(theta1)) / se, (math.log(theta2) - math.log(gmr)) / se
def fn(u):
    p = max(0.0, stats.norm.cdf(du - tcrit * u) - stats.norm.cdf(-dl + tcrit * u))
    dens = math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)
    return p * dens
power, _ = integrate.quad(fn, 1e-8, max(1e-7, (dl + du)/(2*tcrit)))
print(f"Total N={total_n}, Exact BE Power={power:.5f}")`,
    references: [
      {
        authors: 'Diletti, E., Hauschke, D., & Steinijans, V. W.',
        year: 1991,
        title: 'Sample size determination for bioequivalence assessment by means of confidence intervals',
        journal: 'International Journal of Clinical Pharmacology, Therapy and Toxicology, 29(1), 1-8',
      },
    ],
  },

  {
    id: 'one-way-anova',
    categoryId: 'means-many-anova',
    nameEn: 'One-Way Analysis of Variance (ANOVA F-Test for k Group Means)',
    nameZh: '单因素方差分析（多组均值比较精确非中心 F 检验）',
    summaryEn:
      'Exact non-central F-distribution power and sample size for comparing k independent group means via Cohen’s f or between-group SD σm / within-group SD σ.',
    summaryZh:
      '基于精确非中心 F 分布计算 k 个独立组均值比较的每组样本量与把握度，支持输入效应量 Cohen’s f 或组间均值标准差 σm 与组内标准差 σ。',
    formulaLatex:
      'F \\sim F_{k-1,\\, k(n-1)}(\\lambda), \\quad \\lambda = N f^2 = N \\frac{\\sigma_m^2}{\\sigma^2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'cohenF',
    effectSearchBounds: () => [0.005, 3.0],
    minN1: 2,
    parameters: [
      {
        key: 'kGroups',
        labelEn: 'Number of Groups (k)',
        labelZh: '组数 (k)',
        hintEn: 'Number of treatment arms/groups (k ≥ 2)',
        hintZh: '比较的独立组数（k ≥ 2，如 3 或 4）',
        type: 'number',
        defaultValue: 3,
        min: 2,
        max: 50,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '支持多值输入 "0.80, 0.90"',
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
        hintEn: 'Overall F-test alpha',
        hintZh: '总 F 检验水准 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size per Group (n)',
        labelZh: '每组样本量 (n)',
        hintEn: 'Subjects per group (Total N = k × n)',
        hintZh: '每组例数（总样本量 N = k × n）',
        type: 'number',
        defaultValue: 53,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'cohenF',
        labelEn: "Effect Size (Cohen's f = σm / σ)",
        labelZh: "效应量 (Cohen's f = σm / σ)",
        hintEn: '0.10 = small, 0.25 = medium, 0.40 = large; supports grid "0.25, 0.40"',
        hintZh: 'Cohen 基准：0.10 小，0.25 中，0.40 大；支持多值如 "0.25, 0.40"',
        type: 'number',
        defaultValue: 0.25,
        min: 0.005,
        max: 5,
        step: 0.05,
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
    evaluatePower: (nPerGroup, params) => {
      const k = Math.max(2, Math.round(Number(params.kGroups ?? 3)));
      const totalN = k * nPerGroup;
      const f = Math.max(1e-6, Number(params.cohenF ?? 0.25));
      const alpha = Number(params.alpha ?? 0.05);
      const df1 = k - 1;
      const df2 = k * (nPerGroup - 1);
      const lambda = totalN * f * f;
      const fCrit = fDistQuantile(1 - alpha, df1, df2);
      const power = 1 - nonCentralFCdf(fCrit, df1, df2, lambda);

      return {
        power,
        n1: nPerGroup,
        totalN,
        effectSize: Number(f.toFixed(4)),
        effectLabelEn: "Cohen's f",
        effectLabelZh: "效应量 Cohen's f",
        extraMetrics: {
          kGroups: k,
          df1,
          df2,
          noncentralityLambda: Number(lambda.toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多组单因素方差分析（ANOVA）样本量估算】研究共设 k = ${row.params.kGroups} 个平行组，采用单因素方差分析精确非中心 F 检验（α = ${row.alpha}）。假定效应量 Cohen's f = ${row.effectSize}，每组需有效受试者 ${row.n1} 例（${row.params.kGroups} 组合计有效样本 N = ${row.totalN} 例），可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `按 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率校正后，总入组样本量至少 ${row.dropoutAdjustedN} 例。` : ''}`
        : `In a one-way ANOVA study with k = ${row.params.kGroups} groups, n = ${row.n1} subjects per group (total evaluable N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power using an exact non-central F-test (df1 = ${Number(row.params.kGroups) - 1}, df2 = ${Number(row.params.kGroups) * (row.n1 - 1)}) at α = ${row.alpha} to detect Cohen's f = ${row.effectSize}.`,
    generateRCode: (row) => `# One-Way ANOVA Exact Non-Central F Verification (Matches pwr::pwr.anova.test)
k <- ${row.params.kGroups}; n <- ${row.n1}; f <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- k - 1; df2 <- k * (n - 1); lambda <- k * n * f^2
fcrit <- qf(1 - alpha, df1, df2)
power <- 1 - pf(fcrit, df1, df2, ncp = lambda)
cat(sprintf("k=%d, n/group=%d, Total N=%d, Power=%.5f\\n", k, n, k*n, power))`,
    generatePythonCode: (row) => `from scipy import stats
k, n, f, alpha = ${row.params.kGroups}, ${row.n1}, ${row.effectSize}, ${row.alpha}
df1, df2 = k - 1, k * (n - 1)
lam = k * n * (f ** 2)
fcrit = stats.f.ppf(1 - alpha, df1, df2)
power = 1.0 - stats.ncf.cdf(fcrit, df1, df2, lam)
print(f"k={k}, n/group={n}, Total N={k*n}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Cohen, J.',
        year: 1988,
        title: 'Statistical Power Analysis for the Behavioral Sciences (2nd ed.)',
        journal: 'Lawrence Erlbaum Associates',
      },
    ],
  },

  {
    id: 'nonparametric-mann-whitney',
    categoryId: 'nonparametric',
    nameEn: 'Mann-Whitney-Wilcoxon Two-Sample Rank-Sum Test (Noether Probability P(X > Y))',
    nameZh: '非参数 Mann-Whitney U / Wilcoxon 秩和检验（Noether 超越概率法）',
    summaryEn:
      'Sample size and power for comparing two independent distributions nonparametrically via Mann-Whitney probability p = P(X > Y) (Noether 1987).',
    summaryZh:
      '采用 Noether (1987) 经典非参数秩和公式，基于组间超越概率 p = P(X > Y)（原假设 p = 0.50）估算两独立样本非参数检验样本量。',
    formulaLatex:
      'Z = \\sqrt{\\frac{12 n_1 n_2}{N + 1}} \\left(P(X > Y) - 0.5\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'probSuperiority',
    effectSearchBounds: () => [0.501, 0.999],
    minN1: 3,
    parameters: [
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧',
        hintEn: 'Two-sided or one-sided',
        hintZh: '双侧或单侧',
        type: 'select',
        defaultValue: 'two_sided',
        options: [
          { value: 'two_sided', labelEn: 'Two-Sided (H0: P(X>Y) = 0.5)', labelZh: '双侧检验' },
          { value: 'one_sided', labelEn: 'One-Sided (H1: P(X>Y) > 0.5)', labelZh: '单侧检验' },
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
        labelEn: 'Group 1 Sample Size (n1)',
        labelZh: '第 1 组样本量 (n1)',
        hintEn: 'Group 1 subjects',
        hintZh: '第 1 组受试者例数',
        type: 'number',
        defaultValue: 64,
        min: 3,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: 'n2 / n1',
        hintZh: '两组分配比',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 20,
        step: 0.5,
      },
      {
        key: 'probSuperiority',
        labelEn: 'Mann-Whitney Probability P(X > Y)',
        labelZh: '超越概率 P(X > Y)',
        hintEn: '0.50 = null; 0.56 = small, 0.64 = medium, 0.71 = large',
        hintZh: '0.50 为无差异；Cohen 对应值：0.56 小，0.64 中，0.71 大',
        type: 'number',
        defaultValue: 0.64,
        min: 0.01,
        max: 0.99,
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
    evaluatePower: (n1, params) => {
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(3, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const pSup = Number(params.probSuperiority ?? 0.64);
      const alpha = Number(params.alpha ?? 0.05);
      const twoSided = String(params.alternative ?? 'two_sided') === 'two_sided';
      const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
      const zMean = Math.sqrt((12 * n1 * n2) / (totalN + 1)) * Math.abs(pSup - 0.5);
      const power = twoSided
        ? 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean)
        : 1 - normalCdf(zCrit - zMean);

      return {
        power,
        n1,
        n2,
        totalN,
        effectSize: pSup,
        effectLabelEn: 'P(X > Y)',
        effectLabelZh: '超越概率 P(X > Y)',
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【非参数 Mann-Whitney-Wilcoxon 检验样本量说明】依据 Noether (1987) 公式，当组间超越概率 P(X > Y) = ${row.effectSize}、检验水准 α = ${row.alpha} 时，两组分别需要 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Noether's (1987) Mann-Whitney-Wilcoxon sample size method with P(X > Y) = ${row.effectSize} at α = ${row.alpha}, sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Noether (1987) Mann-Whitney-Wilcoxon Power Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; p_sup <- ${row.effectSize}; alpha <- ${row.alpha}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
z_mean <- sqrt(12 * n1 * n2 / (n1 + n2 + 1)) * abs(p_sup - 0.5)
power <- 1 - pnorm(z_crit - z_mean)
cat(sprintf("n1=%d, n2=%d, Power=%.5f\\n", n1, n2, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, p_sup, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
z_mean = math.sqrt(12 * n1 * n2 / (n1 + n2 + 1)) * abs(p_sup - 0.5)
power = 1 - stats.norm.cdf(z_crit - z_mean)
print(f"n1={n1}, n2={n2}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Noether, G. E.',
        year: 1987,
        title: 'Sample size determination for some common nonparametric tests',
        journal: 'Journal of the American Statistical Association, 82(398), 645-647',
      },
    ],
  },
];
