import {
  binomialCdf,
  binomialUpperTail,
  chiSquareQuantile,
  nonCentralChiSquareCdf,
  normalCdf,
  normalQuantile,
} from '../math/distributions';
import type { ComputedRow, Language, ProcedureDefinition } from '../types';

/**
 * Solve Farrington & Manning (1990) Restricted Maximum Likelihood Estimates (p1_tilde, p2_tilde)
 * under H0: p1 - p2 = delta0 with allocation ratio R = n2 / n1.
 * Uses strictly monotone 1D log-likelihood score bisection -> 1e-15 exactness with zero singularities!
 */
export function solveFarringtonManningDiffRmle(
  p1: number,
  p2: number,
  delta0: number,
  ratioR: number
): [number, number] {
  if (Math.abs(delta0) < 1e-14) {
    const pBar = (p1 + ratioR * p2) / (1 + ratioR);
    return [pBar, pBar];
  }
  const loBound = Math.max(1e-11, delta0 + 1e-11);
  const hiBound = Math.min(1 - 1e-11, 1 + delta0 - 1e-11);
  if (hiBound <= loBound) {
    const mid = Math.min(1 - 1e-6, Math.max(1e-6, 0.5 * (loBound + hiBound)));
    return [mid, Math.min(1 - 1e-6, Math.max(1e-6, mid - delta0))];
  }

  const scoreFn = (pt1: number): number => {
    const pt2 = pt1 - delta0;
    return (
      (p1 - pt1) / (pt1 * (1 - pt1)) +
      (ratioR * (p2 - pt2)) / (pt2 * (1 - pt2))
    );
  };

  let lo = loBound;
  let hi = hiBound;
  for (let iter = 0; iter < 65; iter++) {
    const mid = 0.5 * (lo + hi);
    if (scoreFn(mid) > 0) lo = mid;
    else hi = mid;
  }
  const p1Tilde = 0.5 * (lo + hi);
  return [p1Tilde, p1Tilde - delta0];
}

export const PROPORTIONS_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'two-proportions',
    categoryId: 'proportions-two-independent',
    crossCategories: ['non-inferiority', 'superiority-by-margin', 'equivalence'],
    nameEn: 'Two Independent Proportions (Pooled Z, Unpooled Z, Yates, Farrington-Manning Score)',
    nameZh: '两独立样本率/比例检验（Pooled Z / Unpooled Z / Yates / Farrington-Manning 似然得分法）',
    summaryEn:
      'Comprehensive sample size and power for comparing two independent proportions across Inequality, Non-Inferiority, Superiority by Margin, and Equivalence using Pooled Z, Unpooled Z, Yates Continuity Correction, or Farrington & Manning (1990) Likelihood Score.',
    summaryZh:
      '全面覆盖两独立样本率比较的差异性、非劣效、优效界值与等效（TOST）检验，内置 Farrington & Manning (1990) 限制极大似然得分法（RMLE Score）、合并/非合并方差 Z 检验及 Yates 连续性校正。',
    formulaLatex:
      'Z_{\\text{FM}} = \\frac{(\\hat{p}_1 - \\hat{p}_2) - \\delta_0}{\\sqrt{\\tilde{p}_1(1-\\tilde{p}_1)/n_1 + \\tilde{p}_2(1-\\tilde{p}_2)/n_2}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'p1',
    effectSearchBounds: (p) => {
      const p2 = Number(p.p2 ?? 0.5);
      const hyp = String(p.hypothesis ?? 'inequality');
      const margin = Math.abs(Number(p.margin ?? 0.1));
      if (hyp === 'equivalence') {
        return [p2, Math.min(0.999, p2 + margin * 0.98)];
      }
      if (hyp === 'non_inferiority') {
        return [Math.max(0.001, p2 - margin + 0.002), 0.999];
      }
      if (hyp === 'superiority_margin') {
        return [Math.min(0.998, p2 + margin + 0.002), 0.999];
      }
      return [Math.min(0.998, p2 + 0.001), 0.999];
    },
    minN1: 4,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设检验类型',
        hintEn: 'Inequality, Non-Inferiority, Superiority by Margin, or Equivalence',
        hintZh: '选择差异性、非劣效、优效界值或双单侧等效检验',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (H0: p1 - p2 = 0)', labelZh: '差异性检验 (Inequality)' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority (H1: p1 - p2 > -Δ)', labelZh: '非劣效检验 (Non-Inferiority)' },
          { value: 'superiority_margin', labelEn: 'Superiority by a Margin (H1: p1 - p2 > +Δ)', labelZh: '优效界值检验 (Superiority by Margin)' },
          { value: 'equivalence', labelEn: 'Equivalence — TOST (-Δ < p1 - p2 < +Δ)', labelZh: '等效检验 (Equivalence TOST)' },
        ],
      },
      {
        key: 'testMethod',
        labelEn: 'Test Statistic Method',
        labelZh: '统计检验方法',
        hintEn: 'Farrington-Manning Score is standard for NI/Equivalence; Pooled Z is standard Pearson Chi-Square equivalent',
        hintZh: '差异性默认推荐合并方差 Z（等价于 Pearson 卡方）；非劣效/等效强烈推荐 Farrington-Manning 似然得分法',
        type: 'select',
        defaultValue: 'farrington_manning',
        options: [
          { value: 'farrington_manning', labelEn: 'Likelihood Score (Farrington & Manning 1990)', labelZh: 'Farrington-Manning 似然得分法 (Farrington & Manning 1990)' },
          { value: 'z_pooled', labelEn: 'Z-Test (Pooled Variance / Pearson Chi-Sq)', labelZh: '合并方差 Z 检验 (Pooled / Pearson χ²)' },
          { value: 'z_unpooled', labelEn: 'Z-Test (Unpooled Wald Variance)', labelZh: '非合并方差 Z 检验 (Unpooled Wald)' },
          { value: 'z_yates', labelEn: 'Z-Test with Continuity Correction (Fleiss/Yates)', labelZh: '连续性校正 Z 检验 (Fleiss / Yates CC)' },
        ],
      },
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧',
        hintEn: 'Two-sided or one-sided',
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
        hintEn: 'Supports multi-value grid like "0.80, 0.90"',
        hintZh: '支持序列输入，如 "0.80, 0.90"',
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
        hintEn: '0.05 two-sided inequality; 0.025 one-sided NI',
        hintZh: '双侧差异通常 0.05；非劣效单侧通常 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Treatment Group Sample Size (n1)',
        labelZh: '试验组样本量 (n1)',
        hintEn: 'Group 1 subjects',
        hintZh: '试验组例数',
        type: 'number',
        defaultValue: 100,
        min: 4,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for 1:1 randomization',
        hintZh: '1.0 表示 1:1 随机分配',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 20,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'p1',
        labelEn: 'Group 1 (Treatment) Proportion (p1)',
        labelZh: '试验组预期有效率/事件率 (p1)',
        hintEn: 'Proportion between 0.001 and 0.999; supports grid "0.65, 0.70"',
        hintZh: '0~1 之间的小数，支持序列输入如 "0.65, 0.70"',
        type: 'number',
        defaultValue: 0.7,
        min: 0.0001,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'p2',
        labelEn: 'Group 2 (Control) Proportion (p2)',
        labelZh: '对照组预期有效率/事件率 (p2)',
        hintEn: 'Control proportion between 0.001 and 0.999',
        hintZh: '对照组预期比例（0~1 小数）',
        type: 'number',
        defaultValue: 0.5,
        min: 0.0001,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'margin',
        labelEn: 'Margin Magnitude (|Δ| on Difference Scale)',
        labelZh: '界值大小 (|Δ|，率差绝对值)',
        hintEn: 'e.g. 0.10 means -10% NI margin (H0: p1 - p2 ≤ -0.10)',
        hintZh: '例如 0.10 代表 -10% 非劣效界值（H0: p1 - p2 ≤ -0.10）',
        type: 'number',
        defaultValue: 0.1,
        min: 0.001,
        max: 0.8,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.90',
        hintZh: '如 0.10 表示 10% 脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const ratio = Math.max(0.05, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(4, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const p1 = Math.min(0.9999, Math.max(0.0001, Number(params.p1 ?? 0.7)));
      const p2 = Math.min(0.9999, Math.max(0.0001, Number(params.p2 ?? 0.5)));
      const alpha = Number(params.alpha ?? 0.05);
      const hyp = String(params.hypothesis ?? 'inequality');
      const method = String(params.testMethod ?? 'farrington_manning');
      const alternative = String(params.alternative ?? 'two_sided');
      const margin = hyp === 'inequality' ? 0 : Math.abs(Number(params.margin ?? 0.1));

      const seAlt = Math.sqrt((p1 * (1 - p1)) / n1 + (p2 * (1 - p2)) / n2);
      const cc = method === 'z_yates' ? 0.5 * (1 / n1 + 1 / n2) : 0;

      const computeOneSidedExceedPower = (
        delta0: number,
        direction: 1 | -1,
        alphaTail: number
      ): number => {
        const zCrit = normalQuantile(1 - alphaTail);
        let seNull: number;
        if (method === 'z_unpooled') {
          seNull = seAlt;
        } else if (method === 'farrington_manning' || Math.abs(delta0) > 1e-12) {
          const [pt1, pt2] = solveFarringtonManningDiffRmle(p1, p2, delta0, n2 / n1);
          seNull = Math.sqrt((pt1 * (1 - pt1)) / n1 + (pt2 * (1 - pt2)) / n2);
        } else {
          const pBar = (n1 * p1 + n2 * p2) / totalN;
          seNull = Math.sqrt(pBar * (1 - pBar) * (1 / n1 + 1 / n2));
        }

        const effectGap = direction * (p1 - p2 - delta0) - cc;
        return normalCdf((effectGap - zCrit * seNull) / Math.max(1e-15, seAlt));
      };

      let power = 0;
      if (hyp === 'non_inferiority') {
        power = computeOneSidedExceedPower(-margin, 1, alpha);
      } else if (hyp === 'superiority_margin') {
        power = computeOneSidedExceedPower(margin, 1, alpha);
      } else if (hyp === 'equivalence') {
        const beta1 = 1 - computeOneSidedExceedPower(-margin, 1, alpha);
        const beta2 = 1 - computeOneSidedExceedPower(margin, -1, alpha);
        power = Math.max(0, 1 - beta1 - beta2);
      } else if (alternative === 'one_sided') {
        const dir: 1 | -1 = p1 >= p2 ? 1 : -1;
        power = computeOneSidedExceedPower(0, dir, alpha);
      } else {
        power =
          computeOneSidedExceedPower(0, 1, alpha / 2) +
          computeOneSidedExceedPower(0, -1, alpha / 2);
      }

      const diff = p1 - p2;
      const rr = p1 / p2;
      const or = (p1 / (1 - p1)) / (p2 / (1 - p2));

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN,
        effectSize: Number(diff.toFixed(4)),
        effectLabelEn: 'p1 - p2',
        effectLabelZh: '率差 (p1 - p2)',
        extraMetrics: {
          p1,
          p2,
          riskRatio: Number(rr.toFixed(4)),
          oddsRatio: Number(or.toFixed(4)),
        },
      };
    },
    generateReport: (row: ComputedRow, lang: Language) => {
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const method = String(row.params.testMethod ?? 'farrington_manning');
      const p1 = Number(row.params.p1 ?? 0.7);
      const p2 = Number(row.params.p2 ?? 0.5);
      const margin = Math.abs(Number(row.params.margin ?? 0.1));
      const methodZh =
        method === 'farrington_manning'
          ? 'Farrington & Manning (1990) 限制极大似然得分检验（Likelihood Score Test）'
          : method === 'z_yates'
            ? 'Fleiss-Yates 连续性校正 Z 检验'
            : method === 'z_unpooled'
              ? '非合并方差 Wald Z 检验'
              : '合并方差 Z 检验（Pearson χ² 等价法）';
      if (lang === 'zh') {
        const hypZh =
          hyp === 'non_inferiority'
            ? `非劣效性检验（非劣效界值 Δ = -${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）`
            : hyp === 'superiority_margin'
              ? `优效界值检验（优效界值 Δ = +${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）`
              : hyp === 'equivalence'
                ? `双单侧等效检验（TOST 界值 ±${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）`
                : `${row.params.alternative === 'one_sided' ? '单侧' : '双侧'}差异性检验（α = ${row.alpha}）`;
        return `【两独立样本率样本量估算说明】本研究主要终点为二分类比例指标，采用${methodZh}实施${hypZh}。假定试验组预期率 p1 = ${(p1 * 100).toFixed(1)}%，对照组预期率 p2 = ${(p2 * 100).toFixed(1)}%（组间率差 ${(row.effectSize * 100).toFixed(2)}%），按 1:${row.params.allocationRatio} 随机分配。计算得试验组需有效样本 n1 = ${row.n1} 例，对照组需 n2 = ${row.n2} 例（合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 的脱落率，共需入组至少 ${row.dropoutAdjustedN} 例受试者。` : ''}（参考文献：Farrington & Manning, 1990; Fleiss, Levin, & Paik, 2003.）`;
      }
      return `Sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total evaluable N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power to compare two independent proportions (p1 = ${p1}, p2 = ${p2}, difference = ${row.effectSize}) using the ${method === 'farrington_manning' ? 'Farrington-Manning (1990) likelihood score test' : method} (${hyp} at α = ${row.alpha}).${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ''}`;
    },
    generateRCode: (row: ComputedRow) => {
      const p1 = Number(row.params.p1 ?? 0.7);
      const p2 = Number(row.params.p2 ?? 0.5);
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const margin = hyp === 'inequality' ? 0 : Math.abs(Number(row.params.margin ?? 0.1));
      const delta0 = hyp === 'non_inferiority' ? -margin : hyp === 'superiority_margin' ? margin : 0;
      return `# Two Independent Proportions Verification (Farrington & Manning 1990 RMLE Score in Base R)
n1 <- ${row.n1}; n2 <- ${row.n2}; p1 <- ${p1}; p2 <- ${p2}; alpha <- ${row.alpha}
delta0 <- ${delta0}; r <- n2 / n1
score_eq <- function(pt1) (p1 - pt1)/(pt1*(1-pt1)) + r*(p2 - (pt1 - delta0))/((pt1 - delta0)*(1 - pt1 + delta0))
pt1 <- if (abs(delta0) < 1e-12) (n1*p1 + n2*p2)/(n1+n2) else uniroot(score_eq, c(max(1e-9, delta0+1e-9), min(1-1e-9, 1+delta0-1e-9)))$root
pt2 <- pt1 - delta0
se_null <- sqrt(pt1*(1-pt1)/n1 + pt2*(1-pt2)/n2)
se_alt  <- sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
z_crit  <- qnorm(1 - alpha / ${hyp === 'inequality' && row.params.alternative !== 'one_sided' ? '2' : '1'})
power   <- pnorm((abs(p1 - p2 - delta0) - z_crit * se_null) / se_alt)
cat(sprintf("n1=%d, n2=%d, Total N=%d, Power=%.5f\\n", n1, n2, n1+n2, power))`;
    },
    generatePythonCode: (row: ComputedRow) => {
      const p1 = Number(row.params.p1 ?? 0.7);
      const p2 = Number(row.params.p2 ?? 0.5);
      const hyp = String(row.params.hypothesis ?? 'inequality');
      const margin = hyp === 'inequality' ? 0 : Math.abs(Number(row.params.margin ?? 0.1));
      const delta0 = hyp === 'non_inferiority' ? -margin : hyp === 'superiority_margin' ? margin : 0;
      return `import math\nfrom scipy import stats, optimize
n1, n2, p1, p2, alpha = ${row.n1}, ${row.n2}, ${p1}, ${p2}, ${row.alpha}
delta0, r = ${delta0}, n2 / n1
if abs(delta0) < 1e-12:
    pt1 = (n1 * p1 + n2 * p2) / (n1 + n2)
else:
    pt1 = optimize.brentq(lambda x: (p1-x)/(x*(1-x)) + r*(p2-(x-delta0))/((x-delta0)*(1-x+delta0)), max(1e-9, delta0+1e-9), min(1-1e-9, 1+delta0-1e-9))
pt2 = pt1 - delta0
se_null = math.sqrt(pt1*(1-pt1)/n1 + pt2*(1-pt2)/n2)
se_alt  = math.sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
z_crit  = stats.norm.ppf(1 - alpha / ${hyp === 'inequality' && row.params.alternative !== 'one_sided' ? '2' : '1'})
power   = stats.norm.cdf((abs(p1 - p2 - delta0) - z_crit * se_null) / se_alt)
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Power={power:.5f}")`;
    },
    references: [
      {
        authors: 'Farrington, C. P., & Manning, G.',
        year: 1990,
        title: 'Test statistics and sample size formulae for comparative binomial trials with null hypothesis of non-zero risk difference or non-unity relative risk',
        journal: 'Statistics in Medicine, 9(12), 1447-1454',
      },
      {
        authors: 'Fleiss, J. L., Levin, B., & Paik, M. C.',
        year: 2003,
        title: 'Statistical Methods for Rates and Proportions (3rd ed.)',
        journal: 'John Wiley & Sons',
      },
    ],
  },

  {
    id: 'one-proportion',
    categoryId: 'proportions-one',
    crossCategories: ['non-inferiority', 'equivalence'],
    nameEn: 'Tests for One Proportion (Exact Binomial Enumeration & Z-Tests)',
    nameZh: '单组率/单样本比例检验（精确二项分布枚举法 & 正态 Z 检验）',
    summaryEn:
      'Exact binomial tail enumeration and asymptotic Z-tests (using S(p0) or S(p̂) with optional continuity correction) for single-arm Phase II trials and target performance benchmarks.',
    summaryZh:
      '适用于单臂 II 期临床试验（客观缓解率 ORR 对照历史阈值 p0）或医疗器械目标性能值（OPC/PG）验证，支持精确二项分布法与渐近 Z 检验。',
    formulaLatex:
      '\\text{Power}_{\\text{exact}} = P(X \\ge k_{\\alpha} \\mid n, p_1) + P(X \\le c_{\\alpha} \\mid n, p_1)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'p1',
    effectSearchBounds: (p) => [Math.min(0.99, Number(p.p0 ?? 0.5) + 0.002), 0.999],
    minN1: 5,
    parameters: [
      {
        key: 'testMethod',
        labelEn: 'Calculation Method',
        labelZh: '计算方法',
        hintEn: 'Exact Binomial Enumeration or Normal Z Approximation using Null SD S(p0)',
        hintZh: '单臂临床/器械审评首选精确二项分布法；亦可对比基于 S(p0) 的正态近似法',
        type: 'select',
        defaultValue: 'exact_binomial',
        options: [
          { value: 'exact_binomial', labelEn: 'Exact Binomial Enumeration', labelZh: '精确二项分布法 (Exact Binomial)' },
          { value: 'z_p0', labelEn: 'Z-Test using Null SD S(p0)', labelZh: '正态近似 Z 检验 — 原假设标准差 S(p0)' },
          { value: 'z_p1', labelEn: 'Z-Test using Alt SD S(p̂)', labelZh: '正态近似 Z 检验 — 样本标准差 S(p̂)' },
        ],
      },
      {
        key: 'alternative',
        labelEn: 'Sidedness',
        labelZh: '单/双侧',
        hintEn: 'One-sided (typical for single-arm OPC) or two-sided',
        hintZh: '单侧（单臂与历史对照最常用）或双侧',
        type: 'select',
        defaultValue: 'two_sided',
        options: [
          { value: 'two_sided', labelEn: 'Two-Sided (H1: p ≠ p0)', labelZh: '双侧检验' },
          { value: 'one_sided', labelEn: 'One-Sided (H1: p > p0)', labelZh: '单侧检验 (p > p0)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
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
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.05 two-sided or 0.025 one-sided',
        hintZh: '检验水准 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '单组样本量 (N)',
        hintEn: 'Total subjects',
        hintZh: '单组例数',
        type: 'number',
        defaultValue: 259,
        min: 5,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'p0',
        labelEn: 'Null / Historical Reference Proportion (p0)',
        labelZh: '原假设/历史对照基准率 (p0)',
        hintEn: 'Null proportion p0',
        hintZh: '历史对照或无效阈值 p0',
        type: 'number',
        defaultValue: 0.5,
        min: 0.001,
        max: 0.999,
        step: 0.05,
      },
      {
        key: 'p1',
        labelEn: 'Alternative / Target Proportion (p1)',
        labelZh: '备择假设预期有效率 (p1)',
        hintEn: 'Expected proportion; supports grid "0.55, 0.60, 0.65"',
        hintZh: '预期达到的目标率，支持多值输入如 "0.55, 0.60, 0.65"',
        type: 'number',
        defaultValue: 0.6,
        min: 0.001,
        max: 0.999,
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
    evaluatePower: (n, params) => {
      const p0 = Math.min(0.999, Math.max(0.001, Number(params.p0 ?? 0.5)));
      const p1 = Math.min(0.999, Math.max(0.001, Number(params.p1 ?? 0.6)));
      const alpha = Number(params.alpha ?? 0.05);
      const twoSided = String(params.alternative ?? 'two_sided') === 'two_sided';
      const method = String(params.testMethod ?? 'exact_binomial');

      let power = 0;
      if (method === 'exact_binomial') {
        const tailAlpha = twoSided ? alpha / 2 : alpha;
        // Upper rejection cutoff k_up: smallest k in [0..n+1] with P(X >= k | p0) <= tailAlpha
        let lo = 0;
        let hi = n + 1;
        while (lo < hi) {
          const mid = Math.floor(0.5 * (lo + hi));
          if (binomialUpperTail(mid, n, p0) <= tailAlpha) hi = mid;
          else lo = mid + 1;
        }
        const kUp = lo;
        const upperPwr = p1 >= p0 || twoSided ? binomialUpperTail(kUp, n, p1) : 0;

        let lowerPwr = 0;
        if (twoSided || p1 < p0) {
          // Largest kLo in [-1..n] with P(X <= kLo | p0) <= tailAlpha
          let l2 = -1;
          let h2 = n;
          while (l2 < h2) {
            const mid = Math.ceil(0.5 * (l2 + h2));
            if (mid < 0 || binomialCdf(mid, n, p0) <= tailAlpha) l2 = mid;
            else h2 = mid - 1;
          }
          if (l2 >= 0) lowerPwr = binomialCdf(l2, n, p1);
        }
        power = twoSided ? upperPwr + lowerPwr : p1 >= p0 ? upperPwr : lowerPwr;
      } else {
        const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
        const sd0 =
          method === 'z_p1'
            ? Math.sqrt((p1 * (1 - p1)) / n)
            : Math.sqrt((p0 * (1 - p0)) / n);
        const sd1 = Math.sqrt((p1 * (1 - p1)) / n);
        const diff = Math.abs(p1 - p0);
        power = normalCdf((diff - zCrit * sd0) / sd1);
        if (twoSided) {
          power += normalCdf((-diff - zCrit * sd0) / sd1);
        }
      }

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: Number((p1 - p0).toFixed(4)),
        effectLabelEn: 'p1 - p0',
        effectLabelZh: '率差 (p1 - p0)',
        extraMetrics: { p0, p1 },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【单组目标值法样本量说明】针对原假设基准率 p0 = ${row.params.p0}、预期目标率 p1 = ${row.params.p1}，采用${row.params.testMethod === 'exact_binomial' ? '精确二项分布检验' : '单样本比例正态近似 Z 检验'}（${row.params.alternative === 'one_sided' ? '单侧' : '双侧'} α = ${row.alpha}），需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后需入组 ${row.dropoutAdjustedN} 例。` : ''}`
        : `A single-arm sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to test H0: p = ${row.params.p0} versus p1 = ${row.params.p1} using ${row.params.testMethod === 'exact_binomial' ? 'exact binomial enumeration' : 'a one-proportion Z-test'} (${row.params.alternative}, α = ${row.alpha}).`,
    generateRCode: (row) => `# One-Proportion Exact Binomial / Z-Test Verification
n <- ${row.totalN}; p0 <- ${row.params.p0}; p1 <- ${row.params.p1}; alpha <- ${row.alpha}
tail_a <- alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'}
# Exact binomial upper critical count:
k_up <- qbinom(1 - tail_a, size = n, prob = p0) + 1
if (1 - pbinom(k_up - 2, n, p0) <= tail_a) k_up <- k_up - 1
exact_power <- 1 - pbinom(k_up - 1, size = n, prob = p1)
cat(sprintf("N=%d, Critical Count k>=%d, Exact Power=%.5f\\n", n, k_up, exact_power))`,
    generatePythonCode: (row) => `from scipy import stats
n, p0, p1, alpha = ${row.totalN}, ${row.params.p0}, ${row.params.p1}, ${row.alpha}
tail_a = alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'}
k_up = int(stats.binom.ppf(1 - tail_a, n, p0)) + 1
if stats.binom.sf(k_up - 2, n, p0) <= tail_a:
    k_up -= 1
exact_power = stats.binom.sf(k_up - 1, n, p1)
print(f"N={n}, Critical Count k>={k_up}, Exact Power={exact_power:.5f}")`,
    references: [
      {
        authors: 'Fleiss, J. L., Levin, B., & Paik, M. C.',
        year: 2003,
        title: 'Statistical Methods for Rates and Proportions (3rd ed.), Chapter 2',
        journal: 'Wiley',
      },
    ],
  },

  {
    id: 'paired-proportions-mcnemar',
    categoryId: 'proportions-paired',
    nameEn: "Paired Proportions — McNemar's Test (Discordant Proportions p10 vs p01)",
    nameZh: '配对样本比例检验 — McNemar 检验（不一致对比例法 Connor 1987）',
    summaryEn:
      'Power and sample size for matched-pair binary outcomes (pre-post or paired diagnostic comparison) using Connor (1987) / Machin unconditional McNemar formulation.',
    summaryZh:
      '适用于配对病例对照或同一受试者两种诊断/治疗二分类结果对比（McNemar 检验），采用 Connor (1987) 非条件精确方差公式估算所需配对总数。',
    formulaLatex:
      'Z = \\frac{\\sqrt{N}(p_{10} - p_{01})}{\\sqrt{p_{10} + p_{01}}}, \\quad \\sigma_1 = \\sqrt{p_{10} + p_{01} - (p_{10} - p_{01})^2}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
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
          { value: 'two_sided', labelEn: 'Two-Sided', labelZh: '双侧检验' },
          { value: 'one_sided', labelEn: 'One-Sided', labelZh: '单侧检验' },
        ],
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
        labelEn: 'Number of Pairs (N)',
        labelZh: '配对总数 (N)',
        hintEn: 'Total matched pairs',
        hintZh: '配对总数 N',
        type: 'number',
        defaultValue: 100,
        min: 5,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'p10',
        labelEn: 'Discordant Proportion p10 (Method 1 +, Method 2 -)',
        labelZh: '不一致对比例 p10（方法1阳性且方法2阴性）',
        hintEn: 'Proportion of pairs with (1, 0), p10 + p01 ≤ 1',
        hintZh: '(1, 0) 不一致对占总对数的比例',
        type: 'number',
        defaultValue: 0.25,
        min: 0.001,
        max: 0.98,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'p01',
        labelEn: 'Discordant Proportion p01 (Method 1 -, Method 2 +)',
        labelZh: '不一致对比例 p01（方法1阴性且方法2阳性）',
        hintEn: 'Proportion of pairs with (0, 1)',
        hintZh: '(0, 1) 不一致对占总对数的比例',
        type: 'number',
        defaultValue: 0.1,
        min: 0.001,
        max: 0.98,
        step: 0.02,
        allowGrid: true,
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
    evaluatePower: (nPairs, params) => {
      const p10 = Math.max(1e-4, Number(params.p10 ?? 0.25));
      const p01 = Math.max(1e-4, Number(params.p01 ?? 0.1));
      const alpha = Number(params.alpha ?? 0.05);
      const twoSided = String(params.alternative ?? 'two_sided') === 'two_sided';
      const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
      const psi = p10 + p01;
      const diff = Math.abs(p10 - p01);
      const sdAlt = Math.sqrt(Math.max(1e-12, psi - diff * diff));
      const sdNull = Math.sqrt(psi);
      const power = normalCdf((Math.sqrt(nPairs) * diff - zCrit * sdNull) / sdAlt);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: nPairs,
        totalN: nPairs,
        effectSize: Number((p10 - p01).toFixed(4)),
        effectLabelEn: 'p10 - p01',
        effectLabelZh: '配对率差 (p10 - p01)',
        extraMetrics: {
          discordantTotal: Number(psi.toFixed(4)),
          pairedOddsRatio: Number((p10 / p01).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【配对比例 McNemar 检验样本量说明】依据 Connor (1987) 公式，假定两类不一致对比例分别为 p10 = ${row.params.p10}、p01 = ${row.params.p01}（总不一致率 ${row.extraMetrics?.discordantTotal}，配对 OR = ${row.extraMetrics?.pairedOddsRatio}），在 α = ${row.alpha} 下共需 N = ${row.totalN} 对受试者即可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。`
        : `Using Connor's (1987) unconditional McNemar test formula with discordant proportions p10 = ${row.params.p10} and p01 = ${row.params.p01} at α = ${row.alpha}, N = ${row.totalN} matched pairs achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Connor (1987) McNemar Paired Proportions Power Verification
N <- ${row.totalN}; p10 <- ${row.params.p10}; p01 <- ${row.params.p01}; alpha <- ${row.alpha}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
diff <- abs(p10 - p01); psi <- p10 + p01
power <- pnorm((sqrt(N) * diff - z_crit * sqrt(psi)) / sqrt(psi - diff^2))
cat(sprintf("Pairs N=%d, Power=%.5f\\n", N, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, p10, p01, alpha = ${row.totalN}, ${row.params.p10}, ${row.params.p01}, ${row.alpha}
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === 'one_sided' ? '1' : '2'})
diff, psi = abs(p10 - p01), p10 + p01
power = stats.norm.cdf((math.sqrt(N) * diff - z_crit * math.sqrt(psi)) / math.sqrt(psi - diff**2))
print(f"Pairs N={N}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Connor, R. J.',
        year: 1987,
        title: 'Sample size for testing differences in proportions for the paired-sample design',
        journal: 'Biometrics, 43(1), 207-211',
      },
    ],
  },

  {
    id: 'chi-square-proportions',
    categoryId: 'proportions-many',
    nameEn: 'Chi-Square Contingency Table & Goodness-of-Fit Tests (R × C Non-Central χ²)',
    nameZh: '多组比例列联表与拟合优度卡方检验（精确非中心 χ² 分布）',
    summaryEn:
      'Exact non-central chi-square power and sample size for R × C contingency tables and multinomial goodness-of-fit tests via Cohen’s w.',
    summaryZh:
      '基于精确非中心 χ² 分布，计算 R × C 多维列联表独立性检验或分类拟合优度检验所需的总样本量 N。',
    formulaLatex: '\\chi^2 \\sim \\chi^2_{\\text{df}}(\\lambda), \\quad \\lambda = N w^2',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'cohenW',
    effectSearchBounds: () => [0.01, 2.0],
    minN1: 5,
    parameters: [
      {
        key: 'df',
        labelEn: 'Degrees of Freedom (df = (R-1)(C-1) or k-1)',
        labelZh: '自由度 df = (R-1)(C-1) 或 k-1',
        hintEn: 'e.g. df = 2 for 3×2 table',
        hintZh: '如 3×2 表自由度 df = 2',
        type: 'number',
        defaultValue: 2,
        min: 1,
        max: 100,
        step: 1,
        allowGrid: true,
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
        hintEn: 'Total subjects across all cells',
        hintZh: '所有格子合计总例数 N',
        type: 'number',
        defaultValue: 108,
        min: 5,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'cohenW',
        labelEn: "Effect Size (Cohen's w)",
        labelZh: "效应量 (Cohen's w)",
        hintEn: '0.10 = small, 0.30 = medium, 0.50 = large',
        hintZh: 'Cohen 基准：0.10 小，0.30 中，0.50 大；支持序列输入',
        type: 'number',
        defaultValue: 0.3,
        min: 0.01,
        max: 3,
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
    evaluatePower: (totalN, params) => {
      const df = Math.max(1, Math.round(Number(params.df ?? 2)));
      const w = Math.max(1e-6, Number(params.cohenW ?? 0.3));
      const alpha = Number(params.alpha ?? 0.05);
      const lambda = totalN * w * w;
      const crit = chiSquareQuantile(1 - alpha, df);
      const power = 1 - nonCentralChiSquareCdf(crit, df, lambda);

      return {
        power,
        n1: totalN,
        totalN,
        effectSize: w,
        effectLabelEn: "Cohen's w",
        effectLabelZh: "效应量 Cohen's w",
        extraMetrics: { df, noncentralityLambda: Number(lambda.toFixed(3)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多组卡方检验样本量说明】采用自由度 df = ${row.params.df} 的精确非中心 χ² 检验（α = ${row.alpha}），当效应量 Cohen's w = ${row.effectSize} 时，总有效样本量 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。`
        : `A total sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power using a chi-square test with df = ${row.params.df} at α = ${row.alpha} to detect Cohen's w = ${row.effectSize}.`,
    generateRCode: (row) => `# Chi-Square Power Verification (Matches pwr::pwr.chisq.test)
N <- ${row.totalN}; df <- ${row.params.df}; w <- ${row.effectSize}; alpha <- ${row.alpha}
crit <- qchisq(1 - alpha, df)
power <- 1 - pchisq(crit, df, ncp = N * w^2)
cat(sprintf("Total N=%d, df=%d, Power=%.5f\\n", N, df, power))`,
    generatePythonCode: (row) => `from scipy import stats
N, df, w, alpha = ${row.totalN}, ${row.params.df}, ${row.effectSize}, ${row.alpha}
crit = stats.chi2.ppf(1 - alpha, df)
power = 1.0 - stats.ncx2.cdf(crit, df, N * (w ** 2))
print(f"Total N={N}, df={df}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Cohen, J.',
        year: 1988,
        title: 'Statistical Power Analysis for the Behavioral Sciences (2nd ed.), Chapter 7',
        journal: 'Lawrence Erlbaum Associates',
      },
    ],
  },
];
