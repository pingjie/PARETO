import {
  exactTostPower,
  gaussLegendreIntegrate,
  nonCentralTCdf,
  normalCdf,
  normalPdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import { computeGroupSequentialDesign, type SpendingType } from '../modifiers/orthogonalModifiers';
import type { ProcedureDefinition } from '../types';

/** Higher-order crossover design specifications matching CRAN PowerTOST::known.designs() */
const HIGHER_CROSSOVER_SPECS: Record<
  string,
  { sequences: number; periods: number; bk: number; dfFn: (N: number) => number; labelEn: string; labelZh: string }
> = {
  '2x2x4': {
    sequences: 2,
    periods: 4,
    bk: 1.0,
    dfFn: (N) => 3 * N - 4,
    labelEn: '2×2×4 Full Replicate (TRTR | RTRT, 2 seq, 4 periods)',
    labelZh: '2×2×4 四周期完全重复交叉 (TRTR | RTRT，高变异药物推荐)',
  },
  '2x2x3': {
    sequences: 2,
    periods: 3,
    bk: 1.5,
    dfFn: (N) => 2 * N - 3,
    labelEn: '2×2×3 Partial Replicate (TRT | RTR, 2 seq, 3 periods)',
    labelZh: '2×2×3 三周期部分重复交叉 (TRT | RTR)',
  },
  '2x3x3': {
    sequences: 3,
    periods: 3,
    bk: 1.5,
    dfFn: (N) => 2 * N - 4,
    labelEn: '2×3×3 Partial Replicate (TRR | RTR | RRT, 3 seq, 3 periods)',
    labelZh: '2×3×3 三序列三周期半重复交叉 (FDA RSABE 常用 TRR|RTR|RRT)',
  },
  '3x6x3': {
    sequences: 6,
    periods: 3,
    bk: 2.0,
    dfFn: (N) => 2 * N - 4,
    labelEn: '3×6×3 Williams Design (3 treatments, 6 seq, 3 periods)',
    labelZh: '3×6×3 Williams 三制剂平衡交叉设计 (6 序列 3 周期)',
  },
  '3x3': {
    sequences: 3,
    periods: 3,
    bk: 2.0,
    dfFn: (N) => 2 * N - 4,
    labelEn: '3×3 Latin Square (3 treatments, 3 seq, 3 periods)',
    labelZh: '3×3 拉丁方三制剂交叉设计 (3 序列 3 周期)',
  },
  '4x4': {
    sequences: 4,
    periods: 4,
    bk: 2.0,
    dfFn: (N) => 3 * N - 6,
    labelEn: '4×4 Williams Design (4 treatments, 4 seq, 4 periods)',
    labelZh: '4×4 Williams 四制剂平衡交叉设计 (4 序列 4 周期)',
  },
};

export const WAVE2_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'higher-order-crossover',
    categoryId: 'means-crossover-higher',
    crossCategories: ['crossover-designs', 'equivalence'],
    nameEn: 'Higher-Order & Replicated Cross-Over Designs (Williams 3×6×3, 4×4, Full/Partial Replicate BE)',
    nameZh: '高阶与多周期重复交叉设计（2×2×4 完全重复 / 2×3×3 半重复高变异药物 / Williams 设计）',
    summaryEn:
      'Exact Owen-Phillips TOST bioequivalence and contrast t-test power for higher-order Williams designs (3×6×3, 4×4) and 3-/4-period replicated cross-over designs (2×2×3, 2×3×3, 2×2×4) matching CRAN PowerTOST.',
    summaryZh:
      '精准对标 CRAN PowerTOST 与 Senn (2002)：支持高变异药物（CV > 30%）常用的四周期完全重复交叉（2×2×4）、三序列半重复交叉（2×3×3）及多制剂 Williams 平衡拉丁方（3×6×3、4×4）等效与差异检验。',
    formulaLatex:
      '\\text{SE}_{\\ln(\\mu_T/\\mu_R)} = \\sigma_w \\sqrt{\\frac{b_k}{N_{\\text{total}}}}, \\quad b_{2\\times 2\\times 4} = 1.0,\\; b_{2\\times 2\\times 3} = 1.5,\\; b_{\\text{Williams}} = 2.0',
    supportedTargets: ['sample_size', 'power'],
    minN1: 2, // n1 = subjects per sequence
    parameters: [
      {
        key: 'designCode',
        labelEn: 'Cross-Over Design Architecture',
        labelZh: '高阶交叉设计构型',
        hintEn: 'Replicated designs reduce total N by 25%-50% compared with standard 2×2 cross-over',
        hintZh: '四周期完全重复交叉（bk=1.0）所需受试者总人数仅为常规 2×2 交叉（bk=2.0）的一半',
        type: 'select',
        defaultValue: '2x2x4',
        options: Object.entries(HIGHER_CROSSOVER_SPECS).map(([value, spec]) => ({
          value,
          labelEn: spec.labelEn,
          labelZh: spec.labelZh,
        })),
      },
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Mode',
        labelZh: '检验假设类型',
        hintEn: 'Log-Normal Bioequivalence TOST or Pairwise Inequality T-Test',
        hintZh: '对数正态生物等效性 TOST（80%–125% 或 RSABE 展宽界值）或常规两制剂对比差异检验',
        type: 'select',
        defaultValue: 'equivalence_be',
        options: [
          { value: 'equivalence_be', labelEn: 'Bioequivalence TOST (Log-Normal Ratio)', labelZh: '对数正态生物等效性 (TOST)' },
          { value: 'inequality_diff', labelEn: 'Pairwise Contrast Inequality (Two-Sided)', labelZh: '两制剂均值差双侧差异检验' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '支持序列网格，如 "0.80, 0.90"',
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
        hintEn: '0.05 one-sided for 90% BE CI; 0.05 two-sided for inequality',
        hintZh: '生物等效性 TOST 单侧常取 0.05（90% CI）；常规差异双侧常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Subjects per Sequence (n_seq)',
        labelZh: '每序列受试者例数 (n_seq)',
        hintEn: 'Total N = sequences × n_seq',
        hintZh: '总受试者例数 N = 序列数 × n_seq',
        type: 'number',
        defaultValue: 8,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'cvWithin',
        labelEn: 'Intra-Subject CV (e.g. 0.35 = 35% High Variability)',
        labelZh: '个体内变异系数 CVw（如高变异药物 0.35 代表 35%）',
        hintEn: 'Supports grid like "0.25, 0.35, 0.45"',
        hintZh: '支持多值对比，如 "0.25, 0.35, 0.45"',
        type: 'number',
        defaultValue: 0.35,
        min: 0.02,
        max: 1.5,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'equivalence_be',
      },
      {
        key: 'gmr',
        labelEn: 'True Geometric Mean Ratio (GMR = μT / μR)',
        labelZh: '预期几何均值比 (GMR)',
        hintEn: 'Typically 0.90 to 0.95 for HVD',
        hintZh: '高变异药物常取 0.90 或 0.95',
        type: 'number',
        defaultValue: 0.95,
        min: 0.7,
        max: 1.35,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'equivalence_be',
      },
      {
        key: 'lowerBeLimit',
        labelEn: 'Lower BE Ratio Limit (θL; 0.80 standard, 0.7462 EMA widened at CV=35%)',
        labelZh: '等效下限 θL（常规 0.80；EMA 高变异展宽可按 exp(-0.76·sw) 设）',
        hintEn: '0.80 standard; EMA ABEL allows widening down to 0.6984 when CVw > 30%',
        hintZh: '标准限 0.80；EMA 高变异展宽下限最低可至 0.6984',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.98,
        step: 0.02,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'equivalence_be',
      },
      {
        key: 'upperBeLimit',
        labelEn: 'Upper BE Ratio Limit (θU = 1 / θL)',
        labelZh: '等效上限 θU',
        hintEn: '1.25 standard; EMA max widened 1.4319',
        hintZh: '标准限 1.25；EMA 展宽上限最高 1.4319',
        type: 'number',
        defaultValue: 1.25,
        min: 1.02,
        max: 2.0,
        step: 0.02,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'equivalence_be',
      },
      {
        key: 'meanDiff',
        labelEn: 'Pairwise Contrast Difference (μ1 - μ2)',
        labelZh: '两制剂均值对比差 (μ1 - μ2)',
        hintEn: 'Additive mean difference',
        hintZh: '两处理组间预期均值差',
        type: 'number',
        defaultValue: 3,
        step: 0.5,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'inequality_diff',
      },
      {
        key: 'sdWithin',
        labelEn: 'Within-Subject Residual SD (σw)',
        labelZh: '个体内残差标准差 (σw)',
        hintEn: 'Intra-subject residual SD',
        hintZh: '个体内标准差 σw',
        type: 'number',
        defaultValue: 5,
        min: 0.01,
        step: 0.5,
        visibleWhen: (v) => String(v.hypothesis ?? 'equivalence_be') === 'inequality_diff',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '多周期交叉试验常设 0.15 ~ 0.20',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (nSeq, params) => {
      const code = String(params.designCode ?? '2x2x4');
      const spec = HIGHER_CROSSOVER_SPECS[code] ?? HIGHER_CROSSOVER_SPECS['2x2x4'];
      const totalN = spec.sequences * nSeq;
      const df = Math.max(2, spec.dfFn(totalN));
      const alpha = Number(params.alpha ?? 0.05);

      if (String(params.hypothesis ?? 'equivalence_be') === 'equivalence_be') {
        const cv = Math.max(0.01, Number(params.cvWithin ?? 0.35));
        const gmr = Math.max(0.1, Number(params.gmr ?? 0.95));
        const thL = Number(params.lowerBeLimit ?? 0.8);
        const thU = Number(params.upperBeLimit ?? 1.25);
        const sw = Math.sqrt(Math.log(1 + cv * cv));
        const se = sw * Math.sqrt(spec.bk / totalN);
        const dl = (Math.log(gmr) - Math.log(thL)) / se;
        const du = (Math.log(thU) - Math.log(gmr)) / se;
        const power = exactTostPower(dl, du, df, alpha);
        return {
          power,
          n1: nSeq,
          totalN,
          effectSize: gmr,
          effectLabelEn: 'GMR (μT/μR)',
          effectLabelZh: '几何均值比 GMR',
          extraMetrics: {
            design: code,
            sequences: spec.sequences,
            periods: spec.periods,
            designConstBk: spec.bk,
            df,
          },
        };
      }

      const diff = Math.abs(Number(params.meanDiff ?? 3));
      const sdw = Math.max(1e-6, Number(params.sdWithin ?? 5));
      const se = sdw * Math.sqrt(spec.bk / totalN);
      const tCrit = studentTQuantile(1 - alpha / 2, df);
      const ncp = diff / se;
      const power = 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp);
      return {
        power,
        n1: nSeq,
        totalN,
        effectSize: diff,
        effectLabelEn: 'Contrast |μ1 - μ2|',
        effectLabelZh: '对比均值差',
        extraMetrics: { design: code, sequences: spec.sequences, df },
      };
    },
    generateReport: (row, lang) => {
      const code = String(row.params.designCode ?? '2x2x4');
      const spec = HIGHER_CROSSOVER_SPECS[code] ?? HIGHER_CROSSOVER_SPECS['2x2x4'];
      return lang === 'zh'
        ? `【高阶/重复交叉设计样本量说明】采用 ${spec.labelZh}（设计常数 bk = ${spec.bk}，自由度 df = ${row.extraMetrics?.df}）。每序列纳入有效受试者 ${row.n1} 例（${spec.sequences} 个序列合计有效受试者 N = ${row.totalN} 例，累计 ${row.totalN * spec.periods} 周期观测），在 α = ${row.alpha} 下可达到 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后建议入组至少 ${row.dropoutAdjustedN} 例。` : ''}（参考文献：Senn, 2002; Chow & Liu, 2009.）`
        : `Using a ${spec.labelEn} cross-over design (design constant bk = ${spec.bk}, df = ${row.extraMetrics?.df}) with ${row.n1} subjects per sequence (total evaluable N = ${row.totalN}) at α = ${row.alpha} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => `# Higher-Order / Replicated Cross-Over Verification (Matches CRAN PowerTOST::sampleN.TOST(design="${row.params.designCode}"))
N <- ${row.totalN}; df <- ${row.extraMetrics?.df}; bk <- ${HIGHER_CROSSOVER_SPECS[String(row.params.designCode)]?.bk ?? 1}; alpha <- ${row.alpha}
cv <- ${row.params.cvWithin ?? 0.35}; gmr <- ${row.params.gmr ?? 0.95}
sw <- sqrt(log(1 + cv^2)); se <- sw * sqrt(bk / N); tcrit <- qt(1 - alpha, df)
dl <- (log(gmr) - log(${row.params.lowerBeLimit ?? 0.8})) / se; du <- (log(${row.params.upperBeLimit ?? 1.25}) - log(gmr)) / se
fn <- function(u) pmax(0, pnorm(du - tcrit*u) - pnorm(-dl + tcrit*u)) * 2*(df/2)^(df/2)/gamma(df/2)*u^(df-1)*exp(-df*u^2/2)
power <- integrate(fn, 0, (dl + du)/(2*tcrit))$value
cat(sprintf("Design=%s, Total N=%d (%d/seq), Power=%.5f\\n", "${row.params.designCode}", N, ${row.n1}, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
N, df, bk, alpha = ${row.totalN}, ${row.extraMetrics?.df}, ${HIGHER_CROSSOVER_SPECS[String(row.params.designCode)]?.bk ?? 1}, ${row.alpha}
cv, gmr = ${row.params.cvWithin ?? 0.35}, ${row.params.gmr ?? 0.95}
sw = math.sqrt(math.log(1 + cv**2)); se = sw * math.sqrt(bk / N); tcrit = stats.t.ppf(1 - alpha, df)
dl, du = (math.log(gmr) - math.log(${row.params.lowerBeLimit ?? 0.8})) / se, (math.log(${row.params.upperBeLimit ?? 1.25}) - math.log(gmr)) / se
fn = lambda u: max(0.0, stats.norm.cdf(du - tcrit*u) - stats.norm.cdf(-dl + tcrit*u)) * math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)
power, _ = integrate.quad(fn, 1e-8, max(1e-7, (dl + du)/(2*tcrit)))
print(f"Design=${row.params.designCode}, Total N={N}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Senn, S.',
        year: 2002,
        title: 'Cross-over Trials in Clinical Research (2nd ed.)',
        journal: 'John Wiley & Sons',
      },
      {
        authors: 'Chow, S.-C., & Liu, J.-P.',
        year: 2009,
        title: 'Design and Analysis of Bioavailability and Bioequivalence Studies (3rd ed.)',
        journal: 'Chapman & Hall/CRC',
      },
    ],
  },

  {
    id: 'crossover-binary-proportions',
    categoryId: 'proportions-crossover',
    crossCategories: ['crossover-designs'],
    nameEn: '2×2 Cross-Over Binary Proportions (Mainland-Gart / Lui & Cumberland Period-Adjusted Test)',
    nameZh: '2×2 交叉设计二分类终点检验（Mainland-Gart / Lui-Cumberland 周期效应校正法）',
    summaryEn:
      'Power and sample size for 2×2 cross-over binary outcomes adjusting for period effects via discordant sequence preferences (Lui & Cumberland 2001; Senn 2002), across Inequality and Non-Inferiority.',
    summaryZh:
      '针对 2×2 交叉临床试验二分类疗效终点，利用两给药序列的不一致响应率消除周期效应偏倚（Mainland-Gart / Lui & Cumberland 2001），支持差异性与非劣效检验。',
    formulaLatex:
      '\\operatorname{Var}(\\hat{\\Delta}_{\\text{CO}}) = \\frac{\\psi - \\Delta^2}{N_{\\text{total}}}, \\quad \\psi = p_T(1 - p_T) + p_R(1 - p_R) - 2\\rho_b\\sqrt{p_T(1-p_T)p_R(1-p_R)}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 4, // n1 = subjects per sequence
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设类型',
        hintEn: 'Inequality or Non-Inferiority',
        hintZh: '差异性或非劣效检验',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (Two-Sided)', labelZh: '双侧差异性检验' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority (One-Sided)', labelZh: '单侧非劣效检验' },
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
        hintEn: '0.05 two-sided or 0.025 one-sided NI',
        hintZh: '双侧差异 0.05；单侧非劣效 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Subjects per Sequence (n_seq, Total N = 2 × n_seq)',
        labelZh: '每序列例数 n_seq（总例数 N = 2 × n_seq）',
        hintEn: 'Subjects per sequence',
        hintZh: 'TR 与 RT 每序列人数',
        type: 'number',
        defaultValue: 45,
        min: 4,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'pTreatment',
        labelEn: 'Treatment Response Proportion (pT)',
        labelZh: '试验期预期响应率 (pT)',
        hintEn: '0.01 to 0.99',
        hintZh: '受试治疗期阳性响应比例',
        type: 'number',
        defaultValue: 0.7,
        min: 0.01,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'pReference',
        labelEn: 'Reference Response Proportion (pR)',
        labelZh: '对照期预期响应率 (pR)',
        hintEn: '0.01 to 0.99',
        hintZh: '对照治疗期阳性响应比例',
        type: 'number',
        defaultValue: 0.5,
        min: 0.01,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'withinCorr',
        labelEn: 'Within-Subject Binary Correlation (ρb)',
        labelZh: '个体内二分类跨周期相关系数 (ρb)',
        hintEn: 'Positive correlation reduces discordant pairs and shrinks required N!',
        hintZh: '个体内正相关（常取 0.2 ~ 0.5）可显著减少所需样本量',
        type: 'number',
        defaultValue: 0.3,
        min: -0.5,
        max: 0.9,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'niMargin',
        labelEn: 'Non-Inferiority Margin (|Δ|)',
        labelZh: '非劣效界值 (|Δ|)',
        hintEn: 'e.g. 0.10 for -10% margin',
        hintZh: '非劣效界值绝对值',
        type: 'number',
        defaultValue: 0.1,
        min: 0.01,
        max: 0.5,
        step: 0.02,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') === 'non_inferiority',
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
    evaluatePower: (nSeq, params) => {
      const totalN = 2 * nSeq;
      const pT = Math.min(0.995, Math.max(0.005, Number(params.pTreatment ?? 0.7)));
      const pR = Math.min(0.995, Math.max(0.005, Number(params.pReference ?? 0.5)));
      const rho = Math.min(0.95, Math.max(-0.5, Number(params.withinCorr ?? 0.3)));
      const alpha = Number(params.alpha ?? 0.05);
      const isNI = String(params.hypothesis ?? 'inequality') === 'non_inferiority';
      const margin = isNI ? -Math.abs(Number(params.niMargin ?? 0.1)) : 0;

      const vT = pT * (1 - pT);
      const vR = pR * (1 - pR);
      const cov = rho * Math.sqrt(vT * vR);
      // Period-adjusted variance of (p_hat_T - p_hat_R) in balanced 2x2 crossover: (vT + vR - 2*cov) / totalN
      const varDiff = Math.max(1e-8, (vT + vR - 2 * cov) / totalN);
      const se = Math.sqrt(varDiff);
      const gap = isNI ? pT - pR - margin : Math.abs(pT - pR);
      const zCrit = normalQuantile(isNI ? 1 - alpha : 1 - alpha / 2);
      const power = normalCdf(gap / se - zCrit);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: nSeq,
        n2: nSeq,
        totalN,
        effectSize: Number((pT - pR).toFixed(4)),
        effectLabelEn: 'pT - pR',
        effectLabelZh: '交叉率差 (pT - pR)',
        extraMetrics: { discordantProb: Number((vT + vR - 2 * cov + (pT - pR) ** 2).toFixed(4)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【2×2 交叉设计二分类终点样本量说明】依据 Lui & Cumberland (2001) 周期校正交叉比例公式，假定受试与对照期响应率分别为 pT = ${row.params.pTreatment}、pR = ${row.params.pReference}，个体内跨期相关系数 ρb = ${row.params.withinCorr}。在 α = ${row.alpha} 下每序列需 n = ${row.n1} 例（两序列总有效 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `In a 2×2 cross-over binary trial (Lui & Cumberland, 2001) with pT = ${row.params.pTreatment}, pR = ${row.params.pReference}, and within-subject correlation ρb = ${row.params.withinCorr} at α = ${row.alpha}, ${row.n1} subjects per sequence (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# 2x2 Cross-Over Binary Proportions (Lui & Cumberland 2001)
N <- ${row.totalN}; pT <- ${row.params.pTreatment}; pR <- ${row.params.pReference}; rho <- ${row.params.withinCorr}; alpha <- ${row.alpha}
margin <- ${row.params.hypothesis === 'non_inferiority' ? -Math.abs(Number(row.params.niMargin ?? 0.1)) : 0}
se <- sqrt((pT*(1-pT) + pR*(1-pR) - 2*rho*sqrt(pT*(1-pT)*pR*(1-pR))) / N)
zcrit <- qnorm(1 - alpha / ${row.params.hypothesis === 'non_inferiority' ? '1' : '2'})
power <- pnorm(abs(pT - pR - margin)/se - zcrit)
cat(sprintf("Total N=%d (%d/seq), Power=%.5f\\n", N, N/2, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, pT, pR, rho, alpha = ${row.totalN}, ${row.params.pTreatment}, ${row.params.pReference}, ${row.params.withinCorr}, ${row.alpha}
margin = ${row.params.hypothesis === 'non_inferiority' ? -Math.abs(Number(row.params.niMargin ?? 0.1)) : 0}
se = math.sqrt((pT*(1-pT) + pR*(1-pR) - 2*rho*math.sqrt(pT*(1-pT)*pR*(1-pR))) / N)
zcrit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === 'non_inferiority' ? '1' : '2'})
power = stats.norm.cdf(abs(pT - pR - margin)/se - zcrit)
print(f"Total N={N} ({N//2}/seq), Power={power:.5f}")`,
    references: [
      {
        authors: 'Lui, K.-J., & Cumberland, W. G.',
        year: 2001,
        title: 'Sample size determination for equivalence test using rate difference in a 2×2 crossover design',
        journal: 'Statistics in Medicine, 20(16), 2393-2406',
      },
    ],
  },

  {
    id: 'mams-platform-design',
    categoryId: 'mams',
    crossCategories: ['group-sequential', 'means-many-anova'],
    nameEn: 'Multi-Arm Multi-Stage (MAMS) Platform Trial (Royston-Parmar / Magirr-Jaki-Whitehead)',
    nameZh: '多臂多阶段平台临床试验（MAMS — 共享对照组 Dunnett-序贯检验）',
    summaryEn:
      'Power and sample size for G experimental treatment arms compared against a shared control arm across J sequential interim/final looks with correlated Dunnett FWER control (Magirr, Jaki & Whitehead 2012).',
    summaryZh:
      '现代肿瘤/感染伞式与平台试验核心设计（Magirr, Jaki & Whitehead 2012）：G 个试验臂共享同一对照组，跨越 J 个序贯期中分析阶段，精确计入共享对照导致的检验相关系数 ρ = 1/(1+R) 与全族一类错误（FWER）控制。',
    formulaLatex:
      '\\operatorname{Corr}(Z_g, Z_h) = \\frac{1}{1 + R_0}, \\quad 1 - \\alpha_{\\text{FWER}} = \\int_{-\\infty}^{\\infty} \\Phi\\!\\left(\\frac{c - \\sqrt{\\rho}u}{\\sqrt{1-\\rho}}\\right)^G \\phi(u)\\,du',
    supportedTargets: ['sample_size', 'power'],
    minN1: 8, // n1 = max per experimental arm
    parameters: [
      {
        key: 'gArms',
        labelEn: 'Number of Active Experimental Arms (G)',
        labelZh: '活性试验臂数量 (G，不含共享对照组)',
        hintEn: 'e.g. G = 3 means 3 experimental arms + 1 shared control (4 arms total)',
        hintZh: '如 G = 3 表示 3 个试验组对比 1 个共享对照组（共 4 组）',
        type: 'number',
        defaultValue: 3,
        min: 2,
        max: 10,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'jStages',
        labelEn: 'Number of Sequential Stages / Looks (J)',
        labelZh: '序贯分析总阶段数 (J)',
        hintEn: 'J = 1 reduces to fixed Dunnett test; J = 2 or 3 for MAMS interim looks',
        hintZh: 'J = 1 为固定样本 Dunnett 多臂检验；J = 2 或 3 为多阶段 MAMS',
        type: 'number',
        defaultValue: 2,
        min: 1,
        max: 6,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'spending',
        labelEn: 'Stage Alpha-Spending Shape',
        labelZh: '阶段 α 消耗形状',
        hintEn: "O'Brien-Fleming or Pocock",
        hintZh: 'O’Brien-Fleming（期中保守）或 Pocock（等界值）',
        type: 'select',
        defaultValue: 'obrien_fleming',
        options: [
          { value: 'obrien_fleming', labelEn: "O'Brien-Fleming Shape", labelZh: "O'Brien-Fleming 消耗" },
          { value: 'pocock', labelEn: 'Pocock Uniform Shape', labelZh: 'Pocock 消耗' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Pairwise / Conjunctive Power (1 - β)',
        labelZh: '有效试验臂检出把握度 (1 - β)',
        hintEn: 'Probability that a truly effective arm crosses efficacy boundary',
        hintZh: '真实有效试验臂成功越过有效界值的把握度',
        type: 'number',
        defaultValue: 0.85,
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Family-Wise Error Rate (FWER α)',
        labelZh: '单侧全族一类错误率 (FWER α)',
        hintEn: 'Typically one-sided 0.025 in confirmatory MAMS trials',
        hintZh: '确证性平台试验通常要求单侧 FWER α = 0.025',
        type: 'number',
        defaultValue: 0.025,
        min: 0.0025,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'controlRatio',
        labelEn: 'Control-to-Experimental Allocation (R0 = n_ctrl / n_arm)',
        labelZh: '共享对照组与单试验臂例数比 (R0 = n0 / n_arm)',
        hintEn: '1.0 = 1:1:...:1; Dunnett optimal variance ratio is √G (e.g. 1.73 for G=3)',
        hintZh: '1.0 为等比例；Dunnett 方差最优分配比为 √G（如 G=3 时取 1.73）',
        type: 'number',
        defaultValue: 1.5,
        min: 0.5,
        max: 5,
        step: 0.25,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Max Subjects per Experimental Arm (n_arm)',
        labelZh: '每个试验臂最大样本量 (n_arm)',
        hintEn: 'Max subjects in each active arm',
        hintZh: '单试验臂最大例数',
        type: 'number',
        defaultValue: 80,
        min: 8,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'standardizedDelta',
        labelEn: "Standardized Effect Size (Cohen's d = Δ / σ)",
        labelZh: "标准化疗效效应量 (Cohen's d = Δ / σ)",
        hintEn: 'e.g. 0.45 or 0.50',
        hintZh: '如 0.45 或 0.50',
        type: 'number',
        defaultValue: 0.5,
        min: 0.05,
        max: 3,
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
    evaluatePower: (nArm, params) => {
      const G = Math.max(2, Math.round(Number(params.gArms ?? 3)));
      const J = Math.max(1, Math.round(Number(params.jStages ?? 2)));
      const r0 = Math.max(0.25, Number(params.controlRatio ?? 1.5));
      const nCtrl = Math.max(8, Math.ceil(nArm * r0));
      const totalN = G * nArm + nCtrl;
      const fwerAlpha = Number(params.alpha ?? 0.025);
      const d = Math.max(0.01, Number(params.standardizedDelta ?? 0.5));
      const spending = String(params.spending ?? 'obrien_fleming') as SpendingType;

      // Exact Dunnett correlation rho = nArm / (nArm + nCtrl) = 1 / (1 + r0)
      const rho = 1 / (1 + r0);
      // Solve exact one-sided Dunnett critical Zc such that 1 - E_U[ Phi((c - sqrt(rho)U)/sqrt(1-rho))^G ] = fwerAlpha
      const dunnettFwerAtC = (c: number): number => {
        const nonRej = gaussLegendreIntegrate(
          (u) => {
            const cond = normalCdf((c - Math.sqrt(rho) * u) / Math.sqrt(1 - rho));
            return Math.pow(cond, G) * normalPdf(u);
          },
          -7,
          7,
          4
        );
        return 1 - nonRej;
      };

      let lo = 1.0;
      let hi = 5.5;
      for (let iter = 0; iter < 50; iter++) {
        const mid = 0.5 * (lo + hi);
        if (dunnettFwerAtC(mid) > fwerAlpha) lo = mid;
        else hi = mid;
      }
      const cDunnett = 0.5 * (lo + hi);
      const effPairwiseAlpha = 1 - normalCdf(cDunnett);

      // Combine with J-stage group sequential inflation factor
      const gs = computeGroupSequentialDesign(
        J,
        effPairwiseAlpha,
        false,
        spending,
        Number(params.power ?? 0.85)
      );
      const effFixedNArm = nArm / gs.inflationFactor;
      const effFixedNCtrl = nCtrl / gs.inflationFactor;
      const se = Math.sqrt(1 / effFixedNArm + 1 / effFixedNCtrl);
      const power = 1 - normalCdf(cDunnett - d / se);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: nArm,
        n2: nCtrl,
        totalN,
        effectSize: d,
        effectLabelEn: "Cohen's d",
        effectLabelZh: '标准化效应 d',
        extraMetrics: {
          activeArmsG: G,
          stagesJ: J,
          controlMaxN: nCtrl,
          dunnettCriticalZ: Number(cDunnett.toFixed(4)),
          seqInflation: gs.inflationFactor,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【多臂多阶段平台试验（MAMS）样本量说明】研究包含 G = ${row.params.gArms} 个活性试验臂与 1 个共享对照组（对照分配比 R0 = ${row.params.controlRatio}），共规划 J = ${row.params.jStages} 个序贯分析阶段（${row.params.spending} 消耗）。经共享对照相关性 ρ = ${(1 / (1 + Number(row.params.controlRatio))).toFixed(3)} 的精确 Dunnett 多维正态积分校正（单侧 FWER α = ${row.alpha}，等效单臂临界值 Z = ${row.extraMetrics?.dunnettCriticalZ}，序贯膨胀系数 ${row.extraMetrics?.seqInflation}），当效应量 d = ${row.effectSize} 时，每个试验臂最大需 n = ${row.n1} 例、共享对照组需 n0 = ${row.n2} 例（平台最大总样本量 N_max = ${row.totalN} 例），检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%（参考文献：Magirr, Jaki, & Whitehead, 2012）。`
        : `In a G = ${row.params.gArms}-experimental-arm, J = ${row.params.jStages}-stage MAMS platform trial against a shared control (allocation R0 = ${row.params.controlRatio}, Dunnett correlation ρ = ${(1 / (1 + Number(row.params.controlRatio))).toFixed(3)}) controlling one-sided FWER at α = ${row.alpha} (Dunnett Z = ${row.extraMetrics?.dunnettCriticalZ}), n = ${row.n1} per active arm and n0 = ${row.n2} in shared control (N_max = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power for d = ${row.effectSize}.`,
    generateRCode: (row) => `# MAMS Dunnett-Sequential Platform Trial Verification (Compare with CRAN MAMS::mams)
G <- ${row.params.gArms}; n_arm <- ${row.n1}; n_ctrl <- ${row.n2}; d <- ${row.effectSize}; alpha <- ${row.alpha}
IF <- ${row.extraMetrics?.seqInflation}; rho <- n_arm / (n_arm + n_ctrl)
fwer_fn <- function(c) 1 - integrate(function(u) pnorm((c - sqrt(rho)*u)/sqrt(1-rho))^G * dnorm(u), -8, 8)$value - alpha
c_dunnett <- uniroot(fwer_fn, c(1, 6))$root
se <- sqrt((1/n_arm + 1/n_ctrl) * IF)
power <- 1 - pnorm(c_dunnett - d / se)
cat(sprintf("Total Max N=%d (%d/arm x %d + %d ctrl), Dunnett Z=%.4f, Power=%.5f\\n", G*n_arm + n_ctrl, n_arm, G, n_ctrl, c_dunnett, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate, optimize
G, n_arm, n_ctrl, d, alpha, IF = ${row.params.gArms}, ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}, ${row.extraMetrics?.seqInflation}
rho = n_arm / (n_arm + n_ctrl)
fwer_fn = lambda c: 1.0 - integrate.quad(lambda u: (stats.norm.cdf((c - math.sqrt(rho)*u)/math.sqrt(1-rho))**G)*stats.norm.pdf(u), -8, 8)[0] - alpha
c_dun = optimize.brentq(fwer_fn, 1.0, 6.0)
se = math.sqrt((1/n_arm + 1/n_ctrl) * IF)
power = 1.0 - stats.norm.cdf(c_dun - d / se)
print(f"Total Max N={G*n_arm + n_ctrl}, Dunnett Z={c_dun:.4f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Magirr, D., Jaki, T., & Whitehead, J.',
        year: 2012,
        title: 'A generalized Dunnett test for multi-arm multi-stage clinical studies with treatment selection',
        journal: 'Biometrika, 99(2), 494-501',
      },
    ],
  },

  {
    id: 'co-primary-multiple-endpoints',
    categoryId: 'multiple-endpoints',
    nameEn: 'Co-Primary ("All K Must Win") & Multiple Primary Endpoints (Sozu et al. 2015 Exact MVN)',
    nameZh: '共同主要终点（Co-Primary 全部获胜）与多重主要终点（Sozu et al. 2015 精确多维正态积分）',
    summaryEn:
      'Exact correlated multivariate normal sample size and conjunctive/disjunctive power for K = 2 to 5 co-primary ("must-win") or multiple primary ("at-least-one") endpoints accounting for inter-endpoint correlation ρE.',
    summaryZh:
      '阿尔茨海默病、皮肤病与呼吸临床试验核心模块（Sozu et al. 2015）：支持 K = 2~5 个相关共同主要终点（全部均需达标，无需分割 α，但存在 II 类错误累积）或多重主要终点（至少一个达标，需 FWER 校正）的精确多维正态把握度计算。',
    formulaLatex:
      '\\text{Power}_{\\text{co-primary}} = \\int_{-\\infty}^{\\infty} \\left[\\prod_{k=1}^K \\Phi\\!\\left(\\frac{\\delta_k + \\sqrt{\\rho_E}u - z_{1-\\alpha}}{\\sqrt{1 - \\rho_E}}\\right)\\right] \\phi(u)\\,du',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'decisionRule',
        labelEn: 'Success Criterion across K Endpoints',
        labelZh: '多重终点成功判定准则',
        hintEn: 'Co-Primary (ALL K must be significant at α) or Multiple Primary (AT LEAST ONE significant with FWER control)',
        hintZh: '共同主要终点（全部 K 个终点均显著，无需分割 α）或多重并列终点（至少 1 个显著，自动做相关性校正 α）',
        type: 'select',
        defaultValue: 'co_primary_all',
        options: [
          { value: 'co_primary_all', labelEn: 'Co-Primary: ALL K Endpoints Must Win (Conjunctive)', labelZh: '共同主要终点：全部 K 个终点均需显著 (Co-Primary)' },
          { value: 'at_least_one', labelEn: 'Multiple Primary: At Least One Wins (Disjunctive FWER)', labelZh: '多重主要终点：至少 1 个终点显著 (控制 FWER)' },
        ],
      },
      {
        key: 'kEndpoints',
        labelEn: 'Number of Primary Endpoints (K)',
        labelZh: '主要终点个数 (K)',
        hintEn: '2 to 5 correlated endpoints',
        hintZh: '如阿尔茨海默双共同主要终点填 2',
        type: 'number',
        defaultValue: 2,
        min: 2,
        max: 5,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'power',
        labelEn: 'Target Conjunctive / Disjunctive Power (1 - β)',
        labelZh: '目标联合把握度 (1 - β)',
        hintEn: 'Overall trial success power',
        hintZh: '联合达标总把握度（如 0.80 或 0.90）',
        type: 'number',
        defaultValue: '0.80, 0.90',
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Significance Level (α; 0.025 = two-sided 0.05)',
        labelZh: '单侧检验水准 α（0.025 对应双侧 0.05 正向优效）',
        hintEn: '0.025 one-sided is a common convention for confirmatory multiplicity designs (Sozu et al. 2015)',
        hintZh: '多重主要终点设计常采用单侧 α = 0.025（参见 Sozu et al. 2015）',
        type: 'number',
        defaultValue: 0.025,
        min: 0.001,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Subjects per Group (n1)',
        labelZh: '每组样本量 (n1)',
        hintEn: 'Subjects per arm',
        hintZh: '每组受试者例数',
        type: 'number',
        defaultValue: 115,
        min: 5,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'effectD1',
        labelEn: "Endpoint 1 Standardized Effect (Cohen's d1)",
        labelZh: '终点 1 标准化效应量 (d1)',
        hintEn: 'Standardized effect Δ1 / σ1',
        hintZh: '第 1 主要终点标准化效应量',
        type: 'number',
        defaultValue: 0.45,
        min: 0.05,
        max: 3,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'effectD2',
        labelEn: "Endpoint 2..K Standardized Effect (Cohen's d2)",
        labelZh: '终点 2..K 标准化效应量 (d2)',
        hintEn: 'Often the weaker endpoint drives co-primary sample size!',
        hintZh: '共同主要终点样本量往往受效应较弱的终点主导',
        type: 'number',
        defaultValue: 0.4,
        min: 0.05,
        max: 3,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'endpointCorr',
        labelEn: 'Inter-Endpoint Correlation (ρE)',
        labelZh: '终点间相关系数 (ρE)',
        hintEn: '0 = independent; higher ρE increases co-primary power (supports "0, 0.3, 0.6")',
        hintZh: '支持序列输入 "0, 0.3, 0.6" 查看终点相关性对样本量的节省效果',
        type: 'number',
        defaultValue: 0.4,
        min: 0,
        max: 0.95,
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
    evaluatePower: (n1, params) => {
      const n2 = n1;
      const K = Math.min(5, Math.max(2, Math.round(Number(params.kEndpoints ?? 2))));
      const rule = String(params.decisionRule ?? 'co_primary_all');
      const alpha = Number(params.alpha ?? 0.025);
      const d1 = Math.max(0.01, Number(params.effectD1 ?? 0.45));
      const d2 = Math.max(0.01, Number(params.effectD2 ?? 0.4));
      const rho = Math.min(0.98, Math.max(0, Number(params.endpointCorr ?? 0.4)));

      const se = Math.sqrt(2 / n1);
      const mu1 = d1 / se;
      const mu2 = d2 / se;

      let power: number;
      let zCritUsed: number;

      if (rule === 'co_primary_all') {
        // No multiplicity alpha penalty needed for Co-Primary!
        zCritUsed = normalQuantile(1 - alpha);
        if (rho < 1e-7) {
          power = normalCdf(mu1 - zCritUsed) * Math.pow(normalCdf(mu2 - zCritUsed), K - 1);
        } else {
          const sRho = Math.sqrt(rho);
          const sRem = Math.sqrt(1 - rho);
          power = gaussLegendreIntegrate(
            (u) => {
              const p1 = normalCdf((mu1 + sRho * u - zCritUsed) / sRem);
              const pOther = normalCdf((mu2 + sRho * u - zCritUsed) / sRem);
              return p1 * Math.pow(pOther, K - 1) * normalPdf(u);
            },
            -7.5,
            7.5,
            5
          );
        }
      } else {
        // Disjunctive (At least one wins): solve exact correlated Šidák/Dunnett-style critical zCrit controlling FWER <= alpha
        let lo = normalQuantile(1 - alpha);
        let hi = normalQuantile(1 - alpha / K) + 0.5;
        const sRho = Math.sqrt(rho);
        const sRem = Math.sqrt(Math.max(1e-8, 1 - rho));
        for (let it = 0; it < 45; it++) {
          const mid = 0.5 * (lo + hi);
          const fwer =
            rho < 1e-7
              ? 1 - Math.pow(normalCdf(mid), K)
              : 1 -
                gaussLegendreIntegrate(
                  (u) => Math.pow(normalCdf((mid - sRho * u) / sRem), K) * normalPdf(u),
                  -7.5,
                  7.5,
                  4
                );
          if (fwer > alpha) lo = mid;
          else hi = mid;
        }
        zCritUsed = 0.5 * (lo + hi);
        if (rho < 1e-7) {
          power =
            1 -
            normalCdf(zCritUsed - mu1) * Math.pow(normalCdf(zCritUsed - mu2), K - 1);
        } else {
          const probNone = gaussLegendreIntegrate(
            (u) => {
              const q1 = normalCdf((zCritUsed - mu1 - sRho * u) / sRem);
              const qOther = normalCdf((zCritUsed - mu2 - sRho * u) / sRem);
              return q1 * Math.pow(qOther, K - 1) * normalPdf(u);
            },
            -7.5,
            7.5,
            5
          );
          power = 1 - probNone;
        }
      }

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: Math.min(d1, d2),
        effectLabelEn: 'Min Endpoint d',
        effectLabelZh: '最小终点效应 d',
        extraMetrics: {
          endpointsK: K,
          endpointCorr: rho,
          criticalZ: Number(zCritUsed.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【${row.params.decisionRule === 'co_primary_all' ? '共同主要终点 (Co-Primary)' : '多重主要终点'}样本量说明】依据 Sozu et al. (2015) 多维正态相关积分方法，研究设定 K = ${row.params.kEndpoints} 个主要终点（标准化效应量 d1 = ${row.params.effectD1}, d2 = ${row.params.effectD2}，终点间相关系数 ρE = ${row.params.endpointCorr}）。在单侧 α = ${row.alpha}（临界值 Z = ${row.extraMetrics?.criticalZ}）下，每组需有效样本 n = ${row.n1} 例（两组合计 N = ${row.totalN} 例），${row.params.decisionRule === 'co_primary_all' ? '全部终点同时显著' : '至少一个终点显著'}的把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Sozu et al.'s (2015) exact correlated multivariate normal method for K = ${row.params.kEndpoints} ${row.params.decisionRule === 'co_primary_all' ? 'co-primary (all must win)' : 'multiple primary (at least one wins)'} endpoints (d1 = ${row.params.effectD1}, d2 = ${row.params.effectD2}, correlation ρE = ${row.params.endpointCorr}, one-sided α = ${row.alpha}), n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Sozu et al. (2015) Exact Multivariate Normal Co-Primary / Multiple Endpoints Verification
n <- ${row.n1}; K <- ${row.params.kEndpoints}; d1 <- ${row.params.effectD1}; d2 <- ${row.params.effectD2}; rho <- ${row.params.endpointCorr}
zcrit <- ${row.extraMetrics?.criticalZ}; se <- sqrt(2 / n); mu1 <- d1 / se; mu2 <- d2 / se
${
  row.params.decisionRule === 'co_primary_all'
    ? `power <- if (rho == 0) pnorm(mu1 - zcrit) * pnorm(mu2 - zcrit)^(K-1) else integrate(function(u) pnorm((mu1 + sqrt(rho)*u - zcrit)/sqrt(1-rho)) * pnorm((mu2 + sqrt(rho)*u - zcrit)/sqrt(1-rho))^(K-1) * dnorm(u), -8, 8)$value`
    : `power <- 1 - integrate(function(u) pnorm((zcrit - mu1 - sqrt(rho)*u)/sqrt(1-rho)) * pnorm((zcrit - mu2 - sqrt(rho)*u)/sqrt(1-rho))^(K-1) * dnorm(u), -8, 8)$value`
}
cat(sprintf("n/arm=%d, Total N=%d, K=%d, Power=%.5f\\n", n, 2*n, K, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
n, K, d1, d2, rho, zcrit = ${row.n1}, ${row.params.kEndpoints}, ${row.params.effectD1}, ${row.params.effectD2}, ${row.params.endpointCorr}, ${row.extraMetrics?.criticalZ}
se = math.sqrt(2 / n); mu1, mu2 = d1 / se, d2 / se
${
  row.params.decisionRule === 'co_primary_all'
    ? `power = integrate.quad(lambda u: stats.norm.cdf((mu1 + math.sqrt(rho)*u - zcrit)/math.sqrt(1-rho)) * (stats.norm.cdf((mu2 + math.sqrt(rho)*u - zcrit)/math.sqrt(1-rho))**(K-1)) * stats.norm.pdf(u), -8, 8)[0]`
    : `power = 1.0 - integrate.quad(lambda u: stats.norm.cdf((zcrit - mu1 - math.sqrt(rho)*u)/math.sqrt(1-rho)) * (stats.norm.cdf((zcrit - mu2 - math.sqrt(rho)*u)/math.sqrt(1-rho))**(K-1)) * stats.norm.pdf(u), -8, 8)[0]`
}
print(f"n/arm={n}, Total N={2*n}, K={K}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Sozu, T., Sugimoto, T., Hamasaki, T., & Evans, S. R.',
        year: 2015,
        title: 'Sample Size Determination in Clinical Trials with Multiple Endpoints',
        journal: 'SpringerBriefs in Statistics',
      },
    ],
  },

  {
    id: 'stratified-cmh-proportions',
    categoryId: 'stratified',
    crossCategories: ['proportions-two-independent'],
    nameEn: 'Stratified Cochran-Mantel-Haenszel (CMH) Test for Two Proportions (Woolson et al. 1986)',
    nameZh: '分层随机设计 Cochran-Mantel-Haenszel (CMH) 比例检验（多中心/基线分层 — Woolson 1986）',
    summaryEn:
      'Power and sample size for multi-center or risk-stratified 2×2×S binary trials testing a common Odds Ratio across S strata with heterogeneous baseline control rates (Woolson, Bean & Rojas 1986; Nam 1992).',
    summaryZh:
      '针对多中心或按疾病基线严重度分层随机临床试验（Woolson, Bean & Rojas 1986），在 S 个基线发生率不同的亚层上检验共同比值比（Common Odds Ratio）所需的分层总样本量。',
    formulaLatex:
      'Z_{\\text{CMH}} = \\frac{\\sum_{s=1}^S w_s (p_{1s} - p_{2s})}{\\sqrt{\\sum_{s=1}^S w_s^2 \\bar{p}_s(1 - \\bar{p}_s)(1/n_{1s} + 1/n_{2s})}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'commonOddsRatio',
    effectSearchBounds: () => [1.05, 12.0],
    minN1: 10,
    parameters: [
      {
        key: 'numStrata',
        labelEn: 'Number of Strata / Centers (S)',
        labelZh: '分层层数 / 亚层数 (S)',
        hintEn: 'Number of randomization strata (e.g. 3 severity strata)',
        hintZh: '分层随机的层数（如轻、中、重度 3 层）',
        type: 'number',
        defaultValue: 3,
        min: 2,
        max: 20,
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
        labelEn: 'Treatment Arm Total Sample Size across Strata (n1)',
        labelZh: '试验组各层合计样本量 (n1)',
        hintEn: 'Total subjects in arm 1 summed over S strata',
        hintZh: '试验组跨所有层的合计例数',
        type: 'number',
        defaultValue: 135,
        min: 10,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Control-to-Treatment Ratio within Strata (R = n2 / n1)',
        labelZh: '层内对照与试验组分配比 (R = n2 / n1)',
        hintEn: '1.0 for 1:1 stratified randomization',
        hintZh: '1.0 表示每层内部 1:1 随机分配',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.5,
      },
      {
        key: 'commonOddsRatio',
        labelEn: 'Common Stratum Odds Ratio (OR_MH)',
        labelZh: '各层共同比值比 (Common Odds Ratio)',
        hintEn: 'e.g. 2.0 or "1.8, 2.0, 2.5"',
        hintZh: '共同比值比 OR，支持多值输入 "1.8, 2.0, 2.5"',
        type: 'number',
        defaultValue: 2.0,
        min: 0.1,
        max: 20,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'minStratumControlP',
        labelEn: 'Lowest Stratum Control Rate (p2_min)',
        labelZh: '最低风险层对照组发生率 (p2_min)',
        hintEn: 'Control rate in stratum 1 (linearly spaced to p2_max across S strata)',
        hintZh: '第 1 层对照组基础率（其余各层在 p2_min 与 p2_max 间均匀分布）',
        type: 'number',
        defaultValue: 0.2,
        min: 0.01,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'maxStratumControlP',
        labelEn: 'Highest Stratum Control Rate (p2_max)',
        labelZh: '最高风险层对照组发生率 (p2_max)',
        hintEn: 'Control rate in stratum S',
        hintZh: '第 S 层对照组基础率',
        type: 'number',
        defaultValue: 0.6,
        min: 0.02,
        max: 0.98,
        step: 0.05,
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
    evaluatePower: (n1, params) => {
      const S = Math.max(2, Math.round(Number(params.numStrata ?? 3)));
      const r = Math.max(0.2, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(10, Math.ceil(n1 * r));
      const totalN = n1 + n2;
      const or = Math.max(0.05, Number(params.commonOddsRatio ?? 2.0));
      const pMin = Math.min(0.98, Math.max(0.01, Number(params.minStratumControlP ?? 0.2)));
      const pMax = Math.min(0.98, Math.max(0.01, Number(params.maxStratumControlP ?? 0.6)));
      const alpha = Number(params.alpha ?? 0.05);

      const t1 = n1 / totalN;
      const t2 = n2 / totalN;
      // Nam (1992) uncorrected exact variance CMH formula across equal-weight strata ws = 1/S
      let meanNum = 0;
      let varNull = 0;
      let varAlt = 0;
      for (let s = 0; s < S; s++) {
        const ws = 1 / S;
        const p2s = S === 1 ? pMin : pMin + ((pMax - pMin) * s) / (S - 1);
        const odds1s = (p2s / (1 - p2s)) * or;
        const p1s = odds1s / (1 + odds1s);
        const pBars = t1 * p1s + t2 * p2s;

        meanNum += ws * t1 * t2 * (p1s - p2s);
        varNull += ws * t1 * t2 * pBars * (1 - pBars);
        varAlt += ws * t1 * t2 * (t2 * p1s * (1 - p1s) + t1 * p2s * (1 - p2s));
      }

      const zCrit = normalQuantile(1 - alpha / 2);
      const power = normalCdf(
        (Math.sqrt(totalN) * Math.abs(meanNum) - zCrit * Math.sqrt(varNull)) /
          Math.sqrt(Math.max(1e-12, varAlt))
      );

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN,
        effectSize: or,
        effectLabelEn: 'Common OR_MH',
        effectLabelZh: '分层共同 OR',
        extraMetrics: { strataS: S, perStratumN: Math.ceil(totalN / S) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【分层随机 Cochran-Mantel-Haenszel (CMH) 检验样本量说明】依据 Woolson, Bean & Rojas (1986) 与 Nam (1992) 分层公式，共划分 S = ${row.params.numStrata} 个分层（对照组层基础率分布在 ${row.params.minStratumControlP} 至 ${row.params.maxStratumControlP} 之间），检验共同比值比 OR = ${row.effectSize}（双侧 α = ${row.alpha}）。试验组需 n1 = ${row.n1} 例、对照组需 n2 = ${row.n2} 例（全试验合计有效样本 N = ${row.totalN} 例，平均每层约 ${row.extraMetrics?.perStratumN} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using the Woolson-Bean-Rojas (1986) / Nam (1992) stratified Cochran-Mantel-Haenszel test across S = ${row.params.numStrata} strata (control rates ${row.params.minStratumControlP} to ${row.params.maxStratumControlP}) for common OR = ${row.effectSize} at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Stratified CMH Proportions Verification (Woolson, Bean & Rojas 1986 / Nam 1992)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; S <- ${row.params.numStrata}; OR <- ${row.effectSize}; alpha <- ${row.alpha}
p2_vec <- seq(${row.params.minStratumControlP}, ${row.params.maxStratumControlP}, length.out = S)
p1_vec <- (p2_vec / (1 - p2_vec) * OR) / (1 + p2_vec / (1 - p2_vec) * OR)
t1 <- n1 / N; t2 <- n2 / N; pbar <- t1 * p1_vec + t2 * p2_vec
mu <- mean(t1 * t2 * (p1_vec - p2_vec))
v0 <- mean(t1 * t2 * pbar * (1 - pbar))
v1 <- mean(t1 * t2 * (t2 * p1_vec * (1 - p1_vec) + t1 * p2_vec * (1 - p2_vec)))
power <- pnorm((sqrt(N) * abs(mu) - qnorm(1 - alpha/2) * sqrt(v0)) / sqrt(v1))
cat(sprintf("Total N=%d across %d strata, CMH Power=%.5f\\n", N, S, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, S, OR, alpha = ${row.n1}, ${row.n2}, ${row.params.numStrata}, ${row.effectSize}, ${row.alpha}
N = n1 + n2; t1, t2 = n1 / N, n2 / N
p2s = [${row.params.minStratumControlP} + (${row.params.maxStratumControlP} - ${row.params.minStratumControlP}) * i / (S - 1) for i in range(S)]
p1s = [((p/(1-p))*OR) / (1 + (p/(1-p))*OR) for p in p2s]
mu = sum(t1*t2*(p1 - p2) for p1, p2 in zip(p1s, p2s)) / S
v0 = sum(t1*t2*(t1*p1+t2*p2)*(1 - (t1*p1+t2*p2)) for p1, p2 in zip(p1s, p2s)) / S
v1 = sum(t1*t2*(t2*p1*(1-p1) + t1*p2*(1-p2)) for p1, p2 in zip(p1s, p2s)) / S
power = stats.norm.cdf((math.sqrt(N)*abs(mu) - stats.norm.ppf(1 - alpha/2)*math.sqrt(v0)) / math.sqrt(v1))
print(f"Total N={N} across {S} strata, CMH Power={power:.5f}")`,
    references: [
      {
        authors: 'Woolson, R. F., Bean, J. A., & Rojas, P. B.',
        year: 1986,
        title: 'Sample size for case-control studies using Cochran’s statistic',
        journal: 'Biometrics, 42(4), 927-932',
      },
      {
        authors: 'Nam, J.-M.',
        year: 1992,
        title: 'Sample size determination for case-control studies and the comparison of stratified and unstratified analyses',
        journal: 'Biometrics, 48(2), 389-395',
      },
    ],
  },

  {
    id: 'mediation-indirect-effect',
    categoryId: 'mediation-effects',
    crossCategories: ['regression'],
    nameEn: 'Mediation Indirect Effect (X → M → Y Joint-Significance & Sobel Test — Fritz & MacKinnon 2007)',
    nameZh: '中介效应分析（X → M → Y 间接路径 a·b 联合显著性与 Sobel 检验 — Fritz & MacKinnon 2007）',
    summaryEn:
      'Power and sample size for testing an indirect mediation pathway a·b accounting for X→M standardized path a, M→Y|X standardized partial path b, and direct path c’ (Joint-Significance or Sobel delta-method Z-test).',
    summaryZh:
      '心理学、流行病学与机制研究高频模块（Fritz & MacKinnon 2007; Vittinghoff et al. 2009）：根据标准化路径系数 a（X→M）与控制 X 后的偏路径系数 b（M→Y|X），计算联合显著性法（Joint-Significance）或 Sobel 检验所需的样本量。',
    formulaLatex:
      '\\text{SE}_a = \\sqrt{\\frac{1 - a^2}{N - 2}}, \\quad \\text{SE}_b = \\sqrt{\\frac{1 - R_{Y\\mid X,M}^2}{(N - 3)(1 - a^2)}}, \\quad Z_{\\text{Sobel}} = \\frac{ab}{\\sqrt{a^2\\text{SE}_b^2 + b^2\\text{SE}_a^2}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 15,
    parameters: [
      {
        key: 'testMethod',
        labelEn: 'Mediation Test Method',
        labelZh: '中介检验方法',
        hintEn: 'Joint-Significance (recommended by Fritz & MacKinnon 2007; matches bootstrap power closely) or Sobel Z-Test',
        hintZh: '联合显著性法（Fritz & MacKinnon 2007 推荐，效能最接近 Bootstrap）或经典 Sobel 检验（偏保守）',
        type: 'select',
        defaultValue: 'joint_significance',
        options: [
          { value: 'joint_significance', labelEn: 'Joint-Significance Test (ta & tb both significant)', labelZh: '联合显著性检验 (Joint-Significance，效能接近 Bootstrap)' },
          { value: 'sobel', labelEn: 'Sobel First-Order Delta-Method Z-Test', labelZh: 'Sobel 一阶 Delta 法 Z 检验 (经典保守估计)' },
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
        max: 0.999,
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
        labelEn: 'Total Sample Size (N)',
        labelZh: '总样本量 (N)',
        hintEn: 'Subjects N',
        hintZh: '受试者总例数 N',
        type: 'number',
        defaultValue: 120,
        min: 15,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'pathA',
        labelEn: 'Standardized Path a (X → Mediator M; 0.14 Small, 0.39 Medium, 0.59 Large)',
        labelZh: '标准化路径系数 a（X → 中介 M；0.14 小 / 0.39 中 / 0.59 大）',
        hintEn: 'Fritz & MacKinnon benchmarks: 0.14 small, 0.26 H-halfway, 0.39 medium, 0.59 large',
        hintZh: 'Fritz & MacKinnon 经典基准：0.14 小，0.26 中小，0.39 中，0.59 大',
        type: 'number',
        defaultValue: 0.26,
        min: 0.02,
        max: 0.95,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'pathB',
        labelEn: 'Standardized Partial Path b (M → Outcome Y | X)',
        labelZh: '标准化偏路径系数 b（控制 X 后 M → 结局 Y）',
        hintEn: '0.14 small, 0.26 halfway, 0.39 medium, 0.59 large',
        hintZh: '支持多值对比，如 "0.26, 0.39"',
        type: 'number',
        defaultValue: 0.26,
        min: 0.02,
        max: 0.95,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'directCPrime',
        labelEn: "Direct Effect Path c' (X → Y | M)",
        labelZh: "直接效应路径系数 c'（控制 M 后 X → Y）",
        hintEn: '0 for complete mediation; e.g. 0.14 for partial mediation',
        hintZh: '完全中介填 0；部分中介如 0.14',
        type: 'number',
        defaultValue: 0.1,
        min: -0.8,
        max: 0.8,
        step: 0.05,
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
    evaluatePower: (N, params) => {
      const a = Math.min(2.0, Math.max(0.005, Math.abs(Number(params.pathA ?? 0.26))));
      const b = Math.min(2.0, Math.max(0.005, Math.abs(Number(params.pathB ?? 0.26))));
      const cp = Number(params.directCPrime ?? 0.1);
      const alpha = Number(params.alpha ?? 0.05);

      // Fritz & MacKinnon (2007) p. 235 data-generating parameterization: Var(X) = Var(e_M) = Var(e_Y) = 1
      // Under orthogonal OLS residuals e_M and e_Y, Var(a_hat) = 1/(N-2) and Var(b_hat | X) = 1/(N-3)
      const dfA = Math.max(2, N - 2);
      const dfB = Math.max(2, N - 3);
      const seA = 1 / Math.sqrt(dfA);
      const seB = 1 / Math.sqrt(dfB);
      const varM = 1 + a * a;
      const varY = 1 + cp * cp + b * b * varM + 2 * cp * b * a;
      const r2Y = Math.min(0.99, Math.max(0, (varY - 1) / varY));

      let power: number;
      if (String(params.testMethod ?? 'joint_significance') === 'joint_significance') {
        const tCritA = studentTQuantile(1 - alpha / 2, dfA);
        const tCritB = studentTQuantile(1 - alpha / 2, dfB);
        const pwrA = 1 - nonCentralTCdf(tCritA, dfA, a / seA) + nonCentralTCdf(-tCritA, dfA, a / seA);
        const pwrB = 1 - nonCentralTCdf(tCritB, dfB, b / seB) + nonCentralTCdf(-tCritB, dfB, b / seB);
        power = pwrA * pwrB;
      } else {
        const seSobel = Math.sqrt(a * a * seB * seB + b * b * seA * seA);
        const zCrit = normalQuantile(1 - alpha / 2);
        power = 1 - normalCdf(zCrit - (a * b) / seSobel) + normalCdf(-zCrit - (a * b) / seSobel);
      }

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: N,
        totalN: N,
        effectSize: Number((a * b).toFixed(4)),
        effectLabelEn: 'Indirect Effect a·b',
        effectLabelZh: '间接中介效应 a·b',
        extraMetrics: { pathA: a, pathB: b, r2Outcome: Number(r2Y.toFixed(4)) },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【中介效应分析样本量说明】依据 Fritz & MacKinnon (2007) 方法，假定自变量对中介变量的路径效应系数 a = ${row.params.pathA}，控制自变量后中介对结局的偏路径系数 b = ${row.params.pathB}（间接中介效应 a·b = ${row.effectSize}，直接效应 c' = ${row.params.directCPrime}）。采用${row.params.testMethod === 'sobel' ? 'Sobel Z 检验' : '联合显著性检验（Joint-Significance）'}（双侧 α = ${row.alpha}），需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。`
        : `Testing an indirect mediation pathway (Fritz & MacKinnon 2007 path a = ${row.params.pathA}, partial path b = ${row.params.pathB}, indirect effect a·b = ${row.effectSize}, direct c' = ${row.params.directCPrime}) using the ${row.params.testMethod === 'sobel' ? 'Sobel Z-test' : 'joint-significance test'} at two-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Mediation Indirect Effect Power Verification (Fritz & MacKinnon 2007)
N <- ${row.totalN}; a <- ${row.params.pathA}; b <- ${row.params.pathB}; alpha <- ${row.alpha}
se_a <- 1 / sqrt(N - 2); se_b <- 1 / sqrt(N - 3)
${
  row.params.testMethod === 'sobel'
    ? `se_ab <- sqrt(a^2 * se_b^2 + b^2 * se_a^2)\npower <- 1 - pnorm(qnorm(1 - alpha/2) - (a*b)/se_ab)`
    : `pa <- 1 - pt(qt(1 - alpha/2, N - 2), N - 2, a / se_a) + pt(-qt(1 - alpha/2, N - 2), N - 2, a / se_a)\npb <- 1 - pt(qt(1 - alpha/2, N - 3), N - 3, b / se_b) + pt(-qt(1 - alpha/2, N - 3), N - 3, b / se_b)\npower <- pa * pb`
}
cat(sprintf("N=%d, Indirect a*b=%.4f, Power=%.5f\\n", N, a*b, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, a, b, alpha = ${row.totalN}, ${row.params.pathA}, ${row.params.pathB}, ${row.alpha}
se_a, se_b = 1.0 / math.sqrt(N - 2), 1.0 / math.sqrt(N - 3)
${
  row.params.testMethod === 'sobel'
    ? `se_ab = math.sqrt(a**2 * se_b**2 + b**2 * se_a**2)\npower = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - (a*b)/se_ab)`
    : `pa = stats.nct.sf(stats.t.ppf(1 - alpha/2, N - 2), N - 2, a / se_a) + stats.nct.cdf(-stats.t.ppf(1 - alpha/2, N - 2), N - 2, a / se_a)\npb = stats.nct.sf(stats.t.ppf(1 - alpha/2, N - 3), N - 3, b / se_b) + stats.nct.cdf(-stats.t.ppf(1 - alpha/2, N - 3), N - 3, b / se_b)\npower = pa * pb`
}
print(f"N={N}, Indirect a*b={a*b:.4f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Fritz, M. S., & MacKinnon, D. P.',
        year: 2007,
        title: 'Required sample size to detect the mediated effect',
        journal: 'Psychological Science, 18(3), 233-239',
      },
    ],
  },
];
