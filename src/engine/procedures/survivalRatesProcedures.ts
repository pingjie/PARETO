import { normalCdf, normalQuantile } from '../math/distributions';
import type { ComputedRow, Language, ProcedureDefinition } from '../types';

/**
 * Exponential event probability under uniform accrual [0, Ta], additional follow-up Tf,
 * event hazard lambda, and exponential loss-to-follow-up hazard eta (Lachin & Foulkes 1986)
 */
function exponentialEventProb(
  hazard: number,
  accrualTime: number,
  followUpTime: number,
  lossHazard = 0
): number {
  const totalH = hazard + Math.max(0, lossHazard);
  if (totalH <= 1e-12) return 0;
  const frac = hazard / totalH;
  if (accrualTime <= 1e-9) {
    return frac * (1 - Math.exp(-totalH * followUpTime));
  }
  const term =
    (Math.exp(-totalH * followUpTime) * (1 - Math.exp(-totalH * accrualTime))) /
    (totalH * accrualTime);
  return Math.min(0.9999, Math.max(1e-6, frac * (1 - term)));
}

export const SURVIVAL_RATES_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'logrank-survival',
    categoryId: 'survival-analysis',
    crossCategories: ['non-inferiority', 'superiority-by-margin', 'equivalence'],
    nameEn: 'Logrank & Cox PH Survival Tests (Schoenfeld / Freedman / Lachin-Foulkes Accrual)',
    nameZh: '生存分析 Logrank 与 Cox 比例风险检验（Schoenfeld / Freedman / 入组与随访模型）',
    summaryEn:
      'Sample size, required events, and power for comparing two survival curves using Schoenfeld (1983) or Freedman (1982) with uniform accrual, administrative follow-up, loss-to-follow-up hazard, and NI/Equivalence HR margins.',
    summaryZh:
      '支持 Schoenfeld (1983) 与 Freedman (1982) 方法，结合入组期 Ta、最短随访期 Tf、对照组中位生存期及失访率，同步计算所需终点事件数（Events）与受试者总样本量（支持非劣效/优效/等效 HR 界值）。',
    formulaLatex:
      'D = \\frac{(z_{1-\\alpha} + z_{1-\\beta})^2}{p_1 p_2 [\\ln(\\text{HR}) - \\ln(\\text{HR}_0)]^2}, \\quad N = \\frac{D}{p_1 \\pi_1 + p_2 \\pi_2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'hazardRatio',
    effectSearchBounds: (p) => {
      const hyp = String(p.hypothesis ?? 'inequality');
      if (hyp === 'non_inferiority') return [0.2, Math.max(0.5, Number(p.hrMargin ?? 1.3) - 0.01)];
      return [0.05, 0.995];
    },
    minN1: 5,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设检验类型',
        hintEn: 'Inequality (HR ≠ 1), Non-Inferiority (HR < HR_NI), Superiority, or Equivalence',
        hintZh: '常规差异性 (HR ≠ 1)、非劣效 (HR < 界值)、优效界值或等效检验',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (H0: HR = 1.0)', labelZh: '差异性检验 (H0: HR = 1)' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority (H1: HR < HR_NI, e.g. 1.30)', labelZh: '非劣效检验 (HR < 非劣效界值)' },
          { value: 'superiority_margin', labelEn: 'Superiority by a Margin (H1: HR < HR_SM < 1)', labelZh: '优效界值检验 (HR < 优效界值 < 1)' },
          { value: 'equivalence', labelEn: 'Equivalence — TOST (1/HR_M < HR < HR_M)', labelZh: '等效检验 TOST' },
        ],
      },
      {
        key: 'method',
        labelEn: 'Logrank Method',
        labelZh: 'Logrank 计算公式',
        hintEn: 'Schoenfeld (1983) Cox Score or Freedman (1982)',
        hintZh: 'Schoenfeld (1983) 比例风险得分法或 Freedman (1982) 法',
        type: 'select',
        defaultValue: 'schoenfeld',
        options: [
          { value: 'schoenfeld', labelEn: 'Schoenfeld (1983) Log-HR / Cox PH', labelZh: 'Schoenfeld (1983) 对数风险比法' },
          { value: 'freedman', labelEn: 'Freedman (1982) Logrank', labelZh: 'Freedman (1982) 经典 Logrank 法' },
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
        hintEn: 'e.g. "0.80, 0.90"',
        hintZh: '支持多值输入，如 "0.80, 0.90"',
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
        hintEn: '0.05 two-sided or 0.025 one-sided',
        hintZh: '双侧常用 0.05；非劣效单侧常用 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Treatment Group Sample Size (n1)',
        labelZh: '试验组入组例数 (n1)',
        hintEn: 'Group 1 subjects',
        hintZh: '试验组例数',
        type: 'number',
        defaultValue: 150,
        min: 5,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for 1:1 randomization',
        hintZh: '1.0 为等比例分配',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 10,
        step: 0.5,
      },
      {
        key: 'hazardRatio',
        labelEn: 'True Hazard Ratio (HR = λ1 / λ2)',
        labelZh: '预期真实风险比 (HR = λ1 / λ2)',
        hintEn: 'HR < 1 favors Treatment; supports grid "0.65, 0.70, 0.75"',
        hintZh: 'HR < 1 表示试验组降低事件风险；支持序列如 "0.65, 0.70, 0.75"',
        type: 'number',
        defaultValue: 0.7,
        min: 0.05,
        max: 5,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'hrMargin',
        labelEn: 'Hazard Ratio Margin (HR0)',
        labelZh: '风险比界值 (HR0)',
        hintEn: 'e.g. 1.30 for NI (FDA oncology/CV); 0.85 for Superiority; 1.25 for Equivalence',
        hintZh: '如非劣效界值 1.30（心血管常用 1.3）；优效界值 0.85；等效界值 1.25',
        type: 'number',
        defaultValue: 1.3,
        min: 0.2,
        max: 3,
        step: 0.05,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'controlMedian',
        labelEn: 'Control Group Median Survival (Months)',
        labelZh: '对照组中位生存时间（月）',
        hintEn: 'Used with Accrual & Follow-up to compute event probability',
        hintZh: '结合入组时长与随访时长计算总体事件发生率',
        type: 'number',
        defaultValue: 12,
        min: 0.5,
        max: 600,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'accrualTime',
        labelEn: 'Uniform Accrual Period Ta (Months)',
        labelZh: '均匀入组期时长 Ta（月）',
        hintEn: 'Duration of patient recruitment',
        hintZh: '受试者招募入组持续月数',
        type: 'number',
        defaultValue: 24,
        min: 0,
        max: 600,
        step: 3,
      },
      {
        key: 'followUpTime',
        labelEn: 'Minimum Additional Follow-Up Tf (Months)',
        labelZh: '最后1例入组后继续随访期 Tf（月）',
        hintEn: 'Total study duration = Ta + Tf',
        hintZh: '研究总时长 = Ta + Tf',
        type: 'number',
        defaultValue: 12,
        min: 0.5,
        max: 600,
        step: 3,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Censoring / Dropout Rate',
        labelZh: '预期脱落/删失比例',
        hintEn: '0 to 0.80',
        hintZh: '预期失访率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const r = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(5, Math.ceil(n1 * r));
      const totalN = n1 + n2;
      const p1Arm = n1 / totalN;
      const p2Arm = n2 / totalN;
      const hr = Math.max(0.02, Number(params.hazardRatio ?? 0.7));
      const hyp = String(params.hypothesis ?? 'inequality');
      const hr0 = hyp === 'inequality' ? 1.0 : Math.max(0.1, Number(params.hrMargin ?? 1.3));
      const method = String(params.method ?? 'schoenfeld');
      const alpha = Number(params.alpha ?? 0.05);
      const twoSided = hyp === 'inequality' && String(params.alternative ?? 'two_sided') === 'two_sided';

      const med2 = Math.max(0.1, Number(params.controlMedian ?? 12));
      const lam2 = Math.LN2 / med2;
      const lam1 = lam2 * hr;
      const ta = Math.max(0, Number(params.accrualTime ?? 24));
      const tf = Math.max(0.1, Number(params.followUpTime ?? 12));

      const evProb1 = exponentialEventProb(lam1, ta, tf);
      const evProb2 = exponentialEventProb(lam2, ta, tf);
      const overallEvProb = p1Arm * evProb1 + p2Arm * evProb2;
      const expectedEvents = totalN * overallEvProb;

      let zMean: number;
      if (method === 'freedman' && hyp === 'inequality') {
        zMean =
          (Math.sqrt(expectedEvents * r) * Math.abs(hr - 1)) / (1 + r * hr);
      } else {
        const logGap =
          hyp === 'non_inferiority' || hyp === 'superiority_margin'
            ? Math.log(hr0) - Math.log(hr)
            : Math.abs(Math.log(hr));
        zMean = Math.sqrt(expectedEvents * p1Arm * p2Arm) * logGap;
      }

      let power: number;
      if (hyp === 'equivalence') {
        const mLog = Math.abs(Math.log(hr0));
        const se = 1 / Math.max(1e-9, Math.sqrt(expectedEvents * p1Arm * p2Arm));
        const zCrit = normalQuantile(1 - alpha);
        const dl = (Math.log(hr) + mLog) / se;
        const du = (mLog - Math.log(hr)) / se;
        power = Math.max(0, normalCdf(du - zCrit) - normalCdf(-dl + zCrit));
      } else if (twoSided) {
        const zCrit = normalQuantile(1 - alpha / 2);
        power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
      } else {
        const zCrit = normalQuantile(1 - alpha);
        power = 1 - normalCdf(zCrit - zMean);
      }

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN,
        effectSize: hr,
        effectLabelEn: 'Hazard Ratio (HR)',
        effectLabelZh: '风险比 (HR)',
        extraMetrics: {
          requiredEvents: Math.ceil(expectedEvents),
          eventProbability: Number(overallEvProb.toFixed(4)),
          treatmentMedian: Number((med2 / hr).toFixed(2)),
        },
      };
    },
    generateReport: (row: ComputedRow, lang: Language) => {
      const events = row.extraMetrics?.requiredEvents ?? 0;
      const evPct = (Number(row.extraMetrics?.eventProbability ?? 0) * 100).toFixed(1);
      return lang === 'zh'
        ? `【生存分析 Logrank 样本量与事件数说明】主要终点为生存时间指标（Time-to-Event），采用 ${row.params.method === 'freedman' ? 'Freedman (1982)' : 'Schoenfeld (1983) 比例风险'} Logrank 检验（α = ${row.alpha}）。假定对照组中位生存期为 ${row.params.controlMedian} 个月，真实风险比 HR = ${row.effectSize}（对应试验组中位生存期 ${row.extraMetrics?.treatmentMedian} 个月），均匀入组期 ${row.params.accrualTime} 个月，继续随访 ${row.params.followUpTime} 个月（期间综合事件发生概率约 ${evPct}%）。共需观察到至少 ${events} 例终点事件，对应试验组 n1 = ${row.n1} 例、对照组 n2 = ${row.n2} 例（合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 失访删失校正后，建议总入组至少 ${row.dropoutAdjustedN} 例。` : ''}`
        : `Using the ${row.params.method === 'freedman' ? 'Freedman (1982)' : 'Schoenfeld (1983)'} logrank method at α = ${row.alpha} with control median survival = ${row.params.controlMedian} months, HR = ${row.effectSize}, accrual = ${row.params.accrualTime} months, and follow-up = ${row.params.followUpTime} months (overall event probability ${evPct}%), observing ${events} events across n1 = ${row.n1} and n2 = ${row.n2} subjects (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.${row.dropoutRate > 0 ? ` With ${(row.dropoutRate * 100).toFixed(1)}% dropout adjustment, enroll ${row.dropoutAdjustedN} subjects.` : ''}`;
    },
    generateRCode: (row) => `# Schoenfeld (1983) / Lachin-Foulkes Logrank Survival Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; hr <- ${row.effectSize}; alpha <- ${row.alpha}
med2 <- ${row.params.controlMedian}; ta <- ${row.params.accrualTime}; tf <- ${row.params.followUpTime}
lam2 <- log(2) / med2; lam1 <- lam2 * hr
ev_prob <- function(l) if (ta == 0) 1 - exp(-l*tf) else 1 - exp(-l*tf)*(1 - exp(-l*ta))/(l*ta)
D <- n1 * ev_prob(lam1) + n2 * ev_prob(lam2)
z_crit <- qnorm(1 - alpha / ${row.params.hypothesis === 'inequality' && row.params.alternative !== 'one_sided' ? '2' : '1'})
hr0 <- ${row.params.hypothesis === 'inequality' ? 1.0 : row.params.hrMargin}
z_mean <- sqrt(D * (n1/N) * (n2/N)) * abs(log(hr) - log(hr0))
power <- 1 - pnorm(z_crit - z_mean)
cat(sprintf("Total N=%d, Expected Events=%.1f, Power=%.5f\\n", N, D, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, hr, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}
N = n1 + n2
med2, ta, tf = ${row.params.controlMedian}, ${row.params.accrualTime}, ${row.params.followUpTime}
lam2 = math.log(2) / med2; lam1 = lam2 * hr
ev = lambda l: (1 - math.exp(-l*tf)) if ta == 0 else 1 - math.exp(-l*tf)*(1 - math.exp(-l*ta))/(l*ta)
D = n1 * ev(lam1) + n2 * ev(lam2)
z_crit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === 'inequality' && row.params.alternative !== 'one_sided' ? '2' : '1'})
hr0 = ${row.params.hypothesis === 'inequality' ? 1.0 : row.params.hrMargin}
z_mean = math.sqrt(D * (n1/N) * (n2/N)) * abs(math.log(hr) - math.log(hr0))
power = 1.0 - stats.norm.cdf(z_crit - z_mean)
print(f"Total N={N}, Expected Events={D:.1f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Schoenfeld, D. A.',
        year: 1983,
        title: 'Sample-size formula for the proportional-hazards regression model',
        journal: 'Biometrics, 39(2), 499-503',
      },
      {
        authors: 'Freedman, L. S.',
        year: 1982,
        title: 'Tables of the number of patients required in clinical trials using the logrank test',
        journal: 'Statistics in Medicine, 1(2), 121-129',
      },
    ],
  },

  {
    id: 'two-poisson-rates',
    categoryId: 'rates-and-counts',
    crossCategories: ['vaccine-efficacy', 'non-inferiority'],
    nameEn: 'Two Poisson Event Rates & Vaccine Efficacy (VE = 1 - RR)',
    nameZh: '两样本泊松发生率与疫苗保护效力（VE = 1 - RR）检验',
    summaryEn:
      'Power and sample size for comparing two Poisson incidence rates (rate ratio or vaccine efficacy VE = 1 - λ1/λ2) with exposure follow-up duration, including Non-Inferiority and Superiority by Margin.',
    summaryZh:
      '用于发病密度、复发事件率及 III 期疫苗临床试验保护效力（VE = 1 - λ1/λ2，支持 WHO/FDA 疫苗优效界值如 VE > 30% 或非劣效界值）样本量计算。',
    formulaLatex:
      'Z = \\frac{\\ln(\\hat{\\lambda}_1/\\hat{\\lambda}_2) - \\ln(R_0)}{\\sqrt{1/(n_1 T \\lambda_1) + 1/(n_2 T \\lambda_2)}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Type',
        labelZh: '假设类型',
        hintEn: 'Inequality (RR ≠ 1), Superiority Margin (e.g. Vaccine VE > 30% -> RR < 0.70), or Non-Inferiority',
        hintZh: '常规差异 (RR≠1)、疫苗优效超界值 (如 VE > 30% 即 RR < 0.70) 或非劣效',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality (H0: RR = 1.0)', labelZh: '差异性检验 (RR ≠ 1)' },
          { value: 'vaccine_superiority', labelEn: 'Vaccine / Rate Superiority (H1: RR < RR0 < 1, i.e. VE > VE0)', labelZh: '疫苗/发生率超优效 (RR < RR0 < 1)' },
          { value: 'non_inferiority', labelEn: 'Non-Inferiority (H1: RR < RR_NI > 1)', labelZh: '非劣效检验 (RR < 非劣效上限)' },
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
        hintZh: '双侧 0.05 或单侧 0.025',
        type: 'number',
        defaultValue: 0.025,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Group 1 Subjects (n1)',
        labelZh: '试验/疫苗组例数 (n1)',
        hintEn: 'Group 1 sample size',
        hintZh: '第 1 组受试者人数',
        type: 'number',
        defaultValue: 1500,
        min: 5,
        step: 50,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '分配比例 (R = n2 / n1)',
        hintEn: 'n2 / n1',
        hintZh: '对照组与试验组人数比',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 10,
        step: 0.5,
      },
      {
        key: 'rate1',
        labelEn: 'Group 1 Event Rate per Unit Time (λ1)',
        labelZh: '第 1 组单位时间发生率 (λ1)',
        hintEn: 'e.g. 0.015 events/person-year',
        hintZh: '如每人年事件率 0.015',
        type: 'number',
        defaultValue: 0.015,
        min: 0.00001,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'rate2',
        labelEn: 'Group 2 (Control) Event Rate per Unit Time (λ2)',
        labelZh: '对照组单位时间发生率 (λ2)',
        hintEn: 'e.g. 0.050 events/person-year',
        hintZh: '对照组每人年事件率',
        type: 'number',
        defaultValue: 0.05,
        min: 0.00001,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'rrMargin',
        labelEn: 'Null Rate Ratio Bound (RR0, where VE0 = 1 - RR0)',
        labelZh: '原假设率比界值 RR0（对应疫苗保护率下限 VE0 = 1 - RR0）',
        hintEn: 'e.g. RR0 = 0.70 corresponds to FDA/WHO Vaccine Efficacy threshold VE0 = 30%',
        hintZh: '例如 RR0 = 0.70 对应疫苗保护效力超优效界值 VE0 = 30%',
        type: 'number',
        defaultValue: 0.7,
        min: 0.05,
        max: 5,
        step: 0.05,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') !== 'inequality',
      },
      {
        key: 'exposureTime',
        labelEn: 'Mean Exposure Time per Subject (T)',
        labelZh: '人均暴露/观察时长 (T)',
        hintEn: 'Average follow-up person-years per subject',
        hintZh: '每名受试者平均观察时间单位',
        type: 'number',
        defaultValue: 1,
        min: 0.01,
        step: 0.5,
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
      const r = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(5, Math.ceil(n1 * r));
      const totalN = n1 + n2;
      const lam1 = Math.max(1e-7, Number(params.rate1 ?? 0.015));
      const lam2 = Math.max(1e-7, Number(params.rate2 ?? 0.05));
      const expT = Math.max(1e-4, Number(params.exposureTime ?? 1));
      const hyp = String(params.hypothesis ?? 'inequality');
      const rr0 = hyp === 'inequality' ? 1.0 : Math.max(0.01, Number(params.rrMargin ?? 0.7));
      const alpha = Number(params.alpha ?? 0.025);

      const rr = lam1 / lam2;
      const seLog = Math.sqrt(1 / (n1 * expT * lam1) + 1 / (n2 * expT * lam2));
      const twoSided = hyp === 'inequality' && alpha >= 0.049;
      const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
      const logDiff =
        hyp === 'inequality' ? Math.abs(Math.log(rr)) : Math.log(rr0) - Math.log(rr);
      const power = normalCdf(logDiff / seLog - zCrit);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN,
        effectSize: Number(rr.toFixed(4)),
        effectLabelEn: 'Rate Ratio (λ1/λ2)',
        effectLabelZh: '发生率比 (RR)',
        extraMetrics: {
          vaccineEfficacy: `${((1 - rr) * 100).toFixed(1)}%`,
          expectedEvents: Math.ceil((n1 * lam1 + n2 * lam2) * expT),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【两泊松事件率/疫苗效力样本量估算】假定两组单位时间发生率分别为 λ1 = ${row.params.rate1}、λ2 = ${row.params.rate2}（发生率比 RR = ${row.effectSize}，对应疫苗保护效力 VE = ${row.extraMetrics?.vaccineEfficacy}），人均观察期 T = ${row.params.exposureTime}。在 α = ${row.alpha} 下，需入组有效受试者 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例，预期总事件数 ${row.extraMetrics?.expectedEvents} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Comparing two Poisson rates (λ1 = ${row.params.rate1}, λ2 = ${row.params.rate2}, RR = ${row.effectSize}, VE = ${row.extraMetrics?.vaccineEfficacy}) over mean exposure T = ${row.params.exposureTime} at α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Two Poisson Rates / Vaccine Efficacy Log-Rate-Ratio Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; lam1 <- ${row.params.rate1}; lam2 <- ${row.params.rate2}
T_exp <- ${row.params.exposureTime}; alpha <- ${row.alpha}; rr0 <- ${row.params.hypothesis === 'inequality' ? 1.0 : row.params.rrMargin}
se <- sqrt(1/(n1 * T_exp * lam1) + 1/(n2 * T_exp * lam2))
z_crit <- qnorm(1 - alpha / ${row.params.hypothesis === 'inequality' && row.alpha >= 0.049 ? '2' : '1'})
power <- pnorm(abs(log(lam1/lam2) - log(rr0)) / se - z_crit)
cat(sprintf("n1=%d, n2=%d, Total N=%d, Power=%.5f\\n", n1, n2, n1+n2, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, lam1, lam2 = ${row.n1}, ${row.n2}, ${row.params.rate1}, ${row.params.rate2}
T_exp, alpha, rr0 = ${row.params.exposureTime}, ${row.alpha}, ${row.params.hypothesis === 'inequality' ? 1.0 : row.params.rrMargin}
se = math.sqrt(1/(n1*T_exp*lam1) + 1/(n2*T_exp*lam2))
z_crit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === 'inequality' && row.alpha >= 0.049 ? '2' : '1'})
power = stats.norm.cdf(abs(math.log(lam1/lam2) - math.log(rr0)) / se - z_crit)
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Gu, K., Ng, H. K. T., Tang, M. L., & Schucany, W. R.',
        year: 2008,
        title: 'Testing the ratio of two Poisson rates',
        journal: 'Biometrical Journal, 50(2), 283-298',
      },
    ],
  },

  {
    id: 'negative-binomial-rates',
    categoryId: 'rates-and-counts',
    nameEn: 'Two Negative Binomial Rates (Overdispersed Exacerbations — Zhu & Lakkis 2014)',
    nameZh: '两样本负二项回归事件率比检验（过离散复发计数数据 — Zhu & Lakkis 2014）',
    summaryEn:
      'Sample size and power for overdispersed recurrent event counts (asthma/COPD exacerbations, MS relapses) using Zhu & Lakkis (2014) Method 3.',
    summaryZh:
      '哮喘/慢阻肺急性加重、多发性硬化复发等过离散复发事件终点经典方法（Zhu & Lakkis 2014），精确纳入负二项离散参数 κ。',
    formulaLatex:
      'V_1 = \\frac{1}{\\mu_t} \\left(\\frac{1}{\\lambda_1} + \\frac{1}{r \\lambda_2}\\right) + \\frac{\\kappa (1 + r)}{r}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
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
        labelEn: 'Group 1 Sample Size (n1)',
        labelZh: '试验组例数 (n1)',
        hintEn: 'Subjects in group 1',
        hintZh: '试验组例数',
        type: 'number',
        defaultValue: 180,
        min: 5,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '分配比 (R = n2 / n1)',
        hintEn: 'n2 / n1',
        hintZh: '分配比',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 10,
        step: 0.5,
      },
      {
        key: 'rate1',
        labelEn: 'Treatment Annualized Rate (λ1)',
        labelZh: '试验组年化发生率 (λ1)',
        hintEn: 'Events per unit time',
        hintZh: '单位时间事件发生率',
        type: 'number',
        defaultValue: 0.8,
        min: 0.001,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'rate2',
        labelEn: 'Control Annualized Rate (λ2)',
        labelZh: '对照组年化发生率 (λ2)',
        hintEn: 'Control events per unit time',
        hintZh: '对照组单位时间事件率',
        type: 'number',
        defaultValue: 1.25,
        min: 0.001,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'dispersionK',
        labelEn: 'Negative Binomial Dispersion (κ, Var = μ + κμ²)',
        labelZh: '负二项过离散系数 κ（Var = μ + κμ²）',
        hintEn: 'κ = 0 reduces to Poisson; supports grid "0.5, 1.0"',
        hintZh: 'κ = 0 退化为泊松分布；呼吸/神经临床试验常在 0.5~1.5',
        type: 'number',
        defaultValue: 0.8,
        min: 0,
        max: 20,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'exposureTime',
        labelEn: 'Mean Follow-Up Duration (μt)',
        labelZh: '平均随访暴露时长 (μt)',
        hintEn: 'Mean follow-up years',
        hintZh: '人均随访时长（年）',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        step: 0.25,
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
      const r = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(5, Math.ceil(n1 * r));
      const lam1 = Math.max(1e-5, Number(params.rate1 ?? 0.8));
      const lam2 = Math.max(1e-5, Number(params.rate2 ?? 1.25));
      const kappa = Math.max(0, Number(params.dispersionK ?? 0.8));
      const muT = Math.max(0.01, Number(params.exposureTime ?? 1));
      const alpha = Number(params.alpha ?? 0.05);

      const rr = lam1 / lam2;
      const lamBar = (lam1 + r * lam2) / (1 + r);
      const v0 = ((1 + r) / (r * muT * lamBar)) + (kappa * (1 + r)) / r;
      const v1 = (1 / muT) * (1 / lam1 + 1 / (r * lam2)) + (kappa * (1 + r)) / r;
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = normalCdf(
        (Math.sqrt(n1) * Math.abs(Math.log(rr)) - zCrit * Math.sqrt(v0)) /
          Math.sqrt(v1)
      );

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: Number(rr.toFixed(4)),
        effectLabelEn: 'Rate Ratio (λ1/λ2)',
        effectLabelZh: '发生率比 (RR)',
        extraMetrics: { dispersionKappa: kappa },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【负二项回归事件率样本量估算】依据 Zhu & Lakkis (2014) Method 3 公式，假定试验组与对照组年化发生率分别为 λ1 = ${row.params.rate1}、λ2 = ${row.params.rate2}（RR = ${row.effectSize}），过离散系数 κ = ${row.params.dispersionK}，平均随访期 ${row.params.exposureTime}，双侧 α = ${row.alpha} 下需 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例），把握度 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Zhu & Lakkis (2014, Method 3) for negative binomial rates (λ1 = ${row.params.rate1}, λ2 = ${row.params.rate2}, RR = ${row.effectSize}, dispersion κ = ${row.params.dispersionK}, exposure = ${row.params.exposureTime}) at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Zhu & Lakkis (2014, Method 3) Negative Binomial Power Verification
n1 <- ${row.n1}; r <- ${row.n2} / n1; lam1 <- ${row.params.rate1}; lam2 <- ${row.params.rate2}
kappa <- ${row.params.dispersionK}; mut <- ${row.params.exposureTime}; alpha <- ${row.alpha}
lambar <- (lam1 + r * lam2) / (1 + r)
v0 <- (1 + r)/(r * mut * lambar) + kappa * (1 + r)/r
v1 <- (1/mut)*(1/lam1 + 1/(r*lam2)) + kappa * (1 + r)/r
power <- pnorm((sqrt(n1) * abs(log(lam1/lam2)) - qnorm(1 - alpha/2) * sqrt(v0)) / sqrt(v1))
cat(sprintf("n1=%d, n2=%d, Power=%.5f\\n", n1, ${row.n2}, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, lam1, lam2 = ${row.n1}, ${row.n2}, ${row.params.rate1}, ${row.params.rate2}
r, kappa, mut, alpha = n2/n1, ${row.params.dispersionK}, ${row.params.exposureTime}, ${row.alpha}
lambar = (lam1 + r * lam2) / (1 + r)
v0 = (1 + r)/(r * mut * lambar) + kappa * (1 + r)/r
v1 = (1/mut)*(1/lam1 + 1/(r*lam2)) + kappa * (1 + r)/r
power = stats.norm.cdf((math.sqrt(n1)*abs(math.log(lam1/lam2)) - stats.norm.ppf(1 - alpha/2)*math.sqrt(v0)) / math.sqrt(v1))
print(f"n1={n1}, n2={n2}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Zhu, H., & Lakkis, H.',
        year: 2014,
        title: 'Sample size calculation for comparing two negative binomial rates',
        journal: 'Statistics in Medicine, 33(3), 376-387',
      },
    ],
  },

  {
    id: 'win-ratio-composite',
    categoryId: 'win-ratio',
    nameEn: 'Win-Ratio Hierarchical Composite Endpoint (Yu & Ganju 2022)',
    nameZh: 'Win-Ratio 分层复合终点检验（心血管/重症优先层级终点 — Yu & Ganju 2022）',
    summaryEn:
      'Sample size and power for prioritized hierarchical composite endpoints (e.g. CV Death > HF Hospitalization > Biomarker) using Yu & Ganju (2022) closed-form Win Ratio variance.',
    summaryZh:
      '针对按临床严重度分层的复合终点（如全因死亡 > 心衰住院 > 生活质量评分），基于 Yu & Ganju (2022) 闭式渐近方差计算 Win Ratio 样本量。',
    formulaLatex:
      '\\sigma_{\\ln(\\text{WR})}^2 \\approx \\frac{4 (1 + p_{\\text{tie}})}{3 N k (1 - k) (1 - p_{\\text{tie}})}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 10,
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
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Treatment Group Sample Size (n1)',
        labelZh: '试验组例数 (n1)',
        hintEn: 'Group 1 subjects',
        hintZh: '试验组例数',
        type: 'number',
        defaultValue: 300,
        min: 10,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '分配比 (R = n2 / n1)',
        hintEn: 'n2 / n1',
        hintZh: '分配比',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.5,
      },
      {
        key: 'winRatio',
        labelEn: 'Expected Win Ratio (WR = P_win / P_loss)',
        labelZh: '预期胜率比 (Win Ratio = P_win / P_loss)',
        hintEn: 'e.g. 1.35 or "1.25, 1.35, 1.50"',
        hintZh: '如 1.35，支持多值对比 "1.25, 1.35, 1.50"',
        type: 'number',
        defaultValue: 1.35,
        min: 1.01,
        max: 10,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'tieProportion',
        labelEn: 'Overall Tie Proportion across All Tiers (p_tie)',
        labelZh: '所有层级均平局的比例 (p_tie)',
        hintEn: 'Proportion of pairs tied after evaluating all endpoint tiers (0 to 0.90)',
        hintZh: '遍历全部分层终点后仍无法分出胜负的配对比例（0 ~ 0.90）',
        type: 'number',
        defaultValue: 0.3,
        min: 0,
        max: 0.92,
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
    evaluatePower: (n1, params) => {
      const r = Math.max(0.2, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(10, Math.ceil(n1 * r));
      const totalN = n1 + n2;
      const k = n1 / totalN;
      const wr = Math.max(1.001, Number(params.winRatio ?? 1.35));
      const pTie = Math.min(0.95, Math.max(0, Number(params.tieProportion ?? 0.3)));
      const alpha = Number(params.alpha ?? 0.05);

      // Yu & Ganju (2022, Stat Med 41:739-750, Eq. 5)
      const varLogWr =
        (4 * (1 + pTie)) / (3 * totalN * k * (1 - k) * Math.max(0.01, 1 - pTie));
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = normalCdf(Math.abs(Math.log(wr)) / Math.sqrt(varLogWr) - zCrit);
      const pWin = ((1 - pTie) * wr) / (1 + wr);
      const pLoss = (1 - pTie) / (1 + wr);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN,
        effectSize: wr,
        effectLabelEn: 'Win Ratio (WR)',
        effectLabelZh: '胜率比 (Win Ratio)',
        extraMetrics: {
          pWin: Number(pWin.toFixed(4)),
          pLoss: Number(pLoss.toFixed(4)),
          netBenefit: Number((pWin - pLoss).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【Win-Ratio 分层复合终点样本量说明】依据 Yu & Ganju (2022) 公式，假定真实胜率比 Win Ratio = ${row.effectSize}、全层级总平局比例 p_tie = ${row.params.tieProportion}（净获益 Net Benefit = ${row.extraMetrics?.netBenefit}），在双侧 α = ${row.alpha} 下需 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计有效 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Yu & Ganju's (2022) Win Ratio sample size formula with WR = ${row.effectSize} and overall tie proportion p_tie = ${row.params.tieProportion} at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Yu & Ganju (2022) Win-Ratio Sample Size & Power Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; k <- n1 / N
wr <- ${row.effectSize}; p_tie <- ${row.params.tieProportion}; alpha <- ${row.alpha}
se_log_wr <- sqrt(4 * (1 + p_tie) / (3 * N * k * (1 - k) * (1 - p_tie)))
power <- pnorm(abs(log(wr)) / se_log_wr - qnorm(1 - alpha / 2))
cat(sprintf("Total N=%d, Win Ratio=%.2f, Power=%.5f\\n", N, wr, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, wr, p_tie, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.params.tieProportion}, ${row.alpha}
N = n1 + n2; k = n1 / N
se_log_wr = math.sqrt(4 * (1 + p_tie) / (3 * N * k * (1 - k) * (1 - p_tie)))
power = stats.norm.cdf(abs(math.log(wr)) / se_log_wr - stats.norm.ppf(1 - alpha / 2))
print(f"Total N={N}, Win Ratio={wr}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Yu, R. X., & Ganju, J.',
        year: 2022,
        title: 'Sample size formula for a win ratio endpoint',
        journal: 'Statistics in Medicine, 41(6), 950-963',
      },
    ],
  },
];
