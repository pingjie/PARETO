import {
  chiSquareCdf,
  chiSquareQuantile,
  fDistQuantile,
  nonCentralChiSquareCdf,
  nonCentralFCdf,
  nonCentralTCdf,
  normalCdf,
  normalQuantile,
  regIncompleteBeta,
  studentTQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

/** Solve Jung (2005) per-gene alpha* given sample size n1, n2 and target Benjamini-Hochberg FDR f */
function evalSingleGenePower(
  alphaStar: number,
  ncp: number,
  df: number,
  useExactT: boolean,
  twoSided: boolean
): number {
  if (alphaStar <= 0) return 0;
  if (alphaStar >= 1) return 1;
  const aTail = twoSided ? 0.5 * alphaStar : alphaStar;
  if (!useExactT) {
    const zCrit = normalQuantile(1 - aTail);
    return twoSided
      ? 1 - normalCdf(zCrit - ncp) + normalCdf(-zCrit - ncp)
      : 1 - normalCdf(zCrit - ncp);
  }
  const tCrit = studentTQuantile(1 - aTail, df);
  return twoSided
    ? Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp)))
    : Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp)));
}

/** Exact AR(1) contrast variance for (AB)^K single-case reversal design across 2K phases of length m */
function computeAbkAr1Variance(
  kPairs: number,
  mPerPhase: number,
  phi: number,
  sigma: number,
  nSubjects: number
): number {
  const K2 = 2 * kPairs;
  const m = Math.max(1, mPerPhase);
  let s0: number;
  if (Math.abs(phi) < 1e-10) {
    s0 = m;
  } else if (phi >= 0.9999) {
    s0 = m * m;
  } else {
    s0 = (m * (1 - phi * phi) - 2 * phi * (1 - Math.pow(phi, m))) / Math.pow(1 - phi, 2);
  }

  let quadSum = K2 * s0;
  if (Math.abs(phi) >= 1e-10) {
    const blockFactor =
      phi >= 0.9999 ? m * m : Math.pow((1 - Math.pow(phi, m)) / (1 - phi), 2);
    for (let d = 1; d < K2; d++) {
      const sign = d % 2 === 0 ? 1 : -1;
      const sd = Math.pow(phi, (d - 1) * m + 1) * blockFactor;
      quadSum += 2 * (K2 - d) * sign * sd;
    }
  }
  const singleSubjVar = ((sigma * sigma) / Math.pow(kPairs * m, 2)) * Math.max(1e-12, quadSum);
  return singleSubjVar / Math.max(1, nSubjects);
}

export const WAVE4_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'two-part-semicontinuous',
    categoryId: 'specialized-omics-pk',
    nameEn: 'Two-Part Model for Zero-Inflated Semicontinuous Data (Lachenbruch 2001)',
    nameZh: '零膨胀半连续数据两部分模型样本量（Lachenbruch 2001 联合 χ² 检验）',
    summaryEn:
      'Joint 2-df chi-square test combining a binomial test on zero-vs-positive response proportions with a two-sample test on positive continuous outcomes (healthcare costs, symptom days, viral load).',
    summaryZh:
      '针对含大量零值的半连续结局（医疗费用、症状天数、低于检测限的生物标志物），联合二项分布非零发生率检验与非零阳性连续均值检验的 Lachenbruch (2001) 自由度为 2 的非中心 χ² 检验。',
    formulaLatex:
      'W = Z_{\\text{bin}}^2 + Z_{\\text{cont}}^2 \\sim \\chi^2_2(\\lambda_{\\text{bin}} + \\lambda_{\\text{cont}}), \\quad \\lambda_{\\text{cont}} = \\frac{(\\mu_1 - \\mu_2)^2}{\\frac{\\sigma_1^2}{n_1 p_1} + \\frac{\\sigma_2^2}{n_2 p_2}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 6,
    parameters: [
      {
        key: 'alpha',
        labelEn: 'Significance Level (α, Two-Sided Joint Test)',
        labelZh: '联合检验水准 (α)',
        hintEn: 'Overall 2-df Type I error rate (typically 0.05)',
        hintZh: '两部分联合检验 I 类错误率（常取 0.05）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.5,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Desired joint test power',
        hintZh: '联合检出差异的把握度（如 0.80 或 0.90）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Group 1 Sample Size (n1)',
        labelZh: '第 1 组样本量 (n1)',
        hintEn: 'Subjects in Group 1',
        hintZh: '试验组受试者例数',
        type: 'number',
        defaultValue: 100,
        min: 6,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'posProp1',
        labelEn: 'Group 1 Positive (Non-Zero) Proportion (p1 = 1 - π01)',
        labelZh: '第 1 组非零阳性比例 p1（零值比例 = 1 - p1）',
        hintEn: 'Proportion of non-zero observations in Group 1 (0 < p1 < 1)',
        hintZh: '第 1 组观测值 > 0 的比例',
        type: 'number',
        defaultValue: 0.7,
        min: 0.02,
        max: 0.98,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'posProp2',
        labelEn: 'Group 2 Positive (Non-Zero) Proportion (p2 = 1 - π02)',
        labelZh: '第 2 组非零阳性比例 p2（零值比例 = 1 - p2）',
        hintEn: 'Proportion of non-zero observations in Group 2',
        hintZh: '第 2 组观测值 > 0 的比例',
        type: 'number',
        defaultValue: 0.55,
        min: 0.02,
        max: 0.98,
        step: 0.05,
      },
      {
        key: 'posMean1',
        labelEn: 'Group 1 Positive-Part Mean (μ1, or Log-Normal Mean)',
        labelZh: '第 1 组非零部分均值 (μ1)',
        hintEn: 'Mean among positive observations in Group 1',
        hintZh: '第 1 组非零观测的均值（右偏数据可取对数后均值）',
        type: 'number',
        defaultValue: 4.5,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'posMean2',
        labelEn: 'Group 2 Positive-Part Mean (μ2)',
        labelZh: '第 2 组非零部分均值 (μ2)',
        hintEn: 'Mean among positive observations in Group 2',
        hintZh: '第 2 组非零观测的均值',
        type: 'number',
        defaultValue: 4.0,
        step: 0.1,
      },
      {
        key: 'posSd1',
        labelEn: 'Group 1 Positive-Part SD (σ1)',
        labelZh: '第 1 组非零部分标准差 (σ1)',
        hintEn: 'SD among positive observations in Group 1',
        hintZh: '第 1 组非零观测标准差',
        type: 'number',
        defaultValue: 1.2,
        min: 0.01,
        step: 0.1,
      },
      {
        key: 'posSd2',
        labelEn: 'Group 2 Positive-Part SD (σ2)',
        labelZh: '第 2 组非零部分标准差 (σ2)',
        hintEn: 'SD among positive observations in Group 2',
        hintZh: '第 2 组非零观测标准差',
        type: 'number',
        defaultValue: 1.2,
        min: 0.01,
        step: 0.1,
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for balanced arms',
        hintZh: '1 表示 1:1 等比例随机',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 10,
        step: 0.5,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.50',
        hintZh: '如 0.10 表示 10% 脱落率',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const alpha = Number(params.alpha ?? 0.05);
      const r = Math.max(0.05, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(4, Math.ceil(n1 * r));
      const p1 = Math.min(0.995, Math.max(0.005, Number(params.posProp1 ?? 0.7)));
      const p2 = Math.min(0.995, Math.max(0.005, Number(params.posProp2 ?? 0.55)));
      const mu1 = Number(params.posMean1 ?? 4.5);
      const mu2 = Number(params.posMean2 ?? 4.0);
      const sd1 = Math.max(1e-6, Number(params.posSd1 ?? 1.2));
      const sd2 = Math.max(1e-6, Number(params.posSd2 ?? 1.2));

      const varBin = (p1 * (1 - p1)) / n1 + (p2 * (1 - p2)) / n2;
      const lambdaBin = Math.pow(p1 - p2, 2) / Math.max(1e-12, varBin);
      const varCont = (sd1 * sd1) / Math.max(1, n1 * p1) + (sd2 * sd2) / Math.max(1, n2 * p2);
      const lambdaCont = Math.pow(mu1 - mu2, 2) / Math.max(1e-12, varCont);
      const lambdaTotal = lambdaBin + lambdaCont;

      const crit = chiSquareQuantile(1 - alpha, 2);
      const power = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(crit, 2, lambdaTotal)));
      const overallDiff = p1 * mu1 - p2 * mu2;

      return {
        power,
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: Math.abs(overallDiff),
        effectLabelEn: '|E[Y1] - E[Y2]| = |p1·μ1 - p2·μ2|',
        effectLabelZh: '总体期望差 |p1·μ1 - p2·μ2|',
        extraMetrics: {
          lambdaBinomial: Number(lambdaBin.toFixed(3)),
          lambdaContinuous: Number(lambdaCont.toFixed(3)),
          zeroRate1Pct: Number(((1 - p1) * 100).toFixed(1)),
          zeroRate2Pct: Number(((1 - p2) * 100).toFixed(1)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      if (lang === 'zh') {
        return `采用 Lachenbruch (2001) 零膨胀半连续数据两部分联合 χ²(df=2) 检验，在总体显著性水准 α = ${row.alpha} 下，假定两组非零阳性比例分别为 p1 = ${p.posProp1}（零值率 ${((1 - Number(p.posProp1)) * 100).toFixed(1)}%）与 p2 = ${p.posProp2}（零值率 ${((1 - Number(p.posProp2)) * 100).toFixed(1)}%），非零部分均值为 μ1 = ${p.posMean1} (SD=${p.posSd1}) 与 μ2 = ${p.posMean2} (SD=${p.posSd2})，每组分别入组 n1 = ${row.n1} 例与 n2 = ${row.n2} 例（合计 N = ${row.totalN} 例${row.dropoutRate > 0 ? `，考虑 ${(row.dropoutRate * 100).toFixed(0)}% 脱落需 ${row.dropoutAdjustedN} 例` : ''}），可达到 ${(row.achievedPower * 100).toFixed(2)}% 的联合统计把握度。`;
      }
      return `Using Lachenbruch's (2001) 2-df two-part chi-square test for zero-inflated semicontinuous outcomes at α = ${row.alpha}, assuming positive-response proportions p1 = ${p.posProp1} and p2 = ${p.posProp2} and positive-part means μ1 = ${p.posMean1} (SD=${p.posSd1}) vs. μ2 = ${p.posMean2} (SD=${p.posSd2}), sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% joint power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      return `# R Verification: Lachenbruch (2001) Two-Part Semicontinuous Model (df = 2)
n1 <- ${row.n1}; n2 <- ${row.n2}; alpha <- ${row.alpha}
p1 <- ${p.posProp1}; p2 <- ${p.posProp2}
mu1 <- ${p.posMean1}; mu2 <- ${p.posMean2}; sd1 <- ${p.posSd1}; sd2 <- ${p.posSd2}
lam_bin <- (p1 - p2)^2 / (p1*(1 - p1)/n1 + p2*(1 - p2)/n2)
lam_cont <- (mu1 - mu2)^2 / (sd1^2/(n1*p1) + sd2^2/(n2*p2))
power <- 1 - pchisq(qchisq(1 - alpha, df = 2), df = 2, ncp = lam_bin + lam_cont)
cat("Two-Part Joint Power:", round(power, 5), "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      return `# Python Verification: Lachenbruch (2001) Two-Part Semicontinuous Model
from scipy.stats import chi2, ncx2

n1, n2, alpha = ${row.n1}, ${row.n2}, ${row.alpha}
p1, p2 = ${p.posProp1}, ${p.posProp2}
mu1, mu2, sd1, sd2 = ${p.posMean1}, ${p.posMean2}, ${p.posSd1}, ${p.posSd2}
lam = (p1 - p2)**2 / (p1*(1-p1)/n1 + p2*(1-p2)/n2) + (mu1 - mu2)**2 / (sd1**2/(n1*p1) + sd2**2/(n2*p2))
crit = chi2.ppf(1 - alpha, df=2)
print("Two-Part Joint Power:", round(float(ncx2.sf(crit, df=2, nc=lam)), 5))`;
    },
    references: [
      {
        authors: 'Lachenbruch PA',
        year: 2001,
        title: 'Comparisons of two-part models with competitors',
        journal: 'Statistics in Medicine 20(8):1215-1234',
      },
      {
        authors: 'Olsen MK, Schafer JL',
        year: 2001,
        title: 'A two-part random-effects model for semicontinuous longitudinal data',
        journal: 'Journal of the American Statistical Association 96(454):730-745',
      },
    ],
  },
  {
    id: 'microarray-rnaseq-fdr',
    categoryId: 'specialized-omics-pk',
    nameEn: 'Microarray & RNA-Seq Differential Expression with FDR Control (Jung 2005)',
    nameZh: '基因组微阵列与 RNA-Seq 差异表达 FDR 控制样本量（Jung 2005）',
    summaryEn:
      'High-dimensional sample size and average sensitivity controlling Benjamini-Hochberg False Discovery Rate (FDR) across G tested genes/features with m1 true differentially expressed targets.',
    summaryZh:
      '针对高通量转录组（Microarray / Bulk RNA-Seq）或蛋白质组学多重假设检验，在控制 Benjamini-Hochberg 假发现率（FDR）的前提下，基于 Jung (2005) 精确 t 分布 / Z 分布求解所需生物学重复样本量。',
    formulaLatex:
      '\\alpha^* = \\frac{r_1 f^*}{m_0 (1 - f^*)}, \\quad \\text{FDR}(\\alpha^*) = \\frac{(m - m_1)\\alpha^*}{(m - m_1)\\alpha^* + m_1 \\cdot \\text{Power}(n_1, \\alpha^*)} \\le f^*',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'foldEffectD',
    effectSearchBounds: () => [0.1, 6.0],
    minN1: 3,
    parameters: [
      {
        key: 'alpha',
        labelEn: 'Target False Discovery Rate (FDR f*)',
        labelZh: '目标假发现率上限 (FDR f*)',
        hintEn: 'Benjamini-Hochberg FDR threshold (e.g. 0.01, 0.05, 0.10)',
        hintZh: '允许的假发现率（常取 0.05 或 0.01）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'power',
        labelEn: 'Target Average Sensitivity / Power (1 - β* = E[R1]/m1)',
        labelZh: '目标平均检出率 / 平均把握度 (1 - β* = r1 / m1)',
        hintEn: 'Expected proportion of true DE genes detected (e.g. 0.80)',
        hintZh: '期望检出的真实差异表达基因比例（如 0.80 或 0.60）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.3,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Biological Replicates in Group 1 (n1)',
        labelZh: '第 1 组生物学重复样本数 (n1)',
        hintEn: 'Samples in Group 1',
        hintZh: '第 1 组样本例数',
        type: 'number',
        defaultValue: 20,
        min: 3,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'totalGenes',
        labelEn: 'Total Tested Genes / Features (m)',
        labelZh: '总检测基因 / 特征总数 (m)',
        hintEn: 'e.g. 4000, 10000, or 20000 expressed genes',
        hintZh: '进入多重检验的基因/蛋白总数（如 4000 或 15000）',
        type: 'number',
        defaultValue: 4000,
        min: 10,
        max: 500000,
        step: 500,
      },
      {
        key: 'deGenes',
        labelEn: 'Expected True Differentially Expressed Genes (m1)',
        labelZh: '预期真实差异表达基因数 (m1)',
        hintEn: 'Number of truly active features (m1 < m)',
        hintZh: '预期存在真实差异的基因数量（如 40 ~ 200）',
        type: 'number',
        defaultValue: 40,
        min: 1,
        max: 100000,
        step: 10,
      },
      {
        key: 'foldEffectD',
        labelEn: 'Standardized Effect Size (|log2FC| / σ)',
        labelZh: '标准化差异表达效应量 (|log2FC| / σ)',
        hintEn: 'Log2 fold-change divided by within-group SD (e.g. 1.0)',
        hintZh: '对数倍数变化除以组内标准差（如 log2FC=1, σ=1 时为 1.0）',
        type: 'number',
        defaultValue: 1.0,
        min: 0.1,
        max: 6,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'testDist',
        labelEn: 'Test Statistic Distribution',
        labelZh: '检验统计量分布',
        hintEn: 'Exact non-central t (Jung Sec 2.2) or Normal Z (Jung Sec 2.1)',
        hintZh: '小样本推荐精确 t 分布（Jung 2.2 节），大样本可选正态近似（Jung 2.1 节）',
        type: 'select',
        defaultValue: 'exact_t',
        options: [
          { value: 'exact_t', labelEn: 'Exact Two-Sample Student-t (Exact Non-Central t)', labelZh: '精确双样本非中心 t 检验（小样本推荐）' },
          { value: 'normal_z', labelEn: 'Asymptotic Normal Z-Test (Jung Table 1 Analytical)', labelZh: '渐近正态 Z 检验（Jung 解析近似）' },
        ],
      },
      {
        key: 'alternative',
        labelEn: 'Test Sidedness',
        labelZh: '检验方向',
        hintEn: 'Two-sided (up/down regulation) or One-sided',
        hintZh: '双侧（同时检测上调与下调）或单侧',
        type: 'select',
        defaultValue: 'two_sided',
        options: [
          { value: 'two_sided', labelEn: 'Two-Sided (Up- or Down-Regulated)', labelZh: '双侧检验（上调或下调）' },
          { value: 'one_sided', labelEn: 'One-Sided (Directional)', labelZh: '单侧检验（定向调控）' },
        ],
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for balanced groups',
        hintZh: '1 表示两组等样本量',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 10,
        step: 0.5,
      },
    ],
    evaluatePower: (n1, params) => {
      const fdr = Math.min(0.95, Math.max(1e-6, Number(params.alpha ?? 0.05)));
      const r = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(2, Math.ceil(n1 * r));
      const mTotal = Math.max(10, Math.round(Number(params.totalGenes ?? 4000)));
      const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 40))));
      const m0 = mTotal - m1;
      const delta = Math.abs(Number(params.foldEffectD ?? 1.0));
      const useExactT = String(params.testDist ?? 'exact_t') === 'exact_t';
      const twoSided = String(params.alternative ?? 'two_sided') === 'two_sided';

      const df = Math.max(1, n1 + n2 - 2);
      const ncp = delta / Math.sqrt(1 / n1 + 1 / n2);
      const ratioCoef = (fdr * m1) / (m0 * (1 - fdr));

      let alphaStar = Math.min(0.9999, ratioCoef);
      if (ratioCoef < 0.9999) {
        const gLog = (logA: number): number => {
          const a = Math.exp(logA);
          return ratioCoef * evalSingleGenePower(a, ncp, df, useExactT, twoSided) - a;
        };
        let lo = Math.log(1e-13);
        let hi = Math.log(Math.min(0.9999, ratioCoef + 1e-12));
        if (gLog(lo) <= 0) {
          alphaStar = 1e-13;
        } else {
          for (let iter = 0; iter < 55; iter++) {
            const mid = 0.5 * (lo + hi);
            if (gLog(mid) >= 0) lo = mid;
            else hi = mid;
          }
          alphaStar = Math.exp(0.5 * (lo + hi));
        }
      }

      const avgPower = evalSingleGenePower(alphaStar, ncp, df, useExactT, twoSided);
      return {
        power: avgPower,
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: delta,
        effectLabelEn: 'Standardized Effect |log2FC|/σ',
        effectLabelZh: '标准化效应量 |log2FC|/σ',
        extraMetrics: {
          perGeneAlphaStar: Number(alphaStar.toExponential(3)),
          expectedTrueDiscoveries: Number((m1 * avgPower).toFixed(1)),
          nullGenesM0: m0,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      if (lang === 'zh') {
        return `依据 Jung (2005) 高维基因表达多重假设检验 FDR 控制样本量公式，在总检测基因数 m = ${p.totalGenes}（其中预期真实差异表达基因 m1 = ${p.deGenes}）、标准化效应量 |log2FC|/σ = ${row.effectSize}、目标假发现率 FDR ≤ ${row.alpha} 条件下，每组分别配置 n1 = ${row.n1} 与 n2 = ${row.n2} 例生物学重复（总样本量 N = ${row.totalN}，单基因等效显著性阈值 α* = ${row.extraMetrics?.perGeneAlphaStar}），平均差异基因检出把握度可达 ${(row.achievedPower * 100).toFixed(2)}%（预期检出 ${row.extraMetrics?.expectedTrueDiscoveries} 个真阳性基因）。`;
      }
      return `Following Jung (2005) for FDR-controlled high-dimensional differential expression across m = ${p.totalGenes} genes (with m1 = ${p.deGenes} true DE genes) and standardized effect |log2FC|/σ = ${row.effectSize}, controlling Benjamini-Hochberg FDR at f* = ${row.alpha} with n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}, per-comparison α* = ${row.extraMetrics?.perGeneAlphaStar}) yields ${(row.achievedPower * 100).toFixed(2)}% average sensitivity.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const twoSided = String(p.alternative ?? 'two_sided') === 'two_sided';
      return `# R Verification: Jung (2005) Microarray / RNA-Seq FDR Sample Size
m <- ${p.totalGenes}; m1 <- ${p.deGenes}; m0 <- m - m1
fdr <- ${row.alpha}; n1 <- ${row.n1}; n2 <- ${row.n2}; delta <- ${row.effectSize}
df <- n1 + n2 - 2; ncp <- delta / sqrt(1/n1 + 1/n2)
alpha_star <- ${row.extraMetrics?.perGeneAlphaStar ?? 0.0005}
t_crit <- qt(1 - alpha_star / ${twoSided ? 2 : 1}, df = df)
avg_power <- 1 - pt(t_crit, df = df, ncp = ncp)${twoSided ? ' + pt(-t_crit, df = df, ncp = ncp)' : ''}
cat("Per-Gene Alpha*:", alpha_star, "| Average Power:", round(avg_power, 5), "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const twoSided = String(p.alternative ?? 'two_sided') === 'two_sided';
      return `# Python Verification: Jung (2005) Microarray / RNA-Seq FDR Power
import numpy as np
from scipy.stats import t, nct

n1, n2, delta = ${row.n1}, ${row.n2}, ${row.effectSize}
df = n1 + n2 - 2
ncp = delta / np.sqrt(1/n1 + 1/n2)
alpha_star = ${row.extraMetrics?.perGeneAlphaStar ?? 0.0005}
t_crit = t.ppf(1 - alpha_star / ${twoSided ? 2 : 1}, df)
pwr = nct.sf(t_crit, df, ncp)${twoSided ? ' + nct.cdf(-t_crit, df, ncp)' : ''}
print("Average DE Sensitivity:", round(float(pwr), 5))`;
    },
    references: [
      {
        authors: 'Jung SH',
        year: 2005,
        title: 'Sample size for FDR-control in microarray data analysis',
        journal: 'Bioinformatics 21(14):3097-3104',
      },
      {
        authors: 'Benjamini Y, Hochberg Y',
        year: 1995,
        title: 'Controlling the false discovery rate: A practical and powerful approach to multiple testing',
        journal: 'Journal of the Royal Statistical Society Series B 57(1):289-300',
      },
    ],
  },
  {
    id: 'michaelis-menten-kinetics',
    categoryId: 'specialized-omics-pk',
    nameEn: 'Michaelis-Menten Enzyme & Receptor Kinetics Design (Fisher Information)',
    nameZh: '米氏酶动力学 / 受体结合非线性回归样本量（Fisher 信息矩阵法）',
    summaryEn:
      'Sample size and tolerance assurance for nonlinear Michaelis-Menten kinetics Y = Vmax·X / (Km + X) + ε using exact 2×2 Fisher Information Matrix inversion across equispaced or D-optimal substrate concentrations.',
    summaryZh:
      '针对酶促反应动力学、药物代谢饱和清除与受体配体结合模型 Y = Vmax·X / (Km + X) + ε，通过精确求逆 2×2 Fisher 信息矩阵（支持等距浓度梯度或 Dette-Wong D-最优浓度设计）计算达到目标参数置信精度的总观测样本量。',
    formulaLatex:
      '\\mathbf{I}(\\theta) = \\frac{N}{\\sigma^2 k}\\sum_{j=1}^k \\nabla_\\theta f(x_j)\\nabla_\\theta f(x_j)^\\top, \\quad \\text{SE}(\\hat{K}_m) = \\sqrt{\\left[\\mathbf{I}(\\theta)^{-1}\\right]_{22}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 6,
    parameters: [
      {
        key: 'targetParam',
        labelEn: 'Primary Kinetic Parameter of Interest',
        labelZh: '首要估计动力学参数',
        hintEn: 'Michaelis constant Km or maximum velocity Vmax',
        hintZh: '重点控制半数饱和常数 Km 或最大反应速率 Vmax 的相对置信半宽',
        type: 'select',
        defaultValue: 'km',
        options: [
          { value: 'km', labelEn: 'Michaelis Constant (Km — Half-Saturation Affinity)', labelZh: '米氏常数 Km（半饱和亲和力常数）' },
          { value: 'vmax', labelEn: 'Maximum Velocity (Vmax — Saturation Capacity)', labelZh: '最大反应速率 Vmax' },
        ],
      },
      {
        key: 'designGrid',
        labelEn: 'Substrate Concentration Design',
        labelZh: '底物/药物浓度点设计策略',
        hintEn: 'Equispaced k-point assay curve or 2-point D-optimal design',
        hintZh: '常规 k 个浓度梯度等距分布，或理论方差最小的 Dette-Wong D-最优双浓度点设计',
        type: 'select',
        defaultValue: 'equispaced',
        options: [
          { value: 'equispaced', labelEn: 'Equispaced k-Point Concentration Series [Xmin, Xmax]', labelZh: '等间距 k 浓度点序列 [Xmin, Xmax]' },
          { value: 'd_optimal', labelEn: 'Dette & Wong D-Optimal Design {Km·Xmax/(2Km+Xmax), Xmax}', labelZh: 'Dette-Wong 局部 D-最优浓度设计' },
        ],
      },
      {
        key: 'alpha',
        labelEn: 'CI Alpha (1 - Confidence Level, e.g. 0.05 for 95% CI)',
        labelZh: '置信区间水准 α（0.05 对应 95% CI）',
        hintEn: '0.05 for 95% confidence interval',
        hintZh: '0.05 对应 95% 置信区间',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.01,
      },
      {
        key: 'power',
        labelEn: 'Precision Assurance Probability (1 - β)',
        labelZh: '达到目标区间精度的容忍把握度 (1 - β)',
        hintEn: 'Probability that random CI relative half-width ≤ target (0.80 recommended)',
        hintZh: '实验所得置信区间半宽不超过目标限度的保证概率（推荐 0.80）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Total Assay Measurements (N)',
        labelZh: '总实验测定次数 / 总样本量 (N)',
        hintEn: 'Total observations across all concentration points',
        hintZh: '所有浓度梯度合计测定样本数',
        type: 'number',
        defaultValue: 36,
        min: 6,
        step: 2,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'vmax',
        labelEn: 'Expected Maximum Velocity (Vmax)',
        labelZh: '预期最大反应速率 (Vmax)',
        hintEn: 'Expected Vmax > 0',
        hintZh: '预期最大速率 Vmax',
        type: 'number',
        defaultValue: 100,
        min: 0.1,
        step: 5,
      },
      {
        key: 'km',
        labelEn: 'Expected Michaelis Constant (Km)',
        labelZh: '预期米氏常数 (Km)',
        hintEn: 'Substrate concentration at 0.5 * Vmax',
        hintZh: '达半数最大速率时的底物浓度',
        type: 'number',
        defaultValue: 15,
        min: 0.01,
        step: 1,
      },
      {
        key: 'sigmaError',
        labelEn: 'Assay Residual Error SD (σ)',
        labelZh: '实验测量残差标准差 (σ)',
        hintEn: 'Homoscedastic measurement noise SD',
        hintZh: '反应速率测定的随机误差标准差',
        type: 'number',
        defaultValue: 6,
        min: 0.01,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'relHalfWidth',
        labelEn: 'Target Relative CI Half-Width (h_rel, e.g. 0.20 = ±20%)',
        labelZh: '目标相对置信半宽（如 0.20 表示参数 ±20% 精度）',
        hintEn: 'Desired CI half-width as fraction of true Km or Vmax',
        hintZh: '置信区间半宽占参数真值的最大比例（如 0.20）',
        type: 'number',
        defaultValue: 0.2,
        min: 0.02,
        max: 1.0,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'kPoints',
        labelEn: 'Number of Concentration Levels (k)',
        labelZh: '底物浓度梯度点数 (k)',
        hintEn: 'Distinct concentrations (≥ 2)',
        hintZh: '浓度水平个数（至少 2 个，常规实验常设 6~8 个）',
        type: 'number',
        defaultValue: 6,
        min: 2,
        max: 30,
        step: 1,
        visibleWhen: (v) => String(v.designGrid ?? 'equispaced') === 'equispaced',
      },
      {
        key: 'xMin',
        labelEn: 'Minimum Substrate Concentration (Xmin)',
        labelZh: '最低非零底物浓度 (Xmin)',
        hintEn: 'Lowest positive concentration',
        hintZh: '最低测定浓度（推荐涵盖 0.2*Km 以下）',
        type: 'number',
        defaultValue: 2.5,
        min: 0.001,
        step: 0.5,
        visibleWhen: (v) => String(v.designGrid ?? 'equispaced') === 'equispaced',
      },
      {
        key: 'xMax',
        labelEn: 'Maximum Substrate Concentration (Xmax)',
        labelZh: '最高底物浓度 (Xmax)',
        hintEn: 'Highest concentration (ideally ≥ 3 * Km)',
        hintZh: '最高饱和区浓度（推荐 ≥ 3~5 倍 Km）',
        type: 'number',
        defaultValue: 60,
        min: 0.01,
        step: 5,
      },
    ],
    evaluatePower: (nTotal, params) => {
      const alpha = Number(params.alpha ?? 0.05);
      const targetParam = String(params.targetParam ?? 'km');
      const designGrid = String(params.designGrid ?? 'equispaced');
      const vmax = Math.max(1e-6, Number(params.vmax ?? 100));
      const km = Math.max(1e-6, Number(params.km ?? 15));
      const sigma = Math.max(1e-6, Number(params.sigmaError ?? 6));
      const hRel = Math.max(0.005, Number(params.relHalfWidth ?? 0.2));
      const xMax = Math.max(km * 0.2, Number(params.xMax ?? 60));

      const xs: number[] = [];
      if (designGrid === 'd_optimal') {
        xs.push((km * xMax) / (2 * km + xMax), xMax);
      } else {
        const kPts = Math.max(2, Math.round(Number(params.kPoints ?? 6)));
        const xMin = Math.min(xMax * 0.9, Math.max(1e-6, Number(params.xMin ?? 2.5)));
        for (let j = 0; j < kPts; j++) {
          xs.push(xMin + ((xMax - xMin) * j) / (kPts - 1));
        }
      }

      let i11 = 0;
      let i22 = 0;
      let i12 = 0;
      for (const x of xs) {
        const g1 = x / (km + x);
        const g2 = -(vmax * x) / Math.pow(km + x, 2);
        i11 += g1 * g1;
        i22 += g2 * g2;
        i12 += g1 * g2;
      }
      i11 /= xs.length;
      i22 /= xs.length;
      i12 /= xs.length;

      const det = Math.max(1e-15, i11 * i22 - i12 * i12);
      const cTheta = targetParam === 'km' ? i11 / det : i22 / det;
      const thetaTrue = targetParam === 'km' ? km : vmax;

      const df = Math.max(1, nTotal - 2);
      const tCrit = studentTQuantile(1 - 0.5 * alpha, df);
      const seTheta = sigma * Math.sqrt(cTheta / nTotal);
      const expectedRelHalfWidth = (tCrit * seTheta) / thetaTrue;

      const chiBound = (df * nTotal * Math.pow(hRel * thetaTrue, 2)) / (tCrit * tCrit * sigma * sigma * cTheta);
      const power = Math.min(1, Math.max(0, chiSquareCdf(chiBound, df)));

      return {
        power,
        n1: nTotal,
        totalN: nTotal,
        effectSize: hRel,
        effectLabelEn: `Target Relative CI Half-Width on ${targetParam === 'km' ? 'Km' : 'Vmax'}`,
        effectLabelZh: `${targetParam === 'km' ? 'Km' : 'Vmax'} 目标相对置信半宽`,
        extraMetrics: {
          expectedRelHalfWidthPct: Number((expectedRelHalfWidth * 100).toFixed(2)),
          asymptoticSE: Number(seTheta.toFixed(4)),
          dOptimalLowX: Number(((km * xMax) / (2 * km + xMax)).toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const pName = String(p.targetParam ?? 'km') === 'km' ? 'Km' : 'Vmax';
      if (lang === 'zh') {
        return `针对 Michaelis-Menten 米氏动力学非线性回归模型（假定 Vmax = ${p.vmax}，Km = ${p.km}，残差 SD σ = ${p.sigmaError}），采用${p.designGrid === 'd_optimal' ? ' Dette-Wong 局部 D-最优双浓度点' : ` [${p.xMin}, ${p.xMax}] 区间 ${p.kPoints} 浓度梯度`}设计，共进行 N = ${row.totalN} 次独立测定，可确保 ${pName} 的 ${(100 * (1 - row.alpha)).toFixed(0)}% 置信区间相对半宽不超过 ±${(row.effectSize * 100).toFixed(1)}% 的保证把握度达到 ${(row.achievedPower * 100).toFixed(2)}%（期望相对半宽 ±${row.extraMetrics?.expectedRelHalfWidthPct}%）。`;
      }
      return `For a Michaelis-Menten nonlinear kinetic assay (Vmax = ${p.vmax}, Km = ${p.km}, error SD σ = ${p.sigmaError}) under an ${p.designGrid === 'd_optimal' ? 'exact Dette-Wong D-optimal 2-concentration' : `equispaced ${p.kPoints}-concentration [${p.xMin}, ${p.xMax}]`} design, N = ${row.totalN} total measurements provide ${(row.achievedPower * 100).toFixed(2)}% assurance that the ${(100 * (1 - row.alpha)).toFixed(0)}% CI relative half-width on ${pName} does not exceed ±${(row.effectSize * 100).toFixed(1)}% (expected half-width ±${row.extraMetrics?.expectedRelHalfWidthPct}%).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      return `# R Verification: Michaelis-Menten 2x2 Fisher Information Precision
Vmax <- ${p.vmax}; Km <- ${p.km}; sigma <- ${p.sigmaError}; N <- ${row.totalN}
xs <- ${p.designGrid === 'd_optimal' ? `c(Km * ${p.xMax} / (2 * Km + ${p.xMax}), ${p.xMax})` : `seq(${p.xMin}, ${p.xMax}, length.out = ${p.kPoints})`}
J <- cbind(xs / (Km + xs), -Vmax * xs / (Km + xs)^2)
FIM_per_obs <- crossprod(J) / length(xs)
cov_theta <- (sigma^2 / N) * solve(FIM_per_obs)
se_km <- sqrt(cov_theta[2, 2]); se_vmax <- sqrt(cov_theta[1, 1])
cat("SE(Vmax):", round(se_vmax, 4), "| SE(Km):", round(se_km, 4), "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      return `# Python Verification: Michaelis-Menten 2x2 Fisher Information Matrix
import numpy as np

Vmax, Km, sigma, N = ${p.vmax}, ${p.km}, ${p.sigmaError}, ${row.totalN}
xs = np.array(${p.designGrid === 'd_optimal' ? `[Km * ${p.xMax} / (2 * Km + ${p.xMax}), ${p.xMax}]` : `np.linspace(${p.xMin}, ${p.xMax}, ${p.kPoints})`})
J = np.column_stack([xs / (Km + xs), -Vmax * xs / (Km + xs)**2])
fim = (J.T @ J) / len(xs)
cov = (sigma**2 / N) * np.linalg.inv(fim)
print(f"SE(Vmax) = {np.sqrt(cov[0,0]):.4f}, SE(Km) = {np.sqrt(cov[1,1]):.4f}")`;
    },
    references: [
      {
        authors: 'Dette H, Wong WK',
        year: 1999,
        title: 'E-optimal designs for the Michaelis-Menten model',
        journal: 'Statistics & Probability Letters 44(4):405-408',
      },
      {
        authors: 'Bates DM, Watts DG',
        year: 1988,
        title: 'Nonlinear Regression Analysis and Its Applications',
        journal: 'John Wiley & Sons, New York',
      },
    ],
  },
  {
    id: 'single-case-abk-design',
    categoryId: 'specialized-omics-pk',
    nameEn: 'Single-Case & N-of-1 (AB)^K Phase-Reversal Design with AR(1) Autocorrelation',
    nameZh: '单病例 / N-of-1 (AB)^K 多周期交替设计与自相关时间序列（Rochon 1990）',
    summaryEn:
      'Exact Toeplitz AR(1) serial-correlation contrast variance across 2K alternating baseline (A) and treatment (B) phases of m repeated timepoints per phase.',
    summaryZh:
      '针对罕见病单病例实验设计（SCED）与个体化医疗 N-of-1 (AB)^K 交替撤药/给药试验，精确计算含一阶自回归序列自相关 AR(1) 系数 φ 的 Toeplitz 协方差对比度与检验把握度（Rochon 1990）。',
    formulaLatex:
      '\\text{Var}(\\hat{\\Delta}) = \\frac{\\sigma^2}{J (K m)^2} \\left[ 2K S_0(m,\\phi) + 2\\sum_{d=1}^{2K-1}(2K-d)(-1)^d S_d(m,\\phi) \\right]',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'meanDiff',
    effectSearchBounds: () => [0.05, 50],
    minN1: 2,
    parameters: [
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.05 two-sided or 0.025 one-sided',
        hintZh: '双侧常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.5,
        step: 0.005,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Desired power (e.g. 0.80)',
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
        key: 'n1',
        labelEn: 'Observations per Phase (m)',
        labelZh: '每个阶段内连续测量次数 (m)',
        hintEn: 'Repeated measurements within each single A or B phase',
        hintZh: '单个 A 期或 B 期内的时间序列观测点数（总观测次数 = 2·K·m·J）',
        type: 'number',
        defaultValue: 8,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'kPairs',
        labelEn: 'Number of AB Phase Pairs (K in (AB)^K)',
        labelZh: 'AB 交替循环轮数 K（共 2K 个阶段）',
        hintEn: 'e.g. K=2 for ABAB, K=3 for ABABAB',
        hintZh: '如 K=2 对应 ABAB 四阶段，K=3 对应 ABABAB 六阶段',
        type: 'number',
        defaultValue: 3,
        min: 1,
        max: 20,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'nSubjects',
        labelEn: 'Number of Replicated N-of-1 Patients (J; 1 = Single-Case)',
        labelZh: '参与 N-of-1 序列的受试者例数 J（J=1 即单病例设计）',
        hintEn: '1 for a pure single-case design, >1 for aggregated N-of-1 series',
        hintZh: '1 为经典单病例研究；>1 为多例汇总 N-of-1 试验',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 200,
        step: 1,
      },
      {
        key: 'meanDiff',
        labelEn: 'Treatment Phase Shift (Δ = μB - μA)',
        labelZh: 'B 期较 A 期的疗效均值变化 (Δ)',
        hintEn: 'Expected level change between A and B phases',
        hintZh: '干预阶段与基线阶段的水平变化差值',
        type: 'number',
        defaultValue: 1.2,
        min: 0.05,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'sdError',
        labelEn: 'Within-Subject Innovation/Marginal SD (σ)',
        labelZh: '个体内随机波动标准差 (σ)',
        hintEn: 'Marginal time-series SD',
        hintZh: '时间序列边缘标准差',
        type: 'number',
        defaultValue: 1.0,
        min: 0.01,
        step: 0.1,
      },
      {
        key: 'ar1Phi',
        labelEn: 'Lag-1 Serial Autocorrelation (φ)',
        labelZh: '一阶滞后序列自相关系数 (φ)',
        hintEn: '0 = independent, 0.2 to 0.5 typical behavioral/clinical autocorrelation',
        hintZh: '相邻时间点观测值的自相关系数（常在 0.1 ~ 0.5 之间）',
        type: 'number',
        defaultValue: 0.3,
        min: -0.5,
        max: 0.9,
        step: 0.05,
        allowGrid: true,
      },
    ],
    evaluatePower: (mPerPhase, params) => {
      const alpha = Number(params.alpha ?? 0.05);
      const kPairs = Math.max(1, Math.round(Number(params.kPairs ?? 3)));
      const nSubjects = Math.max(1, Math.round(Number(params.nSubjects ?? 1)));
      const delta = Math.abs(Number(params.meanDiff ?? 1.2));
      const sigma = Math.max(1e-6, Number(params.sdError ?? 1.0));
      const phi = Math.min(0.95, Math.max(-0.8, Number(params.ar1Phi ?? 0.3)));

      const totalTimepointsPerSubj = 2 * kPairs * mPerPhase;
      const totalObs = totalTimepointsPerSubj * nSubjects;
      const varDelta = computeAbkAr1Variance(kPairs, mPerPhase, phi, sigma, nSubjects);
      const seDelta = Math.sqrt(varDelta);

      const effFactor = (1 - phi) / (1 + Math.max(-0.9, phi));
      const df = Math.max(2, (totalObs - 2 * nSubjects) * Math.min(1.5, Math.max(0.15, effFactor)));
      const ncp = delta / seDelta;
      const tCrit = studentTQuantile(1 - 0.5 * alpha, df);
      const power = Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp)));

      return {
        power,
        n1: mPerPhase,
        totalN: totalObs,
        effectSize: Number((delta / sigma).toFixed(4)),
        effectLabelEn: 'Standardized Level Shift (Δ / σ)',
        effectLabelZh: '标准化阶段变化效应 (Δ / σ)',
        extraMetrics: {
          totalTimepointsPerSubject: totalTimepointsPerSubj,
          contrastSE: Number(seDelta.toFixed(4)),
          effectiveDf: Number(df.toFixed(1)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      if (lang === 'zh') {
        return `采用 Rochon (1990) 含 AR(1) 序列自相关的 (AB)^${p.kPairs} 交替阶段设计（受试者数 J = ${p.nSubjects}，自相关系数 φ = ${p.ar1Phi}，双侧 α = ${row.alpha}），当干预变化 Δ = ${p.meanDiff}、标准差 σ = ${p.sdError} 时，每个单阶段连续采集 m = ${row.n1} 个时间点（每例受试者共 ${2 * Number(p.kPairs)} × ${row.n1} = ${row.extraMetrics?.totalTimepointsPerSubject} 次测量，总观测数 N = ${row.totalN}），可提供 ${(row.achievedPower * 100).toFixed(2)}% 的检验把握度。`;
      }
      return `For an (AB)^${p.kPairs} phase-reversal design across J = ${p.nSubjects} subject(s) with AR(1) serial autocorrelation φ = ${p.ar1Phi} (Rochon 1990), detecting a phase shift Δ = ${p.meanDiff} (SD σ = ${p.sdError}) at two-sided α = ${row.alpha} with m = ${row.n1} observations per phase (${row.extraMetrics?.totalTimepointsPerSubject} measurements per subject; total observations = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      return `# R Verification: (AB)^K Single-Case / N-of-1 Design with Exact AR(1) Toeplitz Covariance
K <- ${p.kPairs}; m <- ${row.n1}; J <- ${p.nSubjects}; phi <- ${p.ar1Phi}
delta <- ${p.meanDiff}; sigma <- ${p.sdError}; alpha <- ${row.alpha}
T_len <- 2 * K * m
idx <- 0:(T_len - 1)
Sigma <- sigma^2 * (phi ^ abs(outer(idx, idx, "-")))
c_vec <- ((-1) ^ floor(idx / m)) / (K * m)
se_delta <- sqrt(as.numeric(t(c_vec) %*% Sigma %*% c_vec) / J)
df_eff <- max(2, (T_len * J - 2 * J) * min(1.5, (1 - phi)/(1 + phi)))
t_crit <- qt(1 - alpha/2, df = df_eff)
power <- 1 - pt(t_crit, df = df_eff, ncp = delta/se_delta) + pt(-t_crit, df = df_eff, ncp = delta/se_delta)
cat("Exact AR(1) SE:", round(se_delta, 4), "| Power:", round(power, 5), "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      return `# Python Verification: (AB)^K Single-Case Design with Exact AR(1) Toeplitz Matrix
import numpy as np
from scipy.stats import t, nct

K, m, J, phi = ${p.kPairs}, ${row.n1}, ${p.nSubjects}, ${p.ar1Phi}
delta, sigma, alpha = ${p.meanDiff}, ${p.sdError}, ${row.alpha}
T_len = 2 * K * m
idx = np.arange(T_len)
Sigma = (sigma**2) * (phi ** np.abs(idx[:, None] - idx[None, :]))
c_vec = ((-1.0) ** (idx // m)) / (K * m)
se = np.sqrt(float(c_vec @ Sigma @ c_vec) / J)
df_eff = max(2.0, (T_len * J - 2 * J) * min(1.5, (1 - phi) / (1 + phi)))
tc = t.ppf(1 - alpha / 2, df_eff)
print("Exact AR(1) Power:", round(float(nct.sf(tc, df_eff, delta / se) + nct.cdf(-tc, df_eff, delta / se)), 5))`;
    },
    references: [
      {
        authors: 'Rochon J',
        year: 1990,
        title: 'A statistical model for the "N-of-1" study',
        journal: 'Journal of Clinical Epidemiology 43(5):499-508',
      },
      {
        authors: 'Shadish WR, Kyse EN, Rindskopf DM',
        year: 2013,
        title: 'Analyzing data from single-case designs using multilevel models',
        journal: 'Behavior Research Methods 45:385-405',
      },
    ],
  },
  {
    id: 'intervals-tolerance-exponential-pilot',
    categoryId: 'tolerance-intervals',
    crossCategories: ['exponential-cis', 'pilot-studies'],
    nameEn: 'Tolerance/Reference Intervals (Howe & CLSI EP28), Exponential Reliability CIs & Pilot SD Bounds',
    nameZh: '正态与非参数容忍/参考区间 (Howe / Wilks CLSI)、指数寿命置信区间与先导试验样本量',
    summaryEn:
      'Unified exact interval & pilot design engine: (1) Normal Howe-Guenther tolerance intervals, (2) Wilks / CLSI EP28-A3c distribution-free reference intervals, (3) Exponential lifetime exact χ² CIs, and (4) Browne/Julious/Whitehead pilot variance bounds.',
    summaryZh:
      '精确区间估计与先导研究一体化算子：(1) 正态总体 Howe-Guenther 容忍区间；(2) Wilks / CLSI EP28-A3c 检验医学非参数参考值范围；(3) 指数分布寿命与可靠度精确 χ² 区间；(4) 先导预试验方差上界法（Browne 1995 / Whitehead 2016）。',
    formulaLatex:
      '\\gamma_{\\text{Wilks}}(N) = 1 - I_P(N - 2r + 1, 2r), \\quad k_{\\text{Howe}} = z_{(1+P)/2}\\sqrt{\\frac{(N-1)(1+1/N)}{\\chi^2_{N-1, \\alpha}}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'intervalMode',
        labelEn: 'Interval / Pilot Study Module',
        labelZh: '区间估计 / 先导试验计算模式',
        hintEn: 'Select Normal Tolerance, Nonparametric Wilks/CLSI, Exponential Lifetime CI, or Pilot Variance Study',
        hintZh: '选择正态容忍区间、非参数容忍/医学参考区间、指数分布寿命区间或先导预试验',
        type: 'select',
        defaultValue: 'nonparametric_wilks',
        options: [
          { value: 'nonparametric_wilks', labelEn: 'Nonparametric Tolerance / CLSI Reference Interval (Wilks Order Statistics)', labelZh: '非参数容忍区间 / CLSI 检验医学参考值范围（Wilks 次序统计量精确法）' },
          { value: 'normal_tolerance', labelEn: 'Normal Tolerance Interval (Howe k-Factor & Guenther Over-Coverage Control)', labelZh: '正态分布容忍区间（Howe k 因子与 Guenther 过覆盖精度控制）' },
          { value: 'exponential_lifetime', labelEn: 'Exponential Mean Lifetime & Hazard Exact Chi-Square CI', labelZh: '指数分布平均寿命与失效率精确 χ² 置信区间' },
          { value: 'pilot_variance_bound', labelEn: 'Pilot Study Sample Size for SD Precision & Upper Bound (Browne 1995 / Whitehead 2016)', labelZh: '先导预试验标准差精度与置信上限规则（Browne 1995 / Whitehead 2016）' },
        ],
      },
      {
        key: 'alpha',
        labelEn: '1 - Confidence Level (α, e.g. 0.05 for 95% Confidence)',
        labelZh: '区间置信风险 α（如 0.05 对应 95% 置信度）',
        hintEn: '1 - γ confidence level on the interval',
        hintZh: '置信度 γ = 1 - α（如 0.05 或 0.10）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.25,
        step: 0.01,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') !== 'nonparametric_wilks',
      },
      {
        key: 'power',
        labelEn: 'Target Confidence / Precision Assurance (1 - β or γ)',
        labelZh: '目标置信保证概率 / 精度把握度 (1 - β 或 γ)',
        hintEn: '0.95 for Wilks 95% confidence; 0.80/0.90 for precision assurance',
        hintZh: '非参数容忍区间填目标置信度（如 0.95 或 0.90）；其余模式填精度把握度（如 0.80）',
        type: 'number',
        defaultValue: 0.95,
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N; or n_pilot per arm for Pilot Study)',
        labelZh: '样本量（区间估计为总例数 N；先导试验为单组例数 n_pilot）',
        hintEn: 'Subjects/units count',
        hintZh: '受试者或寿命测试单元数',
        type: 'number',
        defaultValue: 93,
        min: 5,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'coverageProp',
        labelEn: 'Population Coverage Content (P, e.g. 0.95 for Central 95% Reference Limits)',
        labelZh: '总体覆盖比例 P（如 0.95 对应中心 95% 参考值范围）',
        hintEn: 'Proportion of population covered by interval (0.90, 0.95, 0.99)',
        hintZh: '容忍/参考区间需覆盖的目标总体比例（医学参考范围常取 0.95）',
        type: 'number',
        defaultValue: 0.95,
        min: 0.5,
        max: 0.999,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => {
          const m = String(v.intervalMode ?? 'nonparametric_wilks');
          return m === 'nonparametric_wilks' || m === 'normal_tolerance';
        },
      },
      {
        key: 'trimOrderR',
        labelEn: 'Symmetric Order-Statistic Depth r ([X_(r), X_(N-r+1)], r=1 Extremes)',
        labelZh: '对称次序统计量阶数 r（r=1 取极值 [X_(1), X_(N)]；r=2 剔除两端极值）',
        hintEn: 'r = 1 uses sample min/max; r = 2 or 3 trims extreme outliers',
        hintZh: 'r=1 使用样本最小/最大值；r=2 或 3 可稳健抵御极端离群值',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 10,
        step: 1,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'nonparametric_wilks',
      },
      {
        key: 'overCoverageMargin',
        labelEn: 'Maximum Allowable Over-Coverage Margin (δP = P* - P)',
        labelZh: '允许的最大过覆盖裕度 δP（控制区间不过宽，P* = P + δP）',
        hintEn: 'e.g. 0.03 when P=0.95 controls P(coverage > 0.98) ≤ 1 - power',
        hintZh: '如 P=0.95, δP=0.03 表示限制真实覆盖率超过 98% 的过宽风险',
        type: 'number',
        defaultValue: 0.03,
        min: 0.005,
        max: 0.2,
        step: 0.005,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'normal_tolerance',
      },
      {
        key: 'failureProp',
        labelEn: 'Expected Uncensored Failure Proportion (π_d = d / N)',
        labelZh: '预期失效/事件发生比例 (π_d = d / N)',
        hintEn: '1.0 for uncensored Type II test; < 1.0 for time-truncated censored test',
        hintZh: '1.0 表示全部观测到失效；删失试验填写预期事件率',
        type: 'number',
        defaultValue: 1.0,
        min: 0.05,
        max: 1.0,
        step: 0.05,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'exponential_lifetime',
      },
      {
        key: 'expRelHalfWidth',
        labelEn: 'Target Relative CI Half-Width on Mean Lifetime θ',
        labelZh: '平均寿命 θ 的目标相对置信半宽（如 0.30 = ±30%）',
        hintEn: 'Half-width divided by true mean lifetime θ',
        hintZh: '精确 χ² 置信区间半宽与真实平均寿命的比值上限',
        type: 'number',
        defaultValue: 0.3,
        min: 0.05,
        max: 1.5,
        step: 0.05,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'exponential_lifetime',
      },
      {
        key: 'pilotSdTol',
        labelEn: 'Pilot Relative SD Estimation Tolerance (±ε_SD, e.g. 0.20 = ±20%)',
        labelZh: '先导预试验标准差相对估计容差（如 0.20 表示 |S - σ|/σ ≤ 20%）',
        hintEn: 'Acceptable relative error on pilot SD estimate',
        hintZh: '预试验样本标准差偏离总体真标准差的最大允许相对误差',
        type: 'number',
        defaultValue: 0.2,
        min: 0.05,
        max: 0.6,
        step: 0.05,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'pilot_variance_bound',
      },
      {
        key: 'mainEffectD',
        labelEn: 'Planned Main-Trial Standardized Effect (Cohen d)',
        labelZh: '后续正式主试验预期效应量 (Cohen d，用于 Whitehead 总样本量优化)',
        hintEn: '0.2 small, 0.5 medium, 0.8 large',
        hintZh: '用于同时给出 Whitehead (2016) 推荐预试验规模参考',
        type: 'number',
        defaultValue: 0.5,
        min: 0.1,
        max: 2.0,
        step: 0.05,
        visibleWhen: (v) => String(v.intervalMode ?? 'nonparametric_wilks') === 'pilot_variance_bound',
      },
    ],
    evaluatePower: (nVal, params) => {
      const mode = String(params.intervalMode ?? 'nonparametric_wilks');
      const alpha = Number(params.alpha ?? 0.05);

      if (mode === 'nonparametric_wilks') {
        const P = Math.min(0.9995, Math.max(0.5, Number(params.coverageProp ?? 0.95)));
        const r = Math.max(1, Math.round(Number(params.trimOrderR ?? 1)));
        if (nVal < 2 * r + 1) {
          return {
            power: 0,
            n1: nVal,
            totalN: nVal,
            effectSize: P,
            effectLabelEn: 'Population Coverage Content P',
            effectLabelZh: '总体覆盖比例 P',
          };
        }
        const confAchieved = Math.min(1, Math.max(0, 1 - regIncompleteBeta(P, nVal - 2 * r + 1, 2 * r)));
        return {
          power: confAchieved,
          n1: nVal,
          totalN: nVal,
          effectSize: P,
          effectLabelEn: 'Population Coverage Content P',
          effectLabelZh: '总体覆盖比例 P',
          extraMetrics: {
            lowerOrderRank: r,
            upperOrderRank: nVal - r + 1,
            achievedConfidencePct: Number((confAchieved * 100).toFixed(2)),
          },
        };
      }

      if (mode === 'normal_tolerance') {
        const P = Math.min(0.995, Math.max(0.5, Number(params.coverageProp ?? 0.95)));
        const margin = Math.max(0.002, Number(params.overCoverageMargin ?? 0.03));
        const pStar = Math.min(0.9999, P + margin);
        const df = Math.max(1, nVal - 1);
        const zP = normalQuantile(0.5 * (1 + P));
        const zStar = normalQuantile(0.5 * (1 + pStar));
        const chiAlpha = chiSquareQuantile(alpha, df);
        const kHowe = zP * Math.sqrt((df * (1 + 1 / nVal)) / Math.max(1e-12, chiAlpha));
        const power = Math.min(1, Math.max(0, chiSquareCdf(chiAlpha * Math.pow(zStar / zP, 2), df)));
        return {
          power,
          n1: nVal,
          totalN: nVal,
          effectSize: Number(kHowe.toFixed(4)),
          effectLabelEn: 'Howe Tolerance Factor k2',
          effectLabelZh: 'Howe 正态容忍因子 k2',
          extraMetrics: {
            howeKFactor: Number(kHowe.toFixed(4)),
            targetCoverageP: P,
            overCoverageCapPStar: Number(pStar.toFixed(4)),
          },
        };
      }

      if (mode === 'exponential_lifetime') {
        const piD = Math.min(1, Math.max(0.05, Number(params.failureProp ?? 1.0)));
        const hTarget = Math.max(0.02, Number(params.expRelHalfWidth ?? 0.3));
        const dEvents = Math.max(1, Math.floor(nVal * piD));
        const df2 = 2 * dEvents;
        const chiLo = chiSquareQuantile(0.5 * alpha, df2);
        const chiHi = chiSquareQuantile(1 - 0.5 * alpha, df2);
        const hFactor = 0.5 * (df2 / Math.max(1e-12, chiLo) - df2 / chiHi);
        const power = Math.min(1, Math.max(0, chiSquareCdf((df2 * hTarget) / Math.max(1e-12, hFactor), df2)));
        return {
          power,
          n1: nVal,
          totalN: nVal,
          effectSize: hTarget,
          effectLabelEn: 'Target Relative Lifetime CI Half-Width',
          effectLabelZh: '平均寿命目标相对置信半宽',
          extraMetrics: {
            expectedFailuresD: dEvents,
            ciUpperToLowerRatio: Number((chiHi / Math.max(1e-12, chiLo)).toFixed(3)),
            normalizedHalfWidthFactor: Number(hFactor.toFixed(3)),
          },
        };
      }

      // Mode D: Pilot Study Variance Precision & Browne (1995) Upper Bound
      const eps = Math.min(0.8, Math.max(0.02, Number(params.pilotSdTol ?? 0.2)));
      const dMain = Math.max(0.1, Number(params.mainEffectD ?? 0.5));
      const nArm = Math.max(3, nVal);
      const df = 2 * nArm - 2;
      const power = Math.min(
        1,
        Math.max(0, chiSquareCdf(df * Math.pow(1 + eps, 2), df) - chiSquareCdf(df * Math.pow(1 - eps, 2), df))
      );
      const browneUcl80 = Math.sqrt(df / chiSquareQuantile(0.2, df));
      const whiteheadArm = dMain <= 0.15 ? 75 : dMain <= 0.35 ? 25 : dMain <= 0.7 ? 15 : 10;
      return {
        power,
        n1: nArm,
        n2: nArm,
        totalN: 2 * nArm,
        effectSize: eps,
        effectLabelEn: 'Pilot SD Relative Precision (±ε)',
        effectLabelZh: '预试验 SD 相对误差容差 (±ε)',
        extraMetrics: {
          browne80UclSdMultiplier: Number(browneUcl80.toFixed(3)),
          whitehead2016RecommendedPerArm: whiteheadArm,
          pilotDegreesOfFreedom: df,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const mode = String(p.intervalMode ?? 'nonparametric_wilks');
      if (lang === 'zh') {
        if (mode === 'nonparametric_wilks') {
          return `依据 Wilks (1941) / CLSI EP28-A3c 无分布假设次序统计量容忍/医学参考区间理论，取第 r = ${p.trimOrderR} 与第 ${row.totalN - Number(p.trimOrderR) + 1} 次序统计量构建参考限，入组 N = ${row.totalN} 例健康参考个体，可以 ${(row.achievedPower * 100).toFixed(2)}% 的精确置信度覆盖至少 ${(Number(p.coverageProp) * 100).toFixed(1)}% 的目标总体。`;
        }
        if (mode === 'normal_tolerance') {
          return `采用 Howe (1969) 与 Guenther (1977) 正态容忍区间法（置信度 ${(100 * (1 - row.alpha)).toFixed(0)}%，目标覆盖率 P = ${p.coverageProp}，过覆盖上限 P* = ${row.extraMetrics?.overCoverageCapPStar}），样本量 N = ${row.totalN} 例时容忍因子 k2 = ${row.extraMetrics?.howeKFactor}，控制过覆盖风险的精度把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
        }
        if (mode === 'exponential_lifetime') {
          return `采用指数分布寿命精确 χ²(2d) 置信区间公式（事件率 π_d = ${p.failureProp}，预期失效数 d = ${row.extraMetrics?.expectedFailuresD}），测试总单元数 N = ${row.totalN} 时，${(100 * (1 - row.alpha)).toFixed(0)}% 置信区间相对半宽不超过 ±${(row.effectSize * 100).toFixed(0)}% 的容忍把握度达 ${(row.achievedPower * 100).toFixed(2)}%（区间上下限比值 = ${row.extraMetrics?.ciUpperToLowerRatio}）。`;
        }
        return `依据先导预试验方差精度与 Browne (1995) 置信上界设计准则，两臂预试验每组入组 n = ${row.n1} 例（合计 N = ${row.totalN} 例，自由度 df = ${row.extraMetrics?.pilotDegreesOfFreedom}），样本标准差落在真实 σ ±${(row.effectSize * 100).toFixed(0)}% 范围内的把握度为 ${(row.achievedPower * 100).toFixed(2)}%（Browne 80% 单侧标准差膨胀系数 = ${row.extraMetrics?.browne80UclSdMultiplier}；Whitehead 2016 针对主试验 d=${p.mainEffectD} 推荐单组 ${row.extraMetrics?.whitehead2016RecommendedPerArm} 例）。`;
      }
      if (mode === 'nonparametric_wilks') {
        return `Using Wilks's (1941) / CLSI EP28-A3c distribution-free order-statistic reference interval [X_(${p.trimOrderR}), X_(${row.totalN - Number(p.trimOrderR) + 1})], a sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% exact confidence of covering at least ${(Number(p.coverageProp) * 100).toFixed(1)}% of the reference population.`;
      }
      if (mode === 'normal_tolerance') {
        return `Using Howe's (1969) and Guenther's (1977) Normal tolerance interval at ${(100 * (1 - row.alpha)).toFixed(0)}% confidence for central content P = ${p.coverageProp} (over-coverage cap P* = ${row.extraMetrics?.overCoverageCapPStar}), N = ${row.totalN} yields factor k2 = ${row.extraMetrics?.howeKFactor} with ${(row.achievedPower * 100).toFixed(2)}% precision power.`;
      }
      if (mode === 'exponential_lifetime') {
        return `For an Exponential lifetime exact χ²(2d) confidence interval with failure proportion ${p.failureProp} (d = ${row.extraMetrics?.expectedFailuresD} events), N = ${row.totalN} units provide ${(row.achievedPower * 100).toFixed(2)}% tolerance probability of achieving relative half-width ≤ ±${(row.effectSize * 100).toFixed(0)}%.`;
      }
      return `For a two-arm pilot study (Browne 1995 / Julious 2005 / Whitehead 2016), n = ${row.n1} per arm (total N = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% probability of estimating SD within ±${(row.effectSize * 100).toFixed(0)}% (80% UCL SD multiplier = ${row.extraMetrics?.browne80UclSdMultiplier}).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const mode = String(p.intervalMode ?? 'nonparametric_wilks');
      if (mode === 'nonparametric_wilks') {
        return `# R Verification: Wilks (1941) / CLSI Nonparametric Tolerance & Reference Interval
N <- ${row.totalN}; P <- ${p.coverageProp}; r <- ${p.trimOrderR}
conf_exact <- 1 - pbeta(P, shape1 = N - 2*r + 1, shape2 = 2*r)
cat("Exact Wilks Confidence:", round(conf_exact, 5), "using ranks [", r, ",", N - r + 1, "]\\n")`;
      }
      return `# R Verification: Interval / Pilot Chi-Square Precision (${mode})
N <- ${row.totalN}; alpha <- ${row.alpha}
df <- ${mode === 'pilot_variance_bound' ? 2 * row.n1 - 2 : row.totalN - 1}
cat("Evaluated N =", N, "| Achieved Assurance =", ${row.achievedPower.toFixed(5)}, "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const mode = String(p.intervalMode ?? 'nonparametric_wilks');
      if (mode === 'nonparametric_wilks') {
        return `# Python Verification: Wilks (1941) / CLSI Nonparametric Reference Interval
from scipy.stats import beta

N, P, r = ${row.totalN}, ${p.coverageProp}, ${p.trimOrderR}
conf = 1.0 - beta.cdf(P, N - 2*r + 1, 2*r)
print(f"Exact Wilks Confidence: {conf:.5f} for order statistics [{r}, {N - r + 1}]")`;
      }
      return `# Python Verification: Interval / Pilot Chi-Square Precision (${mode})
print("Evaluated N =", ${row.totalN}, "| Achieved Assurance =", ${row.achievedPower.toFixed(5)})`;
    },
    references: [
      {
        authors: 'Howe WG',
        year: 1969,
        title: 'Two-sided tolerance limits for normal populations—some improvements',
        journal: 'Journal of the American Statistical Association 64(326):610-620',
      },
      {
        authors: 'Wilks SS; CLSI EP28-A3c',
        year: 2010,
        title: 'Defining, Establishing, and Verifying Reference Intervals in the Clinical Laboratory (3rd Ed.)',
        journal: 'Clinical and Laboratory Standards Institute / Annals of Mathematical Statistics 12:91-96',
      },
      {
        authors: 'Browne RH; Whitehead AL, Julious SA, Cooper CL, Campbell MJ',
        year: 2016,
        title: 'Estimating the sample size for a pilot randomised trial to minimise the overall trial sample size',
        journal: 'Statistical Methods in Medical Research 25(3):1057-1073',
      },
    ],
  },
  {
    id: 'doe-factorial-and-randomization',
    categoryId: 'doe-and-tools',
    nameEn: '2^(k-p) Full/Fractional Factorial Design of Experiments (DOE) & Block ANOVA',
    nameZh: '2^(k-p) 全析因 / 部分析因实验设计（DOE）与区组方差分析样本量',
    summaryEn:
      'Exact Non-Central F power and replicate sizing for 2^(k-p) two-level full and fractional factorial designs with blocking, center points, and resolution diagnostics.',
    summaryZh:
      '针对工业工程、制剂工艺开发（QbD）与多因素生物医学析因实验，精确计算含区组效应与中心点的 2^(k-p) 全析因/部分析因设计主效应与二阶交互效应非中心 F 检验所需重复次数与总运行数。',
    formulaLatex:
      'C = 2^{k-p}, \\quad N = C \\cdot r + n_c, \\quad F \\sim F_{\\nu_1, \\nu_2}\\!\\left(\\lambda = C \\cdot r \\cdot f^2\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'cohenF',
    effectSearchBounds: () => [0.02, 3.0],
    minN1: 1,
    parameters: [
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: 'Type I error per tested factor/contrast',
        hintZh: '显著性水准（常取 0.05）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.5,
        step: 0.005,
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Desired power to detect factor main/interaction effect',
        hintZh: '检出目标因素主效应或二阶交互作用的把握度',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Replicates per Factorial Run (r)',
        labelZh: '每个析因处理组合的重复次数 (r)',
        hintEn: 'Replications of the 2^(k-p) base design (Total N = r * 2^(k-p) + nc)',
        hintZh: '基础析因矩阵的完整重复轮数（总实验次数 N = r·2^(k-p) + 中心点数）',
        type: 'number',
        defaultValue: 3,
        min: 1,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'numFactors',
        labelEn: 'Number of Experimental Factors (k)',
        labelZh: '实验考察因素个数 (k)',
        hintEn: '2 to 8 two-level factors',
        hintZh: '双水平考察因素数量（如温度、pH、搅拌速率等，2~8 个）',
        type: 'number',
        defaultValue: 3,
        min: 2,
        max: 8,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'fractionP',
        labelEn: 'Fractional Generator Degree (p in 2^(k-p); 0 = Full Factorial)',
        labelZh: '部分析因分式阶数 p（0 = 全析因 2^k；1 = 1/2 析因；2 = 1/4 析因）',
        hintEn: '0 = Full 2^k, 1 = Half-fraction 2^(k-1), 2 = Quarter-fraction 2^(k-2)',
        hintZh: '填 0 为全析因；因素较多（k≥4）时填 1 或 2 可大幅节省实验运行数',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 4,
        step: 1,
      },
      {
        key: 'centerPoints',
        labelEn: 'Total Center-Point Runs (nc, for Curvature & Pure Error)',
        labelZh: '中心点附加运行次数 (nc，用于检验曲面弯曲与提供纯误差自由度)',
        hintEn: '0 to 12 center points (critical when r = 1 unreplicated)',
        hintZh: '单次无重复筛选实验（r=1）常设 3~5 个中心点以提供误差自由度',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 30,
        step: 1,
      },
      {
        key: 'numBlocks',
        labelEn: 'Number of Experimental Blocks / Batches (B)',
        labelZh: '实验区组 / 批次数量 (B)',
        hintEn: '1 = unblocked completely randomized DOE',
        hintZh: '1 表示完全随机；>1 扣除 B-1 个区组自由度',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 16,
        step: 1,
      },
      {
        key: 'cohenF',
        labelEn: 'Factor Standardized Effect Size (f = |Δ| / 2σ)',
        labelZh: '因素标准化效应量 f = |Δ| / (2σ)（Δ 为高低水平均值差）',
        hintEn: '0.25 medium (Δ = 0.5σ), 0.40 large (Δ = 0.8σ), 0.50 (Δ = 1.0σ)',
        hintZh: '若高低水平差值 Δ = 1.0σ，则 Cohen f = Δ/(2σ) = 0.50',
        type: 'number',
        defaultValue: 0.4,
        min: 0.05,
        max: 3.0,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'modelTerms',
        labelEn: 'Fitted Model Structure',
        labelZh: '拟合方差分析模型结构',
        hintEn: 'Main effects only or Main effects + 2-Factor Interactions (2FI)',
        hintZh: '仅主效应模型（高阶项归入误差）或主效应 + 二阶交互作用模型',
        type: 'select',
        defaultValue: 'main_plus_2fi',
        options: [
          { value: 'main_plus_2fi', labelEn: 'Main Effects + Two-Factor Interactions (2FI)', labelZh: '主效应 + 二阶交互效应 (Main + 2FI)' },
          { value: 'main_only', labelEn: 'Screening Main-Effects Model (Pool Higher Interactions)', labelZh: '主效应筛选模型（交互项合并入残差）' },
        ],
      },
    ],
    evaluatePower: (replicatesR, params) => {
      const alpha = Number(params.alpha ?? 0.05);
      const k = Math.max(2, Math.min(10, Math.round(Number(params.numFactors ?? 3))));
      const pRaw = Math.max(0, Math.round(Number(params.fractionP ?? 0)));
      const p = Math.min(pRaw, k - 2);
      const cellsC = Math.pow(2, k - p);
      const nc = Math.max(0, Math.round(Number(params.centerPoints ?? 0)));
      const blocks = Math.max(1, Math.round(Number(params.numBlocks ?? 1)));
      const fEff = Math.abs(Number(params.cohenF ?? 0.4));
      const include2fi = String(params.modelTerms ?? 'main_plus_2fi') === 'main_plus_2fi';

      const r = Math.max(1, Math.round(replicatesR));
      const totalRuns = cellsC * r + nc;
      const modelDf = include2fi
        ? Math.min(cellsC - 1, k + (k * (k - 1)) / 2)
        : Math.min(cellsC - 1, k);
      const curvatureDf = nc > 0 ? 1 : 0;
      const df2 = totalRuns - 1 - (blocks - 1) - modelDf - (replicatesR === 1 && nc > 1 ? curvatureDf : 0);

      const resolution =
        p === 0
          ? 'Full Factorial'
          : k - p >= 4 && p === 1 && k >= 5
            ? 'Resolution V+'
            : k - p >= 3
              ? 'Resolution IV'
              : 'Resolution III';

      if (df2 < 1) {
        return {
          power: 0,
          n1: r,
          totalN: totalRuns,
          effectSize: Number((2 * fEff).toFixed(4)),
          effectLabelEn: 'Standardized Factor Contrast (Δ/σ = 2f)',
          effectLabelZh: '因素高低水平标准化差值 (Δ/σ = 2f)',
          extraMetrics: {
            factorialRunsPerRep: cellsC,
            errorDf: Math.max(0, df2),
            designResolution: resolution,
          },
        };
      }

      const lambda = cellsC * r * fEff * fEff;
      const fCrit = fDistQuantile(1 - alpha, 1, df2);
      const power = Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, 1, df2, lambda)));

      return {
        power,
        n1: r,
        totalN: totalRuns,
        effectSize: Number((2 * fEff).toFixed(4)),
        effectLabelEn: 'Standardized Factor Contrast (Δ/σ = 2f)',
        effectLabelZh: '因素高低水平标准化差值 (Δ/σ = 2f)',
        extraMetrics: {
          factorialRunsPerRep: cellsC,
          errorDf: df2,
          designResolution: resolution,
          partialEtaSq: Number(((fEff * fEff) / (1 + fEff * fEff)).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const k = Number(p.numFactors ?? 3);
      const frac = Math.min(Number(p.fractionP ?? 0), k - 2);
      const tag = frac === 0 ? `2^${k} 全析因` : `2^(${k}-${frac}) 部分析因 (${row.extraMetrics?.designResolution})`;
      if (lang === 'zh') {
        return `采用 ${tag}实验设计（基础处理组合数 C = ${row.extraMetrics?.factorialRunsPerRep}，区组数 B = ${p.numBlocks}，附加中心点 nc = ${p.centerPoints}），在 α = ${row.alpha} 下检出标准化效应 f = ${p.cohenF}（对应高低水平均值差 Δ = ${row.effectSize}σ），每个处理组合重复 r = ${row.n1} 轮（总实验运行次数 N = ${row.totalN}，误差自由度 df2 = ${row.extraMetrics?.errorDf}），精确非中心 F 检验把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return `For a ${frac === 0 ? `2^${k} full factorial` : `2^(${k}-${frac}) fractional factorial (${row.extraMetrics?.designResolution})`} DOE (${row.extraMetrics?.factorialRunsPerRep} base runs, B = ${p.numBlocks} block(s), nc = ${p.centerPoints} center points) at α = ${row.alpha}, r = ${row.n1} replicate(s) per run (total runs N = ${row.totalN}, error df = ${row.extraMetrics?.errorDf}) achieve ${(row.achievedPower * 100).toFixed(2)}% exact non-central F power for factor effect f = ${p.cohenF} (Δ = ${row.effectSize}σ).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      return `# R Verification: 2^(k-p) Factorial DOE Non-Central F Power
C_runs <- ${row.extraMetrics?.factorialRunsPerRep ?? 8}; r <- ${row.n1}; df2 <- ${row.extraMetrics?.errorDf ?? 8}
f_eff <- ${p.cohenF}; alpha <- ${row.alpha}
lambda <- C_runs * r * f_eff^2
f_crit <- qf(1 - alpha, df1 = 1, df2 = df2)
power <- 1 - pf(f_crit, df1 = 1, df2 = df2, ncp = lambda)
cat("Total Runs N:", ${row.totalN}, "| Error df:", df2, "| DOE Power:", round(power, 5), "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      return `# Python Verification: 2^(k-p) Factorial DOE Non-Central F Power
from scipy.stats import f, ncf

C_runs, r, df2 = ${row.extraMetrics?.factorialRunsPerRep ?? 8}, ${row.n1}, ${row.extraMetrics?.errorDf ?? 8}
f_eff, alpha = ${p.cohenF}, ${row.alpha}
lam = C_runs * r * (f_eff ** 2)
fc = f.ppf(1 - alpha, 1, df2)
print("Total Runs N:", ${row.totalN}, "| DOE Power:", round(float(ncf.sf(fc, 1, df2, lam)), 5))`;
    },
    references: [
      {
        authors: 'Montgomery DC',
        year: 2019,
        title: 'Design and Analysis of Experiments (10th Edition)',
        journal: 'John Wiley & Sons',
      },
      {
        authors: 'Box GEP, Hunter JS, Hunter WG',
        year: 2005,
        title: 'Statistics for Experimenters: Design, Innovation, and Discovery (2nd Edition)',
        journal: 'Wiley-Interscience',
      },
    ],
  },
];
