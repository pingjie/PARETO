import {
  chiSquareQuantile,
  nonCentralTCdf,
  normalCdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import {
  computeClusterDesignEffect,
  computeConditionalPower,
  computeGroupSequentialDesign,
  computeHusseyHughesSe,
  computeNormalPriorAssurance,
  type SpendingType,
} from '../modifiers/orthogonalModifiers';
import type { ProcedureDefinition } from '../types';

export const ADVANCED_CLINICAL_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'cluster-randomized',
    categoryId: 'cluster-randomized',
    crossCategories: ['non-inferiority', 'mixed-models'],
    nameEn: 'Cluster-Randomized Parallel Trials (Means & Proportions with ICC ρ and Cluster CV)',
    nameZh: '整群随机对照试验（CRD — 均值与比例终点，支持组内相关 ICC 与簇大小变异 CV）',
    summaryEn:
      'Power and required number of clusters per arm (k1, k2) for parallel cluster-randomized trials using cluster-level t-distribution df = k1 + k2 - 2 and Eldridge et al. (2006) unequal-cluster-size CV adjustment.',
    summaryZh:
      '针对医院/社区/班级整群随机试验，采用簇水平自由度 df = k1 + k2 - 2 及 Eldridge (2006) 簇大小不均变异系数（CV）设计效应公式，计算每组所需整群（簇）数与总受试者人数。',
    formulaLatex:
      '\\text{DE} = 1 + \\left[(1 + \\text{CV}^2)m - 1\\right]\\rho, \\quad T \\sim t_{k_1 + k_2 - 2}(\\delta)',
    supportedTargets: ['sample_size', 'power'],
    minN1: 2, // n1 = number of clusters in Arm 1
    parameters: [
      {
        key: 'endpointType',
        labelEn: 'Outcome Type',
        labelZh: '终点指标类型',
        hintEn: 'Continuous Mean or Binary Proportion',
        hintZh: '连续型均值指标或二分类比例指标',
        type: 'select',
        defaultValue: 'continuous',
        options: [
          { value: 'continuous', labelEn: 'Continuous Outcome (Two Means)', labelZh: '连续型结局 (两样本均值)' },
          { value: 'binary', labelEn: 'Binary Outcome (Two Proportions)', labelZh: '二分类结局 (两样本比例)' },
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
        hintZh: '双侧检验水准',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Clusters per Arm (k1)',
        labelZh: '试验组整群/中心数量 (k1)',
        hintEn: 'Number of clusters in Group 1',
        hintZh: '第 1 组整群数 k1',
        type: 'number',
        defaultValue: 15,
        min: 2,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'clusterSizeM',
        labelEn: 'Mean Subjects per Cluster (m)',
        labelZh: '每个整群平均受试者人数 (m)',
        hintEn: 'Average cluster size m; supports grid "20, 30, 50"',
        hintZh: '每簇平均人数 m，支持多值对比 "20, 30, 50"',
        type: 'number',
        defaultValue: 25,
        min: 2,
        max: 5000,
        step: 5,
        allowGrid: true,
      },
      {
        key: 'icc',
        labelEn: 'Intracluster Correlation Coefficient (ICC, ρ)',
        labelZh: '簇内相关系数 (ICC, ρ)',
        hintEn: 'Typically 0.01 to 0.10 in clinical/community CRTs',
        hintZh: '医疗/社区整群试验常取 0.01 ~ 0.10；支持序列 "0.02, 0.05"',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.95,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'cvCluster',
        labelEn: 'Cluster Size Coefficient of Variation (CV)',
        labelZh: '簇大小变异系数 (CV = SD_m / m)',
        hintEn: '0 for equal cluster sizes; e.g. 0.30 for varying cluster sizes',
        hintZh: '等大整群填 0；不等大整群如 0.30',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 2,
        step: 0.1,
      },
      {
        key: 'meanDiff',
        labelEn: 'True Mean Difference (μ1 - μ2)',
        labelZh: '预期均值差 (μ1 - μ2)',
        hintEn: 'Mean difference',
        hintZh: '组间均值差',
        type: 'number',
        defaultValue: 4,
        step: 0.5,
        visibleWhen: (v) => String(v.endpointType ?? 'continuous') === 'continuous',
      },
      {
        key: 'sd',
        labelEn: 'Total Standard Deviation (σ)',
        labelZh: '总标准差 (σ)',
        hintEn: 'Individual-level total SD',
        hintZh: '个体总标准差',
        type: 'number',
        defaultValue: 10,
        min: 0.001,
        step: 0.5,
        visibleWhen: (v) => String(v.endpointType ?? 'continuous') === 'continuous',
      },
      {
        key: 'p1',
        labelEn: 'Intervention Proportion (p1)',
        labelZh: '干预组预期率 (p1)',
        hintEn: 'Proportion in arm 1',
        hintZh: '干预组比例',
        type: 'number',
        defaultValue: 0.4,
        min: 0.001,
        max: 0.999,
        step: 0.05,
        visibleWhen: (v) => String(v.endpointType ?? 'continuous') === 'binary',
      },
      {
        key: 'p2',
        labelEn: 'Control Proportion (p2)',
        labelZh: '对照组预期率 (p2)',
        hintEn: 'Proportion in arm 2',
        hintZh: '对照组比例',
        type: 'number',
        defaultValue: 0.25,
        min: 0.001,
        max: 0.999,
        step: 0.05,
        visibleWhen: (v) => String(v.endpointType ?? 'continuous') === 'binary',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Subject-Level Dropout Rate',
        labelZh: '个体水平预期失访率',
        hintEn: '0 to 0.80',
        hintZh: '预期个体失访率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (k1, params) => {
      const k2 = k1;
      const m = Math.max(2, Math.round(Number(params.clusterSizeM ?? 25)));
      const icc = Math.min(0.95, Math.max(0, Number(params.icc ?? 0.05)));
      const cv = Math.max(0, Number(params.cvCluster ?? 0));
      const alpha = Number(params.alpha ?? 0.05);
      const de = computeClusterDesignEffect(m, icc, cv);

      const n1Indiv = k1 * m;
      const n2Indiv = k2 * m;
      const totalN = n1Indiv + n2Indiv;
      const df = Math.max(1, k1 + k2 - 2);

      let diff: number;
      let se: number;
      if (String(params.endpointType ?? 'continuous') === 'continuous') {
        diff = Math.abs(Number(params.meanDiff ?? 4));
        const sd = Math.max(1e-6, Number(params.sd ?? 10));
        se = Math.sqrt(de * sd * sd * (1 / n1Indiv + 1 / n2Indiv));
      } else {
        const p1 = Math.min(0.999, Math.max(0.001, Number(params.p1 ?? 0.4)));
        const p2 = Math.min(0.999, Math.max(0.001, Number(params.p2 ?? 0.25)));
        diff = Math.abs(p1 - p2);
        se = Math.sqrt(de * ((p1 * (1 - p1)) / n1Indiv + (p2 * (1 - p2)) / n2Indiv));
      }

      const ncp = diff / se;
      const tCrit = studentTQuantile(1 - alpha / 2, df);
      const power = 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n1Indiv,
        n2: n2Indiv,
        totalN,
        effectSize: Number(diff.toFixed(4)),
        effectLabelEn:
          params.endpointType === 'binary' ? '|p1 - p2|' : '|μ1 - μ2|',
        effectLabelZh: params.endpointType === 'binary' ? '率差' : '均值差',
        extraMetrics: {
          clustersPerArm: k1,
          totalClusters: k1 + k2,
          designEffect: Number(de.toFixed(3)),
          clusterDf: df,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【整群随机对照试验（CRD）样本量说明】每组平均簇大小 m = ${row.params.clusterSizeM} 例，簇内相关系数 ICC = ${row.params.icc}，簇大小变异系数 CV = ${row.params.cvCluster}（设计效应 DE = ${row.extraMetrics?.designEffect}）。采用簇水平自由度 df = ${row.extraMetrics?.clusterDf} 的双侧 t 检验（α = ${row.alpha}），每组需纳入 ${row.extraMetrics?.clustersPerArm} 个整群（两组合计 ${row.extraMetrics?.totalClusters} 个整群，总有效受试者 N = ${row.totalN} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `In a parallel cluster-randomized design with mean cluster size m = ${row.params.clusterSizeM}, ICC = ${row.params.icc}, and CV = ${row.params.cvCluster} (Design Effect = ${row.extraMetrics?.designEffect}), ${row.extraMetrics?.clustersPerArm} clusters per arm (${row.extraMetrics?.totalClusters} total clusters; N = ${row.totalN} total subjects) achieve ${(row.achievedPower * 100).toFixed(2)}% power at two-sided α = ${row.alpha} (cluster-level df = ${row.extraMetrics?.clusterDf}).`,
    generateRCode: (row) => `# Cluster-Randomized Parallel Trial Verification (Eldridge, Ashby & Kerry 2006)
k <- ${row.extraMetrics?.clustersPerArm}; m <- ${row.params.clusterSizeM}; icc <- ${row.params.icc}; cv <- ${row.params.cvCluster}
de <- 1 + ((1 + cv^2) * m - 1) * icc
n_arm <- k * m; df <- 2 * k - 2; alpha <- ${row.alpha}
${
  row.params.endpointType === 'binary'
    ? `p1 <- ${row.params.p1}; p2 <- ${row.params.p2}; diff <- abs(p1 - p2)\nse <- sqrt(de * (p1*(1-p1)/n_arm + p2*(1-p2)/n_arm))`
    : `diff <- abs(${row.params.meanDiff}); sd <- ${row.params.sd}\nse <- sqrt(de * 2 * sd^2 / n_arm)`
}
tcrit <- qt(1 - alpha/2, df); ncp <- diff / se
power <- 1 - pt(tcrit, df, ncp) + pt(-tcrit, df, ncp)
cat(sprintf("Clusters/arm=%d (Total N=%d), DE=%.3f, Power=%.5f\\n", k, 2*n_arm, de, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
k, m, icc, cv, alpha = ${row.extraMetrics?.clustersPerArm}, ${row.params.clusterSizeM}, ${row.params.icc}, ${row.params.cvCluster}, ${row.alpha}
de = 1 + ((1 + cv**2) * m - 1) * icc
n_arm, df = k * m, 2 * k - 2
${
  row.params.endpointType === 'binary'
    ? `p1, p2 = ${row.params.p1}, ${row.params.p2}\ndiff = abs(p1 - p2); se = math.sqrt(de * (p1*(1-p1)/n_arm + p2*(1-p2)/n_arm))`
    : `diff, sd = abs(${row.params.meanDiff}), ${row.params.sd}\nse = math.sqrt(de * 2 * sd**2 / n_arm)`
}
tcrit = stats.t.ppf(1 - alpha/2, df); ncp = diff / se
power = 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)
print(f"Clusters/arm={k} (Total N={2*n_arm}), DE={de:.3f}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Eldridge, S. M., Ashby, D., & Kerry, S.',
        year: 2006,
        title: 'Sample size for cluster randomized trials: effect of coefficient of variation of cluster size and analysis method',
        journal: 'International Journal of Epidemiology, 35(5), 1292-1300',
      },
    ],
  },

  {
    id: 'stepped-wedge-crd',
    categoryId: 'cluster-randomized',
    nameEn: 'Stepped-Wedge Cluster-Randomized Design (Hussey & Hughes 2007)',
    nameZh: '阶梯楔形整群随机设计（Stepped-Wedge CRT — Hussey & Hughes 2007）',
    summaryEn:
      'Exact Hussey & Hughes (2007) mixed-effects variance formula for complete cross-sectional Stepped-Wedge Cluster-Randomized Trials across S crossover steps (T = S + 1 periods).',
    summaryZh:
      '基于 Hussey & Hughes (2007) 线性混合效应精确闭式方差公式，计算 S 个交叉阶梯步数（共 T = S + 1 个时期）下所需的总整群数 K 与总观察人次 N。',
    formulaLatex:
      '\\operatorname{Var}(\\hat{\\theta}) = \\frac{12 S \\sigma^2 (1-\\rho)[1-\\rho + (S+1)m\\rho]}{K m (S^2 - 1)[2(1-\\rho) + (S+2)m\\rho]}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 1, // n1 = clusters switching per step (total clusters K = n1 * S)
    parameters: [
      {
        key: 'stepsS',
        labelEn: 'Number of Crossover Steps (S ≥ 2, Total Periods T = S + 1)',
        labelZh: '交叉阶梯步数 S（S ≥ 2，总观察期数 T = S + 1）',
        hintEn: 'e.g. S = 4 steps means 5 time periods (baseline + 4 switch points)',
        hintZh: '如 S = 4 步代表共 5 个观测时间窗（基线全对照 + 4 批依次切入干预）',
        type: 'number',
        defaultValue: 4,
        min: 2,
        max: 30,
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
        max: 0.25,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Clusters Switching per Step (c, Total Clusters K = c × S)',
        labelZh: '每步切换的整群数 c（总整群数 K = c × S）',
        hintEn: 'Clusters randomized to each step',
        hintZh: '每一步切入干预的簇数 c',
        type: 'number',
        defaultValue: 3,
        min: 1,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'mPerPeriod',
        labelEn: 'Subjects per Cluster per Period (m)',
        labelZh: '每簇每时期观察受试者数 (m)',
        hintEn: 'Cross-sectional subjects per cluster-period',
        hintZh: '每个整群在单个时间期内观测的例数',
        type: 'number',
        defaultValue: 15,
        min: 2,
        max: 2000,
        step: 5,
        allowGrid: true,
      },
      {
        key: 'icc',
        labelEn: 'Intracluster Correlation (ICC, ρ)',
        labelZh: '簇内相关系数 (ICC, ρ)',
        hintEn: '0.01 to 0.20',
        hintZh: '簇内相关系数 ρ',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.95,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'meanDiff',
        labelEn: 'Treatment Effect Difference (θ)',
        labelZh: '预期干预效应差值 (θ)',
        hintEn: 'Expected treatment difference',
        hintZh: '预期干预效应差',
        type: 'number',
        defaultValue: 3.5,
        step: 0.5,
      },
      {
        key: 'sd',
        labelEn: 'Total Outcome SD (σ)',
        labelZh: '结局总标准差 (σ)',
        hintEn: 'Total SD (sqrt(σ_b² + σ_e²))',
        hintZh: '总体标准差 σ',
        type: 'number',
        defaultValue: 10,
        min: 0.001,
        step: 0.5,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Missing / Dropout Rate',
        labelZh: '预期缺失率',
        hintEn: '0 to 0.80',
        hintZh: '预期缺失率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (clustersPerStep, params) => {
      const S = Math.max(2, Math.round(Number(params.stepsS ?? 4)));
      const K = clustersPerStep * S;
      const T = S + 1;
      const m = Math.max(2, Math.round(Number(params.mPerPeriod ?? 15)));
      const icc = Math.min(0.99, Math.max(0, Number(params.icc ?? 0.05)));
      const diff = Math.abs(Number(params.meanDiff ?? 3.5));
      const sd = Math.max(1e-6, Number(params.sd ?? 10));
      const alpha = Number(params.alpha ?? 0.05);

      const se = computeHusseyHughesSe(K, S, m, sd, icc);
      const zCrit = normalQuantile(1 - alpha / 2);
      const zMean = diff / se;
      const power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
      const totalObs = K * T * m;

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: clustersPerStep,
        totalN: totalObs,
        effectSize: diff,
        effectLabelEn: 'Treatment Effect θ',
        effectLabelZh: '干预效应 θ',
        extraMetrics: {
          totalClustersK: K,
          totalPeriodsT: T,
          clustersPerStep,
          seTheta: Number(se.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【阶梯楔形整群随机设计（Stepped-Wedge CRT）样本量说明】依据 Hussey & Hughes (2007) 模型，研究设 S = ${row.params.stepsS} 个切换阶梯（共 T = ${row.extraMetrics?.totalPeriodsT} 个观测期），每步切换 ${row.n1} 个整群（合计 K = ${row.extraMetrics?.totalClustersK} 个整群），每整群每期观测 m = ${row.params.mPerPeriod} 例（总有效观测人次 N = ${row.totalN}）。假定 ICC = ${row.params.icc}、标准差 σ = ${row.params.sd}、效应值 θ = ${row.effectSize}，在双侧 α = ${row.alpha} 下统计把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `In a complete cross-sectional Stepped-Wedge CRT (Hussey & Hughes, 2007) with S = ${row.params.stepsS} steps (T = ${row.extraMetrics?.totalPeriodsT} periods), ${row.n1} clusters switching per step (K = ${row.extraMetrics?.totalClustersK} total clusters), m = ${row.params.mPerPeriod} subjects per cluster-period (total observations N = ${row.totalN}), ICC = ${row.params.icc}, and SD = ${row.params.sd}, power to detect θ = ${row.effectSize} at two-sided α = ${row.alpha} is ${(row.achievedPower * 100).toFixed(2)}%.`,
    generateRCode: (row) => `# Hussey & Hughes (2007) Exact Stepped-Wedge CRT Power Verification
S <- ${row.params.stepsS}; c_step <- ${row.n1}; K <- c_step * S; m <- ${row.params.mPerPeriod}
rho <- ${row.params.icc}; sigma <- ${row.params.sd}; theta <- ${row.effectSize}; alpha <- ${row.alpha}
var_theta <- (12 * S * sigma^2 * (1 - rho) * (1 - rho + (S + 1)*m*rho)) /
             (K * m * (S^2 - 1) * (2*(1 - rho) + (S + 2)*m*rho))
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(theta)/sqrt(var_theta))
cat(sprintf("Total Clusters K=%d, Total Obs N=%d, Power=%.5f\\n", K, K*(S+1)*m, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
S, c_step, m = ${row.params.stepsS}, ${row.n1}, ${row.params.mPerPeriod}
K = c_step * S
rho, sigma, theta, alpha = ${row.params.icc}, ${row.params.sd}, ${row.effectSize}, ${row.alpha}
var_th = (12 * S * sigma**2 * (1 - rho) * (1 - rho + (S + 1)*m*rho)) / (K * m * (S**2 - 1) * (2*(1 - rho) + (S + 2)*m*rho))
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(theta)/math.sqrt(var_th))
print(f"Total Clusters K={K}, Total Obs N={K*(S+1)*m}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Hussey, M. A., & Hughes, J. P.',
        year: 2007,
        title: 'Design and analysis of stepped wedge cluster randomized trials',
        journal: 'Contemporary Clinical Trials, 28(2), 182-191',
      },
    ],
  },

  {
    id: 'group-sequential',
    categoryId: 'group-sequential',
    nameEn: "Group-Sequential Interim Analysis Trials (Lan-DeMets O'Brien-Fleming / Pocock)",
    nameZh: '成组序贯与期中分析设计（Lan-DeMets O’Brien-Fleming / Pocock α 消耗函数）',
    summaryEn:
      'Multi-stage group-sequential sample size, exact Brownian-motion stage Z-boundaries, inflation factor, and Expected Sample Size (ASN) across Means, Proportions, and Survival trials.',
    summaryZh:
      '支持 K = 2~6 次期中+期末分析的 Lan-DeMets α 消耗函数设计（O’Brien-Fleming、Pocock、Hwang-Shih-DeCani），输出各期精确 Z 有效界值、最大样本量膨胀系数（IF）与期望提前终止样本量（ASN）。',
    formulaLatex:
      '\\alpha_{\\text{OBF}}^*(t) = 2 - 2\\Phi\\left(\\frac{z_{1-\\alpha/2}}{\\sqrt{t}}\\right), \\quad N_{\\max} = \\text{IF} \\times N_{\\text{fixed}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 10,
    parameters: [
      {
        key: 'kLooks',
        labelEn: 'Total Number of Looks / Stages (K)',
        labelZh: '分析总阶段数 K（即 K-1 次期中分析 + 1 次最终分析）',
        hintEn: 'e.g. K = 3 means 2 interim analyses + 1 final analysis',
        hintZh: '如 K = 3 代表 2 次期中分析 + 1 次期末分析；支持网格 "2, 3, 4"',
        type: 'number',
        defaultValue: 3,
        min: 1,
        max: 8,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'spending',
        labelEn: 'Alpha Spending Function',
        labelZh: 'α 消耗函数类型',
        hintEn: "Lan-DeMets O'Brien-Fleming (conservative early) or Pocock (uniform Z)",
        hintZh: '确证性 III 期试验最常用 Lan-DeMets O’Brien-Fleming 函数',
        type: 'select',
        defaultValue: 'obrien_fleming',
        options: [
          { value: 'obrien_fleming', labelEn: "Lan-DeMets O'Brien-Fleming", labelZh: "Lan-DeMets O'Brien-Fleming 消耗函数" },
          { value: 'pocock', labelEn: 'Lan-DeMets Pocock', labelZh: 'Lan-DeMets Pocock 消耗函数' },
          { value: 'hwang_shih_decani', labelEn: 'Hwang-Shih-DeCani (γ = -4)', labelZh: 'Hwang-Shih-DeCani (γ = -4)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Overall Power (1 - β)',
        labelZh: '总目标把握度 (1 - β)',
        hintEn: 'Overall cumulative power across K stages',
        hintZh: '全阶段累计总把握度',
        type: 'number',
        defaultValue: 0.9,
        min: 0.5,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Overall Two-Sided Alpha (α)',
        labelZh: '总双侧检验水准 (α)',
        hintEn: 'Family-wise Type I error rate',
        hintZh: '总一类错误率 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.005,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Maximum Per-Arm Sample Size (n1_max)',
        labelZh: '试验组最大样本量 (n1_max)',
        hintEn: 'Max per-arm N if trial reaches final stage K',
        hintZh: '若未提前终止进行到第 K 期时的单组最大例数',
        type: 'number',
        defaultValue: 90,
        min: 10,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'standardizedDelta',
        labelEn: "Standardized Effect Size (Cohen's d = (μ1 - μ2) / σ)",
        labelZh: "标准化效应量 (Cohen's d = (μ1 - μ2)/σ 或 2 arcsin 率差)",
        hintEn: 'e.g. 0.50 (medium) or 0.40',
        hintZh: '如 0.50（中等效应）；支持序列输入 "0.40, 0.50"',
        type: 'number',
        defaultValue: 0.5,
        min: 0.05,
        max: 3.0,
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
    evaluatePower: (n1Max, params) => {
      const K = Math.max(1, Math.round(Number(params.kLooks ?? 3)));
      const alpha = Number(params.alpha ?? 0.05);
      const spending = String(params.spending ?? 'obrien_fleming') as SpendingType;
      const d = Math.max(0.01, Number(params.standardizedDelta ?? 0.5));
      const targetPwr = Number(params.power ?? 0.9);

      const gs = computeGroupSequentialDesign(K, alpha, true, spending, targetPwr);
      const totalMaxN = 2 * n1Max;
      // Effective fixed-equivalent drift at n1Max / inflationFactor
      const effFixedN1 = n1Max / gs.inflationFactor;
      const se = Math.sqrt(2 / effFixedN1);
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = 1 - normalCdf(zCrit - d / se) + normalCdf(-zCrit - d / se);

      const boundsLabel = gs.stages
        .map((s) => `S${s.stage}(t=${s.infoFraction}): Z≥${s.efficacyZ}`)
        .join(' | ');

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n1Max,
        n2: n1Max,
        totalN: totalMaxN,
        effectSize: d,
        effectLabelEn: "Cohen's d",
        effectLabelZh: "标准化效应 d",
        extraMetrics: {
          inflationFactor: gs.inflationFactor,
          expectedNH1: Math.round((totalMaxN / gs.inflationFactor) * gs.expectedRatioH1),
          zBoundaries: boundsLabel,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【成组序贯临床试验（Group-Sequential Design）样本量说明】研究共规划 K = ${row.params.kLooks} 次阶段分析（等信息量间隔），采用 ${row.params.spending} α 消耗函数控制总双侧一类错误 α = ${row.alpha}。各阶段有效终止 Z 界值依次为：${row.extraMetrics?.zBoundaries}（最大样本量膨胀系数 IF = ${row.extraMetrics?.inflationFactor}）。当标准化效应量 d = ${row.effectSize} 时，两组最大有效样本量各需 n1 = n2 = ${row.n1} 例（最大合计 N_max = ${row.totalN} 例；备择假设下由于期中提前终止，期望平均样本量 ASN ≈ ${row.extraMetrics?.expectedNH1} 例），总把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `In a K = ${row.params.kLooks}-stage group-sequential design using the ${row.params.spending} alpha-spending function at overall two-sided α = ${row.alpha} (stage boundaries: ${row.extraMetrics?.zBoundaries}; inflation factor = ${row.extraMetrics?.inflationFactor}), a maximum sample size of n = ${row.n1} per arm (N_max = ${row.totalN}, expected sample size under H1 ≈ ${row.extraMetrics?.expectedNH1}) achieves ${(row.achievedPower * 100).toFixed(2)}% overall power for effect size d = ${row.effectSize}.`,
    generateRCode: (row) => `# Group-Sequential Design Verification (Compare with CRAN rpact::getDesignGroupSequential)
# Stage Z-Boundaries computed via Brownian-motion numerical quadrature:
# ${row.extraMetrics?.zBoundaries}
n_per_arm_max <- ${row.n1}; IF <- ${row.extraMetrics?.inflationFactor}; d <- ${row.effectSize}; alpha <- ${row.alpha}
eff_fixed_n <- n_per_arm_max / IF
power <- 1 - pnorm(qnorm(1 - alpha/2) - d / sqrt(2 / eff_fixed_n))
cat(sprintf("Max N=%d (%d/arm), Inflation Factor=%.4f, E[N|H1]=%s, Power=%.5f\\n",
            2*n_per_arm_max, n_per_arm_max, IF, "${row.extraMetrics?.expectedNH1}", power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
# Stage Z-Boundaries: ${row.extraMetrics?.zBoundaries}
n_max, IF, d, alpha = ${row.n1}, ${row.extraMetrics?.inflationFactor}, ${row.effectSize}, ${row.alpha}
eff_n = n_max / IF
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - d / math.sqrt(2 / eff_n))
print(f"Max Total N={2*n_max}, IF={IF:.4f}, E[N|H1]=${row.extraMetrics?.expectedNH1}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Lan, K. K. G., & DeMets, D. L.',
        year: 1983,
        title: 'Discrete sequential boundaries for clinical trials',
        journal: 'Biometrika, 70(3), 659-663',
      },
      {
        authors: 'Jennison, C., & Turnbull, B. W.',
        year: 2000,
        title: 'Group Sequential Methods with Applications to Clinical Trials',
        journal: 'Chapman & Hall/CRC',
      },
    ],
  },

  {
    id: 'bayesian-assurance',
    categoryId: 'assurance',
    crossCategories: ['bayesian-approaches'],
    nameEn: "Bayesian Assurance — Probability of Trial Success (O'Hagan & Stevens 2001)",
    nameZh: '贝叶斯把握度 / 临床试验成功概率（Assurance — O’Hagan & Stevens 2001 先验积分法）',
    summaryEn:
      'Unconditional probability of clinical trial success obtained by integrating frequentist power over a Normal prior distribution θ ~ N(μ_prior, σ²_prior) reflecting Phase II effect-size uncertainty.',
    summaryZh:
      '传统把握度假定真实效应固定不变，而贝叶斯把握度（Assurance）将频率派功效函数在 II 期试验得出的效应先验分布 θ ~ N(μ_prior, σ²_prior) 上做高斯-勒让德精确数值积分，给出无条件“试验成功概率（PoS）”。',
    formulaLatex:
      '\\text{Assurance}(N) = \\int_{-\\infty}^{\\infty} \\text{Power}(N \\mid \\theta)\\, \\pi(\\theta)\\, d\\theta',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Assurance / Probability of Success',
        labelZh: '目标贝叶斯把握度 (Target Assurance)',
        hintEn: 'Note: Max achievable assurance is bounded by P(θ > 0 | prior)! Typically 0.70 - 0.85',
        hintZh: '注意：Assurance 上限受先验 P(θ > 0) 约束，药企 III 期决策常设 0.70 ~ 0.80',
        type: 'number',
        defaultValue: 0.75,
        min: 0.3,
        max: 0.98,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Frequentist Test Alpha (α)',
        labelZh: '频率派检验水准 (双侧 α)',
        hintEn: '0.05 two-sided',
        hintZh: 'III 期最终假设检验水准 α',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Per-Arm Sample Size (n1)',
        labelZh: '每组样本量 (n1)',
        hintEn: 'Subjects per arm',
        hintZh: '每组例数',
        type: 'number',
        defaultValue: 120,
        min: 5,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'priorMean',
        labelEn: 'Prior Mean of Treatment Difference (μ_prior)',
        labelZh: '效应差先验均值 (μ_prior)',
        hintEn: 'Point estimate from Phase II or meta-analysis',
        hintZh: '基于 II 期试验或荟萃分析的效应均值',
        type: 'number',
        defaultValue: 5,
        step: 0.5,
        allowGrid: true,
      },
      {
        key: 'priorSd',
        labelEn: 'Prior Uncertainty SD of Effect (σ_prior)',
        labelZh: '效应先验标准差/不确定度 (σ_prior)',
        hintEn: 'SE from Phase II; 0 reduces to classical frequentist power!',
        hintZh: '反映效应不确定性的先验标准差（填 0 即退化为经典频率派把握度）',
        type: 'number',
        defaultValue: 1.8,
        min: 0,
        max: 50,
        step: 0.2,
        allowGrid: true,
      },
      {
        key: 'outcomeSd',
        labelEn: 'Patient-Level Outcome SD (σ)',
        labelZh: '受试者个体水平结局标准差 (σ)',
        hintEn: 'Within-group patient SD',
        hintZh: '受试者个体结局标准差',
        type: 'number',
        defaultValue: 10,
        min: 0.01,
        step: 0.5,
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
      const muPrior = Number(params.priorMean ?? 5);
      const sdPrior = Math.max(0, Number(params.priorSd ?? 1.8));
      const sdY = Math.max(1e-6, Number(params.outcomeSd ?? 10));
      const alpha = Number(params.alpha ?? 0.05);
      const df = n1 + n2 - 2;
      const tCrit = studentTQuantile(1 - alpha / 2, df);
      const se = sdY * Math.sqrt(1 / n1 + 1 / n2);

      // Exact closed-form check + 32-pt Gauss-Legendre prior integration over exact non-central t
      const assurance = computeNormalPriorAssurance(
        (theta) => {
          if (theta <= 0) return 0; // Superiority in positive direction
          return 1 - nonCentralTCdf(tCrit, df, theta / se);
        },
        muPrior,
        sdPrior
      );

      const classicalPower = 1 - nonCentralTCdf(tCrit, df, muPrior / se);
      const asymptoticMaxAssurance =
        sdPrior > 0 ? normalCdf(muPrior / sdPrior) : muPrior > 0 ? 1 : 0;

      return {
        power: assurance,
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: muPrior,
        effectLabelEn: 'Prior Mean μ_prior',
        effectLabelZh: '先验效应均值',
        extraMetrics: {
          classicalPowerAtMean: Number(classicalPower.toFixed(4)),
          maxAsymptoticAssurance: Number(asymptoticMaxAssurance.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【贝叶斯把握度（Bayesian Assurance）估算说明】依据 O'Hagan & Stevens (2001) 方法，考虑真实疗效不确定性先验分布 θ ~ N(${row.effectSize}, ${row.params.priorSd}²) 及个体标准差 σ = ${row.params.outcomeSd}，当每组有效样本 n1 = n2 = ${row.n1} 例（总有效 N = ${row.totalN} 例，双侧 α = ${row.alpha}）时，试验获得正向显著结果的无条件贝叶斯把握度（Assurance）为 ${(row.achievedPower * 100).toFixed(2)}%（注：若忽略先验不确定性的传统固定把握度为 ${(Number(row.extraMetrics?.classicalPowerAtMean) * 100).toFixed(2)}%，理论渐近上限为 ${(Number(row.extraMetrics?.maxAsymptoticAssurance) * 100).toFixed(2)}%）。`
        : `Integrating exact two-sample t-test power (two-sided α = ${row.alpha}, outcome SD = ${row.params.outcomeSd}) over the normal treatment-effect prior θ ~ N(${row.effectSize}, ${row.params.priorSd}²) (O'Hagan & Stevens, 2001), n = ${row.n1} per arm (total N = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% Bayesian Assurance (compared with ${(Number(row.extraMetrics?.classicalPowerAtMean) * 100).toFixed(2)}% conditional frequentist power at the prior mean).`,
    generateRCode: (row) => `# O'Hagan & Stevens (2001) Bayesian Assurance Verification
n <- ${row.n1}; mu_p <- ${row.effectSize}; sd_p <- ${row.params.priorSd}; sd_y <- ${row.params.outcomeSd}; alpha <- ${row.alpha}
df <- 2*n - 2; se <- sd_y * sqrt(2/n); tcrit <- qt(1 - alpha/2, df)
assurance <- if (sd_p == 0) (1 - pt(tcrit, df, mu_p/se)) else integrate(
  function(th) ifelse(th <= 0, 0, 1 - pt(tcrit, df, th/se)) * dnorm(th, mu_p, sd_p),
  lower = 0, upper = mu_p + 8 * sd_p
)$value
cat(sprintf("Total N=%d (%d/arm), Bayesian Assurance=%.5f\\n", 2*n, n, assurance))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
n, mu_p, sd_p, sd_y, alpha = ${row.n1}, ${row.effectSize}, ${row.params.priorSd}, ${row.params.outcomeSd}, ${row.alpha}
df = 2*n - 2; se = sd_y * math.sqrt(2/n); tcrit = stats.t.ppf(1 - alpha/2, df)
if sd_p == 0:
    assurance = 1 - stats.nct.cdf(tcrit, df, mu_p/se)
else:
    assurance, _ = integrate.quad(lambda th: (1 - stats.nct.cdf(tcrit, df, th/se)) * stats.norm.pdf(th, mu_p, sd_p), 0, mu_p + 8*sd_p)
print(f"Total N={2*n} ({n}/arm), Bayesian Assurance={assurance:.5f}")`,
    references: [
      {
        authors: "O'Hagan, A., & Stevens, J. W.",
        year: 2001,
        title: 'Bayesian assessment of sample size for clinical trials of cost-effectiveness',
        journal: 'Medical Decision Making, 21(3), 219-230',
      },
    ],
  },

  {
    id: 'conditional-power-ssr',
    categoryId: 'conditional-power',
    crossCategories: ['group-sequential'],
    nameEn: 'Conditional Power & Adaptive Sample Size Reestimation (SSR)',
    nameZh: '条件把握度与期中自适应样本量重估（Conditional Power & SSR）',
    summaryEn:
      'Evaluates conditional power given interim test statistic Z1 at information fraction t, and solves for the re-estimated final sample size N* required to reach target conditional power.',
    summaryZh:
      '根据期中分析信息比例 t 与已观测统计量 Z1，计算当前趋势或原设计效应下的条件把握度（CP），并反解达到目标条件把握度所需的重估总样本量 N*（例如 Promising Zone 自适应扩容）。',
    formulaLatex:
      '\\text{CP}(Z_1, t) = \\Phi\\left(\\frac{Z_1\\sqrt{t} + \\delta(1 - t) - z_{1-\\alpha}}{\\sqrt{1 - t}}\\right)',
    supportedTargets: ['power', 'sample_size'],
    minN1: 20,
    parameters: [
      {
        key: 'driftMode',
        labelEn: 'Future Drift Assumption',
        labelZh: '后续阶段效应趋势假设',
        hintEn: 'Observed interim trend or original planned alternative H1',
        hintZh: '延续期中实测趋势（Observed Trend）或维持原方案设定效应（Original H1）',
        type: 'select',
        defaultValue: 'observed_trend',
        options: [
          { value: 'observed_trend', labelEn: 'Observed Interim Trend (θ̂ = Z1 / √t)', labelZh: '按期中实测效应趋势推算' },
          { value: 'design_alternative', labelEn: 'Original Design Alternative (Planned Power 80%)', labelZh: '按原方案设计备择假设推算' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Conditional Power for SSR',
        labelZh: '样本量重估目标条件把握度',
        hintEn: 'Target CP when solving for re-estimated total N*',
        hintZh: '重估扩容希望恢复到的目标条件把握度（如 0.80 或 0.90）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Final Alpha (α)',
        labelZh: '单侧最终检验水准 (α)',
        hintEn: '0.025 equals two-sided 0.05',
        hintZh: '0.025 等价于双侧 0.05 的正向侧',
        type: 'number',
        defaultValue: 0.025,
        min: 0.001,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'interimN',
        labelEn: 'Interim Accrued Total Sample Size (N_interim)',
        labelZh: '期中已分析总样本量 (N_interim)',
        hintEn: 'Subjects already observed at interim look',
        hintZh: '期中分析时已完成观察的例数',
        type: 'number',
        defaultValue: 100,
        min: 10,
        step: 10,
      },
      {
        key: 'n1',
        labelEn: 'Planned / Re-estimated Final Total N (N_final > N_interim)',
        labelZh: '原计划/重估最终总样本量 (N_final)',
        hintEn: 'Final total sample size',
        hintZh: '最终总样本量（须大于 N_interim）',
        type: 'number',
        defaultValue: 200,
        min: 20,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'zInterim',
        labelEn: 'Observed Interim Z-Statistic (Z1)',
        labelZh: '期中实测 Z 统计量 (Z1)',
        hintEn: 'e.g. Z1 = 1.65 (Mehta & Pocock 2011 Promising Zone); supports grid "1.4, 1.65, 1.9"',
        hintZh: '如 Z1 = 1.65（Mehta & Pocock 有希望区间）；支持序列对比 "1.4, 1.65, 1.9"',
        type: 'number',
        defaultValue: 1.65,
        min: -2,
        max: 6,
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
        defaultValue: 0,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (nFinalCandidate, params) => {
      const nInt = Math.max(5, Number(params.interimN ?? 100));
      const nFin = Math.max(nInt + 2, nFinalCandidate);
      const t = nInt / nFin;
      const z1 = Number(params.zInterim ?? 1.65);
      const alpha = Number(params.alpha ?? 0.025);
      const mode = String(params.driftMode ?? 'observed_trend') as
        | 'observed_trend'
        | 'design_alternative';

      // Note: drift scales as sqrt(nFin / (2*nInt)) when N_final is re-estimated!
      const designDriftAtFinal =
        (normalQuantile(1 - alpha) + normalQuantile(0.8)) * Math.sqrt(nFin / (2 * nInt));
      const cp = computeConditionalPower({
        zInterim: z1,
        infoFraction: t,
        alphaOneSided: alpha,
        driftAssumption: mode,
        designTotalDrift: designDriftAtFinal,
      });

      return {
        power: cp,
        n1: nFin,
        totalN: nFin,
        effectSize: z1,
        effectLabelEn: 'Interim Z1',
        effectLabelZh: '期中统计量 Z1',
        extraMetrics: {
          interimN: nInt,
          infoFraction: Number(t.toFixed(4)),
          additionalSubjectsNeeded: nFin - nInt,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【条件把握度与样本量重估（SSR）说明】期中已观察样本 N_interim = ${row.params.interimN} 例，实测统计量 Z1 = ${row.effectSize}（信息比例 t = ${row.extraMetrics?.infoFraction}）。在${row.params.driftMode === 'observed_trend' ? '延续期中实测效应趋势' : '原设计效应趋势'}假设及单侧 α = ${row.alpha} 下，最终总样本量 N* = ${row.totalN} 例（还需继续入组 ${row.extraMetrics?.additionalSubjectsNeeded} 例）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的条件把握度（参考文献：Proschan, Lan, & Wittes, 2006; Mehta & Pocock, 2011）。`
        : `Given N_interim = ${row.params.interimN} observed subjects with interim test statistic Z1 = ${row.effectSize} (information fraction t = ${row.extraMetrics?.infoFraction}) at one-sided α = ${row.alpha}, a final sample size of N* = ${row.totalN} (${row.extraMetrics?.additionalSubjectsNeeded} additional subjects) yields ${(row.achievedPower * 100).toFixed(2)}% conditional power.`,
    generateRCode: (row) => `# Conditional Power & Sample Size Reestimation (Proschan, Lan & Wittes 2006)
n_int <- ${row.params.interimN}; n_fin <- ${row.totalN}; z1 <- ${row.effectSize}; alpha <- ${row.alpha}
t <- n_int / n_fin; z_crit <- qnorm(1 - alpha)
drift <- ${row.params.driftMode === 'observed_trend' ? 'z1 / sqrt(t)' : '(z_crit + qnorm(0.8)) * sqrt(n_fin / (2 * n_int))'}
cp <- pnorm((z1 * sqrt(t) + drift * (1 - t) - z_crit) / sqrt(1 - t))
cat(sprintf("N_interim=%d, N_final=%d (t=%.3f), Conditional Power=%.5f\\n", n_int, n_fin, t, cp))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n_int, n_fin, z1, alpha = ${row.params.interimN}, ${row.totalN}, ${row.effectSize}, ${row.alpha}
t = n_int / n_fin; z_crit = stats.norm.ppf(1 - alpha)
drift = (z1 / math.sqrt(t)) if "${row.params.driftMode}" == "observed_trend" else (z_crit + stats.norm.ppf(0.8))*math.sqrt(n_fin/(2*n_int))
cp = stats.norm.cdf((z1 * math.sqrt(t) + drift * (1 - t) - z_crit) / math.sqrt(1 - t))
print(f"N_interim={n_int}, N_final={n_fin} (t={t:.3f}), Conditional Power={cp:.5f}")`,
    references: [
      {
        authors: 'Mehta, C. R., & Pocock, S. J.',
        year: 2011,
        title: 'Adaptive increase in sample size when interim results are promising: a practical guide with examples',
        journal: 'Statistics in Medicine, 30(28), 3267-3284',
      },
    ],
  },

  {
    id: 'longitudinal-gee-mixed',
    categoryId: 'mixed-models',
    crossCategories: ['gee'],
    nameEn: 'Repeated-Measures Longitudinal Mixed Model / GEE (Diggle et al. 2002)',
    nameZh: '纵向重复测量线性混合效应模型 / GEE（Diggle et al. 2002 多时点随访）',
    summaryEn:
      'Power and sample size for comparing two groups across M repeated longitudinal follow-up visits under compound-symmetry intra-subject correlation ρ (Time-Averaged Difference or ANCOVA).',
    summaryZh:
      '用于 M 次纵向重复随访连续指标（广义估计方程 GEE / 混合效应模型 MMRM 时间平均差），考虑个体内重复测量相关系数 ρ 对方差的缩减效应 [1 + (M - 1)ρ] / M。',
    formulaLatex:
      'n_1 = \\frac{2 \\sigma^2 (z_{1-\\alpha/2} + z_{1-\\beta})^2 [1 + (M - 1)\\rho]}{M \\Delta^2}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 4,
    parameters: [
      {
        key: 'visitsM',
        labelEn: 'Post-Baseline Repeated Visits (M)',
        labelZh: '随访重复测量次数 (M)',
        hintEn: 'Number of post-randomization visits (e.g. 4 quarterly visits)',
        hintZh: '基线后重复测量时点数（如第 4、8、12、16 周共 4 次）',
        type: 'number',
        defaultValue: 4,
        min: 1,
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
        labelEn: 'Subjects per Group (n1)',
        labelZh: '每组受试者例数 (n1)',
        hintEn: 'Subjects per arm',
        hintZh: '每组例数',
        type: 'number',
        defaultValue: 40,
        min: 4,
        step: 2,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'withinCorr',
        labelEn: 'Within-Subject Correlation across Visits (ρ)',
        labelZh: '个体内跨时点重复测量相关系数 (ρ)',
        hintEn: 'Compound-symmetry correlation (0 to 0.95); supports grid "0.3, 0.5, 0.7"',
        hintZh: '个体内相关系数 ρ，支持多值对比 "0.3, 0.5, 0.7"',
        type: 'number',
        defaultValue: 0.5,
        min: 0,
        max: 0.98,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'meanDiff',
        labelEn: 'Time-Averaged Treatment Difference (Δ)',
        labelZh: '预期时间平均组间均值差 (Δ)',
        hintEn: 'Average difference across M visits',
        hintZh: '随访期平均组间效应差',
        type: 'number',
        defaultValue: 4,
        step: 0.5,
      },
      {
        key: 'sd',
        labelEn: 'Point-in-Time Outcome SD (σ)',
        labelZh: '单时点结局标准差 (σ)',
        hintEn: 'Standard deviation at each visit',
        hintZh: '单次测量的标准差 σ',
        type: 'number',
        defaultValue: 10,
        min: 0.001,
        step: 0.5,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout Rate',
        labelZh: '预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '预期脱落率',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const n2 = n1;
      const M = Math.max(1, Math.round(Number(params.visitsM ?? 4)));
      const rho = Math.min(0.99, Math.max(0, Number(params.withinCorr ?? 0.5)));
      const diff = Math.abs(Number(params.meanDiff ?? 4));
      const sd = Math.max(1e-6, Number(params.sd ?? 10));
      const alpha = Number(params.alpha ?? 0.05);

      const varFactor = (1 + (M - 1) * rho) / M;
      const se = Math.sqrt(((2 * sd * sd) / n1) * varFactor);
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = 1 - normalCdf(zCrit - diff / se) + normalCdf(-zCrit - diff / se);

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: diff,
        effectLabelEn: 'Time-Avg Diff Δ',
        effectLabelZh: '时间平均差 Δ',
        extraMetrics: {
          visitsM: M,
          varianceReductionFactor: Number(varFactor.toFixed(4)),
          totalPersonVisits: (n1 + n2) * M,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【纵向重复测量 GEE / 混合模型样本量说明】依据 Diggle et al. (2002) 时间平均差（TAD）公式，设共随访测量 M = ${row.params.visitsM} 次，个体内相关系数 ρ = ${row.params.withinCorr}（方差缩减系数 ${row.extraMetrics?.varianceReductionFactor}），单次标准差 σ = ${row.params.sd}，组间差 Δ = ${row.effectSize}。双侧 α = ${row.alpha} 下每组需 n = ${row.n1} 例（总有效 N = ${row.totalN} 例，累计 ${row.extraMetrics?.totalPersonVisits} 人次观测），把握度 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using Diggle et al.'s (2002) longitudinal repeated-measures formula across M = ${row.params.visitsM} visits with compound-symmetry correlation ρ = ${row.params.withinCorr} (variance factor ${row.extraMetrics?.varianceReductionFactor}), SD = ${row.params.sd}, and difference Δ = ${row.effectSize} at two-sided α = ${row.alpha}, n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Diggle et al. (2002) Longitudinal Repeated-Measures GEE/MMRM Power Verification
n <- ${row.n1}; M <- ${row.params.visitsM}; rho <- ${row.params.withinCorr}
diff <- ${row.effectSize}; sd <- ${row.params.sd}; alpha <- ${row.alpha}
se <- sqrt((2 * sd^2 / n) * (1 + (M - 1) * rho) / M)
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(diff) / se)
cat(sprintf("n/arm=%d, Total N=%d, Visits=%d, Power=%.5f\\n", n, 2*n, M, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n, M, rho = ${row.n1}, ${row.params.visitsM}, ${row.params.withinCorr}
diff, sd, alpha = ${row.effectSize}, ${row.params.sd}, ${row.alpha}
se = math.sqrt((2 * sd**2 / n) * (1 + (M - 1) * rho) / M)
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(diff) / se)
print(f"n/arm={n}, Total N={2*n}, Visits={M}, Power={power:.5f}")`,
    references: [
      {
        authors: 'Diggle, P. J., Heagerty, P., Liang, K.-Y., & Zeger, S. L.',
        year: 2002,
        title: 'Analysis of Longitudinal Data (2nd ed.), Chapter 2',
        journal: 'Oxford University Press',
      },
    ],
  },

  {
    id: 'confidence-intervals-precision',
    categoryId: 'confidence-intervals',
    crossCategories: ['tolerance-intervals', 'pilot-studies'],
    nameEn: 'Confidence Intervals for Mean & Proportion Precision (Expected Width & Tolerance Probability)',
    nameZh: '置信区间精度法样本量（单均值含容忍把握度概率 / 单比例 Wilson 区间半宽）',
    summaryEn:
      'Precision-based sample size for achieving a target confidence interval half-width (margin of error E) for a Mean (with optional Tolerance/Assurance probability 1-γ over random sample variance S²) or Proportion (Wilson Score).',
    summaryZh:
      '横断面调查与参数估计专用：按目标置信区间半宽（容许误差 E）反推样本量，支持未知方差下保证样本半宽不超过 E 的容忍概率（Tolerance Probability，Hahn & Meeker 1991）及单比例 Wilson 得分法。',
    formulaLatex:
      'P\\!\\left(t_{1-\\alpha/2,\\, n-1} \\frac{S}{\\sqrt{n}} \\le E\\right) \\ge 1 - \\gamma \\iff \\chi^2_{1-\\gamma,\\, n-1} \\le \\frac{n(n-1)E^2}{t^2 \\sigma^2}',
    supportedTargets: ['sample_size'],
    minN1: 4,
    parameters: [
      {
        key: 'ciTargetType',
        labelEn: 'Parameter Type',
        labelZh: '估计参数类型',
        hintEn: 'One Mean (with optional Tolerance Probability) or One Proportion (Wilson Score)',
        hintZh: '单总体均值置信区间或单总体率（患病率/阳性率）置信区间',
        type: 'select',
        defaultValue: 'one_mean',
        options: [
          { value: 'one_mean', labelEn: 'One Mean Confidence Interval (Exact t + Tolerance Prob)', labelZh: '单样本均值置信区间 (精确 t + 容忍把握度)' },
          { value: 'one_proportion', labelEn: 'One Proportion Confidence Interval (Wilson Score)', labelZh: '单样本比例/患病率置信区间 (Wilson Score)' },
        ],
      },
      {
        key: 'confidenceLevel',
        labelEn: 'Confidence Level (1 - α)',
        labelZh: '置信水平 (1 - α)',
        hintEn: 'e.g. 0.95 for 95% CI',
        hintZh: '常用 0.95（即 95% 置信区间）',
        type: 'number',
        defaultValue: 0.95,
        min: 0.8,
        max: 0.999,
        step: 0.01,
      },
      {
        key: 'halfWidth',
        labelEn: 'Target Half-Width / Margin of Error (E)',
        labelZh: '目标置信区间半宽 / 容许误差 (E)',
        hintEn: 'Distance from point estimate to CI bound; supports grid "1.5, 2.0" or "0.03, 0.05"',
        hintZh: '点估计到置信限的最大允许半宽；支持多值如 "1.5, 2.0" 或比例 "0.03, 0.05"',
        type: 'number',
        defaultValue: 2.0,
        min: 0.0005,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'sd',
        labelEn: 'Planning Standard Deviation (σ)',
        labelZh: '规划标准差估计值 (σ)',
        hintEn: 'Expected population SD',
        hintZh: '总体标准差估计值',
        type: 'number',
        defaultValue: 10,
        min: 0.001,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.ciTargetType ?? 'one_mean') === 'one_mean',
      },
      {
        key: 'toleranceProb',
        labelEn: 'Assurance / Tolerance Probability (0 = Unconditional Expected, or e.g. 0.90)',
        labelZh: '区间宽度达标保证概率 1-γ（填 0 为常规期望宽度，填 0.90 保证 90% 概率达标）',
        hintEn: 'Probability that random sample S produces half-width ≤ E (CI width coverage probability, Kupper & Hafner 1989)',
        hintZh: '置信区间宽度覆盖概率（Kupper & Hafner 1989）：填 0 忽略样本标准差随机波动，填 0.90 确保 90% 抽样下实际半宽 ≤ E',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.999,
        step: 0.05,
        visibleWhen: (v) => String(v.ciTargetType ?? 'one_mean') === 'one_mean',
      },
      {
        key: 'propEst',
        labelEn: 'Expected Proportion (p)',
        labelZh: '预期比例 / 患病率 (p)',
        hintEn: '0.50 gives most conservative maximum sample size',
        hintZh: '不确定时填 0.50 可得最保守最大样本量',
        type: 'number',
        defaultValue: 0.25,
        min: 0.001,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.ciTargetType ?? 'one_mean') === 'one_proportion',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Non-Response / Dropout Rate',
        labelZh: '预期无应答/脱落率',
        hintEn: '0 to 0.80',
        hintZh: '调查无应答率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n) => ({
      power: 0.95,
      n1: n,
      totalN: n,
      effectSize: 0,
      effectLabelEn: 'Half-Width E',
      effectLabelZh: '区间半宽 E',
    }),
    directSampleSize: (params) => {
      const conf = Math.min(0.9999, Math.max(0.5, Number(params.confidenceLevel ?? 0.95)));
      const alpha = 1 - conf;
      const E = Math.max(1e-5, Number(params.halfWidth ?? 2.0));
      const mode = String(params.ciTargetType ?? 'one_mean');

      if (mode === 'one_mean') {
        const sd = Math.max(1e-6, Number(params.sd ?? 10));
        const tolProb = Math.min(0.999, Math.max(0, Number(params.toleranceProb ?? 0)));
        let n = Math.max(4, Math.ceil(Math.pow((normalQuantile(1 - alpha / 2) * sd) / E, 2)));
        for (let iter = 0; iter < 50000; iter++) {
          const df = n - 1;
          const tCrit = studentTQuantile(1 - alpha / 2, df);
          let achievedHalfWidth: number;
          if (tolProb >= 0.5) {
            const chi2Upper = chiSquareQuantile(tolProb, df);
            achievedHalfWidth = tCrit * sd * Math.sqrt(chi2Upper / (n * df));
          } else {
            achievedHalfWidth = (tCrit * sd) / Math.sqrt(n);
          }
          if (achievedHalfWidth <= E) {
            return {
              power: conf,
              n1: n,
              totalN: n,
              effectSize: E,
              effectLabelEn: 'Half-Width E',
              effectLabelZh: '目标半宽 E',
              extraMetrics: {
                actualHalfWidth: Number(achievedHalfWidth.toFixed(4)),
                toleranceProb: tolProb > 0 ? tolProb : 'Unconditional',
              },
            };
          }
          n++;
        }
      }

      // Wilson score CI half-width for One Proportion
      const p = Math.min(0.999, Math.max(0.001, Number(params.propEst ?? 0.25)));
      const z = normalQuantile(1 - alpha / 2);
      const z2 = z * z;
      let n = Math.max(4, Math.ceil((z2 * p * (1 - p)) / (E * E)));
      const wilsonHalfWidth = (nn: number): number =>
        (z * Math.sqrt(nn * p * (1 - p) + 0.25 * z2)) / (nn + z2);
      while (n > 5 && wilsonHalfWidth(n - 1) <= E) n--;
      while (wilsonHalfWidth(n) > E && n < 10_000_000) n++;

      return {
        power: conf,
        n1: n,
        totalN: n,
        effectSize: E,
        effectLabelEn: 'Half-Width E',
        effectLabelZh: '比例半宽 E',
        extraMetrics: {
          actualWilsonHalfWidth: Number(wilsonHalfWidth(n).toFixed(5)),
          expectedProportion: p,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【置信区间精度法样本量说明】在 ${(Number(row.params.confidenceLevel) * 100).toFixed(1)}% 置信水平下，为控制${row.params.ciTargetType === 'one_mean' ? `单总体均值（规划标准差 σ = ${row.params.sd}${Number(row.params.toleranceProb) >= 0.5 ? `，宽度达标保证概率 ${row.params.toleranceProb}` : ''}）` : `单总体比例（预期率 p = ${row.params.propEst}，Wilson 得分法）`}的双侧置信区间半宽不超过 E = ${row.effectSize}，共需有效样本 N = ${row.totalN} 例。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 无应答率后需抽样 ${row.dropoutAdjustedN} 例。` : ''}`
        : `To achieve a ${(Number(row.params.confidenceLevel) * 100).toFixed(1)}% confidence interval half-width no greater than E = ${row.effectSize} for ${row.params.ciTargetType === 'one_mean' ? `a single mean (planning SD = ${row.params.sd})` : `a single proportion (p = ${row.params.propEst}, Wilson score)`}, N = ${row.totalN} evaluable subjects are required.`,
    generateRCode: (row) =>
      row.params.ciTargetType === 'one_mean'
        ? `# One-Mean Confidence Interval Precision Sample Size Verification
n <- ${row.totalN}; sd <- ${row.params.sd}; conf <- ${row.params.confidenceLevel}; tol <- ${row.params.toleranceProb}
tcrit <- qt(1 - (1 - conf)/2, df = n - 1)
hw <- if (tol >= 0.5) tcrit * sd * sqrt(qchisq(tol, n - 1) / (n * (n - 1))) else tcrit * sd / sqrt(n)
cat(sprintf("N=%d, Achieved Half-Width=%.5f (Target <= %.5f)\\n", n, hw, ${row.effectSize}))`
        : `# One-Proportion Wilson Score CI Half-Width Verification
n <- ${row.totalN}; p <- ${row.params.propEst}; conf <- ${row.params.confidenceLevel}
z <- qnorm(1 - (1 - conf)/2)
hw <- z * sqrt(n * p * (1 - p) + z^2 / 4) / (n + z^2)
cat(sprintf("N=%d, Wilson Half-Width=%.5f (Target <= %.5f)\\n", n, hw, ${row.effectSize}))`,
    generatePythonCode: (row) =>
      row.params.ciTargetType === 'one_mean'
        ? `import math\nfrom scipy import stats
n, sd, conf, tol = ${row.totalN}, ${row.params.sd}, ${row.params.confidenceLevel}, ${row.params.toleranceProb}
tcrit = stats.t.ppf(1 - (1 - conf)/2, n - 1)
hw = tcrit * sd * math.sqrt(stats.chi2.ppf(tol, n - 1) / (n * (n - 1))) if tol >= 0.5 else tcrit * sd / math.sqrt(n)
print(f"N={n}, Achieved Half-Width={hw:.5f} (Target <= ${row.effectSize})")`
        : `import math\nfrom scipy import stats
n, p, conf = ${row.totalN}, ${row.params.propEst}, ${row.params.confidenceLevel}
z = stats.norm.ppf(1 - (1 - conf)/2)
hw = z * math.sqrt(n * p * (1 - p) + z**2 / 4) / (n + z**2)
print(f"N={n}, Wilson Half-Width={hw:.5f} (Target <= ${row.effectSize})")`,
    references: [
      {
        authors: 'Hahn, G. J., & Meeker, W. Q.',
        year: 1991,
        title: 'Statistical Intervals: A Guide for Practitioners',
        journal: 'John Wiley & Sons',
      },
      {
        authors: 'Newcombe, R. G.',
        year: 1998,
        title: 'Two-sided confidence intervals for the single proportion: comparison of seven methods',
        journal: 'Statistics in Medicine, 17(8), 857-872',
      },
    ],
  },
];
