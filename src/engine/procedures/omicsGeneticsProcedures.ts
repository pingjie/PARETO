import {
  binomialUpperTail,
  chiSquareQuantile,
  fDistQuantile,
  negativeBinomialUpperTail,
  nonCentralChiSquareCdf,
  nonCentralFCdf,
  normalCdf,
  normalQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

/**
 * Solve Jung (2005) / Bi & Liu (2016) self-consistent Benjamini-Hochberg FDR per-gene alpha*
 * satisfying alpha* = [fdr * m1 * singleGenePower(alpha*)] / [m0 * (1 - fdr)].
 */
function solveBhPerComparisonAlpha(
  fdr: number,
  mTotal: number,
  m1: number,
  evalPowerAtAlpha: (alphaPerTest: number) => number
): { alphaStar: number; avgPower: number } {
  const clampedFdr = Math.min(0.95, Math.max(1e-10, fdr));
  const m0 = Math.max(1, mTotal - m1);
  const ratioCoef = (clampedFdr * m1) / (m0 * (1 - clampedFdr));

  if (ratioCoef >= 0.9999) {
    const aCap = 0.9999;
    return { alphaStar: aCap, avgPower: evalPowerAtAlpha(aCap) };
  }

  const gLog = (logA: number): number => {
    const a = Math.exp(logA);
    return ratioCoef * evalPowerAtAlpha(a) - a;
  };

  let lo = Math.log(1e-15);
  let hi = Math.log(Math.min(0.9999, ratioCoef + 1e-12));
  let alphaStar = 1e-15;

  if (gLog(lo) > 0) {
    for (let iter = 0; iter < 32; iter++) {
      const mid = 0.5 * (lo + hi);
      if (gLog(mid) >= 0) lo = mid;
      else hi = mid;
    }
    alphaStar = Math.exp(0.5 * (lo + hi));
  }

  return { alphaStar, avgPower: evalPowerAtAlpha(alphaStar) };
}

/**
 * Exact 4-Cumulant Liu, Tang & Zhang (2009) Non-Central Chi-Square Approximation
 * (Identical to CRAN CompQuadForm::liu & SKAT analytical power engine, Comput Stat Data Anal 53:853-856)
 * Matches the first four cumulants (c1, c2, c3, c4) of Q = sum_j lambda_j * chi^2_1(delta_j)
 * to a shifted/scaled non-central chi-square chi^2_l(deltaStar); exact when eigenvalues/deltas are homogeneous.
 */
function liuQuadraticFormTail(
  critQ: number,
  weights: number[],
  nonCentralities: number[]
): number {
  let c1 = 0;
  let c2 = 0;
  let c3 = 0;
  let c4 = 0;
  for (let j = 0; j < weights.length; j++) {
    const lam = weights[j];
    const d = nonCentralities[j];
    const lam2 = lam * lam;
    c1 += lam * (1 + d);
    c2 += lam2 * (1 + 2 * d);
    c3 += lam2 * lam * (1 + 3 * d);
    c4 += lam2 * lam2 * (1 + 4 * d);
  }
  if (c2 <= 1e-18) return critQ <= c1 ? 1 : 0;

  const s1 = c3 / Math.pow(c2, 1.5);
  const s2 = c4 / (c2 * c2);
  const muQ = c1;
  const sigmaQ = Math.sqrt(2 * c2);

  let dfL: number;
  let deltaStar: number;
  if (s1 * s1 > s2 + 1e-14) {
    const a = 1 / (s1 - Math.sqrt(s1 * s1 - s2));
    deltaStar = Math.max(0, s1 * a * a * a - a * a);
    dfL = Math.max(0.5, a * a - 2 * deltaStar);
  } else {
    deltaStar = 0;
    dfL = Math.max(0.5, 1 / Math.max(1e-14, s1 * s1));
  }

  const muX = dfL + deltaStar;
  const sigmaX = Math.sqrt(2 * (dfL + 2 * deltaStar));
  const tStar = (critQ - muQ) / sigmaQ;
  const xMapped = tStar * sigmaX + muX;
  if (xMapped <= 0) return 1;
  return Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(xMapped, dfL, deltaStar)));
}

function liuNullCriticalValue(alpha: number, weights: number[]): number {
  let c1 = 0;
  let c2 = 0;
  let c3 = 0;
  for (const lam of weights) {
    const lam2 = lam * lam;
    c1 += lam;
    c2 += lam2;
    c3 += lam2 * lam;
  }
  const s1 = c3 / Math.pow(Math.max(1e-18, c2), 1.5);
  const dfL = Math.max(0.5, 1 / Math.max(1e-14, s1 * s1));
  const qChi = chiSquareQuantile(1 - alpha, dfL);
  const sigmaQ = Math.sqrt(2 * c2);
  const sigmaX = Math.sqrt(2 * dfL);
  return c1 + ((qChi - dfL) / sigmaX) * sigmaQ;
}

export const OMICS_GENETICS_PROCEDURES: ProcedureDefinition[] = [
  // 1. Bulk RNA-Seq Negative Binomial Count Differential Expression (RNASeqPower / BH-FDR)
  {
    id: 'rnaseq-nb-de',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Bulk RNA-Seq Negative Binomial Count Differential Expression (RNASeqPower & BH-FDR)',
    nameZh: 'Bulk RNA-Seq 负二项计数差异表达样本量（RNASeqPower 测序深度 × 离散度 & BH-FDR）',
    summaryEn:
      'Sample size and power for Negative Binomial count RNA-seq differential expression incorporating per-gene read coverage (depth μ), biological coefficient of variation (CV = √φ), fold-change, and optional transcriptome-wide Benjamini-Hochberg FDR control.',
    summaryZh:
      '针对高通量转录组 Bulk RNA-Seq 负二项（Negative Binomial）计数模型，显式纳入目标转录本测序覆盖深度 μ、生物学变异系数 CV（离散度 φ = CV²）、表达倍数变化（Fold-Change）及可选全转录组 Benjamini-Hochberg 假发现率（FDR）控制。',
    formulaLatex:
      '(z_{1-\\alpha^*/2} + z_{1-\\beta})^2 = \\frac{[\\ln(\\text{FC})]^2}{\\dfrac{1/\\mu_1 + \\psi_1^2}{n_1} + \\dfrac{1/\\mu_2 + \\psi_2^2}{n_2}}, \\quad \\operatorname{Var}(Y_{ij}) = \\mu_i + \\psi_i^2 \\mu_i^2',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'foldChange',
    effectSearchBounds: () => [1.05, 15.0],
    minN1: 2,
    parameters: [
      {
        key: 'testScale',
        labelEn: 'Testing Framework',
        labelZh: '多重检验与方差框架',
        hintEn: 'Hart et al. (2013) Bioconductor RNASeqPower single-gene score test or transcriptome-wide BH-FDR',
        hintZh: 'Hart (2013) RNASeqPower 经典模型，或全转录组 m 基因 Benjamini-Hochberg FDR 控制模型',
        type: 'select',
        defaultValue: 'hart_single',
        options: [
          {
            value: 'hart_single',
            labelEn: 'Single-Feature / Pre-Adjusted Alpha (Bioconductor RNASeqPower::rnapower)',
            labelZh: '单特征 / 预设显著性阈值（精确对标 Bioconductor RNASeqPower）',
          },
          {
            value: 'nb_bh_fdr',
            labelEn: 'Transcriptome-Wide Benjamini-Hochberg FDR Control (Bi & Liu 2016)',
            labelZh: '全转录组 Benjamini-Hochberg FDR 假发现率自适应控制',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power / Average DE Sensitivity (1 - β)',
        labelZh: '目标统计把握度 / 平均检出灵敏度 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90（支持网格输入如 0.80, 0.90）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Alpha (α) or Target FDR (f*)',
        labelZh: '双侧显著性水准 α 或目标假发现率 FDR (f*)',
        hintEn: 'Two-sided α in RNASeqPower mode (e.g. 0.05, 0.001), or target BH-FDR in transcriptome mode',
        hintZh: '单特征模式下为双侧 α（如 0.05, 0.001），全转录组模式下为目标 BH-FDR（如 0.05）',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-8,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'readDepth',
        labelEn: 'Mean Read Count / Coverage Depth per Gene (μ)',
        labelZh: '目标基因平均测序读数覆盖深度 (μ)',
        hintEn: 'Expected mapped read count for target transcript (e.g. 20 for moderate expression, 5 for low)',
        hintZh: '目标基因在单样本中的平均有效比对 Reads 数（中等表达约 20~50，低表达约 5~10）',
        type: 'number',
        defaultValue: 20,
        min: 0.5,
        max: 100000,
        step: 5,
        allowGrid: true,
      },
      {
        key: 'foldChange',
        labelEn: 'Target Expression Fold-Change (FC > 1)',
        labelZh: '目标表达倍数变化 (Fold-Change > 1)',
        hintEn: 'Relative expression ratio μ2/μ1 (e.g. 1.5, 2.0; symmetric to 1/FC)',
        hintZh: '两组表达丰度比值（如 2.0 代表上调 2 倍或下调至 0.5，支持网格如 1.5, 2.0）',
        type: 'number',
        defaultValue: 2.0,
        min: 1.05,
        max: 50,
        step: 0.25,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'cvBio1',
        labelEn: 'Biological Coefficient of Variation in Group 1 (CV = √φ)',
        labelZh: '组 1 生物学变异系数 (CV = √离散度 φ)',
        hintEn: '0.1 for inbred mice/cell lines, 0.4 for human tissues, 0.6+ for heterogeneous clinical cohorts',
        hintZh: '细胞系/近交系动物约 0.1~0.2，人类组织/临床队列通常 0.4~0.6（NB 离散度 φ = CV²）',
        type: 'number',
        defaultValue: 0.4,
        min: 0.01,
        max: 3.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'cvBio2',
        labelEn: 'Biological CV in Group 2 (0 = Equal to Group 1)',
        labelZh: '组 2 生物学变异系数（填 0 表示与组 1 相同）',
        hintEn: 'Set 0 to match Group 1 CV, or specify distinct treatment/disease group CV',
        hintZh: '填 0 默认两组 CV 相等；若疾病组异质性更高可单独指定',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 3.0,
        step: 0.05,
      },
      {
        key: 'totalGenes',
        labelEn: 'Total Expressed Genes Tested (m)',
        labelZh: '纳入检验的表达基因总数 (m)',
        hintEn: 'Typical filtered protein-coding transcriptome: 12,000–20,000 genes',
        hintZh: '过滤低表达后的有效检验基因总数（人类转录组通常 12,000~20,000）',
        type: 'number',
        defaultValue: 15000,
        min: 50,
        max: 200000,
        step: 1000,
        visibleWhen: (v) => String(v.testScale ?? 'hart_single') === 'nb_bh_fdr',
      },
      {
        key: 'deGenes',
        labelEn: 'Expected True Differentially Expressed Genes (m1)',
        labelZh: '预期真实差异表达基因数 (m1)',
        hintEn: 'Expected non-null DE genes (e.g. 150 to 500)',
        hintZh: '预期存在真实生物学差异的基因数量（如 150~500）',
        type: 'number',
        defaultValue: 300,
        min: 1,
        max: 50000,
        step: 50,
        visibleWhen: (v) => String(v.testScale ?? 'hart_single') === 'nb_bh_fdr',
      },
      {
        key: 'n1',
        labelEn: 'Biological Replicates in Group 1 (n1)',
        labelZh: '组 1 生物学重复样本数 (n1)',
        hintEn: 'Biological subjects/replicates in control group',
        hintZh: '对照组独立生物学重复样本数',
        type: 'number',
        defaultValue: 12,
        min: 2,
        max: 10000,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (R = n2 / n1)',
        labelZh: '两组样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for balanced groups',
        hintZh: '1.0 表示两组等样本量',
        type: 'number',
        defaultValue: 1,
        min: 0.1,
        max: 10,
        step: 0.5,
      },
      {
        key: 'dropoutRate',
        labelEn: 'QC Failure / Sample Attrition Rate',
        labelZh: '样本质控剔除 / 建库失败率',
        hintEn: 'Proportion of samples failing RIN/library QC (e.g. 0.05)',
        hintZh: '预期因 RNA 降解（RIN 过低）或测序质控不合格剔除的比例（如 0.05）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const mode = String(params.testScale ?? 'hart_single');
      const alpha = Math.min(0.95, Math.max(1e-12, Number(params.alpha ?? 0.05)));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(2, Math.ceil(n1 * ratio));
      const depth = Math.max(0.1, Number(params.readDepth ?? 20));
      const rawFc = Math.max(1e-4, Number(params.foldChange ?? 2.0));
      const fc = rawFc < 1 ? 1 / rawFc : Math.max(1.0001, rawFc);
      const logFc = Math.abs(Math.log(fc));
      const cv1 = Math.max(0.001, Number(params.cvBio1 ?? 0.4));
      const rawCv2 = Number(params.cvBio2 ?? 0);
      const cv2 = rawCv2 > 0 ? rawCv2 : cv1;

      if (mode === 'hart_single') {
        // Exact Hart, Therneau et al. (2013) Bioconductor RNASeqPower::rnapower score variance
        const se = Math.sqrt((1 / depth + cv1 * cv1) / n1 + (1 / depth + cv2 * cv2) / n2);
        const zCrit = normalQuantile(1 - alpha / 2);
        const zStat = logFc / se;
        const pwr = Math.min(
          1,
          Math.max(0, normalCdf(zStat - zCrit) + normalCdf(-zStat - zCrit))
        );
        return {
          power: pwr,
          n1,
          n2,
          totalN: n1 + n2,
          effectSize: Number(fc.toFixed(4)),
          effectLabelEn: 'Fold-Change (FC)',
          effectLabelZh: '表达倍数 (FC)',
          extraMetrics: {
            dispersionPhi1: Number((cv1 * cv1).toFixed(4)),
            saturationDepthRule: Math.ceil(5 / (cv1 * cv1)),
            perGeneAlphaStar: alpha,
          },
        };
      }

      // Transcriptome-wide Benjamini-Hochberg FDR control with NB group-specific counts (Bi & Liu 2016)
      const mTotal = Math.max(20, Math.round(Number(params.totalGenes ?? 15000)));
      const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 300))));
      const mu2 = depth * fc;
      const seNb = Math.sqrt((1 / depth + cv1 * cv1) / n1 + (1 / mu2 + cv2 * cv2) / n2);

      const evalAtAlpha = (aPerGene: number): number => {
        const clamped = Math.min(0.9999, Math.max(1e-15, aPerGene));
        const zC = normalQuantile(1 - clamped / 2);
        const zS = logFc / seNb;
        return Math.min(1, Math.max(0, normalCdf(zS - zC) + normalCdf(-zS - zC)));
      };

      const { alphaStar, avgPower } = solveBhPerComparisonAlpha(
        alpha,
        mTotal,
        m1,
        evalAtAlpha
      );

      return {
        power: avgPower,
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: Number(fc.toFixed(4)),
        effectLabelEn: 'Fold-Change (FC)',
        effectLabelZh: '表达倍数 (FC)',
        extraMetrics: {
          dispersionPhi1: Number((cv1 * cv1).toFixed(4)),
          perGeneAlphaStar: Number(alphaStar.toExponential(3)),
          expectedTrueDeGenes: Number((m1 * avgPower).toFixed(1)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const mode = String(p.testScale ?? 'hart_single');
      if (lang === 'zh') {
        return mode === 'hart_single'
          ? `依据 Hart et al. (2013) 负二项计数转录组样本量模型（RNASeqPower），在目标转录本平均测序深度 μ = ${p.readDepth} reads、组内生物学变异系数 CV = ${p.cvBio1}（离散度 φ = ${row.extraMetrics?.dispersionPhi1}）、目标表达倍数变化 FC = ${row.effectSize} 及双侧显著性水准 α = ${row.alpha} 条件下，每组分别纳入 n1 = ${row.n1} 与 n2 = ${row.n2} 例独立生物学重复（总样本量 N = ${row.totalN}），检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%（注：超过 5/CV² ≈ ${row.extraMetrics?.saturationDepthRule} reads 的测序深度对效能提升边际递减，增加生物学重复更有效）。`
          : `依据负二项计数全转录组差异表达 FDR 控制模型（Bi & Liu 2016 / Hart et al. 2013），在检测总基因数 m = ${p.totalGenes}（预期真实差异基因 m1 = ${p.deGenes}）、基准平均测序深度 μ = ${p.readDepth}、生物学 CV = ${p.cvBio1}、倍数变化 FC = ${row.effectSize}、控制 Benjamini-Hochberg FDR ≤ ${row.alpha} 条件下，每组需 n1 = ${row.n1} 与 n2 = ${row.n2} 例生物学重复（总 N = ${row.totalN}，单基因等效阈值 α* = ${row.extraMetrics?.perGeneAlphaStar}），平均差异基因检出灵敏度为 ${(row.achievedPower * 100).toFixed(2)}%（预期检出 ${row.extraMetrics?.expectedTrueDeGenes} 个真阳性基因）。`;
      }
      return mode === 'hart_single'
        ? `Under the Negative Binomial RNA-seq score model of Hart et al. (2013, RNASeqPower) with mean per-gene read coverage μ = ${p.readDepth}, biological CV = ${p.cvBio1} (dispersion φ = ${row.extraMetrics?.dispersionPhi1}), target fold-change FC = ${row.effectSize}, and two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}) provide ${(row.achievedPower * 100).toFixed(2)}% power (sequencing depth saturation rule 5/CV² ≈ ${row.extraMetrics?.saturationDepthRule} reads).`
        : `For transcriptome-wide Negative Binomial RNA-seq differential expression across m = ${p.totalGenes} genes (m1 = ${p.deGenes} true DE genes) with baseline read depth μ = ${p.readDepth}, biological CV = ${p.cvBio1}, and fold-change FC = ${row.effectSize}, controlling Benjamini-Hochberg FDR at ${row.alpha} with n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}, per-gene α* = ${row.extraMetrics?.perGeneAlphaStar}) achieves ${(row.achievedPower * 100).toFixed(2)}% average sensitivity (${row.extraMetrics?.expectedTrueDeGenes} expected true discoveries).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const cv1 = Number(p.cvBio1 ?? 0.4);
      const cv2 = Number(p.cvBio2 ?? 0) > 0 ? Number(p.cvBio2) : cv1;
      const mode = String(p.testScale ?? 'hart_single');
      const alphaStar = mode === 'hart_single' ? row.alpha : Number(row.extraMetrics?.perGeneAlphaStar ?? 0.001);
      return `# R Verification: Bulk RNA-Seq Negative Binomial Power (Hart et al. 2013 / RNASeqPower)
depth <- ${p.readDepth}; fc <- ${row.effectSize}; cv1 <- ${cv1}; cv2 <- ${cv2}
n1 <- ${row.n1}; n2 <- ${row.n2}; alpha_star <- ${alphaStar}
mu2 <- ${mode === 'hart_single' ? 'depth' : 'depth * fc'}
se <- sqrt((1 / depth + cv1^2) / n1 + (1 / mu2 + cv2^2) / n2)
z_crit <- qnorm(1 - alpha_star / 2)
z_stat <- abs(log(fc)) / se
power_nb <- pnorm(z_stat - z_crit) + pnorm(-z_stat - z_crit)
cat(sprintf("n1=%d, n2=%d | Achieved NB RNA-Seq Power = %.6f\\n", n1, n2, power_nb))
# Optional Bioconductor cross-check (hart_single mode):
# if (requireNamespace("RNASeqPower", quietly = TRUE))
#   print(RNASeqPower::rnapower(depth = depth, n = n1, n2 = n2, cv = cv1, cv2 = cv2, effect = fc, alpha = alpha_star))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const cv1 = Number(p.cvBio1 ?? 0.4);
      const cv2 = Number(p.cvBio2 ?? 0) > 0 ? Number(p.cvBio2) : cv1;
      const mode = String(p.testScale ?? 'hart_single');
      const alphaStar = mode === 'hart_single' ? row.alpha : Number(row.extraMetrics?.perGeneAlphaStar ?? 0.001);
      return `# Python Verification: Bulk RNA-Seq Negative Binomial Power (Hart et al. 2013)
import math
from scipy.stats import norm

depth, fc, cv1, cv2 = ${p.readDepth}, ${row.effectSize}, ${cv1}, ${cv2}
n1, n2, alpha_star = ${row.n1}, ${row.n2}, ${alphaStar}
mu2 = depth if "${mode}" == "hart_single" else depth * fc
se = math.sqrt((1.0 / depth + cv1**2) / n1 + (1.0 / mu2 + cv2**2) / n2)
z_crit = norm.ppf(1.0 - alpha_star / 2.0)
z_stat = abs(math.log(fc)) / se
pwr = norm.cdf(z_stat - z_crit) + norm.cdf(-z_stat - z_crit)
print(f"n1={n1}, n2={n2} | Achieved NB RNA-Seq Power = {pwr:.6f}")`;
    },
    references: [
      {
        authors: 'Hart SN, Therneau TM, Zhang Y, Poland GA, Kocher JPA',
        year: 2013,
        title: 'Calculating sample size estimates for RNA sequencing data',
        journal: 'Journal of Computational Biology 20(12):970-978 (Bioconductor RNASeqPower)',
      },
      {
        authors: 'Bi R, Liu P',
        year: 2016,
        title: 'Sample size calculation while controlling false discovery rate for differential expression analysis with RNA-sequencing data',
        journal: 'BMC Bioinformatics 17:146',
      },
    ],
  },

  // 2. Single-Cell RNA-Seq Multi-Donor Pseudobulk & Budget Optimizer (scPower Framework)
  {
    id: 'scrnaseq-pseudobulk-design',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Single-Cell RNA-Seq Multi-Donor Pseudobulk & Cost Optimizer (scPower Framework)',
    nameZh: '单细胞转录组 scRNA-Seq 多供体 Pseudobulk 样本量与测序预算优化（scPower 框架）',
    summaryEn:
      'Cell-type-specific multi-donor scRNA-seq experimental design avoiding single-cell pseudoreplication: decomposes overall DEG sensitivity into Negative Binomial pseudobulk expression probability and BH-FDR DE power across donors × cells/donor × reads/cell with fixed-budget Pareto optimization.',
    summaryZh:
      '面向多供体单细胞转录组（scRNA-Seq）细胞亚群特异差异表达设计（规避单细胞伪重复偏倚）：按 Schmid et al. (2021, scPower) 将总体检出把握度分解为亚群 Pseudobulk 表达检出概率与负二项差异检验效能乘积，并在同测序预算下给出供体数 × 每供体捕获细胞数 × 测序深度的最优配置建议。',
    formulaLatex:
      'P_{\\text{overall}} = P_{\\text{expr}}(N, c_{\\text{ct}}, r) \\cdot P_{\\text{DE}}\\left(n_1, n_2, \\text{FC}, \\sigma_{\\text{pb}}^2\\right), \\quad \\sigma_{\\text{pb}}^2 = \\psi_{\\text{bio}}^2 + \\frac{1}{c_{\\text{ct}}\\mu_{\\text{cell}}(r)} + \\frac{\\psi_{\\text{cell}}^2}{c_{\\text{ct}}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'foldChange',
    effectSearchBounds: () => [1.08, 12.0],
    minN1: 3,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Overall DEG Detection Power (P_expr × P_DE)',
        labelZh: '目标总体差异基因检出把握度 (P_expr × P_DE)',
        hintEn: 'Target combined expression + DE sensitivity (e.g. 0.80)',
        hintZh: '同时满足“亚群有效表达检出”与“FDR 显著差异”的综合把握度（常用 0.80）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.3,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Target Benjamini-Hochberg FDR (f*)',
        labelZh: '目标假发现率 BH-FDR (f*)',
        hintEn: '0.05 Benjamini-Hochberg FDR across expressed cell-type genes',
        hintZh: '细胞亚群表达基因多重检验假发现率阈值（常用 0.05）',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-6,
        max: 0.25,
        step: 0.01,
      },
      {
        key: 'cellsPerDonor',
        labelEn: 'Captured Total Cells per Donor (N_cells)',
        labelZh: '每例供体捕获单细胞总数 (N_cells)',
        hintEn: 'Total QC-passing single cells profiled per donor (e.g. 3000 to 10000)',
        hintZh: '每例受试者/供体质控后捕获的总细胞数（10x Chromium 常用 3000~10000）',
        type: 'number',
        defaultValue: 4000,
        min: 50,
        max: 200000,
        step: 500,
        allowGrid: true,
      },
      {
        key: 'cellTypeFreq',
        labelEn: 'Target Cell-Type Proportion (π_ct)',
        labelZh: '目标细胞亚群占比 (π_ct)',
        hintEn: 'Fraction of total cells belonging to target lineage/subcluster (e.g. 0.10 for 10%)',
        hintZh: '目标细胞亚群占总捕获细胞的比例（如 0.10 表示占 10% 的亚群，0.03 表示罕见亚群）',
        type: 'number',
        defaultValue: 0.1,
        min: 0.002,
        max: 1.0,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'readsPerCell',
        labelEn: 'Sequencing Depth (Reads per Cell)',
        labelZh: '单细胞平均测序深度 (Reads / Cell)',
        hintEn: 'Raw reads sequenced per cell (e.g. 20000–50000 for 10x droplet)',
        hintZh: '每个单细胞平均测序 Reads 数（常用 20,000~50,000；浅测多细胞往往优于深测少细胞）',
        type: 'number',
        defaultValue: 25000,
        min: 2000,
        max: 500000,
        step: 5000,
        allowGrid: true,
      },
      {
        key: 'meanUmiSat',
        labelEn: 'Saturated Mean UMI per Cell for Target Gene (μ_sat)',
        labelZh: '目标基因单细胞饱和平均 UMI 数 (μ_sat)',
        hintEn: 'Expected UMI transcripts/cell at full saturation (e.g. 0.15 for moderate scRNA gene)',
        hintZh: '测序饱和时目标基因在单个目标细胞内的平均 UMI 分子数（中等表达基因约 0.10~0.50）',
        type: 'number',
        defaultValue: 0.15,
        min: 0.005,
        max: 50,
        step: 0.05,
      },
      {
        key: 'minPseudobulkCount',
        labelEn: 'Minimum Pseudobulk UMI Cutoff per Donor (C_min)',
        labelZh: '单供体 Pseudobulk 表达过滤最小 UMI 阈值 (C_min)',
        hintEn: 'scPower default >10 UMIs (enter 11) in >=50% donors; set 0 to skip expression filtering',
        hintZh: 'scPower 默认要求 ≥50% 供体亚群汇总 UMI ≥ 10（填 10）；填 0 表示不做低表达过滤',
        type: 'number',
        defaultValue: 10,
        min: 0,
        max: 500,
        step: 5,
      },
      {
        key: 'foldChange',
        labelEn: 'Inter-Group Fold-Change within Cell Type (FC > 1)',
        labelZh: '细胞亚群组间差异表达倍数 (FC > 1)',
        hintEn: 'Expected fold-change between conditions (e.g. 1.5 or 2.0)',
        hintZh: '疾病组与对照组在该细胞亚群内的表达倍数比值（如 1.5 或 2.0）',
        type: 'number',
        defaultValue: 1.6,
        min: 1.05,
        max: 20,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'cvDonorBio',
        labelEn: 'Inter-Donor Biological CV (ψ_bio)',
        labelZh: '供体间生物学变异系数 (ψ_bio)',
        hintEn: 'Subject-to-subject biological CV in pseudobulk expression (e.g. 0.35)',
        hintZh: '不同个体/受试者间的真实生物学表达变异系数（人类队列常取 0.30~0.50）',
        type: 'number',
        defaultValue: 0.35,
        min: 0.02,
        max: 2.5,
        step: 0.05,
      },
      {
        key: 'totalGenes',
        labelEn: 'Expressed Genes Tested in Cell Type (m)',
        labelZh: '该亚群纳入检验的表达基因数 (m)',
        hintEn: 'Typically 5,000–10,000 expressed genes in a single cell type',
        hintZh: '单个细胞亚群内检出并纳入差异检验的基因总数（通常 5,000~10,000）',
        type: 'number',
        defaultValue: 8000,
        min: 50,
        max: 50000,
        step: 500,
      },
      {
        key: 'deGenes',
        labelEn: 'Expected True DEGs in Cell Type (m1)',
        labelZh: '该亚群预期真实差异表达基因数 (m1)',
        hintEn: 'Expected cell-type specific DEGs (e.g. 160)',
        hintZh: '该细胞亚群内预期存在真实差异表达的基因数（如 160）',
        type: 'number',
        defaultValue: 160,
        min: 1,
        max: 10000,
        step: 20,
      },
      {
        key: 'libCostUsd',
        labelEn: 'Library Prep Cost per Sample (USD)',
        labelZh: '单样本建库成本（美元/样本，支持复用填摊薄价）',
        hintEn: 'e.g. 1500 for singleplex 10x lane, or 350 for multiplexed/hashtagged donor',
        hintZh: '单通道建库约 1500，若采用 Cell Hashing / Demuxlet 混样可填每供体摊薄建库费如 350',
        type: 'number',
        defaultValue: 450,
        min: 0,
        max: 20000,
        step: 50,
      },
      {
        key: 'seqCostPerMReadsUsd',
        labelEn: 'Sequencing Cost per Million Reads (USD)',
        labelZh: '每百万 Reads 测序成本（美元 / M reads）',
        hintEn: 'NovaSeq X / S4 cost per 1M paired reads (e.g. 2.5 USD)',
        hintZh: '高通量测序每百万 Reads 单价（如 NovaSeq 约 2.0~3.5 美元）',
        type: 'number',
        defaultValue: 2.5,
        min: 0,
        max: 100,
        step: 0.5,
      },
      {
        key: 'n1',
        labelEn: 'Donors / Biological Samples in Group 1 (n1)',
        labelZh: '组 1 独立供体样本数 (n1)',
        hintEn: 'Number of donors in control condition',
        hintZh: '对照组独立供体/患者人数',
        type: 'number',
        defaultValue: 12,
        min: 3,
        max: 5000,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Donor Allocation Ratio (R = n2 / n1)',
        labelZh: '供体样本分配比 (R = n2 / n1)',
        hintEn: '1.0 for balanced case-control cohorts',
        hintZh: '1.0 表示两组等供体人数',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.5,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Donor / Sample QC Attrition Rate',
        labelZh: '供体样本质控失败率',
        hintEn: 'Fraction of donor samples lost to low cell viability',
        hintZh: '预期因细胞活性低或捕获失败剔除的供体比例',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.6,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const fdr = Math.min(0.5, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const ratio = Math.max(0.2, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(3, Math.ceil(n1 * ratio));
      const totalDonors = n1 + n2;
      const cellsPerDonor = Math.max(10, Number(params.cellsPerDonor ?? 4000));
      const piCt = Math.min(1, Math.max(0.0005, Number(params.cellTypeFreq ?? 0.1)));
      const readsPerCell = Math.max(500, Number(params.readsPerCell ?? 25000));
      const muSat = Math.max(0.001, Number(params.meanUmiSat ?? 0.15));
      const cMin = Math.max(0, Math.round(Number(params.minPseudobulkCount ?? 10)));
      const rawFc = Math.max(1.001, Number(params.foldChange ?? 1.6));
      const fc = rawFc < 1 ? 1 / rawFc : rawFc;
      const logFc = Math.abs(Math.log(fc));
      const cvBio = Math.max(0.01, Number(params.cvDonorBio ?? 0.35));
      const phiBio = cvBio * cvBio;
      const mTotal = Math.max(20, Math.round(Number(params.totalGenes ?? 8000)));
      const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 160))));
      const libCost = Math.max(0, Number(params.libCostUsd ?? 450));
      const seqCostPerM = Math.max(0, Number(params.seqCostPerMReadsUsd ?? 2.5));

      const evalSetup = (donors1: number, donors2: number, nCells: number, nReads: number) => {
        const dTot = donors1 + donors2;
        const cCt = Math.max(0.5, nCells * piCt);
        // Droplet UMI saturation curve (half-saturation ~15,000 reads/cell)
        const muCell = muSat * (nReads / (nReads + 15000));
        const muPb1 = cCt * muCell;
        const muPb2 = muPb1 * fc;
        const meanPb = 0.5 * (muPb1 + muPb2);

        let pExpr = 1.0;
        if (cMin > 0) {
          const pDonor1 = negativeBinomialUpperTail(cMin, muPb1, phiBio);
          const pDonor2 = negativeBinomialUpperTail(cMin, muPb2, phiBio);
          const pDonorAvg = (donors1 * pDonor1 + donors2 * pDonor2) / dTot;
          const reqDonors = Math.max(1, Math.ceil(0.5 * dTot));
          pExpr = binomialUpperTail(reqDonors, dTot, pDonorAvg);
        }

        // Within-donor cell heterogeneity term (typical cell-level overdispersion ~0.5 / c_ct)
        const withinCellVar = 0.25 / cCt;
        const var1 = phiBio + 1 / Math.max(1e-6, muPb1) + withinCellVar;
        const var2 = phiBio + 1 / Math.max(1e-6, muPb2) + withinCellVar;
        const se = Math.sqrt(var1 / donors1 + var2 / donors2);

        const { alphaStar, avgPower: pDe } = solveBhPerComparisonAlpha(
          fdr,
          mTotal,
          m1,
          (aTest) => {
            const zC = normalQuantile(1 - Math.min(0.9999, Math.max(1e-15, aTest)) / 2);
            const zS = logFc / se;
            return Math.min(1, Math.max(0, normalCdf(zS - zC) + normalCdf(-zS - zC)));
          }
        );

        return {
          overallPower: Math.min(1, Math.max(0, pExpr * pDe)),
          pExpr,
          pDe,
          cCt,
          meanPb,
          alphaStar,
        };
      };

      const cur = evalSetup(n1, n2, cellsPerDonor, readsPerCell);
      const costPerDonor = libCost + (cellsPerDonor * readsPerCell * seqCostPerM) / 1_000_000;
      const totalBudgetUsd = totalDonors * costPerDonor;

      // Iso-budget Pareto sweep (scPower Fig. 4): find best (cells/donor, reads/cell) at same totalBudgetUsd
      let bestIsoPower = cur.overallPower;
      let optDonors1 = n1;
      let optCells = cellsPerDonor;
      let optReads = readsPerCell;
      if (totalBudgetUsd > 0 && costPerDonor > 0) {
        for (const candCells of [2000, 4000, 8000]) {
          for (const candReads of [15000, 25000, 40000]) {
            const candCostPerDonor =
              libCost + (candCells * candReads * seqCostPerM) / 1_000_000;
            if (candCostPerDonor <= 0) continue;
            const maxTotDonors = Math.floor(totalBudgetUsd / candCostPerDonor);
            const candN1 = Math.floor(maxTotDonors / (1 + ratio));
            const candN2 = Math.ceil(candN1 * ratio);
            if (candN1 < 3 || candN2 < 3) continue;
            const candRes = evalSetup(candN1, candN2, candCells, candReads);
            if (candRes.overallPower > bestIsoPower + 1e-4) {
              bestIsoPower = candRes.overallPower;
              optDonors1 = candN1;
              optCells = candCells;
              optReads = candReads;
            }
          }
        }
      }

      return {
        power: cur.overallPower,
        n1,
        n2,
        totalN: totalDonors,
        effectSize: Number(fc.toFixed(4)),
        effectLabelEn: 'Cell-Type Fold-Change',
        effectLabelZh: '亚群差异倍数 (FC)',
        extraMetrics: {
          targetCellsPerDonor: Math.round(cur.cCt),
          pseudobulkMeanUmi: Number(cur.meanPb.toFixed(1)),
          expressionProb: Number(cur.pExpr.toFixed(4)),
          conditionalDePower: Number(cur.pDe.toFixed(4)),
          estimatedCostUsd: Math.round(totalBudgetUsd),
          isoBudgetOptAllocation: `${optDonors1}/arm × ${optCells} cells × ${optReads / 1000}k reads (${(bestIsoPower * 100).toFixed(1)}%)`,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return `依据多供体单细胞转录组 Pseudobulk 实验设计模型（Schmid et al. 2021, scPower），针对占比 π = ${Number(p.cellTypeFreq) * 100}% 的目标细胞亚群（每供体捕获 ${p.cellsPerDonor} 细胞 → 预期目标亚群 ${m.targetCellsPerDonor} 细胞/供体，测序深度 ${p.readsPerCell} reads/cell，亚群汇总均值 ${m.pseudobulkMeanUmi} UMIs），在供体间生物 CV = ${p.cvDonorBio}、组间差异倍数 FC = ${row.effectSize}、控制 BH-FDR ≤ ${row.alpha}（m = ${p.totalGenes}, m1 = ${p.deGenes}）条件下，配置 n1 = ${row.n1} 与 n2 = ${row.n2} 例独立供体（总供体 N = ${row.totalN}，预估建库+测序总经费约 $${m.estimatedCostUsd} USD）可获得总体检出把握度 ${(row.achievedPower * 100).toFixed(2)}%（其中表达检出概率 P_expr = ${m.expressionProb}，条件差异检验效能 P_DE = ${m.conditionalDePower}；同等预算最优参数参考：${m.isoBudgetOptAllocation}）。`;
      }
      return `Following the multi-donor scRNA-seq pseudobulk framework (Schmid et al. 2021, scPower) for a target cell population at frequency π = ${Number(p.cellTypeFreq) * 100}% (${p.cellsPerDonor} total cells/donor → ${m.targetCellsPerDonor} target cells/donor at ${p.readsPerCell} reads/cell; mean pseudobulk count ${m.pseudobulkMeanUmi} UMIs), with inter-donor CV = ${p.cvDonorBio}, fold-change FC = ${row.effectSize}, and BH-FDR = ${row.alpha} across m = ${p.totalGenes} genes (m1 = ${p.deGenes} DEGs), enrolling n1 = ${row.n1} and n2 = ${row.n2} independent donors (total N = ${row.totalN} donors; estimated library + sequencing cost $${m.estimatedCostUsd} USD) achieves ${(row.achievedPower * 100).toFixed(2)}% overall detection power (P_expr = ${m.expressionProb} × P_DE = ${m.conditionalDePower}; iso-budget Pareto check: ${m.isoBudgetOptAllocation}).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# R Verification: Multi-Donor scRNA-Seq Pseudobulk Power (Schmid et al. 2021 scPower decomposition)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
c_ct <- ${p.cellsPerDonor} * ${p.cellTypeFreq}
mu_cell <- ${p.meanUmiSat} * (${p.readsPerCell} / (${p.readsPerCell} + 15000))
fc <- ${row.effectSize}; phi_bio <- (${p.cvDonorBio})^2; c_min <- ${p.minPseudobulkCount}
mu_pb1 <- c_ct * mu_cell; mu_pb2 <- mu_pb1 * fc
p_expr <- if (c_min <= 0) 1 else {
  p1 <- 1 - pnbinom(c_min - 1, size = 1 / phi_bio, mu = mu_pb1)
  p2 <- 1 - pnbinom(c_min - 1, size = 1 / phi_bio, mu = mu_pb2)
  1 - pbinom(ceiling(0.5 * N) - 1, size = N, prob = (n1 * p1 + n2 * p2) / N)
}
p_de <- ${m.conditionalDePower ?? 0.8}
cat(sprintf("Donors N=%d | P_expr=%.4f | P_DE=%.4f | Overall scPower=%.4f\\n", N, p_expr, p_de, p_expr * p_de))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# Python Verification: Multi-Donor scRNA-Seq Pseudobulk Power (scPower decomposition)
import math
from scipy.stats import nbinom, binom

n1, n2 = ${row.n1}, ${row.n2}
N = n1 + n2
c_ct = ${p.cellsPerDonor} * ${p.cellTypeFreq}
mu_cell = ${p.meanUmiSat} * (${p.readsPerCell} / (${p.readsPerCell} + 15000.0))
fc, phi_bio, c_min = ${row.effectSize}, (${p.cvDonorBio})**2, ${p.minPseudobulkCount}
mu_pb1, mu_pb2 = c_ct * mu_cell, c_ct * mu_cell * fc
r = 1.0 / phi_bio
if c_min <= 0:
    p_expr = 1.0
else:
    p1 = 1.0 - nbinom.cdf(c_min - 1, r, r / (r + mu_pb1))
    p2 = 1.0 - nbinom.cdf(c_min - 1, r, r / (r + mu_pb2))
    p_expr = 1.0 - binom.cdf(math.ceil(0.5 * N) - 1, N, (n1 * p1 + n2 * p2) / N)
p_de = ${m.conditionalDePower ?? 0.8}
print(f"Donors N={N} | P_expr={p_expr:.4f} | P_DE={p_de:.4f} | Overall scPower={p_expr * p_de:.4f}")`;
    },
    references: [
      {
        authors: 'Schmid KT, Höllbacher B, Cruceanu C, Böttcher A, Lickert H, Binder EB, Theis FJ, Heinig M',
        year: 2021,
        title: 'scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies',
        journal: 'Nature Communications 12:6625',
      },
      {
        authors: 'Zimmerman KD, Espeland MA, Langefeld CD',
        year: 2021,
        title: 'A practical solution to pseudoreplication bias in single-cell studies',
        journal: 'Nature Communications 12:738',
      },
    ],
  },

  // 3. GWAS Single-Variant Case-Control Cochran-Armitage Trend & Quantitative Trait Power
  {
    id: 'gwas-association-power',
    categoryId: 'domain-omics-genetics',
    nameEn: 'GWAS Single-Variant Case-Control Trend & Quantitative Trait Power (GPC / GWAPower)',
    nameZh: '全基因组关联研究 GWAS 单变异病例对照趋势检验与数量性状把握度（GPC / GWAPower）',
    summaryEn:
      'Exact two-locus linkage-disequilibrium Cochran-Armitage trend test for case-control GWAS (Purcell et al. 2003 / Bioconductor GeneticsDesign::GPC) and quantitative-trait QTL heritability test at genome-wide significance (α = 5×10⁻⁸).',
    summaryZh:
      '精确实现双位点连锁不平衡（LD）病例对照 Cochran-Armitage 基因型趋势关联检验（对标 Purcell et al. 2003 / Bioconductor GeneticsDesign::GPC）与数量性状（eQTL / pQTL / 连续表型）遗传度关联把握度，原生支持全基因组显著性阈值 α = 5×10⁻⁸。',
    formulaLatex:
      '\\lambda_{\\text{CA}} = N \\phi(1-\\phi)\\frac{(\\mu_{B,\\text{case}} - \\mu_{B,\\text{ctrl}})^2}{\\operatorname{Var}_0(G_B)}, \\quad \\lambda_{\\text{QTL}} = \\frac{N r_{\\text{LD}}^2 h_q^2}{1 - r_{\\text{LD}}^2 h_q^2}, \\quad 1 - \\beta = P\\!\\left(\\chi_1^2(\\lambda) \\ge \\chi_{1,1-\\alpha}^2\\right)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'rrAa',
    effectSearchBounds: () => [1.02, 8.0],
    minN1: 20,
    parameters: [
      {
        key: 'traitMode',
        labelEn: 'GWAS Phenotype & Design Mode',
        labelZh: 'GWAS 表型与研究设计类型',
        hintEn: 'Case-control Cochran-Armitage trend test (GPC) or quantitative trait / molecular QTL',
        hintZh: '二分类疾病病例对照 Cochran-Armitage 趋势检验（GPC）或连续表型/分子数量性状（eQTL/pQTL）',
        type: 'select',
        defaultValue: 'case_control_trend',
        options: [
          {
            value: 'case_control_trend',
            labelEn: 'Case-Control Cochran-Armitage Trend Test with LD (Purcell GPC)',
            labelZh: '病例对照 Cochran-Armitage 基因型趋势检验（含 LD 衰减 · GPC）',
          },
          {
            value: 'quantitative_qtl',
            labelEn: 'Quantitative Trait / Molecular eQTL & pQTL (GWAPower)',
            labelZh: '连续数量性状 / 分子 eQTL & pQTL 线性关联检验',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.1,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Type-I Error Threshold (α, e.g. 5e-8 Genome-Wide)',
        labelZh: '显著性水准 α（全基因组显著性填 5e-8，支持网格）',
        hintEn: '5e-8 for genome-wide GWAS, 1e-5 suggestive, or 0.05 candidate replication',
        hintZh: '全基因组显著性填 5e-8，提示性阈值 1e-5，候选位点验证 0.05（支持网格如 5e-8, 1e-5）',
        type: 'number',
        defaultValue: 5e-8,
        min: 1e-12,
        max: 0.2,
        allowGrid: true,
      },
      {
        key: 'riskAlleleFreqPa',
        labelEn: 'Causal Risk Allele Frequency (RAF / MAF p_A)',
        labelZh: '致病风险等位基因频率 (p_A)',
        hintEn: 'Frequency of risk allele A in population (0.005 to 0.95)',
        hintZh: '人群中风险等位基因 A 的频率（如常见变异 0.20，低频变异 0.05）',
        type: 'number',
        defaultValue: 0.2,
        min: 0.001,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'prevalencePd',
        labelEn: 'Population Disease Prevalence (K = p_D)',
        labelZh: '人群疾病患病率 (K = p_D)',
        hintEn: 'Baseline disease prevalence in general population (e.g. 0.05 or 0.10)',
        hintZh: '目标疾病在一般人群中的患病率（如 0.05 或 0.10）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.8,
        step: 0.01,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'geneticModel',
        labelEn: 'Genetic Inheritance Architecture',
        labelZh: '遗传作用模式',
        hintEn: 'Multiplicative (RR_AA = RR_Aa²), Additive, Dominant, Recessive, or Custom RR_AA',
        hintZh: '乘性（RR_AA = RR_Aa²）、加性（2·RR_Aa - 1）、显性、隐性，或自定义纯合子相对风险 RR_AA',
        type: 'select',
        defaultValue: 'multiplicative',
        options: [
          { value: 'multiplicative', labelEn: 'Multiplicative / Log-Additive (RR_AA = RR_Aa²)', labelZh: '乘性 / 对数加性模型 (RR_AA = RR_Aa²)' },
          { value: 'additive', labelEn: 'Linear Additive Penetrance (RR_AA = 2·RR_Aa - 1)', labelZh: '线性加性外显模型 (RR_AA = 2·RR_Aa - 1)' },
          { value: 'dominant', labelEn: 'Dominant (RR_AA = RR_Aa)', labelZh: '显性遗传模型 (RR_AA = RR_Aa)' },
          { value: 'recessive', labelEn: 'Recessive (RR_Aa = 1, specify RR_AA below)', labelZh: '隐性遗传模型 (RR_Aa = 1，由下方指定 RR_AA)' },
          { value: 'general', labelEn: 'General 2-Parameter (Custom RR_Aa and RR_AA)', labelZh: '一般双参数模型（分别指定 RR_Aa 与 RR_AA）' },
        ],
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'rrAa',
        labelEn: 'Heterozygous Genotypic Relative Risk (RR_Aa)',
        labelZh: '杂合子基因型相对风险 (RR_Aa = P(D|Aa)/P(D|aa))',
        hintEn: 'Per-allele / heterozygous relative risk (e.g. 1.25 or 1.40)',
        hintZh: '杂合子相对野生纯合子的疾病相对风险（GWAS 常见效应 1.15~1.50）',
        type: 'number',
        defaultValue: 1.3,
        min: 1.01,
        max: 20,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
        visibleWhen: (v) =>
          String(v.traitMode ?? 'case_control_trend') === 'case_control_trend' &&
          String(v.geneticModel ?? 'multiplicative') !== 'recessive',
      },
      {
        key: 'rrAA',
        labelEn: 'Homozygous Risk Genotypic Relative Risk (RR_AA)',
        labelZh: '风险纯合子基因型相对风险 (RR_AA = P(D|AA)/P(D|aa))',
        hintEn: 'Homozygous risk RR_AA (used in General and Recessive models)',
        hintZh: '风险等位纯合子相对野生纯合子的相对风险',
        type: 'number',
        defaultValue: 2.0,
        min: 1.01,
        max: 50,
        step: 0.1,
        visibleWhen: (v) =>
          String(v.traitMode ?? 'case_control_trend') === 'case_control_trend' &&
          (String(v.geneticModel ?? '') === 'general' ||
            String(v.geneticModel ?? '') === 'recessive'),
      },
      {
        key: 'markerFreqPb',
        labelEn: 'Genotyped Tag-SNP Allele Frequency p_B (0 = Direct Causal Variant)',
        labelZh: '基因芯片标签 SNP 频率 p_B（填 0 表示直接检测致病位点）',
        hintEn: 'Set 0 when causal SNP is directly genotyped/imputed (p_B = p_A); or specify tag-SNP frequency',
        hintZh: '直接测序或高精度插补致病位点填 0（即 p_B = p_A）；标签 SNP 间接关联时填写标签频率',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.99,
        step: 0.05,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'ldDprime',
        labelEn: "Linkage Disequilibrium Lewontin's D' (1.0 = Direct / Complete LD)",
        labelZh: "连锁不平衡系数 D'（1.0 表示完全连锁或直接检测）",
        hintEn: "Lewontin's D' between causal locus A and marker locus B (0.1 to 1.0)",
        hintZh: "致病位点 A 与标记位点 B 之间的 Lewontin's D'（0.1 ~ 1.0）",
        type: 'number',
        defaultValue: 1.0,
        min: 0.05,
        max: 1.0,
        step: 0.05,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Control-to-Case Ratio (R = n_Control / n_Case)',
        labelZh: '对照与病例样本比 (R = n_对照 / n_病例)',
        hintEn: '1.0 for 1:1 case-control; e.g. 3.0 or 4.0 for biobank controls',
        hintZh: '1:1 病例对照填 1.0；生物样本库大对照设计可填 3.0 或 4.0',
        type: 'number',
        defaultValue: 1.0,
        min: 0.1,
        max: 50,
        step: 0.5,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'case_control_trend',
      },
      {
        key: 'snpHeritabilityH2',
        labelEn: 'Single-Variant Phenotypic Variance Explained (h²_SNP)',
        labelZh: '单变异表型解释方差 / 遗传度 (h²_SNP = 2p(1-p)β²)',
        hintEn: 'Proportion of quantitative trait variance explained by causal QTL (e.g. 0.005 to 0.02)',
        hintZh: '单个数量性状位点解释的表型方差比例（常见 GWAS 位点约 0.002~0.01，cis-eQTL 可达 0.03~0.10）',
        type: 'number',
        defaultValue: 0.01,
        min: 0.0001,
        max: 0.8,
        step: 0.005,
        allowGrid: true,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'quantitative_qtl',
      },
      {
        key: 'ldR2',
        labelEn: 'Tagging / Imputation Quality LD r² (0–1)',
        labelZh: '标签连锁 / 基因型插补质量 r² (0–1)',
        hintEn: '1.0 for WGS/direct genotyping; 0.8–0.95 for imputed SNPs (INFO / LD r²)',
        hintZh: '全基因组测序直测填 1.0；芯片插补位点可填插补质量 INFO / LD r²（如 0.85）',
        type: 'number',
        defaultValue: 1.0,
        min: 0.05,
        max: 1.0,
        step: 0.05,
        visibleWhen: (v) => String(v.traitMode ?? 'case_control_trend') === 'quantitative_qtl',
      },
      {
        key: 'n1',
        labelEn: 'Number of Cases (Case-Control) or Total Cohort N (Quantitative)',
        labelZh: '病例组人数 n_Case（病例对照）或队列总人数 N（数量性状）',
        hintEn: 'Cases count in case-control mode, or total individuals in quantitative QTL mode',
        hintZh: '病例对照模式下为病例组样本数 n_Case；数量性状模式下为队列总人数 N',
        type: 'number',
        defaultValue: 2000,
        min: 20,
        max: 5000000,
        step: 100,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Genotyping / Sample QC Exclusion Rate',
        labelZh: '基因分型质控剔除率（Call-rate / PCA 异常剔除）',
        hintEn: 'Fraction excluded during sample QC/ancestry filtering (e.g. 0.03)',
        hintZh: '因分型检出率低、亲缘关系或人群分层质控剔除的样本比例',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.02,
      },
    ],
    evaluatePower: (n1, params) => {
      const mode = String(params.traitMode ?? 'case_control_trend');
      const alpha = Math.min(0.5, Math.max(1e-13, Number(params.alpha ?? 5e-8)));
      const critChi1 = Math.pow(normalQuantile(1 - alpha / 2), 2);

      if (mode === 'quantitative_qtl') {
        const h2 = Math.min(0.95, Math.max(1e-6, Number(params.snpHeritabilityH2 ?? 0.01)));
        const r2 = Math.min(1, Math.max(0.01, Number(params.ldR2 ?? 1.0)));
        const effR2 = r2 * h2;
        const ncp = (n1 * effR2) / Math.max(1e-9, 1 - effR2);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp)));
        return {
          power: pwr,
          n1,
          totalN: n1,
          effectSize: Number(h2.toFixed(5)),
          effectLabelEn: 'QTL Heritability h²',
          effectLabelZh: '位点遗传度 h²',
          extraMetrics: {
            effectiveR2: Number(effR2.toFixed(5)),
            nonCentralityLambda: Number(ncp.toFixed(4)),
          },
        };
      }

      // Exact Bioconductor GeneticsDesign::GPC 2-locus LD Cochran-Armitage Linear Trend Test
      const pA = Math.min(0.995, Math.max(0.0005, Number(params.riskAlleleFreqPa ?? 0.2)));
      const pa = 1 - pA;
      const pD = Math.min(0.9, Math.max(0.00005, Number(params.prevalencePd ?? 0.05)));
      const genModel = String(params.geneticModel ?? 'multiplicative');
      const rawRrAa = Math.max(1.0, Number(params.rrAa ?? 1.3));
      const rawRrAA = Math.max(1.0, Number(params.rrAA ?? 2.0));

      let rrAa = rawRrAa;
      let rrAA = rawRrAA;
      if (genModel === 'multiplicative') {
        rrAA = rrAa * rrAa;
      } else if (genModel === 'additive') {
        rrAA = Math.max(1, 2 * rrAa - 1);
      } else if (genModel === 'dominant') {
        rrAA = rrAa;
      } else if (genModel === 'recessive') {
        rrAa = 1.0;
      }

      // Baseline risk f0 = P(D | aa), clamping penetrances <= 0.9999
      let f0 = pD / (pa * pa + 2 * pA * pa * rrAa + pA * pA * rrAA);
      const maxRr = Math.max(1, rrAa, rrAA);
      if (f0 * maxRr > 0.9999) {
        f0 = 0.9999 / maxRr;
      }
      const f1 = f0 * rrAa;
      const f2 = f0 * rrAA;
      const effPd = f0 * pa * pa + f1 * 2 * pA * pa + f2 * pA * pA;

      const rawPb = Number(params.markerFreqPb ?? 0);
      const pB = rawPb > 0.0001 ? Math.min(0.995, rawPb) : pA;
      const pb = 1 - pB;
      const dPrime = rawPb > 0.0001 ? Math.min(1, Math.max(0, Number(params.ldDprime ?? 1))) : 1.0;
      const dMax = Math.min(pA * pb, pa * pB);
      const ldD = dPrime * dMax;

      const pAB = pA * pB + ldD;
      const pAb = pA * pb - ldD;
      const paB = pa * pB - ldD;
      const pab = pa * pb + ldD;

      const gBB = (f2 * pAB * pAB + f1 * 2 * pAB * paB + f0 * paB * paB) / (pB * pB);
      const gBb =
        (f2 * 2 * pAB * pAb + f1 * 2 * (pAB * pab + pAb * paB) + f0 * 2 * paB * pab) /
        (2 * pB * pb);

      const pBBcase = (gBB * pB * pB) / effPd;
      const pBbcase = (gBb * 2 * pB * pb) / effPd;
      const pBBctrl = ((1 - gBB) * pB * pB) / (1 - effPd);
      const pBbctrl = ((1 - gBb) * 2 * pB * pb) / (1 - effPd);

      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const nCase = n1;
      const nCtrl = Math.max(20, Math.ceil(nCase * ratio));
      const totalN = nCase + nCtrl;
      const phi = nCase / totalN;

      const muCase = 2 * pBBcase + pBbcase;
      const muCtrl = 2 * pBBctrl + pBbctrl;
      const pBBbar = phi * pBBcase + (1 - phi) * pBBctrl;
      const pBbbar = phi * pBbcase + (1 - phi) * pBbctrl;
      const muBar = 2 * pBBbar + pBbbar;
      const varNull = Math.max(1e-12, 4 * pBBbar + pBbbar - muBar * muBar);

      const ncp = (totalN * phi * (1 - phi) * Math.pow(muCase - muCtrl, 2)) / varNull;
      const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp)));
      const ldR2Computed = (ldD * ldD) / Math.max(1e-12, pA * pa * pB * pb);

      return {
        power: pwr,
        n1: nCase,
        n2: nCtrl,
        totalN,
        effectSize: Number((genModel === 'recessive' ? rrAA : rrAa).toFixed(4)),
        effectLabelEn: genModel === 'recessive' ? 'Homozygous RR_AA' : 'Genotypic RR_Aa',
        effectLabelZh: genModel === 'recessive' ? '纯合相对风险 RR_AA' : '杂合相对风险 RR_Aa',
        extraMetrics: {
          baselineRiskAa: Number(f0.toFixed(6)),
          ldR2: Number(ldR2Computed.toFixed(4)),
          nonCentralityLambda: Number(ncp.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const mode = String(p.traitMode ?? 'case_control_trend');
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return mode === 'quantitative_qtl'
          ? `依据数量性状全基因组关联（GWAS / QTL）非中心 χ² 检验模型，对于表型解释方差 h² = ${row.effectSize}、标记连锁/插补质量 r² = ${p.ldR2}（有效 R² = ${m.effectiveR2}）的遗传变异，在显著性阈值 α = ${row.alpha} 下纳入 N = ${row.totalN} 例个体（非中心参数 λ = ${m.nonCentralityLambda}），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `依据 Purcell et al. (2003, GPC) 双位点连锁不平衡病例对照 Cochran-Armitage 线性趋势检验模型，在致病等位基因频率 p_A = ${p.riskAlleleFreqPa}、人群患病率 K = ${p.prevalencePd}、遗传模式 ${p.geneticModel}（效应风险比 = ${row.effectSize}，野生纯合基线风险 ${m.baselineRiskAa}，标记位点 LD r² = ${m.ldR2}）及显著性水准 α = ${row.alpha} 条件下，纳入病例组 n_Case = ${row.n1} 例与对照组 n_Ctrl = ${row.n2} 例（总样本 N = ${row.totalN}，λ = ${m.nonCentralityLambda}），关联检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return mode === 'quantitative_qtl'
        ? `In a quantitative-trait GWAS / molecular QTL linear association test with single-variant heritability h² = ${row.effectSize} and tagging/imputation LD r² = ${p.ldR2} (effective R² = ${m.effectiveR2}) at significance threshold α = ${row.alpha}, a cohort of N = ${row.totalN} individuals (non-centrality λ = ${m.nonCentralityLambda}) provides ${(row.achievedPower * 100).toFixed(2)}% statistical power.`
        : `Under the Purcell et al. (2003, GPC) case-control Cochran-Armitage trend test with risk allele frequency p_A = ${p.riskAlleleFreqPa}, disease prevalence K = ${p.prevalencePd}, ${p.geneticModel} inheritance (${row.effectLabelEn} = ${row.effectSize}, baseline penetrance f0 = ${m.baselineRiskAa}, marker LD r² = ${m.ldR2}), and significance threshold α = ${row.alpha}, n_Case = ${row.n1} cases and n_Control = ${row.n2} controls (total N = ${row.totalN}, non-centrality λ = ${m.nonCentralityLambda}) yield ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const m = row.extraMetrics ?? {};
      return `# R Verification: GWAS Association Non-Central Chi-Square Power (Purcell 2003 GPC / GWAPower)
N <- ${row.totalN}; alpha <- ${row.alpha}; ncp <- ${m.nonCentralityLambda ?? 10}
crit <- qchisq(1 - alpha, df = 1)
power_gwas <- 1 - pchisq(crit, df = 1, ncp = ncp)
cat(sprintf("Total N=%d | alpha=%.2e | NCP=%.6f | GWAS Power=%.6f\\n", N, alpha, ncp, power_gwas))`;
    },
    generatePythonCode: (row) => {
      const m = row.extraMetrics ?? {};
      return `# Python Verification: GWAS Association Non-Central Chi-Square Power
from scipy.stats import chi2, ncx2

N, alpha, ncp = ${row.totalN}, ${row.alpha}, ${m.nonCentralityLambda ?? 10}
crit = chi2.ppf(1.0 - alpha, df=1)
pwr = 1.0 - ncx2.cdf(crit, df=1, nc=ncp)
print(f"Total N={N} | alpha={alpha:.2e} | NCP={ncp:.6f} | GWAS Power={pwr:.6f}")`;
    },
    references: [
      {
        authors: 'Purcell S, Cherny SS, Sham PC',
        year: 2003,
        title: 'Genetic Power Calculator: design of linkage and association genetic mapping studies of complex traits',
        journal: 'Bioinformatics 19(1):149-150',
      },
      {
        authors: 'Gordon D, Finch SJ, Nothnagel M, Ott J',
        year: 2002,
        title: 'Power and sample size calculations for case-control genetic association tests when errors are present',
        journal: 'Human Heredity 54(1):22-33 (Bioconductor GeneticsDesign::GPC)',
      },
    ],
  },

  // 4. Sequencing Rare-Variant Gene/Region Burden & SKAT Variance-Component Power
  {
    id: 'rare-variant-burden-skat',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Sequencing Rare-Variant Region Collapsing Burden & SKAT Power (Lee et al. 2012)',
    nameZh: '外显子/全基因组测序罕见变异基因区域聚合 Burden 与 SKAT 检验把握度（Lee et al. 2012）',
    summaryEn:
      'Gene/region-level rare-variant association power for WES/WGS studies comparing directional Burden collapsing against variance-component Sequence Kernel Association Test (SKAT via Liu-Tang-Zhang 3-cumulant matching) under bidirectional causal architectures.',
    summaryZh:
      '针对全外显子组（WES）/ 全基因组（WGS）基因区域罕见变异聚合分析（如 LoF + 有害错义掩码，外显子组显著性 α = 2.5×10⁻⁶），支持单向叠加 Burden 检验与双向稳健方差成分核关联检验（SKAT，采用 Liu-Tang-Zhang 三阶累积量精确匹配混合非中心 χ² 分布）。',
    formulaLatex:
      'Q_{\\text{SKAT}} = \\sum_{j=1}^J w_j^2 S_j^2 \\sim \\sum_{j=1}^J \\lambda_j \\chi_1^2(\\delta_j), \\quad \\lambda_{\\text{Burden}} = N \\frac{\\left[(1 - 2\\pi_-)\\sum_{j\\in\\mathcal{C}} 2p_j(1-p_j)w_j\\beta_j\\right]^2}{\\sum_{j=1}^J 2p_j(1-p_j)w_j^2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'betaPerAllele',
    effectSearchBounds: () => [0.05, 5.0],
    minN1: 50,
    parameters: [
      {
        key: 'regionTest',
        labelEn: 'Gene-Based Rare-Variant Test Statistic',
        labelZh: '罕见变异区域关联检验方法',
        hintEn: 'SKAT variance-component kernel (robust to protective/deleterious mixtures) or Burden sum test',
        hintZh: 'SKAT 方差成分核检验（对致病/保护双向变异与低致病占比稳健）或单向聚合 Burden 检验',
        type: 'select',
        defaultValue: 'skat',
        options: [
          {
            value: 'skat',
            labelEn: 'SKAT Variance-Component Kernel Test (Liu-Tang-Zhang Mixture χ²)',
            labelZh: 'SKAT 方差成分序列核关联检验（双向效应稳健）',
          },
          {
            value: 'burden',
            labelEn: 'Directional Burden Collapsing Sum Test (1-df Non-Central χ²)',
            labelZh: '单向叠加 Burden 基因负担聚合检验（全部致病变异同向时最优）',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.2,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Exome/Region Significance Threshold (α, e.g. 2.5e-6 for 20k Genes)',
        labelZh: '外显子组基因显著性阈值 α（2 万编码基因 Bonferroni 填 2.5e-6）',
        hintEn: '2.5e-6 for exome-wide 20,000 genes, or 0.05 for single candidate gene',
        hintZh: '全外显子组 20,000 基因检验填 2.5e-6，候选基因区域验证可填 0.05',
        type: 'number',
        defaultValue: 2.5e-6,
        min: 1e-12,
        max: 0.2,
        allowGrid: true,
      },
      {
        key: 'numVariants',
        labelEn: 'Qualifying Rare Variants in Gene Mask (J)',
        labelZh: '基因区域内纳入掩码的罕见变异位点数 (J)',
        hintEn: 'Number of rare LoF/missense variants in region (e.g. 20 to 60)',
        hintZh: '单个基因/功能域内满足频率与有害性过滤的罕见变异个数（常为 15~50）',
        type: 'number',
        defaultValue: 30,
        min: 1,
        max: 500,
        step: 5,
        allowGrid: true,
      },
      {
        key: 'meanMaf',
        labelEn: 'Mean Minor Allele Frequency per Rare Variant (MAF < 0.01)',
        labelZh: '单个罕见变异平均次等位基因频率 (平均 MAF)',
        hintEn: 'Average MAF per qualifying rare site (e.g. 0.001 = 0.1%)',
        hintZh: '区域内单个罕见变异的平均 MAF（如 0.001 代表千分之一携带频率）',
        type: 'number',
        defaultValue: 0.0015,
        min: 0.00001,
        max: 0.05,
        step: 0.0005,
      },
      {
        key: 'causalFraction',
        labelEn: 'Proportion of Causal Variants in Mask (π_causal)',
        labelZh: '掩码内真实致病/功能变异占比 (π_causal)',
        hintEn: '0.20–0.40 for missense masks; 0.70–0.90 for strict pLoF masks',
        hintZh: '错义变异掩码通常为 0.20~0.40；高置信功能丧失（pLoF）掩码可达 0.70~0.90',
        type: 'number',
        defaultValue: 0.4,
        min: 0.02,
        max: 1.0,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'protectiveFraction',
        labelEn: 'Opposite-Direction (Protective) Share Among Causal Variants (π_-)',
        labelZh: '真实功能变异中反向（保护性）变异占比 (π_-)',
        hintEn: '0 for purely deleterious pLoF; 0.2–0.5 for bidirectional regulatory/missense regions',
        hintZh: '纯致病 pLoF 填 0；双向调控或增益/减益混合错义区域填 0.2~0.5（此时 Burden 急剧失效而 SKAT 稳健）',
        type: 'number',
        defaultValue: 0.2,
        min: 0,
        max: 0.5,
        step: 0.1,
        allowGrid: true,
      },
      {
        key: 'betaPerAllele',
        labelEn: 'Mean Standardized Effect |β| per Causal Rare Allele (SD units / Log-OR·√[φ(1-φ)])',
        labelZh: '单致病罕见等位基因标准化效应量 |β|（连续表型 SD 单位）',
        hintEn: 'Standardized effect per rare allele copy (e.g. 0.5 to 1.2 SD; for 1:1 case-control, ≈ 0.5·|ln OR|)',
        hintZh: '每个致病罕见等位基因对表型的标准化效应（如 0.6~1.2 SD；1:1 病例对照下约为 0.5×|ln OR|）',
        type: 'number',
        defaultValue: 0.75,
        min: 0.05,
        max: 5.0,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'n1',
        labelEn: 'Total Sequenced Individuals (N)',
        labelZh: '测序队列总样本量 (N)',
        hintEn: 'Total WES/WGS sequenced subjects',
        hintZh: '纳入全外显子/全基因组测序的总受试者人数',
        type: 'number',
        defaultValue: 5000,
        min: 50,
        max: 2000000,
        step: 500,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Sequencing QC / Relatedness Attrition Rate',
        labelZh: '测序深度不足 / 亲缘样本剔除率',
        hintEn: 'Proportion excluded during WES/WGS sample QC',
        hintZh: '因覆盖深度不足或亲缘关系过滤剔除的个体比例',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.02,
      },
    ],
    evaluatePower: (n1, params) => {
      const testType = String(params.regionTest ?? 'skat');
      const alpha = Math.min(0.5, Math.max(1e-12, Number(params.alpha ?? 2.5e-6)));
      const jTotal = Math.max(1, Math.min(500, Math.round(Number(params.numVariants ?? 30))));
      const maf = Math.min(0.2, Math.max(1e-6, Number(params.meanMaf ?? 0.0015)));
      const piCausal = Math.min(1, Math.max(1 / jTotal, Number(params.causalFraction ?? 0.4)));
      const piMinus = Math.min(0.5, Math.max(0, Number(params.protectiveFraction ?? 0.2)));
      const beta = Math.max(0.01, Math.abs(Number(params.betaPerAllele ?? 0.75)));

      const jCausal = Math.min(jTotal, Math.max(1, Math.round(jTotal * piCausal)));
      const gVar = 2 * maf * (1 - maf);
      const cumMaf = 1 - Math.pow(1 - maf, jTotal);

      if (testType === 'burden') {
        const netDir = Math.max(0, 1 - 2 * piMinus);
        const numTerm = jCausal * netDir * gVar * beta;
        const denTerm = jTotal * gVar;
        const ncpBurden = (n1 * numTerm * numTerm) / Math.max(1e-15, denTerm);
        const crit1 = Math.pow(normalQuantile(1 - alpha / 2), 2);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(crit1, 1, ncpBurden)));
        return {
          power: pwr,
          n1,
          totalN: n1,
          effectSize: Number(beta.toFixed(4)),
          effectLabelEn: 'Rare-Allele |β|',
          effectLabelZh: '罕见变异效应 |β|',
          extraMetrics: {
            causalVariantsJc: jCausal,
            cumulativeCarrierFreq: Number((1 - Math.pow(1 - cumMaf, 2)).toFixed(4)),
            burdenNcp: Number(ncpBurden.toFixed(3)),
          },
        };
      }

      // SKAT Variance-Component Kernel Test (Wu et al. 2011 Beta(1,25) density weight w = 25*(1-p)^24)
      const w = 25 * Math.pow(1 - maf, 24);
      const eigenWeight = w * w * gVar;
      const singleCausalDelta = n1 * gVar * beta * beta;
      const weights: number[] = [];
      const deltas: number[] = [];
      for (let j = 0; j < jTotal; j++) {
        weights.push(eigenWeight);
        deltas.push(j < jCausal ? singleCausalDelta : 0);
      }

      const critQ = liuNullCriticalValue(alpha, weights);
      const pwrSkat = liuQuadraticFormTail(critQ, weights, deltas);

      return {
        power: pwrSkat,
        n1,
        totalN: n1,
        effectSize: Number(beta.toFixed(4)),
        effectLabelEn: 'Rare-Allele |β|',
        effectLabelZh: '罕见变异效应 |β|',
        extraMetrics: {
          causalVariantsJc: jCausal,
          cumulativeCarrierFreq: Number((1 - Math.pow(1 - cumMaf, 2)).toFixed(4)),
          regionHeritabilityPct: Number((100 * jCausal * gVar * beta * beta).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isSkat = String(p.regionTest ?? 'skat') === 'skat';
      if (lang === 'zh') {
        return `依据测序罕见变异基因区域聚合分析模型（Lee et al. 2012, ${isSkat ? 'SKAT 序列核方差成分检验' : '单向叠加 Burden 检验'}），对于包含 J = ${p.numVariants} 个罕见变异位点（平均 MAF = ${p.meanMaf}，区域累计携带率约 ${(Number(m.cumulativeCarrierFreq ?? 0) * 100).toFixed(2)}%，其中真实功能变异 ${m.causalVariantsJc} 个、反向保护变异占比 ${Number(p.protectiveFraction) * 100}%、单等位基因标准化效应 |β| = ${row.effectSize}）的目标基因，在显著性水准 α = ${row.alpha} 下测序 N = ${row.totalN} 例个体可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计检出把握度。`;
      }
      return `For a sequencing rare-variant gene-based ${isSkat ? 'SKAT variance-component kernel test (Lee et al. 2012, Liu-Tang-Zhang 4-cumulant non-central chi-square matching)' : 'directional Burden collapsing test'} aggregating J = ${p.numVariants} rare variants (mean MAF = ${p.meanMaf}, cumulative carrier frequency ${(Number(m.cumulativeCarrierFreq ?? 0) * 100).toFixed(2)}%, with ${m.causalVariantsJc} causal variants, ${Number(p.protectiveFraction) * 100}% opposite-direction effects, and per-allele |β| = ${row.effectSize}) at significance threshold α = ${row.alpha}, sequencing N = ${row.totalN} individuals yields ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      return `# R Verification: Rare-Variant Gene Region Burden & SKAT Power (Lee et al. 2012 / Liu-Tang-Zhang 2009)
N <- ${row.totalN}; J <- ${p.numVariants}; maf <- ${p.meanMaf}
J_c <- max(1, round(J * ${p.causalFraction})); pi_minus <- ${p.protectiveFraction}
beta <- ${row.effectSize}; alpha <- ${row.alpha}; g_var <- 2 * maf * (1 - maf)
if ("${p.regionTest}" == "burden") {
  ncp <- N * (J_c * max(0, 1 - 2 * pi_minus) * g_var * beta)^2 / (J * g_var)
  pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
} else {
  delta_c <- N * g_var * beta^2
  crit <- qchisq(1 - alpha, df = J)
  c1 <- J + J_c * delta_c; c2 <- J + 2 * J_c * delta_c
  c3 <- J + 3 * J_c * delta_c; c4 <- J + 4 * J_c * delta_c
  s1 <- c3 / c2^1.5; s2 <- c4 / c2^2
  if (s1^2 > s2 + 1e-14) {
    a <- 1 / (s1 - sqrt(s1^2 - s2)); delta_star <- max(0, s1 * a^3 - a^2); df_l <- max(0.5, a^2 - 2 * delta_star)
  } else {
    delta_star <- 0; df_l <- 1 / s1^2
  }
  x_map <- ((crit - c1) / sqrt(2 * c2)) * sqrt(2 * (df_l + 2 * delta_star)) + (df_l + delta_star)
  pwr <- 1 - pchisq(max(0, x_map), df = df_l, ncp = delta_star)
}
cat(sprintf("N=%d | Test=%s | Rare-Variant Power=%.5f\\n", N, "${p.regionTest}", pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      return `# Python Verification: Rare-Variant Gene Region Burden & SKAT Power (Lee et al. 2012 / Liu-Tang-Zhang 2009)
import math
from scipy.stats import chi2, ncx2

N, J, maf = ${row.totalN}, ${p.numVariants}, ${p.meanMaf}
J_c = max(1, round(J * ${p.causalFraction}))
pi_minus, beta, alpha = ${p.protectiveFraction}, ${row.effectSize}, ${row.alpha}
g_var = 2.0 * maf * (1.0 - maf)
if "${p.regionTest}" == "burden":
    ncp = N * (J_c * max(0.0, 1.0 - 2.0 * pi_minus) * g_var * beta)**2 / (J * g_var)
    pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, 1), 1, ncp)
else:
    delta_c = N * g_var * beta**2
    crit = chi2.ppf(1.0 - alpha, J)
    c1, c2 = J + J_c * delta_c, J + 2.0 * J_c * delta_c
    c3, c4 = J + 3.0 * J_c * delta_c, J + 4.0 * J_c * delta_c
    s1, s2 = c3 / (c2**1.5), c4 / (c2**2)
    if s1**2 > s2 + 1e-14:
        a = 1.0 / (s1 - math.sqrt(s1**2 - s2))
        delta_star = max(0.0, s1 * a**3 - a**2)
        df_l = max(0.5, a**2 - 2.0 * delta_star)
    else:
        delta_star, df_l = 0.0, 1.0 / (s1**2)
    x_map = ((crit - c1) / math.sqrt(2.0 * c2)) * math.sqrt(2.0 * (df_l + 2.0 * delta_star)) + (df_l + delta_star)
    pwr = 1.0 - ncx2.cdf(max(0.0, x_map), df_l, delta_star)
print(f"N={N} | Test=${p.regionTest} | Rare-Variant Power={pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Lee S, Wu MC, Lin X',
        year: 2012,
        title: 'Optimal tests for rare variant effects in sequencing association studies',
        journal: 'Biostatistics 13(4):762-775',
      },
      {
        authors: 'Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X',
        year: 2011,
        title: 'Rare-variant association testing for sequencing data with the sequence kernel association test',
        journal: 'American Journal of Human Genetics 89(1):82-93',
      },
    ],
  },

  // 5. Mendelian Randomization 2SLS & Two-Sample IV Power (mRnd Brion et al. 2013 & Burgess 2014)
  {
    id: 'mendelian-randomization-mrnd',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Mendelian Randomization Causal IV Power & Instrument Strength (mRnd / Burgess)',
    nameZh: '孟德尔随机化（MR）因果推断样本量、把握度与弱工具变量 F 值评估（mRnd / Burgess）',
    summaryEn:
      'Analytical non-centrality power and required sample size for one-sample 2SLS and two-sample Mendelian Randomization with continuous outcomes (accounting for observational X–Y confounding, Brion et al. 2013 mRnd) or binary disease outcomes (Burgess 2014 / mRnd OR), plus first-stage instrument F-statistic.',
    summaryZh:
      '精确实现连续结局（含观测混杂偏倚校正 β_OLS ≠ β_yx，Brion et al. 2013 mRnd）与二分类疾病结局（Burgess 2014 对数比值比及 mRnd 观测尺度模型）的孟德尔随机化（MR）非中心 χ² 把握度计算，并同步输出第一阶段遗传工具变量 F 统计量以预警弱工具偏倚（F < 10）。',
    formulaLatex:
      '\\lambda_{\\text{2SLS}} = \\frac{N R_{ZX}^2 \\beta_{YX}^2 \\sigma_X^2}{\\sigma_Y^2 - (2\\beta_{YX}\\beta_{\\text{OLS}} - \\beta_{YX}^2)\\sigma_X^2}, \\quad \\lambda_{\\text{bin}} = N R_{ZX}^2 K(1-K)(\\ln\\text{OR})^2, \\quad F_{\\text{IV}} = \\frac{N - k - 1}{k}\\frac{R_{ZX}^2}{1 - R_{ZX}^2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'orPerSdExposure',
    effectSearchBounds: () => [1.02, 5.0],
    minN1: 50,
    parameters: [
      {
        key: 'outcomeScale',
        labelEn: 'Outcome Scale & MR Estimator',
        labelZh: '结局变量类型与 MR 检验模型',
        hintEn: 'Continuous 2SLS (Brion et al. 2013 mRnd) or Binary Disease Outcome (Burgess 2014 / mRnd)',
        hintZh: '连续表型 2SLS（Brion 2013 mRnd 混杂校正公式）或二分类疾病结局（Burgess 2014 / mRnd）',
        type: 'select',
        defaultValue: 'binary_burgess',
        options: [
          {
            value: 'binary_burgess',
            labelEn: 'Binary Disease Outcome — Logistic Wald / IVW OR (Burgess 2014)',
            labelZh: '二分类疾病结局 — Logistic 对数比值比模型（Burgess 2014 · 两样本 MR 标准）',
          },
          {
            value: 'binary_mrnd_linear',
            labelEn: 'Binary Disease Outcome — Observed 0–1 Linear Scale (Brion mRnd Web)',
            labelZh: '二分类疾病结局 — 0–1 观测线性尺度近似（对标 mRnd 在线版）',
          },
          {
            value: 'continuous_2sls',
            labelEn: 'Continuous Outcome — 2SLS with Confounding Adjustment (Brion et al. 2013 Eq. 3)',
            labelZh: '连续定量结局 — 含观测混杂校正的 2SLS 模型（Brion et al. 2013 Eq. 3）',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.2,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error (α)',
        labelZh: '双侧检验水准 (α)',
        hintEn: '0.05 standard, or Bonferroni-corrected for phenome-wide MR',
        hintZh: '单结局 MR 常取 0.05；多结局 PheWAS-MR 可输入多重校正阈值',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-8,
        max: 0.2,
        allowGrid: true,
      },
      {
        key: 'r2InstrumentXz',
        labelEn: 'Exposure Variance Explained by Genetic Instrument(s) (R²_ZX)',
        labelZh: '遗传工具变量对暴露的解释方差比例 (R²_ZX)',
        hintEn: 'Cumulative R² = sum 2·MAF·(1-MAF)·γ² across clumped independent IV SNPs (typically 0.005–0.08)',
        hintZh: '独立遗传工具 SNP 或多基因评分解释暴露表型的方差比例（常见暴露约 0.01~0.05）',
        type: 'number',
        defaultValue: 0.02,
        min: 0.0001,
        max: 0.8,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'numInstrumentsK',
        labelEn: 'Number of Independent Genetic Instrument SNPs (k)',
        labelZh: '独立遗传工具变量 SNP 个数 (k)',
        hintEn: 'Used to compute first-stage F-statistic (F > 10 required against weak-IV bias)',
        hintZh: '用于计算第一阶段平均工具强度 F 统计量（通常要求 F > 10 以避免弱工具偏倚）',
        type: 'number',
        defaultValue: 15,
        min: 1,
        max: 2000,
        step: 1,
      },
      {
        key: 'orPerSdExposure',
        labelEn: 'True Causal Odds Ratio per 1-SD Exposure Increase (OR)',
        labelZh: '暴露每升高 1 个标准差的真实因果比值比 (OR)',
        hintEn: 'Causal OR per 1-SD increase in exposure X (e.g. 1.25 or 1.30)',
        hintZh: '暴露水平每增加 1 SD 对应的疾病真实因果 OR（如 1.25 或 1.30）',
        type: 'number',
        defaultValue: 1.3,
        min: 1.01,
        max: 10,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') !== 'continuous_2sls',
      },
      {
        key: 'caseFractionK',
        labelEn: 'Proportion of Cases in Outcome Study (K = n_Case / N)',
        labelZh: '结局队列中病例占比 (K = n_病例 / N)',
        hintEn: 'e.g. 0.50 for 1:1 case-control GWAS summary data, or 0.10 for biobank cohort',
        hintZh: '1:1 病例对照汇总数据填 0.50；自然人群队列或 UK Biobank 按实际患病占比填写（如 0.08）',
        type: 'number',
        defaultValue: 0.5,
        min: 0.001,
        max: 0.99,
        step: 0.05,
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') !== 'continuous_2sls',
      },
      {
        key: 'betaCausalYx',
        labelEn: 'True Causal Regression Slope (β_YX)',
        labelZh: '暴露对连续结局的真实因果回归系数 (β_YX)',
        hintEn: 'True causal change in Y per 1-unit increase in X (e.g. 0.30 SD or 1.30 mmHg)',
        hintZh: '暴露 X 每增加 1 单位引起的结局 Y 真实因果变化量',
        type: 'number',
        defaultValue: 0.3,
        min: 0.005,
        max: 50,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') === 'continuous_2sls',
      },
      {
        key: 'betaObsOls',
        labelEn: 'Observational OLS Slope β_OLS (Set Equal to β_YX if Unconfounded)',
        labelZh: '观测流行病学回归系数 β_OLS（无混杂时填与 β_YX 相同值）',
        hintEn: 'Confounded observational regression slope of Y on X',
        hintZh: '传统观测研究中 Y 对 X 的回归斜率（存在未测混杂时 β_OLS ≠ β_YX）',
        type: 'number',
        defaultValue: 0.3,
        min: -50,
        max: 50,
        step: 0.05,
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') === 'continuous_2sls',
      },
      {
        key: 'varExposureX',
        labelEn: 'Variance of Exposure X (σ²_X, 1.0 if Standardized)',
        labelZh: '暴露变量方差 σ²_X（标准化暴露填 1.0）',
        hintEn: '1.0 for SD-standardized exposure',
        hintZh: '若暴露已按标准差标准化填 1.0',
        type: 'number',
        defaultValue: 1.0,
        min: 0.0001,
        max: 1e6,
        step: 0.1,
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') === 'continuous_2sls',
      },
      {
        key: 'varOutcomeY',
        labelEn: 'Variance of Outcome Y (σ²_Y, 1.0 if Standardized)',
        labelZh: '连续结局变量总方差 σ²_Y（标准化结局填 1.0）',
        hintEn: 'Total phenotypic variance of Y (must exceed residual floor)',
        hintZh: '连续结局表型总方差（如收缩压 SD=10.8 则 σ²_Y = 116.64；标准化结局填 1.0）',
        type: 'number',
        defaultValue: 1.0,
        min: 0.0001,
        max: 1e8,
        step: 0.1,
        visibleWhen: (v) => String(v.outcomeScale ?? 'binary_burgess') === 'continuous_2sls',
      },
      {
        key: 'n1',
        labelEn: 'Outcome Study Total Sample Size (N)',
        labelZh: '结局研究总样本量 (N)',
        hintEn: 'Total subjects in outcome GWAS / 2SLS cohort',
        hintZh: '结局 GWAS 或单样本 2SLS 队列总人数',
        type: 'number',
        defaultValue: 20000,
        min: 50,
        max: 5000000,
        step: 1000,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Missing Phenotype / Attrition Rate',
        labelZh: '表型缺失 / 质控剔除率',
        hintEn: 'Proportion with missing exposure/outcome phenotype',
        hintZh: '因表型缺失或祖先分层质控剔除的比例',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const mode = String(params.outcomeScale ?? 'binary_burgess');
      const alpha = Math.min(0.5, Math.max(1e-12, Number(params.alpha ?? 0.05)));
      const r2 = Math.min(0.95, Math.max(1e-6, Number(params.r2InstrumentXz ?? 0.02)));
      const kSnps = Math.max(1, Math.round(Number(params.numInstrumentsK ?? 15)));
      const fStat =
        n1 > kSnps + 2 ? ((n1 - kSnps - 1) / kSnps) * (r2 / (1 - r2)) : (n1 * r2) / kSnps;
      const critChi1 = Math.pow(normalQuantile(1 - alpha / 2), 2);

      if (mode === 'continuous_2sls') {
        const bYx = Number(params.betaCausalYx ?? 0.3);
        const bOls = Number(params.betaObsOls ?? bYx);
        const vx = Math.max(1e-9, Number(params.varExposureX ?? 1.0));
        const vy = Math.max(1e-9, Number(params.varOutcomeY ?? 1.0));
        const rawVarErr = vy - (2 * bYx * bOls - bYx * bYx) * vx;
        const varErr = Math.max(0.05 * vy, rawVarErr);
        const ncp = (n1 * r2 * bYx * bYx * vx) / varErr;
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp)));
        return {
          power: pwr,
          n1,
          totalN: n1,
          effectSize: Number(Math.abs(bYx).toFixed(4)),
          effectLabelEn: 'Causal Slope |β_YX|',
          effectLabelZh: '因果回归斜率 |β_YX|',
          extraMetrics: {
            instrumentFStat: Number(fStat.toFixed(1)),
            weakIvRisk: fStat < 10 ? 'Weak IV (F < 10)' : 'Strong IV (F ≥ 10)',
            nonCentralityLambda: Number(ncp.toFixed(4)),
          },
        };
      }

      const rawOr = Math.max(0.05, Number(params.orPerSdExposure ?? 1.3));
      const orVal = rawOr < 1 ? 1 / rawOr : Math.max(1.001, rawOr);
      const kCase = Math.min(0.99, Math.max(0.001, Number(params.caseFractionK ?? 0.5)));

      let ncp: number;
      if (mode === 'binary_mrnd_linear') {
        const b01 = kCase * (orVal / (1 + kCase * (orVal - 1)) - 1);
        const denom = Math.max(1e-9, kCase * (1 - kCase) - b01 * b01);
        ncp = (n1 * r2 * b01 * b01) / denom;
      } else {
        const logOr = Math.log(orVal);
        ncp = n1 * r2 * kCase * (1 - kCase) * logOr * logOr;
      }

      const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp)));
      return {
        power: pwr,
        n1: Math.round(n1 * kCase),
        n2: n1 - Math.round(n1 * kCase),
        totalN: n1,
        effectSize: Number(orVal.toFixed(4)),
        effectLabelEn: 'Causal OR per 1-SD',
        effectLabelZh: '因果比值比 OR',
        extraMetrics: {
          instrumentFStat: Number(fStat.toFixed(1)),
          weakIvRisk: fStat < 10 ? 'Weak IV (F < 10)' : 'Strong IV (F ≥ 10)',
          nonCentralityLambda: Number(ncp.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const mode = String(p.outcomeScale ?? 'binary_burgess');
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return mode === 'continuous_2sls'
          ? `依据 Brion et al. (2013, mRnd) 连续结局两阶段最小二乘（2SLS）孟德尔随机化把握度模型，在遗传工具变量对暴露的解释方差 R²_ZX = ${p.r2InstrumentXz}（k = ${p.numInstrumentsK} 个独立工具 SNP，第一阶段 F = ${m.instrumentFStat}，${m.weakIvRisk}）、预期真实因果斜率 β_YX = ${p.betaCausalYx}（观测回归斜率 β_OLS = ${p.betaObsOls}，σ²_X = ${p.varExposureX}，σ²_Y = ${p.varOutcomeY}）及双侧 α = ${row.alpha} 条件下，总样本量 N = ${row.totalN}（非中心参数 λ = ${m.nonCentralityLambda}）可提供 ${(row.achievedPower * 100).toFixed(2)}% 的因果关联检出把握度。`
          : `依据二分类结局孟德尔随机化把握度模型（${mode === 'binary_burgess' ? 'Burgess 2014 对数比值比法' : 'Brion et al. 2013 mRnd 线性概率尺度法'}），当遗传工具变量解释暴露方差 R²_ZX = ${p.r2InstrumentXz}（k = ${p.numInstrumentsK} 个 SNP，平均工具强度 F = ${m.instrumentFStat}）、结局队列病例占比 K = ${p.caseFractionK}、暴露每增加 1 SD 的真实因果 OR = ${row.effectSize}、双侧 α = ${row.alpha} 时，结局研究总样本量 N = ${row.totalN}（约含病例 ${row.n1} 例、对照 ${row.n2} 例，λ = ${m.nonCentralityLambda}）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计把握度。`;
      }
      return mode === 'continuous_2sls'
        ? `Under the Brion et al. (2013, mRnd) 2SLS Mendelian Randomization framework with genetic instrument variance explained R²_ZX = ${p.r2InstrumentXz} across k = ${p.numInstrumentsK} independent SNPs (first-stage F = ${m.instrumentFStat}, ${m.weakIvRisk}), causal effect β_YX = ${p.betaCausalYx} (observational β_OLS = ${p.betaObsOls}, σ²_X = ${p.varExposureX}, σ²_Y = ${p.varOutcomeY}), and two-sided α = ${row.alpha}, a sample size of N = ${row.totalN} (NCP λ = ${m.nonCentralityLambda}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`
        : `In a Mendelian Randomization analysis of a binary outcome (${mode === 'binary_burgess' ? 'Burgess 2014 logistic IV model' : 'Brion et al. 2013 mRnd linear-scale model'}) with instrument R²_ZX = ${p.r2InstrumentXz} (k = ${p.numInstrumentsK} SNPs, F = ${m.instrumentFStat}), case proportion K = ${p.caseFractionK}, true causal OR = ${row.effectSize} per 1-SD exposure, and two-sided α = ${row.alpha}, total outcome sample size N = ${row.totalN} (${row.n1} cases and ${row.n2} controls, NCP λ = ${m.nonCentralityLambda}) provides ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# R Verification: Mendelian Randomization Power & First-Stage Instrument F (Brion 2013 / Burgess 2014)
N <- ${row.totalN}; r2_zx <- ${p.r2InstrumentXz}; k_snps <- ${p.numInstrumentsK}; alpha <- ${row.alpha}
ncp <- ${m.nonCentralityLambda ?? 7.85}
f_stat <- ((N - k_snps - 1) / k_snps) * (r2_zx / (1 - r2_zx))
power_mr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("N=%d | Instrument F=%.1f | NCP=%.4f | MR Power=%.5f\\n", N, f_stat, ncp, power_mr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# Python Verification: Mendelian Randomization Power & First-Stage Instrument F
from scipy.stats import chi2, ncx2

N, r2_zx, k_snps, alpha = ${row.totalN}, ${p.r2InstrumentXz}, ${p.numInstrumentsK}, ${row.alpha}
ncp = ${m.nonCentralityLambda ?? 7.85}
f_stat = ((N - k_snps - 1) / k_snps) * (r2_zx / (1.0 - r2_zx))
pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, df=1), df=1, nc=ncp)
print(f"N={N} | Instrument F={f_stat:.1f} | NCP={ncp:.4f} | MR Power={pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Brion MJA, Shakhbazov K, Visscher PM',
        year: 2013,
        title: 'Calculating statistical power in Mendelian randomization studies',
        journal: 'International Journal of Epidemiology 42(5):1497-1501 (mRnd)',
      },
      {
        authors: 'Burgess S',
        year: 2014,
        title: 'Sample size and power calculations in Mendelian randomization with a single instrumental variable and a binary outcome',
        journal: 'International Journal of Epidemiology 43(3):922-929',
      },
    ],
  },

  // 6. Microbiome & Spatial Omics Beta-Diversity PERMANOVA (omega^2) & Dirichlet-Multinomial Power
  {
    id: 'microbiome-permanova-dmm',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Microbiome & Spatial Omics PERMANOVA (ω²) & Dirichlet-Multinomial Power (micropower / HMP)',
    nameZh: '微生物组与空间组学 β 多样性 PERMANOVA (ω²) 及 Dirichlet-Multinomial 丰度把握度',
    summaryEn:
      'Sample size and power for 16S/shotgun metagenomics and spatial niche composition studies using distance-based PERMANOVA adjusted variance explained ω² (Kelly et al. 2015 micropower) or overdispersed taxonomic Dirichlet-Multinomial Wald test (La Rosa et al. 2012 HMP).',
    summaryZh:
      '面向 16S / 宏基因组微生物组与空间多组学群落组成比较：支持基于成对距离矩阵（UniFrac / Bray-Curtis / Jaccard）的 PERMANOVA 校正方差效应量 ω²（Kelly et al. 2015 Bioinformatics）与纳入测序深度及过度离散 θ 的 Dirichlet-Multinomial 分类丰度检验（La Rosa et al. 2012 PLOS ONE）。',
    formulaLatex:
      '\\lambda_{\\text{PERM}} = N \\frac{\\omega^2}{1 - \\omega^2}, \\quad \\lambda_{\\text{DM}} = \\frac{n_1 n_2}{n_1 + n_2}\\frac{M}{1 + (M - 1)\\theta}\\sum_{k=1}^K \\frac{(\\pi_{1k} - \\pi_{2k})^2}{\\bar{\\pi}_k}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'omega2',
    effectSearchBounds: () => [0.002, 0.75],
    minN1: 4,
    parameters: [
      {
        key: 'communityModel',
        labelEn: 'Community / Compositional Statistical Model',
        labelZh: '群落与组成统计检验模型',
        hintEn: 'Distance-matrix PERMANOVA ω² (Kelly et al. 2015) or Dirichlet-Multinomial taxa counts (La Rosa et al. 2012)',
        hintZh: '基于距离矩阵的 β 多样性 PERMANOVA (ω²) 或基于物种分类计数的 Dirichlet-Multinomial 过度离散模型',
        type: 'select',
        defaultValue: 'permanova_omega2',
        options: [
          {
            value: 'permanova_omega2',
            labelEn: 'Pairwise-Distance Beta-Diversity PERMANOVA (Kelly et al. 2015 ω²)',
            labelZh: '成对距离矩阵 β 多样性 PERMANOVA 检验（UniFrac / Bray-Curtis · ω²）',
          },
          {
            value: 'dirichlet_multinomial',
            labelEn: 'Overdispersed Taxonomic Dirichlet-Multinomial Test (La Rosa et al. 2012 HMP)',
            labelZh: '分类计数过度离散 Dirichlet-Multinomial 群落检验（La Rosa 2012 · HMP）',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.3,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '显著性水准 (α)',
        hintEn: '0.05 for global community test',
        hintZh: '群落整体差异检验通常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-6,
        max: 0.2,
        step: 0.01,
      },
      {
        key: 'numGroups',
        labelEn: 'Number of Experimental / Clinical Groups (G)',
        labelZh: '比较组数 (G)',
        hintEn: '2 for case-control; >=3 for multi-arm treatment/diet cohorts',
        hintZh: '两组对照填 2，多干预/多亚型比较填 ≥ 3',
        type: 'number',
        defaultValue: 2,
        min: 2,
        max: 12,
        step: 1,
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'permanova_omega2',
      },
      {
        key: 'omega2',
        labelEn: 'PERMANOVA Adjusted Variance Explained (ω²)',
        labelZh: '群落 β 多样性校正解释方差比例 (ω²)',
        hintEn: 'Kelly et al. (2015) microbiome benchmarks: ~0.01–0.03 subtle clinical, 0.05–0.10 moderate, 0.15+ antibiotics/body-site',
        hintZh: 'Kelly (2015) 典型参考值：温和疾病/饮食效应 0.02~0.04，中等干预 0.05~0.10，抗生素或不同解剖部位 ≥ 0.15',
        type: 'number',
        defaultValue: 0.05,
        min: 0.002,
        max: 0.85,
        step: 0.01,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'permanova_omega2',
      },
      {
        key: 'numTaxa',
        labelEn: 'Number of Modelled Dominant Taxa / Niche Clusters (K)',
        labelZh: '纳入联合比较的优势菌属 / 空间生态位类别数 (K)',
        hintEn: 'Number of aggregated genera/phyla + rare-pooled bin (e.g. 10 to 25)',
        hintZh: '合并低丰度类群后的主要菌门/菌属或空间细胞邻域类别数（常取 8~25）',
        type: 'number',
        defaultValue: 12,
        min: 2,
        max: 100,
        step: 1,
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'dirichlet_multinomial',
      },
      {
        key: 'readsPerSample',
        labelEn: 'Sequencing Reads / Spatial Spots per Sample (M)',
        labelZh: '单样本测序有效 Reads 数或空间捕获点数 (M)',
        hintEn: 'e.g. 10,000–50,000 16S reads per specimen',
        hintZh: '每例标本有效分类 Reads 总数（16S 扩增子常为 10,000~50,000）',
        type: 'number',
        defaultValue: 15000,
        min: 100,
        max: 10000000,
        step: 5000,
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'dirichlet_multinomial',
      },
      {
        key: 'thetaOverdisp',
        labelEn: 'Dirichlet-Multinomial Overdispersion Parameter (θ)',
        labelZh: 'Dirichlet-Multinomial 生物过度离散参数 (θ)',
        hintEn: 'HMP empirical human microbiome θ: 0.01 (oral/saliva) to 0.05 (gut/stool); 0 = pure multinomial',
        hintZh: 'HMP 人类微生物组实测范围：口腔约 0.01~0.02，肠道粪便约 0.03~0.06（θ=0 退化为纯多项分布）',
        type: 'number',
        defaultValue: 0.03,
        min: 0,
        max: 0.5,
        step: 0.005,
        allowGrid: true,
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'dirichlet_multinomial',
      },
      {
        key: 'phiTaxaSq',
        labelEn: 'Normalized Taxonomic Profile Divergence (Φ² = Σ (π1k - π2k)² / π̄k)',
        labelZh: '群落丰度谱标准化差异效应量 (Φ² = Σ (π1k - π2k)² / π̄k)',
        hintEn: 'Chi-square divergence between group mean compositions (e.g. 0.02 subtle, 0.05 moderate, 0.12 strong)',
        hintZh: '两组平均物种相对丰度向量的归一化卡方散度（微小差异约 0.02，中等差异约 0.05，显著失调 ≥ 0.10）',
        type: 'number',
        defaultValue: 0.04,
        min: 0.001,
        max: 2.0,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => String(v.communityModel ?? 'permanova_omega2') === 'dirichlet_multinomial',
      },
      {
        key: 'n1',
        labelEn: 'Biological Subjects per Group (n)',
        labelZh: '每组独立受试者样本量 (n)',
        hintEn: 'Specimens/subjects per group',
        hintZh: '每个分组纳入的独立受试者/生物学标本数',
        type: 'number',
        defaultValue: 40,
        min: 4,
        max: 50000,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Low-Biomass / Rarefaction QC Exclusion Rate',
        labelZh: '低生物量 / 抽平深度不足剔除率',
        hintEn: 'Fraction of samples failing minimum read-depth rarefaction',
        hintZh: '因抽提失败或测序 Reads 低于抽平阈值剔除的标本比例',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1, params) => {
      const mode = String(params.communityModel ?? 'permanova_omega2');
      const alpha = Math.min(0.5, Math.max(1e-8, Number(params.alpha ?? 0.05)));

      if (mode === 'permanova_omega2') {
        const g = Math.max(2, Math.min(20, Math.round(Number(params.numGroups ?? 2))));
        const omega2 = Math.min(0.95, Math.max(0.0005, Number(params.omega2 ?? 0.05)));
        const totalN = n1 * g;
        const df1 = g - 1;
        const df2 = Math.max(2, totalN - g);
        const cohenF2 = omega2 / (1 - omega2);
        const lambda = totalN * cohenF2;
        const fCrit = fDistQuantile(1 - alpha, df1, df2);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, df1, df2, lambda)));
        return {
          power: pwr,
          n1,
          n2: g === 2 ? n1 : undefined,
          totalN,
          effectSize: Number(omega2.toFixed(4)),
          effectLabelEn: 'PERMANOVA ω²',
          effectLabelZh: '群落解释方差 ω²',
          extraMetrics: {
            groupsG: g,
            cohenFSq: Number(cohenF2.toFixed(4)),
            nonCentralityLambda: Number(lambda.toFixed(3)),
          },
        };
      }

      // Dirichlet-Multinomial overdispersed two-group community Wald test (La Rosa et al. 2012 PLOS ONE)
      const kTaxa = Math.max(2, Math.min(100, Math.round(Number(params.numTaxa ?? 12))));
      const mReads = Math.max(50, Number(params.readsPerSample ?? 15000));
      const theta = Math.min(0.9, Math.max(0, Number(params.thetaOverdisp ?? 0.03)));
      const phiSq = Math.max(0.0001, Number(params.phiTaxaSq ?? 0.04));

      const dmVif = 1 + (mReads - 1) * theta;
      const effectiveDepth = mReads / dmVif;
      const harmonicN = (n1 * n1) / (2 * n1);
      const lambdaDm = harmonicN * effectiveDepth * phiSq;
      const df = kTaxa - 1;
      const critChi = chiSquareQuantile(1 - alpha, df);
      const pwrDm = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, df, lambdaDm)));

      return {
        power: pwrDm,
        n1,
        n2: n1,
        totalN: 2 * n1,
        effectSize: Number(phiSq.toFixed(4)),
        effectLabelEn: 'Taxa Divergence Φ²',
        effectLabelZh: '丰度谱散度 Φ²',
        extraMetrics: {
          overdispersionVif: Number(dmVif.toFixed(1)),
          effectiveReadsCeiling: Number(effectiveDepth.toFixed(1)),
          nonCentralityLambda: Number(lambdaDm.toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const mode = String(p.communityModel ?? 'permanova_omega2');
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return mode === 'permanova_omega2'
          ? `依据微生物组/空间组学成对距离矩阵 PERMANOVA 把握度模型（Kelly et al. 2015），在比较组数 G = ${p.numGroups}、预期群落 β 多样性校正解释方差 ω² = ${row.effectSize}（等效 f² = ${m.cohenFSq}）及显著性水准 α = ${row.alpha} 条件下，每组纳入 n = ${row.n1} 例生物学标本（总样本量 N = ${row.totalN}，非中心参数 λ = ${m.nonCentralityLambda}）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计检出把握度。`
          : `依据分类计数过度离散 Dirichlet-Multinomial 群落比较模型（La Rosa et al. 2012, HMP），在纳入 K = ${p.numTaxa} 个主要分类单元、单标本测序深度 M = ${p.readsPerSample} reads、生物过度离散系数 θ = ${p.thetaOverdisp}（方差膨胀因子 VIF = ${m.overdispersionVif}，单标本等效信息上限 ${m.effectiveReadsCeiling}）、群落丰度谱散度 Φ² = ${row.effectSize} 及 α = ${row.alpha} 条件下，每组纳入 n = ${row.n1} 例受试者（总 N = ${row.totalN}，自由度 df = ${Number(p.numTaxa) - 1}，λ = ${m.nonCentralityLambda}）可获得 ${(row.achievedPower * 100).toFixed(2)}% 的把握度。`;
      }
      return mode === 'permanova_omega2'
        ? `Under the pairwise-distance beta-diversity PERMANOVA model (Kelly et al. 2015, micropower) across G = ${p.numGroups} groups with population adjusted variance explained ω² = ${row.effectSize} (f² = ${m.cohenFSq}) at α = ${row.alpha}, n = ${row.n1} biological subjects per group (total N = ${row.totalN}, non-centrality λ = ${m.nonCentralityLambda}) achieve ${(row.achievedPower * 100).toFixed(2)}% statistical power.`
        : `Under the overdispersed Dirichlet-Multinomial taxonomic community test (La Rosa et al. 2012, HMP) across K = ${p.numTaxa} taxa with sequencing depth M = ${p.readsPerSample} reads/sample, overdispersion θ = ${p.thetaOverdisp} (variance inflation VIF = ${m.overdispersionVif}, effective depth ceiling ${m.effectiveReadsCeiling}), compositional divergence Φ² = ${row.effectSize}, and α = ${row.alpha}, n = ${row.n1} subjects per group (total N = ${row.totalN}, df = ${Number(p.numTaxa) - 1}, λ = ${m.nonCentralityLambda}) yield ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const mode = String(p.communityModel ?? 'permanova_omega2');
      if (mode === 'permanova_omega2') {
        return `# R Verification: Microbiome / Spatial Omics Beta-Diversity PERMANOVA Power (Kelly et al. 2015)
G <- ${p.numGroups}; n_per_group <- ${row.n1}; N <- G * n_per_group
omega2 <- ${row.effectSize}; alpha <- ${row.alpha}
lambda <- N * (omega2 / (1 - omega2))
f_crit <- qf(1 - alpha, df1 = G - 1, df2 = N - G)
power_perm <- 1 - pf(f_crit, df1 = G - 1, df2 = N - G, ncp = lambda)
cat(sprintf("N=%d (%d/group) | omega2=%.4f | PERMANOVA Power=%.5f\\n", N, n_per_group, omega2, power_perm))`;
      }
      return `# R Verification: Dirichlet-Multinomial Taxonomic Community Power (La Rosa et al. 2012 HMP)
n <- ${row.n1}; K <- ${p.numTaxa}; M <- ${p.readsPerSample}; theta <- ${p.thetaOverdisp}
phi_sq <- ${row.effectSize}; alpha <- ${row.alpha}
eff_depth <- M / (1 + (M - 1) * theta)
lambda_dm <- (n / 2) * eff_depth * phi_sq
power_dm <- 1 - pchisq(qchisq(1 - alpha, df = K - 1), df = K - 1, ncp = lambda_dm)
cat(sprintf("Total N=%d | VIF=%.1f | Dirichlet-Multinomial Power=%.5f\\n", 2 * n, 1 + (M - 1) * theta, power_dm))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const mode = String(p.communityModel ?? 'permanova_omega2');
      if (mode === 'permanova_omega2') {
        return `# Python Verification: Microbiome / Spatial Omics PERMANOVA Power (Kelly et al. 2015)
from scipy.stats import f, ncf

G, n_per_group, omega2, alpha = ${p.numGroups}, ${row.n1}, ${row.effectSize}, ${row.alpha}
N = G * n_per_group
lam = N * (omega2 / (1.0 - omega2))
f_crit = f.ppf(1.0 - alpha, G - 1, N - G)
pwr = 1.0 - ncf.cdf(f_crit, G - 1, N - G, lam)
print(f"N={N} ({n_per_group}/group) | omega2={omega2:.4f} | PERMANOVA Power={pwr:.5f}")`;
      }
      return `# Python Verification: Dirichlet-Multinomial Taxonomic Community Power (La Rosa et al. 2012)
from scipy.stats import chi2, ncx2

n, K, M, theta = ${row.n1}, ${p.numTaxa}, ${p.readsPerSample}, ${p.thetaOverdisp}
phi_sq, alpha = ${row.effectSize}, ${row.alpha}
eff_depth = M / (1.0 + (M - 1.0) * theta)
lam = 0.5 * n * eff_depth * phi_sq
pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, K - 1), K - 1, lam)
print(f"Total N={2 * n} | Dirichlet-Multinomial Power={pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Kelly BJ, Gross R, Bittinger K, Sherrill-Mix S, Lewis JD, Collman RG, Bushman FD, Li H',
        year: 2015,
        title: 'Power and sample-size estimation for microbiome studies using pairwise distances and PERMANOVA',
        journal: 'Bioinformatics 31(15):2461-2468 (micropower)',
      },
      {
        authors: 'La Rosa PS, Brooks JP, Deych E, Boone EL, Edwards DJ, Wang Q, Sodergren E, Weinstock G, Shannon WD',
        year: 2012,
        title: 'Hypothesis testing and power calculations for taxonomic-based human microbiome data',
        journal: 'PLOS ONE 7(12):e52078 (HMP)',
      },
    ],
  },
];
