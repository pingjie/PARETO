import {
  binomialPmf,
  binomialUpperTail,
  chiSquareQuantile,
  nonCentralChiSquareCdf,
  nonCentralTCdf,
  normalCdf,
  normalPdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

/**
 * Solve Jung (2005) / Bi & Liu (2016) self-consistent Benjamini-Hochberg FDR per-feature alpha*
 * satisfying alpha* = [fdr * m1 * singleFeaturePower(alpha*)] / [m0 * (1 - fdr)].
 */
function solveBhPerFeatureAlpha(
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
    for (let iter = 0; iter < 36; iter++) {
      const mid = 0.5 * (lo + hi);
      if (gLog(mid) >= 0) lo = mid;
      else hi = mid;
    }
    alphaStar = Math.exp(0.5 * (lo + hi));
  }

  return { alphaStar, avgPower: evalPowerAtAlpha(alphaStar) };
}

/**
 * Exact SCOPIT Multinomial Joint Rare-Subpopulation Capture Probability (Davis, Gao & Navin 2019):
 * Computes P(X_1 >= cMin, ..., X_K >= cMin) where (X_1, ..., X_K, X_{K+1}) ~ Multinomial(N; pi, ..., pi, 1 - K*pi).
 * Factors S = sum_{j=1}^K X_j ~ Binomial(N, K*pi), and conditioned on S = s, evaluates exact symmetric
 * Multinomial(s; 1/K, ..., 1/K) lower-truncated survival via dynamic programming.
 */
function exactMultinomialRareCaptureProb(
  totalCellsN: number,
  rareFreqPi: number,
  minCellsC: number,
  numRareK: number
): number {
  const N = Math.max(1, Math.round(totalCellsN));
  const c = Math.max(1, Math.round(minCellsC));
  const K = Math.max(1, Math.min(12, Math.round(numRareK)));
  const pi = Math.min(0.999 / K, Math.max(1e-7, rareFreqPi));

  if (N < K * c) return 0;
  if (K === 1) {
    return binomialUpperTail(c, N, pi);
  }

  const pSum = Math.min(0.999999, K * pi);
  const muS = N * pSum;
  const sdS = Math.sqrt(Math.max(1e-9, N * pSum * (1 - pSum)));

  // If expected cells per rare population vastly exceeds threshold, negative-association Bonferroni/binomial tail is exact to 1e-14
  if (muS / K > c + 9 * Math.sqrt(Math.max(1, muS / K)) && muS > 450) {
    const singleMiss = 1 - binomialUpperTail(c, N, pi);
    return Math.max(0, Math.min(1, Math.pow(1 - singleMiss, K)));
  }

  const sMin = K * c;
  const sMax = Math.min(N, Math.max(sMin + 30, Math.ceil(muS + 8.5 * sdS + 25)));
  if (sMin > sMax) return 0;

  // Precompute log factorials up to sMax for exact symmetric multinomial DP
  const dpCap = Math.min(sMax, 520);
  const logFact = new Float64Array(dpCap + 1);
  for (let i = 1; i <= dpCap; i++) {
    logFact[i] = logFact[i - 1] + Math.log(i);
  }

  // condProb[s] = P(Y_1 >= c, ..., Y_K >= c | sum Y_j = s) for (Y_1..Y_K) ~ Multinomial(s; 1/K..1/K)
  // Using exponential generating coefficient: s! / K^s * [z^s] (sum_{m >= c} z^m / m!)^K
  let poly = new Float64Array(dpCap + 1);
  poly[0] = 1;
  for (let group = 1; group <= K; group++) {
    const next = new Float64Array(dpCap + 1);
    const minPrev = (group - 1) * c;
    const maxPrev = dpCap - (K - group + 1) * c;
    for (let prev = minPrev; prev <= maxPrev; prev++) {
      const baseVal = poly[prev];
      if (baseVal === 0) continue;
      for (let m = c; prev + m <= dpCap; m++) {
        // Multiply by 1 / (m! * K^m) incrementally to avoid overflow
        next[prev + m] += baseVal * Math.exp(-logFact[m] - m * Math.log(K));
      }
    }
    poly = next;
  }

  let totalProb = 0;
  for (let s = sMin; s <= sMax; s++) {
    const pS = binomialPmf(s, N, pSum);
    if (pS <= 1e-18) continue;
    let condOk: number;
    if (s <= dpCap) {
      condOk = Math.min(1, Math.max(0, poly[s] * Math.exp(logFact[s])));
    } else {
      // High-s tail where s > 520: union bound / independent binomial accurate to < 1e-10
      const pOneFail = 1 - binomialUpperTail(c, s, 1 / K);
      condOk = Math.max(0, 1 - K * pOneFail);
    }
    totalProb += pS * condOk;
  }

  return Math.min(1, Math.max(0, totalProb));
}

export const ADVANCED_OMICS_PROCEDURES: ProcedureDefinition[] = [
  // 8. Quantitative Proteomics & Metabolomics Mixed-Effects Design (MSstats / MSstatsTMT & BH-FDR)
  {
    id: 'msstats-proteomics-design',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Quantitative Proteomics & Metabolomics Mixed-Effects Design (MSstats DIA / TMT & BH-FDR)',
    nameZh: '定量蛋白质组与代谢组混合效应样本量设计（MSstats 非标 DIA / TMT 多重标记 & BH-FDR）',
    summaryEn:
      'Sample size and power for label-free DDA/DIA LC-MS/MS proteomics, untargeted metabolomics, and multiplexed TMT/iTRAQ experiments incorporating biological, technical-run, and peptide/feature variance components with missingness and proteome-wide Benjamini-Hochberg FDR control.',
    summaryZh:
      '面向非标记（Label-Free DDA/DIA）液质联用定量蛋白质组、非靶向代谢组及 TMT/iTRAQ 同位素多重标记实验：按 MSstats / MSstatsTMT 线性混合效应框架分解个体间生物方差、进样技术方差与肽段/特征残差方差（含缺失率校正），并支持全蛋白组 Benjamini-Hochberg FDR 控制。',
    formulaLatex:
      '\\operatorname{SE}(\\hat{\\Delta}_{\\log_2}) = \\sqrt{\\left(\\frac{1}{n_1}+\\frac{1}{n_2}\\right)\\left(\\sigma_{\\text{bio}}^2 + \\frac{\\sigma_{\\text{tech}}^2}{R} + \\frac{\\sigma_{\\text{pep}}^2}{R \\cdot F(1-\\eta)}\\right)}, \\quad \\delta = \\frac{|\\log_2(\\text{FC})|}{\\operatorname{SE}}, \\quad t_{\\nu}(\\delta)',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'foldChange',
    effectSearchBounds: () => [1.05, 10.0],
    minN1: 3,
    parameters: [
      {
        key: 'assayPlatform',
        labelEn: 'Mass-Spectrometry Quantification Workflow',
        labelZh: '质谱定量实验平台与设计模式',
        hintEn: 'Label-free DIA/DDA (MSstats) or isobaric TMT/iTRAQ multiplex mixtures (MSstatsTMT)',
        hintZh: '非标记 DIA/DDA 液质定量（MSstats）或同位素标记 TMT/iTRAQ 多混合物桥接设计（MSstatsTMT）',
        type: 'select',
        defaultValue: 'label_free_dia',
        options: [
          {
            value: 'label_free_dia',
            labelEn: 'Label-Free DIA / DDA Proteomics or LC-MS Metabolomics (MSstats)',
            labelZh: '非标记 DIA / DDA 定量蛋白组或非靶向代谢组 (MSstats)',
          },
          {
            value: 'tmt_multiplex',
            labelEn: 'Isobaric TMT / iTRAQ Multiplexed Mixtures with Bridge Channel (MSstatsTMT)',
            labelZh: 'TMT / iTRAQ 同位素多通道混合标记实验 (MSstatsTMT)',
          },
        ],
      },
      {
        key: 'fdrMode',
        labelEn: 'Multiple-Testing Framework',
        labelZh: '多重检验校正模式',
        hintEn: 'Proteome-wide Benjamini-Hochberg FDR across m proteins, or single-feature t-test (MSstats::designSampleSize)',
        hintZh: '全蛋白组/全代谢组 BH-FDR 自适应假发现率控制，或单蛋白/预设阈值精确非中心 t 检验',
        type: 'select',
        defaultValue: 'proteome_bh_fdr',
        options: [
          {
            value: 'proteome_bh_fdr',
            labelEn: 'Proteome-Wide Benjamini-Hochberg FDR Control (Choi et al. 2014 / Jung 2005)',
            labelZh: '全蛋白组 Benjamini-Hochberg FDR 假发现率控制',
          },
          {
            value: 'single_protein_t',
            labelEn: 'Single-Protein / Targeted PRM Exact Non-Central t-Test',
            labelZh: '靶向蛋白 PRM/MRM 或单特征预设 α 精确非中心 t 检验',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power / Average DA Sensitivity (1 - β)',
        labelZh: '目标统计把握度 / 平均差异蛋白检出率 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90（支持多值网格输入如 0.80, 0.90）',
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
        labelEn: 'Target BH-FDR (q) or Two-Sided Alpha (α)',
        labelZh: '目标假发现率 BH-FDR (q) 或双侧 α',
        hintEn: '0.05 standard for quantitative proteomics & metabolomics',
        hintZh: '定量蛋白组/代谢组常设 FDR = 0.05 或 0.01',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-7,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'foldChange',
        labelEn: 'Target Abundance Fold-Change (FC > 1)',
        labelZh: '目标蛋白/代谢物丰度倍数变化 (FC > 1)',
        hintEn: 'Linear abundance ratio (e.g. 1.5 corresponds to log2FC = 0.585; 2.0 corresponds to log2FC = 1.0)',
        hintZh: '线性丰度比值（如 1.5 对应 log2FC = 0.585，2.0 对应 log2FC = 1.0；支持网格输入）',
        type: 'number',
        defaultValue: 1.5,
        min: 1.05,
        max: 20,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'sdBioLog2',
        labelEn: 'Biological Subject SD on log₂ Scale (σ_bio)',
        labelZh: '个体间生物学标准差 log₂ 尺度 (σ_bio)',
        hintEn: '0.15-0.25 for cell lines, 0.35-0.55 for human tissue, 0.50-0.80 for plasma/serum cohorts',
        hintZh: '细胞系约 0.15~0.25，人类组织队列约 0.35~0.55，血浆/血清蛋白组常达 0.50~0.80',
        type: 'number',
        defaultValue: 0.4,
        min: 0.02,
        max: 4.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'sdTechLog2',
        labelEn: 'Technical LC-MS Run SD on log₂ Scale (σ_tech)',
        labelZh: '液质进样技术重复标准差 log₂ 尺度 (σ_tech)',
        hintEn: 'Typical modern DIA-MS run-to-run SD is 0.10-0.20 (0 if already absorbed into σ_bio)',
        hintZh: '现代 DIA 质谱技术重复标准差通常为 0.10~0.20（若已合并入总 SD 可设 0）',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 2.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'sdPeptideLog2',
        labelEn: 'Peptide / Transition Residual SD on log₂ Scale (σ_pep)',
        labelZh: '肽段 / 碎片离子残差标准差 log₂ 尺度 (σ_pep)',
        hintEn: 'Feature-level residual noise before protein summarization (typically 0.20-0.40; 0 for pre-summarized)',
        hintZh: '汇总到蛋白水平前的肽段/离子级残差噪声（常为 0.20~0.40；代谢物单峰定量可设 0.15）',
        type: 'number',
        defaultValue: 0.25,
        min: 0,
        max: 3.0,
        step: 0.05,
      },
      {
        key: 'techRunsPerSample',
        labelEn: 'Technical LC-MS Runs per Biological Sample (R)',
        labelZh: '每份生物样本的技术重复进样次数 (R)',
        hintEn: 'Usually R = 1 (investing budget in biological replicates n almost always outperforms R > 1)',
        hintZh: '通常为 1（增加独立生物样本数 n 的统计收益显著高于增加技术进样次数 R）',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 10,
        step: 1,
      },
      {
        key: 'peptidesPerProtein',
        labelEn: 'Quantified Peptides / Transitions per Protein (F)',
        labelZh: '每个蛋白质平均定量肽段 / 特征离子数 (F)',
        hintEn: 'Typical DIA quantifies 4-8 peptides/protein; set F = 1 for single-feature metabolomics',
        hintZh: 'DIA 蛋白组常见 4~8 条肽段/蛋白；非靶向代谢组单特征定量可设为 1',
        type: 'number',
        defaultValue: 5,
        min: 1,
        max: 100,
        step: 1,
      },
      {
        key: 'missingnessRate',
        labelEn: 'Feature-Level Missing Value Proportion (η_miss)',
        labelZh: '特征/肽段级缺失值比例 (η_miss)',
        hintEn: '0.05-0.15 for DIA-NN/Spectronaut, 0.20-0.35 for DDA label-free',
        hintZh: 'DIA 定量常见缺失率 0.05~0.15，传统 DDA 非标定量常达 0.20~0.35',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
      {
        key: 'tmtChannelsPerPlex',
        labelEn: 'TMT / iTRAQ Channels per Mixture Plex',
        labelZh: '每个 TMT 混合批次（Plex）总通道数',
        hintEn: 'e.g. 11 (TMT11), 16 (TMTpro 16-plex), or 18 (TMTpro 18-plex)',
        hintZh: '常用 TMT-11、TMTpro-16 或 TMTpro-18 通道',
        type: 'number',
        defaultValue: 16,
        min: 4,
        max: 32,
        step: 1,
        visibleWhen: (v) => String(v.assayPlatform ?? 'label_free_dia') === 'tmt_multiplex',
      },
      {
        key: 'tmtBridgeChannels',
        labelEn: 'Pooled Reference / Bridge Channels per Plex',
        labelZh: '每批次混合内标桥接通道数 (Bridge)',
        hintEn: 'Typically 1 or 2 pooled reference channels per TMT mixture for cross-plex normalization',
        hintZh: '跨批次归一化通常每 Plex 预留 1~2 个混合质控桥接通道（MSstatsTMT 推荐 ≥ 1）',
        type: 'number',
        defaultValue: 2,
        min: 0,
        max: 4,
        step: 1,
        visibleWhen: (v) => String(v.assayPlatform ?? 'label_free_dia') === 'tmt_multiplex',
      },
      {
        key: 'totalProteins',
        labelEn: 'Total Quantified Proteins / Metabolites Tested (m)',
        labelZh: '全组学总检验蛋白 / 代谢物特征数 (m)',
        hintEn: 'e.g. 5,000-8,000 for tissue DIA proteomics, 600-1,500 for plasma proteomics or metabolomics',
        hintZh: '组织/细胞深度 DIA 常见 5000~8000 个蛋白，血浆蛋白组或代谢组常见 600~2000 个特征',
        type: 'number',
        defaultValue: 5000,
        min: 10,
        max: 100000,
        step: 500,
        visibleWhen: (v) => String(v.fdrMode ?? 'proteome_bh_fdr') === 'proteome_bh_fdr',
      },
      {
        key: 'daProteins',
        labelEn: 'Expected Differentially Abundant Features (m₁)',
        labelZh: '预期真实差异丰度蛋白 / 代谢物数量 (m₁)',
        hintEn: 'Expected number of truly differential features (e.g. 100 to 300)',
        hintZh: '预期存在真实差异的特征数量（如 100~300，决定 BH-FDR 有效显著性阈值 α*）',
        type: 'number',
        defaultValue: 150,
        min: 1,
        max: 50000,
        step: 25,
        visibleWhen: (v) => String(v.fdrMode ?? 'proteome_bh_fdr') === 'proteome_bh_fdr',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Group Allocation Ratio (k = n₂ / n₁)',
        labelZh: '组间样本分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for balanced groups',
        hintZh: '1.0 表示两组均衡生物重复',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 10,
        step: 0.1,
      },
      {
        key: 'n1',
        labelEn: 'Biological Subjects in Group 1 (n₁)',
        labelZh: '组 1 生物学样本数 (n₁)',
        hintEn: 'Biological replicates in Group 1 when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出倍数时的组 1 独立生物样本数',
        type: 'number',
        defaultValue: 15,
        min: 3,
        max: 5000,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Sample QC Failure / Attrition Rate',
        labelZh: '样本制备失败 / 质控剔除率',
        hintEn: '0 to 0.50 (e.g. 0.05 for LC-MS QC exclusions)',
        hintZh: '酶解制样或质谱质控剔除预留比例（如 0.05 或 0.10）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const n1 = Math.max(3, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(3, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;

      const platform = String(params.assayPlatform ?? 'label_free_dia');
      const fdrMode = String(params.fdrMode ?? 'proteome_bh_fdr');
      const alphaOrFdr = Math.min(0.5, Math.max(1e-10, Number(params.alpha ?? 0.05)));
      const fc = Math.max(1.001, Number(params.foldChange ?? 1.5));
      const log2Fc = Math.abs(Math.log2(fc));

      const sdBio = Math.max(1e-4, Number(params.sdBioLog2 ?? 0.4));
      const sdTech = Math.max(0, Number(params.sdTechLog2 ?? 0.15));
      const sdPep = Math.max(0, Number(params.sdPeptideLog2 ?? 0.25));
      const runsR = Math.max(1, Math.round(Number(params.techRunsPerSample ?? 1)));
      const pepF = Math.max(1, Number(params.peptidesPerProtein ?? 5));
      const miss = Math.min(0.85, Math.max(0, Number(params.missingnessRate ?? 0.15)));
      const effFeatures = Math.max(1, pepF * (1 - miss));

      let varPerSubject =
        sdBio * sdBio +
        (sdTech * sdTech) / runsR +
        (sdPep * sdPep) / (runsR * effFeatures);
      let df = Math.max(2, totalN - 2);
      let tmtMixtures = 0;

      if (platform === 'tmt_multiplex') {
        const totalChannels = Math.max(4, Math.round(Number(params.tmtChannelsPerPlex ?? 16)));
        const bridgeChannels = Math.min(
          totalChannels - 2,
          Math.max(0, Math.round(Number(params.tmtBridgeChannels ?? 2)))
        );
        const bioChannelsPerPlex = Math.max(2, totalChannels - bridgeChannels);
        tmtMixtures = Math.ceil(totalN / bioChannelsPerPlex);
        // Within-plex reporter-ion ratio compression / bridge normalization penalty when multiple plexes are bridged
        const bridgeFactor =
          tmtMixtures > 1 && bridgeChannels > 0
            ? 1 + (sdTech * sdTech) / (bridgeChannels * Math.max(1e-6, varPerSubject))
            : 1;
        varPerSubject *= bridgeFactor;
        df = Math.max(2, totalN - tmtMixtures - 1);
      }

      const sdEffLog2 = Math.sqrt(varPerSubject);
      const seContrast = sdEffLog2 * Math.sqrt(1 / n1 + 1 / n2);
      const ncp = log2Fc / Math.max(1e-12, seContrast);

      const singleProteinPower = (a: number): number => {
        const clampedA = Math.min(0.9999, Math.max(1e-15, a));
        const tCrit = studentTQuantile(1 - clampedA / 2, df);
        const pUpper = 1 - nonCentralTCdf(tCrit, df, ncp);
        const pLower = nonCentralTCdf(-tCrit, df, ncp);
        return Math.min(1, Math.max(0, pUpper + pLower));
      };

      let power: number;
      let perProteinAlpha = alphaOrFdr;
      if (fdrMode === 'single_protein_t') {
        power = singleProteinPower(alphaOrFdr);
      } else {
        const mTotal = Math.max(10, Math.round(Number(params.totalProteins ?? 5000)));
        const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.daProteins ?? 150))));
        const solved = solveBhPerFeatureAlpha(alphaOrFdr, mTotal, m1, singleProteinPower);
        power = solved.avgPower;
        perProteinAlpha = solved.alphaStar;
      }

      return {
        power,
        n1,
        n2,
        totalN,
        effectSize: Number(fc.toFixed(4)),
        effectLabelEn: 'Fold-Change (FC)',
        effectLabelZh: '丰度倍数 (FC)',
        extraMetrics: {
          log2FoldChange: Number(log2Fc.toFixed(4)),
          effectiveSubjectSdLog2: Number(sdEffLog2.toFixed(4)),
          effectivePeptides: Number(effFeatures.toFixed(2)),
          perFeatureAlphaStar: Number(perProteinAlpha.toExponential(3)),
          totalLcMsRuns: platform === 'tmt_multiplex' ? tmtMixtures * runsR : totalN * runsR,
          requiredTmtPlexes: platform === 'tmt_multiplex' ? tmtMixtures : undefined,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isTmt = String(p.assayPlatform ?? 'label_free_dia') === 'tmt_multiplex';
      const isFdr = String(p.fdrMode ?? 'proteome_bh_fdr') === 'proteome_bh_fdr';
      if (lang === 'zh') {
        return `依据定量质谱混合效应实验设计模型（Choi et al. 2014 MSstats${isTmt ? ' / Huang et al. 2020 MSstatsTMT' : ''}），在个体生物标准差 σ_bio = ${p.sdBioLog2}、进样技术标准差 σ_tech = ${p.sdTechLog2}（R = ${p.techRunsPerSample} 次/样本）、特征残差 σ_pep = ${p.sdPeptideLog2}（有效特征数 ${m.effectivePeptides}，缺失率 ${Number(p.missingnessRate) * 100}%，汇总蛋白有效 log₂ SD = ${m.effectiveSubjectSdLog2}）条件下，为检出丰度倍数变化 FC = ${row.effectSize}（|log₂FC| = ${m.log2FoldChange}），${isFdr ? `控制全组学 Benjamini-Hochberg FDR ≤ ${row.alpha}（总特征 m = ${p.totalProteins}，预期差异特征 m₁ = ${p.daProteins}，等效单蛋白显著性阈值 α* = ${m.perFeatureAlphaStar}）` : `采用双侧显著性水准 α = ${row.alpha}`}，每组需 n₁ = ${row.n1}、n₂ = ${row.n2} 例独立生物学样本（总样本 N = ${row.totalN}${isTmt ? `，共需 ${m.requiredTmtPlexes} 个 TMT 混合批次` : `，共 ${m.totalLcMsRuns} 针液质进样`}），可达统计把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return `Using the quantitative mass-spectrometry linear mixed-effects design framework (Choi et al. 2014 MSstats${isTmt ? ' / Huang et al. 2020 MSstatsTMT' : ''}) with biological SD σ_bio = ${p.sdBioLog2}, technical run SD σ_tech = ${p.sdTechLog2} (R = ${p.techRunsPerSample} run/sample), and peptide residual SD σ_pep = ${p.sdPeptideLog2} (${m.effectivePeptides} effective features after ${Number(p.missingnessRate) * 100}% missingness; summarized log₂ SD = ${m.effectiveSubjectSdLog2}), detecting an abundance fold-change of FC = ${row.effectSize} (|log₂FC| = ${m.log2FoldChange}) ${isFdr ? `at proteome-wide Benjamini-Hochberg FDR = ${row.alpha} across m = ${p.totalProteins} features (m₁ = ${p.daProteins} differential; per-feature α* = ${m.perFeatureAlphaStar})` : `at two-sided α = ${row.alpha}`} requires n₁ = ${row.n1} and n₂ = ${row.n2} biological replicates (Total N = ${row.totalN}${isTmt ? ` across ${m.requiredTmtPlexes} TMT mixtures` : `, ${m.totalLcMsRuns} LC-MS runs`}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# R / Bioconductor Verification: Quantitative Proteomics Mixed-Effects Design (MSstats)
# Install Bioconductor MSstats if needed: BiocManager::install("MSstats")
n1 <- ${row.n1}; n2 <- ${row.n2}
fc <- ${row.effectSize}; delta_log2 <- abs(log2(fc))
sd_eff <- ${m.effectiveSubjectSdLog2} # Summarized subject-level log2 SD
df <- ${
        String(p.assayPlatform) === 'tmt_multiplex'
          ? Math.max(2, row.totalN - Number(m.requiredTmtPlexes ?? 1) - 1)
          : Math.max(2, row.totalN - 2)
      }
alpha_star <- ${m.perFeatureAlphaStar}
se_diff <- sd_eff * sqrt(1 / n1 + 1 / n2)
t_crit <- qt(1 - alpha_star / 2, df = df)
achieved_power <- 1 - pt(t_crit, df = df, ncp = delta_log2 / se_diff) +
  pt(-t_crit, df = df, ncp = delta_log2 / se_diff)
cat(sprintf("MSstats Analytical Non-Central t Power (n1=%d, n2=%d): %.5f\\n", n1, n2, achieved_power))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      return `# Python (SciPy) Verification: Quantitative Proteomics Mixed-Effects Power
import numpy as np
from scipy.stats import t, nct

n1, n2 = ${row.n1}, ${row.n2}
delta_log2 = abs(np.log2(${row.effectSize}))
sd_eff = ${m.effectiveSubjectSdLog2}
df = ${
        String(p.assayPlatform) === 'tmt_multiplex'
          ? Math.max(2, row.totalN - Number(m.requiredTmtPlexes ?? 1) - 1)
          : Math.max(2, row.totalN - 2)
      }
alpha_star = ${m.perFeatureAlphaStar}
ncp = delta_log2 / (sd_eff * np.sqrt(1 / n1 + 1 / n2))
t_crit = t.ppf(1 - alpha_star / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"Achieved Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Choi M, Chang CY, Clough T, Broudy D, Killeen T, MacLean B, Vitek O',
        year: 2014,
        title: 'MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments',
        journal: 'Bioinformatics 30(17):2524-2526',
      },
      {
        authors: 'Kohler D, Staniak M, Tsai TH, Huang T, Shulman N, Bernhardt OM, et al.',
        year: 2023,
        title: 'MSstats Version 4.0: Statistical Analyses of Quantitative Mass Spectrometry-Based Proteomic Experiments with Chromatography-Based Quantification at Scale',
        journal: 'Journal of Proteome Research 22(5):1466-1482',
      },
      {
        authors: 'Huang T, Choi M, Tzouros M, Golling S, Pandya NJ, Banfai B, Dunkley T, Vitek O',
        year: 2020,
        title: 'MSstatsTMT: Statistical Detection of Differentially Abundant Proteins in Experiments with Isobaric Labeling and Multiple Mixtures',
        journal: 'Molecular & Cellular Proteomics 19(10):1706-1723',
      },
    ],
  },

  // 9. Spatial Omics FOV Sampling & Single-Cell Rare Subpopulation Discovery (SCOPIT / Baker et al. 2023)
  {
    id: 'spatial-scopit-fov-design',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Spatial Omics FOV Sampling & Rare Cell-Subpopulation Discovery (SCOPIT & Baker 2023)',
    nameZh: '空间组学视野采样（FOV/ROI）与单细胞稀有细胞亚群捕获设计（SCOPIT / Baker 2023）',
    summaryEn:
      'Exact multinomial rare cell-state capture sample size (Davis, Gao & Navin 2019 SCOPIT) for single-cell/spatial atlases and multi-specimen spatial transcriptomics / multiplexed imaging Field-of-View (FOV) power accounting for within-tissue spatial patchiness ICC (Baker et al. 2023).',
    summaryZh:
      '覆盖单细胞与空间图谱稀有细胞亚群发现所需的精确多项分布捕获细胞数计算（Davis et al. 2019 SCOPIT：保证以目标概率同时捕获 K 类稀有细胞各至少 c 个），以及多标本空间转录组/多重免疫荧光（MERFISH/Xenium/CosMx/CODEX）视野（FOV/ROI）多水平采样把握度（Baker et al. 2023）。',
    formulaLatex:
      'P_{\\text{SCOPIT}} = P\\!\\left(\\bigcap_{j=1}^K \\{X_j \\ge c_{\\min}\\} \\,\\middle|\\, \\mathbf{X}\\sim\\operatorname{Multinomial}(N,\\boldsymbol{\\pi})\\right), \\quad \\sigma_{\\text{spec}}^2 = \\sigma_{\\text{bio}}^2 + \\frac{\\sigma_{\\text{fov}}^2}{m_{\\text{fov}}} + \\frac{1}{m_{\\text{fov}} C_{\\text{fov}} \\pi}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'rareFreqPi',
    effectSearchBounds: () => [0.0005, 0.45],
    minN1: 3,
    parameters: [
      {
        key: 'designMode',
        labelEn: 'Single-Cell / Spatial Sampling Objective',
        labelZh: '空间与单细胞实验设计目标',
        hintEn: 'Exact SCOPIT multinomial rare cell discovery or multi-specimen spatial FOV/ROI niche comparison',
        hintZh: 'SCOPIT 稀有细胞亚群精确多项分布捕获细胞数，或多患者组织切片空间视野（FOV/ROI）生态位比较',
        type: 'select',
        defaultValue: 'scopit_rare_subpop',
        options: [
          {
            value: 'scopit_rare_subpop',
            labelEn: 'Exact Multinomial Rare Cell-Subpopulation Discovery (SCOPIT · Davis et al. 2019)',
            labelZh: '稀有细胞亚群精确多项分布捕获细胞数 (SCOPIT · Davis 2019)',
          },
          {
            value: 'spatial_fov_roi',
            labelEn: 'Multi-Specimen Spatial Omics FOV / ROI Niche Comparison (Baker et al. 2023)',
            labelZh: '多标本空间组学视野 (FOV/ROI) 生态位富集比较 (Baker 2023)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Joint Capture Probability or Statistical Power (1 - β)',
        labelZh: '目标联合捕获概率或统计把握度 (1 - β)',
        hintEn: '0.95 standard for SCOPIT rare-cell atlas discovery; 0.80 or 0.90 for spatial FOV group comparison',
        hintZh: 'SCOPIT 稀有亚群捕获常设 0.95；空间 FOV 组间比较常设 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.95,
        min: 0.5,
        max: 0.9999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Alpha (α, for Spatial FOV Comparison)',
        labelZh: '双侧显著性水准 α（空间 FOV 组间比较模式）',
        hintEn: 'Used in Spatial FOV group comparison (e.g. 0.05 or Bonferroni-adjusted for multiple niches)',
        hintZh: '用于空间 FOV 组间生态位比较（如 0.05 或多邻域校正阈值）',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-6,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'rareFreqPi',
        labelEn: 'Rare Subpopulation / Spatial Niche Frequency (π)',
        labelZh: '目标稀有细胞亚群或空间生态位占比 (π)',
        hintEn: 'e.g. 0.01 (1%), 0.005 (0.5%), or 0.002 (0.2%); supports multi-grid "0.005, 0.01, 0.02"',
        hintZh: '目标稀有亚群或空间邻域细胞比例（如 0.01 = 1%，支持多值网格输入如 0.005, 0.01, 0.02）',
        type: 'number',
        defaultValue: 0.01,
        min: 0.0002,
        max: 0.49,
        step: 0.005,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'minCellsCapture',
        labelEn: 'Minimum Cells Required per Rare Subpopulation (c_min)',
        labelZh: '每类稀有亚群最少需捕获的细胞数 (c_min)',
        hintEn: 'Minimum cells needed for reliable clustering/marker calling (typically 10, 20, or 50 cells)',
        hintZh: '足以支撑稳定聚类与标志基因识别的最少捕获细胞数（常取 10、20 或 50 个细胞）',
        type: 'number',
        defaultValue: 10,
        min: 1,
        max: 200,
        step: 5,
        allowGrid: true,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'scopit_rare_subpop',
      },
      {
        key: 'numRarePopulationsK',
        labelEn: 'Number of Distinct Rare Subpopulations to Capture Jointly (K)',
        labelZh: '需同时捕获的独立稀有细胞亚群种类数 (K)',
        hintEn: 'K = 1 for single rare cell state; K >= 2 evaluates exact joint multinomial capture probability',
        hintZh: 'K = 1 为单一稀有亚群；K ≥ 2 计算同时捕获全部 K 类稀有亚群的精确多项分布联合概率',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 12,
        step: 1,
        allowGrid: true,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'scopit_rare_subpop',
      },
      {
        key: 'fovsPerSpecimen',
        labelEn: 'Imaged Fields of View (FOVs / ROIs) per Specimen (m_fov)',
        labelZh: '每份组织标本采集的空间视野数 (m_fov)',
        hintEn: 'Number of spatial ROIs/FOVs imaged per patient tissue block (e.g. 4, 8, or 15 FOVs)',
        hintZh: '每例患者组织切片扫描的视野 ROI 数量（如 4、8 或 15 个 FOV，支持网格对比）',
        type: 'number',
        defaultValue: 6,
        min: 1,
        max: 200,
        step: 1,
        allowGrid: true,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'cellsPerFov',
        labelEn: 'Segmented Cells per Spatial FOV (C_fov)',
        labelZh: '单个空间视野平均分割细胞数 (C_fov)',
        hintEn: 'Typical 0.5×0.5 mm tissue FOV contains 800-3,000 segmented cells',
        hintZh: '单个空间视野平均分割获得的细胞数（常见 800~3000 细胞/FOV）',
        type: 'number',
        defaultValue: 1500,
        min: 50,
        max: 100000,
        step: 250,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'spatialLog2Fc',
        labelEn: 'Target Spatial Niche / Co-Localization Fold-Change (FC)',
        labelZh: '目标空间生态位丰度或共定位富集倍数 (FC)',
        hintEn: 'Expected enrichment fold-change between patient groups (e.g. 1.6 or 2.0)',
        hintZh: '两组患者间空间邻域丰度或细胞共定位强度的预期倍数变化（如 1.6 或 2.0）',
        type: 'number',
        defaultValue: 1.75,
        min: 1.05,
        max: 15,
        step: 0.1,
        allowGrid: true,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'sdPatientSpatial',
        labelEn: 'Between-Patient Biological SD on log₂ Scale (σ_bio)',
        labelZh: '患者间空间特征生物学标准差 log₂ 尺度 (σ_bio)',
        hintEn: 'True patient-to-patient heterogeneity (typically 0.40-0.75)',
        hintZh: '不同患者组织标本间的真实生物学异质性标准差（常为 0.40~0.75）',
        type: 'number',
        defaultValue: 0.55,
        min: 0.05,
        max: 4.0,
        step: 0.05,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'sdWithinTissueFov',
        labelEn: 'Within-Tissue FOV Patchiness SD on log₂ Scale (σ_fov)',
        labelZh: '同一组织内不同视野的空间斑块异质性标准差 (σ_fov)',
        hintEn: 'Spatial patchiness across FOVs within the same tumor/organ (typically 0.50-1.00; reduced by 1/√m_fov)',
        hintZh: '同一切片不同区域（如肿瘤核心 vs 浸润边缘）的空间异质性 SD（增加 m_fov 可降低该误差）',
        type: 'number',
        defaultValue: 0.7,
        min: 0,
        max: 5.0,
        step: 0.05,
        visibleWhen: (v) => String(v.designMode ?? 'scopit_rare_subpop') === 'spatial_fov_roi',
      },
      {
        key: 'n1',
        labelEn: 'Total Sequenced Cells (SCOPIT) or Specimens in Group 1 (Spatial FOV)',
        labelZh: '捕获总细胞数（SCOPIT）或组 1 患者标本数（空间 FOV）',
        hintEn: 'Cells sequenced in SCOPIT mode, or biological specimens per arm in Spatial FOV mode',
        hintZh: 'SCOPIT 模式下为单样本测序总细胞数；空间 FOV 模式下为组 1 独立组织标本数',
        type: 'number',
        defaultValue: 1600,
        min: 3,
        max: 2000000,
        step: 50,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Doublet / Low-Quality Cell or Tissue QC Loss Rate',
        labelZh: '双细胞/低质量细胞或切片脱片剔除比例',
        hintEn: 'e.g. 0.10-0.15 for single-cell doublet/ambient-RNA QC filtering',
        hintZh: '单细胞双细胞/低质控过滤比例或空间切片脱片损耗率（如 0.10）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.7,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const mode = String(params.designMode ?? 'scopit_rare_subpop');
      const pi = Math.min(0.49, Math.max(0.0001, Number(params.rareFreqPi ?? 0.01)));

      if (mode === 'scopit_rare_subpop') {
        const totalCells = Math.max(1, Math.round(n1Input));
        const cMin = Math.max(1, Math.round(Number(params.minCellsCapture ?? 10)));
        const kPop = Math.max(1, Math.min(12, Math.round(Number(params.numRarePopulationsK ?? 1))));
        const prob = exactMultinomialRareCaptureProb(totalCells, pi, cMin, kPop);
        return {
          power: prob,
          n1: totalCells,
          totalN: totalCells,
          effectSize: Number(pi.toFixed(5)),
          effectLabelEn: 'Rare Cell Frequency π',
          effectLabelZh: '稀有亚群频率 π',
          extraMetrics: {
            expectedCellsPerSubpop: Number((totalCells * pi).toFixed(2)),
            minCellsRequiredEach: cMin,
            rareSubpopulationsK: kPop,
          },
        };
      }

      // Multi-specimen Spatial FOV / ROI niche comparison (Baker et al. 2023)
      const n1 = Math.max(3, Math.round(n1Input));
      const n2 = n1;
      const totalN = n1 + n2;
      const alpha = Math.min(0.5, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const mFov = Math.max(1, Math.round(Number(params.fovsPerSpecimen ?? 6)));
      const cFov = Math.max(20, Number(params.cellsPerFov ?? 1500));
      const fc = Math.max(1.01, Number(params.spatialLog2Fc ?? 1.75));
      const deltaLog2 = Math.abs(Math.log2(fc));
      const sdBio = Math.max(0.01, Number(params.sdPatientSpatial ?? 0.55));
      const sdFov = Math.max(0, Number(params.sdWithinTissueFov ?? 0.7));

      // Poisson cell-count variance on log2 scale: 1 / [(ln 2)^2 * m_fov * C_fov * pi]
      const ln2Sq = Math.LN2 * Math.LN2;
      const poissonCountVarLog2 = 1 / Math.max(1e-6, ln2Sq * mFov * cFov * pi);
      const specimenVarLog2 = sdBio * sdBio + (sdFov * sdFov) / mFov + poissonCountVarLog2;
      const seDiff = Math.sqrt(specimenVarLog2 * (1 / n1 + 1 / n2));
      const df = Math.max(2, totalN - 2);
      const ncp = deltaLog2 / Math.max(1e-12, seDiff);
      const tCrit = studentTQuantile(1 - alpha / 2, df);
      const pwr = Math.min(
        1,
        Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))
      );

      const intraTissueIcc =
        sdBio * sdBio / Math.max(1e-9, sdBio * sdBio + sdFov * sdFov);

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(pi.toFixed(4)),
        effectLabelEn: 'Niche Frequency π',
        effectLabelZh: '空间生态位占比 π',
        extraMetrics: {
          spatialFoldChange: fc,
          totalFovsImaged: totalN * mFov,
          totalSegmentedCells: Math.round(totalN * mFov * cFov),
          specimenEffectiveSdLog2: Number(Math.sqrt(specimenVarLog2).toFixed(4)),
          impliedSpatialIcc: Number(intraTissueIcc.toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      if (String(p.designMode ?? 'scopit_rare_subpop') === 'scopit_rare_subpop') {
        if (lang === 'zh') {
          return `依据 SCOPIT 单细胞/空间图谱稀有亚群精确多项分布捕获模型（Davis, Gao & Navin 2019, BMC Bioinformatics），为同时捕获 K = ${p.numRarePopulationsK} 类各占比 π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}% 的稀有细胞亚群、且每类至少获得 c_min = ${p.minCellsCapture} 个高质量细胞，共需测序 N = ${row.totalN} 个有效单细胞（每类亚群预期捕获 ${m.expectedCellsPerSubpop} 个细胞），联合捕获成功概率达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 双细胞与质控过滤损耗后，建议上机捕获至少 ${row.dropoutAdjustedN} 个细胞。` : ''}`;
        }
        return `According to the exact SCOPIT multinomial rare-subpopulation model (Davis, Gao & Navin 2019, BMC Bioinformatics), jointly capturing at least c_min = ${p.minCellsCapture} cells from each of K = ${p.numRarePopulationsK} rare cell population(s) present at frequency π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}% requires N = ${row.totalN} quality-filtered cells (expected ${m.expectedCellsPerSubpop} cells per rare population), achieving a ${(row.achievedPower * 100).toFixed(2)}% joint discovery probability.${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% doublet/QC filtering loss requires profiling ${row.dropoutAdjustedN} raw cells.` : ''}`;
      }
      if (lang === 'zh') {
        return `依据空间组学多视野分级采样把握度框架（Baker et al. 2023, Nature Methods），每例组织标本扫描 m_fov = ${p.fovsPerSpecimen} 个视野（每视野 ${p.cellsPerFov} 个细胞，目标空间生态位占比 π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}%），在患者间生物标准差 σ_bio = ${p.sdPatientSpatial}、切片内视野空间异质性 σ_fov = ${p.sdWithinTissueFov}（标本汇总有效 log₂ SD = ${m.specimenEffectiveSdLog2}）下，检出 FC = ${p.spatialLog2Fc} 倍空间富集差异（双侧 α = ${row.alpha}）需每组 n₁ = ${row.n1}、n₂ = ${row.n2} 例独立患者标本（总 N = ${row.totalN} 例标本，累计扫描 ${m.totalFovsImaged} 个 FOV、约 ${m.totalSegmentedCells} 个空间细胞），可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return `Following the multi-level spatial omics FOV sampling framework (Baker et al. 2023, Nature Methods) imaging m_fov = ${p.fovsPerSpecimen} FOVs per tissue specimen (${p.cellsPerFov} cells/FOV; target niche frequency π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}%) with between-patient SD σ_bio = ${p.sdPatientSpatial} and within-tissue FOV SD σ_fov = ${p.sdWithinTissueFov} (effective specimen log₂ SD = ${m.specimenEffectiveSdLog2}), detecting a spatial enrichment fold-change of FC = ${p.spatialLog2Fc} at two-sided α = ${row.alpha} requires n₁ = ${row.n1} and n₂ = ${row.n2} independent biological specimens (Total N = ${row.totalN} specimens, ${m.totalFovsImaged} total FOVs, ~${m.totalSegmentedCells} segmented cells) for ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      if (String(p.designMode ?? 'scopit_rare_subpop') === 'scopit_rare_subpop') {
        return `# R Verification: SCOPIT Rare Cell-Subpopulation Capture Probability (Davis et al. 2019)
N_cells <- ${row.totalN}
pi_rare <- ${p.rareFreqPi}
c_min <- ${p.minCellsCapture}
K_pop <- ${p.numRarePopulationsK}
if (K_pop == 1) {
  prob <- pbinom(c_min - 1, size = N_cells, prob = pi_rare, lower.tail = FALSE)
} else {
  set.seed(20261231)
  draws <- rmultinom(50000, size = N_cells, prob = c(rep(pi_rare, K_pop), 1 - K_pop * pi_rare))
  prob <- mean(apply(draws[1:K_pop, , drop = FALSE] >= c_min, 2, all))
}
cat(sprintf("SCOPIT Joint Capture Probability (N=%d cells, K=%d): %.5f\\n", N_cells, K_pop, prob))`;
      }
      const m = row.extraMetrics ?? {};
      return `# R Verification: Multi-Specimen Spatial Omics FOV Power (Baker et al. 2023)
n1 <- ${row.n1}; n2 <- ${row.n2}; df <- n1 + n2 - 2
delta_log2 <- abs(log2(${p.spatialLog2Fc}))
sd_spec <- ${m.specimenEffectiveSdLog2}
se <- sd_spec * sqrt(1 / n1 + 1 / n2)
t_crit <- qt(1 - ${row.alpha} / 2, df = df)
pwr <- 1 - pt(t_crit, df = df, ncp = delta_log2 / se) + pt(-t_crit, df = df, ncp = delta_log2 / se)
cat(sprintf("Spatial FOV Specimen-Level Power (N=%d specimens, %d FOVs): %.5f\\n", n1 + n2, (n1 + n2) * ${p.fovsPerSpecimen}, pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      if (String(p.designMode ?? 'scopit_rare_subpop') === 'scopit_rare_subpop') {
        return `# Python (SciPy) Verification: SCOPIT Rare Subpopulation Capture (Davis et al. 2019)
import numpy as np
from scipy.stats import binom

N_cells, pi_rare, c_min, K_pop = ${row.totalN}, ${p.rareFreqPi}, ${p.minCellsCapture}, ${p.numRarePopulationsK}
if K_pop == 1:
    prob = 1.0 - binom.cdf(c_min - 1, N_cells, pi_rare)
else:
    rng = np.random.default_rng(20261231)
    probs = [pi_rare] * K_pop + [1.0 - K_pop * pi_rare]
    draws = rng.multinomial(N_cells, probs, size=50000)
    prob = float(np.mean(np.all(draws[:, :K_pop] >= c_min, axis=1)))
print(f"SCOPIT Joint Capture Probability: {prob:.5f}")`;
      }
      const m = row.extraMetrics ?? {};
      return `# Python (SciPy) Verification: Spatial Omics Multi-FOV Power (Baker et al. 2023)
import numpy as np
from scipy.stats import t, nct

n1, n2 = ${row.n1}, ${row.n2}
df = n1 + n2 - 2
delta_log2 = abs(np.log2(${p.spatialLog2Fc}))
ncp = delta_log2 / (${m.specimenEffectiveSdLog2} * np.sqrt(1 / n1 + 1 / n2))
t_crit = t.ppf(1 - ${row.alpha} / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"Spatial FOV Achieved Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Davis A, Gao R, Navin NE',
        year: 2019,
        title: 'SCOPIT: sample size calculations for single-cell sequencing experiments',
        journal: 'BMC Bioinformatics 20:566',
      },
      {
        authors: 'Baker EAG, Schapiro D, Dumitrascu B, Vickovic S, Regev A',
        year: 2023,
        title: 'In silico tissue generation and power analysis for spatial omics',
        journal: 'Nature Methods 20(3):424-431',
      },
    ],
  },

  // 10. Epigenome-Wide Association Study (EWAS) DNA Methylation Power (450K / EPICv2, Mansell 2019 / Tsai & Bell 2015)
  {
    id: 'ewas-methylation-power',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Epigenome-Wide Association Study (EWAS) DNA Methylation Array Power (EPICv2 / 450K)',
    nameZh: '表观基因组关联研究（EWAS）DNA 甲基化芯片样本量与把握度（EPICv2 / 450K）',
    summaryEn:
      'Power and sample size for Illumina EPIC / EPICv2 (~935K CpGs, α = 9×10⁻⁸) and 450K (α = 2.4×10⁻⁷) case-control or paired/twin longitudinal EWAS using CpG β-value difference (Δβ), baseline methylation β₀ → M-value mapping, technical bead noise, and cell-composition covariate adjustment.',
    summaryZh:
      '面向 Illumina EPIC / EPICv2（α = 9×10⁻⁸）与 450K（α = 2.4×10⁻⁷）DNA 甲基化芯片的病例对照及配对/双生子纵向 EWAS 设计：纳入基线甲基化水平 β₀、甲基化率差值 Δβ（同步换算对数比 M 值变化 ΔM）、技术测量噪声与细胞组分去卷积协变量自由度损耗。',
    formulaLatex:
      '\\delta_{\\text{EWAS}} = \\frac{|\\Delta\\beta|}{\\sqrt{\\sigma_{\\beta}^2 + \\sigma_{\\text{tech}}^2}} \\sqrt{\\frac{n_1 n_2}{n_1 + n_2}(1 - R_{X,\\text{cell}}^2)}, \\quad M = \\log_2\\!\\left(\\frac{\\beta}{1-\\beta}\\right), \\quad t_{\\nu}(\\delta_{\\text{EWAS}})',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'deltaBeta',
    effectSearchBounds: () => [0.002, 0.45],
    minN1: 5,
    parameters: [
      {
        key: 'ewasDesign',
        labelEn: 'EWAS Cohort Structure',
        labelZh: 'EWAS 队列设计结构',
        hintEn: 'Independent case-control / two-group EWAS or paired longitudinal / discordant MZ twin EWAS',
        hintZh: '独立两样本病例对照 EWAS，或配对纵向随访 / 同卵双生子不一致性（MZ Twin）EWAS',
        type: 'select',
        defaultValue: 'case_control_beta',
        options: [
          {
            value: 'case_control_beta',
            labelEn: 'Case-Control / Two-Group EWAS with Cell-Composition Adjustment (Mansell et al. 2019)',
            labelZh: '独立病例对照 EWAS（含细胞组分反卷积协变量校正 · Mansell 2019）',
          },
          {
            value: 'paired_longitudinal_beta',
            labelEn: 'Paired Pre-Post / Discordant Monozygotic Twin EWAS (Tsai & Bell 2015)',
            labelZh: '配对纵向干预前后 / 同卵双生子 EWAS（Tsai & Bell 2015）',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90',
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
        labelEn: 'Epigenome-Wide Significance Threshold (α)',
        labelZh: '全表观基因组显著性阈值 (α)',
        hintEn: '9e-8 for EPIC/EPICv2 (Mansell 2019), 2.4e-7 for 450K (Saffari 2018), or 0.05 for single candidate CpG',
        hintZh: 'EPIC/EPICv2 全基因组标准为 9e-8（Mansell 2019），450K 标准为 2.4e-7（Saffari 2018），候选位点验证为 0.05',
        type: 'number',
        defaultValue: 9e-8,
        min: 1e-10,
        max: 0.5,
        step: 1e-7,
        allowGrid: true,
      },
      {
        key: 'deltaBeta',
        labelEn: 'Target Methylation Difference |Δβ| (0–1 Proportion Scale)',
        labelZh: '目标甲基化水平差值 |Δβ|（0~1 比例尺度）',
        hintEn: 'e.g. 0.02 (2% subtle environmental shift), 0.05 (5% moderate EWAS hit), 0.10 (10% strong DMR)',
        hintZh: '如 0.02（2% 复杂性状微效位点）、0.05（5% 中等差异位点）、0.10（10% 强效应甲基化位点）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.6,
        step: 0.01,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'baselineBeta0',
        labelEn: 'Baseline CpG Methylation Proportion (β₀)',
        labelZh: '对照组基线 CpG 甲基化比例 (β₀)',
        hintEn: 'Determines corresponding logit M-value shift ΔM (intermediate CpGs have β₀ ≈ 0.30–0.60)',
        hintZh: '用于换算对数比 M 值效应 ΔM（启动子低甲基化约 0.10~0.20，增强子中等甲基化约 0.40~0.60）',
        type: 'number',
        defaultValue: 0.5,
        min: 0.01,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'sdBiologicalBeta',
        labelEn: 'Inter-Individual Biological CpG SD (σ_β)',
        labelZh: '个体间 CpG 甲基化生物学标准差 (σ_β)',
        hintEn: 'Empirical EPIC median across variable probes is ~0.04–0.08 (Mansell et al. 2019)',
        hintZh: 'EPIC 芯片可变探针人群标准差中位数约为 0.04~0.08（Mansell et al. 2019）',
        type: 'number',
        defaultValue: 0.06,
        min: 0.005,
        max: 0.35,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'sdTechnicalBeta',
        labelEn: 'Bisulfite / Array Technical Measurement SD (σ_tech)',
        labelZh: '亚硫酸盐转化与芯片技术测量标准差 (σ_tech)',
        hintEn: 'Illumina BeadChip technical replicate SD is typically 0.010–0.015 (0 if σ_β is total observed SD)',
        hintZh: '芯片技术重复误差通常为 0.010~0.015（若 σ_β 已是观测总标准差可填 0）',
        type: 'number',
        defaultValue: 0.015,
        min: 0,
        max: 0.15,
        step: 0.005,
      },
      {
        key: 'cellCovariateCount',
        labelEn: 'Adjusted Covariates (Houseman Cell Fractions, Batch, Age/Sex)',
        labelZh: '回归模型校正协变量个数（细胞比例、批次、年龄性别等）',
        hintEn: 'e.g. 6 leukocyte fractions + age + sex + batch = 8–10 covariates',
        hintZh: '如全血 6 类白细胞比例（Houseman/EpiDISH）+ 年龄 + 性别 + 批次 ≈ 8~10 个协变量',
        type: 'number',
        defaultValue: 8,
        min: 0,
        max: 50,
        step: 1,
      },
      {
        key: 'r2ExposureCellComp',
        labelEn: 'Exposure Collinearity with Cell Composition & Covariates (R²_X,cov)',
        labelZh: '疾病/暴露与细胞组分及协变量的共线性决定系数 (R²_X,cov)',
        hintEn: '0 if orthogonal; 0.10–0.25 when disease shifts blood/tissue cell proportions (inflates variance by 1/(1-R²))',
        hintZh: '炎症/肿瘤常伴随白细胞或基质比例改变（如 R² = 0.15 将带来 1/(1-R²) 方差膨胀）',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.85,
        step: 0.05,
        visibleWhen: (v) => String(v.ewasDesign ?? 'case_control_beta') === 'case_control_beta',
      },
      {
        key: 'pairedCorrelationRho',
        labelEn: 'Within-Pair / Longitudinal CpG Methylation Correlation (ρ)',
        labelZh: '配对样本 / 同卵双生子间 CpG 甲基化相关系数 (ρ)',
        hintEn: 'Typically 0.50–0.80 for longitudinal blood or MZ twin pairs (Tsai & Bell 2015)',
        hintZh: '纵向随访或同卵双生子对内相关性通常为 0.50~0.80（ρ 越高配对省样本效应越显著）',
        type: 'number',
        defaultValue: 0.65,
        min: 0,
        max: 0.98,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.ewasDesign ?? 'case_control_beta') === 'paired_longitudinal_beta',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Control-to-Case Ratio (k = n₂ / n₁)',
        labelZh: '对照与病例样本分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for 1:1 case-control EWAS',
        hintZh: '1.0 为 1:1 均衡病例对照设计',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 10,
        step: 0.1,
        visibleWhen: (v) => String(v.ewasDesign ?? 'case_control_beta') === 'case_control_beta',
      },
      {
        key: 'n1',
        labelEn: 'Cases in Group 1 (Case-Control) or Number of Pairs (Paired EWAS)',
        labelZh: '病例组样本数 n₁（病例对照）或配对对数（配对/双生子 EWAS）',
        hintEn: 'Group 1 cases or total discordant pairs when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出 Δβ 时的病例数或双生子/前后配对数',
        type: 'number',
        defaultValue: 180,
        min: 5,
        max: 100000,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Bisulfite Conversion / Array QC Exclusion Rate',
        labelZh: '芯片质控不合格 / 性别错配剔除率',
        hintEn: '0 to 0.30 (typically 0.03–0.05 for MethylationEPIC QC)',
        hintZh: '甲基化芯片质控（检出 p 值、亚硫酸盐转化效率）常见剔除率约 3%~5%',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.4,
        step: 0.02,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const mode = String(params.ewasDesign ?? 'case_control_beta');
      const alpha = Math.min(0.5, Math.max(1e-12, Number(params.alpha ?? 9e-8)));
      const dBeta = Math.max(1e-5, Number(params.deltaBeta ?? 0.05));
      const beta0 = Math.min(0.98, Math.max(0.01, Number(params.baselineBeta0 ?? 0.5)));
      const beta1 = Math.min(
        0.999,
        Math.max(0.001, beta0 + dBeta <= 0.995 ? beta0 + dBeta : beta0 - dBeta)
      );
      const mVal0 = Math.log2(beta0 / (1 - beta0));
      const mVal1 = Math.log2(beta1 / (1 - beta1));
      const deltaM = Math.abs(mVal1 - mVal0);

      const sdBio = Math.max(1e-4, Number(params.sdBiologicalBeta ?? 0.06));
      const sdTech = Math.max(0, Number(params.sdTechnicalBeta ?? 0.015));
      const qCov = Math.max(0, Math.round(Number(params.cellCovariateCount ?? 8)));

      if (mode === 'paired_longitudinal_beta') {
        const nPairs = Math.max(5, Math.round(n1Input));
        const rho = Math.min(0.99, Math.max(0, Number(params.pairedCorrelationRho ?? 0.65)));
        const sdDiff = Math.sqrt(2 * (1 - rho) * sdBio * sdBio + 2 * sdTech * sdTech);
        const df = Math.max(2, nPairs - 1 - Math.min(nPairs - 3, Math.floor(qCov / 2)));
        const ncp = (dBeta * Math.sqrt(nPairs)) / Math.max(1e-12, sdDiff);
        const tCrit = studentTQuantile(1 - alpha / 2, df);
        const pwr = Math.min(
          1,
          Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))
        );
        return {
          power: pwr,
          n1: nPairs,
          totalN: nPairs * 2,
          effectSize: Number(dBeta.toFixed(4)),
          effectLabelEn: 'Methylation |Δβ|',
          effectLabelZh: '甲基化差值 |Δβ|',
          extraMetrics: {
            numberOfPairs: nPairs,
            arraysRequired: nPairs * 2,
            equivalentDeltaM: Number(deltaM.toFixed(4)),
            pairedDiffSdBeta: Number(sdDiff.toFixed(4)),
            degreesOfFreedom: df,
          },
        };
      }

      const n1 = Math.max(5, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(5, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const r2Cov = Math.min(0.9, Math.max(0, Number(params.r2ExposureCellComp ?? 0.1)));
      const sdTot = Math.sqrt(sdBio * sdBio + sdTech * sdTech);
      const df = Math.max(2, totalN - 2 - Math.min(totalN - 4, qCov));
      const effN = ((n1 * n2) / totalN) * (1 - r2Cov);
      const ncp = (dBeta / Math.max(1e-12, sdTot)) * Math.sqrt(Math.max(1e-9, effN));
      const tCrit = studentTQuantile(1 - alpha / 2, df);
      const pwr = Math.min(
        1,
        Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))
      );

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(dBeta.toFixed(4)),
        effectLabelEn: 'Methylation |Δβ|',
        effectLabelZh: '甲基化差值 |Δβ|',
        extraMetrics: {
          equivalentDeltaM: Number(deltaM.toFixed(4)),
          standardizedCohenD: Number((dBeta / sdTot).toFixed(4)),
          totalObservedSdBeta: Number(sdTot.toFixed(4)),
          cellCompVif: Number((1 / (1 - r2Cov)).toFixed(3)),
          degreesOfFreedom: df,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPaired = String(p.ewasDesign ?? 'case_control_beta') === 'paired_longitudinal_beta';
      if (lang === 'zh') {
        return isPaired
          ? `依据配对/双生子表观基因组关联研究（EWAS）效能模型（Tsai & Bell 2015, Int J Epidemiol），针对基线甲基化 β₀ = ${p.baselineBeta0}、目标甲基化差值 |Δβ| = ${row.effectSize}（等效 M 值变化 |ΔM| = ${m.equivalentDeltaM}），在个体生物标准差 σ_β = ${p.sdBiologicalBeta}、配对内相关性 ρ = ${p.pairedCorrelationRho}、技术噪声 σ_tech = ${p.sdTechnicalBeta}（配对差值 SD = ${m.pairedDiffSdBeta}）及显著性阈值 α = ${row.alpha} 下，共需 n = ${row.n1} 对配对样本（总计 ${row.totalN} 张甲基化芯片），统计把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `依据全表观基因组关联研究（EWAS）芯片统计效能框架（Mansell et al. 2019, BMC Genomics），在基线甲基化 β₀ = ${p.baselineBeta0}、个体生物标准差 σ_β = ${p.sdBiologicalBeta}、技术测量标准差 σ_tech = ${p.sdTechnicalBeta}（总观测 SD = ${m.totalObservedSdBeta}）下，校正 ${p.cellCovariateCount} 个协变量（细胞组分与暴露共线性 R² = ${p.r2ExposureCellComp}，方差膨胀因子 VIF = ${m.cellCompVif}），在全基因组显著性阈值 α = ${row.alpha} 下检出 |Δβ| = ${row.effectSize}（|ΔM| = ${m.equivalentDeltaM}，标准化效应 d = ${m.standardizedCohenD}）需病例 n₁ = ${row.n1} 例、对照 n₂ = ${row.n2} 例（总样本 N = ${row.totalN}），把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return isPaired
        ? `Following the paired/twin EWAS design framework (Tsai & Bell 2015, Int J Epidemiol) at baseline methylation β₀ = ${p.baselineBeta0}, biological SD σ_β = ${p.sdBiologicalBeta}, within-pair correlation ρ = ${p.pairedCorrelationRho}, and technical SD σ_tech = ${p.sdTechnicalBeta} (paired difference SD = ${m.pairedDiffSdBeta}), detecting |Δβ| = ${row.effectSize} (|ΔM| = ${m.equivalentDeltaM}) at α = ${row.alpha} requires ${row.n1} matched pairs (${row.totalN} total arrays), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`
        : `Using the Illumina MethylationEPIC EWAS linear model framework (Mansell et al. 2019, BMC Genomics) at baseline methylation β₀ = ${p.baselineBeta0}, biological SD σ_β = ${p.sdBiologicalBeta}, technical SD σ_tech = ${p.sdTechnicalBeta} (total CpG SD = ${m.totalObservedSdBeta}), and adjusting for ${p.cellCovariateCount} cell-composition/batch covariates (collinearity R² = ${p.r2ExposureCellComp}, VIF = ${m.cellCompVif}), detecting |Δβ| = ${row.effectSize} (|ΔM| = ${m.equivalentDeltaM}, Cohen's d = ${m.standardizedCohenD}) at epigenome-wide α = ${row.alpha} requires n₁ = ${row.n1} cases and n₂ = ${row.n2} controls (Total N = ${row.totalN}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPaired = String(p.ewasDesign ?? 'case_control_beta') === 'paired_longitudinal_beta';
      if (isPaired) {
        return `# R Verification: Paired / Twin EWAS Methylation Power (Tsai & Bell 2015)
n_pairs <- ${row.n1}
delta_beta <- ${row.effectSize}
sd_diff <- ${m.pairedDiffSdBeta}
df <- ${m.degreesOfFreedom}
alpha <- ${row.alpha}
t_crit <- qt(1 - alpha / 2, df = df)
ncp <- delta_beta * sqrt(n_pairs) / sd_diff
pwr <- 1 - pt(t_crit, df = df, ncp = ncp) + pt(-t_crit, df = df, ncp = ncp)
cat(sprintf("Paired EWAS Power (%d pairs, %d arrays): %.5f\\n", n_pairs, 2 * n_pairs, pwr))`;
      }
      return `# R Verification: Case-Control EPIC/450K EWAS Power (Mansell et al. 2019)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
delta_beta <- ${row.effectSize}
sd_tot <- ${m.totalObservedSdBeta}
r2_cov <- ${p.r2ExposureCellComp}
df <- ${m.degreesOfFreedom}
alpha <- ${row.alpha}
ncp <- (delta_beta / sd_tot) * sqrt((n1 * n2 / N) * (1 - r2_cov))
t_crit <- qt(1 - alpha / 2, df = df)
pwr <- 1 - pt(t_crit, df = df, ncp = ncp) + pt(-t_crit, df = df, ncp = ncp)
cat(sprintf("Case-Control EWAS Power (N=%d, alpha=%.2e): %.5f\\n", N, alpha, pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPaired = String(p.ewasDesign ?? 'case_control_beta') === 'paired_longitudinal_beta';
      return `# Python (SciPy) Verification: EWAS DNA Methylation Power
import numpy as np
from scipy.stats import t, nct

alpha = ${row.alpha}
df = ${m.degreesOfFreedom}
ncp = ${
        isPaired
          ? `${row.effectSize} * np.sqrt(${row.n1}) / ${m.pairedDiffSdBeta}`
          : `(${row.effectSize} / ${m.totalObservedSdBeta}) * np.sqrt((${row.n1} * ${row.n2} / ${row.totalN}) * (1 - ${p.r2ExposureCellComp}))`
      }
t_crit = t.ppf(1 - alpha / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"EWAS Achieved Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Mansell G, Gorrie-Stone TJ, Bao Y, Kumari M, Schalkwyk LS, Mill J, Hannon E',
        year: 2019,
        title: 'Guidance for DNA methylation studies: statistical insights from the Illumina EPIC array',
        journal: 'BMC Genomics 20:366',
      },
      {
        authors: 'Tsai PC, Bell JT',
        year: 2015,
        title: 'Power and sample size estimation for epigenome-wide association scans to detect differential DNA methylation',
        journal: 'International Journal of Epidemiology 44(4):1429-1441',
      },
      {
        authors: 'Graw S, Henn R, Thompson JA, Koestler DC',
        year: 2019,
        title: 'pwrEWAS: a user-friendly tool for comprehensive power estimation for epigenome-wide association studies (EWAS)',
        journal: 'BMC Bioinformatics 20:218',
      },
    ],
  },

  // 11. SNP-Heritability (GCTA-GREML) & Polygenic Risk Score Target-Cohort Power (Visscher 2014 / Dudbridge 2013)
  {
    id: 'greml-prs-heritability',
    categoryId: 'domain-omics-genetics',
    nameEn: 'SNP-Heritability (GCTA-GREML) & Polygenic Risk Score Target Power (Visscher 2014 / AVENGEME)',
    nameZh: 'SNP 遗传度估计（GCTA-GREML）与多基因风险评分（PRS）目标队列把握度（Visscher 2014 / Dudbridge 2013）',
    summaryEn:
      'Exact sampling-variance power for GCTA-GREML SNP-heritability in unrelated quantitative or ascertained case-control cohorts on the liability scale (Visscher et al. 2014 PLOS Genetics) and out-of-sample Polygenic Risk Score (PRS) prediction power from finite discovery GWAS training cohorts (Dudbridge 2013 AVENGEME).',
    summaryZh:
      '精确实现无关个体全基因组关系矩阵（GRM）的 GCTA-GREML 数量性状与病例对照易感性尺度（Liability Scale）SNP 遗传度检验把握度（Visscher et al. 2014 PLOS Genetics），以及给定发现集 GWAS 样本量与有效独立位点数下多基因风险评分（PRS）在独立验证队列中的预测解释度 R² 与检出把握度（Dudbridge 2013 AVENGEME）。',
    formulaLatex:
      '\\operatorname{Var}(\\hat{h}_{\\text{SNP}}^2) = \\frac{2}{N^2 v_G}, \\quad \\operatorname{Var}(\\hat{h}_L^2) = \\frac{2 K^4(1-K)^4}{N^2 v_G z_K^4 P^2(1-P)^2}, \\quad R_{\\text{PRS}}^2 = \\frac{h_{\\text{SNP}}^4}{h_{\\text{SNP}}^2 + M_{\\text{eff}} / N_{\\text{train}}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'h2Snp',
    effectSearchBounds: () => [0.01, 0.95],
    minN1: 30,
    parameters: [
      {
        key: 'geneticMethod',
        labelEn: 'Polygenic Architecture & Estimation Objective',
        labelZh: '多基因遗传结构与统计推断目标',
        hintEn: 'GCTA-GREML quantitative h²_SNP, case-control liability h²_L, or PRS target-cohort validation (AVENGEME)',
        hintZh: '数量性状 GREML 遗传度、病例对照易感性尺度 GREML 遗传度，或 PRS 多基因风险评分验证队列样本量',
        type: 'select',
        defaultValue: 'greml_quantitative',
        options: [
          {
            value: 'greml_quantitative',
            labelEn: 'GCTA-GREML Quantitative Trait SNP-Heritability (Visscher et al. 2014)',
            labelZh: 'GCTA-GREML 数量性状 SNP 遗传度检验 (Visscher 2014)',
          },
          {
            value: 'greml_case_control',
            labelEn: 'GCTA-GREML Case-Control Liability-Scale SNP-Heritability (Lee 2011 / Visscher 2014)',
            labelZh: 'GCTA-GREML 病例对照易感性尺度遗传度 h²_L (Visscher 2014)',
          },
          {
            value: 'prs_target_avengeme',
            labelEn: 'Polygenic Risk Score (PRS) Target-Cohort Validation Power (Dudbridge 2013 AVENGEME)',
            labelZh: '多基因风险评分 (PRS) 独立目标验证队列把握度 (Dudbridge 2013)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90',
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
        labelEn: 'Type-I Error Alpha (α)',
        labelZh: '显著性检验水准 (α)',
        hintEn: '0.05 standard (or Bonferroni-corrected across multiple traits/thresholds)',
        hintZh: '单性状检验常取 0.05；多表型 PRS 筛查可设为 Bonferroni 校正阈值',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-8,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'h2Snp',
        labelEn: 'True SNP-Heritability (h²_SNP or Liability h²_L)',
        labelZh: '真实常见变异 SNP 遗传度 (h²_SNP 或易感性尺度 h²_L)',
        hintEn: 'Proportion of phenotypic/liability variance tagged by genome-wide SNPs (typically 0.10 to 0.50)',
        hintZh: '全基因组 SNP 可解释的表型或疾病易感性方差比例（常见复杂性状约 0.10~0.50；支持网格）',
        type: 'number',
        defaultValue: 0.2,
        min: 0.005,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'varGrmOffDiag',
        labelEn: 'Off-Diagonal GRM Relatedness Variance (v_G)',
        labelZh: '无关个体全基因组关系矩阵非对角线元素方差 (v_G)',
        hintEn: '2e-5 is the empirical human autosome benchmark across unrelated individuals (Visscher et al. 2014)',
        hintZh: '人类常染色体无关个体标准经验值为 2e-5（对应约 50,000 个独立染色体片段，Visscher 2014）',
        type: 'number',
        defaultValue: 2e-5,
        min: 1e-6,
        max: 1e-3,
        step: 1e-6,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') !== 'prs_target_avengeme',
      },
      {
        key: 'prevalenceK',
        labelEn: 'Population Disease Lifetime Risk / Prevalence (K)',
        labelZh: '人群疾病患病率 / 终身发病风险 (K)',
        hintEn: 'e.g. 0.01 for schizophrenia, 0.05 for T2D/CAD, 0.15 for depression (0 = quantitative target in PRS mode)',
        hintZh: '如精神分裂症 0.01、冠心病/糖尿病 0.05（PRS 模式下若目标表型为连续变量请填 0）',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.5,
        step: 0.01,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') !== 'greml_quantitative',
      },
      {
        key: 'sampleCasePropP',
        labelEn: 'Case Proportion in Study Cohort (P = n_case / N)',
        labelZh: '研究队列中的病例占比 (P = n_case / N)',
        hintEn: '0.50 for 1:1 ascertained case-control study; equals K for unascertained biobank cohort',
        hintZh: '1:1 病例对照抽样为 0.50；自然人群队列通常接近患病率 K',
        type: 'number',
        defaultValue: 0.5,
        min: 0.01,
        max: 0.95,
        step: 0.05,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') !== 'greml_quantitative',
      },
      {
        key: 'discoveryTrainN',
        labelEn: 'Discovery GWAS Training Sample Size (N_train)',
        labelZh: '发现集训练 GWAS 总样本量 (N_train)',
        hintEn: 'Sample size of external summary-statistics GWAS used to train PRS weights (e.g. 50,000 or 200,000)',
        hintZh: '用于构建 PRS 权重的外部发现集 GWAS 样本量（如 50,000 或 200,000，支持网格对比）',
        type: 'number',
        defaultValue: 100000,
        min: 500,
        max: 5000000,
        step: 10000,
        allowGrid: true,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') === 'prs_target_avengeme',
      },
      {
        key: 'effectiveSnpsM',
        labelEn: 'Effective Independent Genome-Wide Markers (M_eff)',
        labelZh: '全基因组等效独立遗传标记数 (M_eff)',
        hintEn: '~50,000–60,000 independent LD blocks in human autosomes (Dudbridge 2013 / Daetwyler 2008)',
        hintZh: '人类全基因组 LD 裁剪后等效独立片段数通常为 50,000~60,000（Dudbridge 2013）',
        type: 'number',
        defaultValue: 60000,
        min: 100,
        max: 1000000,
        step: 5000,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') === 'prs_target_avengeme',
      },
      {
        key: 'causalFractionPi',
        labelEn: 'Effective Polygenic Sparsity / Shrinkage Factor (π_causal)',
        labelZh: '多基因稀疏收缩有效比例 (π_causal)',
        hintEn: '1.0 for unthresholded infinitesimal ridge PRS; 0.05–0.20 for Bayesian shrinkage (LDpred2 / PRS-CS) on sparse traits',
        hintZh: '1.0 为全位点无穷小岭回归下界；贝叶斯稀疏收缩（PRS-CS / LDpred2）在稀疏性状下常取 0.05~0.25',
        type: 'number',
        defaultValue: 1.0,
        min: 0.005,
        max: 1.0,
        step: 0.05,
        visibleWhen: (v) => String(v.geneticMethod ?? 'greml_quantitative') === 'prs_target_avengeme',
      },
      {
        key: 'n1',
        labelEn: 'Total Unrelated Individuals in Cohort (N)',
        labelZh: '目标研究队列无关个体总样本量 (N)',
        hintEn: 'Total unrelated cohort size N when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出遗传度时的无关个体总样本量 N',
        type: 'number',
        defaultValue: 5000,
        min: 30,
        max: 2000000,
        step: 100,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Cryptic Relatedness / Kinship Pruning Exclusion Rate',
        labelZh: '隐性亲缘关系（GRM > 0.025）与基因型质控剔除率',
        hintEn: 'GCTA-GREML prunes pairs with GRM > 0.025 (typically removing 5%–10% of biobank samples)',
        hintZh: 'GREML 需剔除亲缘系数 > 0.025 的个体（生物样本库中常剔除 5%~10%）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const N = Math.max(30, Math.round(n1Input));
      const method = String(params.geneticMethod ?? 'greml_quantitative');
      const alpha = Math.min(0.5, Math.max(1e-12, Number(params.alpha ?? 0.05)));
      const h2 = Math.min(0.98, Math.max(1e-4, Number(params.h2Snp ?? 0.2)));
      const critChi = chiSquareQuantile(1 - alpha, 1);

      if (method === 'greml_quantitative') {
        const vG = Math.max(1e-8, Number(params.varGrmOffDiag ?? 2e-5));
        const varH2 = 2 / (N * N * vG);
        const seH2 = Math.sqrt(varH2);
        const ncp = (h2 * h2) / Math.max(1e-18, varH2);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp)));
        return {
          power: pwr,
          n1: N,
          totalN: N,
          effectSize: Number(h2.toFixed(4)),
          effectLabelEn: 'SNP Heritability h²',
          effectLabelZh: 'SNP 遗传度 h²',
          extraMetrics: {
            expectedSeH2: Number(seH2.toFixed(4)),
            nonCentralityLambda: Number(ncp.toFixed(3)),
            effectiveSegmentsMeff: Math.round(1 / vG),
          },
        };
      }

      if (method === 'greml_case_control') {
        const vG = Math.max(1e-8, Number(params.varGrmOffDiag ?? 2e-5));
        const K = Math.min(0.49, Math.max(0.0002, Number(params.prevalenceK ?? 0.05)));
        const P = Math.min(0.95, Math.max(0.01, Number(params.sampleCasePropP ?? 0.5)));
        const threshT = normalQuantile(1 - K);
        const zHeight = Math.max(1e-8, normalPdf(threshT));
        const scaleFactor = (K * (1 - K)) / (zHeight * P * (1 - P));
        const varH2L = (2 / (N * N * vG)) * Math.pow(scaleFactor, 4);
        const seH2L = Math.sqrt(varH2L);
        const ncp = (h2 * h2) / Math.max(1e-18, varH2L);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp)));
        const nCases = Math.round(N * P);
        return {
          power: pwr,
          n1: N,
          totalN: N,
          effectSize: Number(h2.toFixed(4)),
          effectLabelEn: 'Liability h²_L',
          effectLabelZh: '易感性遗传度 h²_L',
          extraMetrics: {
            impliedCases: nCases,
            impliedControls: N - nCases,
            expectedSeH2Liability: Number(seH2L.toFixed(4)),
            nonCentralityLambda: Number(ncp.toFixed(3)),
          },
        };
      }

      // PRS Target-Cohort Power (Dudbridge 2013 AVENGEME / Daetwyler 2008)
      const nTrain = Math.max(100, Number(params.discoveryTrainN ?? 100000));
      const mEff = Math.max(10, Number(params.effectiveSnpsM ?? 60000));
      const piCausal = Math.min(1, Math.max(0.001, Number(params.causalFractionPi ?? 1.0)));
      const effectiveNoiseRatio = (mEff * piCausal) / nTrain;
      const r2PrsLiability = (h2 * h2) / Math.max(1e-9, h2 + effectiveNoiseRatio);

      const K = Math.min(0.49, Math.max(0, Number(params.prevalenceK ?? 0)));
      const P = Math.min(0.95, Math.max(0.01, Number(params.sampleCasePropP ?? 0.5)));
      let r2Observed = r2PrsLiability;
      if (K >= 0.0005) {
        const zK = Math.max(1e-8, normalPdf(normalQuantile(1 - K)));
        const thetaObs = (zK * zK * P * (1 - P)) / (K * K * (1 - K) * (1 - K));
        r2Observed = Math.min(0.95, r2PrsLiability * thetaObs);
      }

      const ncp = N * (r2Observed / Math.max(1e-6, 1 - r2Observed));
      const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp)));
      // Implied AUC for binary disease prediction from liability R2 (Wray et al. 2010)
      const impliedAuc =
        K >= 0.0005 ? Number(normalCdf(Math.sqrt(r2PrsLiability / 2)).toFixed(4)) : undefined;

      return {
        power: pwr,
        n1: N,
        totalN: N,
        effectSize: Number(h2.toFixed(4)),
        effectLabelEn: 'Trait h²_SNP',
        effectLabelZh: '性状 h²_SNP',
        extraMetrics: {
          expectedPrsR2Liability: Number(r2PrsLiability.toFixed(5)),
          expectedPrsR2Observed: Number(r2Observed.toFixed(5)),
          nonCentralityLambda: Number(ncp.toFixed(3)),
          impliedBinaryAuc: impliedAuc,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const method = String(p.geneticMethod ?? 'greml_quantitative');
      if (lang === 'zh') {
        if (method === 'greml_quantitative') {
          return `依据无关个体 GCTA-GREML 数量性状 SNP 遗传度抽样方差公式（Visscher et al. 2014, PLOS Genetics），在全基因组关系矩阵非对角线方差 v_G = ${p.varGrmOffDiag}（约 ${m.effectiveSegmentsMeff} 个独立染色体片段）及显著性水准 α = ${row.alpha} 下，检出真实 SNP 遗传度 h²_SNP = ${row.effectSize} 需无关个体样本 N = ${row.totalN} 例（遗传度预期标准误 SE = ${m.expectedSeH2}，非中心参数 λ = ${m.nonCentralityLambda}），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
        }
        if (method === 'greml_case_control') {
          return `依据病例对照抽样易感性尺度（Liability Scale）GCTA-GREML 遗传度检验模型（Lee et al. 2011; Visscher et al. 2014），针对人群患病率 K = ${p.prevalenceK}、队列病例占比 P = ${p.sampleCasePropP} 的二分类疾病，在 v_G = ${p.varGrmOffDiag} 与 α = ${row.alpha} 下检出易感性尺度遗传度 h²_L = ${row.effectSize} 共需无关个体 N = ${row.totalN} 例（含病例 ${m.impliedCases} 例、对照 ${m.impliedControls} 例，预期 SE(h²_L) = ${m.expectedSeH2Liability}），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
        }
        return `依据多基因风险评分（PRS）有限训练样本预测衰减理论（Dudbridge 2013, PLOS Genetics, AVENGEME），当外部发现集 GWAS 训练样本量 N_train = ${p.discoveryTrainN}、性状 SNP 遗传度 h²_SNP = ${row.effectSize}（等效独立位点 M_eff = ${p.effectiveSnpsM}，稀疏收缩系数 ${p.causalFractionPi}）时，PRS 在独立验证集中的预期解释方差为 R²_PRS = ${m.expectedPrsR2Observed}${m.impliedBinaryAuc ? `（对应疾病区分度 AUC ≈ ${m.impliedBinaryAuc}）` : ''}；在 α = ${row.alpha} 下目标验证队列需 N = ${row.totalN} 例无关个体以达到 ${(row.achievedPower * 100).toFixed(2)}% 检出把握度。`;
      }
      if (method === 'greml_quantitative') {
        return `Using the analytical GCTA-GREML sampling-variance formula for unrelated individuals (Visscher et al. 2014, PLOS Genetics) with off-diagonal GRM variance v_G = ${p.varGrmOffDiag} (~${m.effectiveSegmentsMeff} independent chromosome segments), detecting a quantitative SNP-heritability of h²_SNP = ${row.effectSize} at α = ${row.alpha} requires N = ${row.totalN} unrelated subjects (expected SE = ${m.expectedSeH2}, non-centrality λ = ${m.nonCentralityLambda}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
      }
      if (method === 'greml_case_control') {
        return `Following the ascertained case-control liability-scale GCTA-GREML power formulation (Lee et al. 2011; Visscher et al. 2014) for a disease with population prevalence K = ${p.prevalenceK} and sample case proportion P = ${p.sampleCasePropP} (v_G = ${p.varGrmOffDiag}), detecting liability-scale SNP-heritability h²_L = ${row.effectSize} at α = ${row.alpha} requires N = ${row.totalN} unrelated individuals (${m.impliedCases} cases and ${m.impliedControls} controls; SE(h²_L) = ${m.expectedSeH2Liability}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
      }
      return `Following Dudbridge (2013, PLOS Genetics, AVENGEME) for a Polygenic Risk Score trained on N_train = ${p.discoveryTrainN} discovery GWAS individuals (h²_SNP = ${row.effectSize}, M_eff = ${p.effectiveSnpsM} independent markers, sparsity factor ${p.causalFractionPi}), expected out-of-sample PRS variance explained is R²_PRS = ${m.expectedPrsR2Observed}${m.impliedBinaryAuc ? ` (implied ROC AUC ≈ ${m.impliedBinaryAuc})` : ''}, requiring a target validation cohort of N = ${row.totalN} individuals at α = ${row.alpha} for ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const method = String(p.geneticMethod ?? 'greml_quantitative');
      if (method === 'greml_quantitative') {
        return `# R Verification: GCTA-GREML Quantitative SNP-Heritability Power (Visscher et al. 2014)
N <- ${row.totalN}; h2 <- ${row.effectSize}; v_g <- ${p.varGrmOffDiag}; alpha <- ${row.alpha}
var_h2 <- 2 / (N^2 * v_g)
ncp <- h2^2 / var_h2
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("GCTA-GREML SE(h2) = %.4f, Power (N=%d) = %.5f\\n", sqrt(var_h2), N, pwr))`;
      }
      if (method === 'greml_case_control') {
        return `# R Verification: GCTA-GREML Case-Control Liability SNP-Heritability Power (Visscher et al. 2014)
N <- ${row.totalN}; h2_L <- ${row.effectSize}; v_g <- ${p.varGrmOffDiag}
K <- ${p.prevalenceK}; P <- ${p.sampleCasePropP}; alpha <- ${row.alpha}
z_K <- dnorm(qnorm(1 - K))
var_h2L <- (2 / (N^2 * v_g)) * ((K * (1 - K)) / (z_K * P * (1 - P)))^4
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = h2_L^2 / var_h2L)
cat(sprintf("GCTA-GREML Case-Control SE(h2_L) = %.4f, Power = %.5f\\n", sqrt(var_h2L), pwr))`;
      }
      return `# R Verification: Polygenic Risk Score Target Cohort Power (Dudbridge 2013 AVENGEME)
N_target <- ${row.totalN}; r2_obs <- ${m.expectedPrsR2Observed}; alpha <- ${row.alpha}
ncp <- N_target * r2_obs / (1 - r2_obs)
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("PRS Target Cohort R2 = %.5f, Power (N=%d) = %.5f\\n", r2_obs, N_target, pwr))`;
    },
    generatePythonCode: (row) => {
      const m = row.extraMetrics ?? {};
      return `# Python (SciPy) Verification: GREML / PRS Non-Central Chi-Square Power
from scipy.stats import chi2, ncx2

alpha = ${row.alpha}
ncp = ${m.nonCentralityLambda}
crit = chi2.ppf(1 - alpha, df=1)
pwr = 1.0 - ncx2.cdf(crit, df=1, nc=ncp)
print(f"Achieved Power (ncp={ncp:.3f}): {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Visscher PM, Hemani G, Vinkhuyzen AAE, Chen GB, Lee SH, Wray NR, Goddard ME, Yang J',
        year: 2014,
        title: 'Statistical power to detect genetic (co)variance of complex traits using SNP data in unrelated samples',
        journal: 'PLOS Genetics 10(4):e1004269',
      },
      {
        authors: 'Dudbridge F',
        year: 2013,
        title: 'Power and predictive accuracy of polygenic risk scores',
        journal: 'PLOS Genetics 9(3):e1003348',
      },
      {
        authors: 'Lee SH, Wray NR, Goddard ME, Visscher PM',
        year: 2011,
        title: 'Estimating missing heritability for disease from genome-wide association studies',
        journal: 'American Journal of Human Genetics 88(3):294-305',
      },
    ],
  },

  // 12. Pooled CRISPR Screen & Single-Cell Perturb-Seq Guide-Aggregation Design (MAGeCK / Dixit 2016)
  {
    id: 'crispr-pooled-screen-power',
    categoryId: 'domain-omics-genetics',
    nameEn: 'Pooled CRISPR Knockout/CRISPRi Screen & Single-Cell Perturb-Seq Design (MAGeCK & Perturb-Seq)',
    nameZh: '全基因组混合 CRISPR 功能筛选与单细胞 Perturb-Seq 样本量设计（MAGeCK / Dixit 2016）',
    summaryEn:
      'Power and replicate/cell representation design for genome-wide pooled CRISPR-Cas9 dropout/enrichment screens (Li et al. 2014 MAGeCK Negative Binomial guide-to-gene aggregation with cell bottleneck representation) and single-cell Perturb-seq screens incorporating Poisson MOI lentiviral transduction efficiency.',
    summaryZh:
      '面向全基因组或靶向文库混合 CRISPR-Cas9 / CRISPRi 功能遗传筛选（Li et al. 2014 MAGeCK：融合每基因多条 sgRNA 聚合、传代细胞覆盖度瓶颈、测序深度与全库 BH-FDR）以及单细胞 Perturb-seq 扰动转录组实验（纳入慢病毒泊松 MOI 单向导细胞比例与非靶向对照 NTC 细胞数）的精确效能评估。',
    formulaLatex:
      'v_{\\text{gene}} = \\frac{1 + (k_{\\text{sg}}-1)\\rho_{\\text{sg}}}{k_{\\text{sg}}}\\left(\\frac{1}{D_{\\text{sg}}} + \\frac{1}{C_{\\text{rep}}} + \\psi_{\\text{sg}}^2\\right), \\quad Z = \\frac{\\eta_{\\text{guide}}|\\ln(\\text{FC})|}{\\sqrt{v_{\\text{gene}}(1/n_1 + 1/n_2)}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'foldChange',
    effectSearchBounds: () => [1.08, 15.0],
    minN1: 2,
    parameters: [
      {
        key: 'screenModality',
        labelEn: 'Functional Genomics Perturbation Modality',
        labelZh: 'CRISPR 功能基因组筛选模式',
        hintEn: 'Bulk pooled CRISPR proliferation/FACS screen (replicates n₁) or single-cell Perturb-seq (cells per sgRNA n₁)',
        hintZh: '常规混合文库表型/流式筛选（求解独立筛选生物学重复数 n₁），或单细胞 Perturb-seq（求解每条 sgRNA 捕获单细胞数 n₁）',
        type: 'select',
        defaultValue: 'bulk_crispr_screen',
        options: [
          {
            value: 'bulk_crispr_screen',
            labelEn: 'Bulk Pooled CRISPR-Cas9 / CRISPRi Screen Replicates (MAGeCK · Li et al. 2014)',
            labelZh: '混合文库 CRISPR 表型筛选生物学重复设计 (MAGeCK · Li 2014)',
          },
          {
            value: 'perturb_seq_sc',
            labelEn: 'Single-Cell Perturb-Seq / CROP-Seq Cells per Guide (Dixit et al. 2016)',
            labelZh: '单细胞 Perturb-Seq / CROP-Seq 每条 sgRNA 捕获细胞数设计 (Dixit 2016)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Gene-Hit Detection Power (1 - β)',
        labelZh: '目标靶基因检出把握度 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90',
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
        labelEn: 'Target Library-Wide Benjamini-Hochberg FDR (q)',
        labelZh: '目标文库级 Benjamini-Hochberg 假发现率 FDR (q)',
        hintEn: '0.05 or 0.10 standard for MAGeCK RRA / MLE & Perturb-seq DE',
        hintZh: 'MAGeCK 基因水平筛选与 Perturb-seq 常设 FDR = 0.05 或 0.10',
        type: 'number',
        defaultValue: 0.05,
        min: 1e-6,
        max: 0.5,
        step: 0.01,
        allowGrid: true,
      },
      {
        key: 'foldChange',
        labelEn: 'Target Depletion / Transcriptional Fold-Change (FC > 1)',
        labelZh: '目标必需基因耗竭或下游转录本倍数变化 (FC > 1)',
        hintEn: 'e.g. 2.0 (2-fold dropout in proliferation screen) or 1.4 (30%–40% Perturb-seq target shift)',
        hintZh: '混合表型筛选常为 1.8~2.5 倍耗竭/富集；单细胞 Perturb-seq 下游靶基因常见 1.3~1.8 倍变化',
        type: 'number',
        defaultValue: 2.0,
        min: 1.05,
        max: 25,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'guidesPerGene',
        labelEn: 'Independent sgRNAs Targeting Each Gene (k_sg)',
        labelZh: '每个靶基因设计的独立 sgRNA 条数 (k_sg)',
        hintEn: '4 sgRNAs/gene in Brunello/Gattinara, 6 in GeCKOv2, 2–3 in compact Perturb-seq libraries',
        hintZh: 'Brunello 标准文库为 4 条/基因，GeCKOv2 为 6 条，紧凑型 Perturb-seq 文库常取 2~4 条',
        type: 'number',
        defaultValue: 4,
        min: 1,
        max: 20,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'guideEfficacy',
        labelEn: 'Active On-Target Guide Cleavage / Knockdown Efficacy (η_guide)',
        labelZh: 'sgRNA 平均有效切割 / 敲低活性比例 (η_guide)',
        hintEn: '0.75–0.85 for optimized V2/V3 CRISPRko/CRISPRi libraries',
        hintZh: '优化后的第二/三代 sgRNA 文库平均有效活性约为 0.75~0.85',
        type: 'number',
        defaultValue: 0.8,
        min: 0.2,
        max: 1.0,
        step: 0.05,
      },
      {
        key: 'cellRepresentation',
        labelEn: 'Bottleneck Cell Representation per sgRNA (C_rep)',
        labelZh: '感染及传代瓶颈期每条 sgRNA 平均细胞覆盖度 (C_rep)',
        hintEn: '500×–1000× recommended for dropout screens; < 200× inflates bottleneck drift variance',
        hintZh: '负向耗竭筛选推荐 500×~1000× 细胞覆盖度（低于 200× 会导致严重的随机漂变噪声）',
        type: 'number',
        defaultValue: 500,
        min: 20,
        max: 10000,
        step: 100,
        allowGrid: true,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'bulk_crispr_screen',
      },
      {
        key: 'readsPerGuide',
        labelEn: 'Mean Sequencing Reads per sgRNA (D_sg)',
        labelZh: '每条 sgRNA 平均高通量测序 Reads 深度 (D_sg)',
        hintEn: 'Typically 300–500 reads/sgRNA in pooled amplicon sequencing',
        hintZh: '混合扩增子测序通常配置 300~500 reads/sgRNA',
        type: 'number',
        defaultValue: 400,
        min: 20,
        max: 50000,
        step: 50,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'bulk_crispr_screen',
      },
      {
        key: 'cvGuideOverdisp',
        labelEn: 'Biological / Guide Negative-Binomial CV (ψ_sg)',
        labelZh: '生物学批次 / 单细胞表达负二项变异系数 (ψ_sg)',
        hintEn: '0.25–0.40 for bulk screen flask replicates; 0.60–1.00 for single-cell UMI dispersion',
        hintZh: '混合筛选瓶间变异系数约 0.25~0.40；单细胞 Perturb-seq 单细胞间离散 CV 约 0.60~1.00',
        type: 'number',
        defaultValue: 0.3,
        min: 0.05,
        max: 3.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'withinGeneRho',
        labelEn: 'Within-Replicate Guide Correlation (ρ_sg)',
        labelZh: '同一重复内同基因不同 sgRNA 间误差相关系数 (ρ_sg)',
        hintEn: '0.10–0.20 shared flask/pathway fluctuation across guides of the same gene',
        hintZh: '同一培养体系内靶向同一基因的多条 sgRNA 共享的批次波动相关系数（常取 0.10~0.20）',
        type: 'number',
        defaultValue: 0.15,
        min: 0,
        max: 0.8,
        step: 0.05,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'bulk_crispr_screen',
      },
      {
        key: 'meanUmiPerCell',
        labelEn: 'Target Transcript Mean UMI Count per Cell (μ_umi)',
        labelZh: '单细胞内下游目标转录本平均 UMI 计数 (μ_umi)',
        hintEn: 'Mean UMI/cell for target readout gene (e.g. 1.5 for moderate gene, 0.4 for low-expressed TF)',
        hintZh: '单细胞内待检出下游靶基因的平均 UMI 数（中等表达约 1.0~3.0，低表达转录因子约 0.3~0.8）',
        type: 'number',
        defaultValue: 1.5,
        min: 0.05,
        max: 500,
        step: 0.25,
        allowGrid: true,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc',
      },
      {
        key: 'ntcControlCells',
        labelEn: 'Non-Targeting Control (NTC) Cells Captured (N_ntc)',
        labelZh: '非靶向对照（NTC）sgRNA 捕获总单细胞数 (N_ntc)',
        hintEn: 'Total NTC reference cells pooled across non-targeting guides (typically 500–2,000 cells)',
        hintZh: '文库中多条非靶向对照（NTC）sgRNA 汇总捕获的对照细胞总数（推荐 500~2000 个细胞）',
        type: 'number',
        defaultValue: 1000,
        min: 50,
        max: 100000,
        step: 100,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc',
      },
      {
        key: 'lentiviralMoi',
        labelEn: 'Lentiviral Multiplicity of Infection (MOI)',
        labelZh: '慢病毒感染复数 (MOI)',
        hintEn: '0.20–0.30 low MOI minimizes multi-guide cells: P(K=1 | K≥1) = MOI·e^(-MOI)/(1-e^(-MOI))',
        hintZh: '低 MOI（0.20~0.30）确保嘌呤霉素筛选后绝大多数阳性细胞仅携带单条 sgRNA',
        type: 'number',
        defaultValue: 0.3,
        min: 0.05,
        max: 2.0,
        step: 0.05,
        visibleWhen: (v) => String(v.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc',
      },
      {
        key: 'libraryGenes',
        labelEn: 'Total Targeted Genes in CRISPR Library (G)',
        labelZh: 'CRISPR 筛选文库覆盖的总靶基因数 (G)',
        hintEn: '19,000 for genome-wide human library; 100–500 for focused Perturb-seq sub-library',
        hintZh: '全基因组文库约 19,000 个基因；聚焦通路或 Perturb-seq 子文库常为 100~500 个基因',
        type: 'number',
        defaultValue: 19000,
        min: 10,
        max: 50000,
        step: 500,
      },
      {
        key: 'expectedHitGenes',
        labelEn: 'Expected True Essential / Regulator Hit Genes (G₁)',
        labelZh: '预期真实阳性必需/调控靶基因数量 (G₁)',
        hintEn: 'e.g. 400–800 essential genes in genome-wide screen, or 25–50 hits in focused Perturb-seq',
        hintZh: '全基因组必需基因筛选通常有 400~800 个真阳性基因；聚焦子文库约 20~60 个',
        type: 'number',
        defaultValue: 500,
        min: 1,
        max: 15000,
        step: 25,
      },
      {
        key: 'n1',
        labelEn: 'Screen Replicates per Condition (Bulk) or Cells per sgRNA (Perturb-Seq)',
        labelZh: '每组筛选生物学重复数（混合筛选）或每条 sgRNA 细胞数（Perturb-Seq）',
        hintEn: 'Replicate flasks per arm in bulk CRISPR, or single cells/sgRNA in Perturb-seq',
        hintZh: '混合筛选模式下为每组独立重复培养数（如 3 或 4）；Perturb-seq 模式下为每条 sgRNA 捕获细胞数',
        type: 'number',
        defaultValue: 3,
        min: 2,
        max: 50000,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Guide Dropout / Single-Cell Doublet Exclusion Rate',
        labelZh: 'sgRNA 丢失或单细胞液滴双细胞质控剔除率',
        hintEn: '0 to 0.40 (e.g. 0.10–0.15 for 10x droplet multiplet filtering)',
        hintZh: '10x 单细胞多液滴过滤损耗率或文库制备耗损（如 0.10）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const modality = String(params.screenModality ?? 'bulk_crispr_screen');
      const fdr = Math.min(0.5, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const fc = Math.max(1.01, Number(params.foldChange ?? 2.0));
      const kSg = Math.max(1, Math.round(Number(params.guidesPerGene ?? 4)));
      const eta = Math.min(1, Math.max(0.1, Number(params.guideEfficacy ?? 0.8)));
      const cv = Math.max(0.01, Number(params.cvGuideOverdisp ?? 0.3));
      const gTotal = Math.max(10, Math.round(Number(params.libraryGenes ?? 19000)));
      const gHits = Math.min(gTotal - 1, Math.max(1, Math.round(Number(params.expectedHitGenes ?? 500))));
      const effLnFc = eta * Math.abs(Math.log(fc));

      if (modality === 'perturb_seq_sc') {
        const cellsPerGuide = Math.max(2, Math.round(n1Input));
        const cellsPerGene = kSg * cellsPerGuide;
        const ntcCells = Math.max(20, Math.round(Number(params.ntcControlCells ?? 1000)));
        const muUmi = Math.max(0.02, Number(params.meanUmiPerCell ?? 1.5));
        const moi = Math.min(3.0, Math.max(0.02, Number(params.lentiviralMoi ?? 0.3)));

        const singleCellLogVar = 1 / muUmi + cv * cv;
        const seGene = Math.sqrt(singleCellLogVar * (1 / cellsPerGene + 1 / ntcCells));

        const evalSingleGene = (a: number): number => {
          const zCrit = normalQuantile(1 - Math.min(0.9999, Math.max(1e-15, a)) / 2);
          const zSignal = effLnFc / Math.max(1e-12, seGene);
          return Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal)));
        };

        const solved = solveBhPerFeatureAlpha(fdr, gTotal, gHits, evalSingleGene);
        const singleGuideFracSelected = (moi * Math.exp(-moi)) / (1 - Math.exp(-moi));
        const cleanCellsNeeded = gTotal * cellsPerGene + ntcCells;
        const rawSelectedCellsToProfile = Math.ceil(cleanCellsNeeded / singleGuideFracSelected);

        return {
          power: solved.avgPower,
          n1: cellsPerGuide,
          totalN: rawSelectedCellsToProfile,
          effectSize: Number(fc.toFixed(4)),
          effectLabelEn: 'Target Gene FC',
          effectLabelZh: '靶基因倍数 FC',
          extraMetrics: {
            cellsPerGenePerturbed: cellsPerGene,
            singleGuideCellsTotal: cleanCellsNeeded,
            singleGuideFractionSelected: Number(singleGuideFracSelected.toFixed(4)),
            perGeneAlphaStar: Number(solved.alphaStar.toExponential(3)),
          },
        };
      }

      // Bulk Pooled CRISPR-Cas9 / CRISPRi Screen (MAGeCK)
      const n1 = Math.max(2, Math.round(n1Input));
      const n2 = n1;
      const totalReplicates = n1 + n2;
      const cRep = Math.max(10, Number(params.cellRepresentation ?? 500));
      const dReads = Math.max(10, Number(params.readsPerGuide ?? 400));
      const rhoSg = Math.min(0.9, Math.max(0, Number(params.withinGeneRho ?? 0.15)));

      const varPerGuide = 1 / dReads + 1 / cRep + cv * cv;
      const varPerGene = (varPerGuide / kSg) * (1 + (kSg - 1) * rhoSg);
      const seGene = Math.sqrt(varPerGene * (1 / n1 + 1 / n2));

      const evalSingleGene = (a: number): number => {
        const zCrit = normalQuantile(1 - Math.min(0.9999, Math.max(1e-15, a)) / 2);
        const zSignal = effLnFc / Math.max(1e-12, seGene);
        return Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal)));
      };

      const solved = solveBhPerFeatureAlpha(fdr, gTotal, gHits, evalSingleGene);
      const totalGuidesInLibrary = gTotal * kSg;
      const cellsPerFlaskMillions = Number(((totalGuidesInLibrary * cRep) / 1e6).toFixed(2));
      const seqReadsPerSampleMillions = Number(((totalGuidesInLibrary * dReads) / 1e6).toFixed(2));

      return {
        power: solved.avgPower,
        n1,
        n2,
        totalN: totalReplicates,
        effectSize: Number(fc.toFixed(4)),
        effectLabelEn: 'Screen Fold-Change',
        effectLabelZh: '筛选丰度倍数 FC',
        extraMetrics: {
          totalLibrarySgRnas: totalGuidesInLibrary,
          minCellsPerReplicateMillions: cellsPerFlaskMillions,
          readsPerReplicateMillions: seqReadsPerSampleMillions,
          perGeneAlphaStar: Number(solved.alphaStar.toExponential(3)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPerturb = String(p.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc';
      if (lang === 'zh') {
        return isPerturb
          ? `依据单细胞 Perturb-seq 功能基因组筛选模型（Dixit et al. 2016, Cell），文库含 G = ${p.libraryGenes} 个扰动基因（每基因 k = ${p.guidesPerGene} 条 sgRNA，有效敲低活性 η = ${p.guideEfficacy}）及 ${p.ntcControlCells} 个 NTC 对照细胞，在慢病毒感染复数 MOI = ${p.lentiviralMoi}（筛选后单 sgRNA 细胞占比 ${Number(m.singleGuideFractionSelected) * 100}%）、下游转录本均值 μ = ${p.meanUmiPerCell} UMIs/cell（CV = ${p.cvGuideOverdisp}）及文库级 BH-FDR ≤ ${row.alpha} 下，检出 FC = ${row.effectSize} 需每条 sgRNA 捕获 n₁ = ${row.n1} 个单向导细胞（每基因汇总 ${m.cellsPerGenePerturbed} 个细胞，计入多向导损耗后共需测序 N = ${row.totalN} 个筛选阳性单细胞），平均检出把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `依据混合 CRISPR 功能筛选负二项多向导聚合效能模型（Li et al. 2014 MAGeCK; Hart et al. 2014），针对含 G = ${p.libraryGenes} 个靶基因、每基因 k = ${p.guidesPerGene} 条 sgRNA（总库容量 ${m.totalLibrarySgRnas} 条 sgRNA，切割活性 η = ${p.guideEfficacy}）的筛选文库，维持每条 sgRNA 传代细胞覆盖度 ${p.cellRepresentation}×（单次重复至少维持 ${m.minCellsPerReplicateMillions}×10⁶ 个细胞）与测序深度 ${p.readsPerGuide} reads/sgRNA（单样本测序量 ${m.readsPerReplicateMillions}M reads），在生物学离散 CV = ${p.cvGuideOverdisp} 及全库 BH-FDR ≤ ${row.alpha}（预期阳性基因 G₁ = ${p.expectedHitGenes}）下，配置处理组 n₁ = ${row.n1}、对照组 n₂ = ${row.n2} 个独立生物学筛选重复（总重复数 N = ${row.totalN}）检出 FC = ${row.effectSize} 的把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return isPerturb
        ? `Following the single-cell Perturb-seq Negative Binomial guide-aggregation model (Dixit et al. 2016, Cell) for a library of G = ${p.libraryGenes} genes (k = ${p.guidesPerGene} sgRNAs/gene, guide efficacy η = ${p.guideEfficacy}) plus ${p.ntcControlCells} NTC cells at lentiviral MOI = ${p.lentiviralMoi} (${(Number(m.singleGuideFractionSelected) * 100).toFixed(1)}% single-guide fraction post-selection; target transcript μ = ${p.meanUmiPerCell} UMIs/cell, CV = ${p.cvGuideOverdisp}), detecting FC = ${row.effectSize} at BH-FDR = ${row.alpha} requires n₁ = ${row.n1} single-guide cells per sgRNA (${m.cellsPerGenePerturbed} cells/gene; Total N = ${row.totalN} selected cells including multi-guide overhead), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`
        : `Using the pooled CRISPR Negative Binomial guide-to-gene aggregation framework (Li et al. 2014 MAGeCK; Hart et al. 2014) across G = ${p.libraryGenes} genes with k = ${p.guidesPerGene} sgRNAs/gene (${m.totalLibrarySgRnas} total sgRNAs, guide efficacy η = ${p.guideEfficacy}), bottleneck representation ${p.cellRepresentation}× (${m.minCellsPerReplicateMillions}M cells/replicate), sequencing depth ${p.readsPerGuide} reads/sgRNA (${m.readsPerReplicateMillions}M reads/sample), and dispersion CV = ${p.cvGuideOverdisp}, detecting FC = ${row.effectSize} at library-wide BH-FDR = ${row.alpha} (G₁ = ${p.expectedHitGenes} hits) requires n₁ = ${row.n1} vs. n₂ = ${row.n2} biological screen replicates (Total N = ${row.totalN}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPerturb = String(p.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc';
      if (isPerturb) {
        return `# R Verification: Single-Cell Perturb-Seq Guide-Aggregation Power (Dixit et al. 2016)
cells_per_sg <- ${row.n1}; k_sg <- ${p.guidesPerGene}; n_ntc <- ${p.ntcControlCells}
fc <- ${row.effectSize}; eta <- ${p.guideEfficacy}
mu_umi <- ${p.meanUmiPerCell}; cv_cell <- ${p.cvGuideOverdisp}
alpha_star <- ${m.perGeneAlphaStar}
se_gene <- sqrt((1 / mu_umi + cv_cell^2) * (1 / (k_sg * cells_per_sg) + 1 / n_ntc))
z_crit <- qnorm(1 - alpha_star / 2)
z_sig <- eta * abs(log(fc)) / se_gene
pwr <- 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)
cat(sprintf("Perturb-Seq Power (%d cells/sgRNA, Total=%d selected cells): %.5f\\n", cells_per_sg, ${row.totalN}, pwr))`;
      }
      return `# R Verification: Pooled CRISPR Screen MAGeCK NB Aggregation Power (Li et al. 2014)
n1 <- ${row.n1}; n2 <- ${row.n2}; k_sg <- ${p.guidesPerGene}
fc <- ${row.effectSize}; eta <- ${p.guideEfficacy}
v_sg <- 1 / ${p.readsPerGuide} + 1 / ${p.cellRepresentation} + (${p.cvGuideOverdisp})^2
v_gene <- (v_sg / k_sg) * (1 + (k_sg - 1) * ${p.withinGeneRho})
se_gene <- sqrt(v_gene * (1 / n1 + 1 / n2))
alpha_star <- ${m.perGeneAlphaStar}
z_crit <- qnorm(1 - alpha_star / 2)
z_sig <- eta * abs(log(fc)) / se_gene
pwr <- 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)
cat(sprintf("Pooled CRISPR Screen Power (n1=%d, n2=%d replicates): %.5f\\n", n1, n2, pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isPerturb = String(p.screenModality ?? 'bulk_crispr_screen') === 'perturb_seq_sc';
      return `# Python (SciPy) Verification: CRISPR / Perturb-Seq Guide-Aggregation Power
import numpy as np
from scipy.stats import norm

alpha_star = ${m.perGeneAlphaStar}
eff_ln_fc = ${p.guideEfficacy} * abs(np.log(${row.effectSize}))
${
  isPerturb
    ? `se_gene = np.sqrt((1 / ${p.meanUmiPerCell} + ${p.cvGuideOverdisp}**2) * (1 / (${p.guidesPerGene} * ${row.n1}) + 1 / ${p.ntcControlCells}))`
    : `v_sg = 1 / ${p.readsPerGuide} + 1 / ${p.cellRepresentation} + ${p.cvGuideOverdisp}**2
v_gene = (v_sg / ${p.guidesPerGene}) * (1 + (${p.guidesPerGene} - 1) * ${p.withinGeneRho})
se_gene = np.sqrt(v_gene * (1 / ${row.n1} + 1 / ${row.n2}))`
}
z_crit = norm.ppf(1 - alpha_star / 2)
z_sig = eff_ln_fc / se_gene
pwr = 1 - norm.cdf(z_crit - z_sig) + norm.cdf(-z_crit - z_sig)
print(f"Achieved Gene-Level Detection Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Li W, Xu H, Xiao T, Cong L, Love MI, Zhang F, Irizarry RA, Liu JS, Brown M, Liu XS',
        year: 2014,
        title: 'MAGeCK enables robust identification of essential genes from genome-wide CRISPR/Cas9 knockout screens',
        journal: 'Genome Biology 15:554',
      },
      {
        authors: 'Hart T, Brown KR, Sircoulomb F, Rottapel R, Moffat J',
        year: 2014,
        title: 'Measuring error rates in genomic perturbation screens: gold standards for human functional genomics',
        journal: 'Molecular Systems Biology 10:733',
      },
      {
        authors: 'Dixit A, Parnas O, Li B, Chen J, Fulco CP, Jerby-Arnon L, et al.',
        year: 2016,
        title: 'Perturb-Seq: Dissecting Molecular Circuits with Scalable Single-Cell RNA Profiling of Pooled Genetic Screens',
        journal: 'Cell 167(7):1853-1866',
      },
    ],
  },
];
