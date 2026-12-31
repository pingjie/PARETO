import {
  chiSquareCdf,
  chiSquareQuantile,
  normalCdf,
  normalQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';
import { simulateNormalityTestPower } from '../wasm/wasmBridge';

export const WAVE3_PROCEDURES: ProcedureDefinition[] = [
  {
    id: 'bayesian-crm-and-posterior',
    categoryId: 'bayesian-approaches',
    nameEn: 'Bayesian Posterior Credible Decision & Phase I CRM Dose-Finding (Spiegelhalter 2004 / Cheung 2013)',
    nameZh: '贝叶斯后验决策临床试验 & I 期肿瘤 CRM 剂量探索（Spiegelhalter 2004 / Cheung 2013）',
    summaryEn:
      'Sample size and operating power for Bayesian conjugate Normal posterior probability trials P(θ > Δ | Data, Prior) ≥ γ, plus Phase I Continual Reassessment Method (CRM) MTD selection accuracy (Cheung 2013).',
    summaryZh:
      '涵盖两类核心贝叶斯临床设计：(1) 融入信息先验或怀疑先验的贝叶斯后验优效决策 P(θ > Δ | Data) ≥ γ（Spiegelhalter 2004）；(2) I 期剂量递增持续重新评估法（CRM）正确检出最大耐受剂量（MTD）的概率 PCS（Cheung 2013）。',
    formulaLatex:
      'P(\\theta > \\Delta_c \\mid \\bar{d}, \\pi_0) \\ge \\gamma \\iff \\bar{d} \\ge \\left(1 + \\frac{w_0}{w_n}\\right)\\Delta_c - \\frac{w_0}{w_n}\\mu_0 + z_\\gamma \\sqrt{\\frac{1}{w_n}\\left(1 + \\frac{w_0}{w_n}\\right)}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 6,
    parameters: [
      {
        key: 'bayesianMode',
        labelEn: 'Bayesian Design Paradigm',
        labelZh: '贝叶斯试验模式',
        hintEn: 'Two-Arm Bayesian Posterior Decision Trial or Phase I CRM Dose-Finding',
        hintZh: '两臂贝叶斯后验概率决策试验，或 I 期肿瘤最大耐受剂量（MTD）CRM 探索设计',
        type: 'select',
        defaultValue: 'posterior_two_arm',
        options: [
          { value: 'posterior_two_arm', labelEn: 'Bayesian Two-Arm Posterior Decision P(θ > Δ | Data) ≥ γ', labelZh: '两臂贝叶斯后验概率决策 P(θ > Δ | Data) ≥ γ' },
          { value: 'phase1_crm', labelEn: 'Phase I Continual Reassessment Method (CRM Dose-Finding)', labelZh: 'I 期临床 CRM 剂量探索 (MTD 正确选择概率 PCS)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Operating Power / Target PCS (1 - β)',
        labelZh: '目标操作把握度 / 目标 MTD 选准率 PCS',
        hintEn: '0.80 or 0.90 for Two-Arm; 0.60 - 0.75 typical PCS for Phase I CRM',
        hintZh: '两臂试验常取 0.80/0.90；I 期 CRM 常用目标选准率 0.60~0.75',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (n1 per arm, or Total Phase I Cohort N)',
        labelZh: '样本量（两臂试验为单组 n1；CRM 为 I 期总入组人数 N）',
        hintEn: 'Subjects count',
        hintZh: '受试者例数',
        type: 'number',
        defaultValue: 48,
        min: 6,
        step: 3,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'posteriorThreshold',
        labelEn: 'Posterior Decision Probability Threshold (γ, e.g. 0.975)',
        labelZh: '后验成功概率决策阈值 γ（如 0.975 对应单侧 2.5% 后验风险）',
        hintEn: 'Trial declares success if P(θ > 0 | Data) ≥ γ',
        hintZh: '当后验概率 P(θ > 0 | Data) ≥ γ 时判定试验成功',
        type: 'number',
        defaultValue: 0.975,
        min: 0.8,
        max: 0.999,
        step: 0.005,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'posterior_two_arm',
      },
      {
        key: 'trueDiff',
        labelEn: 'True Treatment Effect (θ_true)',
        labelZh: '真实疗效差值 (θ_true)',
        hintEn: 'Assumed true difference for operating characteristic evaluation',
        hintZh: '用于评估频率派操作特征的真实疗效差',
        type: 'number',
        defaultValue: 5,
        step: 0.5,
        allowGrid: true,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'posterior_two_arm',
      },
      {
        key: 'sdOutcome',
        labelEn: 'Outcome Standard Deviation (σ)',
        labelZh: '结局标准差 (σ)',
        hintEn: 'Patient-level SD',
        hintZh: '个体结局标准差',
        type: 'number',
        defaultValue: 10,
        min: 0.01,
        step: 0.5,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'posterior_two_arm',
      },
      {
        key: 'priorMean',
        labelEn: 'Prior Mean (μ0; 0 = Skeptical Prior, >0 = Historical Borrowing)',
        labelZh: '先验均值 μ0（填 0 为怀疑先验；>0 为历史数据借用）',
        hintEn: 'Prior mean on treatment effect',
        hintZh: '先验分布均值',
        type: 'number',
        defaultValue: 0,
        step: 0.5,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'posterior_two_arm',
      },
      {
        key: 'priorEffectiveN',
        labelEn: 'Prior Effective Sample Size per Arm (n0; 0 = Non-Informative Flat Prior)',
        labelZh: '先验等效每组样本量 n0（填 0 为无信息平先验）',
        hintEn: 'Prior weight expressed as equivalent per-arm patients',
        hintZh: '先验权重折合的每组历史受试者例数（0 表示无信息先验）',
        type: 'number',
        defaultValue: 10,
        min: 0,
        max: 500,
        step: 5,
        allowGrid: true,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'posterior_two_arm',
      },
      {
        key: 'targetDlt',
        labelEn: 'Target Dose-Limiting Toxicity Rate (p*, e.g. 0.25 or 0.30)',
        labelZh: '目标剂量限制性毒性率 DLT (p*，常取 0.25 或 0.30)',
        hintEn: 'Target MTD toxicity probability',
        hintZh: 'MTD 目标毒性发生率',
        type: 'number',
        defaultValue: 0.25,
        min: 0.05,
        max: 0.5,
        step: 0.05,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'phase1_crm',
      },
      {
        key: 'doseLevelsD',
        labelEn: 'Number of Candidate Dose Levels (D)',
        labelZh: '候选递增剂量组个数 (D)',
        hintEn: 'Typically 4 to 7 dose levels',
        hintZh: 'I 期临床通常设 4 ~ 7 个剂量梯度',
        type: 'number',
        defaultValue: 5,
        min: 3,
        max: 10,
        step: 1,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'phase1_crm',
      },
      {
        key: 'crmOddsRatio',
        labelEn: 'Adjacent-Dose Toxicity Odds Ratio Separation (OR_adj, e.g. 1.8 - 2.5)',
        labelZh: '相邻剂量间毒性比值比间隔 (OR_adj，反映剂量-毒性曲线陡峭度)',
        hintEn: 'Cheung (2013): 1.8 = close doses (harder), 2.2 = moderate, 2.8 = steep',
        hintZh: 'Cheung (2013) 基准：1.8 较密，2.0~2.2 适中，2.5 以上陡峭',
        type: 'number',
        defaultValue: 2.0,
        min: 1.2,
        max: 5.0,
        step: 0.1,
        allowGrid: true,
        visibleWhen: (v) => String(v.bayesianMode ?? 'posterior_two_arm') === 'phase1_crm',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Non-Evaluable / Dropout Rate',
        labelZh: '预期不可评价/脱落率',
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
      if (String(params.bayesianMode ?? 'posterior_two_arm') === 'phase1_crm') {
        // Cheung (2013, Biometrics 69:931-940) closed-form CRM benchmark PCS approximation
        const pStar = Math.min(0.5, Math.max(0.05, Number(params.targetDlt ?? 0.25)));
        const D = Math.max(3, Math.round(Number(params.doseLevelsD ?? 5)));
        const orAdj = Math.max(1.15, Number(params.crmOddsRatio ?? 2.0));

        const pPrev = (pStar / (1 - pStar) / orAdj) / (1 + pStar / (1 - pStar) / orAdj);
        const pNext = ((pStar / (1 - pStar)) * orAdj) / (1 + (pStar / (1 - pStar)) * orAdj);
        const deltaLow = 0.5 * (pStar - pPrev);
        const deltaHigh = 0.5 * (pNext - pStar);
        // Optimal nonparametric benchmark allocation concentrates ~75% effective information near MTD across D levels
        const effInfoN = n1 * Math.pow(5 / D, 0.35) * 0.78;
        const seMtd = Math.sqrt((pStar * (1 - pStar)) / Math.max(2, effInfoN));
        const pcs = Math.max(
          0,
          normalCdf(deltaHigh / seMtd) + normalCdf(deltaLow / seMtd) - 1
        );

        return {
          power: Math.min(0.999, pcs),
          n1,
          totalN: n1,
          effectSize: orAdj,
          effectLabelEn: 'Adjacent Dose OR',
          effectLabelZh: '相邻剂量毒性 OR',
          extraMetrics: {
            targetDlt: pStar,
            doseLevels: D,
            adjacentDltWindow: `[${pPrev.toFixed(2)}, ${pNext.toFixed(2)}]`,
          },
        };
      }

      const n2 = n1;
      const gamma = Math.min(0.9999, Math.max(0.5, Number(params.posteriorThreshold ?? 0.975)));
      const trueDiff = Number(params.trueDiff ?? 5);
      const sd = Math.max(1e-6, Number(params.sdOutcome ?? 10));
      const mu0 = Number(params.priorMean ?? 0);
      const n0 = Math.max(0, Number(params.priorEffectiveN ?? 10));

      const varData = (2 * sd * sd) / n1;
      const wn = 1 / varData;
      const w0 = n0 > 0 ? n0 / (2 * sd * sd) : 0;
      const zGamma = normalQuantile(gamma);

      // Posterior mean = (w0*mu0 + wn*d_bar)/(w0 + wn), Posterior SD = 1/sqrt(w0 + wn)
      // Success condition: w0*mu0 + wn*d_bar >= zGamma * sqrt(w0 + wn)
      const critDBar = (zGamma * Math.sqrt(w0 + wn) - w0 * mu0) / wn;
      const power = 1 - normalCdf((critDBar - trueDiff) / Math.sqrt(varData));
      const frequentistType1AtNull = 1 - normalCdf(critDBar / Math.sqrt(varData));

      return {
        power: Math.min(1, Math.max(0, power)),
        n1,
        n2,
        totalN: n1 + n2,
        effectSize: trueDiff,
        effectLabelEn: 'True Effect θ',
        effectLabelZh: '真实疗效 θ',
        extraMetrics: {
          posteriorCutoffDiff: Number(critDBar.toFixed(3)),
          frequentistType1Alpha: Number(frequentistType1AtNull.toFixed(4)),
          priorBorrowN0: n0,
        },
      };
    },
    generateReport: (row, lang) =>
      row.params.bayesianMode === 'phase1_crm'
        ? lang === 'zh'
          ? `【I 期肿瘤临床 CRM 剂量探索样本量说明】依据 Cheung (2013) 持续重新评估法（CRM）样本量理论，设候选递增剂量组数 D = ${row.params.doseLevelsD}、目标剂量限制性毒性率 p* = ${row.params.targetDlt}、相邻剂量毒性比值比 OR = ${row.effectSize}（相邻剂量真实 DLT 窗口 ${row.extraMetrics?.adjacentDltWindow}）。入组总有效队列 N = ${row.totalN} 例受试者时，正确识别最大耐受剂量（MTD）的概率（PCS）预计达 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `In a Phase I Continual Reassessment Method (CRM) dose-finding trial across D = ${row.params.doseLevelsD} dose levels targeting DLT rate p* = ${row.params.targetDlt} with adjacent-dose odds ratio = ${row.effectSize} (Cheung, 2013), a total sample size of N = ${row.totalN} yields an estimated ${(row.achievedPower * 100).toFixed(2)}% Probability of Correct MTD Selection (PCS).`
        : lang === 'zh'
          ? `【贝叶斯后验决策临床试验样本量说明】依据 Spiegelhalter, Abrams & Myles (2004) 共轭正态模型，设定先验均值 μ0 = ${row.params.priorMean}（折合先验等效每组例数 n0 = ${row.params.priorEffectiveN}），试验成功标准定义为后验优效概率 P(θ > 0 | Data) ≥ ${row.params.posteriorThreshold}（对应观测差值需 ≥ ${row.extraMetrics?.posteriorCutoffDiff}，原假设下频率派一类错误率为 ${row.extraMetrics?.frequentistType1Alpha}）。当真实效应 θ = ${row.effectSize}、个体标准差 σ = ${row.params.sdOutcome} 时，每组 n = ${row.n1} 例（总有效 N = ${row.totalN} 例）的操作把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `In a Bayesian conjugate normal two-arm trial declaring success when posterior P(θ > 0 | Data) ≥ ${row.params.posteriorThreshold} with prior μ0 = ${row.params.priorMean} (effective prior n0 = ${row.params.priorEffectiveN}/arm), n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% operating power at θ = ${row.effectSize} (frequentist Type I error = ${row.extraMetrics?.frequentistType1Alpha}).`,
    generateRCode: (row) =>
      row.params.bayesianMode === 'phase1_crm'
        ? `# Cheung (2013) Phase I CRM Dose-Finding Sample Size Benchmark (Compare with CRAN dfcrm::getn)
N <- ${row.totalN}; p_star <- ${row.params.targetDlt}; D <- ${row.params.doseLevelsD}; OR <- ${row.effectSize}
p_prev <- (p_star/(1-p_star)/OR) / (1 + p_star/(1-p_star)/OR)
p_next <- (p_star/(1-p_star)*OR) / (1 + p_star/(1-p_star)*OR)
eff_N <- N * (5 / D)^0.35 * 0.78
se <- sqrt(p_star * (1 - p_star) / eff_N)
pcs <- pnorm(0.5*(p_next - p_star)/se) + pnorm(0.5*(p_star - p_prev)/se) - 1
cat(sprintf("Phase I CRM Total N=%d, Estimated PCS=%.4f\\n", N, pcs))`
        : `# Spiegelhalter et al. (2004) Conjugate Normal Bayesian Posterior Trial Verification
n <- ${row.n1}; sd <- ${row.params.sdOutcome}; th <- ${row.effectSize}; mu0 <- ${row.params.priorMean}; n0 <- ${row.params.priorEffectiveN}
gamma <- ${row.params.posteriorThreshold}; wn <- n / (2 * sd^2); w0 <- n0 / (2 * sd^2)
crit_d <- (qnorm(gamma) * sqrt(w0 + wn) - w0 * mu0) / wn
power <- 1 - pnorm((crit_d - th) / sqrt(2 * sd^2 / n))
cat(sprintf("n/arm=%d, Total N=%d, Operating Power=%.5f\\n", n, 2*n, power))`,
    generatePythonCode: (row) =>
      row.params.bayesianMode === 'phase1_crm'
        ? `import math\nfrom scipy import stats
N, p_star, D, OR = ${row.totalN}, ${row.params.targetDlt}, ${row.params.doseLevelsD}, ${row.effectSize}
p_prev = (p_star/(1-p_star)/OR) / (1 + p_star/(1-p_star)/OR)
p_next = (p_star/(1-p_star)*OR) / (1 + p_star/(1-p_star)*OR)
se = math.sqrt(p_star * (1 - p_star) / (N * ((5/D)**0.35) * 0.78))
pcs = stats.norm.cdf(0.5*(p_next - p_star)/se) + stats.norm.cdf(0.5*(p_star - p_prev)/se) - 1
print(f"Phase I CRM Total N={N}, Estimated PCS={pcs:.4f}")`
        : `import math\nfrom scipy import stats
n, sd, th, mu0, n0, gamma = ${row.n1}, ${row.params.sdOutcome}, ${row.effectSize}, ${row.params.priorMean}, ${row.params.priorEffectiveN}, ${row.params.posteriorThreshold}
wn, w0 = n / (2 * sd**2), n0 / (2 * sd**2)
crit_d = (stats.norm.ppf(gamma) * math.sqrt(w0 + wn) - w0 * mu0) / wn
power = 1.0 - stats.norm.cdf((crit_d - th) / math.sqrt(2 * sd**2 / n))
print(f"n/arm={n}, Total N={2*n}, Operating Power={power:.5f}")`,
    references: [
      {
        authors: 'Spiegelhalter, D. J., Abrams, K. R., & Myles, J. P.',
        year: 2004,
        title: 'Bayesian Approaches to Clinical Trials and Health-Care Evaluation',
        journal: 'John Wiley & Sons',
      },
      {
        authors: 'Cheung, Y. K.',
        year: 2013,
        title: 'Sample size formulae for the Bayesian continual reassessment method',
        journal: 'Biometrics, 69(4), 931-940',
      },
    ],
  },

  {
    id: 'bridging-study-iche5',
    categoryId: 'bridging-normality-qc',
    nameEn: 'ICH E5 / E17 Regional Bridging & MRCT Subpopulation Consistency (Quan et al. 2010 / PMDA Method 1)',
    nameZh: 'ICH E5 / E17 国际多中心区域桥接与亚组一致性概率（PMDA Method 1 — Quan et al. 2010）',
    summaryEn:
      'Required regional subpopulation sample size N_region in Multi-Regional Clinical Trials (MRCT) or external bridging studies to assure P(θ̂_region / θ̂_global ≥ π) ≥ 1 - β (PMDA / NMPA / ICH E17 Method 1).',
    summaryZh:
      '跨国药企中国/日本同步注册（MRCT 亚组桥接）标准模块（Quan et al. 2010; PMDA Method 1）：计算区域亚组需入组人数 N_region，以确保区域疗效至少保留全球总人群疗效 π 比例（常规 π = 50%）的一致性把握度达到 80% 以上。',
    formulaLatex:
      'P(\\hat{\\theta}_{\\text{reg}} \\ge \\pi \\hat{\\theta}_{\\text{global}}) = \\Phi\\!\\left(\\frac{(1 - \\pi) z_{\\text{global}}}{\\sqrt{(1 - f)/f + (1 - \\pi)^2}}\\right), \\quad f = \\frac{N_{\\text{reg}}}{N_{\\text{global}}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 10, // n1 = regional total N_region
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Regional Consistency Assurance (e.g. 0.80 per PMDA)',
        labelZh: '目标区域一致性概率 1 - β（PMDA / NMPA 常规要求 ≥ 0.80）',
        hintEn: 'PMDA standard target consistency probability is 0.80',
        hintZh: '监管审评常规要求区域疗效一致性概率 ≥ 80%',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'globalTotalN',
        labelEn: 'Global Pivotal MRCT Total Sample Size (N_global)',
        labelZh: '全球总试验计划样本量 (N_global)',
        hintEn: 'Total subjects across all regions in the global trial',
        hintZh: '国际多中心全球总样本量',
        type: 'number',
        defaultValue: 600,
        min: 40,
        max: 100000,
        step: 50,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Regional Subpopulation Total Sample Size (N_region)',
        labelZh: '目标区域（如中国/日本）亚组总样本量 (N_region)',
        hintEn: 'Regional sample size inside MRCT',
        hintZh: '该国家/地区纳入的受试者总人数',
        type: 'number',
        defaultValue: 135,
        min: 10,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'globalPower',
        labelEn: 'Global Trial Designed Power (1 - β_global)',
        labelZh: '全球总试验设计把握度 (1 - β_global)',
        hintEn: 'Typically 0.90 (or 0.85) at two-sided α = 0.05',
        hintZh: '全球主试验把握度（常为 0.90）',
        type: 'number',
        defaultValue: 0.9,
        min: 0.7,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'alpha',
        labelEn: 'Global Trial Two-Sided Alpha (α)',
        labelZh: '全球试验双侧检验水准 (α)',
        hintEn: '0.05 two-sided',
        hintZh: '通常为双侧 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.005,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'retentionFractionPi',
        labelEn: 'Minimum Retained Effect Fraction (π, PMDA Standard = 0.50)',
        labelZh: '区域最低疗效保留比例阈值 π（PMDA / ICH E17 标准 = 0.50）',
        hintEn: 'π = 0.50 means regional point estimate preserves ≥ 50% of global effect',
        hintZh: 'π = 0.50 表示要求区域点估计值至少保留全球总体疗效的 50%',
        type: 'number',
        defaultValue: 0.5,
        min: 0.1,
        max: 0.9,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Regional Dropout Rate',
        labelZh: '区域预期脱落率',
        hintEn: '0 to 0.80',
        hintZh: '区域预期脱落率',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (nRegion, params) => {
      const nGlobal = Math.max(20, Number(params.globalTotalN ?? 600));
      const cappedReg = Math.min(nGlobal - 1, Math.max(4, nRegion));
      const f = cappedReg / nGlobal;
      const gPower = Math.min(0.9999, Math.max(0.5, Number(params.globalPower ?? 0.9)));
      const alpha = Number(params.alpha ?? 0.05);
      const pi = Math.min(0.95, Math.max(0.05, Number(params.retentionFractionPi ?? 0.5)));

      const zGlobal = normalQuantile(1 - alpha / 2) + normalQuantile(gPower);
      const zConsistency =
        ((1 - pi) * zGlobal) / Math.sqrt((1 - f) / f + (1 - pi) * (1 - pi));
      const consistencyProb = normalCdf(zConsistency);

      return {
        power: Math.min(1, Math.max(0, consistencyProb)),
        n1: cappedReg,
        totalN: cappedReg,
        effectSize: pi,
        effectLabelEn: 'Retention Fraction π',
        effectLabelZh: '疗效保留比例 π',
        extraMetrics: {
          regionalProportionF: `${(f * 100).toFixed(1)}%`,
          globalN: nGlobal,
          globalDriftZ: Number(zGlobal.toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【ICH E5 / E17 国际多中心区域一致性（桥接）样本量说明】依据 Quan et al. (2010) 及 PMDA Method 1 一致性评价准则，全球总试验设计样本量 N_global = ${row.params.globalTotalN} 例（双侧 α = ${row.alpha}，全球设计把握度 ${(Number(row.params.globalPower) * 100).toFixed(0)}%）。为使目标区域点估计疗效至少保留全球总疗效 ${(row.effectSize * 100).toFixed(0)}%（π = ${row.effectSize}）的一致性概率达到 ${(row.achievedPower * 100).toFixed(2)}%，该区域亚组需纳入有效样本 N_region = ${row.totalN} 例（占全球总样本量的 ${row.extraMetrics?.regionalProportionF}）。`
        : `In an ICH E17 / E5 Multi-Regional Clinical Trial with N_global = ${row.params.globalTotalN} (two-sided α = ${row.alpha}, global power ${(Number(row.params.globalPower) * 100).toFixed(0)}%), enrolling N_region = ${row.totalN} regional subjects (${row.extraMetrics?.regionalProportionF} of global N) provides ${(row.achievedPower * 100).toFixed(2)}% consistency probability of preserving at least ${(row.effectSize * 100).toFixed(0)}% (π = ${row.effectSize}) of the overall treatment effect (Quan et al., 2010).`,
    generateRCode: (row) => `# ICH E5 / E17 MRCT Regional Consistency Verification (Quan et al. 2010, Stat Med 29:458-471)
N_global <- ${row.params.globalTotalN}; N_reg <- ${row.totalN}; f <- N_reg / N_global
pi_ret <- ${row.effectSize}; alpha <- ${row.alpha}; g_pwr <- ${row.params.globalPower}
z_global <- qnorm(1 - alpha/2) + qnorm(g_pwr)
p_consist <- pnorm((1 - pi_ret) * z_global / sqrt((1 - f)/f + (1 - pi_ret)^2))
cat(sprintf("N_region=%d (%.1f%% of %d), Consistency Prob=%.5f\\n", N_reg, 100*f, N_global, p_consist))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N_global, N_reg = ${row.params.globalTotalN}, ${row.totalN}; f = N_reg / N_global
pi_ret, alpha, g_pwr = ${row.effectSize}, ${row.alpha}, ${row.params.globalPower}
z_global = stats.norm.ppf(1 - alpha/2) + stats.norm.ppf(g_pwr)
p_consist = stats.norm.cdf((1 - pi_ret) * z_global / math.sqrt((1 - f)/f + (1 - pi_ret)**2))
print(f"N_region={N_reg} ({100*f:.1f}% of {N_global}), Consistency Prob={p_consist:.5f}")`,
    references: [
      {
        authors: 'Quan, H., Zhao, P.-L., Zhang, J., Roessner, M., & Aizawa, K.',
        year: 2010,
        title: 'Sample size considerations for Japanese patients in a multi-regional trial based on MHLW guidance',
        journal: 'Statistics in Medicine, 29(4), 458-471',
      },
    ],
  },

  {
    id: 'normality-tests-simulation',
    categoryId: 'bridging-normality-qc',
    nameEn: 'Normality Tests Power via Rust/WASM Monte Carlo (Omnibus Skewness-Kurtosis / Jarque-Bera)',
    nameZh: '正态性偏离检验把握度（Rust-WASM 蒙特卡洛加速 — 偏度峰度联合正态性检验）',
    summaryEn:
      'WebAssembly-accelerated deterministic Monte Carlo power and sample size for detecting departures from normality against Log-Normal, Exponential, Uniform, or Heavy-Tailed Student-t distributions.',
    summaryZh:
      '基于 Rust → WebAssembly 高速确定性蒙特卡洛模拟，计算样本偏离正态分布（真实分布为对数正态、指数分布、均匀分布或重尾 t 分布）时正态性检验的检出把握度与所需样本量。',
    formulaLatex:
      '\\text{JB} = \\frac{n}{6}\\left(S^2 + \\frac{(K - 3)^2}{4}\\right) \\xrightarrow{H_0} \\chi^2_2',
    supportedTargets: ['sample_size', 'power'],
    minN1: 8,
    parameters: [
      {
        key: 'altDistribution',
        labelEn: 'True Alternative Non-Normal Distribution',
        labelZh: '真实非正态备择分布类型',
        hintEn: 'Select underlying non-normal shape',
        hintZh: '选择数据实际服从的偏态或重尾/轻尾分布',
        type: 'select',
        defaultValue: 'lognormal',
        options: [
          { value: 'lognormal', labelEn: 'Log-Normal (Right-Skewed, shape σ_log)', labelZh: '对数正态分布 (右偏态，形态参数 σ_log)' },
          { value: 'exponential', labelEn: 'Exponential (Skewness = 2, Strong Right Skew)', labelZh: '指数分布 (强右偏态，偏度=2)' },
          { value: 'student_t', labelEn: 'Heavy-Tailed Student t (Symmetric Leptokurtic, df)', labelZh: '重尾 Student t 分布 (对称尖峰厚尾，自由度 df)' },
          { value: 'uniform', labelEn: 'Uniform (Light-Tailed Platykurtic)', labelZh: '均匀分布 (对称平顶薄尾)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Target power',
        hintZh: '目标检出非正态的把握度',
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
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.05 or 0.10',
        hintZh: '正态性检验常取 0.05 或 0.10',
        type: 'number',
        defaultValue: 0.05,
        min: 0.01,
        max: 0.25,
        step: 0.01,
      },
      {
        key: 'n1',
        labelEn: 'Sample Size (N)',
        labelZh: '样本量 (N)',
        hintEn: 'Sample size N',
        hintZh: '样本量 N',
        type: 'number',
        defaultValue: 45,
        min: 8,
        max: 5000,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'distParam',
        labelEn: 'Distribution Shape Parameter (σ_log for LogNormal, or df for Student-t)',
        labelZh: '分布形态参数（对数正态填 σ_log 如 0.5；重尾 t 分布填自由度 df 如 3）',
        hintEn: '0.5 moderate lognormal skew; df=3 heavy-tailed t',
        hintZh: '对数正态 σ_log 越大偏度越强；t 分布 df 越小厚尾越显著',
        type: 'number',
        defaultValue: 0.5,
        min: 0.15,
        max: 15,
        step: 0.1,
        visibleWhen: (v) =>
          String(v.altDistribution ?? 'lognormal') === 'lognormal' ||
          String(v.altDistribution ?? 'lognormal') === 'student_t',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Missing Rate',
        labelZh: '预期缺失率',
        hintEn: '0 to 0.80',
        hintZh: '预期缺失率',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const dist = String(params.altDistribution ?? 'lognormal') as
        | 'lognormal'
        | 'exponential'
        | 'uniform'
        | 'student_t';
      const param = Number(params.distParam ?? (dist === 'student_t' ? 3 : 0.5));
      const alpha = Number(params.alpha ?? 0.05);
      const power = simulateNormalityTestPower({
        n: Math.min(4000, n),
        distribution: dist,
        distParam: param,
        alpha,
        sims: 1000,
      });

      return {
        power,
        n1: n,
        totalN: n,
        effectSize: param,
        effectLabelEn: dist === 'student_t' ? 'Student-t df' : `Shape (${dist})`,
        effectLabelZh: `非正态分布 (${dist})`,
        extraMetrics: { mcReplications: 1000, distribution: dist },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【正态性检验蒙特卡洛模拟样本量说明】通过 1,000 次确定性蒙特卡洛模拟（偏度-峰度联合正态性检验，α = ${row.alpha}），针对真实服从 ${row.params.altDistribution}（参数 ${row.effectSize}）的数据，样本量 N = ${row.totalN} 例可获得 ${(row.achievedPower * 100).toFixed(1)}% 的非正态检出把握度。`
        : `Via 1,000-run Monte Carlo simulation of the omnibus skewness-kurtosis normality test at α = ${row.alpha} against a ${row.params.altDistribution} alternative (parameter = ${row.effectSize}), N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(1)}% power.`,
    generateRCode: (row) => `# Monte Carlo Normality Test Power Verification in Base R
set.seed(20261230); n <- ${row.totalN}; alpha <- ${row.alpha}; B <- 2000
crit <- qchisq(1 - alpha, 2) * (1 - 2.2 / max(8, n))
gen_x <- function() ${
      row.params.altDistribution === 'exponential'
        ? 'rexp(n, 1)'
        : row.params.altDistribution === 'uniform'
          ? 'runif(n)'
          : row.params.altDistribution === 'student_t'
            ? `rt(n, df = ${Math.max(2, Math.round(Number(row.params.distParam ?? 3)))})`
            : `rlnorm(n, 0, ${row.params.distParam ?? 0.5})`
    }
jb_stat <- function(x) { d <- x - mean(x); m2 <- mean(d^2); s <- mean(d^3)/m2^1.5; k <- mean(d^4)/m2^2 - 3; (n/6)*(s^2 + k^2/4) }
power <- mean(replicate(B, jb_stat(gen_x()) >= crit))
cat(sprintf("N=%d, Simulated Normality Test Power=%.4f\\n", n, power))`,
    generatePythonCode: (row) => `import numpy as np\nfrom scipy import stats
rng = np.random.default_rng(20261230); n, alpha, B = ${row.totalN}, ${row.alpha}, 2000
${
  row.params.altDistribution === 'exponential'
    ? 'X = rng.exponential(1.0, size=(B, n))'
    : row.params.altDistribution === 'uniform'
      ? 'X = rng.uniform(0, 1, size=(B, n))'
      : row.params.altDistribution === 'student_t'
        ? `X = rng.standard_t(${Math.max(2, Math.round(Number(row.params.distParam ?? 3)))}, size=(B, n))`
        : `X = rng.lognormal(0.0, ${row.params.distParam ?? 0.5}, size=(B, n))`
}
pvals = [stats.jarque_bera(row).pvalue for row in X]
print(f"N={n}, Simulated JB Power={np.mean(np.array(pvals) < alpha):.4f}")`,
    references: [
      {
        authors: 'Thadewald, T., & Büning, H.',
        year: 2007,
        title: 'Jarque–Bera test and its competitors for testing normality – a power comparison',
        journal: 'Journal of Applied Statistics, 34(1), 87-105',
      },
    ],
  },

  {
    id: 'quality-control-cpk',
    categoryId: 'bridging-normality-qc',
    nameEn: 'Quality Control Process Capability Index Tests (Cp & Cpk — Bissell 1990 / Chou-Owen 1990)',
    nameZh: '质量控制制程能力指数 Cp / Cpk 达标检验（医药 CMC 工艺验证 & 六西格玛 — Bissell 1990）',
    summaryEn:
      'Sample size and power for pharmaceutical CMC process validation and Six Sigma quality control testing H0: Cpk ≤ C0 (e.g. 1.33) vs H1: Cpk = C1 (e.g. 1.67) using Bissell (1990) & exact χ² Cp distribution.',
    summaryZh:
      '制药工艺验证（CMC 持续工艺确认）与工业六西格玛质控核心模块（Bissell 1990; Chou, Owen & Borrego 1990）：验证制程能力指数 Cpk（或 Cp）是否显著超过最低合格阈值 C0（如 1.33）。',
    formulaLatex:
      '\\operatorname{Var}(\\hat{C}_{pk}) \\approx \\frac{1}{9n} + \\frac{C_{pk}^2}{2(n - 1)}, \\quad \\hat{C}_p \\sim C_p \\sqrt{\\frac{n - 1}{\\chi^2_{n-1}}}',
    supportedTargets: ['sample_size', 'power'],
    minN1: 8,
    parameters: [
      {
        key: 'indexType',
        labelEn: 'Capability Index',
        labelZh: '过程能力指标类型',
        hintEn: 'Cpk (accounts for off-center mean shift) or Cp (centered exact Chi-Square)',
        hintZh: 'Cpk（含均值偏移通用指标）或 Cp（中心对准精确 χ² 检验）',
        type: 'select',
        defaultValue: 'cpk',
        options: [
          { value: 'cpk', labelEn: 'Cpk Index (Bissell 1990 Asymptotic Normal)', labelZh: 'Cpk 制程能力指数 (含中心偏移 — Bissell 1990)' },
          { value: 'cp', labelEn: 'Cp Index (Exact Chi-Square Distribution)', labelZh: 'Cp 潜在过程能力指数 (精确 χ² 分布)' },
        ],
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
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Alpha (α)',
        labelZh: '单侧检验水准 (α)',
        hintEn: '0.05 (95% lower confidence bound > C0)',
        hintZh: '常取单侧 0.05（即 95% 单侧置信下限 > C0）',
        type: 'number',
        defaultValue: 0.05,
        min: 0.005,
        max: 0.2,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Inspection Batch / Sample Size (N)',
        labelZh: '抽检样品/批次例数 (N)',
        hintEn: 'Number of inspected units',
        hintZh: '抽检样品数量 N',
        type: 'number',
        defaultValue: 75,
        min: 8,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'c0Benchmark',
        labelEn: 'Minimum Acceptable Capability (C0, e.g. 1.33)',
        labelZh: '最低合格阈值 C0（四西格玛常用 1.33）',
        hintEn: '1.00 = 3σ, 1.33 = 4σ, 1.67 = 5σ, 2.00 = 6σ',
        hintZh: '工业与制药标准：1.00 (3σ), 1.33 (4σ), 1.67 (5σ)',
        type: 'number',
        defaultValue: 1.33,
        min: 0.5,
        max: 3.5,
        step: 0.05,
      },
      {
        key: 'c1True',
        labelEn: 'Expected True Capability (C1 > C0, e.g. 1.67)',
        labelZh: '预期真实制程能力 C1（如 1.67）',
        hintEn: 'Supports grid like "1.60, 1.67, 1.80"',
        hintZh: '支持多值输入 "1.60, 1.67, 1.80"',
        type: 'number',
        defaultValue: 1.67,
        min: 0.6,
        max: 5.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Scrap / Testing Loss Rate',
        labelZh: '检测损耗率',
        hintEn: '0 to 0.50',
        hintZh: '检测损耗率',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const c0 = Math.max(0.2, Number(params.c0Benchmark ?? 1.33));
      const c1 = Math.max(c0 + 0.01, Number(params.c1True ?? 1.67));
      const alpha = Number(params.alpha ?? 0.05);

      if (String(params.indexType ?? 'cpk') === 'cp') {
        // Under H: S^2 ~ sigma^2 * chi^2_{n-1}/(n-1), C_hat_p = Cp * sqrt((n-1)/chi^2)
        // Reject H0: Cp <= c0 when C_hat_p >= c0 * sqrt((n-1)/chi^2_{alpha, n-1})
        // Under H1 (Cp = c1): P(chi^2_{n-1} <= (c1/c0)^2 * chi^2_{alpha, n-1})
        const df = n - 1;
        const chiLow = chiSquareQuantile(alpha, df);
        const power = chiSquareCdf(((c1 * c1) / (c0 * c0)) * chiLow, df);
        return {
          power: Math.min(1, Math.max(0, power)),
          n1: n,
          totalN: n,
          effectSize: c1,
          effectLabelEn: 'True Cp (C1)',
          effectLabelZh: '真实能力 Cp',
          extraMetrics: { nullBenchmarkC0: c0, df },
        };
      }

      const sd0 = Math.sqrt(1 / (9 * n) + (c0 * c0) / (2 * (n - 1)));
      const sd1 = Math.sqrt(1 / (9 * n) + (c1 * c1) / (2 * (n - 1)));
      const zCrit = normalQuantile(1 - alpha);
      const power = normalCdf((c1 - c0 - zCrit * sd0) / sd1);
      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: c1,
        effectLabelEn: 'True Cpk (C1)',
        effectLabelZh: '真实能力 Cpk',
        extraMetrics: { nullBenchmarkC0: c0 },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【质量控制制程能力指数 ${String(row.params.indexType).toUpperCase()} 检验样本量说明】依据 Bissell (1990) 方法，为在单侧 α = ${row.alpha} 下证明制程能力指数真实值 C1 = ${row.effectSize} 显著高于合格下限 C0 = ${row.params.c0Benchmark}，需抽检有效样品 N = ${row.totalN} 件，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `To demonstrate that process capability ${String(row.params.indexType).toUpperCase()} = ${row.effectSize} exceeds the minimum benchmark C0 = ${row.params.c0Benchmark} at one-sided α = ${row.alpha} (Bissell, 1990), N = ${row.totalN} units achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Bissell (1990) Process Capability Cpk / Cp Power Verification
n <- ${row.totalN}; c0 <- ${row.params.c0Benchmark}; c1 <- ${row.effectSize}; alpha <- ${row.alpha}
${
  row.params.indexType === 'cp'
    ? `power <- pchisq((c1 / c0)^2 * qchisq(alpha, n - 1), df = n - 1)`
    : `sd0 <- sqrt(1/(9*n) + c0^2/(2*(n-1))); sd1 <- sqrt(1/(9*n) + c1^2/(2*(n-1)))\npower <- pnorm((c1 - c0 - qnorm(1 - alpha)*sd0) / sd1)`
}
cat(sprintf("Sample N=%d, Capability Power=%.5f\\n", n, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
n, c0, c1, alpha = ${row.totalN}, ${row.params.c0Benchmark}, ${row.effectSize}, ${row.alpha}
${
  row.params.indexType === 'cp'
    ? `power = stats.chi2.cdf(((c1 / c0)**2) * stats.chi2.ppf(alpha, n - 1), n - 1)`
    : `sd0, sd1 = math.sqrt(1/(9*n) + c0**2/(2*(n-1))), math.sqrt(1/(9*n) + c1**2/(2*(n-1)))\npower = stats.norm.cdf((c1 - c0 - stats.norm.ppf(1 - alpha)*sd0) / sd1)`
}
print(f"Sample N={n}, Capability Power={power:.5f}")`,
    references: [
      {
        authors: 'Bissell, A. F.',
        year: 1990,
        title: 'How reliable is your capability index?',
        journal: 'Applied Statistics, 39(3), 331-340',
      },
    ],
  },

  {
    id: 'cohen-kappa-agreement',
    categoryId: 'correlation',
    nameEn: "Cohen's Kappa Inter-Rater Agreement Test (Cantor 1996 / Flack et al. 1988)",
    nameZh: '分类变量评价者间一致性 Cohen’s Kappa 检验（Cantor 1996 / Flack et al. 1988）',
    summaryEn:
      'Sample size and power for testing categorical inter-rater reliability H0: κ = κ0 vs H1: κ = κ1 accounting for positive trait prevalence π (Cantor 1996; Donner & Eliasziw 1992).',
    summaryZh:
      '病理诊断分级、影像定性判读一致性研究专用（Cantor 1996）：考虑阳性分类边缘比例 π 对渐近方差 Q(κ, π) 的影响，计算检验 κ1 > κ0 所需样本例数。',
    formulaLatex:
      'Z = \\frac{\\sqrt{N}(\\kappa_1 - \\kappa_0) - z_{1-\\alpha}\\sqrt{Q_0}}{\\sqrt{Q_1}}',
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
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α, Two-Sided)',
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
        labelEn: 'Number of Rated Subjects (N)',
        labelZh: '评估样本例数 (N)',
        hintEn: 'Subjects evaluated by both raters',
        hintZh: '两名评价者共同判读的样本数',
        type: 'number',
        defaultValue: 85,
        min: 8,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'kappa0',
        labelEn: 'Null Benchmark Kappa (κ0, e.g. 0.40 or 0.60)',
        labelZh: '最低可接受基准 Kappa (κ0)',
        hintEn: '0.40 moderate, 0.60 substantial',
        hintZh: 'Landis-Koch 标准：0.40 中等，0.60 较高',
        type: 'number',
        defaultValue: 0.4,
        min: 0,
        max: 0.95,
        step: 0.05,
      },
      {
        key: 'kappa1',
        labelEn: 'Expected True Kappa (κ1 > κ0)',
        labelZh: '预期真实 Kappa (κ1)',
        hintEn: 'e.g. 0.70 or "0.65, 0.75"',
        hintZh: '支持序列输入 "0.65, 0.75"',
        type: 'number',
        defaultValue: 0.7,
        min: 0.05,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'traitPrevalence',
        labelEn: 'Positive Category Marginal Proportion (π)',
        labelZh: '阳性分类比例 (π；偏离 0.50 越远所需样本量越大)',
        hintEn: '0.50 minimizes variance; rare traits (e.g. 0.15) require much larger N',
        hintZh: '阳性率越极端（如 0.15），Kappa 方差越大，所需样本量越多',
        type: 'number',
        defaultValue: 0.3,
        min: 0.05,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Unreadable / Missing Rate',
        labelZh: '预计无法判读比例',
        hintEn: '0 to 0.80',
        hintZh: '预计脱落/剔除率',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => {
      const k0 = Math.min(0.95, Math.max(0, Number(params.kappa0 ?? 0.4)));
      const k1 = Math.min(0.99, Math.max(k0 + 0.01, Number(params.kappa1 ?? 0.7)));
      const pi = Math.min(0.98, Math.max(0.02, Number(params.traitPrevalence ?? 0.3)));
      const alpha = Number(params.alpha ?? 0.05);

      // Donner & Eliasziw (1992) / Cantor (1996) exact binary 2-rater asymptotic variance Q(kappa, pi)
      const qVar = (k: number): number => {
        const pq = pi * (1 - pi);
        const term1 = ((1 - k) / pq) * ((1 - k) * (1 - 2 * k) + (k * (2 - k)) / (2 * pq) * pq * 2);
        // Exact Fleiss-Cohen-Everitt / Donner-Eliasziw goodness-of-fit variance:
        const exactDe =
          (1 - k) *
          ((1 - k) * (1 - 2 * k) + (k * (2 - k)) / (2 * pq));
        return Math.max(0.01, Number.isFinite(exactDe) ? exactDe : term1);
      };

      const q0 = qVar(k0);
      const q1 = qVar(k1);
      const zCrit = normalQuantile(1 - alpha / 2);
      const power = normalCdf((Math.sqrt(n) * (k1 - k0) - zCrit * Math.sqrt(q0)) / Math.sqrt(q1));

      return {
        power: Math.min(1, Math.max(0, power)),
        n1: n,
        totalN: n,
        effectSize: k1,
        effectLabelEn: "Expected Kappa κ1",
        effectLabelZh: '预期 Kappa κ1',
        extraMetrics: { nullKappa0: k0, prevalencePi: pi },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【评价者间一致性 Cohen's Kappa 样本量说明】依据 Donner & Eliasziw (1992) 与 Cantor (1996) 公式，设阳性特征边缘比例 π = ${row.params.traitPrevalence}，为在双侧 α = ${row.alpha} 下检验真实一致性系数 κ1 = ${row.effectSize} 显著高于基准值 κ0 = ${row.params.kappa0}，共需纳入 N = ${row.totalN} 例受试对象，把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `Using the Donner-Eliasziw (1992) / Cantor (1996) Cohen's kappa formula with marginal positive proportion π = ${row.params.traitPrevalence} to test H0: κ = ${row.params.kappa0} vs H1: κ = ${row.effectSize} at two-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
    generateRCode: (row) => `# Donner & Eliasziw (1992) / Cantor (1996) Cohen's Kappa Power Verification
N <- ${row.totalN}; k0 <- ${row.params.kappa0}; k1 <- ${row.effectSize}; pi_p <- ${row.params.traitPrevalence}; alpha <- ${row.alpha}
q_fn <- function(k) (1 - k) * ((1 - k)*(1 - 2*k) + k*(2 - k)/(2 * pi_p * (1 - pi_p)))
power <- pnorm((sqrt(N)*(k1 - k0) - qnorm(1 - alpha/2)*sqrt(q_fn(k0))) / sqrt(q_fn(k1)))
cat(sprintf("N=%d, Kappa Power=%.5f\\n", N, power))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N, k0, k1, pi_p, alpha = ${row.totalN}, ${row.params.kappa0}, ${row.effectSize}, ${row.params.traitPrevalence}, ${row.alpha}
q_fn = lambda k: (1 - k) * ((1 - k)*(1 - 2*k) + k*(2 - k)/(2 * pi_p * (1 - pi_p)))
power = stats.norm.cdf((math.sqrt(N)*(k1 - k0) - stats.norm.ppf(1 - alpha/2)*math.sqrt(q_fn(k0))) / math.sqrt(q_fn(k1)))
print(f"N={N}, Kappa Power={power:.5f}")`,
    references: [
      {
        authors: 'Cantor, A. B.',
        year: 1996,
        title: 'Sample-size calculations for Cohen’s kappa',
        journal: 'Psychological Methods, 1(2), 150-153',
      },
    ],
  },

  {
    id: 'diagnostic-sensitivity-specificity',
    categoryId: 'sensitivity-specificity',
    crossCategories: ['proportions-sens-spec'],
    nameEn: 'Diagnostic Sensitivity & Specificity with Disease Prevalence (Buderer 1996)',
    nameZh: '诊断试验灵敏度与特异度样本量（含人群患病率总筛查人数估算 — Buderer 1996）',
    summaryEn:
      'Prospective diagnostic accuracy sample size simultaneously accounting for target Sensitivity, Specificity, Disease Prevalence, and target precision / hypothesis benchmark (Buderer 1996).',
    summaryZh:
      '体外诊断试剂（IVD）与筛查研究样本量计算模块（Buderer 1996）：结合目标人群患病率（Prevalence），同时计算确保灵敏度（Se）与特异度（Sp）双达标所需的参考标准阳性病例数、阴性对照数及前瞻性自然入组总筛查人数。',
    formulaLatex:
      'N_{\\text{Se}} = \\frac{n_+}{\\text{Prev}}, \\quad N_{\\text{Sp}} = \\frac{n_-}{1 - \\text{Prev}}, \\quad N_{\\text{total}} = \\max(N_{\\text{Se}}, N_{\\text{Sp}})',
    supportedTargets: ['sample_size', 'power'],
    minN1: 15, // n1 = total prospective screened cohort N_total
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Joint Power for Se & Sp (1 - β)',
        labelZh: '目标把握度 (1 - β)',
        hintEn: 'Target power',
        hintZh: '目标把握度',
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
        labelEn: 'One-Sided Alpha (α, e.g. 0.025 for IVD OPC)',
        labelZh: '单侧检验水准 α（IVD 注册审评常用 0.025）',
        hintEn: '0.025 one-sided (95% two-sided CI lower bound > benchmark)',
        hintZh: '0.025 对应双侧 95% 置信区间下限高于审评目标值',
        type: 'number',
        defaultValue: 0.025,
        min: 0.005,
        max: 0.1,
        step: 0.005,
      },
      {
        key: 'n1',
        labelEn: 'Total Prospective Screened Cohort (N_screen)',
        labelZh: '前瞻性自然入组总筛查人数 (N_screen)',
        hintEn: 'Total screened subjects yielding N*Prev cases and N*(1-Prev) controls',
        hintZh: '总筛查人数（其中阳性约 N×患病率，阴性约 N×(1-患病率)）',
        type: 'number',
        defaultValue: 400,
        min: 15,
        step: 20,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'prevalence',
        labelEn: 'Disease Prevalence in Screened Population (Prev)',
        labelZh: '目标入组人群疾病患病率 (Prevalence)',
        hintEn: 'e.g. 0.20 (20%); lower prevalence increases N_screen required for Sensitivity!',
        hintZh: '如 0.20（20%）；支持序列输入 "0.15, 0.25, 0.40"',
        type: 'number',
        defaultValue: 0.25,
        min: 0.01,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'se0',
        labelEn: 'Benchmark Minimum Sensitivity (Se0)',
        labelZh: '灵敏度最低合格阈值 (Se0)',
        hintEn: 'e.g. 0.80',
        hintZh: '如 0.80（80%）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.3,
        max: 0.98,
        step: 0.02,
      },
      {
        key: 'se1',
        labelEn: 'Expected True Sensitivity (Se1 > Se0)',
        labelZh: '预期真实灵敏度 (Se1)',
        hintEn: 'e.g. 0.90',
        hintZh: '如 0.90（90%）',
        type: 'number',
        defaultValue: 0.9,
        min: 0.4,
        max: 0.999,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'sp0',
        labelEn: 'Benchmark Minimum Specificity (Sp0)',
        labelZh: '特异度最低合格阈值 (Sp0)',
        hintEn: 'e.g. 0.85',
        hintZh: '如 0.85（85%）',
        type: 'number',
        defaultValue: 0.85,
        min: 0.3,
        max: 0.98,
        step: 0.02,
      },
      {
        key: 'sp1',
        labelEn: 'Expected True Specificity (Sp1 > Sp0)',
        labelZh: '预期真实特异度 (Sp1)',
        hintEn: 'e.g. 0.92',
        hintZh: '如 0.92（92%）',
        type: 'number',
        defaultValue: 0.92,
        min: 0.4,
        max: 0.999,
        step: 0.02,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Invalid Specimen / Dropout Rate',
        labelZh: '样本不合格/剔除率',
        hintEn: '0 to 0.50',
        hintZh: '样本剔除率',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (nScreen, params) => {
      const prev = Math.min(0.98, Math.max(0.005, Number(params.prevalence ?? 0.25)));
      const nPos = Math.max(3, Math.floor(nScreen * prev));
      const nNeg = Math.max(3, nScreen - nPos);
      const se0 = Number(params.se0 ?? 0.8);
      const se1 = Math.max(se0 + 0.005, Number(params.se1 ?? 0.9));
      const sp0 = Number(params.sp0 ?? 0.85);
      const sp1 = Math.max(sp0 + 0.005, Number(params.sp1 ?? 0.92));
      const alpha = Number(params.alpha ?? 0.025);
      const zCrit = normalQuantile(1 - alpha);

      const pwrSe = normalCdf(
        (se1 - se0 - zCrit * Math.sqrt((se0 * (1 - se0)) / nPos)) /
          Math.sqrt((se1 * (1 - se1)) / nPos)
      );
      const pwrSp = normalCdf(
        (sp1 - sp0 - zCrit * Math.sqrt((sp0 * (1 - sp0)) / nNeg)) /
          Math.sqrt((sp1 * (1 - sp1)) / nNeg)
      );
      // Since Se (evaluated on diseased) and Sp (evaluated on non-diseased) use disjoint cohorts, joint power = pwrSe * pwrSp!
      const jointPower = pwrSe * pwrSp;

      return {
        power: Math.min(1, Math.max(0, jointPower)),
        n1: nPos,
        n2: nNeg,
        totalN: nScreen,
        effectSize: se1,
        effectLabelEn: 'Sensitivity Se1',
        effectLabelZh: '预期灵敏度 Se1',
        extraMetrics: {
          powerSensitivity: Number(pwrSe.toFixed(4)),
          powerSpecificity: Number(pwrSp.toFixed(4)),
          prevalence: `${(prev * 100).toFixed(1)}%`,
        },
      };
    },
    generateReport: (row, lang) =>
      lang === 'zh'
        ? `【IVD / 诊断试验灵敏度与特异度联合样本量说明】依据 Buderer (1996) 方法，假定入组人群患病率为 ${row.extraMetrics?.prevalence}，要求同时证明灵敏度（预期 Se1 = ${row.params.se1} > 阈值 ${row.params.se0}）与特异度（预期 Sp1 = ${row.params.sp1} > 阈值 ${row.params.sp0}）双达标（单侧 α = ${row.alpha}）。前瞻性连续筛查总有效受试者 N = ${row.totalN} 例（其中预计含金标准阳性 n+ = ${row.n1} 例、阴性 n- = ${row.n2} 例），灵敏度单指标把握度为 ${(Number(row.extraMetrics?.powerSensitivity) * 100).toFixed(1)}%，特异度单指标把握度为 ${(Number(row.extraMetrics?.powerSpecificity) * 100).toFixed(1)}%，双指标同时达标的联合把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`
        : `In a prospective diagnostic accuracy study with disease prevalence = ${row.extraMetrics?.prevalence} (Buderer, 1996), screening N = ${row.totalN} total subjects (yielding n+ = ${row.n1} diseased and n- = ${row.n2} non-diseased) achieves ${(row.achievedPower * 100).toFixed(2)}% joint co-primary power to demonstrate both Sensitivity (${row.params.se1} > ${row.params.se0}) and Specificity (${row.params.sp1} > ${row.params.sp0}) at one-sided α = ${row.alpha}.`,
    generateRCode: (row) => `# Buderer (1996) Joint Diagnostic Sensitivity & Specificity Verification
N_screen <- ${row.totalN}; prev <- ${row.params.prevalence}; n_pos <- floor(N_screen * prev); n_neg <- N_screen - n_pos
se0 <- ${row.params.se0}; se1 <- ${row.params.se1}; sp0 <- ${row.params.sp0}; sp1 <- ${row.params.sp1}; zc <- qnorm(1 - ${row.alpha})
p_se <- pnorm((se1 - se0 - zc*sqrt(se0*(1-se0)/n_pos)) / sqrt(se1*(1-se1)/n_pos))
p_sp <- pnorm((sp1 - sp0 - zc*sqrt(sp0*(1-sp0)/n_neg)) / sqrt(sp1*(1-sp1)/n_neg))
cat(sprintf("N_screen=%d (n+=%d, n-=%d), Joint Se&Sp Power=%.5f\\n", N_screen, n_pos, n_neg, p_se * p_sp))`,
    generatePythonCode: (row) => `import math\nfrom scipy import stats
N_scr, prev = ${row.totalN}, ${row.params.prevalence}; n_pos = int(N_scr * prev); n_neg = N_scr - n_pos
se0, se1, sp0, sp1, zc = ${row.params.se0}, ${row.params.se1}, ${row.params.sp0}, ${row.params.sp1}, stats.norm.ppf(1 - ${row.alpha})
p_se = stats.norm.cdf((se1 - se0 - zc*math.sqrt(se0*(1-se0)/n_pos)) / math.sqrt(se1*(1-se1)/n_pos))
p_sp = stats.norm.cdf((sp1 - sp0 - zc*math.sqrt(sp0*(1-sp0)/n_neg)) / math.sqrt(sp1*(1-sp1)/n_neg))
print(f"N_screen={N_scr} (n+={n_pos}, n-={n_neg}), Joint Power={p_se * p_sp:.5f}")`,
    references: [
      {
        authors: 'Buderer, N. M. F.',
        year: 1996,
        title: 'Statistical methodology: I. Incorporating the prevalence of disease into the sample size calculation for sensitivity and specificity',
        journal: 'Academic Emergency Medicine, 3(9), 895-900',
      },
    ],
  },
];
