import { ADVANCED_CLINICAL_PROCEDURES } from '../engine/procedures/advancedClinicalProcedures';
import { MEANS_PROCEDURES } from '../engine/procedures/meansProcedures';
import { OMICS_GENETICS_PROCEDURES } from '../engine/procedures/omicsGeneticsProcedures';
import { PROPORTIONS_PROCEDURES } from '../engine/procedures/proportionsProcedures';
import { REGRESSION_DIAGNOSTIC_PROCEDURES } from '../engine/procedures/regressionDiagnosticProcedures';
import { SPECIALIZED_PROCEDURES } from '../engine/procedures/specializedProcedures';
import { SURVIVAL_RATES_PROCEDURES } from '../engine/procedures/survivalRatesProcedures';
import { WAVE2_PROCEDURES } from '../engine/procedures/wave2Procedures';
import { WAVE3_PROCEDURES } from '../engine/procedures/wave3Procedures';
import { WAVE4_PROCEDURES } from '../engine/procedures/wave4Procedures';
import type {
  DesignPresetEntry,
  HypothesisFilterKey,
  MethodDomainMeta,
  ProcedureDefinition,
} from '../engine/types';

export const ALL_PROCEDURES: ProcedureDefinition[] = [
  ...OMICS_GENETICS_PROCEDURES,
  ...MEANS_PROCEDURES,
  ...PROPORTIONS_PROCEDURES,
  ...SURVIVAL_RATES_PROCEDURES,
  ...REGRESSION_DIAGNOSTIC_PROCEDURES,
  ...ADVANCED_CLINICAL_PROCEDURES,
  ...SPECIALIZED_PROCEDURES,
  ...WAVE2_PROCEDURES,
  ...WAVE3_PROCEDURES,
  ...WAVE4_PROCEDURES,
];

export const PROCEDURE_MAP: Record<string, ProcedureDefinition> = Object.fromEntries(
  ALL_PROCEDURES.map((p) => [p.id, p])
);

/**
 * Independent 11-Domain Bioinformatics, Statistical Genetics & Translational Biostatistics Taxonomy.
 * Each statistical engine and design preset belongs to exactly one domain
 * (zero cross-domain duplication; hypothesis framing is an orthogonal filter).
 */
export const METHOD_DOMAINS: MethodDomainMeta[] = [
  {
    id: 'domain-omics-genetics',
    order: 1,
    nameEn: 'Multi-Omics & Statistical Genetics',
    nameZh: '多组学与统计遗传学设计',
    groupEn: 'RNA-Seq, scRNA-Seq, GWAS, WES/SKAT, MR & Microbiome',
    groupZh: '转录组、单细胞、GWAS、罕见变异、MR 与微生物组',
    descriptionEn:
      'Negative Binomial bulk RNA-seq (RNASeqPower & BH-FDR), multi-donor scRNA-seq pseudobulk & budget optimization (scPower), microarray/proteomics BH-FDR (Jung 2005), GWAS Cochran-Armitage trend & QTL (GPC), WES/WGS rare-variant Burden & SKAT, Mendelian Randomization (mRnd/Burgess), and microbiome/spatial PERMANOVA & Dirichlet-Multinomial.',
    descriptionZh:
      'Bulk RNA-Seq 负二项计数差异表达（RNASeqPower & BH-FDR）、多供体单细胞转录组 Pseudobulk 与预算优化（scPower）、高维组学 FDR（Jung 2005）、GWAS 趋势检验与 eQTL、外显子罕见变异 Burden & SKAT、孟德尔随机化（mRnd/Burgess）及微生物组/空间组学 PERMANOVA 与 Dirichlet-Multinomial。',
  },
  {
    id: 'domain-continuous',
    order: 2,
    nameEn: 'Continuous & Rank Comparisons',
    nameZh: '连续指标与非参数秩比较',
    groupEn: 'Parametric & Rank Tests',
    groupZh: '参数与非参数比较',
    descriptionEn:
      'One-sample, paired, and two-sample exact/Welch t-tests, one-way ANOVA, and Mann-Whitney-Wilcoxon rank-sum tests.',
    descriptionZh:
      '单样本、配对与两独立样本精确/Welch t 检验、单因素方差分析及 Mann-Whitney-Wilcoxon 秩和检验。',
  },
  {
    id: 'domain-proportions',
    order: 3,
    nameEn: 'Proportions & Categorical Contingency',
    nameZh: '比例与分类列联表',
    groupEn: 'Binary & Categorical Outcomes',
    groupZh: '二分类与多分类结局',
    descriptionEn:
      'Exact binomial and normal Z single-proportion tests, McNemar paired binary, two independent proportions (Farrington-Manning, Pooled/Unpooled Z, Yates), chi-square contingency, and stratified CMH.',
    descriptionZh:
      '单组率精确二项与正态检验、配对 McNemar、两独立比例（Farrington-Manning 似然得分法等）、多组卡方与分层 CMH 检验。',
  },
  {
    id: 'domain-survival-rates',
    order: 4,
    nameEn: 'Survival, Event Rates & Hierarchical Composites',
    nameZh: '生存时间、事件率与复合终点',
    groupEn: 'Time-to-Event, Counts & Composites',
    groupZh: '时间-事件、计数率与多重终点',
    descriptionEn:
      'Logrank/Cox survival with accrual and follow-up, Poisson incidence and vaccine efficacy, overdispersed negative binomial rates, win-ratio prioritized composites, and co-primary endpoints.',
    descriptionZh:
      '入组随访 Logrank/Cox 生存模型、泊松发生率与疫苗保护率、负二项复发计数、分层 Win-Ratio 胜率比及共同主要终点。',
  },
  {
    id: 'domain-crossover-pk',
    order: 5,
    nameEn: 'Cross-Over, Bioequivalence & Nonlinear Kinetics',
    nameZh: '交叉设计、生物等效性与动力学',
    groupEn: 'Within-Subject & Pharmacokinetic Designs',
    groupZh: '个体内交叉与药代/酶动力学',
    descriptionEn:
      '2×2, Williams, and partial/full replicate cross-over bioequivalence (Owen-Phillips TOST), cross-over binary outcomes, and Michaelis-Menten Fisher-information designs.',
    descriptionZh:
      '2×2、Williams 及三/四周期重复交叉生物等效性（精确 Owen-Phillips TOST）、交叉二分类终点及米氏动力学最优采样设计。',
  },
  {
    id: 'domain-adaptive-bayesian',
    order: 6,
    nameEn: 'Sequential, Adaptive, Bayesian & MRCT',
    nameZh: '序贯、适应性、贝叶斯与多中心桥接',
    groupEn: 'Interim, Platform & Bayesian Trials',
    groupZh: '期中监控、平台试验与贝叶斯决策',
    descriptionEn:
      'Lan-DeMets group-sequential boundaries, conditional power & SSR, MAMS platform trials, Bayesian assurance, conjugate posterior / Phase I CRM dose-finding, and MRCT regional consistency.',
    descriptionZh:
      'Lan-DeMets 成组序贯边界、条件把握度与样本量重估、MAMS 多臂多阶段平台设计、贝叶斯 Assurance、CRM 剂量探索及国际多中心区域一致性。',
  },
  {
    id: 'domain-clustered-longitudinal',
    order: 7,
    nameEn: 'Cluster-Randomized, Longitudinal & N-of-1',
    nameZh: '整群随机、纵向混合模型与单病例设计',
    groupEn: 'Correlated & Multi-Level Designs',
    groupZh: '多水平整群与重复测量纵向设计',
    descriptionEn:
      'Parallel and Hussey-Hughes stepped-wedge cluster-randomized trials, longitudinal repeated-measures mixed models / GEE, and AR(1) single-case (AB)^K designs.',
    descriptionZh:
      '平行与阶梯楔形整群随机试验、纵向重复测量混合效应模型（MMRM/GEE）及自相关单病例 (AB)^K 交替设计。',
  },
  {
    id: 'domain-regression-mediation',
    order: 8,
    nameEn: 'Regression, Generalized Models & Mediation',
    nameZh: '回归模型、两部分模型与中介路径',
    groupEn: 'Multivariable & Structural Models',
    groupZh: '多变量回归与路径模型',
    descriptionEn:
      'Multiple linear regression, multivariable logistic and Cox proportional-hazards regression, mediation indirect effects (a·b), and zero-inflated two-part semicontinuous models.',
    descriptionZh:
      '多重线性回归、多因素 Logistic 与 Cox 比例风险回归、中介间接效应（a·b）及零膨胀两部分半连续模型。',
  },
  {
    id: 'domain-diagnostic-agreement',
    order: 9,
    nameEn: 'Diagnostic Accuracy, ROC & Agreement',
    nameZh: '诊断准确性、ROC 与一致性评价',
    groupEn: 'Biomarker Diagnostics & Reliability',
    groupZh: '生物标志物诊断效能与测量信度',
    descriptionEn:
      "Hanley-McNeil ROC AUC, prevalence-adjusted joint sensitivity & specificity, Bland-Altman limits of agreement, Pearson correlation, ICC, Cohen's kappa, and Cronbach's alpha.",
    descriptionZh:
      "ROC 曲线下面积 AUC、纳入患病率的灵敏度与特异度、Bland-Altman 一致性界限、相关系数、组内相关 ICC、Kappa 与量表 Cronbach's α。",
  },
  {
    id: 'domain-precision-intervals',
    order: 10,
    nameEn: 'Precision, Reference Intervals & Safety Surveillance',
    nameZh: '区间精度、参考值范围与安全监测',
    groupEn: 'Interval Estimation & Pharmacovigilance',
    groupZh: '区间估计、参考范围与罕见事件监测',
    descriptionEn:
      'Confidence interval half-width & coverage probability, Howe normal tolerance & Wilks/CLSI nonparametric reference intervals, exponential lifetime CIs, pilot SD bounds, variance tests, and rare-event detection.',
    descriptionZh:
      '置信区间半宽与覆盖概率、正态容忍区间与非参数参考值范围、指数寿命区间、先导试验 SD 上界、总体方差检验与罕见不良事件检出。',
  },
  {
    id: 'domain-evidence-qc-doe',
    order: 11,
    nameEn: 'Meta-Analysis, Statistical QC & Experimental DOE',
    nameZh: '荟萃证据合成、统计质控与析因设计',
    groupEn: 'Evidence Synthesis, Normality & Industrial DOE',
    groupZh: '证据合成、分布检验与工业析因设计',
    descriptionEn:
      'Fixed/random-effects meta-analysis, Monte Carlo omnibus normality power, process capability (Cp/Cpk), and 2^(k-p) full/fractional factorial DOE.',
    descriptionZh:
      '固定/随机效应 Meta 分析、蒙特卡洛正态性偏度-峰度检验把握度、过程能力指数 Cp/Cpk 及 2^(k-p) 全析因/部分析因实验设计。',
  },
];

/** Exact 1-to-1 partition mapping all 55 procedures into the 11 methodology domains */
export const PROCEDURE_DOMAIN_MAP: Record<string, string> = {
  // 1. Multi-Omics & Statistical Genetics (7)
  'rnaseq-nb-de': 'domain-omics-genetics',
  'scrnaseq-pseudobulk-design': 'domain-omics-genetics',
  'gwas-association-power': 'domain-omics-genetics',
  'rare-variant-burden-skat': 'domain-omics-genetics',
  'mendelian-randomization-mrnd': 'domain-omics-genetics',
  'microbiome-permanova-dmm': 'domain-omics-genetics',
  'microarray-rnaseq-fdr': 'domain-omics-genetics',
  // 2. Continuous & Rank Comparisons (5)
  'one-sample-mean': 'domain-continuous',
  'paired-means': 'domain-continuous',
  'two-sample-means': 'domain-continuous',
  'one-way-anova': 'domain-continuous',
  'nonparametric-mann-whitney': 'domain-continuous',
  // 3. Proportions & Categorical Contingency (5)
  'one-proportion': 'domain-proportions',
  'paired-proportions-mcnemar': 'domain-proportions',
  'two-proportions': 'domain-proportions',
  'chi-square-proportions': 'domain-proportions',
  'stratified-cmh-proportions': 'domain-proportions',
  // 4. Survival, Event Rates & Hierarchical Composites (5)
  'logrank-survival': 'domain-survival-rates',
  'two-poisson-rates': 'domain-survival-rates',
  'negative-binomial-rates': 'domain-survival-rates',
  'win-ratio-composite': 'domain-survival-rates',
  'co-primary-multiple-endpoints': 'domain-survival-rates',
  // 5. Cross-Over, Bioequivalence & Nonlinear Kinetics (4)
  'crossover-2x2-be': 'domain-crossover-pk',
  'higher-order-crossover': 'domain-crossover-pk',
  'crossover-binary-proportions': 'domain-crossover-pk',
  'michaelis-menten-kinetics': 'domain-crossover-pk',
  // 6. Sequential, Adaptive, Bayesian & MRCT (6)
  'group-sequential': 'domain-adaptive-bayesian',
  'conditional-power-ssr': 'domain-adaptive-bayesian',
  'mams-platform-design': 'domain-adaptive-bayesian',
  'bayesian-assurance': 'domain-adaptive-bayesian',
  'bayesian-crm-and-posterior': 'domain-adaptive-bayesian',
  'bridging-study-iche5': 'domain-adaptive-bayesian',
  // 7. Cluster-Randomized, Longitudinal & N-of-1 (4)
  'cluster-randomized': 'domain-clustered-longitudinal',
  'stepped-wedge-crd': 'domain-clustered-longitudinal',
  'longitudinal-gee-mixed': 'domain-clustered-longitudinal',
  'single-case-abk-design': 'domain-clustered-longitudinal',
  // 8. Regression, Generalized Models & Mediation (5)
  'linear-regression': 'domain-regression-mediation',
  'logistic-regression': 'domain-regression-mediation',
  'cox-regression': 'domain-regression-mediation',
  'mediation-indirect-effect': 'domain-regression-mediation',
  'two-part-semicontinuous': 'domain-regression-mediation',
  // 9. Diagnostic Accuracy, ROC & Agreement (7)
  'roc-auc': 'domain-diagnostic-agreement',
  'diagnostic-sensitivity-specificity': 'domain-diagnostic-agreement',
  'bland-altman': 'domain-diagnostic-agreement',
  'pearson-correlation': 'domain-diagnostic-agreement',
  'icc-agreement': 'domain-diagnostic-agreement',
  'cohen-kappa-agreement': 'domain-diagnostic-agreement',
  'cronbach-alpha': 'domain-diagnostic-agreement',
  // 10. Precision, Reference Intervals & Safety Surveillance (3)
  'confidence-intervals-precision': 'domain-precision-intervals',
  'intervals-tolerance-exponential-pilot': 'domain-precision-intervals',
  'variance-and-rare-events': 'domain-precision-intervals',
  // 11. Meta-Analysis, Statistical QC & Experimental DOE (4)
  'meta-analysis': 'domain-evidence-qc-doe',
  'normality-tests-simulation': 'domain-evidence-qc-doe',
  'quality-control-cpk': 'domain-evidence-qc-doe',
  'doe-factorial-and-randomization': 'domain-evidence-qc-doe',
};

export const HYPOTHESIS_FILTERS: Array<{
  key: HypothesisFilterKey;
  labelEn: string;
  labelZh: string;
}> = [
  { key: 'all', labelEn: 'All Hypotheses', labelZh: '全部假设类型' },
  { key: 'inequality', labelEn: 'Inequality / Difference', labelZh: '差异性检验' },
  { key: 'non_inferiority', labelEn: 'Non-Inferiority', labelZh: '非劣效检验' },
  { key: 'equivalence', labelEn: 'Equivalence (TOST)', labelZh: '等效性检验 (TOST)' },
  { key: 'superiority', labelEn: 'Superiority by Margin', labelZh: '优效界值检验' },
  { key: 'estimation', labelEn: 'Precision & Estimation', labelZh: '区间精度与参数估计' },
];

type HypothesisTag = Exclude<HypothesisFilterKey, 'all'>;

function mapHypKey(key: string): HypothesisTag {
  if (key === 'non_inferiority') return 'non_inferiority';
  if (key === 'equivalence' || key === 'equivalence_be') return 'equivalence';
  if (key === 'superiority_margin' || key === 'vaccine_superiority') return 'superiority';
  return 'inequality';
}

function buildDesignPresets(): DesignPresetEntry[] {
  const entries: DesignPresetEntry[] = [];
  let seq = 1;
  const add = (entry: Omit<DesignPresetEntry, 'id' | 'domainId'>) => {
    const domainId = PROCEDURE_DOMAIN_MAP[entry.procedureId];
    entries.push({
      id: `preset-${seq++}`,
      domainId,
      ...entry,
    });
  };

  const hyps = [
    { key: 'inequality', en: 'Inequality Test', zh: '差异性检验', alpha: 0.05 },
    { key: 'non_inferiority', en: 'Non-Inferiority Test', zh: '非劣效检验', alpha: 0.025 },
    { key: 'superiority_margin', en: 'Superiority-by-Margin Test', zh: '优效界值检验', alpha: 0.025 },
    { key: 'equivalence', en: 'Equivalence Test (TOST)', zh: '双单侧等效检验 (TOST)', alpha: 0.05 },
  ] as const;

  const allocs = [
    { r: 1, en: '1:1 Equal Allocation', zh: '1:1 等比例分配' },
    { r: 2, en: '2:1 Unequal Allocation (R=2)', zh: '2:1 不等比例分配 (R=2)' },
  ] as const;

  // Domain 1: Continuous & Rank Comparisons (24 + 5 + 8 + 4 + 4 = 45)
  for (const vm of [
    { v: 'equal_t', en: 'Exact Equal-Variance t', zh: '等方差精确 t' },
    { v: 'unequal_welch', en: 'Welch Unequal-Variance t', zh: '不等方差 Welch t' },
    { v: 'z_known', en: 'Known-Variance Z', zh: '已知方差 Z' },
  ]) {
    for (const h of hyps) {
      for (const al of allocs) {
        add({
          procedureId: 'two-sample-means',
          hypothesisType: mapHypKey(h.key),
          titleEn: `Two-Sample Means ${h.en} — ${vm.en} (${al.en})`,
          titleZh: `两独立样本均值${h.zh} — ${vm.zh}（${al.zh}）`,
          presetParams: {
            hypothesis: h.key,
            varianceAssumption: vm.v,
            allocationRatio: al.r,
            alpha: h.alpha,
            meanDiff: h.key === 'equivalence' ? 0 : 5,
          },
        });
      }
    }
  }

  for (const alt of ['two_sided', 'one_sided'] as const) {
    add({
      procedureId: 'one-sample-mean',
      hypothesisType: 'inequality',
      titleEn: `One-Sample Mean Inequality t-Test (${alt === 'two_sided' ? 'Two-Sided' : 'One-Sided'})`,
      titleZh: `单样本均值差异性 t 检验（${alt === 'two_sided' ? '双侧' : '单侧'}）`,
      presetParams: { hypothesis: 'inequality', alternative: alt, alpha: alt === 'two_sided' ? 0.05 : 0.025, meanDiff: 3 },
    });
  }
  for (const h of hyps.slice(1)) {
    add({
      procedureId: 'one-sample-mean',
      hypothesisType: mapHypKey(h.key),
      titleEn: `One-Sample Mean ${h.en}`,
      titleZh: `单样本均值${h.zh}`,
      presetParams: { hypothesis: h.key, alpha: h.alpha, meanDiff: h.key === 'equivalence' ? 0 : 3 },
    });
  }

  for (const h of hyps) {
    for (const sdMode of [
      { m: 'direct_sdd', en: 'Direct Paired SD (σd)', zh: '直接输入配对差值标准差 σd' },
      { m: 'from_corr', en: 'From Pre/Post SDs & Correlation ρ', zh: '由前后测标准差与相关系数 ρ 推算' },
    ]) {
      add({
        procedureId: 'paired-means',
        hypothesisType: mapHypKey(h.key),
        titleEn: `Paired Means ${h.en} — ${sdMode.en}`,
        titleZh: `配对样本均值${h.zh}（${sdMode.zh}）`,
        presetParams: { hypothesis: h.key, sdInputMode: sdMode.m, alpha: h.alpha, meanDiff: h.key === 'equivalence' ? 0 : 4 },
      });
    }
  }

  for (const k of [3, 4, 5, 6]) {
    add({
      procedureId: 'one-way-anova',
      hypothesisType: 'inequality',
      titleEn: `One-Way ANOVA Non-Central F-Test (k = ${k} Groups, Cohen's f = 0.25)`,
      titleZh: `单因素方差分析精确非中心 F 检验（k = ${k} 组，效应量 f = 0.25）`,
      presetParams: { kGroups: k, cohenF: 0.25 },
    });
  }

  for (const alt of ['two_sided', 'one_sided'] as const) {
    for (const al of allocs) {
      add({
        procedureId: 'nonparametric-mann-whitney',
        hypothesisType: 'inequality',
        titleEn: `Mann-Whitney-Wilcoxon Rank-Sum Test (${alt === 'two_sided' ? 'Two-Sided' : 'One-Sided'}, ${al.en})`,
        titleZh: `非参数 Mann-Whitney-Wilcoxon 秩和检验（${alt === 'two_sided' ? '双侧' : '单侧'}，${al.zh}）`,
        presetParams: { alternative: alt, allocationRatio: al.r },
      });
    }
  }

  // Domain 2: Proportions & Categorical Contingency (20 + 6 + 4 + 5 + 4 = 39)
  for (const pm of [
    { m: 'farrington_manning', en: 'Farrington-Manning Score', zh: 'Farrington-Manning 似然得分法' },
    { m: 'z_pooled', en: 'Pooled-Variance Z', zh: '合并方差 Z 检验' },
    { m: 'z_unpooled', en: 'Unpooled Wald Z', zh: '非合并方差 Wald Z' },
    { m: 'z_yates', en: 'Continuity-Corrected Z (Yates)', zh: 'Yates 连续性校正 Z' },
  ]) {
    for (const h of hyps) {
      add({
        procedureId: 'two-proportions',
        hypothesisType: mapHypKey(h.key),
        titleEn: `Two Independent Proportions ${h.en} — ${pm.en} (1:1)`,
        titleZh: `两独立样本率${h.zh} — ${pm.zh}（1:1 分配）`,
        presetParams: {
          hypothesis: h.key,
          testMethod: pm.m,
          allocationRatio: 1,
          alpha: h.alpha,
          p1: h.key === 'equivalence' || h.key === 'non_inferiority' ? 0.65 : 0.7,
          p2: h.key === 'equivalence' || h.key === 'non_inferiority' ? 0.65 : 0.5,
        },
      });
    }
  }
  for (const h of hyps) {
    add({
      procedureId: 'two-proportions',
      hypothesisType: mapHypKey(h.key),
      titleEn: `Two Independent Proportions ${h.en} — Farrington-Manning Score (2:1 Allocation)`,
      titleZh: `两独立样本率${h.zh} — Farrington-Manning 似然得分法（2:1 不等分配）`,
      presetParams: {
        hypothesis: h.key,
        testMethod: 'farrington_manning',
        allocationRatio: 2,
        alpha: h.alpha,
        p1: h.key === 'equivalence' || h.key === 'non_inferiority' ? 0.65 : 0.7,
        p2: h.key === 'equivalence' || h.key === 'non_inferiority' ? 0.65 : 0.5,
      },
    });
  }

  for (const m of [
    { v: 'exact_binomial', en: 'Exact Binomial Enumeration', zh: '精确二项分布枚举法' },
    { v: 'z_p0', en: 'Normal Z with Null SD S(p0)', zh: '原假设标准差正态 Z 检验' },
    { v: 'z_p1', en: 'Normal Z with Alternative SD S(p1)', zh: '备择标准差正态 Z 检验' },
  ]) {
    for (const alt of ['one_sided', 'two_sided'] as const) {
      add({
        procedureId: 'one-proportion',
        hypothesisType: 'inequality',
        titleEn: `Single-Arm Proportion Test — ${m.en} (${alt === 'one_sided' ? 'One-Sided' : 'Two-Sided'})`,
        titleZh: `单样本比例检验 — ${m.zh}（${alt === 'one_sided' ? '单侧' : '双侧'}）`,
        presetParams: { testMethod: m.v, alternative: alt, p0: 0.2, p1: 0.4, alpha: 0.05 },
      });
    }
  }

  for (const alt of ['two_sided', 'one_sided'] as const) {
    for (const [p10, p01, tag] of [
      [0.25, 0.1, 'Moderate Discordance (0.25 vs 0.10)'],
      [0.22, 0.07, 'Strong Discordance (0.22 vs 0.07)'],
    ] as const) {
      add({
        procedureId: 'paired-proportions-mcnemar',
        hypothesisType: 'inequality',
        titleEn: `McNemar Paired Proportions Test (${alt === 'two_sided' ? 'Two-Sided' : 'One-Sided'}, ${tag})`,
        titleZh: `配对二分类 McNemar 检验（${alt === 'two_sided' ? '双侧' : '单侧'}，不一致对 ${p10} vs ${p01}）`,
        presetParams: { alternative: alt, p10, p01 },
      });
    }
  }

  for (const df of [1, 2, 3, 4, 6]) {
    add({
      procedureId: 'chi-square-proportions',
      hypothesisType: 'inequality',
      titleEn: `Chi-Square Contingency / Goodness-of-Fit Test (df = ${df}, w = 0.30)`,
      titleZh: `卡方列联表与拟合优度检验（自由度 df = ${df}，效应量 w = 0.30）`,
      presetParams: { df, cohenW: 0.3 },
    });
  }

  for (const sCnt of [2, 4, 6, 8]) {
    add({
      procedureId: 'stratified-cmh-proportions',
      hypothesisType: 'inequality',
      titleEn: `Stratified Cochran-Mantel-Haenszel (CMH) Test (${sCnt} Strata, Common OR = 1.8)`,
      titleZh: `分层随机 Cochran-Mantel-Haenszel 检验（${sCnt} 个分层，共同 OR = 1.8）`,
      presetParams: { numStrata: sCnt, commonOddsRatio: 1.8 },
    });
  }

  // Domain 3: Survival, Event Rates & Hierarchical Composites (10 + 6 + 3 + 3 + 4 = 26)
  for (const sm of [
    { m: 'schoenfeld', en: 'Schoenfeld Cox Log-HR', zh: 'Schoenfeld 比例风险法' },
    { m: 'freedman', en: 'Freedman Logrank', zh: 'Freedman 对数秩法' },
  ]) {
    for (const h of hyps) {
      add({
        procedureId: 'logrank-survival',
        hypothesisType: mapHypKey(h.key),
        titleEn: `Survival Time-to-Event ${h.en} — ${sm.en} (Uniform Accrual 24m + Follow-Up 12m)`,
        titleZh: `生存时间${h.zh} — ${sm.zh}（24 个月入组 + 12 个月随访）`,
        presetParams: {
          hypothesis: h.key,
          method: sm.m,
          allocationRatio: 1,
          accrualTime: 24,
          followUpTime: 12,
          alpha: h.alpha,
          hazardRatio: h.key === 'equivalence' || h.key === 'non_inferiority' ? 1.0 : 0.7,
          hrMargin: h.key === 'superiority_margin' ? 0.85 : 1.3,
        },
      });
    }
  }
  for (const h of [hyps[0], hyps[1]]) {
    add({
      procedureId: 'logrank-survival',
      hypothesisType: mapHypKey(h.key),
      titleEn: `Survival Time-to-Event ${h.en} — Schoenfeld Fixed 36-Month Follow-Up Cohort`,
      titleZh: `生存时间${h.zh} — Schoenfeld 固定 36 个月随访队列`,
      presetParams: {
        hypothesis: h.key,
        method: 'schoenfeld',
        allocationRatio: 1,
        accrualTime: 0,
        followUpTime: 36,
        alpha: h.alpha,
        hazardRatio: h.key === 'non_inferiority' ? 1.0 : 0.7,
        hrMargin: 1.3,
      },
    });
  }

  for (const vh of [
    { h: 'inequality', tag: 'inequality' as const, en: 'Two Poisson Incidence Rates Inequality Test', zh: '两泊松发病率差异性检验' },
    { h: 'vaccine_superiority', tag: 'superiority' as const, en: 'Vaccine Efficacy Superiority-by-Margin Test (VE > 30%)', zh: '疫苗保护效力优效界值检验 (VE > 30%)' },
    { h: 'non_inferiority', tag: 'non_inferiority' as const, en: 'Two Poisson Rates Non-Inferiority Test', zh: '两泊松发生率非劣效检验' },
  ]) {
    for (const al of allocs) {
      add({
        procedureId: 'two-poisson-rates',
        hypothesisType: vh.tag,
        titleEn: `${vh.en} (${al.en})`,
        titleZh: `${vh.zh}（${al.zh}）`,
        presetParams: { hypothesis: vh.h, allocationRatio: al.r },
      });
    }
  }

  for (const kap of [0.4, 0.8, 1.2]) {
    add({
      procedureId: 'negative-binomial-rates',
      hypothesisType: 'inequality',
      titleEn: `Negative Binomial Recurrent Event Rate Ratio Test (Overdispersion κ = ${kap})`,
      titleZh: `过离散负二项复发事件率比检验（离散参数 κ = ${kap}）`,
      presetParams: { dispersionK: kap, allocationRatio: 1 },
    });
  }

  for (const wr of [1.25, 1.5, 1.75]) {
    add({
      procedureId: 'win-ratio-composite',
      hypothesisType: 'inequality',
      titleEn: `Prioritized Win-Ratio Composite Endpoint Test (Expected WR = ${wr}, Tie = 0.30)`,
      titleZh: `分层复合终点 Win-Ratio 胜率比检验（预期 WR = ${wr}，平局率 0.30）`,
      presetParams: { winRatio: wr, tieProportion: 0.3 },
    });
  }

  for (const rule of [
    { r: 'co_primary_all', en: 'Co-Primary Endpoints (All K Must Succeed)', zh: '共同主要终点（全部达标）' },
    { r: 'at_least_one', en: 'Multiple Primary Endpoints (At Least One Succeeds, FWER)', zh: '多重主要终点（至少一个达标，控制 FWER）' },
  ]) {
    for (const kEp of [2, 3]) {
      add({
        procedureId: 'co-primary-multiple-endpoints',
        hypothesisType: 'inequality',
        titleEn: `${rule.en} (K = ${kEp}, ρ = 0.50)`,
        titleZh: `${rule.zh}（K = ${kEp}，终点间相关 ρ = 0.50）`,
        presetParams: { decisionRule: rule.r, kEndpoints: kEp, endpointCorr: 0.5 },
      });
    }
  }

  // Domain 4: Cross-Over, Bioequivalence & Nonlinear Kinetics (7 + 12 + 4 + 4 = 27)
  for (const lim of [
    { l: 0.8, u: 1.25, en: '80%–125% Standard BE Limits', zh: '80%–125% 常规生物等效界值' },
    { l: 0.9, u: 1.1111, en: '90%–111.11% Narrow-Index Limits', zh: '90%–111.11% 窄治疗窗界值' },
  ]) {
    for (const cv of [0.15, 0.2, 0.3]) {
      add({
        procedureId: 'crossover-2x2-be',
        hypothesisType: 'equivalence',
        titleEn: `2×2 Cross-Over Bioequivalence TOST (${lim.en}, Intra-CV = ${(cv * 100).toFixed(0)}%)`,
        titleZh: `2×2 交叉生物等效性精确 TOST（${lim.zh}，个体内 CV = ${(cv * 100).toFixed(0)}%）`,
        presetParams: { scaleMode: 'log_ratio_be', cvWithin: cv, gmr: 0.95, lowerBeLimit: lim.l, upperBeLimit: lim.u },
      });
    }
  }
  add({
    procedureId: 'crossover-2x2-be',
    hypothesisType: 'equivalence',
    titleEn: '2×2 Cross-Over Additive Mean-Difference Equivalence TOST (±3.0 Bounds)',
    titleZh: '2×2 交叉加性均值差双单侧等效检验（等效界值 ±3.0）',
    presetParams: { scaleMode: 'diff_equivalence', trueDiff: 0.5, equivMargin: 3, sdWithin: 4 },
  });

  for (const dc of [
    { c: '2x2x4', en: '2×2×4 Full Replicate (TRTR|RTRT)', zh: '2×2×4 四周期完全重复交叉' },
    { c: '2x2x3', en: '2×2×3 Partial Replicate (TRT|RTR)', zh: '2×2×3 三周期部分重复交叉' },
    { c: '2x3x3', en: '2×3×3 Partial Replicate (TRR|RTR|RRT)', zh: '2×3×3 三序列半重复交叉' },
    { c: '3x6x3', en: '3×6×3 Williams Design', zh: '3×6×3 Williams 平衡交叉' },
    { c: '3x3', en: '3×3 Latin Square', zh: '3×3 拉丁方交叉' },
    { c: '4x4', en: '4×4 Williams Design', zh: '4×4 Williams 平衡交叉' },
  ]) {
    add({
      procedureId: 'higher-order-crossover',
      hypothesisType: 'equivalence',
      titleEn: `${dc.en} Bioequivalence TOST (Intra-CV = 30%, 80%–125%)`,
      titleZh: `${dc.zh}生物等效性 TOST（个体内 CV = 30%，80%–125%）`,
      presetParams: { designCode: dc.c, hypothesis: 'equivalence_be', cvWithin: 0.3, gmr: 0.95 },
    });
    add({
      procedureId: 'higher-order-crossover',
      hypothesisType: 'inequality',
      titleEn: `${dc.en} Within-Subject Mean Difference Test`,
      titleZh: `${dc.zh}个体内均值差差异性检验`,
      presetParams: { designCode: dc.c, hypothesis: 'inequality_diff', meanDiff: 4, sdWithin: 8 },
    });
  }

  for (const hyp of [
    { h: 'inequality', tag: 'inequality' as const, en: 'Inequality Test', zh: '差异性检验', alpha: 0.05 },
    { h: 'non_inferiority', tag: 'non_inferiority' as const, en: 'Non-Inferiority Test', zh: '非劣效检验', alpha: 0.025 },
  ]) {
    for (const rho of [0.25, 0.5]) {
      add({
        procedureId: 'crossover-binary-proportions',
        hypothesisType: hyp.tag,
        titleEn: `2×2 Cross-Over Binary Proportions ${hyp.en} (Within-Subject ρ = ${rho})`,
        titleZh: `2×2 交叉二分类终点${hyp.zh}（个体内相关 ρ = ${rho}）`,
        presetParams: {
          hypothesis: hyp.h,
          alpha: hyp.alpha,
          withinCorr: rho,
          pTreatment: hyp.h === 'non_inferiority' ? 0.65 : 0.7,
          pReference: hyp.h === 'non_inferiority' ? 0.65 : 0.5,
        },
      });
    }
  }

  for (const grid of ['equispaced', 'd_optimal'] as const) {
    for (const tp of ['km', 'vmax'] as const) {
      add({
        procedureId: 'michaelis-menten-kinetics',
        hypothesisType: 'estimation',
        titleEn: `Michaelis-Menten Kinetics ${tp.toUpperCase()} Precision (${grid === 'd_optimal' ? 'Dette-Wong D-Optimal' : 'Equispaced Concentrations'})`,
        titleZh: `米氏动力学非线性回归 ${tp.toUpperCase()} 参数精度设计（${grid === 'd_optimal' ? 'Dette-Wong D-最优浓度' : '等距浓度梯度'}）`,
        presetParams: { targetParam: tp, designGrid: grid },
      });
    }
  }

  // Domain 5: Sequential, Adaptive, Bayesian & MRCT (9 + 4 + 6 + 3 + 4 + 3 = 29)
  for (const K of [2, 3, 4]) {
    for (const sp of [
      { s: 'obrien_fleming', en: "Lan-DeMets O'Brien-Fleming", zh: "O'Brien-Fleming α 消耗" },
      { s: 'pocock', en: 'Lan-DeMets Pocock', zh: 'Pocock α 消耗' },
      { s: 'hwang_shih_decani', en: 'Hwang-Shih-DeCani', zh: 'Hwang-Shih-DeCani α 消耗' },
    ]) {
      add({
        procedureId: 'group-sequential',
        hypothesisType: 'inequality',
        titleEn: `${K}-Stage Group-Sequential Design (${sp.en})`,
        titleZh: `${K} 阶段成组序贯期中分析设计（${sp.zh}）`,
        presetParams: { kLooks: K, spending: sp.s, standardizedDelta: 0.4 },
      });
    }
  }

  for (const dm of [
    { m: 'observed_trend', en: 'Under Observed Interim Trend', zh: '基于期中实测效应趋势' },
    { m: 'design_alternative', en: 'Under Planned Design Alternative', zh: '基于原方案设定备择效应' },
  ]) {
    for (const z1 of [1.35, 1.75]) {
      add({
        procedureId: 'conditional-power-ssr',
        hypothesisType: 'inequality',
        titleEn: `Conditional Power & Sample Size Reestimation ${dm.en} (Z1 = ${z1})`,
        titleZh: `期中条件把握度与样本量重估 — ${dm.zh}（Z1 = ${z1}）`,
        presetParams: { driftMode: dm.m, zInterim: z1, interimN: 80 },
      });
    }
  }

  for (const gArms of [2, 3, 4]) {
    for (const sp of [
      { s: 'obrien_fleming', en: "O'Brien-Fleming", zh: "O'Brien-Fleming 边界" },
      { s: 'pocock', en: 'Pocock', zh: 'Pocock 边界' },
    ]) {
      add({
        procedureId: 'mams-platform-design',
        hypothesisType: 'inequality',
        titleEn: `Multi-Arm Multi-Stage (MAMS) Platform Trial (${gArms} Active Arms vs Shared Control, ${sp.en})`,
        titleZh: `多臂多阶段平台试验 MAMS（${gArms} 个试验臂共享对照，${sp.zh}）`,
        presetParams: { gArms, jStages: 2, spending: sp.s },
      });
    }
  }

  for (const sdP of [1.2, 2.0, 3.0]) {
    add({
      procedureId: 'bayesian-assurance',
      hypothesisType: 'inequality',
      titleEn: `Bayesian Assurance Probability of Trial Success (Prior Mean = 5.0, Prior SD = ${sdP})`,
      titleZh: `贝叶斯无条件试验成功概率 Assurance（先验均值 = 5.0，先验标准差 = ${sdP}）`,
      presetParams: { priorMean: 5, priorSd: sdP, power: 0.8 },
    });
  }

  for (const n0 of [0, 20]) {
    add({
      procedureId: 'bayesian-crm-and-posterior',
      hypothesisType: 'inequality',
      titleEn: `Bayesian Conjugate Two-Arm Posterior Decision (P(θ > 0 | Data) ≥ 0.975, Prior n0 = ${n0})`,
      titleZh: `贝叶斯共轭后验决策两臂设计（后验阈值 0.975，先验等效样本 n0 = ${n0}）`,
      presetParams: { bayesianMode: 'posterior_two_arm', posteriorThreshold: 0.975, priorEffectiveN: n0 },
    });
  }
  for (const dlt of [0.2, 0.25]) {
    add({
      procedureId: 'bayesian-crm-and-posterior',
      hypothesisType: 'estimation',
      titleEn: `Phase I Continual Reassessment Method (CRM) Dose-Finding (6 Doses, Target DLT = ${dlt})`,
      titleZh: `I 期持续重新评估法（CRM）剂量探索设计（6 剂量组，目标 DLT = ${dlt}）`,
      presetParams: { bayesianMode: 'phase1_crm', targetDlt: dlt, doseLevelsD: 6, power: 0.65 },
    });
  }

  for (const gN of [400, 600, 800]) {
    add({
      procedureId: 'bridging-study-iche5',
      hypothesisType: 'non_inferiority',
      titleEn: `MRCT Regional Subpopulation Consistency (Global N = ${gN}, 50% Effect Retention)`,
      titleZh: `国际多中心区域亚组疗效一致性设计（全球 N = ${gN}，50% 疗效保留率）`,
      presetParams: { globalTotalN: gN, retentionFractionPi: 0.5 },
    });
  }

  // Domain 6: Cluster-Randomized, Longitudinal & N-of-1 (6 + 3 + 6 + 3 = 18)
  for (const ep of [
    { k: 'continuous', en: 'Continuous Outcome', zh: '连续结局' },
    { k: 'binary', en: 'Binary Outcome', zh: '二分类结局' },
  ]) {
    for (const icc of [0.01, 0.05, 0.1]) {
      add({
        procedureId: 'cluster-randomized',
        hypothesisType: 'inequality',
        titleEn: `Parallel Cluster-Randomized Trial — ${ep.en} (ICC = ${icc})`,
        titleZh: `平行整群随机试验 — ${ep.zh}（簇内相关 ICC = ${icc}）`,
        presetParams: { endpointType: ep.k, icc, cvCluster: 0.25 },
      });
    }
  }

  for (const stepsS of [3, 4, 6]) {
    add({
      procedureId: 'stepped-wedge-crd',
      hypothesisType: 'inequality',
      titleEn: `Stepped-Wedge Cluster-Randomized Trial — Hussey & Hughes (${stepsS} Steps, ICC = 0.05)`,
      titleZh: `阶梯楔形整群随机试验 — Hussey & Hughes（${stepsS} 个转换阶梯，ICC = 0.05）`,
      presetParams: { stepsS, icc: 0.05 },
    });
  }

  for (const M of [3, 4, 6]) {
    for (const rho of [0.3, 0.6]) {
      add({
        procedureId: 'longitudinal-gee-mixed',
        hypothesisType: 'inequality',
        titleEn: `Longitudinal Repeated-Measures Mixed Model / GEE (M = ${M} Visits, Within-Subject ρ = ${rho})`,
        titleZh: `纵向重复测量混合效应模型 / GEE（M = ${M} 次随访，个体内相关 ρ = ${rho}）`,
        presetParams: { visitsM: M, withinCorr: rho },
      });
    }
  }

  for (const kPairs of [2, 3, 4]) {
    add({
      procedureId: 'single-case-abk-design',
      hypothesisType: 'inequality',
      titleEn: `Single-Case / N-of-1 (AB)^${kPairs} Phase-Reversal Design (AR(1) φ = 0.30)`,
      titleZh: `单病例 / N-of-1 (AB)^${kPairs} 多周期交替设计（自相关 φ = 0.30）`,
      presetParams: { kPairs, ar1Phi: 0.3 },
    });
  }

  // Domain 7: Regression, Generalized Models & Mediation (3 + 4 + 4 + 4 + 3 = 18)
  for (const [u, v] of [
    [1, 0],
    [2, 3],
    [4, 6],
  ] as const) {
    add({
      procedureId: 'linear-regression',
      hypothesisType: 'inequality',
      titleEn: `Multiple Linear Regression Non-Central F (${u} Tested Predictor${u > 1 ? 's' : ''}, ${v} Covariates)`,
      titleZh: `多重线性回归精确非中心 F 检验（检验 ${u} 个预测变量，控制 ${v} 个协变量）`,
      presetParams: { uPredictors: u, vCovariates: v },
    });
  }

  for (const pt of ['continuous', 'binary'] as const) {
    for (const r2 of [0, 0.25]) {
      add({
        procedureId: 'logistic-regression',
        hypothesisType: 'inequality',
        titleEn: `Multivariable Logistic Regression — Hsieh (${pt === 'continuous' ? 'Continuous' : 'Binary'} X, Covariate R² = ${r2})`,
        titleZh: `多因素 Logistic 回归（${pt === 'continuous' ? '连续预测变量' : '二分类暴露变量'}，协变量 R² = ${r2}）`,
        presetParams: { predictorType: pt, r2Other: r2 },
      });
      add({
        procedureId: 'cox-regression',
        hypothesisType: 'inequality',
        titleEn: `Multivariable Cox PH Regression — Hsieh & Lavori (SD(X) = ${pt === 'continuous' ? '1.0' : '0.5'}, Covariate R² = ${r2})`,
        titleZh: `多因素 Cox 比例风险回归（SD(X) = ${pt === 'continuous' ? '1.0' : '0.5'}，协变量 R² = ${r2}）`,
        presetParams: { sdX: pt === 'continuous' ? 1.0 : 0.5, r2Other: r2 },
      });
    }
  }

  for (const tm of [
    { m: 'joint_significance', en: 'Joint-Significance Test', zh: '联合显著性检验' },
    { m: 'sobel', en: 'Sobel Delta-Method Test', zh: 'Sobel 一阶 Delta 检验' },
  ]) {
    for (const [val, tagEn, tagZh] of [
      [0.26, 'Small-to-Medium Paths (a=b=0.26)', '中小路径 (a=b=0.26)'],
      [0.39, 'Medium Paths (a=b=0.39)', '中等路径 (a=b=0.39)'],
    ] as const) {
      add({
        procedureId: 'mediation-indirect-effect',
        hypothesisType: 'inequality',
        titleEn: `Mediation Indirect Path (a·b) — ${tm.en} — ${tagEn}`,
        titleZh: `中介效应间接路径 (a·b) — ${tm.zh} — ${tagZh}`,
        presetParams: { testMethod: tm.m, pathA: val, pathB: val },
      });
    }
  }

  for (const [p1, muDiff] of [
    [0.7, 0.4],
    [0.75, 0.5],
    [0.8, 0.6],
  ] as const) {
    add({
      procedureId: 'two-part-semicontinuous',
      hypothesisType: 'inequality',
      titleEn: `Zero-Inflated Two-Part Semicontinuous Model (Non-Zero Rate ${p1} vs 0.55, Δμ+ = ${muDiff})`,
      titleZh: `零膨胀半连续两部分模型（非零比例 ${p1} vs 0.55，非零均值差 Δμ+ = ${muDiff}）`,
      presetParams: { posProp1: p1, posProp2: 0.55, posMean1: Number((4.0 + muDiff).toFixed(2)), posMean2: 4.0 },
    });
  }

  // Domain 8: Diagnostic Accuracy, ROC & Agreement (7 * 3 = 21)
  for (const a0 of [0.5, 0.7, 0.8]) {
    add({
      procedureId: 'roc-auc',
      hypothesisType: 'inequality',
      titleEn: `ROC Curve AUC Diagnostic Test (Null AUC0 = ${a0} vs Expected AUC1 = ${Number(Math.min(0.92, a0 + 0.12).toFixed(2))})`,
      titleZh: `诊断试验 ROC AUC 检验（原假设 AUC0 = ${a0} vs 预期 AUC1 = ${Number(Math.min(0.92, a0 + 0.12).toFixed(2))}）`,
      presetParams: { auc0: a0, auc1: Number(Math.min(0.92, a0 + 0.12).toFixed(2)), allocationRatio: 1 },
    });
  }

  for (const prev of [0.1, 0.2, 0.35]) {
    add({
      procedureId: 'diagnostic-sensitivity-specificity',
      hypothesisType: 'superiority',
      titleEn: `Prevalence-Adjusted Joint Diagnostic Sensitivity & Specificity (Prevalence = ${(prev * 100).toFixed(0)}%)`,
      titleZh: `纳入患病率的诊断灵敏度与特异度联合检验（目标人群患病率 = ${(prev * 100).toFixed(0)}%）`,
      presetParams: { prevalence: prev, se0: 0.78, se1: 0.9, sp0: 0.8, sp1: 0.9 },
    });
  }

  for (const delta of [2.0, 2.5, 3.0]) {
    add({
      procedureId: 'bland-altman',
      hypothesisType: 'equivalence',
      titleEn: `Bland-Altman Limits of Agreement Method Comparison (Allowable Bound ±${delta.toFixed(1)})`,
      titleZh: `Bland-Altman 测量一致性界限检验（最大允许误差界限 ±${delta.toFixed(1)}）`,
      presetParams: { maxAllowableDiff: delta },
    });
  }

  for (const r0 of [0, 0.3, 0.5]) {
    add({
      procedureId: 'pearson-correlation',
      hypothesisType: 'inequality',
      titleEn: `Pearson Correlation Fisher-z Test (Null ρ0 = ${r0} vs ρ1 = ${Number((r0 + 0.25).toFixed(2))})`,
      titleZh: `Pearson 相关系数 Fisher-z 检验（原假设 ρ0 = ${r0} vs ρ1 = ${Number((r0 + 0.25).toFixed(2))}）`,
      presetParams: { rho0: r0, rho1: Number((r0 + 0.25).toFixed(2)) },
    });
  }

  for (const k of [2, 3, 4]) {
    add({
      procedureId: 'icc-agreement',
      hypothesisType: 'superiority',
      titleEn: `Intraclass Correlation (ICC) Exact F Reliability Study (k = ${k} Replicates / Raters)`,
      titleZh: `组内相关系数（ICC）精确 F 信度设计（k = ${k} 次重复测量/评价者）`,
      presetParams: { kRaters: k },
    });
  }

  for (const [k0, prev] of [
    [0.4, 0.3],
    [0.5, 0.5],
    [0.6, 0.4],
  ] as const) {
    add({
      procedureId: 'cohen-kappa-agreement',
      hypothesisType: 'superiority',
      titleEn: `Cohen's Kappa Inter-Rater Agreement Test (Null κ0 = ${k0} vs κ1 = ${Number((k0 + 0.2).toFixed(2))}, π = ${prev})`,
      titleZh: `Cohen's Kappa 评价者间一致性检验（κ0 = ${k0} vs κ1 = ${Number((k0 + 0.2).toFixed(2))}，阳性率 π = ${prev}）`,
      presetParams: { kappa0: k0, kappa1: Number((k0 + 0.2).toFixed(2)), traitPrevalence: prev },
    });
  }

  for (const kItems of [5, 10, 20]) {
    add({
      procedureId: 'cronbach-alpha',
      hypothesisType: 'superiority',
      titleEn: `Cronbach's Alpha Internal Consistency Test (k = ${kItems} Scale Items)`,
      titleZh: `量表内部一致性 Cronbach's α 检验（k = ${kItems} 个量表条目）`,
      presetParams: { kItems },
    });
  }

  // Domain 9: Precision, Reference Intervals & Safety Surveillance (6 + 8 + 5 = 19)
  for (const tol of [0, 0.8, 0.9]) {
    add({
      procedureId: 'confidence-intervals-precision',
      hypothesisType: 'estimation',
      titleEn: `95% Confidence Interval Precision for One Mean (${tol === 0 ? 'Expected Half-Width' : `Coverage Prob = ${tol}`})`,
      titleZh: `单总体均值 95% 置信区间精度设计（${tol === 0 ? '期望半宽' : `宽度覆盖概率 = ${tol}`}）`,
      presetParams: { ciTargetType: 'one_mean', confidenceLevel: 0.95, toleranceProb: tol },
    });
  }
  for (const pEst of [0.15, 0.3, 0.5]) {
    add({
      procedureId: 'confidence-intervals-precision',
      hypothesisType: 'estimation',
      titleEn: `95% Wilson Score Confidence Interval Precision for One Proportion (p = ${pEst}, Half-Width ±0.05)`,
      titleZh: `单比例 95% Wilson 置信区间精度设计（预期率 p = ${pEst}，半宽 ±0.05）`,
      presetParams: { ciTargetType: 'one_proportion', confidenceLevel: 0.95, propEst: pEst, halfWidth: 0.05 },
    });
  }

  for (const covP of [0.95, 0.99]) {
    add({
      procedureId: 'intervals-tolerance-exponential-pilot',
      hypothesisType: 'estimation',
      titleEn: `Wilks Distribution-Free Reference Interval (${(covP * 100).toFixed(0)}% Content, 95% Confidence)`,
      titleZh: `Wilks 无分布假设非参数参考值范围（${(covP * 100).toFixed(0)}% 覆盖率，95% 置信水平）`,
      presetParams: { intervalMode: 'nonparametric_wilks', coverageProp: covP, trimOrderR: 1, power: 0.95 },
    });
  }
  for (const covP of [0.9, 0.95]) {
    add({
      procedureId: 'intervals-tolerance-exponential-pilot',
      hypothesisType: 'estimation',
      titleEn: `Howe Normal Parametric Tolerance Interval (Coverage P = ${covP}, 95% Confidence)`,
      titleZh: `Howe 正态参数容忍区间（总体覆盖率 P = ${covP}，95% 置信水平）`,
      presetParams: { intervalMode: 'normal_tolerance', coverageProp: covP, alpha: 0.05, power: 0.8 },
    });
  }
  for (const fProp of [0.5, 1.0]) {
    add({
      procedureId: 'intervals-tolerance-exponential-pilot',
      hypothesisType: 'estimation',
      titleEn: `Exponential Mean Lifetime Exact χ² Confidence Interval (Uncensored Event Fraction = ${(fProp * 100).toFixed(0)}%)`,
      titleZh: `指数分布平均寿命精确 χ² 置信区间（无删失事件占比 = ${(fProp * 100).toFixed(0)}%）`,
      presetParams: { intervalMode: 'exponential_lifetime', failureProp: fProp, expRelHalfWidth: 0.25, power: 0.8 },
    });
  }
  for (const dMain of [0.2, 0.5]) {
    add({
      procedureId: 'intervals-tolerance-exponential-pilot',
      hypothesisType: 'estimation',
      titleEn: `Pilot Study Sample Size for Variance Upper-Bound Planning (Target Main-Trial d = ${dMain})`,
      titleZh: `先导预试验标准差上界规划样本量（主试验目标效应 d = ${dMain}）`,
      presetParams: { intervalMode: 'pilot_variance_bound', pilotSdTol: 0.2, mainEffectD: dMain, power: 0.8 },
    });
  }

  for (const s1 of [13, 15]) {
    add({
      procedureId: 'variance-and-rare-events',
      hypothesisType: 'inequality',
      titleEn: `Exact Chi-Square Test for One Variance (H0: σ0 = 10 vs σ1 = ${s1})`,
      titleZh: `单总体标准差精确 χ² 检验（H0: σ0 = 10 vs σ1 = ${s1}）`,
      presetParams: { subMode: 'one_variance', sd0: 10, sd1: s1 },
    });
  }
  for (const inc of [0.01, 0.001, 0.0005]) {
    add({
      procedureId: 'variance-and-rare-events',
      hypothesisType: 'estimation',
      titleEn: `Post-Marketing Rare Adverse Event Detection Cohort (True Incidence p = ${inc})`,
      titleZh: `上市后罕见不良事件检出队列规模（真实发生率 p = ${inc}）`,
      presetParams: { subMode: 'rare_event', rareIncidence: inc, power: 0.95 },
    });
  }

  // Domain 1: Multi-Omics & Statistical Genetics (3 + 6*6 = 39 presets)
  for (const mGenes of [4000, 10000, 20000]) {
    add({
      procedureId: 'microarray-rnaseq-fdr',
      hypothesisType: 'inequality',
      titleEn: `Microarray / Normalized Omics Differential Expression with FDR = 5% (${mGenes} Features)`,
      titleZh: `微阵列 / 归一化组学差异表达样本量（检验 ${mGenes} 个特征，控制 FDR = 5%）`,
      presetParams: { totalGenes: mGenes, deGenes: Math.round(mGenes * 0.01), alpha: 0.05 },
    });
  }

  type OmicsPresetSpec = {
    titleEn: string;
    titleZh: string;
    params: Record<string, string | number>;
  };

  // 1a. Bulk RNA-Seq Negative Binomial (6 presets)
  for (const preset of [
    {
      titleEn: 'Bulk RNA-Seq NB Count DE — Human Tissue Cohort (Depth = 20, CV = 0.40, FC = 2.0, RNASeqPower)',
      titleZh: 'Bulk RNA-Seq 负二项差异表达 — 人类组织队列（深度 20x, CV = 0.40, FC = 2.0, RNASeqPower）',
      params: { testScale: 'hart_single', readDepth: 20, cvBio1: 0.4, foldChange: 2.0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Bulk RNA-Seq NB Count DE — Moderate 1.5-Fold Effect in Human Cohort (Depth = 20, CV = 0.40)',
      titleZh: 'Bulk RNA-Seq 负二项差异表达 — 人类队列温和 1.5 倍变化（深度 20x, CV = 0.40）',
      params: { testScale: 'hart_single', readDepth: 20, cvBio1: 0.4, foldChange: 1.5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Bulk RNA-Seq NB Count DE — Inbred Mouse / Isogenic Cell Line (Depth = 30, CV = 0.15, FC = 1.5)',
      titleZh: 'Bulk RNA-Seq 负二项差异表达 — 近交系小鼠 / 同基因细胞系（深度 30x, CV = 0.15, FC = 1.5）',
      params: { testScale: 'hart_single', readDepth: 30, cvBio1: 0.15, foldChange: 1.5, alpha: 0.01, power: 0.9 },
    },
    {
      titleEn: 'Bulk RNA-Seq NB Count DE — Heterogeneous Clinical Biopsy (Depth = 50, CV = 0.60, FC = 2.0)',
      titleZh: 'Bulk RNA-Seq 负二项差异表达 — 高异质性临床穿刺活检（深度 50x, CV = 0.60, FC = 2.0）',
      params: { testScale: 'hart_single', readDepth: 50, cvBio1: 0.6, foldChange: 2.0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Bulk RNA-Seq Transcriptome-Wide BH-FDR = 5% (15,000 Genes, 300 True DEGs, FC = 2.0, CV = 0.40)',
      titleZh: 'Bulk RNA-Seq 全转录组 BH-FDR = 5% 控制（15,000 基因, 300 差异基因, FC = 2.0, CV = 0.40）',
      params: { testScale: 'nb_bh_fdr', totalGenes: 15000, deGenes: 300, readDepth: 25, cvBio1: 0.4, foldChange: 2.0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Bulk RNA-Seq Transcriptome-Wide BH-FDR = 5% — Low-Abundance Transcripts (Depth = 8, FC = 2.0, CV = 0.35)',
      titleZh: 'Bulk RNA-Seq 全转录组 BH-FDR = 5% — 低丰度非编码/转录本（深度 8x, FC = 2.0, CV = 0.35）',
      params: { testScale: 'nb_bh_fdr', totalGenes: 18000, deGenes: 250, readDepth: 8, cvBio1: 0.35, foldChange: 2.0, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'rnaseq-nb-de',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1b. Single-Cell RNA-Seq Multi-Donor Pseudobulk & Budget Optimizer (6 presets)
  for (const preset of [
    {
      titleEn: 'scRNA-Seq Multi-Donor Pseudobulk — Major Immune Lineage (π = 15%, 4,000 Cells/Donor, FC = 1.6)',
      titleZh: 'scRNA-Seq 多供体 Pseudobulk — 主要免疫细胞亚群（占比 15%, 4,000 细胞/供体, FC = 1.6）',
      params: { cellsPerDonor: 4000, cellTypeFreq: 0.15, readsPerCell: 25000, foldChange: 1.6, cvDonorBio: 0.35, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'scRNA-Seq Multi-Donor Pseudobulk — Intermediate Subcluster (π = 8%, 5,000 Cells/Donor, FC = 1.75)',
      titleZh: 'scRNA-Seq 多供体 Pseudobulk — 中等丰度功能亚群（占比 8%, 5,000 细胞/供体, FC = 1.75）',
      params: { cellsPerDonor: 5000, cellTypeFreq: 0.08, readsPerCell: 25000, foldChange: 1.75, cvDonorBio: 0.35, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'scRNA-Seq Multi-Donor Pseudobulk — Rare Cell Population (π = 2%, 10,000 Cells/Donor, FC = 2.0)',
      titleZh: 'scRNA-Seq 多供体 Pseudobulk — 罕见细胞亚群设计（占比 2%, 10,000 细胞/供体, FC = 2.0）',
      params: { cellsPerDonor: 10000, cellTypeFreq: 0.02, readsPerCell: 30000, foldChange: 2.0, cvDonorBio: 0.4, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'scRNA-Seq Multiplexed Cohort — Shallow Sequencing High Cell Count (8,000 Cells/Donor, 15k Reads/Cell)',
      titleZh: 'scRNA-Seq 混样大队列 — 浅测序高捕获细胞策略（8,000 细胞/供体, 15k reads/cell）',
      params: { cellsPerDonor: 8000, cellTypeFreq: 0.1, readsPerCell: 15000, foldChange: 1.5, cvDonorBio: 0.35, libCostUsd: 300, power: 0.8 },
    },
    {
      titleEn: 'scRNA-Seq Tumor Microenvironment Cohort — High Inter-Patient Heterogeneity (CV = 0.55, FC = 2.2)',
      titleZh: 'scRNA-Seq 肿瘤微环境患者队列 — 高患者间异质性（供体 CV = 0.55, FC = 2.2）',
      params: { cellsPerDonor: 6000, cellTypeFreq: 0.12, readsPerCell: 30000, foldChange: 2.2, cvDonorBio: 0.55, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'scRNA-Seq Organoid / Perturbation Perturb-Seq Pseudobulk (Low Donor CV = 0.20, FC = 1.4)',
      titleZh: 'scRNA-Seq 类器官 / 基因扰动 Pseudobulk 设计（低生物学变异 CV = 0.20, FC = 1.4）',
      params: { cellsPerDonor: 4000, cellTypeFreq: 0.2, readsPerCell: 25000, foldChange: 1.4, cvDonorBio: 0.2, alpha: 0.05, power: 0.85 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'scrnaseq-pseudobulk-design',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1c. GWAS Single-Variant Case-Control & Quantitative Trait (6 presets)
  for (const preset of [
    {
      titleEn: 'GWAS Case-Control Trend Test — Common Variant (RAF = 0.25, GRR = 1.25, α = 5×10⁻⁸, 1:1)',
      titleZh: 'GWAS 病例对照趋势检验 — 常见易感位点（RAF = 0.25, GRR = 1.25, α = 5×10⁻⁸, 1:1）',
      params: { traitMode: 'case_control_trend', riskAlleleFreqPa: 0.25, prevalencePd: 0.05, geneticModel: 'multiplicative', rrAa: 1.25, alpha: 5e-8, allocationRatio: 1, power: 0.8 },
    },
    {
      titleEn: 'GWAS Case-Control Trend Test — Low-Frequency Variant in Biobank 1:4 Controls (RAF = 0.03, GRR = 1.60)',
      titleZh: 'GWAS 病例对照趋势检验 — 生物样本库 1:4 对照低频变异（RAF = 0.03, GRR = 1.60, α = 5×10⁻⁸）',
      params: { traitMode: 'case_control_trend', riskAlleleFreqPa: 0.03, prevalencePd: 0.02, geneticModel: 'multiplicative', rrAa: 1.6, alpha: 5e-8, allocationRatio: 4, power: 0.8 },
    },
    {
      titleEn: "GWAS Tag-SNP Indirect Association with Incomplete LD (p_A = 0.05, Tag p_B = 0.06, D' = 0.90, GPC)",
      titleZh: "GWAS 标签 SNP 不完全连锁关联（致病 p_A = 0.05, 标签 p_B = 0.06, D' = 0.90, 对标 GPC）",
      params: { traitMode: 'case_control_trend', riskAlleleFreqPa: 0.05, prevalencePd: 0.1, geneticModel: 'general', rrAa: 1.414, rrAA: 2.0, markerFreqPb: 0.06, ldDprime: 0.9, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'GWAS Recessive Disease Architecture (RAF = 0.15, Homozygous RR_AA = 2.20, α = 5×10⁻⁸)',
      titleZh: 'GWAS 隐性遗传疾病风险模型（RAF = 0.15, 纯合相对风险 RR_AA = 2.20, α = 5×10⁻⁸）',
      params: { traitMode: 'case_control_trend', riskAlleleFreqPa: 0.15, prevalencePd: 0.03, geneticModel: 'recessive', rrAA: 2.2, alpha: 5e-8, power: 0.8 },
    },
    {
      titleEn: 'Quantitative Trait GWAS — Polygenic Locus Explaining h² = 0.5% Variance (α = 5×10⁻⁸)',
      titleZh: '数量性状 GWAS — 解释 0.5% 表型方差的多基因位点（h² = 0.005, α = 5×10⁻⁸）',
      params: { traitMode: 'quantitative_qtl', snpHeritabilityH2: 0.005, ldR2: 0.9, alpha: 5e-8, power: 0.8 },
    },
    {
      titleEn: 'Molecular cis-eQTL / pQTL Mapping Cohort (Locus h² = 4%, Imputation r² = 0.95, α = 1×10⁻⁶)',
      titleZh: '分子 cis-eQTL / 蛋白组 pQTL 定位队列（顺式遗传度 h² = 4%, 插补 r² = 0.95, α = 1×10⁻⁶）',
      params: { traitMode: 'quantitative_qtl', snpHeritabilityH2: 0.04, ldR2: 0.95, alpha: 1e-6, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'gwas-association-power',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1d. Sequencing Rare-Variant Region Burden & SKAT (6 presets)
  for (const preset of [
    {
      titleEn: 'Exome-Wide Gene SKAT — Missense + LoF Mask with Bidirectional Effects (J = 30, π_c = 40%, π_- = 20%)',
      titleZh: '全外显子组基因 SKAT — 双向效应错义+功能丧失掩码（J = 30, 致病占比 40%, 反向 20%, α = 2.5×10⁻⁶）',
      params: { regionTest: 'skat', numVariants: 30, meanMaf: 0.0015, causalFraction: 0.4, protectiveFraction: 0.2, betaPerAllele: 0.75, alpha: 2.5e-6, power: 0.8 },
    },
    {
      titleEn: 'Exome-Wide Gene SKAT — Balanced Protective/Deleterious Regulatory Region (J = 40, π_- = 50%)',
      titleZh: '全外显子/全基因组调控区 SKAT — 50%:50% 双向增益/减益罕见变异（J = 40, α = 2.5×10⁻⁶）',
      params: { regionTest: 'skat', numVariants: 40, meanMaf: 0.002, causalFraction: 0.35, protectiveFraction: 0.5, betaPerAllele: 0.8, alpha: 2.5e-6, power: 0.8 },
    },
    {
      titleEn: 'Exome-Wide Strict pLoF Burden Collapsing — Unidirectional Loss-of-Function (J = 15, π_c = 80%, π_- = 0%)',
      titleZh: '全外显子严格 pLoF 单向基因负担 Burden 检验（J = 15, 致病占比 80%, 纯同向, α = 2.5×10⁻⁶）',
      params: { regionTest: 'burden', numVariants: 15, meanMaf: 0.0005, causalFraction: 0.8, protectiveFraction: 0, betaPerAllele: 1.1, alpha: 2.5e-6, power: 0.8 },
    },
    {
      titleEn: 'Ultra-Rare Singleton/Doubleton WES Burden Cohort (MAF = 0.01%, J = 25, |β| = 1.25)',
      titleZh: '超罕见变异 WES 基因负担聚合队列（平均 MAF = 0.01%, J = 25, |β| = 1.25, α = 2.5×10⁻⁶）',
      params: { regionTest: 'burden', numVariants: 25, meanMaf: 0.0001, causalFraction: 0.7, protectiveFraction: 0, betaPerAllele: 1.25, alpha: 2.5e-6, power: 0.8 },
    },
    {
      titleEn: 'Targeted Candidate Gene Panel SKAT Validation (50 Genes Bonferroni α = 0.001, J = 20)',
      titleZh: '靶向候选基因测序 Panel SKAT 验证（50 基因校正 α = 0.001, J = 20）',
      params: { regionTest: 'skat', numVariants: 20, meanMaf: 0.002, causalFraction: 0.4, protectiveFraction: 0.25, betaPerAllele: 0.65, alpha: 0.001, power: 0.8 },
    },
    {
      titleEn: 'Targeted Candidate Gene Burden Replication (Single Gene α = 0.05, J = 12, pLoF |β| = 0.90)',
      titleZh: '单个候选致病基因罕见变异 Burden 独立验证（α = 0.05, J = 12, |β| = 0.90）',
      params: { regionTest: 'burden', numVariants: 12, meanMaf: 0.001, causalFraction: 0.75, protectiveFraction: 0, betaPerAllele: 0.9, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'rare-variant-burden-skat',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1e. Mendelian Randomization Causal IV Power (6 presets)
  for (const preset of [
    {
      titleEn: 'Two-Sample Binary MR — Polygenic Instrument R² = 2.0%, Causal OR = 1.30 (1:1 Case-Control, Burgess)',
      titleZh: '两样本二分类结局 MR — 多基因工具解释方差 R² = 2.0%, 因果 OR = 1.30（1:1 病例对照, Burgess）',
      params: { outcomeScale: 'binary_burgess', r2InstrumentXz: 0.02, numInstrumentsK: 25, orPerSdExposure: 1.3, caseFractionK: 0.5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Biobank Cohort Binary MR — Low Case Fraction K = 8%, Instrument R² = 3.5%, Causal OR = 1.25',
      titleZh: '生物样本库自然人群二分类 MR — 病例占比 K = 8%, 工具 R² = 3.5%, 因果 OR = 1.25',
      params: { outcomeScale: 'binary_burgess', r2InstrumentXz: 0.035, numInstrumentsK: 40, orPerSdExposure: 1.25, caseFractionK: 0.08, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Drug-Target cis-pQTL Binary MR — Single/Cis Instrument R² = 1.0%, OR = 1.35 (mRnd Linear Scale)',
      titleZh: '药物靶点顺式蛋白 cis-pQTL 孟德尔随机化 — 顺式工具 R² = 1.0%, OR = 1.35（mRnd 线性尺度）',
      params: { outcomeScale: 'binary_mrnd_linear', r2InstrumentXz: 0.01, numInstrumentsK: 3, orPerSdExposure: 1.35, caseFractionK: 0.3, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'One-Sample 2SLS Continuous MR — FTO → BMI → Blood Pressure with Confounding (Brion 2013 mRnd)',
      titleZh: '单样本连续结局 2SLS MR — FTO → BMI → 血压（含观测混杂校正, Brion 2013 mRnd 经典算例）',
      params: { outcomeScale: 'continuous_2sls', r2InstrumentXz: 0.01, numInstrumentsK: 1, betaCausalYx: 1.3, betaObsOls: 1.41, varExposureX: 1.0, varOutcomeY: 116.64, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Continuous Biomarker MR — Strong Polygenic Score R² = 5.0%, Standardized Causal Slope β = 0.15 SD',
      titleZh: '连续生物标志物 MR — 强多基因评分 R² = 5.0%, 标准化因果效应 β = 0.15 SD',
      params: { outcomeScale: 'continuous_2sls', r2InstrumentXz: 0.05, numInstrumentsK: 60, betaCausalYx: 0.15, betaObsOls: 0.15, varExposureX: 1.0, varOutcomeY: 1.0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Phenome-Wide MR Screen (50 Outcomes Bonferroni α = 0.001, R² = 2.5%, Causal OR = 1.35)',
      titleZh: '全表型组多结局 MR 筛查（50 结局 Bonferroni α = 0.001, 工具 R² = 2.5%, OR = 1.35）',
      params: { outcomeScale: 'binary_burgess', r2InstrumentXz: 0.025, numInstrumentsK: 30, orPerSdExposure: 1.35, caseFractionK: 0.25, alpha: 0.001, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'mendelian-randomization-mrnd',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1f. Microbiome & Spatial Omics PERMANOVA & Dirichlet-Multinomial (6 presets)
  for (const preset of [
    {
      titleEn: '16S / Metagenomic Case-Control Beta-Diversity PERMANOVA — Moderate Community Shift (ω² = 0.05)',
      titleZh: '16S / 宏基因组病例对照 β 多样性 PERMANOVA — 中等菌群结构偏移（ω² = 0.05, Kelly 2015）',
      params: { communityModel: 'permanova_omega2', numGroups: 2, omega2: 0.05, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Microbiome Subtle Clinical / Dietary Intervention PERMANOVA (ω² = 0.02, 2 Groups)',
      titleZh: '临床疾病或膳食微调温和菌群效应 PERMANOVA（ω² = 0.02, 两组对照）',
      params: { communityModel: 'permanova_omega2', numGroups: 2, omega2: 0.02, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Multi-Arm Antibiotic / Spatial Tissue Niche PERMANOVA (G = 3 Groups, Strong ω² = 0.12)',
      titleZh: '三组干预 / 空间转录组组织生态位分区 PERMANOVA（G = 3 组, 强效应 ω² = 0.12）',
      params: { communityModel: 'permanova_omega2', numGroups: 3, omega2: 0.12, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: 'Gut Stool Taxonomic Dirichlet-Multinomial Test (K = 12 Genera, θ = 0.03, 15k Reads, La Rosa HMP)',
      titleZh: '肠道菌群分类计数 Dirichlet-Multinomial 检验（12 优势菌属, 过度离散 θ = 0.03, 15k reads）',
      params: { communityModel: 'dirichlet_multinomial', numTaxa: 12, readsPerSample: 15000, thetaOverdisp: 0.03, phiTaxaSq: 0.04, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Oral / Mucosal Microbiome Dirichlet-Multinomial Test (Lower Overdispersion θ = 0.015, K = 10 Taxa)',
      titleZh: '口腔 / 黏膜微生物组 Dirichlet-Multinomial 检验（较低离散 θ = 0.015, 10 个核心菌属）',
      params: { communityModel: 'dirichlet_multinomial', numTaxa: 10, readsPerSample: 20000, thetaOverdisp: 0.015, phiTaxaSq: 0.03, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Spatial Transcriptomics Cell-Niche Composition Dirichlet-Multinomial (K = 8 Niches, θ = 0.02, Φ² = 0.06)',
      titleZh: '空间转录组细胞邻域生态位组成比较 Dirichlet-Multinomial（8 类空间邻域, θ = 0.02, Φ² = 0.06）',
      params: { communityModel: 'dirichlet_multinomial', numTaxa: 8, readsPerSample: 5000, thetaOverdisp: 0.02, phiTaxaSq: 0.06, alpha: 0.05, power: 0.85 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'microbiome-permanova-dmm',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // Domain 11: Meta-Analysis, Statistical QC & Experimental DOE (3 + 4 + 4 + 4 = 15)
  for (const i2 of [0, 0.25, 0.5]) {
    add({
      procedureId: 'meta-analysis',
      hypothesisType: 'inequality',
      titleEn: `Meta-Analysis Statistical Power (${i2 === 0 ? 'Fixed-Effects I² = 0%' : `Random-Effects I² = ${i2 * 100}%`})`,
      titleZh: `Meta 荟萃分析统计把握度（${i2 === 0 ? '固定效应 I² = 0%' : `随机效应异质性 I² = ${i2 * 100}%`}）`,
      presetParams: { heterogeneityI2: i2 },
    });
  }

  for (const dist of [
    { d: 'lognormal', p: 0.6, en: 'Log-Normal(σ = 0.6)', zh: '对数正态分布 (σ = 0.6)' },
    { d: 'exponential', p: 1.0, en: 'Exponential(1)', zh: '指数分布 (λ = 1)' },
    { d: 'student_t', p: 4, en: 'Heavy-Tailed Student-t(df = 4)', zh: '厚尾 Student-t(df = 4)' },
    { d: 'uniform', p: 1.0, en: 'Light-Tailed Uniform(0, 1)', zh: '均匀分布 Uniform(0, 1)' },
  ]) {
    add({
      procedureId: 'normality-tests-simulation',
      hypothesisType: 'inequality',
      titleEn: `Monte Carlo Omnibus Normality Test Power vs ${dist.en}`,
      titleZh: `蒙特卡洛正态性偏度-峰度检验把握度（备择 ${dist.zh}）`,
      presetParams: { altDistribution: dist.d, distParam: dist.p },
    });
  }

  for (const idx of ['cpk', 'cp'] as const) {
    for (const c1 of [1.67, 2.0]) {
      add({
        procedureId: 'quality-control-cpk',
        hypothesisType: 'superiority',
        titleEn: `Process Capability ${idx.toUpperCase()} Test (Benchmark 1.33 vs True ${idx.toUpperCase()} = ${c1})`,
        titleZh: `过程能力指数 ${idx.toUpperCase()} 达标检验（基准 1.33 vs 真实 ${idx.toUpperCase()} = ${c1}）`,
        presetParams: { indexType: idx, c0Benchmark: 1.33, c1True: c1 },
      });
    }
  }

  for (const [kFac, fracP, labelEn, labelZh] of [
    [2, 0, '2^2 Full Factorial', '2^2 全析因'],
    [3, 0, '2^3 Full Factorial', '2^3 全析因'],
    [4, 0, '2^4 Full Factorial', '2^4 全析因'],
    [5, 1, '2^(5-1) Fractional Factorial', '2^(5-1) 部分析因'],
  ] as const) {
    add({
      procedureId: 'doe-factorial-and-randomization',
      hypothesisType: 'inequality',
      titleEn: `${labelEn} Design of Experiments Non-Central F-Test (f = 0.25)`,
      titleZh: `${labelZh}实验设计非中心 F 检验（效应量 f = 0.25）`,
      presetParams: { numFactors: kFac, fractionP: fracP, cohenF: 0.25, centerPoints: fracP > 0 ? 4 : 0 },
    });
  }

  return entries;
}

export const DESIGN_PRESETS: DesignPresetEntry[] = buildDesignPresets();
