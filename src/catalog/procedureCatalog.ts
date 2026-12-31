import { ADVANCED_CLINICAL_PROCEDURES } from '../engine/procedures/advancedClinicalProcedures';
import { ADVANCED_OMICS_PROCEDURES } from '../engine/procedures/advancedOmicsProcedures';
import { MEANS_PROCEDURES } from '../engine/procedures/meansProcedures';
import { MODERN_TRIALS_CAUSAL_PROCEDURES } from '../engine/procedures/modernTrialsAndCausalProcedures';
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
  ...ADVANCED_OMICS_PROCEDURES,
  ...MEANS_PROCEDURES,
  ...PROPORTIONS_PROCEDURES,
  ...SURVIVAL_RATES_PROCEDURES,
  ...REGRESSION_DIAGNOSTIC_PROCEDURES,
  ...ADVANCED_CLINICAL_PROCEDURES,
  ...SPECIALIZED_PROCEDURES,
  ...WAVE2_PROCEDURES,
  ...WAVE3_PROCEDURES,
  ...WAVE4_PROCEDURES,
  ...MODERN_TRIALS_CAUSAL_PROCEDURES,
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
    groupEn: 'RNA-Seq, scRNA, Spatial, Proteomics, EWAS, GWAS/SKAT, GREML/PRS, CRISPR & Microbiome',
    groupZh: '转录组、单细胞/空间、蛋白代谢组、EWAS、GWAS/SKAT、遗传度/PRS、CRISPR 与微生物组',
    descriptionEn:
      'Negative Binomial bulk RNA-seq (RNASeqPower & BH-FDR), multi-donor scRNA-seq pseudobulk (scPower), spatial FOV & SCOPIT rare-cell discovery, MSstats DIA/TMT proteomics & metabolomics, EPICv2/450K EWAS methylation, GWAS LD trend & QTL (GPC), WES/WGS Burden & SKAT, GCTA-GREML SNP-heritability & PRS (AVENGEME), Mendelian Randomization (mRnd/Burgess), MAGeCK/Perturb-seq CRISPR screens, and microbiome PERMANOVA & Dirichlet-Multinomial.',
    descriptionZh:
      'Bulk RNA-Seq 负二项（RNASeqPower & BH-FDR）、多供体 scRNA-Seq Pseudobulk（scPower）、空间组学 FOV 与 SCOPIT 稀有细胞捕获、MSstats 定量蛋白代谢组、EPICv2/450K 甲基化 EWAS、GWAS 趋势与 QTL、罕见变异 Burden & SKAT、GCTA-GREML 遗传度与 PRS、孟德尔随机化、CRISPR/Perturb-seq 功能筛选及微生物组 PERMANOVA 与 Dirichlet-Multinomial。',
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
    groupEn: 'Binary, Matched & Ordinal Outcomes',
    groupZh: '二分类、匹配病例对照与有序分类结局',
    descriptionEn:
      'Exact binomial and normal Z single-proportion tests, McNemar paired binary, two independent proportions (Farrington-Manning, Pooled/Unpooled Z, Yates), chi-square contingency, stratified CMH, Whitehead proportional-odds ordinal scales (mRS), and Dupont 1:M matched case-control studies.',
    descriptionZh:
      '单组率精确二项与正态检验、配对 McNemar、两独立比例（Farrington-Manning 似然得分法等）、多组卡方、分层 CMH、Whitehead 有序多分类比例优势比（卒中 mRS 量表）及 Dupont 1:M 匹配病例对照研究。',
  },
  {
    id: 'domain-survival-rates',
    order: 4,
    nameEn: 'Survival, Event Rates & Hierarchical Composites',
    nameZh: '生存时间、事件率与复合终点',
    groupEn: 'PH/Non-PH Survival, Competing Risks, Cure & Counts',
    groupZh: '比例/非比例风险生存、竞争风险、治愈模型与复合终点',
    descriptionEn:
      'Logrank/Cox survival, Restricted Mean Survival Time (ΔRMST) under delayed immuno-oncology separation, PH mixture cure-rate models (NPHMC), Fine-Gray competing risks (sHR), Poisson & negative binomial event rates, win-ratio prioritized composites, and co-primary endpoints.',
    descriptionZh:
      'Logrank/Cox 生存、免疫延迟起效限制性平均生存时间（ΔRMST）、长期治愈混合生存模型（NPHMC）、Fine-Gray 竞争风险（sHR）、泊松发生率与疫苗效力、负二项复发计数、Win-Ratio 胜率比及共同主要终点。',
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
    groupEn: 'Two-Stage Phase II, Interim, Platform & Bayesian Trials',
    groupZh: 'Simon 两阶段、期中监控、平台试验与贝叶斯决策',
    descriptionEn:
      "Simon's two-stage Phase II exact Optimal/Minimax/Admissible designs, Lan-DeMets group-sequential boundaries, conditional power & SSR, MAMS platform trials, Bayesian assurance, conjugate posterior / Phase I CRM dose-finding, and MRCT regional consistency.",
    descriptionZh:
      'Simon 两阶段 II 期精确 Optimal/Minimax 设计、Lan-DeMets 成组序贯边界、条件把握度与样本量重估、MAMS 多臂多阶段平台设计、贝叶斯 Assurance、CRM 剂量探索及国际多中心区域一致性。',
  },
  {
    id: 'domain-clustered-longitudinal',
    order: 7,
    nameEn: 'Cluster-Randomized, Longitudinal & N-of-1',
    nameZh: '整群随机、纵向混合模型与单病例设计',
    groupEn: 'Correlated, Dynamic SMART/MRT & Multi-Level Designs',
    groupZh: '整群、纵向重复测量、动态 SMART 与数字微随机设计',
    descriptionEn:
      'Parallel and Hussey-Hughes stepped-wedge cluster-randomized trials, longitudinal repeated-measures mixed models / GEE, two-stage SMART dynamic treatment regimes, mHealth Micro-Randomized Trials (MRT), and AR(1) single-case (AB)^K designs.',
    descriptionZh:
      '平行与阶梯楔形整群随机试验、纵向重复测量混合效应模型（MMRM/GEE）、两阶段 SMART 动态治疗策略、数字医疗微随机试验（MRT）及自相关单病例 (AB)^K 交替设计。',
  },
  {
    id: 'domain-regression-mediation',
    order: 8,
    nameEn: 'Regression, Generalized Models & Mediation',
    nameZh: '回归模型、临床预测模型与因果加权',
    groupEn: 'Multivariable, TRIPOD+AI Prediction & Causal PS Models',
    groupZh: '多变量回归、Riley 临床预测模型、因果倾向加权与中介路径',
    descriptionEn:
      'Multiple linear, logistic, and Cox regression, Riley TRIPOD+AI clinical prediction model development & external validation (pmsampsize/pmvalsampsize), observational propensity-score IPTW & Overlap weighting (Target Trial Emulation), mediation indirect effects (a·b), and two-part semicontinuous models.',
    descriptionZh:
      '多重线性/Logistic/Cox 回归、Riley 临床预测与 AI 模型开发及外部验证（pmsampsize/pmvalsampsize）、观察性倾向评分 IPTW/重叠加权因果推断、中介间接效应（a·b）及零膨胀两部分模型。',
  },
  {
    id: 'domain-diagnostic-agreement',
    order: 9,
    nameEn: 'Diagnostic Accuracy, ROC & Agreement',
    nameZh: '诊断准确性、多阅片者 ROC 与一致性评价',
    groupEn: 'Biomarker Diagnostics, MRMC Imaging & Reliability',
    groupZh: '生物标志物诊断、多阅片者影像 MRMC 与测量信度',
    descriptionEn:
      "Hanley-McNeil ROC AUC, Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) imaging ROC, prevalence-adjusted sensitivity & specificity, Lin's Concordance Correlation (CCC), Bland-Altman LoA, Pearson correlation, ICC, Cohen's kappa, and Cronbach's alpha.",
    descriptionZh:
      "ROC 曲线下面积 AUC、多阅片者多病例（MRMC）影像诊断 ROC、灵敏度与特异度、Lin 一致性相关系数 CCC、Bland-Altman 界限、相关系数、组内相关 ICC、Kappa 与量表 Cronbach's α。",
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

/** Exact 1-to-1 partition mapping all 70 procedures into the 11 methodology domains */
export const PROCEDURE_DOMAIN_MAP: Record<string, string> = {
  // 1. Multi-Omics & Statistical Genetics (12)
  'rnaseq-nb-de': 'domain-omics-genetics',
  'scrnaseq-pseudobulk-design': 'domain-omics-genetics',
  'gwas-association-power': 'domain-omics-genetics',
  'rare-variant-burden-skat': 'domain-omics-genetics',
  'mendelian-randomization-mrnd': 'domain-omics-genetics',
  'microbiome-permanova-dmm': 'domain-omics-genetics',
  'microarray-rnaseq-fdr': 'domain-omics-genetics',
  'msstats-proteomics-design': 'domain-omics-genetics',
  'spatial-scopit-fov-design': 'domain-omics-genetics',
  'ewas-methylation-power': 'domain-omics-genetics',
  'greml-prs-heritability': 'domain-omics-genetics',
  'crispr-pooled-screen-power': 'domain-omics-genetics',
  // 2. Continuous & Rank Comparisons (5)
  'one-sample-mean': 'domain-continuous',
  'paired-means': 'domain-continuous',
  'two-sample-means': 'domain-continuous',
  'one-way-anova': 'domain-continuous',
  'nonparametric-mann-whitney': 'domain-continuous',
  // 3. Proportions & Categorical Contingency (7)
  'one-proportion': 'domain-proportions',
  'paired-proportions-mcnemar': 'domain-proportions',
  'two-proportions': 'domain-proportions',
  'chi-square-proportions': 'domain-proportions',
  'stratified-cmh-proportions': 'domain-proportions',
  'ordinal-proportional-odds': 'domain-proportions',
  'matched-case-control-dupont': 'domain-proportions',
  // 4. Survival, Event Rates & Hierarchical Composites (8)
  'logrank-survival': 'domain-survival-rates',
  'two-poisson-rates': 'domain-survival-rates',
  'negative-binomial-rates': 'domain-survival-rates',
  'win-ratio-composite': 'domain-survival-rates',
  'co-primary-multiple-endpoints': 'domain-survival-rates',
  'competing-risks-fine-gray': 'domain-survival-rates',
  'rmst-nonph-survival': 'domain-survival-rates',
  'mixture-cure-survival': 'domain-survival-rates',
  // 5. Cross-Over, Bioequivalence & Nonlinear Kinetics (4)
  'crossover-2x2-be': 'domain-crossover-pk',
  'higher-order-crossover': 'domain-crossover-pk',
  'crossover-binary-proportions': 'domain-crossover-pk',
  'michaelis-menten-kinetics': 'domain-crossover-pk',
  // 6. Sequential, Adaptive, Bayesian & MRCT (7)
  'group-sequential': 'domain-adaptive-bayesian',
  'conditional-power-ssr': 'domain-adaptive-bayesian',
  'mams-platform-design': 'domain-adaptive-bayesian',
  'bayesian-assurance': 'domain-adaptive-bayesian',
  'bayesian-crm-and-posterior': 'domain-adaptive-bayesian',
  'bridging-study-iche5': 'domain-adaptive-bayesian',
  'simon-two-stage-phase2': 'domain-adaptive-bayesian',
  // 7. Cluster-Randomized, Longitudinal & N-of-1 (5)
  'cluster-randomized': 'domain-clustered-longitudinal',
  'stepped-wedge-crd': 'domain-clustered-longitudinal',
  'longitudinal-gee-mixed': 'domain-clustered-longitudinal',
  'single-case-abk-design': 'domain-clustered-longitudinal',
  'smart-mrt-adaptive-design': 'domain-clustered-longitudinal',
  // 8. Regression, Generalized Models & Mediation (7)
  'linear-regression': 'domain-regression-mediation',
  'logistic-regression': 'domain-regression-mediation',
  'cox-regression': 'domain-regression-mediation',
  'mediation-indirect-effect': 'domain-regression-mediation',
  'two-part-semicontinuous': 'domain-regression-mediation',
  'prediction-model-riley': 'domain-regression-mediation',
  'propensity-score-iptw-power': 'domain-regression-mediation',
  // 9. Diagnostic Accuracy, ROC & Agreement (8)
  'roc-auc': 'domain-diagnostic-agreement',
  'diagnostic-sensitivity-specificity': 'domain-diagnostic-agreement',
  'bland-altman': 'domain-diagnostic-agreement',
  'pearson-correlation': 'domain-diagnostic-agreement',
  'icc-agreement': 'domain-diagnostic-agreement',
  'cohen-kappa-agreement': 'domain-diagnostic-agreement',
  'cronbach-alpha': 'domain-diagnostic-agreement',
  'ccc-and-mrmc-diagnostic': 'domain-diagnostic-agreement',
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

  // --- v0.3.0 Expansion: 5 Advanced Multi-Omics & Statistical Genetics Engines (30 presets) ---
  // 1g. Quantitative Proteomics & Metabolomics Mixed-Effects Design (MSstats / MSstatsTMT, 6 presets)
  for (const preset of [
    {
      titleEn: 'Label-Free DIA Tissue Proteomics — MSstats Mixed-Effects BH-FDR = 5% (5,000 Proteins, FC = 1.5, σ_bio = 0.40)',
      titleZh: '非标记 DIA 组织蛋白质组 — MSstats 混合效应 BH-FDR = 5%（5,000 蛋白, FC = 1.5, σ_bio = 0.40）',
      params: { assayPlatform: 'label_free_dia', fdrMode: 'proteome_bh_fdr', foldChange: 1.5, sdBioLog2: 0.4, sdTechLog2: 0.15, sdPeptideLog2: 0.25, peptidesPerProtein: 5, missingnessRate: 0.15, totalProteins: 5000, daProteins: 150, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Clinical Plasma / Serum DIA Proteomics — High Biological Variance (1,200 Proteins, FC = 1.75, σ_bio = 0.65)',
      titleZh: '临床血浆/血清非标 DIA 蛋白质组 — 高个体变异队列（1,200 蛋白, FC = 1.75, σ_bio = 0.65）',
      params: { assayPlatform: 'label_free_dia', fdrMode: 'proteome_bh_fdr', foldChange: 1.75, sdBioLog2: 0.65, sdTechLog2: 0.18, sdPeptideLog2: 0.3, peptidesPerProtein: 4, missingnessRate: 0.2, totalProteins: 1200, daProteins: 60, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Untargeted LC-MS Metabolomics / Lipidomics Cohort (1,500 Features, F = 1 Peak, FC = 1.6, BH-FDR = 5%)',
      titleZh: '非靶向液质代谢组 / 脂质组队列（1,500 代谢特征, 单峰定量 F = 1, FC = 1.6, BH-FDR = 5%）',
      params: { assayPlatform: 'label_free_dia', fdrMode: 'proteome_bh_fdr', foldChange: 1.6, sdBioLog2: 0.5, sdTechLog2: 0.15, sdPeptideLog2: 0.15, peptidesPerProtein: 1, missingnessRate: 0.1, totalProteins: 1500, daProteins: 75, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'TMTpro 16-Plex Multiplexed Proteomics with 2 Bridge Channels (7,000 Proteins, FC = 1.4, MSstatsTMT)',
      titleZh: 'TMTpro 16 通道同位素标记蛋白组（含 2 桥接内标通道, 7,000 蛋白, FC = 1.4, MSstatsTMT）',
      params: { assayPlatform: 'tmt_multiplex', fdrMode: 'proteome_bh_fdr', tmtChannelsPerPlex: 16, tmtBridgeChannels: 2, foldChange: 1.4, sdBioLog2: 0.3, sdTechLog2: 0.12, sdPeptideLog2: 0.22, peptidesPerProtein: 6, missingnessRate: 0.08, totalProteins: 7000, daProteins: 200, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'TMTpro 18-Plex Phosphoproteomics Perturbation Study (12,000 Phosphosites, F = 1 Site, FC = 1.8)',
      titleZh: 'TMTpro 18 通道磷酸化修饰蛋白组学研究（12,000 磷酸化位点, F = 1, FC = 1.8）',
      params: { assayPlatform: 'tmt_multiplex', fdrMode: 'proteome_bh_fdr', tmtChannelsPerPlex: 18, tmtBridgeChannels: 2, foldChange: 1.8, sdBioLog2: 0.35, sdTechLog2: 0.15, sdPeptideLog2: 0.28, peptidesPerProtein: 1, missingnessRate: 0.15, totalProteins: 12000, daProteins: 300, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Targeted PRM / MRM Biomarker Verification Assay (Single Protein Exact t-Test, FC = 1.5, σ_bio = 0.50)',
      titleZh: '靶向质谱 PRM / MRM 候选蛋白标志物定量验证（单蛋白精确非中心 t 检验, FC = 1.5, σ_bio = 0.50）',
      params: { assayPlatform: 'label_free_dia', fdrMode: 'single_protein_t', foldChange: 1.5, sdBioLog2: 0.5, sdTechLog2: 0, sdPeptideLog2: 0, peptidesPerProtein: 5, missingnessRate: 0, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'msstats-proteomics-design',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1h. Spatial Omics FOV Sampling & Single-Cell SCOPIT Rare Subpopulation Discovery (6 presets)
  for (const preset of [
    {
      titleEn: 'SCOPIT Single Rare Cell Subpopulation Atlas Discovery (π = 1.0%, ≥ 10 Cells at 95% Probability)',
      titleZh: 'SCOPIT 单一稀有细胞亚群图谱捕获（占比 1.0%, 至少捕获 10 个细胞, 95% 成功概率）',
      params: { designMode: 'scopit_rare_subpop', rareFreqPi: 0.01, minCellsCapture: 10, numRarePopulationsK: 1, power: 0.95 },
    },
    {
      titleEn: 'SCOPIT Ultra-Rare Stem/Progenitor State Discovery (π = 0.2%, ≥ 15 Cells at 95% Probability)',
      titleZh: 'SCOPIT 超罕见干/祖细胞状态发现（占比 0.2%, 至少捕获 15 个细胞, 95% 成功概率）',
      params: { designMode: 'scopit_rare_subpop', rareFreqPi: 0.002, minCellsCapture: 15, numRarePopulationsK: 1, power: 0.95 },
    },
    {
      titleEn: 'SCOPIT Joint Discovery of K = 5 Rare Cell States (Each π = 0.5%, ≥ 20 Cells Jointly at 95% Probability)',
      titleZh: 'SCOPIT 同时捕获 K = 5 类稀有细胞亚群多项分布设计（每类 0.5%, 各 ≥ 20 个细胞, 95% 联合概率）',
      params: { designMode: 'scopit_rare_subpop', rareFreqPi: 0.005, minCellsCapture: 20, numRarePopulationsK: 5, power: 0.95 },
    },
    {
      titleEn: 'Spatial Transcriptomics (Xenium / CosMx / MERFISH) Multi-FOV Niche Comparison (6 FOVs/Patient, FC = 1.75)',
      titleZh: '空间转录组（Xenium / CosMx / MERFISH）多视野生态位富集比较（6 FOV/患者, FC = 1.75）',
      params: { designMode: 'spatial_fov_roi', rareFreqPi: 0.04, fovsPerSpecimen: 6, cellsPerFov: 1500, spatialLog2Fc: 1.75, sdPatientSpatial: 0.55, sdWithinTissueFov: 0.7, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Multiplexed Tissue Imaging (CODEX / IMC) Tumor Tertiary Lymphoid Structure ROI Design (10 ROIs/Biopsy, FC = 2.0)',
      titleZh: '多重组织成像（CODEX / IMC）三级淋巴结构空间 ROI 采样设计（10 ROI/活检, FC = 2.0）',
      params: { designMode: 'spatial_fov_roi', rareFreqPi: 0.02, fovsPerSpecimen: 10, cellsPerFov: 1200, spatialLog2Fc: 2.0, sdPatientSpatial: 0.65, sdWithinTissueFov: 0.9, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Whole-Slide High-Density Spatial Atlas Niche Comparison (20 FOVs/Specimen, Subtle FC = 1.5)',
      titleZh: '全切片高密度空间图谱邻域微效比较（20 FOV/标本, 温和富集倍数 FC = 1.5）',
      params: { designMode: 'spatial_fov_roi', rareFreqPi: 0.08, fovsPerSpecimen: 20, cellsPerFov: 2500, spatialLog2Fc: 1.5, sdPatientSpatial: 0.45, sdWithinTissueFov: 0.6, alpha: 0.05, power: 0.85 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'spatial-scopit-fov-design',
      hypothesisType: preset.params.designMode === 'scopit_rare_subpop' ? 'estimation' : 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1i. Epigenome-Wide Association Study (EWAS) DNA Methylation Array Power (6 presets)
  for (const preset of [
    {
      titleEn: 'Illumina MethylationEPICv2 Case-Control EWAS — Moderate Shift (|Δβ| = 5%, σ_β = 0.06, α = 9×10⁻⁸)',
      titleZh: 'Illumina EPICv2 病例对照全表观基因组 EWAS — 中等甲基化差异（|Δβ| = 5%, σ_β = 0.06, α = 9×10⁻⁸）',
      params: { ewasDesign: 'case_control_beta', deltaBeta: 0.05, baselineBeta0: 0.5, sdBiologicalBeta: 0.06, sdTechnicalBeta: 0.015, cellCovariateCount: 8, r2ExposureCellComp: 0.1, alpha: 9e-8, power: 0.8 },
    },
    {
      titleEn: 'Illumina MethylationEPICv2 Environmental / Aging EWAS — Subtle Shift (|Δβ| = 2%, σ_β = 0.05, α = 9×10⁻⁸)',
      titleZh: 'Illumina EPICv2 环境暴露/衰老微效 EWAS（|Δβ| = 2%, σ_β = 0.05, α = 9×10⁻⁸）',
      params: { ewasDesign: 'case_control_beta', deltaBeta: 0.02, baselineBeta0: 0.45, sdBiologicalBeta: 0.05, sdTechnicalBeta: 0.012, cellCovariateCount: 10, r2ExposureCellComp: 0.15, alpha: 9e-8, power: 0.8 },
    },
    {
      titleEn: 'Tumor vs. Normal Tissue 450K / EPIC EWAS — Strong Hypermethylation (|Δβ| = 12%, α = 2.4×10⁻⁷)',
      titleZh: '肿瘤对比癌旁组织甲基化芯片 EWAS — 强高甲基化差异（|Δβ| = 12%, α = 2.4×10⁻⁷）',
      params: { ewasDesign: 'case_control_beta', deltaBeta: 0.12, baselineBeta0: 0.2, sdBiologicalBeta: 0.1, sdTechnicalBeta: 0.015, cellCovariateCount: 6, r2ExposureCellComp: 0.2, alpha: 2.4e-7, power: 0.9 },
    },
    {
      titleEn: 'Discordant Monozygotic Twin EWAS — High Within-Pair Correlation (ρ = 0.75, |Δβ| = 3%, α = 9×10⁻⁸)',
      titleZh: '表型不一致同卵双生子配对 EWAS — 高对内相关性（ρ = 0.75, |Δβ| = 3%, α = 9×10⁻⁸, Tsai & Bell 2015）',
      params: { ewasDesign: 'paired_longitudinal_beta', deltaBeta: 0.03, baselineBeta0: 0.5, sdBiologicalBeta: 0.06, sdTechnicalBeta: 0.012, pairedCorrelationRho: 0.75, cellCovariateCount: 6, alpha: 9e-8, power: 0.8 },
    },
    {
      titleEn: 'Longitudinal Pre/Post Clinical Intervention Paired Blood EWAS (ρ = 0.65, |Δβ| = 4%, α = 9×10⁻⁸)',
      titleZh: '临床药物干预前后自身配对全血甲基化 EWAS（ρ = 0.65, |Δβ| = 4%, α = 9×10⁻⁸）',
      params: { ewasDesign: 'paired_longitudinal_beta', deltaBeta: 0.04, baselineBeta0: 0.4, sdBiologicalBeta: 0.06, sdTechnicalBeta: 0.015, pairedCorrelationRho: 0.65, cellCovariateCount: 8, alpha: 9e-8, power: 0.8 },
    },
    {
      titleEn: 'Targeted Pyrosequencing / Amplicon Bisulfite CpG Validation (10 Candidate CpGs Bonferroni α = 0.005, |Δβ| = 4%)',
      titleZh: '靶向焦磷酸测序 / 扩增子甲基化候选位点独立验证（10 位点校正 α = 0.005, |Δβ| = 4%）',
      params: { ewasDesign: 'case_control_beta', deltaBeta: 0.04, baselineBeta0: 0.35, sdBiologicalBeta: 0.07, sdTechnicalBeta: 0.01, cellCovariateCount: 4, r2ExposureCellComp: 0.05, alpha: 0.005, power: 0.85 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'ewas-methylation-power',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1j. SNP-Heritability (GCTA-GREML) & Polygenic Risk Score Target-Cohort Power (6 presets)
  for (const preset of [
    {
      titleEn: 'GCTA-GREML Quantitative Trait SNP-Heritability in Unrelated Cohort (h²_SNP = 20%, v_G = 2×10⁻⁵, Visscher 2014)',
      titleZh: 'GCTA-GREML 无关个体数量性状 SNP 遗传度估计（h²_SNP = 20%, v_G = 2×10⁻⁵, Visscher 2014）',
      params: { geneticMethod: 'greml_quantitative', h2Snp: 0.2, varGrmOffDiag: 2e-5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'GCTA-GREML Highly Polygenic Biomarker / Anthropometric Trait (h²_SNP = 35%, Power = 90%)',
      titleZh: 'GCTA-GREML 中高遗传度分子/人体测量数量性状（h²_SNP = 35%, 把握度 90%）',
      params: { geneticMethod: 'greml_quantitative', h2Snp: 0.35, varGrmOffDiag: 2e-5, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: 'GCTA-GREML 1:1 Ascertained Case-Control Liability Heritability — Common Disease (K = 5%, h²_L = 20%)',
      titleZh: 'GCTA-GREML 1:1 病例对照常见病易感性尺度遗传度（人群患病率 K = 5%, h²_L = 20%）',
      params: { geneticMethod: 'greml_case_control', h2Snp: 0.2, prevalenceK: 0.05, sampleCasePropP: 0.5, varGrmOffDiag: 2e-5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'GCTA-GREML Case-Control Psychiatric / Rare Complex Disorder (K = 1%, P = 50%, h²_L = 25%)',
      titleZh: 'GCTA-GREML 低患病率复杂精神/神经疾病遗传度（患病率 K = 1%, 1:1 抽样, h²_L = 25%）',
      params: { geneticMethod: 'greml_case_control', h2Snp: 0.25, prevalenceK: 0.01, sampleCasePropP: 0.5, varGrmOffDiag: 2e-5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Polygenic Risk Score (PRS) Quantitative Target Cohort Validation (Discovery N_train = 100k, h² = 25%, AVENGEME)',
      titleZh: '多基因风险评分（PRS）连续表型独立队列验证（发现集 N = 10 万, h² = 25%, Dudbridge AVENGEME）',
      params: { geneticMethod: 'prs_target_avengeme', h2Snp: 0.25, discoveryTrainN: 100000, effectiveSnpsM: 60000, causalFractionPi: 1.0, prevalenceK: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Bayesian Shrinkage PRS (LDpred2 / PRS-CS) Clinical Case-Control Stratification (N_train = 250k, K = 5%, π_c = 0.15)',
      titleZh: '贝叶斯稀疏收缩 PRS（LDpred2 / PRS-CS）临床病例对照风险分层验证（训练 N = 25 万, K = 5%, π_c = 0.15）',
      params: { geneticMethod: 'prs_target_avengeme', h2Snp: 0.2, discoveryTrainN: 250000, effectiveSnpsM: 60000, causalFractionPi: 0.15, prevalenceK: 0.05, sampleCasePropP: 0.3, alpha: 0.01, power: 0.9 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'greml-prs-heritability',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 1k. Pooled CRISPR Screen & Single-Cell Perturb-Seq Design (6 presets)
  for (const preset of [
    {
      titleEn: 'Genome-Wide Brunello CRISPRko Proliferation Dropout Screen (19,000 Genes × 4 sgRNAs, 500× Rep, FC = 2.0)',
      titleZh: '全基因组 Brunello CRISPRko 必需基因负向耗竭筛选（19,000 基因 × 4 sgRNA, 500× 覆盖, FC = 2.0）',
      params: { screenModality: 'bulk_crispr_screen', foldChange: 2.0, guidesPerGene: 4, guideEfficacy: 0.8, cellRepresentation: 500, readsPerGuide: 400, cvGuideOverdisp: 0.3, withinGeneRho: 0.15, libraryGenes: 19000, expectedHitGenes: 500, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Genome-Wide Drug-Resistance Synthetic-Lethal CRISPR Screen — Subtle Sensitizer (FC = 1.6, 6 sgRNAs/Gene)',
      titleZh: '全基因组耐药合成致死 CRISPR 协同筛选 — 温和增敏靶点（FC = 1.6, 6 条 sgRNA/基因, 800× 覆盖）',
      params: { screenModality: 'bulk_crispr_screen', foldChange: 1.6, guidesPerGene: 6, guideEfficacy: 0.8, cellRepresentation: 800, readsPerGuide: 500, cvGuideOverdisp: 0.28, withinGeneRho: 0.12, libraryGenes: 19000, expectedHitGenes: 300, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Focused Kinome / Epigenetic Sub-Library Primary Organoid CRISPRi Screen (600 Genes, Tight Bottleneck 200×)',
      titleZh: '激酶/表观调控聚焦子文库原代类器官 CRISPRi 筛选（600 基因, 受限细胞覆盖 200×, CV = 0.45）',
      params: { screenModality: 'bulk_crispr_screen', foldChange: 2.0, guidesPerGene: 5, guideEfficacy: 0.75, cellRepresentation: 200, readsPerGuide: 400, cvGuideOverdisp: 0.45, withinGeneRho: 0.2, libraryGenes: 600, expectedHitGenes: 40, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Single-Cell Perturb-Seq Transcription-Factor Sub-Library (200 Genes × 3 sgRNAs, MOI = 0.30, FC = 1.5)',
      titleZh: '单细胞 Perturb-Seq 转录因子调控网络筛选（200 靶基因 × 3 sgRNA, MOI = 0.30, 下游 FC = 1.5）',
      params: { screenModality: 'perturb_seq_sc', foldChange: 1.5, guidesPerGene: 3, guideEfficacy: 0.8, meanUmiPerCell: 1.5, cvGuideOverdisp: 0.8, ntcControlCells: 1000, lentiviralMoi: 0.3, libraryGenes: 200, expectedHitGenes: 30, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Single-Cell Perturb-Seq Enhancer CRISPRi Screen — Low-Abundance Readout Gene (μ = 0.5 UMI/Cell, FC = 1.6)',
      titleZh: '单细胞非编码增强子 CRISPRi Perturb-Seq — 低丰度靶基因读出（μ = 0.5 UMI/cell, FC = 1.6）',
      params: { screenModality: 'perturb_seq_sc', foldChange: 1.6, guidesPerGene: 4, guideEfficacy: 0.75, meanUmiPerCell: 0.5, cvGuideOverdisp: 0.9, ntcControlCells: 1500, lentiviralMoi: 0.25, libraryGenes: 150, expectedHitGenes: 20, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Large-Scale 1,000-Gene Perturb-Seq Atlas Screen (2 Compact Dual-Guides/Gene, MOI = 0.30, FC = 1.75)',
      titleZh: '千基因大规模单细胞 Perturb-Seq 图谱筛选（1,000 基因 × 2 sgRNA, MOI = 0.30, FC = 1.75）',
      params: { screenModality: 'perturb_seq_sc', foldChange: 1.75, guidesPerGene: 2, guideEfficacy: 0.85, meanUmiPerCell: 2.0, cvGuideOverdisp: 0.75, ntcControlCells: 2000, lentiviralMoi: 0.3, libraryGenes: 1000, expectedHitGenes: 100, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'crispr-pooled-screen-power',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // --- v0.3.0 Expansion: 10 Modern Clinical, Oncology, Non-PH Survival, Causal & MRMC Engines (54 presets) ---
  // 2a. Multivariable Clinical Prediction & AI Model Sample Size (Riley pmsampsize & pmvalsampsize, 6 presets)
  for (const preset of [
    {
      titleEn: 'TRIPOD+AI Binary Logistic Risk Model Development — Conservative Signal (P = 12, φ = 25%, R²_CS = 0.10, S = 0.90)',
      titleZh: 'TRIPOD+AI 二分类临床风险预测模型开发 — 保守信噪比（P = 12 参数, 患病率 25%, R²_CS = 0.10, S = 0.90）',
      params: { modelStage: 'binary_development', candidateParamsP: 12, prevalencePhi: 0.25, r2Anticipated: 0.1, shrinkageTarget: 0.9, confidenceLevel: 0.95 },
    },
    {
      titleEn: 'Riley Binary Clinical Prediction Model — High-Dimensional Biomarker Panel (P = 24, φ = 17.4%, R²_CS = 0.288)',
      titleZh: 'Riley 二分类多标志物预测模型经典算例（P = 24 参数, 发生率 17.4%, R²_CS = 0.288, pmsampsize 基准）',
      params: { modelStage: 'binary_development', candidateParamsP: 24, prevalencePhi: 0.174, r2Anticipated: 0.288, shrinkageTarget: 0.9, confidenceLevel: 0.95 },
    },
    {
      titleEn: 'Time-to-Event Cox Prognostic Model Development (P = 30, Rate = 0.065/yr, Mean Follow-Up 2.07 yr, R²_CS = 0.051)',
      titleZh: '生存时间 Cox 预后风险模型开发（P = 30 参数, 年发生率 0.065, 平均随访 2.07 年, Riley 2020 BMJ 算例）',
      params: { modelStage: 'survival_development', candidateParamsP: 30, r2Anticipated: 0.051, eventRatePerTime: 0.065, meanFollowUpTime: 2.07, horizonTimepoint: 2.0, shrinkageTarget: 0.9, confidenceLevel: 0.95 },
    },
    {
      titleEn: 'Continuous Clinical Biomarker Prediction Model Development (P = 25, R² = 0.20, Mean = 1.9, SD = 0.6, Riley 2019)',
      titleZh: '连续结局多变量预测模型开发（P = 25 参数, 预期 R² = 0.20, 均值 1.9, SD = 0.6, Riley 2019 肺功能算例）',
      params: { modelStage: 'continuous_development', candidateParamsP: 25, r2Anticipated: 0.2, outcomeMeanIntercept: 1.9, outcomeSdY: 0.6, shrinkageTarget: 0.9, confidenceLevel: 0.95 },
    },
    {
      titleEn: 'External Validation of Clinical AI Binary Risk Model — Moderate Prevalence (φ = 25%, C = 0.78, Slope CI Width ≤ 0.20)',
      titleZh: '医疗 AI 二分类风险模型独立外部验证队列 — 常规发生率（φ = 25%, C = 0.78, 校准斜率 CI 宽 ≤ 0.20）',
      params: { modelStage: 'binary_external_validation', prevalencePhi: 0.25, anticipatedCStat: 0.78, targetSlopeCiWidth: 0.2, targetCStatCiWidth: 0.1, confidenceLevel: 0.95 },
    },
    {
      titleEn: 'External Validation of Rare-Outcome Clinical Deterioration AI Model (φ = 8%, C = 0.82, pmvalsampsize)',
      titleZh: '低发生率重症恶化预警 AI 模型独立外部验证队列（发生率 φ = 8%, 预期 C = 0.82, pmvalsampsize）',
      params: { modelStage: 'binary_external_validation', prevalencePhi: 0.08, anticipatedCStat: 0.82, targetSlopeCiWidth: 0.2, targetCStatCiWidth: 0.1, confidenceLevel: 0.95 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'prediction-model-riley',
      hypothesisType: 'estimation',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2b. Simon's Two-Stage Phase II Single-Arm Design (6 presets)
  for (const preset of [
    {
      titleEn: "Simon's Optimal Two-Stage Phase II Trial (p₀ = 10% vs p₁ = 30%, One-Sided α = 0.05, Power = 80%)",
      titleZh: 'Simon Optimal 最优两阶段 II 期肿瘤单臂试验（p₀ = 10% vs p₁ = 30%, α = 0.05, 把握度 80%）',
      params: { designCriterion: 'optimal', p0Unacceptable: 0.1, p1Desirable: 0.3, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: "Simon's Minimax Two-Stage Phase II Trial (p₀ = 10% vs p₁ = 30%, One-Sided α = 0.05, Power = 80%)",
      titleZh: 'Simon Minimax 极小化最大样本两阶段 II 期试验（p₀ = 10% vs p₁ = 30%, α = 0.05, 把握度 80%）',
      params: { designCriterion: 'minimax', p0Unacceptable: 0.1, p1Desirable: 0.3, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: "Simon's Optimal Two-Stage Combination Immunotherapy Trial (p₀ = 20% vs p₁ = 40%, α = 0.05, Power = 80%)",
      titleZh: 'Simon Optimal 联合免疫治疗 II 期单臂试验（p₀ = 20% vs p₁ = 40%, α = 0.05, 把握度 80%）',
      params: { designCriterion: 'optimal', p0Unacceptable: 0.2, p1Desirable: 0.4, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: "Simon's Optimal High-Power Confirmatory Phase II Trial (p₀ = 20% vs p₁ = 40%, α = 0.05, Power = 90%)",
      titleZh: 'Simon Optimal 高把握度关键性 II 期单臂试验（p₀ = 20% vs p₁ = 40%, α = 0.05, 把握度 90%）',
      params: { designCriterion: 'optimal', p0Unacceptable: 0.2, p1Desirable: 0.4, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: "Simon's Optimal Refractory Salvage Oncology Trial (p₀ = 5% vs p₁ = 25%, α = 0.05, Power = 80%)",
      titleZh: 'Simon Optimal 末线难治性肿瘤探索性两阶段试验（p₀ = 5% vs p₁ = 25%, α = 0.05, 把握度 80%）',
      params: { designCriterion: 'optimal', p0Unacceptable: 0.05, p1Desirable: 0.25, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Jung (2004) Admissible Balanced Two-Stage Phase II Design (p₀ = 15% vs p₁ = 35%, α = 0.05, Power = 85%)',
      titleZh: 'Jung (2004) Admissible 容许均衡折衷两阶段 II 期设计（p₀ = 15% vs p₁ = 35%, α = 0.05, 把握度 85%）',
      params: { designCriterion: 'admissible', p0Unacceptable: 0.15, p1Desirable: 0.35, alpha: 0.05, power: 0.85 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'simon-two-stage-phase2',
      hypothesisType: 'superiority',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2c. Ordered Categorical Proportional-Odds Logistic Model (Whitehead 1993, 5 presets)
  for (const preset of [
    {
      titleEn: 'Acute Ischemic Stroke 90-Day Modified Rankin Scale (mRS) Proportional-Odds Shift Trial (Common OR = 1.60)',
      titleZh: '急性缺血性卒中 90 天改良 Rankin 量表（mRS 6 级）比例优势偏移试验（共同 OR = 1.60）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', ordinalProfile: 'mrs_stroke_6cat', commonOddsRatio: 1.6, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Respiratory / Infectious Disease 5-Category WHO Ordinal Scale RCT (Common OR = 1.50, Power = 90%)',
      titleZh: '呼吸/感染性疾病 WHO 5 级临床转归有序量表随机对照试验（共同 OR = 1.50, 把握度 90%）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', ordinalProfile: 'who_clinical_5cat', commonOddsRatio: 1.5, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: 'Whitehead (1993) 4-Category Skewed Pain / Symptom Severity Ordinal Trial (Common OR = 2.00)',
      titleZh: 'Whitehead (1993) 4 级偏态症状严重度有序多分类试验（共同 OR = 2.00）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', ordinalProfile: 'whitehead_4cat', commonOddsRatio: 2.0, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: 'Stroke Thrombolysis / Thrombectomy mRS Ordinal Non-Inferiority Trial (True OR = 1.0, Margin OR_NI = 0.75)',
      titleZh: '脑卒中溶栓/取栓 mRS 有序量表非劣效随机试验（等疗效 OR = 1.0, 非劣效界值 OR_NI = 0.75, α = 0.025）',
      hyp: 'non_inferiority' as const,
      params: { hypothesis: 'non_inferiority', ordinalProfile: 'mrs_stroke_6cat', commonOddsRatio: 1.0, niMarginOr: 0.75, alpha: 0.025, power: 0.8 },
    },
    {
      titleEn: '7-Point Likert Functional Recovery Scale Non-Inferiority Trial (True OR = 1.05, Margin OR_NI = 0.80)',
      titleZh: '7 级 Likert 功能康复有序量表非劣效试验（预期 OR = 1.05, 非劣效界值 OR_NI = 0.80, α = 0.025）',
      hyp: 'non_inferiority' as const,
      params: { hypothesis: 'non_inferiority', ordinalProfile: 'uniform_k_cat', numCategoriesK: 7, commonOddsRatio: 1.05, niMarginOr: 0.8, alpha: 0.025, power: 0.8 },
    },
  ] as Array<OmicsPresetSpec & { hyp: DesignPresetEntry['hypothesisType'] }>) {
    add({
      procedureId: 'ordinal-proportional-odds',
      hypothesisType: preset.hyp,
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2d. Competing Risks Fine-Gray Subdistribution Hazard Model (5 presets)
  for (const preset of [
    {
      titleEn: 'Hematopoietic Stem-Cell Transplant Relapse vs. Transplant Mortality Fine-Gray Trial (CIF₁ = 30%, sHR = 0.65)',
      titleZh: '造血干细胞移植复发 vs 移植相关死亡竞争风险 Fine-Gray 试验（复发 CIF₁ = 30%, sHR = 0.65）',
      params: { subdistHazardRatio: 0.65, cif1Control: 0.3, cif2Competing: 0.2, adminCensoringLoss: 0, r2Covariates: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Chronic Kidney Disease Progression to ESKD with Competing Death (CIF₁ = 22%, Competing CIF₂ = 28%, sHR = 0.70)',
      titleZh: '慢性肾脏病进展至终末期肾病（伴死亡竞争风险）Fine-Gray 试验（CIF₁ = 22%, CIF₂ = 28%, sHR = 0.70）',
      params: { subdistHazardRatio: 0.7, cif1Control: 0.22, cif2Competing: 0.28, adminCensoringLoss: 0.1, r2Covariates: 0, alpha: 0.05, power: 0.85 },
    },
    {
      titleEn: 'Cardio-Oncology Cardiovascular Death vs. Cancer Mortality Observational Fine-Gray Cohort (R²_cov = 0.20, sHR = 1.45)',
      titleZh: '肿瘤心脏病学心血管死亡竞争风险观察性队列（协变量共线性 R² = 0.20, 风险暴露 sHR = 1.45）',
      params: { subdistHazardRatio: 1.45, cif1Control: 0.15, cif2Competing: 0.35, adminCensoringLoss: 0.1, r2Covariates: 0.2, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Geriatric Hip-Fracture Second Fracture Trial with High Competing Mortality (CIF₁ = 18%, CIF₂ = 32%, sHR = 0.60)',
      titleZh: '高龄髋部骨折再骨折预防试验（高全因死亡竞争风险 CIF₂ = 32%, CIF₁ = 18%, sHR = 0.60）',
      params: { subdistHazardRatio: 0.6, cif1Control: 0.18, cif2Competing: 0.32, adminCensoringLoss: 0.05, r2Covariates: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Latouche et al. (2004) Classic Balanced Competing-Risks Benchmark Design (CIF₁ = 30%, sHR = 0.50, Power = 80%)',
      titleZh: 'Latouche et al. (2004) 竞争风险比例亚分布风险经典基准设计（CIF₁ = 30%, sHR = 0.50, 把握度 80%）',
      params: { subdistHazardRatio: 0.5, cif1Control: 0.3, cif2Competing: 0.25, adminCensoringLoss: 0, r2Covariates: 0, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'competing-risks-fine-gray',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2e. Restricted Mean Survival Time (RMST) under Non-Proportional Hazards (6 presets)
  for (const preset of [
    {
      titleEn: 'Immuno-Oncology Delayed-Separation RMST Trial (3-Month Delay, Post-Delay HR = 0.60, τ = 24m)',
      titleZh: '肿瘤免疫治疗 3 个月延迟分离 RMST 优效试验（t_delay = 3 月, HR_post = 0.60, 评估窗 τ = 24 月）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', controlMedianSurv: 12, delayTimeMonths: 3, postDelayHr: 0.6, tauHorizon: 24, accrualDuration: 18, followUpAfterAccrual: 18, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Checkpoint Inhibitor 6-Month Late-Separation Phase III RMST Design (t_delay = 6m, HR_post = 0.55, τ = 36m)',
      titleZh: '免疫检查点抑制剂 6 个月长延迟分离 III 期 RMST 设计（t_delay = 6 月, HR_post = 0.55, τ = 36 月）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', controlMedianSurv: 14, delayTimeMonths: 6, postDelayHr: 0.55, tauHorizon: 36, accrualDuration: 24, followUpAfterAccrual: 24, alpha: 0.05, power: 0.9 },
    },
    {
      titleEn: 'Proportional-Hazards Zero-Delay RMST Benchmark Design (t_delay = 0m, HR = 0.65, τ = 24m, Uncensored Follow-Up)',
      titleZh: '无延迟比例风险 RMST 基准设计（t_delay = 0, HR = 0.65, 评估窗 τ = 24 月, 全员随访满 τ）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', controlMedianSurv: 12, delayTimeMonths: 0, postDelayHr: 0.65, tauHorizon: 24, accrualDuration: 0, followUpAfterAccrual: 24, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Aggressive Metastatic Pancreatic/GBM Short-Horizon RMST Trial (m₀ = 8m, Delay = 2m, HR_post = 0.62, τ = 18m)',
      titleZh: '晚期胰腺癌/胶质母细胞瘤短窗口 RMST 试验（m₀ = 8 月, 延迟 2 月, HR_post = 0.62, τ = 18 月）',
      hyp: 'inequality' as const,
      params: { hypothesis: 'inequality', controlMedianSurv: 8, delayTimeMonths: 2, postDelayHr: 0.62, tauHorizon: 18, accrualDuration: 15, followUpAfterAccrual: 12, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Oncology De-Escalation RMST Non-Inferiority Trial (Equal Survival HR = 1.0, Margin -1.5 Months over τ = 24m)',
      titleZh: '肿瘤降阶梯治疗 RMST 非劣效试验（等生存 HR = 1.0, 24 个月窗内非劣效界值 -1.5 个月, α = 0.025）',
      hyp: 'non_inferiority' as const,
      params: { hypothesis: 'non_inferiority', controlMedianSurv: 15, delayTimeMonths: 0, postDelayHr: 1.0, tauHorizon: 24, accrualDuration: 18, followUpAfterAccrual: 18, niMarginMonths: 1.5, alpha: 0.025, power: 0.8 },
    },
    {
      titleEn: 'Cardiovascular MACE-Free Survival 36-Month RMST Non-Inferiority Trial (Margin -1.0 Month over τ = 36m)',
      titleZh: '心血管无 MACE 生存 36 个月时间窗 RMST 非劣效试验（非劣效界值 -1.0 个月, α = 0.025）',
      hyp: 'non_inferiority' as const,
      params: { hypothesis: 'non_inferiority', controlMedianSurv: 30, delayTimeMonths: 0, postDelayHr: 0.95, tauHorizon: 36, accrualDuration: 24, followUpAfterAccrual: 24, niMarginMonths: 1.0, alpha: 0.025, power: 0.85 },
    },
  ] as Array<OmicsPresetSpec & { hyp: DesignPresetEntry['hypothesisType'] }>) {
    add({
      procedureId: 'rmst-nonph-survival',
      hypothesisType: preset.hyp,
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2f. Proportional-Hazards Mixture Cure-Rate Survival Model (NPHMC, 5 presets)
  for (const preset of [
    {
      titleEn: 'CAR-T / Cell Therapy Curative Survival Trial — Both Cure & Latency Gain (π₀ = 25% → π₁ = 42%, HR_u = 0.80)',
      titleZh: 'CAR-T 细胞疗法混合治愈生存试验 — 长期治愈率与潜伏期双重获益（π₀ = 25% → π₁ = 42%, HR_u = 0.80）',
      params: { ctrlCureRatePi0: 0.25, treatCureRatePi1: 0.42, uncuredHazardRatio: 0.8, uncuredMedianMonths: 10, accrualDuration: 24, followUpAfterAccrual: 36, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Adjuvant Melanoma / NSCLC Immunotherapy Cure-Fraction Only Trial (π₀ = 35% → π₁ = 50%, Uncured HR_u = 1.0)',
      titleZh: '黑色素瘤/肺癌术后辅助免疫治疗纯治愈率提升试验（π₀ = 35% → π₁ = 50%, 未治愈 HR_u = 1.0）',
      params: { ctrlCureRatePi0: 0.35, treatCureRatePi1: 0.5, uncuredHazardRatio: 1.0, uncuredMedianMonths: 14, accrualDuration: 24, followUpAfterAccrual: 48, alpha: 0.05, power: 0.85 },
    },
    {
      titleEn: 'Pediatric Acute Lymphoblastic Leukemia High-Cure Consolidation Trial (π₀ = 70% → π₁ = 82%, HR_u = 0.85)',
      titleZh: '儿童急性淋巴细胞白血病高治愈巩固治疗试验（长期治愈率 70% → 82%, HR_u = 0.85）',
      params: { ctrlCureRatePi0: 0.7, treatCureRatePi1: 0.82, uncuredHazardRatio: 0.85, uncuredMedianMonths: 12, accrualDuration: 36, followUpAfterAccrual: 36, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Locally Advanced Chemoradiotherapy Mixture Cure Trial — Latency Delay Only (π₀ = π₁ = 30%, HR_u = 0.65)',
      titleZh: '局晚期同步放化疗混合治愈试验 — 治愈率不变仅延缓复发（π₀ = π₁ = 30%, 未治愈 HR_u = 0.65）',
      params: { ctrlCureRatePi0: 0.3, treatCureRatePi1: 0.3, uncuredHazardRatio: 0.65, uncuredMedianMonths: 12, accrualDuration: 24, followUpAfterAccrual: 36, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Relapsed Lymphoma Bispecific Antibody Curative Trial (π₀ = 15% → π₁ = 32%, HR_u = 0.75, Power = 90%)',
      titleZh: '复发难治淋巴瘤双特异性抗体治愈平台试验（治愈率 15% → 32%, HR_u = 0.75, 把握度 90%）',
      params: { ctrlCureRatePi0: 0.15, treatCureRatePi1: 0.32, uncuredHazardRatio: 0.75, uncuredMedianMonths: 8, accrualDuration: 24, followUpAfterAccrual: 30, alpha: 0.05, power: 0.9 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'mixture-cure-survival',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2g. Matched 1:M Case-Control Study (Dupont 1988, 5 presets)
  for (const preset of [
    {
      titleEn: '1:1 Individually Matched Case-Control Study — Dupont (1988) Benchmark (p₀ = 60%, OR = 3.0, φ = 0.20)',
      titleZh: '1:1 个体匹配病例对照研究 — Dupont (1988) 经典基准（对照暴露率 60%, OR = 3.0, 相关 φ = 0.20）',
      params: { oddsRatio: 3.0, p0ControlExposure: 0.6, phiCorrelation: 0.2, controlsPerCaseM: 1, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: '1:3 Matched Case-Control Study — Rare Disease Efficiency Boost (p₀ = 60%, OR = 3.0, φ = 0.20, M = 3)',
      titleZh: '1:3 个体匹配罕见病病例对照研究（对照暴露率 60%, OR = 3.0, 相关 φ = 0.20, M = 3）',
      params: { oddsRatio: 3.0, p0ControlExposure: 0.6, phiCorrelation: 0.2, controlsPerCaseM: 3, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: '1:2 Nested Biobank Case-Control Biomarker Study (p₀ = 25%, OR = 2.0, Moderate Matching Correlation φ = 0.15)',
      titleZh: '1:2 生物样本库队列嵌套病例对照标志物研究（p₀ = 25%, OR = 2.0, 匹配相关 φ = 0.15）',
      params: { oddsRatio: 2.0, p0ControlExposure: 0.25, phiCorrelation: 0.15, controlsPerCaseM: 2, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: '1:4 Environmental Epidemiology Matched Case-Control — Low Exposure Prevalence (p₀ = 10%, OR = 2.2, φ = 0.25)',
      titleZh: '1:4 环境流行病学匹配病例对照 — 低暴露率与居住地强相关（p₀ = 10%, OR = 2.2, φ = 0.25）',
      params: { oddsRatio: 2.2, p0ControlExposure: 0.1, phiCorrelation: 0.25, controlsPerCaseM: 4, alpha: 0.05, power: 0.85 },
    },
    {
      titleEn: '1:1 Sibling / Neighborhood Matched Case-Control — Strong Shared Exposure (p₀ = 35%, OR = 2.5, φ = 0.40)',
      titleZh: '1:1 同胞/同社区匹配病例对照 — 高共享暴露相关性（p₀ = 35%, OR = 2.5, φ = 0.40）',
      params: { oddsRatio: 2.5, p0ControlExposure: 0.35, phiCorrelation: 0.4, controlsPerCaseM: 1, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'matched-case-control-dupont',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2h. Observational Propensity-Score Weighting & Target Trial Emulation (6 presets)
  for (const preset of [
    {
      titleEn: 'EHR Target Trial Emulation — IPTW-ATE under Moderate Confounding (π_trt = 30%, C_PS = 0.75, d = 0.25)',
      titleZh: '电子病历目标试验模拟（TTE）— 中度混杂 IPTW-ATE 加权（暴露率 30%, C_PS = 0.75, d = 0.25）',
      params: { weightEstimand: 'iptw_ate', standardizedDiffD: 0.25, treatmentPrevalence: 0.3, psCStatistic: 0.75, outcomeR2Prog: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'EHR Target Trial Emulation — Overlap Weights (ATO) under Strong Confounding (π_trt = 20%, C_PS = 0.85, d = 0.25)',
      titleZh: '强适应证混杂真实世界队列 — 最小方差重叠权重 Overlap Weights（暴露率 20%, C_PS = 0.85, d = 0.25）',
      params: { weightEstimand: 'overlap_ato', standardizedDiffD: 0.25, treatmentPrevalence: 0.2, psCStatistic: 0.85, outcomeR2Prog: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'IPTW-ATE under Strong Confounding — Illustrating Extreme-Weight Variance Inflation (π_trt = 20%, C_PS = 0.85, d = 0.25)',
      titleZh: '强混杂下传统 IPTW-ATE 方差膨胀评估（暴露率 20%, C_PS = 0.85, d = 0.25, 对比重叠权重）',
      params: { weightEstimand: 'iptw_ate', standardizedDiffD: 0.25, treatmentPrevalence: 0.2, psCStatistic: 0.85, outcomeR2Prog: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Post-Marketing Registry IPTW-ATT on Treated Patients (Newly Launched Drug π_trt = 15%, C_PS = 0.72, d = 0.30)',
      titleZh: '新药上市后登记队列处理组平均效应 IPTW-ATT（初期处方占比 15%, C_PS = 0.72, d = 0.30）',
      params: { weightEstimand: 'iptw_att', standardizedDiffD: 0.3, treatmentPrevalence: 0.15, psCStatistic: 0.72, outcomeR2Prog: 0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Doubly-Robust AIPW Observational Cohort with Prognostic Covariate Adjustment (C_PS = 0.75, R²_Y = 0.25, d = 0.20)',
      titleZh: '双重稳健（AIPW）观察性比较效果研究（倾向评分 C_PS = 0.75, 结局协变量解释度 R²_Y = 0.25, d = 0.20）',
      params: { weightEstimand: 'overlap_ato', standardizedDiffD: 0.2, treatmentPrevalence: 0.35, psCStatistic: 0.75, outcomeR2Prog: 0.25, alpha: 0.05, power: 0.85 },
    },
    {
      titleEn: 'Propensity-Score Matching Weights (ATM) Smooth 1:1 Caliper Design (π_trt = 25%, C_PS = 0.78, d = 0.30)',
      titleZh: '倾向性评分匹配权重（ATM）等效 1:1 卡钳匹配设计（暴露率 25%, C_PS = 0.78, d = 0.30）',
      params: { weightEstimand: 'matching_atm', standardizedDiffD: 0.3, treatmentPrevalence: 0.25, psCStatistic: 0.78, outcomeR2Prog: 0, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'propensity-score-iptw-power',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2i. Two-Stage SMART & Digital Health Micro-Randomized Trial (MRT, 5 presets)
  for (const preset of [
    {
      titleEn: 'Two-Stage Behavioral/Oncology SMART Comparing Embedded DTRs (Stage-1 Response γ = 50%, d = 0.45)',
      titleZh: '两阶段 SMART 序贯多阶段适应性随机试验 — 内嵌动态治疗策略对比（一阶段应答率 50%, d = 0.45）',
      params: { adaptiveTrialType: 'smart_two_stage_dtr', standardizedEffectD: 0.45, stage1ResponseRate1: 0.5, stage1ResponseRate2: 0.5, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Psychiatry / Addiction Refractory SMART Trial — Low Initial Response (γ₁ = 30%, γ₂ = 35%, d = 0.40)',
      titleZh: '精神/成瘾医学低初期应答两阶段 SMART 试验（γ₁ = 30%, γ₂ = 35%, 动态策略效应 d = 0.40）',
      params: { adaptiveTrialType: 'smart_two_stage_dtr', standardizedEffectD: 0.4, stage1ResponseRate1: 0.3, stage1ResponseRate2: 0.35, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'HeartSteps Wearable Activity Micro-Randomized Trial (T = 210 Prompts, Availability 75%, p = 0.40, d_prox = 0.08)',
      titleZh: 'HeartSteps 可穿戴运动微随机试验 MRT（T = 210 决策点, 可用率 75%, 推送率 0.40, 近端效应 d = 0.08）',
      params: { adaptiveTrialType: 'mrt_proximal_excursion', standardizedEffectD: 0.08, decisionPointsT: 210, availabilityTau: 0.75, randomizationProbP: 0.4, trendDegreesQ: 1, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: '30-Day Daily Smartphone Medication-Adherence MRT (T = 30 Days, Availability 90%, p = 0.50, d_prox = 0.15)',
      titleZh: '30 天每日服药依从性移动医疗微随机试验 MRT（T = 30 天, 可用率 90%, 推送率 0.50, d_prox = 0.15）',
      params: { adaptiveTrialType: 'mrt_proximal_excursion', standardizedEffectD: 0.15, decisionPointsT: 30, availabilityTau: 0.9, randomizationProbP: 0.5, trendDegreesQ: 1, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Digital Mental-Health JITAI MRT Testing Linear Habituation Time Trend (T = 180, q = 2 df, d_prox = 0.09)',
      titleZh: '数字心理健康 JITAI 微随机试验（含随时间习惯化衰减斜率 2 自由度 F 检验, T = 180, d = 0.09）',
      params: { adaptiveTrialType: 'mrt_proximal_excursion', standardizedEffectD: 0.09, decisionPointsT: 180, availabilityTau: 0.7, randomizationProbP: 0.4, trendDegreesQ: 2, alpha: 0.05, power: 0.8 },
    },
  ] as OmicsPresetSpec[]) {
    add({
      procedureId: 'smart-mrt-adaptive-design',
      hypothesisType: 'inequality',
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // 2j. Lin's Concordance Correlation (CCC) & Multi-Reader Multi-Case (MRMC) Diagnostic ROC (5 presets)
  for (const preset of [
    {
      titleEn: "Lin's Concordance Correlation (CCC) Clinical Assay Bridging Validation (ρ_c0 = 0.90 vs ρ_c1 = 0.95, One-Sided α = 0.025)",
      titleZh: 'Lin 一致性相关系数（CCC）临床定量试剂盒方法学比对验证（基准 0.90 vs 预期 0.95, 单侧 α = 0.025）',
      hyp: 'superiority' as const,
      params: { studyModality: 'lin_ccc_assay', nullBenchmark0: 0.9, expectedMetric1: 0.95, locationShiftU: 0.1, scaleShiftV: 1.05, alpha: 0.025, power: 0.8 },
    },
    {
      titleEn: "Lin's CCC Digital Pathology / Omics Platform Reproducibility (ρ_c0 = 0.85 vs ρ_c1 = 0.92, Zero Location Bias)",
      titleZh: 'Lin 一致性相关系数（CCC）数字病理 / 组学平台重现性核验（基准 0.85 vs 预期 0.92, α = 0.05）',
      hyp: 'superiority' as const,
      params: { studyModality: 'lin_ccc_assay', nullBenchmark0: 0.85, expectedMetric1: 0.92, locationShiftU: 0, scaleShiftV: 1.0, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Pivotal Multi-Reader Multi-Case (MRMC) Radiology AI ROC Study (J = 12 Readers, AUC 0.78 → 0.84, 1:1 Cases)',
      titleZh: '关键性多阅片者多病例（MRMC）放射影像 AI 辅助阅片 ROC 研究（12 名医师, AUC 0.78 → 0.84, 1:1 配比）',
      hyp: 'inequality' as const,
      params: { studyModality: 'mrmc_obuchowski_roc', nullBenchmark0: 0.78, expectedMetric1: 0.84, numReadersJ: 12, ctrlToCaseRatioK: 1, readerModalityVar: 0.0002, corrR1SameReader: 0.47, corrR2DiffReaderSameMod: 0.03, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Breast / Chest Screening MRMC Reader Study — Enriched 2:1 Controls (J = 16 Readers, AUC 0.80 → 0.85)',
      titleZh: '乳腺/胸部影像筛查 MRMC 多阅片者研究 — 2:1 阴阳性富集病例集（16 名医师, AUC 0.80 → 0.85）',
      hyp: 'inequality' as const,
      params: { studyModality: 'mrmc_obuchowski_roc', nullBenchmark0: 0.8, expectedMetric1: 0.85, numReadersJ: 16, ctrlToCaseRatioK: 2, readerModalityVar: 0.0003, corrR1SameReader: 0.47, corrR2DiffReaderSameMod: 0.03, alpha: 0.05, power: 0.8 },
    },
    {
      titleEn: 'Exploratory Multi-Reader Pathology AI Study (J = 6 Pathologists, Large ΔAUC 0.75 → 0.85, Obuchowski-Rockette)',
      titleZh: '探索性多病理医师 AI 辅助诊断 MRMC ROC 研究（6 名病理医师, ΔAUC: 0.75 → 0.85）',
      hyp: 'inequality' as const,
      params: { studyModality: 'mrmc_obuchowski_roc', nullBenchmark0: 0.75, expectedMetric1: 0.85, numReadersJ: 6, ctrlToCaseRatioK: 1, readerModalityVar: 0.0002, corrR1SameReader: 0.5, corrR2DiffReaderSameMod: 0.02, alpha: 0.05, power: 0.8 },
    },
  ] as Array<OmicsPresetSpec & { hyp: DesignPresetEntry['hypothesisType'] }>) {
    add({
      procedureId: 'ccc-and-mrmc-diagnostic',
      hypothesisType: preset.hyp,
      titleEn: preset.titleEn,
      titleZh: preset.titleZh,
      presetParams: preset.params,
    });
  }

  // --- v0.3.0 Expansion: 10 High-Value Presets on Existing Omics & Clinical Engines ---
  add({
    procedureId: 'gwas-association-power',
    hypothesisType: 'inequality',
    titleEn: 'Proteome-Wide Olink / SomaScan trans-pQTL Mapping (3,000 Proteins Bonferroni α = 1.5×10⁻¹¹, h² = 1.5%)',
    titleZh: '全蛋白组 Olink / SomaScan 反式 trans-pQTL 关联定位（3,000 蛋白多重校正 α = 1.5×10⁻¹¹, h² = 1.5%）',
    presetParams: { traitMode: 'quantitative_qtl', snpHeritabilityH2: 0.015, ldR2: 0.95, alpha: 1.5e-11, power: 0.8 },
  });
  add({
    procedureId: 'gwas-association-power',
    hypothesisType: 'inequality',
    titleEn: 'Biobank Phenome-Wide Association Scan (PheWAS across 1,500 ICD Traits, α = 3.3×10⁻¹¹, RAF = 0.20, GRR = 1.30)',
    titleZh: '生物样本库全表型组关联扫描 PheWAS（1,500 个疾病表型 α = 3.3×10⁻¹¹, RAF = 0.20, GRR = 1.30）',
    presetParams: { traitMode: 'case_control_trend', riskAlleleFreqPa: 0.2, prevalencePd: 0.04, geneticModel: 'multiplicative', rrAa: 1.3, alpha: 3.3e-11, allocationRatio: 3, power: 0.8 },
  });
  add({
    procedureId: 'gwas-association-power',
    hypothesisType: 'inequality',
    titleEn: 'Single-Cell Context-Specific cis-eQTL Cohort (Strong Cell-State Locus h² = 8%, α = 5×10⁻⁶)',
    titleZh: '单细胞细胞状态特异顺式 cis-eQTL 队列（强细胞亚群效应 h² = 8%, α = 5×10⁻⁶）',
    presetParams: { traitMode: 'quantitative_qtl', snpHeritabilityH2: 0.08, ldR2: 0.95, alpha: 5e-6, power: 0.8 },
  });
  add({
    procedureId: 'two-poisson-rates',
    hypothesisType: 'superiority',
    titleEn: 'Phase III Respiratory Vaccine Efficacy Trial — VE > 30% Super-Superiority (True VE = 70%, Incidence 2%/yr)',
    titleZh: '呼吸道传染病 III 期疫苗保护效力超优效试验（要求 VE 下限 > 30%, 真实 VE = 70%, 年发病率 2%）',
    presetParams: { hypothesis: 'vaccine_superiority', rate1: 0.006, rate2: 0.02, rrMargin: 0.7, exposureTime: 1, allocationRatio: 1, alpha: 0.025, power: 0.9 },
  });
  add({
    procedureId: 'two-poisson-rates',
    hypothesisType: 'superiority',
    titleEn: 'High-Dose vs. Standard Influenza Vaccine Relative VE > 10% Trial (Rate 1.8% vs 2.6%, RR₀ = 0.90)',
    titleZh: '高剂量对比标准流感疫苗相对保护率超优效试验（要求相对 VE > 10%, 发病率 1.8% vs 2.6%）',
    presetParams: { hypothesis: 'vaccine_superiority', rate1: 0.018, rate2: 0.026, rrMargin: 0.9, exposureTime: 1, allocationRatio: 1, alpha: 0.025, power: 0.85 },
  });
  add({
    procedureId: 'negative-binomial-rates',
    hypothesisType: 'inequality',
    titleEn: 'Heart Failure Recurrent Hospitalizations Trial (Overdispersed NB κ = 1.1, Rate 0.45 → 0.32/yr, Power = 90%)',
    titleZh: '心力衰竭复发住院事件过离散负二项随机试验（κ = 1.1, 年事件率 0.45 → 0.32, 把握度 90%）',
    presetParams: { dispersionK: 1.1, rate1: 0.45, rate2: 0.32, followUpTime: 1.5, allocationRatio: 1, alpha: 0.05, power: 0.9 },
  });
  add({
    procedureId: 'negative-binomial-rates',
    hypothesisType: 'inequality',
    titleEn: 'Severe Asthma / COPD Annual Exacerbation Biologic Trial (NB κ = 0.65, Rate 1.40 → 0.85/yr)',
    titleZh: '重度哮喘 / 慢阻肺急性加重单抗负二项试验（离散 κ = 0.65, 年急性加重率 1.40 → 0.85）',
    presetParams: { dispersionK: 0.65, rate1: 1.4, rate2: 0.85, followUpTime: 1.0, allocationRatio: 1, alpha: 0.05, power: 0.9 },
  });
  add({
    procedureId: 'mams-platform-design',
    hypothesisType: 'inequality',
    titleEn: "Biomarker-Guided Oncology Master Protocol Platform (4 Targeted Arms vs Shared Control, 3 Stages, O'Brien-Fleming)",
    titleZh: "肿瘤主方案伞式/平台试验（4 个靶向治疗臂共享对照, 3 阶段期中淘汰, O'Brien-Fleming 边界）",
    presetParams: { gArms: 4, jStages: 3, spending: 'obrien_fleming', power: 0.85 },
  });
  add({
    procedureId: 'stepped-wedge-crd',
    hypothesisType: 'inequality',
    titleEn: 'Pragmatic ICU Two-Period Cluster-Crossover Analog (S = 2 Rollout Steps, Low ICU ICC = 0.02, m = 40/Period)',
    titleZh: '重症监护室（ICU）两周期整群交叉实施试验（S = 2 步转换, 低簇内相关 ICC = 0.02, 每期 40 例）',
    presetParams: { stepsS: 2, icc: 0.02, clusterPeriodSizeM: 40, power: 0.85 },
  });
  add({
    procedureId: 'stepped-wedge-crd',
    hypothesisType: 'inequality',
    titleEn: 'Multi-Hospital EHR Sepsis Alert Stepped-Wedge Rollout (S = 8 Steps, ICC = 0.03, m = 50 Admissions/Step)',
    titleZh: '多中心医院电子病历脓毒症预警阶梯楔形推广试验（S = 8 个转换步, ICC = 0.03, 每期 50 例住院）',
    presetParams: { stepsS: 8, icc: 0.03, clusterPeriodSizeM: 50, power: 0.9 },
  });

  return entries;
}

export const DESIGN_PRESETS: DesignPresetEntry[] = buildDesignPresets();
