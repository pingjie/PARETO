import { ALL_PROCEDURES, PROCEDURE_MAP } from '../catalog/procedureCatalog';
import type { SolveTarget } from '../engine/types';
import { queryChromeBuiltInPromptApi, queryWebGpuWebLlm } from './onDeviceLlm';

export interface AiCopilotRecommendation {
  procedureId: string;
  solveTarget: SolveTarget;
  params: Record<string, number | string>;
  rationaleZh: string;
  rationaleEn: string;
  auditNotesZh: string[];
  auditNotesEn: string[];
  source: 'local_expert_engine' | 'chrome_prompt_api' | 'webgpu_webllm' | 'llm_api';
}

export interface LlmProviderConfig {
  provider:
    | 'none'
    | 'chrome_prompt_api'
    | 'webgpu_webllm'
    | 'openai_compatible'
    | 'gemini';
  baseUrl: string;
  apiKey: string;
  model: string;
  webllmModelKey: string;
}

export const DEFAULT_GEMINI_MODEL = 'gemini-3.8-flash';
export const DEFAULT_OPENAI_MODEL = 'gpt-4o-mini';

export const DEFAULT_LLM_CONFIG: LlmProviderConfig = {
  provider: 'none',
  baseUrl: 'https://api.openai.com/v1',
  apiKey: '',
  model: DEFAULT_GEMINI_MODEL,
  webllmModelKey: 'qwen2.5_1.5b',
};

export const AI_EXAMPLE_PROMPTS = [
  {
    labelZh: '非劣效随机临床试验（两样本治愈率 + Farrington-Manning）',
    labelEn: 'Non-Inferiority RCT (Cure Rates, -10% Margin)',
    promptZh:
      '计划开展一项随机双盲非劣效临床试验，主要终点为28天临床治愈率，阳性对照组预计85%，试验组预计85%，非劣效界值-10%，按1:1随机分配，单侧α=0.025，目标把握度80%，预计脱落率15%。',
    promptEn:
      'Design a 1:1 randomized non-inferiority clinical trial for 28-day cure rate: control 85%, treatment 85%, non-inferiority margin -10%, one-sided alpha 0.025, power 80%, 15% dropout.',
  },
  {
    labelZh: '肿瘤 III 期无进展生存期（Logrank / Cox HR=0.68）',
    labelEn: 'Phase III Oncology PFS Survival (HR=0.68)',
    promptZh:
      '肿瘤III期随机对照临床试验，主要终点PFS生存时间，对照组中位PFS预计10个月，预期风险比HR=0.68，入组期24个月，最短继续随访12个月，1:1随机，双侧α=0.05，把握度90%，失访率10%。',
    promptEn:
      'Phase III oncology PFS survival trial: control median survival 10 months, expected hazard ratio HR=0.68, 24 months accrual, 12 months follow-up, two-sided alpha 0.05, power 90%, 10% dropout.',
  },
  {
    labelZh: '仿制药 2×2 交叉生物等效性（CV=22%, GMR=0.95）',
    labelEn: '2×2 Cross-Over PK Bioequivalence (CV=22%)',
    promptZh:
      '开展仿制药空腹2x2交叉生物等效性（BE）试验，等效标准80%-125%，预计AUC/Cmax个体内变异系数CV=22%，几何均值比GMR=0.95，单侧α=0.05（90%置信区间），把握度80%，脱落率15%。',
    promptEn:
      '2x2 cross-over fasting bioequivalence trial (80%-125% limits), intra-subject CV=22%, expected GMR=0.95, one-sided alpha 0.05, target power 80%, 15% dropout.',
  },
  {
    labelZh: '阶梯楔形整群随机试验（Stepped-Wedge CRT）',
    labelEn: 'Stepped-Wedge Cluster Trial (Hussey-Hughes)',
    promptZh:
      '医院感染控制阶梯楔形整群随机试验（Stepped-Wedge），共4个交叉步数，每院每期观察20例患者，簇内相关系数ICC=0.04，预期连续评分改善3.5分，标准差10分，把握度80%。',
    promptEn:
      'Stepped-wedge cluster-randomized trial with 4 crossover steps, 20 patients per cluster-period, ICC=0.04, expected mean improvement 3.5, SD=10, power 80%.',
  },
  {
    labelZh: 'AI 影像诊断模型 ROC AUC 验证（基准 0.75 vs 0.85）',
    labelEn: 'AI Diagnostic Biomarker ROC AUC Validation',
    promptZh:
      '医学影像AI辅助诊断临床验证，采用ROC曲线下面积AUC作为主要指标，要求优于临床基准AUC0=0.75，预期本产品AUC1=0.85，阴阳性病例比2:1，单侧α=0.025，把握度90%。',
    promptEn:
      'Diagnostic AI validation study using ROC AUC: benchmark AUC0=0.75, expected AUC1=0.85, control-to-case ratio 2:1, one-sided alpha 0.025, power 90%.',
  },
  {
    labelZh: '高变异药物 2×2×4 四周期完全重复交叉 BE（CV=35%）',
    labelEn: '2×2×4 Full-Replicate Cross-Over BE (HVD CV=35%)',
    promptZh:
      '高变异仿制药开展2x2x4四周期完全重复交叉生物等效性试验（TRTR/RTRT），个体内变异系数CV=35%，几何均值比GMR=0.95，80%-125%等效界值，单侧α=0.05，目标把握度80%，脱落率15%。',
    promptEn:
      'High-variability drug 2x2x4 full-replicate crossover bioequivalence trial (TRTR/RTRT), intra-subject CV=35%, GMR=0.95, one-sided alpha 0.05, power 80%, 15% dropout.',
  },
  {
    labelZh: 'ICH E17 国际多中心临床试验中国亚组桥接一致性（N=600）',
    labelEn: 'ICH E17 MRCT Regional Bridging Consistency (PMDA Method 1)',
    promptZh:
      '国际多中心III期临床试验（MRCT）全球计划入组600例（全球把握度90%），按照ICH E17 / NMPA区域桥接审评要求，需保证中国区域亚组保留至少50%全球疗效的一致性概率达到80%。',
    promptEn:
      'Global MRCT with N=600 subjects (90% global power); per ICH E17 regional bridging guidance, ensure 80% consistency probability that the regional subgroup retains at least 50% of overall effect.',
  },
  {
    labelZh: '转录组 RNA-Seq 差异表达分析 FDR 多重检验样本量',
    labelEn: 'RNA-Seq / Omics Differential Expression with FDR=0.05',
    promptZh:
      '高通量转录组RNA-Seq差异表达组学研究，共检测10000个表达基因，预计约100个真实差异表达基因，标准化倍数变化效应量1.0，控制假发现率FDR=0.05，目标平均检出把握度80%。',
    promptEn:
      'Transcriptome RNA-Seq differential expression study testing 10000 genes with 100 expected DE genes, standardized effect 1.0, Benjamini-Hochberg FDR=0.05, target average power 80%.',
  },
  {
    labelZh: 'Bulk RNA-Seq 负二项计数差异表达（深度 20x, CV=0.40, FC=2.0）',
    labelEn: 'Bulk RNA-Seq Negative Binomial Count DE (Depth 20x, CV=0.40)',
    promptZh:
      '人类组织队列 Bulk RNA-Seq 负二项分布差异表达实验，目标转录本平均测序深度 depth=20 reads，生物学变异系数 CV=0.40，目标倍数变化 FC=2.0，双侧 α=0.05，目标把握度80%。',
    promptEn:
      'Bulk RNA-seq negative binomial count study in human tissue with read depth=20, biological CV=0.40, target fold-change FC=2.0, two-sided alpha=0.05, power 80%.',
  },
  {
    labelZh: '单细胞 scRNA-Seq 多供体 Pseudobulk 与预算优化（scPower）',
    labelEn: 'Multi-Donor scRNA-Seq Pseudobulk & Budget Design (scPower)',
    promptZh:
      '多供体 10x 单细胞转录组 scRNA-Seq Pseudobulk 差异表达设计，每例供体捕获 5000 个细胞，目标免疫细胞亚群占比 10%，单细胞测序深度 25000 reads/cell，预期亚群差异倍数 FC=1.6，供体间 CV=0.35，FDR=0.05，把握度80%。',
    promptEn:
      'Multi-donor scRNA-seq pseudobulk differential expression study profiling 5000 cells per donor, target cell-type proportion 10%, 25000 reads/cell, fold-change FC=1.6, inter-donor CV=0.35, FDR=0.05, power 80%.',
  },
  {
    labelZh: 'GWAS 全基因组关联研究病例对照趋势检验（α=5e-8, GRR=1.25）',
    labelEn: 'Genome-Wide GWAS Case-Control Trend Test (α=5e-8, GRR=1.25)',
    promptZh:
      '开展全基因组关联研究（GWAS）1:1 病例对照设计，风险等位基因频率 RAF=0.25，人群疾病患病率 5%，乘性模型杂合相对风险 GRR=1.25，全基因组显著性阈值 alpha=5e-8，目标把握度80%。',
    promptEn:
      '1:1 case-control GWAS Cochran-Armitage trend test with risk allele frequency RAF=0.25, disease prevalence 5%, multiplicative genotypic relative risk GRR=1.25, genome-wide alpha=5e-8, power 80%.',
  },
  {
    labelZh: '两样本孟德尔随机化（MR）因果效应样本量（R²=2%, OR=1.30）',
    labelEn: 'Two-Sample Mendelian Randomization IV Power (R²=2%, OR=1.30)',
    promptZh:
      '开展两样本孟德尔随机化（Mendelian Randomization）研究，20个独立遗传工具变量SNP解释暴露方差 R2=0.02，结局研究病例占比50%，暴露每升高1SD预期因果比值比 OR=1.30，双侧α=0.05，把握度80%。',
    promptEn:
      'Two-sample Mendelian randomization study where 20 independent genetic instrument SNPs explain R2=0.02 of exposure variance, outcome case fraction 50%, causal OR=1.30 per 1-SD exposure, alpha=0.05, power 80%.',
  },
];

/** Extract percentages or decimal numbers following specific regex patterns */
function extractPercentOrDecimal(text: string, regex: RegExp): number | null {
  const m = text.match(regex);
  if (!m || m[1] === undefined) return null;
  const val = Number(m[1]);
  if (!Number.isFinite(val)) return null;
  const hasPct = m[0].includes('%') || val > 1;
  return hasPct ? val / 100 : val;
}

/**
 * Zero-Config Offline Clinical & Multi-Omics Study-Design Parser & Heuristic Parameter Checker
 */
export function parseStudyDescriptionOffline(prompt: string): AiCopilotRecommendation {
  const text = prompt.trim();
  const lower = text.toLowerCase();
  const params: Record<string, number | string> = {};
  const auditsZh: string[] = [];
  const auditsEn: string[] = [];

  // Common parameter extraction: Power, Alpha (including 5e-8 scientific notation), Dropout, Allocation Ratio
  const pwr = extractPercentOrDecimal(
    text,
    /(?:把握度|功效|一致性概率|power|consistency\s+probability)\s*[=:约为是达到]?\s*(\d+(?:\.\d+)?)\s*%?/i
  );
  if (pwr && pwr >= 0.4 && pwr < 1) params.power = Number(pwr.toFixed(4));

  const alphaMatch = text.match(
    /(?:α|alpha|检验水准|显著性阈值|fdr)\s*[=:约为是]?\s*(\d+(?:\.\d+)?e-\d+|0\.\d+)/i
  );
  if (alphaMatch) params.alpha = Number(alphaMatch[1]);

  const drop = extractPercentOrDecimal(
    text,
    /(?:脱落率|失访率|剔除率|dropout|attrition|loss)\s*[=:约为是]?\s*(\d+(?:\.\d+)?)\s*%?/i
  );
  if (drop !== null && drop >= 0 && drop < 0.9) {
    params.dropoutRate = Number(drop.toFixed(3));
  }

  const ratioMatch = text.match(/(\d+(?:\.\d+)?)\s*[:：]\s*(\d+(?:\.\d+)?)/);
  if (ratioMatch) {
    const a1 = Number(ratioMatch[1]);
    const a2 = Number(ratioMatch[2]);
    if (a1 > 0 && a2 > 0) {
      params.allocationRatio = Number((a2 / a1).toFixed(3));
    }
  }

  const isNI = /非劣效|non-?inferior/i.test(text);
  const isEquiv = /生物等效|等效|bioequivalen|equivalen|tost/i.test(text);
  const isSupMargin = /优效界值|超优效|superiority\s+by\s+a?\s*margin/i.test(text);

  // Wave 2A. Higher-Order / Replicate / Williams Cross-Over
  if (/2\s*[x×]\s*2\s*[x×]\s*[34]|2\s*[x×]\s*3\s*[x×]\s*3|3\s*[x×]\s*6\s*[x×]\s*3|4\s*[x×]\s*4|williams|完全重复交叉|部分重复交叉|半重复交叉|高变异.*交叉|full[\s-]*replicate|partial[\s-]*replicate/i.test(text)) {
    params.designCode = /2\s*[x×]\s*3\s*[x×]\s*3|半重复|trr/i.test(text)
      ? '2x3x3'
      : /2\s*[x×]\s*2\s*[x×]\s*3|三周期部分/i.test(text)
        ? '2x2x3'
        : /4\s*[x×]\s*4/i.test(text)
          ? '4x4'
          : /williams|3\s*[x×]\s*6\s*[x×]\s*3/i.test(text)
            ? '3x6x3'
            : '2x2x4';
    const cv = extractPercentOrDecimal(text, /cvw?\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
    if (cv) params.cvWithin = Number(cv.toFixed(4));
    const gmrM = text.match(/(?:gmr|几何均值比)\s*[=:约为]?\s*(0\.\d+|1\.\d+)/i);
    if (gmrM) params.gmr = Number(gmrM[1]);
    if (!params.alpha) params.alpha = 0.05;
    return {
      procedureId: 'higher-order-crossover',
      solveTarget: 'sample_size',
      params,
      rationaleZh: `识别到高阶/重复交叉设计（${params.designCode}），已匹配精确个体内对比方差系数 bk 与 Owen-Phillips TOST 引擎。`,
      rationaleEn: `Detected higher-order/replicated cross-over design (${params.designCode}); matched exact contrast-variance Owen-Phillips TOST engine.`,
      auditNotesZh: ['高变异药物（CV > 30%）采用 2×2×4 完全重复或 2×3×3 半重复交叉设计可较传统 2×2 设计节省约 25%~50% 样本量，并支持 RSABE 标度生物等效评价。'],
      auditNotesEn: ['Full/partial replicate crossover designs reduce required subjects by 25%-50% vs 2×2 crossover and enable reference-scaled bioequivalence (RSABE) for HVDs.'],
      source: 'local_expert_engine',
    };
  }

  // Wave 2–4 Specialized Study Detectors
  if (/桥接|ich\s*e5|ich\s*e17|区域一致性|regional\s+consistency|regional\s+bridging/i.test(text)) {
    const gN = text.match(/(?:全球\D{0,8}|global\s+n\s*[=:]?\s*)(\d{2,5})/i);
    if (gN) params.globalTotalN = Number(gN[1]);
    const ret = extractPercentOrDecimal(text, /(?:保留\D{0,6}|retention\D{0,6})(\d+(?:\.\d+)?)\s*%/i);
    if (ret && ret > 0.1 && ret < 1) params.retentionFractionPi = Number(ret.toFixed(2));
    return {
      procedureId: 'bridging-study-iche5',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到 ICH E5 / E17 国际多中心临床试验（MRCT）区域亚组桥接一致性需求，已匹配 Quan et al. (2010) / PMDA Method 1 模块。',
      rationaleEn: 'Detected ICH E5/E17 MRCT regional bridging study; matched Quan et al. (2010) Method 1 regional consistency kernel.',
      auditNotesZh: ['按照 ICH E17 与 NMPA/PMDA 指导原则，Method 1 通常要求区域疗效点估计保留全球总疗效 ≥ 50% 的无条件/条件概率 ≥ 80%。'],
      auditNotesEn: ['Per ICH E17 / PMDA Method 1, regional sample fraction is sized so P(regional effect ≥ 50% of global effect) ≥ 80%.'],
      source: 'local_expert_engine',
    };
  }

  // --- Advanced Multi-Omics, Statistical Genetics & Modern Trial/Causal Detectors ---
  if (/msstats|proteom|metabolom|lipidom|蛋白质组|蛋白组|代谢组|脂质组|\btmt(?:pro)?\b|dia-?ms|lc-?ms/i.test(text)) {
    params.assayPlatform = /\btmt|itraq|多通道|multiplex/i.test(text) ? 'tmt_multiplex' : 'label_free_dia';
    const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (fcM) params.foldChange = Number(fcM[1]);
    return {
      procedureId: 'msstats-proteomics-design',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到定量蛋白质组 / 代谢组质谱实验设计，已匹配 Choi et al. (2014, MSstats / MSstatsTMT) 混合效应方差分解与 BH-FDR 引擎。',
      rationaleEn: 'Detected quantitative proteomics / metabolomics mass-spectrometry study; matched Choi et al. (2014, MSstats / MSstatsTMT) mixed-effects & BH-FDR engine.',
      auditNotesZh: ['质谱实验中增加独立生物学受试者数 n 的效能收益远高于对同一标本重复进样（R > 1）。'],
      auditNotesEn: ['In LC-MS/MS proteomics, adding independent biological replicates lowers total contrast SE far more effectively than technical replicate injections.'],
      source: 'local_expert_engine',
    };
  }

  if (/crispr|perturb-?seq|crop-?seq|mageck|sgrna|功能筛选|基因敲除文库/i.test(text)) {
    params.screenModality = /perturb-?seq|crop-?seq|单细胞.*sgrna|single[\s-]*cell.*crispr/i.test(text)
      ? 'perturb_seq_sc'
      : 'bulk_crispr_screen';
    const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (fcM) params.foldChange = Number(fcM[1]);
    return {
      procedureId: 'crispr-pooled-screen-power',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到混合 CRISPR 功能基因组筛选 / 单细胞 Perturb-seq 设计，已匹配 Li et al. (2014, MAGeCK) / Dixit et al. (2016) 多向导负二项聚合引擎。',
      rationaleEn: 'Detected pooled CRISPR screen / single-cell Perturb-seq design; matched Li et al. (2014, MAGeCK) / Dixit et al. (2016) guide-aggregation engine.',
      auditNotesZh: ['负向耗竭 CRISPR 筛选请务必在感染与传代全程维持 ≥ 500× 细胞/sgRNA 覆盖度，防止传代瓶颈随机漂变掩盖真实必需基因。'],
      auditNotesEn: ['Maintain ≥ 500× bottleneck cell representation per sgRNA throughout passaging in dropout screens to prevent stochastic drift noise.'],
      source: 'local_expert_engine',
    };
  }

  if (/scopit|稀有(?:细胞)?亚群捕获|rare\s+(?:cell\s+)?subpopulation|空间转录组.*(?:fov|视野|roi)|spatial\s+(?:transcriptom|omics)|merfish|xenium|cosmx|codex/i.test(text)) {
    const isSpatialFov = /fov|视野|\broi\b|merfish|xenium|cosmx|codex|空间转录组.*比较|spatial.*niche/i.test(text) && !/scopit/i.test(text);
    params.designMode = isSpatialFov ? 'spatial_fov_roi' : 'scopit_rare_subpop';
    return {
      procedureId: 'spatial-scopit-fov-design',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到单细胞稀有亚群捕获（SCOPIT）或空间组学多视野（FOV/ROI）设计，已匹配 Davis et al. (2019) / Baker et al. (2023) 引擎。',
      rationaleEn: 'Detected SCOPIT rare cell-subpopulation capture or multi-FOV spatial omics study; matched Davis et al. (2019) / Baker et al. (2023) engine.',
      auditNotesZh: ['多患者空间组学组间检验须以独立患者组织标本为统计单元，切勿将同一切片的多个 FOV 视为独立样本。'],
      auditNotesEn: ['Spatial omics group comparisons must treat biological specimens—not individual FOVs within the same tissue—as independent replicates.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bewas\b|表观基因组|甲基化芯片|dna\s+methylation|epicv?2?\b|450k|delta\s*beta|Δβ/i.test(text)) {
    params.ewasDesign = /双生子|twin|配对|前后对照|paired|longitudinal/i.test(text)
      ? 'paired_longitudinal_beta'
      : 'case_control_beta';
    if (!params.alpha) params.alpha = /450k/i.test(text) ? 2.4e-7 : 9e-8;
    return {
      procedureId: 'ewas-methylation-power',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到 DNA 甲基化芯片表观基因组关联研究（EWAS），已匹配 Mansell et al. (2019, EPIC α=9e-8) / Tsai & Bell (2015) 引擎。',
      rationaleEn: 'Detected DNA methylation array EWAS study; matched Mansell et al. (2019, EPIC α=9e-8) / Tsai & Bell (2015) engine.',
      auditNotesZh: ['全血或混合组织 EWAS 建议预留细胞组分反卷积（如 Houseman / EpiDISH）协变量共线性引起的方差膨胀。'],
      auditNotesEn: ['Account for Houseman/EpiDISH cell-type deconvolution covariates when exposure shifts tissue cell proportions.'],
      source: 'local_expert_engine',
    };
  }

  if (/greml|gcta|snp[\s-]*heritability|snp\s*遗传度|多基因风险评分|polygenic\s+risk\s+score|\bprs\b|avengeme/i.test(text)) {
    params.geneticMethod = /\bprs\b|polygenic\s+risk\s+score|多基因风险评分|avengeme/i.test(text)
      ? 'prs_target_avengeme'
      : /病例对照|case[\s-]*control|liability|易感性/i.test(text)
        ? 'greml_case_control'
        : 'greml_quantitative';
    const h2M = text.match(/(?:h\^?2|遗传度|heritability)\s*[=:约为]?\s*(0\.\d+)/i);
    if (h2M) params.h2Snp = Number(h2M[1]);
    return {
      procedureId: 'greml-prs-heritability',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到无关个体 GCTA-GREML SNP 遗传度或多基因风险评分（PRS）验证队列设计，已匹配 Visscher et al. (2014) / Dudbridge (2013, AVENGEME) 引擎。',
      rationaleEn: 'Detected GCTA-GREML SNP-heritability or Polygenic Risk Score (PRS) target cohort design; matched Visscher et al. (2014) / Dudbridge (2013) engine.',
      auditNotesZh: ['GCTA-GREML 标准误与总样本量 N 成反比（SE ≈ 316/N），而 PRS 预测解释度同时受外部发现集训练样本量 N_train 制约。'],
      auditNotesEn: ['GCTA-GREML SE scales inversely with N (~316/N), while PRS predictive R² attenuates when discovery GWAS training N_train is finite.'],
      source: 'local_expert_engine',
    };
  }

  if (/pmsampsize|pmvalsampsize|\briley\b|tripod|临床预测模型|风险预测模型|clinical\s+prediction\s+model|prognostic\s+model.*shrinkage/i.test(text)) {
    params.modelStage = /外部验证|external\s+validation|pmvalsampsize/i.test(text)
      ? 'binary_external_validation'
      : /生存|time[\s-]*to[\s-]*event|\bcox\b/i.test(text)
        ? 'survival_development'
        : /连续|线性预测|continuous/i.test(text)
          ? 'continuous_development'
          : 'binary_development';
    return {
      procedureId: 'prediction-model-riley',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多变量临床预测模型 / 医疗 AI 开发或外部验证需求，已匹配 TRIPOD+AI 推荐的 Riley et al. (2019/2020/2024, pmsampsize / pmvalsampsize) 引擎。',
      rationaleEn: 'Detected multivariable clinical prediction / AI risk model design; matched TRIPOD+AI Riley et al. (2019/2020/2024, pmsampsize / pmvalsampsize) engine.',
      auditNotesZh: ['候选参数自由度 P 须包含变量筛选前考虑的全部多分类哑变量、非线性样条（RCS）节点及交互项，切勿沿用粗糙的 10 EPV 经验法则。'],
      auditNotesEn: ['Count all candidate dummy terms, nonlinear spline knots, and interactions in P prior to variable selection rather than using the outdated 10-EPV heuristic.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bsimon\b.*(?:two[\s-]*stage|两阶段|phase\s*ii|optimal|minimax)|两阶段.*(?:minimax|optimal|单臂)/i.test(text)) {
    params.designCriterion = /minimax|极小化最大/i.test(text)
      ? 'minimax'
      : /admissible|容许/i.test(text)
        ? 'admissible'
        : 'optimal';
    return {
      procedureId: 'simon-two-stage-phase2',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到肿瘤 II 期单臂 Simon 两阶段无效早停设计，已匹配 Simon (1989) Optimal / Minimax 与 Jung (2004) 精确二项枚举引擎。',
      rationaleEn: "Detected Phase II single-arm Simon's two-stage design; matched Simon (1989) exact Optimal / Minimax / Admissible binomial enumeration engine.",
      auditNotesZh: ['Optimal 准则最小化无效药物下的期望暴露受试者数 EN(p₀)，而 Minimax 准则最小化最大计划入组例数 N。'],
      auditNotesEn: ['Optimal minimizes expected enrollment EN(p₀) when a therapy is inactive, whereas Minimax minimizes maximum total sample size N.'],
      source: 'local_expert_engine',
    };
  }

  if (/proportional[\s-]*odds|比例优势|有序(?:多)?分类|modified\s+rankin|\bmrs\b.*(?:卒中|stroke|shift|偏移)|whitehead/i.test(text)) {
    params.hypothesis = isNI ? 'non_inferiority' : 'inequality';
    return {
      procedureId: 'ordinal-proportional-odds',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到有序多分类比例优势比（如卒中 mRS 量表偏移）临床试验设计，已匹配 Whitehead (1993, Hmisc::posamsize) 累积 Logit 引擎。',
      rationaleEn: 'Detected ordered categorical proportional-odds (mRS / ordinal shift) design; matched Whitehead (1993, Hmisc::posamsize) cumulative logit engine.',
      auditNotesZh: ['保留全量表有序等级信息（而非生硬二分类截断）通常可在相同临床效应下节省 20%~30% 随机化样本量。'],
      auditNotesEn: ['Analyzing the full ordered scale via proportional odds typically saves 20%-30% sample size compared with arbitrary binary dichotomization.'],
      source: 'local_expert_engine',
    };
  }

  if (/fine[\s-]*gray|竞争风险|competing\s+risk|subdistribution\s+hazard|\bshr\b/i.test(text)) {
    return {
      procedureId: 'competing-risks-fine-gray',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到存在竞争风险事件的生存分析设计，已匹配 Fine & Gray (1999) / Latouche et al. (2004) 亚分布风险比（sHR）引擎。',
      rationaleEn: 'Detected competing-risks time-to-event design; matched Fine & Gray (1999) / Latouche et al. (2004) subdistribution hazard ratio (sHR) engine.',
      auditNotesZh: ['当非目标死因或移植相关死亡等竞争事件发生率较高时，请使用真实累积发生率（CIF）而非传统 1-KM 估计规划主事件数。'],
      auditNotesEn: ['Specify true Cause-1 Cumulative Incidence Function (CIF) rather than 1 - Kaplan-Meier, which overestimates event incidence under competing risks.'],
      source: 'local_expert_engine',
    };
  }

  if (/\brmst\b|限制性平均生存|restricted\s+mean\s+survival|延迟起效|delayed\s+(?:treatment\s+)?(?:effect|separation)|非比例风险/i.test(text)) {
    params.hypothesis = isNI ? 'non_inferiority' : 'inequality';
    return {
      procedureId: 'rmst-nonph-survival',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到非比例风险 / 免疫治疗延迟分离限制性平均生存时间（ΔRMST）设计，已匹配 Royston & Parmar (2013) / Luo et al. (2019, SSRMST) 引擎。',
      rationaleEn: 'Detected non-proportional hazards / delayed-effect Restricted Mean Survival Time (ΔRMST) design; matched Royston & Parmar (2013) / Luo et al. (2019) engine.',
      auditNotesZh: ['请确保总试验随访跨度（入组期 + 最短继续随访期）覆盖预设里程碑时间窗 τ，以保证 τ 处 Kaplan-Meier 积分可识别。'],
      auditNotesEn: ['Ensure maximum follow-up (accrual + minimum follow-up) exceeds milestone horizon τ so Kaplan-Meier RMST(τ) is identifiable without tail extrapolation.'],
      source: 'local_expert_engine',
    };
  }

  if (/mixture\s+cure|混合治愈|长期治愈率|long[\s-]*term\s+cure|cure[\s-]*(?:fraction|model|plateau|survival)|nphmc|\bcar-?t\b.*治愈/i.test(text)) {
    return {
      procedureId: 'mixture-cure-survival',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到具有长期临床治愈平台期的混合治愈生存试验设计，已匹配 Wang, Zhang & Lu (2012, NPHMC) 比例风险混合治愈引擎。',
      rationaleEn: 'Detected curative plateau survival trial; matched Wang, Zhang & Lu (2012, NPHMC) proportional-hazards mixture cure engine.',
      auditNotesZh: ['治愈模型试验需规划充分的末例继续随访期（通常 ≥ 2~3 倍未治愈亚群中位复发时间），以便可靠区分长期治愈平台与潜伏期延缓。'],
      auditNotesEn: ['Plan mature follow-up (≥ 2-3× uncured median event time) to distinguish long-term cure plateau gains from uncured latency delays.'],
      source: 'local_expert_engine',
    };
  }

  if (/匹配病例对照|matched\s+case[\s-]*control|dupont|epi\.sscc|嵌套病例对照|nested\s+case[\s-]*control/i.test(text)) {
    return {
      procedureId: 'matched-case-control-dupont',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到 1:M 个体匹配或队列嵌套病例对照研究，已匹配 Dupont (1988, epiR::epi.sscc) 含对内暴露相关性 φ 的精确引擎。',
      rationaleEn: 'Detected 1:M matched / nested case-control study; matched Dupont (1988, epiR::epi.sscc) correlated-exposure engine.',
      auditNotesZh: ['缺乏先验匹配暴露相关性时，Dupont (1988) 建议保守取 φ = 0.20，避免独立性假设（φ = 0）低估所需病例匹配集数量。'],
      auditNotesEn: ['When within-pair exposure correlation φ is unknown, Dupont (1988) recommends setting φ = 0.20 rather than assuming independence (φ = 0).'],
      source: 'local_expert_engine',
    };
  }

  if (/倾向(?:性)?评分|propensity\s+score|\biptw\b|overlap\s+weight|重叠权重|目标试验模拟|target\s+trial\s+emulation/i.test(text)) {
    params.weightEstimand = /overlap|重叠权重|\bato\b/i.test(text)
      ? 'overlap_ato'
      : /\batt\b/i.test(text)
        ? 'iptw_att'
        : /matching\s+weight|匹配权重/i.test(text)
          ? 'matching_atm'
          : 'iptw_ate';
    return {
      procedureId: 'propensity-score-iptw-power',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到观察性真实世界倾向性评分加权 / 目标试验模拟因果推断设计，已匹配 Austin (2021) / Li, Thomas & Li (2019) Kish 有效样本量引擎。',
      rationaleEn: 'Detected observational propensity-score weighting / Target Trial Emulation study; matched Austin (2021) / Li et al. (2019) Kish VIF & ESS engine.',
      auditNotesZh: ['当倾向性评分区分度 C_PS ≥ 0.80（强混杂）时，传统 IPTW 易受极端权重膨胀影响，改用重叠权重（Overlap Weights）可显著提升有效样本量 ESS。'],
      auditNotesEn: ['When PS C-statistic ≥ 0.80 (strong confounding), Overlap Weights (ATO) avoid extreme-weight inflation and preserve much higher effective sample size than IPTW-ATE.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bsmart\b.*(?:动态|自适应|dtr|regime|两阶段)|动态治疗策略|dynamic\s+treatment\s+regime|微随机|micro[\s-]*randomized|\bmrt\b.*(?:mhealth|push|prompt|wearable|decision)|jitai/i.test(text)) {
    params.adaptiveTrialType = /微随机|micro[\s-]*randomized|\bmrt\b|jitai/i.test(text)
      ? 'mrt_proximal_excursion'
      : 'smart_two_stage_dtr';
    return {
      procedureId: 'smart-mrt-adaptive-design',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到序贯多阶段适应性随机试验（SMART）或数字医疗微随机试验（MRT），已匹配 Murphy (2005) / Liao et al. (2016, MRTSampleSize) 引擎。',
      rationaleEn: 'Detected two-stage SMART dynamic treatment regime or mHealth Micro-Randomized Trial (MRT); matched Murphy (2005) / Liao et al. (2016) engine.',
      auditNotesZh: ['微随机试验（MRT）务必如实估计受试者平均可接收推送可用率（τ_avail < 1），可用率减半会使所需入组人数近似翻倍。'],
      auditNotesEn: ['In mHealth MRTs, account realistically for participant availability τ_avail < 1; halving availability approximately doubles required participants.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bmrmc\b|多阅片者|multi[\s-]*reader|obuchowski|concordance\s+correlation|一致性相关系数|\bccc\b.*(?:lin|一致|assay|平台)/i.test(text)) {
    params.studyModality = /\bmrmc\b|多阅片者|multi[\s-]*reader|obuchowski/i.test(text)
      ? 'mrmc_obuchowski_roc'
      : 'lin_ccc_assay';
    return {
      procedureId: 'ccc-and-mrmc-diagnostic',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多阅片者多病例（MRMC）影像诊断 ROC 或 Lin 一致性相关系数（CCC）验证研究，已匹配 Obuchowski-Rockette-Hillis / Lin (1989) 引擎。',
      rationaleEn: "Detected Multi-Reader Multi-Case (MRMC) imaging ROC or Lin's Concordance Correlation (CCC) validation study; matched Obuchowski-Rockette-Hillis / Lin (1989) engine.",
      auditNotesZh: ['MRMC 影像研究中阅片医师人数 J 与病例数 N 共同决定统计把握度上限，请同时核查结果中的固定阅片人数理论最大把握度。'],
      auditNotesEn: ['In MRMC reader studies, finite reader count J imposes an asymptotic power ceiling even as case N grows; inspect maxPowerInfiniteCasesAtJ in summary metrics.'],
      source: 'local_expert_engine',
    };
  }

  // Multi-Omics & Statistical Genetics Specialized Detectors (v0.3.0)
  if (/scrna|single[\s-]*cell|单细胞|pseudobulk|scpower|cells\s*\/\s*donor|细胞\s*\/\s*供体/i.test(text)) {
    const cellsM = text.match(/(\d{3,6})\s*(?:个)?(?:单)?细胞|(\d{3,6})\s*cells/i);
    if (cellsM) params.cellsPerDonor = Number(cellsM[1] || cellsM[2]);
    const readsM = text.match(/(\d{4,6})\s*reads\s*\/\s*cell/i);
    if (readsM) params.readsPerCell = Number(readsM[1]);
    const piM = extractPercentOrDecimal(
      text,
      /(?:亚群占比|proportion|frequency|π)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%/i
    );
    if (piM && piM > 0 && piM <= 1) params.cellTypeFreq = Number(piM.toFixed(4));
    const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (fcM) params.foldChange = Number(fcM[1]);
    const cvM = text.match(/cv\s*[=:约为]?\s*(0\.\d+)/i);
    if (cvM) params.cvDonorBio = Number(cvM[1]);
    return {
      procedureId: 'scrnaseq-pseudobulk-design',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多供体单细胞转录组（scRNA-Seq）Pseudobulk 实验设计需求，已匹配 Schmid et al. (2021, scPower) 分层表达检出与预算优化引擎。',
      rationaleEn: 'Detected multi-donor scRNA-seq pseudobulk study; matched Schmid et al. (2021, scPower) hierarchical expression + DE optimization engine.',
      auditNotesZh: ['单细胞组间比较必须以独立供体（donor）而非单细胞作为生物学重复单元（Zimmerman et al. 2021），否则伪重复会导致假阳性率严重膨胀。'],
      auditNotesEn: ['Multi-donor scRNA-seq comparisons must treat biological donors—not individual cells—as the unit of replication to prevent pseudoreplication inflation.'],
      source: 'local_expert_engine',
    };
  }

  if (/孟德尔随机化|mendelian\s+randomization|\bmrnd\b|\b2sls\b.*(?:snp|工具变量|instrument)|工具变量.*(?:\bor\b|因果)/i.test(text)) {
    const r2M = text.match(/r\^?2(?:_?(?:zx|xz))?\s*[=:约为]?\s*(0\.\d+|\d+(?:\.\d+)?\s*%)/i);
    if (r2M) {
      const raw = r2M[1];
      params.r2InstrumentXz = raw.includes('%')
        ? Number(parseFloat(raw) / 100)
        : Number(raw);
    }
    const kM = text.match(/(\d{1,4})\s*(?:个)?(?:独立)?(?:遗传)?(?:工具(?:变量)?)?\s*snps?/i);
    if (kM) params.numInstrumentsK = Number(kM[1]);
    const orM = text.match(/\bor\s*[=:约为]?\s*(\d+\.\d+)/i);
    if (orM) {
      params.outcomeScale = 'binary_burgess';
      params.orPerSdExposure = Number(orM[1]);
    }
    const kFrac = extractPercentOrDecimal(
      text,
      /(?:病例占比|case\s+fraction|proportion\s+of\s+cases)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i
    );
    if (kFrac && kFrac > 0 && kFrac < 1) params.caseFractionK = Number(kFrac.toFixed(3));
    return {
      procedureId: 'mendelian-randomization-mrnd',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到孟德尔随机化（Mendelian Randomization）遗传工具变量因果推断设计，已匹配 Brion et al. (2013, mRnd) / Burgess (2014) 引擎。',
      rationaleEn: 'Detected Mendelian Randomization causal IV study; matched Brion et al. (2013, mRnd) / Burgess (2014) non-centrality engine.',
      auditNotesZh: ['请同时核查结果表中的第一阶段工具强度 F 统计量，确保 F ≥ 10 以规避弱工具变量偏倚（Stock & Yogo 2002）。'],
      auditNotesEn: ['Verify first-stage instrument F-statistic ≥ 10 in summary metrics to avoid weak-instrument bias.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bskat\b|罕见变异|rare[\s-]*variant|外显子.*(?:burden|聚合|基因负担)|\bplof\b/i.test(text)) {
    params.regionTest = /\bburden\b|负担|单向/i.test(text) && !/\bskat\b/i.test(text) ? 'burden' : 'skat';
    const jM = text.match(/(?:j\s*[=:]\s*|(\d{1,3})\s*个罕见变异|(\d{1,3})\s*rare\s+variants)/i);
    if (jM) {
      const num = Number(jM[1] || jM[2] || text.match(/j\s*[=:]\s*(\d{1,3})/i)?.[1]);
      if (Number.isFinite(num) && num > 0) params.numVariants = num;
    }
    if (!params.alpha) params.alpha = 2.5e-6;
    return {
      procedureId: 'rare-variant-burden-skat',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到外显子/全基因组测序罕见变异基因区域聚合分析，已匹配 Lee et al. (2012) Burden / SKAT（Liu-Tang-Zhang 四阶累积量）引擎。',
      rationaleEn: 'Detected WES/WGS rare-variant gene/region study; matched Lee et al. (2012) Burden & SKAT variance-component engine.',
      auditNotesZh: ['当功能区域同时存在致病与保护性双向变异或中性变异占比较高时，SKAT 方差成分核检验把握度显著优于单向叠加 Burden 检验。'],
      auditNotesEn: ['SKAT preserves power when causal rare variants have mixed protective/deleterious directions, whereas unidirectional Burden loses power.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bgwas\b|全基因组关联|cochran[\s-]*armitage|\beqtl\b|\bpqtl\b|5e-8|5\s*[×x]\s*10\^?-8/i.test(text)) {
    const isQtl = /\beqtl\b|\bpqtl\b|数量性状|quantitative\s+trait|heritability|遗传度/i.test(text);
    params.traitMode = isQtl ? 'quantitative_qtl' : 'case_control_trend';
    const rafM = text.match(/(?:raf|maf|p_?a|风险等位基因频率)\s*[=:约为]?\s*(0\.\d+)/i);
    if (rafM) params.riskAlleleFreqPa = Number(rafM[1]);
    const prevM = extractPercentOrDecimal(
      text,
      /(?:患病率|prevalence)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i
    );
    if (prevM && prevM > 0 && prevM < 0.9) params.prevalencePd = Number(prevM.toFixed(4));
    const grrM = text.match(/(?:grr|rr_?aa|相对风险)\s*[=:约为]?\s*(\d+\.\d+)/i);
    if (grrM) params.rrAa = Number(grrM[1]);
    const h2M = text.match(/(?:h\^?2|遗传度|heritability)\s*[=:约为]?\s*(0\.\d+)/i);
    if (h2M) params.snpHeritabilityH2 = Number(h2M[1]);
    if (!params.alpha) params.alpha = 5e-8;
    return {
      procedureId: 'gwas-association-power',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到全基因组关联研究（GWAS / QTL）设计，已匹配 Purcell et al. (2003, GPC) 双位点 LD Cochran-Armitage 趋势检验与 QTL 引擎。',
      rationaleEn: 'Detected GWAS / molecular QTL association design; matched Purcell et al. (2003, GPC) LD Cochran-Armitage trend & QTL engine.',
      auditNotesZh: ['全基因组芯片/插补常见变异关联分析标准显著性阈值为 α = 5×10⁻⁸（约等效于百万独立单倍型块 Bonferroni 校正）。'],
      auditNotesEn: ['Standard genome-wide significance α = 5×10⁻⁸ accounts for ~1,000,000 effective independent common-variant tests.'],
      source: 'local_expert_engine',
    };
  }

  if (/permanova|微生物组|菌群|microbiome|metagenom|宏基因组|16s\b|unifrac|bray[\s-]*curtis|dirichlet[\s-]*multinomial/i.test(text)) {
    const isDm = /dirichlet|过度离散.*菌|taxa\s+count|\bhmp\b/i.test(text);
    params.communityModel = isDm ? 'dirichlet_multinomial' : 'permanova_omega2';
    const omM = text.match(/(?:ω\^?2|omega\^?2)\s*[=:约为]?\s*(0\.\d+)/i);
    if (omM) params.omega2 = Number(omM[1]);
    return {
      procedureId: 'microbiome-permanova-dmm',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到微生物组 / 空间群落组成设计，已匹配 Kelly et al. (2015, micropower) PERMANOVA ω² 与 La Rosa et al. (2012) Dirichlet-Multinomial 引擎。',
      rationaleEn: 'Detected microbiome / spatial community composition study; matched Kelly et al. (2015) PERMANOVA ω² & La Rosa et al. (2012) Dirichlet-Multinomial engine.',
      auditNotesZh: ['存在个体间生物过度离散 θ > 0 时，单纯增加 16S/宏基因组测序深度存在信息上限（1/θ），扩大独立受试者样本量才是提升把握度的关键。'],
      auditNotesEn: ['Under biological overdispersion θ > 0, effective information per specimen saturates at 1/θ regardless of sequencing depth; add biological subjects to raise power.'],
      source: 'local_expert_engine',
    };
  }

  if (
    /(?:bulk\s+)?rna-?seq|rnaseqpower|负二项.*(?:转录组|基因|测序)|(?:测序深度|read\s+depth|coverage).*rna/i.test(text) &&
    /depth|测序深度|负二项|negative\s+binomial|rnaseqpower|\bcv\b/i.test(text)
  ) {
    const hasFdrGenes = /\bfdr\b|(\d{3,6})\s*个?(?:表达)?基因|(\d{3,6})\s+genes/i.test(text);
    params.testScale = hasFdrGenes ? 'nb_bh_fdr' : 'hart_single';
    const depM = text.match(/(?:depth|测序深度|coverage)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (depM) params.readDepth = Number(depM[1]);
    const cvM = text.match(/cv\s*[=:约为]?\s*(0\.\d+)/i);
    if (cvM) params.cvBio1 = Number(cvM[1]);
    const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (fcM) params.foldChange = Number(fcM[1]);
    const mG = text.match(/(\d{3,6})\s*个?(?:表达)?基因|(\d{3,6})\s+genes/i);
    if (mG) params.totalGenes = Number(mG[1] || mG[2]);
    return {
      procedureId: 'rnaseq-nb-de',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到纳入测序深度与生物学变异系数 CV 的负二项计数 Bulk RNA-Seq 实验设计，已匹配 Hart et al. (2013, RNASeqPower) / BH-FDR 引擎。',
      rationaleEn: 'Detected Negative Binomial count Bulk RNA-seq design with sequencing depth and biological CV; matched Hart et al. (2013, RNASeqPower) / BH-FDR engine.',
      auditNotesZh: ['根据 Hart et al. (2013)，当单基因平均覆盖深度超过 5/CV² 后继续加深测序收益极小，优先增加生物学重复 n 可显著降低假阴性。'],
      auditNotesEn: ['Per Hart et al. (2013), sequencing deeper than 5/CV² reads/gene yields diminishing returns compared with adding biological replicates.'],
      source: 'local_expert_engine',
    };
  }

  if (/rna-?seq|微阵列|microarray|转录组|差异表达|\bfdr\b.*基因|组学/i.test(text)) {
    const mG = text.match(/(\d{3,6})\s*个?(?:表达)?基因|testing\s+(\d{3,6})\s+genes/i);
    if (mG) params.totalGenes = Number(mG[1] || mG[2]);
    const deG = text.match(/(?:预计|约|with)\s*(\d{1,5})\s*个?(?:真实)?(?:差异|expected\s+de)/i);
    if (deG) params.deGenes = Number(deG[1]);
    return {
      procedureId: 'microarray-rnaseq-fdr',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到高通量转录组/组学多重假设检验 FDR 控制需求，已匹配 Jung (2005) 精确 t 分布假发现率样本量模块。',
      rationaleEn: 'Detected high-dimensional omics FDR differential expression study; matched Jung (2005) Benjamini-Hochberg FDR engine.',
      auditNotesZh: ['高维组学小样本场景（n < 30/组）务必采用精确非中心 t 分布（已默认启用），正态 Z 近似会低估每组 1~2 例生物学重复。'],
      auditNotesEn: ['Exact non-central t distribution (enabled by default) avoids the 1-2 replicate underestimation of normal approximation at small n.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bcrm\b|持续重新评估|最大耐受剂量|\bmtd\b|剂量探索|后验概率决策/i.test(text)) {
    params.bayesianMode = /\bcrm\b|持续重新评估|\bmtd\b|剂量/i.test(text) ? 'phase1_crm' : 'posterior_two_arm';
    return {
      procedureId: 'bayesian-crm-and-posterior',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到贝叶斯临床试验 / I 期肿瘤 CRM 剂量探索设计，已匹配 Spiegelhalter (2004) / Cheung (2013) 模块。',
      rationaleEn: 'Detected Bayesian posterior / Phase I CRM dose-finding design; matched Spiegelhalter (2004) / Cheung (2013) engine.',
      auditNotesZh: ['I 期 CRM 设计样本量通常受限于正确选出 MTD 的平均概率（PCS ≥ 60%~70%），建议最终方案配合多毒性骨架敏感性模拟确认。'],
      auditNotesEn: ['Phase I CRM cohort size targets Probability of Correct MTD Selection (PCS); verify across plausible skeleton toxicity scenarios.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bmams\b|多臂多阶段|平台试验|platform\s+trial/i.test(text)) {
    return {
      procedureId: 'mams-platform-design',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多臂多阶段平台试验（MAMS），已匹配 Magirr, Jaki & Whitehead (2012) 共享对照 FWER 控制模块。',
      rationaleEn: 'Detected Multi-Arm Multi-Stage (MAMS) platform trial; matched Magirr, Jaki & Whitehead (2012) engine.',
      auditNotesZh: ['共享对照组分配比设为 √G : 1（Dunnett 最优分配）可进一步降低总入组患者数。'],
      auditNotesEn: ['Allocating √G patients to the shared control arm minimizes total platform sample size.'],
      source: 'local_expert_engine',
    };
  }

  if (/共同主要终点|co-?primary|多重主要终点/i.test(text)) {
    params.decisionRule = /至少一个|at\s+least\s+one/i.test(text) ? 'at_least_one' : 'co_primary_all';
    return {
      procedureId: 'co-primary-multiple-endpoints',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到共同主要终点 / 多重主要终点设计，已匹配 Sozu et al. (2015) 多维正态积分引擎。',
      rationaleEn: 'Detected Co-Primary / Multiple Primary endpoints; matched Sozu et al. (2015) multivariate normal quadrature engine.',
      auditNotesZh: ['共同主要终点（All Must Win）无需拆分 α（单侧仍用 0.025），但需控制 II 类错误膨胀（联合把握度随终点正相关 ρ 升高而提升）。'],
      auditNotesEn: ['Co-primary endpoints require no alpha splitting (one-sided α = 0.025), while accounting for inter-endpoint correlation mitigates Type II error inflation.'],
      source: 'local_expert_engine',
    };
  }

  if (/中介效应|间接路径|间接效应|mediation|sobel/i.test(text)) {
    return {
      procedureId: 'mediation-indirect-effect',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到中介效应间接路径（X → M → Y）分析，已匹配 Fritz & MacKinnon (2007) 联合显著性 / Sobel 模块。',
      rationaleEn: 'Detected mediation indirect pathway (a·b); matched Fritz & MacKinnon (2007) engine.',
      auditNotesZh: ['Fritz & MacKinnon (2007) 证实联合显著性法（Joint-Significance）样本量与偏差校正 Bootstrap 最接近，而传统 Sobel 法偏保守。'],
      auditNotesEn: ['Joint-Significance closely matches bias-corrected bootstrap mediation power, whereas first-order Sobel is conservative.'],
      source: 'local_expert_engine',
    };
  }

  if (/零膨胀|两部分模型|半连续|two-?part|zero-?inflated/i.test(text)) {
    return {
      procedureId: 'two-part-semicontinuous',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到零膨胀半连续结局，已匹配 Lachenbruch (2001) 两部分联合 χ²(df=2) 模块。',
      rationaleEn: 'Detected zero-inflated semicontinuous outcome; matched Lachenbruch (2001) 2-df two-part model.',
      auditNotesZh: ['对正偏态阳性连续结局（如医疗支出），建议先对非零观测做自然对数变换后再输入对数均值与标准差。'],
      auditNotesEn: ['For right-skewed positive outcomes (e.g. healthcare expenditure), specify log-scale positive means and SDs.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bcpk\b|过程能力|制程能力|六西格玛|process\s+capability/i.test(text)) {
    return {
      procedureId: 'quality-control-cpk',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到工业/CMC 质量控制过程能力指数验证，已匹配 Bissell (1990) Cpk/Cp 模块。',
      rationaleEn: 'Detected CMC / Six-Sigma process capability validation; matched Bissell (1990) Cpk/Cp module.',
      auditNotesZh: ['制药工艺验证（FDA Process Validation Stage 3）常以单侧 95% 置信下限证明真实 Cpk > 1.33。'],
      auditNotesEn: ['Pharmaceutical CMC process qualification typically tests H0: Cpk ≤ 1.33 at one-sided α = 0.05.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bkappa\b|评价者.*一致/i.test(text)) {
    return {
      procedureId: 'cohen-kappa-agreement',
      solveTarget: 'sample_size',
      params,
      rationaleZh: "识别到分类评价者间一致性检验，已匹配 Cantor (1996) / Donner & Eliasziw Cohen's Kappa 模块。",
      rationaleEn: "Detected categorical inter-rater agreement; matched Cohen's Kappa module.",
      auditNotesZh: ['Kappa 方差强烈依赖于阳性特征在人群中的基础率 π（越偏离 50% 所需样本量越大），请核实预期阳性流行率。'],
      auditNotesEn: ["Kappa variance increases sharply when trait prevalence deviates from 0.50; verify expected prevalence π."],
      source: 'local_expert_engine',
    };
  }

  if (/灵敏度.*特异度|敏感度.*特异度|sensitivity.*specificity/i.test(text)) {
    const prev = extractPercentOrDecimal(text, /(?:患病率|prevalence)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%/i);
    if (prev && prev > 0.005 && prev < 0.99) params.prevalence = Number(prev.toFixed(3));
    return {
      procedureId: 'diagnostic-sensitivity-specificity',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到前瞻性诊断试验灵敏度与特异度双指标联合评价，已匹配 Buderer (1996) 患病率加权模块。',
      rationaleEn: 'Detected joint diagnostic Sensitivity & Specificity cohort study; matched Buderer (1996) prevalence-adjusted engine.',
      auditNotesZh: ['低患病率人群中总入组筛查人数主要由阳性病例组（灵敏度检验）主导，请确保金标准确诊阳性例数充足。'],
      auditNotesEn: ['In low-prevalence screening cohorts, total enrollment N is driven by diseased cases required to power Sensitivity.'],
      source: 'local_expert_engine',
    };
  }

  if (/容忍区间|医学参考值|参考区间|tolerance\s+interval|clsi|先导试验|预试验|pilot\s+study/i.test(text)) {
    params.intervalMode = /先导|预试验|pilot/i.test(text)
      ? 'pilot_variance_bound'
      : /正态容忍|normal\s+tolerance|howe/i.test(text)
        ? 'normal_tolerance'
        : 'nonparametric_wilks';
    return {
      procedureId: 'intervals-tolerance-exponential-pilot',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到容忍区间 / 医学参考值范围 / 先导预试验场景，已匹配 Wilks-CLSI / Howe / Browne 精确区间模块。',
      rationaleEn: 'Detected Tolerance / CLSI Reference Interval or Pilot Variance study; matched exact interval & pilot module.',
      auditNotesZh: ['临床检验医学建立正常参考值范围（CLSI EP28-A3c）推荐采用非参数次序统计量法，无需正态分布假设。'],
      auditNotesEn: ['CLSI EP28-A3c recommends distribution-free order-statistic reference intervals for clinical laboratory analytes.'],
      source: 'local_expert_engine',
    };
  }

  if (/析因|factorial|实验设计|\bdoe\b|qbd/i.test(text)) {
    return {
      procedureId: 'doe-factorial-and-randomization',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多因素析因实验设计（DOE / QbD），已匹配 2^(k-p) 全析因/部分析因精确非中心 F 模块。',
      rationaleEn: 'Detected multi-factor factorial Design of Experiments (DOE); matched 2^(k-p) non-central F engine.',
      auditNotesZh: ['无重复部分析因筛选设计（r=1）建议附加 3~5 个中心点（Center Points）以估计纯误差并检验响应面弯曲。'],
      auditNotesEn: ['For single-replicate fractional factorial screening (r=1), add 3-5 center points to estimate pure error and test curvature.'],
      source: 'local_expert_engine',
    };
  }

  if (/\bcmh\b|mantel-?haenszel|分层随机.*率|stratified.*proportion/i.test(text)) {
    return {
      procedureId: 'stratified-cmh-proportions',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到分层随机比例检验，已匹配 Woolson, Bean & Rojas (1986) 分层 Cochran-Mantel-Haenszel 模块。',
      rationaleEn: 'Detected stratified binary trial; matched Stratified Cochran-Mantel-Haenszel (CMH) engine.',
      auditNotesZh: ['当各中心或亚层基线发生率差异显著时，分层 CMH 检验可消除混杂偏倚并显著提高统计效能。'],
      auditNotesEn: ['When baseline control rates vary substantially across strata, CMH pooling avoids Simpson-paradox attenuation and increases power.'],
      source: 'local_expert_engine',
    };
  }

  // 1. 2x2 Cross-Over Bioequivalence (exclude diagnostic ROC AUC)
  if (
    !/\broc\b|曲线下面积|诊断/i.test(text) &&
    /生物等效|bioequivalen|\bbe\b|cmax|2\s*[x×]\s*2\s*交叉|cross-?over/i.test(text)
  ) {
    const cv = extractPercentOrDecimal(text, /cvw?\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
    if (cv) params.cvWithin = Number(cv.toFixed(4));
    const gmrM = text.match(/(?:gmr|几何均值比)\s*[=:约为]?\s*(0\.\d+|1\.\d+)/i);
    if (gmrM) params.gmr = Number(gmrM[1]);
    params.scaleMode = 'log_ratio_be';
    if (!params.alpha) params.alpha = 0.05;
    auditsZh.push('已配置 Diletti, Hauschke & Steinijans (1991) 2×2 交叉对数正态精确 Owen-Phillips 双单侧 t 积分（单侧 α = 0.05 对应 90% 置信区间）。');
    auditsEn.push('Configured exact Diletti-Hauschke-Steinijans (1991) 2×2 cross-over log-normal TOST engine (one-sided α = 0.05 for 90% BE CI).');
    return {
      procedureId: 'crossover-2x2-be',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到 2×2 交叉药代动力学/生物等效性（BE）关键词，已匹配对数正态几何均值比 TOST 模块。',
      rationaleEn: 'Detected 2×2 cross-over bioequivalence design; selected exact log-normal TOST kernel.',
      auditNotesZh: auditsZh,
      auditNotesEn: auditsEn,
      source: 'local_expert_engine',
    };
  }

  // 2. Stepped-Wedge CRT
  if (/阶梯楔形|stepped[\s-]*wedge/i.test(text)) {
    const stepsM = text.match(/(\d+)\s*(?:个)?(?:交叉)?(?:步|阶梯|steps)/i);
    if (stepsSValid(stepsM)) params.stepsS = Number(stepsM![1]);
    const mM = text.match(/(?:每期|每院|每簇|per\s+cluster[- ]period)\D{0,10}(\d+)\s*(?:例|人|patients|subjects)/i);
    if (mM) params.mPerPeriod = Number(mM[1]);
    const iccM = text.match(/icc\s*[=:约为]?\s*(0\.\d+)/i);
    if (iccM) params.icc = Number(iccM[1]);
    const sdM = text.match(/(?:标准差|sd)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (sdM) params.sd = Number(sdM[1]);
    const effM = text.match(/(?:改善|差值|improvement|effect)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (effM) params.meanDiff = Number(effM[1]);
    return {
      procedureId: 'stepped-wedge-crd',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到阶梯楔形整群随机设计（Stepped-Wedge CRT），已匹配 Hussey & Hughes (2007) 精确混合效应方差模型。',
      rationaleEn: 'Detected Stepped-Wedge CRT; matched Hussey & Hughes (2007) mixed-effects model.',
      auditNotesZh: ['注意：阶梯楔形设计的总整群数 K 须为切换步数 S 的整数倍（K = c × S）。'],
      auditNotesEn: ['Note: Total clusters K is constrained to an integer multiple of crossover steps S (K = c × S).'],
      source: 'local_expert_engine',
    };
  }

  // 3. Survival Logrank / PFS / OS
  if (/生存|pfs|os|log-?rank|中位生存|风险比|hazard\s*ratio|\bhr\b/i.test(text) && !/cox\s*回归|multivariable\s*cox/i.test(text)) {
    params.hypothesis = isNI ? 'non_inferiority' : isEquiv ? 'equivalence' : isSupMargin ? 'superiority_margin' : 'inequality';
    const hrM = text.match(/(?:hr|风险比|hazard\s*ratio)\s*[=:约为]?\s*(\d+\.\d+)/i);
    if (hrM) params.hazardRatio = Number(hrM[1]);
    const medM = text.match(/(?:中位\S{0,6}|median\s*survival)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*(?:个?月|months)?/i);
    if (medM) params.controlMedian = Number(medM[1]);
    const taM = text.match(/(?:入组期|招募期|accrual)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (taM) params.accrualTime = Number(taM[1]);
    const tfM = text.match(/(?:随访期?|follow-?up)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
    if (tfM) params.followUpTime = Number(tfM[1]);
    if (isNI && !params.alpha) params.alpha = 0.025;
    auditsZh.push('生存试验关键提示：统计把握度本质上取决于观察到的终点事件总数（Required Events），入组与随访时长将直接决定所需入组总人数。');
    auditsEn.push('Survival design note: Statistical power is driven by total observed events (D); accrual and follow-up durations govern total sample size N.');
    return {
      procedureId: 'logrank-survival',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到生存时间终点（Time-to-Event / PFS / OS / HR），已自动匹配 Schoenfeld / Lachin-Foulkes 入组随访生存模块。',
      rationaleEn: 'Detected Time-to-Event survival endpoint; matched Schoenfeld / Lachin-Foulkes Logrank module.',
      auditNotesZh: auditsZh,
      auditNotesEn: auditsEn,
      source: 'local_expert_engine',
    };
  }

  // 4. ROC AUC Diagnostic
  if (/\broc\b|\bauc\b|曲线下面积/i.test(text)) {
    const aucs = Array.from(text.matchAll(/0\.[5-9]\d*/g)).map((m) => Number(m[0])).filter((v) => v >= 0.5 && v < 1);
    if (aucs.length >= 2) {
      const sorted = [...aucs].sort((a, b) => a - b);
      params.auc0 = sorted[0];
      params.auc1 = sorted[sorted.length - 1];
    }
    if (/单侧|one-?sided/i.test(text)) params.alternative = 'one_sided';
    if (ratioMatch) {
      // If user said "阴阳性病例比 2:1"
      const r1 = Number(ratioMatch[1]);
      const r2 = Number(ratioMatch[2]);
      params.allocationRatio = /阴.*阳|control.*case/i.test(text) ? r1 / r2 : r2 / r1;
    }
    return {
      procedureId: 'roc-auc',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到诊断试验 ROC 曲线下面积（AUC）验证场景，已匹配 Hanley & McNeil (1982) 模块。',
      rationaleEn: 'Detected diagnostic ROC AUC validation study; matched Hanley & McNeil (1982) module.',
      auditNotesZh: ['建议同时核查金标准阳性组（n+）与阴性组（n-）在目标临床人群中的实际患病率以规划筛查总人数。'],
      auditNotesEn: ['Verify target population disease prevalence when planning total screening enrollment for n+ positive cases.'],
      source: 'local_expert_engine',
    };
  }

  // 5. Cluster-Randomized Parallel
  if (/整群|簇内相关|cluster/i.test(lower)) {
    const iccM = text.match(/icc\s*[=:约为]?\s*(0\.\d+)/i);
    if (iccM) params.icc = Number(iccM[1]);
    params.endpointType = /率|比例|proportion/i.test(text) ? 'binary' : 'continuous';
    return {
      procedureId: 'cluster-randomized',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到平行整群随机设计（CRD），已匹配含簇内相关 ICC 与簇水平 t 自由度校正模块。',
      rationaleEn: 'Detected parallel Cluster-Randomized Design (CRD); matched cluster-level df & ICC module.',
      auditNotesZh: ['整群随机试验若每组整群数 k < 15，务必使用簇水平 t 分布自由度（本模块已默认启用），避免正态近似低估样本量。'],
      auditNotesEn: ['With fewer than 15 clusters per arm, cluster-level t degrees of freedom (enabled here) prevent anti-conservative sample size underestimation.'],
      source: 'local_expert_engine',
    };
  }

  // 6. Proportions (Two-Sample or Single-Arm)
  if (/率|比例|缓解|治愈|响应|阳性|proportion|rate|response|cure/i.test(text)) {
    if (/单臂|单组|历史对照|目标值|single-?arm|one\s+proportion/i.test(text)) {
      const pcts = Array.from(text.matchAll(/(\d+(?:\.\d+)?)\s*%/g)).map((m) => Number(m[1]) / 100).filter((v) => v > 0.01 && v < 0.99 && v !== params.power && v !== params.dropoutRate);
      if (pcts.length >= 2) {
        const s = [...pcts].sort((a, b) => a - b);
        params.p0 = s[0];
        params.p1 = s[s.length - 1];
      }
      return {
        procedureId: 'one-proportion',
        solveTarget: 'sample_size',
        params,
        rationaleZh: '识别到单臂二分类目标值对照设计，已匹配精确二项分布枚举法（Exact Binomial）。',
        rationaleEn: 'Detected single-arm binary benchmark study; matched Exact Binomial Enumeration.',
        auditNotesZh: ['小样本单臂目标值对照设计通常建议采用精确二项分布枚举法以避免正态近似误差。'],
        auditNotesEn: ['Exact binomial enumeration is generally preferred over normal approximation for small-sample single-arm benchmark designs.'],
        source: 'local_expert_engine',
      };
    }

    params.hypothesis = isNI
      ? 'non_inferiority'
      : isEquiv
        ? 'equivalence'
        : isSupMargin
          ? 'superiority_margin'
          : 'inequality';
    params.testMethod = isNI || isEquiv || isSupMargin ? 'farrington_manning' : 'z_pooled';
    if ((isNI || isSupMargin) && !params.alpha) params.alpha = 0.025;

    const marginPct = extractPercentOrDecimal(
      text,
      /(?:界值|margin)\s*[=:约为]?\s*[+-]?(\d+(?:\.\d+)?)\s*%/i
    );
    if (marginPct) params.margin = Number(Math.abs(marginPct).toFixed(4));

    // Extract candidate group proportions (excluding power, dropout, margin)
    const allPcts = Array.from(text.matchAll(/(\d+(?:\.\d+)?)\s*%/g))
      .map((m) => Number(m[1]) / 100)
      .filter(
        (v) =>
          v > 0.01 &&
          v < 0.99 &&
          Math.abs(v - Number(params.power ?? -1)) > 1e-4 &&
          Math.abs(v - Number(params.dropoutRate ?? -1)) > 1e-4 &&
          Math.abs(v - Number(params.margin ?? -1)) > 1e-4
      );
    if (allPcts.length >= 2) {
      params.p2 = allPcts[0];
      params.p1 = allPcts[1];
    } else if (allPcts.length === 1) {
      params.p2 = allPcts[0];
      params.p1 = isNI || isEquiv ? allPcts[0] : Math.min(0.95, Number((allPcts[0] + 0.15).toFixed(2)));
    }

    if (isNI) {
      auditsZh.push('非劣效二分类终点已默认切换为文献常用的 Farrington & Manning (1990) 限制极大似然得分检验（RMLE Score），并设定单侧 α = 0.025。');
      auditsEn.push('Configured Farrington & Manning (1990) RMLE Likelihood Score test and one-sided α = 0.025 (standard convention for non-inferiority binary designs).');
    }

    return {
      procedureId: 'two-proportions',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到两独立组二分类率/比例比较设计，已匹配两独立样本率检验模块。',
      rationaleEn: 'Detected two-group binary proportion design; matched Two Independent Proportions kernel.',
      auditNotesZh: auditsZh,
      auditNotesEn: auditsEn,
      source: 'local_expert_engine',
    };
  }

  // 7. Default: Two-Sample Continuous Means (or ANOVA if k >= 3 groups mentioned)
  if (/[345三四五]\s*组|anova|多组均值|方差分析/i.test(text)) {
    return {
      procedureId: 'one-way-anova',
      solveTarget: 'sample_size',
      params,
      rationaleZh: '识别到多组（≥3组）连续指标比较，已匹配单因素方差分析（精确非中心 F 检验）。',
      rationaleEn: 'Detected multi-group continuous comparison; matched One-Way ANOVA exact non-central F test.',
      auditNotesZh: ['若后续需进行多试验臂对共同对照组的检验，建议在总 F 检验外结合 Dunnett 或 Bonferroni 调整 α。'],
      auditNotesEn: ['Consider multiplicity adjustment (e.g. Bonferroni/Dunnett) if pairwise comparisons vs control are co-primary.'],
      source: 'local_expert_engine',
    };
  }

  params.hypothesis = isNI
    ? 'non_inferiority'
    : isEquiv
      ? 'equivalence'
      : isSupMargin
        ? 'superiority_margin'
        : 'inequality';
  if ((isNI || isSupMargin) && !params.alpha) params.alpha = 0.025;
  const sdM = text.match(/(?:标准差|sd|σ)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
  if (sdM) params.sd1 = Number(sdM[1]);
  const diffM = text.match(/(?:均[值数]差|差值|difference)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
  if (diffM) params.meanDiff = Number(diffM[1]);
  const marM = text.match(/(?:界值|margin)\s*[=:约为]?\s*[+-]?(\d+(?:\.\d+)?)/i);
  if (marM) params.margin = Number(marM[1]);

  return {
    procedureId: 'two-sample-means',
    solveTarget: 'sample_size',
    params,
    rationaleZh: '已匹配两独立样本连续变量均值精确非中心 t 检验模块。',
    rationaleEn: 'Matched Two-Sample Independent Means exact non-central t-test kernel.',
    auditNotesZh: auditsZh,
    auditNotesEn: auditsEn,
    source: 'local_expert_engine',
  };
}

function stepsSValid(m: RegExpMatchArray | null): boolean {
  return Boolean(m && Number(m[1]) >= 2 && Number(m[1]) <= 30);
}

/**
 * Unified AI Biostatistician Router:
 * - Built-in offline rule engine ('none')
 * - Chrome Built-in On-Device Gemini Nano ('chrome_prompt_api')
 * - In-Browser WebGPU WebLLM ('webgpu_webllm')
 * - Optional Cloud / Local Ollama BYOK APIs ('gemini' | 'openai_compatible')
 */
export async function queryExternalBiostatLlm(
  prompt: string,
  config: LlmProviderConfig,
  onProgress?: (msg: string, ratio?: number) => void
): Promise<AiCopilotRecommendation> {
  const baseline = parseStudyDescriptionOffline(prompt);

  if (config.provider === 'none') {
    return baseline;
  }

  if (config.provider === 'chrome_prompt_api') {
    return queryChromeBuiltInPromptApi(prompt, baseline, (msg) => onProgress?.(msg));
  }

  if (config.provider === 'webgpu_webllm') {
    return queryWebGpuWebLlm(
      prompt,
      config.webllmModelKey || 'qwen2.5_1.5b',
      baseline,
      onProgress
    );
  }

  if (!config.apiKey && !config.baseUrl.includes('localhost')) {
    return baseline;
  }

  const catalogSpec = ALL_PROCEDURES.map((p) => ({
    id: p.id,
    nameEn: p.nameEn,
    params: p.parameters.map((f) => `${f.key}(default=${f.defaultValue})`).join(', '),
  }));

  const systemPrompt = `You are a PhD Clinical & Omics Biostatistician inside PARETO (Power And Resource Evaluation for Trials and Omics). Given the user's study description, pick the best procedureId from:
${JSON.stringify(catalogSpec)}
Respond ONLY with valid JSON matching:
{"procedureId": "...", "solveTarget": "sample_size", "params": {...}, "rationaleZh": "...", "rationaleEn": "...", "auditNotesZh": ["..."], "auditNotesEn": ["..."]}`;

  if (config.provider === 'gemini') {
    const geminiModel =
      config.model && config.model !== DEFAULT_OPENAI_MODEL
        ? config.model
        : DEFAULT_GEMINI_MODEL;
    const url = `https://generativelanguage.googleapis.com/v1beta/models/${encodeURIComponent(geminiModel)}:generateContent?key=${encodeURIComponent(config.apiKey)}`;
    const res = await fetch(url, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        contents: [{ role: 'user', parts: [{ text: `${systemPrompt}\n\nUser study:\n${prompt}` }] }],
        generationConfig: { responseMimeType: 'application/json' },
      }),
    });
    if (!res.ok) throw new Error(`Gemini API HTTP ${res.status}`);
    const data = await res.json();
    const rawJson = data?.candidates?.[0]?.content?.parts?.[0]?.text ?? '';
    const parsed = JSON.parse(rawJson);
    if (PROCEDURE_MAP[parsed.procedureId]) {
      return { ...parsed, source: 'llm_api' };
    }
  } else {
    const endpoint = `${config.baseUrl.replace(/\/+$/, '')}/chat/completions`;
    const headers: Record<string, string> = { 'Content-Type': 'application/json' };
    if (config.apiKey) headers.Authorization = `Bearer ${config.apiKey}`;
    const res = await fetch(endpoint, {
      method: 'POST',
      headers,
      body: JSON.stringify({
        model:
          config.model && config.model !== DEFAULT_GEMINI_MODEL
            ? config.model
            : DEFAULT_OPENAI_MODEL,
        messages: [
          { role: 'system', content: systemPrompt },
          { role: 'user', content: prompt },
        ],
        response_format: { type: 'json_object' },
      }),
    });
    if (!res.ok) throw new Error(`LLM API HTTP ${res.status}`);
    const data = await res.json();
    const content = data?.choices?.[0]?.message?.content ?? '';
    const parsed = JSON.parse(content);
    if (PROCEDURE_MAP[parsed.procedureId]) {
      return { ...parsed, source: 'llm_api' };
    }
  }

  return parseStudyDescriptionOffline(prompt);
}
