import { BookOpen, CheckCircle2, Code2, Layers, Play } from 'lucide-react';
import { useRef, useState, type KeyboardEvent, type MouseEvent, type RefObject } from 'react';
import {
  ALL_PROCEDURES,
  DESIGN_PRESETS,
  METHOD_DOMAINS,
  PROCEDURE_DOMAIN_MAP,
} from '../catalog/procedureCatalog';
import type { Language, SolveTarget } from '../engine/types';
import { APP_VERSION, getUiText, localizeText } from '../i18n/locales';

interface TutorialHelpModalProps {
  dialogRef: RefObject<HTMLDialogElement | null>;
  lang: Language;
  onLoadExample: (
    procId: string,
    presets: Record<string, number | string>,
    target?: SolveTarget
  ) => void;
}

interface TutorialCaseStudy {
  id: string;
  procedureId: string;
  solveTarget: SolveTarget;
  badgeEn: string;
  badgeZh: string;
  titleEn: string;
  titleZh: string;
  descEn: string;
  descZh: string;
  verifyHintEn: string;
  verifyHintZh: string;
  inputs: Record<string, number | string>;
}

const TUTORIAL_CASE_STUDIES: TutorialCaseStudy[] = [
  {
    id: 'tut-rnaseq-nb-grid',
    procedureId: 'rnaseq-nb-de',
    solveTarget: 'sample_size',
    badgeEn: 'Bulk RNA-Seq · Bioconductor RNASeqPower + WASM MC',
    badgeZh: 'Bulk RNA-Seq · RNASeqPower 负二项计数 + WASM 模拟',
    titleEn: '1. Transcriptome-Wide Bulk RNA-Seq Depth × Fold-Change Grid (BH-FDR = 5%)',
    titleZh: '1. 全转录组 Bulk RNA-Seq 测序深度 × 倍数多维网格设计 (BH-FDR = 5%)',
    descEn:
      'Evaluates a 2×2 Cartesian grid of per-gene read coverage (20 vs. 50 reads) and fold-change (1.5× vs. 2.0×) at biological CV = 0.40 across m = 15,000 genes (300 true DEGs). After loading, click "10,000× WASM Monte Carlo Check" to run Gamma-Poisson count simulation in WebAssembly.',
    descZh:
      '同时评估基因平均覆盖深度（20 与 50 reads）及表达倍数（1.5× 与 2.0×）组成的 2×2 网格（生物 CV = 0.40，总基因 m = 15,000，差异基因 m1 = 300）。载入后可点击「10,000 次 WASM 蒙特卡洛模拟核验」运行负二项计数模拟。',
    verifyHintEn:
      'Matches live-executed Bioconductor RNASeqPower 1.54.0 (Hart et al., 2013) outputs & Bi & Liu (2016) BH-FDR formula.',
    verifyHintZh:
      '单基因检验与实跑 Bioconductor RNASeqPower 1.54.0 (Hart et al., 2013) 输出一致，全转录组遵循 Bi & Liu (2016) BH-FDR 公式。',
    inputs: {
      testScale: 'nb_bh_fdr',
      readDepth: '20, 50',
      cvBio1: 0.4,
      cvBio2: 0,
      foldChange: '1.5, 2.0',
      totalGenes: 15000,
      deGenes: 300,
      alpha: 0.05,
      power: 0.8,
      allocationRatio: 1,
      dropoutRate: 0.1,
    },
  },
  {
    id: 'tut-scrnaseq-pseudobulk',
    procedureId: 'scrnaseq-pseudobulk-design',
    solveTarget: 'sample_size',
    badgeEn: 'Single-Cell Omics · scPower Pseudobulk & Budget Pareto',
    badgeZh: '单细胞组学 · scPower 多供体 Pseudobulk 与预算优化',
    titleEn: '2. Multi-Donor scRNA-Seq Rare (5%) vs. Abundant (15%) Cell-Type Pseudobulk Design',
    titleZh: '2. 多供体 scRNA-Seq 稀有亚群 (5%) 与常见亚群 (15%) Pseudobulk 队列设计',
    descEn:
      'Models donor-level Negative Binomial pseudobulk aggregation (4,000 cells/donor, 25,000 reads/cell, FC = 1.8) without single-cell pseudoreplication, decomposing detection probability × conditional BH-FDR power and reporting iso-budget resource allocation across donors, cells, and read depth.',
    descZh:
      '严格以供体为独立生物学重复（避免单细胞伪重复假阳性），计算 4,000 细胞/供体、25,000 reads/cell 下稀有与常见亚群所需供体样本数，并自动给出同等经费下的「供体数 × 细胞数 × 测序深度」配置。',
    verifyHintEn:
      'Implements Schmid et al. (2021, scPower) pseudobulk formula; matched-parameter DE kernel agrees with live scPower::power.de (MKmisc 2.0) within Δpower < 0.01.',
    verifyHintZh:
      '遵循 Schmid et al. (2021, scPower) 分层公式；匹配参数下 DE 内核与实跑 scPower::power.de (MKmisc 2.0) 输出差值 Δpower < 0.01（样本量结论一致）。',
    inputs: {
      cellsPerDonor: 4000,
      cellTypeFreq: '0.05, 0.15',
      readsPerCell: 25000,
      meanUmiSat: 0.15,
      minPseudobulkCount: 10,
      foldChange: 1.8,
      cvDonorBio: 0.35,
      totalGenes: 8000,
      deGenes: 160,
      libCostUsd: 450,
      seqCostPerMReadsUsd: 2.5,
      alpha: 0.05,
      power: 0.8,
      allocationRatio: 1,
      dropoutRate: 0,
    },
  },
  {
    id: 'tut-gwas-ld-5e8',
    procedureId: 'gwas-association-power',
    solveTarget: 'sample_size',
    badgeEn: 'Statistical Genetics · Purcell GPC 2-Locus LD',
    badgeZh: '统计遗传学 · Purcell GPC 双位点连锁不平衡趋势检验',
    titleEn: "3. Genome-Wide Case-Control GWAS with Indirect Tag-SNP LD (D' = 0.90, α = 5×10⁻⁸)",
    titleZh: "3. 全基因组病例对照 GWAS 间接标签位点关联设计 (D' = 0.90, α = 5×10⁻⁸)",
    descEn:
      "Computes exact 1-df non-central χ² sample size for the Cochran-Armitage linear trend test across per-allele relative risks (GRR = 1.20 vs. 1.30) under two-locus haplotype linkage disequilibrium (D' = 0.90) at genome-wide significance α = 5e-8.",
    descZh:
      "基于双位点单倍型连锁不平衡矩阵 (D' = 0.90) 与 Cochran-Armitage 趋势检验精确非中心 χ² 分布，对比等位基因相对风险 GRR = 1.20 与 1.30 在全基因组显著性阈值 α = 5e-8 下的样本量需求。",
    verifyHintEn:
      'Matches the published Purcell et al. (2003) two-locus LD trend formula and published GeneticsDesign::GPC reference value (0.396312).',
    verifyHintZh:
      '与已发表的 Purcell et al. (2003) 双位点 LD 趋势公式及 GeneticsDesign::GPC 文献算例数值 (0.396312) 一致。',
    inputs: {
      traitMode: 'case_control_trend',
      riskAlleleFreqPa: 0.2,
      prevalencePd: 0.05,
      geneticModel: 'multiplicative',
      rrAa: '1.20, 1.30',
      markerFreqPb: 0.2,
      ldDprime: 0.9,
      alpha: 5e-8,
      power: 0.8,
      allocationRatio: 1,
      dropoutRate: 0,
    },
  },
  {
    id: 'tut-wes-skat-rare',
    procedureId: 'rare-variant-burden-skat',
    solveTarget: 'sample_size',
    badgeEn: 'WES/WGS Sequencing · SKAT 4-Cumulant Liu Method',
    badgeZh: '外显子/全基因组测序 · SKAT 罕见变异双向核检验',
    titleEn: '4. Exome-Wide Gene-Region Rare-Variant SKAT with Bidirectional Protective Variants (α = 2.5×10⁻⁶)',
    titleZh: '4. 外显子组基因区域罕见变异 SKAT 双向效应（含 50% 保护性变异）样本量 (α = 2.5×10⁻⁶)',
    descEn:
      'Uses exact 4-cumulant Liu-Tang-Zhang non-central χ² quadratic-form matching for J = 25 rare variants (mean MAF = 0.2%, 40% causal, 50% protective) across ~20,000 protein-coding genes (α = 2.5e-6).',
    descZh:
      '采用 Liu-Tang-Zhang 四阶累积量非中心 χ² 混合二次型算法，针对含 50% 保护性双向罕见变异的基因区域（J = 25, 平均 MAF = 0.2%, α = 2.5e-6）求解外显子组测序样本量。',
    verifyHintEn:
      'Matches the published Lee, Wu & Lin (2012, Biostatistics) & Liu-Tang-Zhang (2009) 4-cumulant non-central χ² analytical formula.',
    verifyHintZh:
      '与已发表的 Lee, Wu & Lin (2012, Biostatistics) 及 Liu-Tang-Zhang (2009) 四阶累积量非中心 χ² 解析公式一致。',
    inputs: {
      regionTest: 'skat',
      numVariants: 25,
      meanMaf: 0.002,
      causalFraction: 0.4,
      protectiveFraction: 0.5,
      betaPerAllele: 0.6,
      alpha: 2.5e-6,
      power: 0.8,
      dropoutRate: 0,
    },
  },
  {
    id: 'tut-mr-binary-burgess',
    procedureId: 'mendelian-randomization-mrnd',
    solveTarget: 'sample_size',
    badgeEn: 'Causal Genetics · Mendelian Randomization + Weak-IV Check',
    badgeZh: '遗传因果推断 · 两样本孟德尔随机化 + 弱工具变量核查',
    titleEn: '5. Two-Sample Binary-Outcome Mendelian Randomization (R²_ZX = 1.5% vs. 3.0%, OR = 1.25)',
    titleZh: '5. 两样本二分类疾病结局孟德尔随机化样本量与 F 统计量核查 (OR = 1.25)',
    descEn:
      'Calculates outcome cohort sample size and expected first-stage instrument F-statistic across polygenic instrument variance explained (1.5% vs. 3.0% across K = 35 SNPs) for causal OR = 1.25 per 1-SD exposure.',
    descZh:
      '评估多基因工具变量解释度 R² = 1.5% 与 3.0%（K = 35 个独立 SNP）下检出因果比值比 OR = 1.25 所需的病例-对照总样本量，并自动核查第一阶段弱工具变量 F ≥ 10 阈值。',
    verifyHintEn:
      'Matches published tables and formulas of Brion, Shakhbazov & Visscher (2013, mRnd) & Burgess (2014, Int J Epidemiol).',
    verifyHintZh:
      '与 Brion, Shakhbazov & Visscher (2013, mRnd) 及 Burgess (2014) 已发表公式和表值一致。',
    inputs: {
      outcomeScale: 'binary_burgess',
      r2InstrumentXz: '0.015, 0.03',
      numInstrumentsK: 35,
      orPerSdExposure: 1.25,
      caseFractionK: 0.25,
      alpha: 0.05,
      power: 0.8,
      dropoutRate: 0,
    },
  },
  {
    id: 'tut-crossover-be-tost',
    procedureId: 'higher-order-crossover',
    solveTarget: 'sample_size',
    badgeEn: 'Clinical Pharmacology · 2×2×4 Full Replicate TOST',
    badgeZh: '临床药理学 · 2×2×4 四周期完全重复交叉生物等效性 TOST',
    titleEn: '6. Four-Period Full-Replicate Cross-Over Bioequivalence (CV_w = 30%, GMR = 0.95, 80%–125%)',
    titleZh: '6. 四周期完全重复交叉高变异药物生物等效性 TOST 精确设计 (CV_w = 30%, GMR = 0.95)',
    descEn:
      'Exact Owen/non-central t Two One-Sided Tests (TOST) sample size for a 2-sequence 4-period (TRTR/RTRT) replicate pharmacokinetic study, cutting required subjects in half relative to a standard 2×2 cross-over.',
    descZh:
      '基于精确非中心 t 分布双单侧检验（TOST）计算 TRTR/RTRT 四周期完全重复交叉药代动力学等效性样本量，与实跑 CRAN PowerTOST 输出一致。',
    verifyHintEn: 'Matches live-executed CRAN PowerTOST::sampleN.TOST(design="2x2x4", CV=0.30, theta0=0.95) -> N = 20.',
    verifyHintZh: '与实跑 CRAN PowerTOST::sampleN.TOST(design="2x2x4", CV=0.30, theta0=0.95) -> N = 20 输出完全一致。',
    inputs: {
      designCode: '2x2x4',
      hypothesis: 'equivalence_be',
      cvWithin: 0.3,
      gmr: 0.95,
      lowerBeLimit: 0.8,
      upperBeLimit: 1.25,
      alpha: 0.05,
      power: 0.8,
      dropoutRate: 0.1,
    },
  },
];

type TutorialTabKey = 'examples' | 'workflow' | 'domains';
const TAB_ORDER: TutorialTabKey[] = ['examples', 'workflow', 'domains'];

export function TutorialHelpModal({
  dialogRef,
  lang,
  onLoadExample,
}: TutorialHelpModalProps) {
  const ui = getUiText(lang);
  const [tab, setTab] = useState<TutorialTabKey>('examples');
  const tabRefs = useRef<Record<TutorialTabKey, HTMLButtonElement | null>>({
    examples: null,
    workflow: null,
    domains: null,
  });

  const handleBackdropClick = (e: MouseEvent<HTMLDialogElement>) => {
    if ('closedBy' in HTMLDialogElement.prototype) return;
    if (e.target === dialogRef.current) {
      dialogRef.current?.close('dismiss');
    }
  };

  const handleTabKeyDown = (e: KeyboardEvent<HTMLDivElement>) => {
    const idx = TAB_ORDER.indexOf(tab);
    let nextIdx = idx;
    if (e.key === 'ArrowRight') nextIdx = (idx + 1) % TAB_ORDER.length;
    else if (e.key === 'ArrowLeft') nextIdx = (idx - 1 + TAB_ORDER.length) % TAB_ORDER.length;
    else if (e.key === 'Home') nextIdx = 0;
    else if (e.key === 'End') nextIdx = TAB_ORDER.length - 1;
    else return;

    e.preventDefault();
    const nextKey = TAB_ORDER[nextIdx];
    setTab(nextKey);
    tabRefs.current[nextKey]?.focus();
  };

  const domainCounts = METHOD_DOMAINS.map((dom) => {
    const engines = ALL_PROCEDURES.filter((p) => PROCEDURE_DOMAIN_MAP[p.id] === dom.id).length;
    const presets = DESIGN_PRESETS.filter((s) => s.domainId === dom.id).length;
    return { dom, engines, presets };
  });

  return (
    <dialog
      ref={dialogRef}
      aria-labelledby="tutorial-dialog-title"
      onClick={handleBackdropClick}
      style={{ inlineSize: 'min(880px, 95dvw)' }}
      {...({ closedby: 'any' } as Record<string, string>)}
    >
      <div className="dialog-inner">
        <div className="dialog-header">
          <h1 id="tutorial-dialog-title">
            <BookOpen size={20} aria-hidden="true" />
            <span>
              {localizeText(
                `PARETO v${APP_VERSION} Tutorial, Live Example Datasets & Methodological Guide`,
                `PARETO v${APP_VERSION} 使用教程、一键示例数据集与方法学文档`,
                lang
              )}
            </span>
          </h1>
          <form method="dialog">
            <button value="close" className="btn-secondary btn-compact">
              {ui.closeBtn}
            </button>
          </form>
        </div>

        <div className="dialog-body">
          <div
            className="tabs-bar"
            role="tablist"
            aria-label={localizeText('Tutorial Sections', '教程与文档分栏', lang)}
            onKeyDown={handleTabKeyDown}
            style={{ marginBlockEnd: '1rem' }}
          >
            <button
              ref={(el) => {
                tabRefs.current.examples = el;
              }}
              type="button"
              role="tab"
              id="tut-tab-examples"
              aria-controls="tut-panel-examples"
              aria-selected={tab === 'examples'}
              tabIndex={tab === 'examples' ? 0 : -1}
              className="tab-btn"
              onClick={() => setTab('examples')}
            >
              <Play size={15} aria-hidden="true" />
              <span>
                {localizeText(
                  '1-Click Multi-Omics & Clinical Examples',
                  '一键示例案例（多组学 / 遗传 / 临床）',
                  lang
                )}
              </span>
            </button>

            <button
              ref={(el) => {
                tabRefs.current.workflow = el;
              }}
              type="button"
              role="tab"
              id="tut-tab-workflow"
              aria-controls="tut-panel-workflow"
              aria-selected={tab === 'workflow'}
              tabIndex={tab === 'workflow' ? 0 : -1}
              className="tab-btn"
              onClick={() => setTab('workflow')}
            >
              <Code2 size={15} aria-hidden="true" />
              <span>
                {localizeText(
                  'Workflow, Grid Syntax & R/Python Verification',
                  '操作流程、多值网格语法与 R/Python 复核',
                  lang
                )}
              </span>
            </button>

            <button
              ref={(el) => {
                tabRefs.current.domains = el;
              }}
              type="button"
              role="tab"
              id="tut-tab-domains"
              aria-controls="tut-panel-domains"
              aria-selected={tab === 'domains'}
              tabIndex={tab === 'domains' ? 0 : -1}
              className="tab-btn"
              onClick={() => setTab('domains')}
            >
              <Layers size={15} aria-hidden="true" />
              <span>
                {localizeText(
                  `All ${METHOD_DOMAINS.length} Domains (${ALL_PROCEDURES.length} Engines)`,
                  `全部 ${METHOD_DOMAINS.length} 大方法域总览 (${ALL_PROCEDURES.length} 引擎)`,
                  lang
                )}
              </span>
            </button>
          </div>

          {/* Panel 1: 1-Click Live Examples */}
          <div
            role="tabpanel"
            id="tut-panel-examples"
            aria-labelledby="tut-tab-examples"
            hidden={tab !== 'examples'}
          >
            <p className="muted-caption" style={{ marginBlockEnd: '0.9rem', lineHeight: 1.55 }}>
              {localizeText(
                'Click "Load Live Example" on any study scenario below to populate the deterministic solver, render multi-scenario power curves, and inspect reproducible R / Bioconductor and Python scripts immediately—no file upload, registration, or browser-specific plugin required.',
                '点击下方任意典型科研场景的「一键载入示例」，即可在当前浏览器本地实时求解样本量网格、绘制把握度特征曲线并生成可独立复现的 R / Bioconductor 与 Python 验证脚本（无需上传数据或注册账号，支持所有现代标准浏览器）。',
                lang
              )}
            </p>

            <div style={{ display: 'grid', gap: '0.75rem' }}>
              {TUTORIAL_CASE_STUDIES.map((cs) => (
                <div
                  key={cs.id}
                  style={{
                    padding: '0.9rem 1rem',
                    borderRadius: 'var(--md-sys-shape-md)',
                    border: '1px solid var(--md-sys-color-outline-variant)',
                    background: 'var(--md-sys-color-surface-container-low)',
                    display: 'flex',
                    flexDirection: 'column',
                    gap: '0.45rem',
                  }}
                >
                  <div
                    style={{
                      display: 'flex',
                      justifyContent: 'space-between',
                      alignItems: 'flex-start',
                      gap: '0.75rem',
                      flexWrap: 'wrap',
                    }}
                  >
                    <div>
                      <span className="grid-badge" style={{ marginBlockEnd: '0.25rem' }}>
                        {localizeText(cs.badgeEn, cs.badgeZh, lang)}
                      </span>
                      <div style={{ fontWeight: 600, fontSize: '0.92rem', marginBlockStart: '0.2rem' }}>
                        {localizeText(cs.titleEn, cs.titleZh, lang)}
                      </div>
                    </div>

                    <button
                      type="button"
                      id={`load-${cs.id}-btn`}
                      className="btn-primary btn-compact"
                      onClick={() => {
                        onLoadExample(cs.procedureId, cs.inputs, cs.solveTarget);
                        dialogRef.current?.close('loaded');
                      }}
                    >
                      <Play size={14} aria-hidden="true" />
                      <span>
                        {localizeText('Load Live Example', '一键载入示例', lang)}
                      </span>
                    </button>
                  </div>

                  <div style={{ fontSize: '0.83rem', lineHeight: 1.5 }}>
                    {localizeText(cs.descEn, cs.descZh, lang)}
                  </div>

                  <div
                    className="muted-caption"
                    style={{ display: 'flex', alignItems: 'center', gap: '0.35rem' }}
                  >
                    <CheckCircle2 size={13} aria-hidden="true" />
                    <span>{localizeText(cs.verifyHintEn, cs.verifyHintZh, lang)}</span>
                  </div>
                </div>
              ))}
            </div>
          </div>

          {/* Panel 2: Step-by-Step Workflow, Grid Syntax & Browser / Reproducibility Architecture */}
          <div
            role="tabpanel"
            id="tut-panel-workflow"
            aria-labelledby="tut-tab-workflow"
            hidden={tab !== 'workflow'}
          >
            <div style={{ display: 'grid', gap: '0.95rem', fontSize: '0.85rem', lineHeight: 1.6 }}>
              <div>
                <h2 className="section-subtitle" style={{ marginBlockEnd: '0.35rem' }}>
                  {localizeText(
                    '1. Four-Step Study-Design Workflow',
                    '1. 四步科研样本量与把握度设计流程',
                    lang
                  )}
                </h2>
                <ol style={{ margin: 0, paddingInlineStart: '1.25rem' }}>
                  <li>
                    <strong>
                      {localizeText('Select Engine or Preset:', '选择统计引擎或场景预设：', lang)}
                    </strong>{' '}
                    {localizeText(
                      `Browse the ${ALL_PROCEDURES.length} Core Engines list or switch to the ${METHOD_DOMAINS.length} Method Domains tab (${DESIGN_PRESETS.length} presets) and filter by hypothesis type (Inequality, Non-Inferiority, Equivalence/TOST, Precision/CI) or keyword.`,
                      `在左侧「核心引擎 (${ALL_PROCEDURES.length})」或「${METHOD_DOMAINS.length} 大方法域目录 (${DESIGN_PRESETS.length} 预设)」中按假设检验类型（差异性、非劣效、等效性 TOST、置信区间）或关键词检索目标设计。`,
                      lang
                    )}
                  </li>
                  <li>
                    <strong>
                      {localizeText('Choose Solve Target & Multi-Grid Inputs:', '设定求解目标与多参数网格：', lang)}
                    </strong>{' '}
                    {localizeText(
                      'Solve for Sample Size (N), Achieved Power (1 − β), or Minimum Detectable Effect Size (MDES). Any parameter tagged Multi-Grid accepts comma lists or range syntax for instant Cartesian sensitivity tables.',
                      '支持正向求样本量 (N)、反向求统计把握度 (1 − β) 或最小可检出效应 (MDES)；标有「支持多值序列」的参数可输入多组数值一次性生成敏感性分析表。',
                      lang
                    )}
                  </li>
                  <li>
                    <strong>
                      {localizeText('Inspect Curves & Optional WASM Simulation:', '查看交互曲线与 WASM 蒙特卡洛核验：', lang)}
                    </strong>{' '}
                    {localizeText(
                      'Compare analytical power curves across parameter combinations and export publication-grade vector SVG plots. On Bulk RNA-Seq NB and Two-Sample t/Welch engines, run 10,000× compiled Rust/WebAssembly Monte Carlo simulations to verify finite-sample behavior.',
                      '在右侧对比多条把握度特征曲线并导出矢量 SVG；在 Bulk RNA-Seq 负二项引擎与两样本均值引擎中可一键运行 10,000 次 Rust/WebAssembly 蒙特卡洛随机模拟核验小样本表现。',
                      lang
                    )}
                  </li>
                  <li>
                    <strong>
                      {localizeText('Verify with Exported R / Bioconductor & Python Code:', '导出可复现 R / Bioconductor 与 Python 代码独立复核：', lang)}
                    </strong>{' '}
                    {localizeText(
                      'Click any row in the summary grid to update the Draft Statistical Statement and self-contained R / Python verification scripts, then export the full grid as CSV.',
                      '点击汇总表任意行，即可同步切换对应的英文/多语种统计方法草案及可直接在本地运行的 R / Bioconductor 与 Python 验证脚本。',
                      lang
                    )}
                  </li>
                </ol>
              </div>

              <div>
                <h2 className="section-subtitle" style={{ marginBlockEnd: '0.35rem' }}>
                  {localizeText(
                    '2. Multi-Parameter Sensitivity Grid Syntax',
                    '2. 多参数敏感性网格输入语法',
                    lang
                  )}
                </h2>
                <pre className="code-block" style={{ margin: 0 }}>
                  <code>{`• Comma-separated values:      0.80, 0.85, 0.90
• Range step syntax:           10 to 50 by 10      (or 0.2:0.8:0.2)
• Scientific α thresholds:     5e-8, 9e-8, 2.5e-6  (GWAS / EPICv2 EWAS / Exome SKAT)`}</code>
                </pre>
              </div>

              <div>
                <h2 className="section-subtitle" style={{ marginBlockEnd: '0.35rem' }}>
                  {localizeText(
                    '3. Cross-Browser Compatibility, Privacy & AI Isolation',
                    '3. 跨浏览器兼容性、零数据上传隐私保障与 AI 严格隔离机制',
                    lang
                  )}
                </h2>
                <p style={{ margin: 0 }}>
                  {localizeText(
                    `All ${ALL_PROCEDURES.length} statistical engines and the 32 KB zero-dependency Rust/WebAssembly simulation kernel execute 100% locally in standard IEEE-754 double precision across desktop and mobile Chrome, Firefox, Safari, and Edge without sending study parameters to any backend server. The optional AI Study Copilot only suggests candidate engine IDs and input fields—it never computes, alters, or overrides any sample size or power number, and its default offline rule parser works in every browser with zero downloads.`,
                    `全部 ${ALL_PROCEDURES.length} 个确定性统计数学引擎与 32 KB 零依赖 Rust/WebAssembly 模拟内核均在标准浏览器本地以 IEEE-754 双精度浮点执行，全面兼容 Chrome、Firefox、Safari 与 Edge，不向任何后台服务器上传研究参数。可选的「AI 统计设计助手」仅负责将自然语言映射为候选模块与参数建议，绝不参与或篡改任何样本量与把握度数值计算，且默认内置规则引擎在所有浏览器中零下载即开即用。`,
                    lang
                  )}
                </p>
              </div>
            </div>
          </div>

          {/* Panel 3: All 11 Methodological Domains Reference */}
          <div
            role="tabpanel"
            id="tut-panel-domains"
            aria-labelledby="tut-tab-domains"
            hidden={tab !== 'domains'}
          >
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>#</th>
                    <th>{localizeText('Methodological Domain', '方法学领域', lang)}</th>
                    <th>{localizeText('Engines', '核心引擎数', lang)}</th>
                    <th>{localizeText('Presets', '场景预设数', lang)}</th>
                    <th>{localizeText('Scope & Representative Methods', '代表性统计方法覆盖', lang)}</th>
                  </tr>
                </thead>
                <tbody>
                  {domainCounts.map(({ dom, engines, presets }) => (
                    <tr key={dom.id}>
                      <td className="mono">{String(dom.order).padStart(2, '0')}</td>
                      <td style={{ fontWeight: 600 }}>
                        {localizeText(dom.nameEn, dom.nameZh, lang)}
                      </td>
                      <td className="mono">{engines}</td>
                      <td className="mono">{presets}</td>
                      <td style={{ whiteSpace: 'normal', minInlineSize: '260px' }}>
                        {localizeText(dom.descriptionEn, dom.descriptionZh, lang)}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>

            <div className="muted-caption" style={{ marginBlockStart: '0.85rem', lineHeight: 1.5 }}>
              {localizeText(
                `License & Verification Notice: PARETO v${APP_VERSION} is free for academic, non-profit, and educational research under the PolyForm Noncommercial License 1.0.0. Provided "AS IS" as a research study-design aid; always verify final sample size justifications independently with exported R/Bioconductor or Python scripts.`,
                `许可与核验声明：PARETO v${APP_VERSION} 为源码可见，依据 PolyForm Noncommercial License 1.0.0 对学术科研、非营利机构与教学免费使用。本工具按“原样（AS IS）”提供，仅供科研实验设计参考；正式立项或投稿前请结合导出的 R/Bioconductor 或 Python 脚本独立复核。`,
                lang
              )}
            </div>
          </div>
        </div>
      </div>
    </dialog>
  );
}
