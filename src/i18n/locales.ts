import pkg from '../../package.json';
import type { ComputedRow, Language, ProcedureDefinition } from '../engine/types';

export const APP_VERSION: string = pkg.version;

export const DEFAULT_LANGUAGE: Language = 'en';

export interface LanguageOptionMeta {
  code: Language;
  nativeLabel: string;
  englishName: string;
  htmlLang: string;
}

export const SUPPORTED_LANGUAGES: LanguageOptionMeta[] = [
  { code: 'en', nativeLabel: 'English', englishName: 'English', htmlLang: 'en' },
  { code: 'zh', nativeLabel: '简体中文', englishName: 'Simplified Chinese', htmlLang: 'zh-CN' },
  { code: 'zh-TW', nativeLabel: '繁體中文', englishName: 'Traditional Chinese', htmlLang: 'zh-TW' },
  { code: 'ja', nativeLabel: '日本語', englishName: 'Japanese', htmlLang: 'ja' },
  { code: 'ko', nativeLabel: '한국어', englishName: 'Korean', htmlLang: 'ko' },
  { code: 'es', nativeLabel: 'Español', englishName: 'Spanish', htmlLang: 'es' },
  { code: 'fr', nativeLabel: 'Français', englishName: 'French', htmlLang: 'fr' },
  { code: 'de', nativeLabel: 'Deutsch', englishName: 'German', htmlLang: 'de' },
  { code: 'pt', nativeLabel: 'Português', englishName: 'Portuguese', htmlLang: 'pt' },
];

export interface UiTranslationBundle {
  subtitleTemplate: (domains: number, engines: number, presets: number) => string;
  validatedChip: (
    passed: number,
    total: number,
    coveredEngines: number,
    totalEngines: number
  ) => string;
  aiCopilotBtn: string;
  designToolsBtn: string;
  validationSuiteBtn: string;
  tutorialBtn: string;
  themeSystem: string;
  themeLight: string;
  themeDark: string;
  langAriaLabel: string;
  coreEnginesTab: string;
  fullCategoriesTab: string;
  searchPlaceholder: string;
  noMatchText: string;
  liveEngineBadge: string;
  solveForLegend: string;
  targetSampleSize: string;
  targetPower: string;
  targetEffectSize: string;
  multiGridBadge: string;
  resetDefaultsBtn: string;
  wasmMonteCarloBtn: string;
  kpiTotalSampleSize: string;
  kpiDropoutEnrollment: string;
  kpiDropoutInflatedNote: (pct: string) => string;
  kpiConfidenceLevel: string;
  kpiAchievedPower: string;
  kpiGridRows: string;
  tabSummaryTable: (rows: number) => string;
  tabPowerCurves: string;
  tabProtocolStatements: string;
  tabReproducibleCode: string;
  numericSummaryCaption: string;
  exportCsvBtn: string;
  colTotalN: string;
  colEnrolledN: string;
  colAchievedPower: string;
  chartTitle: string;
  chartSubtitle: string;
  exportSvgBtn: string;
  chartXAxis: string;
  chartYAxis: string;
  primaryProtocolHeading: (langName: string, rowNum: number) => string;
  englishProtocolHeading: (rowNum: number) => string;
  chineseProtocolHeading: (rowNum: number) => string;
  copyBtn: string;
  copiedBtn: string;
  referencesHeading: string;
  rScriptHeading: string;
  pyScriptHeading: string;
  closeBtn: string;
  loadBtn: string;
  validationDialogTitle: (passed: number, total: number) => string;
  validationDialogCaption: (
    totalCases: number,
    coveredEngines: number,
    totalEngines: number
  ) => string;
  validationColBenchmark: string;
  validationColLiterature: string;
  validationColStatus: string;
  validationColAction: string;
  // Design Tools Modal
  toolsDialogTitle: string;
  toolsTabRandomization: string;
  toolsTabEffectConverter: string;
  toolsTotalSubjects: string;
  toolsTreatRatio: string;
  toolsCtrlRatio: string;
  toolsBlockMult: (size: number) => string;
  toolsStrataCount: string;
  toolsSeed: string;
  toolsGeneratedSummary: (n: number, rT: number, rC: number, bSize: number) => string;
  toolsExportCsvBtn: string;
  toolsColSubjectId: string;
  toolsColStratum: string;
  toolsColBlock: string;
  toolsColArm: string;
  toolsArmTreatment: string;
  toolsArmControl: string;
  toolsUnstratified: string;
  toolsContinuousHeading: string;
  toolsInputCohenD: string;
  toolsBinaryHeading: string;
  toolsInputP1: string;
  toolsInputP2: string;
  toolsRiskDiff: string;
  toolsRiskRatio: string;
  toolsOddsRatio: string;
  toolsNnt: string;
  // AI Copilot Modal & Browser Switch Prompt
  aiDialogTitle: string;
  aiModeLabel: string;
  aiOptRuleDefault: string;
  aiOptChromeNano: string;
  aiOptWebGpuLlm: string;
  aiOptCloudGemini: string;
  aiOptOpenAiOllama: string;
  aiWebLlmModelLabel: string;
  aiApiKeyPlaceholder: string;
  aiTextareaLabel: string;
  aiAnalyzeBtn: string;
  aiAnalyzingBtn: string;
  aiRecommendedHeading: string;
  aiApplyBtn: string;
  aiSourceRule: string;
  aiSourceChromeNano: string;
  aiSourceWebLlm: string;
  aiSourceExternalApi: string;
  aiSwitchDialogTitle: string;
  aiDetectedEnv: (browser: string, isMobile: boolean) => string;
  aiSwitchPromptDescNano: string;
  aiSwitchPromptDescWebGpu: string;
  aiSwitchGuideBtn: string;
  aiResetDefaultModeBtn: string;
  aiUseRuleNowBtn: string;
  aiCopyUrlBtn: string;
  aiCopiedUrlBtn: string;
}

export const UI_TRANSLATIONS: Record<Language, UiTranslationBundle> = {
  en: {
    subtitleTemplate: (d, e, s) =>
      `AI-assisted power and sample-size evaluation for trials and omics research · ${d} Domains · ${e} Engines · ${s} Presets`,
    validatedChip: (p, t, ce, te) => `Benchmarks ${p}/${t} (${ce}/${te} Engines)`,
    aiCopilotBtn: 'AI Study Copilot',
    designToolsBtn: 'Design Tools',
    validationSuiteBtn: 'Literature Benchmarks',
    tutorialBtn: 'Tutorial & Docs',
    themeSystem: 'Theme: System',
    themeLight: 'Theme: Light',
    themeDark: 'Theme: Dark',
    langAriaLabel: 'Interface Language',
    coreEnginesTab: 'Core Engines',
    fullCategoriesTab: 'Method Domains',
    searchPlaceholder: 'Search omics, genetics, or clinical designs (e.g. RNA-seq, scPower, GWAS, SKAT, TOST)...',
    noMatchText: 'No matching statistical procedure found.',
    liveEngineBadge: '✓ Live Engine',
    solveForLegend: 'Solve For',
    targetSampleSize: 'Sample Size (N)',
    targetPower: 'Power (1 - β)',
    targetEffectSize: 'Effect Size (MDES)',
    multiGridBadge: 'Multi-Grid',
    resetDefaultsBtn: 'Reset Defaults',
    wasmMonteCarloBtn: '10,000× WASM Monte Carlo Check',
    kpiTotalSampleSize: 'Total Evaluable Sample Size',
    kpiDropoutEnrollment: 'Dropout-Adjusted Enrollment',
    kpiDropoutInflatedNote: (pct) => `Inflated for ${pct}% dropout`,
    kpiConfidenceLevel: 'Confidence Level',
    kpiAchievedPower: 'Achieved Statistical Power',
    kpiGridRows: 'grid row(s)',
    tabSummaryTable: (r) => `Summary Table (${r})`,
    tabPowerCurves: 'Power Curves',
    tabProtocolStatements: 'Draft Statements',
    tabReproducibleCode: 'Reproducible R & Python',
    numericSummaryCaption: 'Numeric Summary Grid (Click any row to inspect draft report & code)',
    exportCsvBtn: 'Export CSV',
    colTotalN: 'Total N',
    colEnrolledN: 'Enrolled N',
    colAchievedPower: 'Achieved Power',
    chartTitle: 'Power Characteristic Curves (Power vs. Total Sample Size N)',
    chartSubtitle: 'Hover points to inspect exact coordinates, or export vector SVG',
    exportSvgBtn: 'Export SVG',
    chartXAxis: 'Total Evaluable Sample Size (N)',
    chartYAxis: 'Statistical Power (1 - β)',
    primaryProtocolHeading: (langName, row) => `${langName} Draft Statistical Statement (Row #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `Simplified Chinese Draft Statement (Row #${row})`,
    copyBtn: 'Copy',
    copiedBtn: 'Copied ✓',
    referencesHeading: 'Methodological Literature References',
    rScriptHeading: 'Reproducible R / Bioconductor Verification Script',
    pyScriptHeading: 'Reproducible Python (SciPy) Verification Script',
    closeBtn: 'Close',
    loadBtn: 'Load',
    validationDialogTitle: (p, t) =>
      `Stratified Literature & Reference Software Benchmark Suite (${p}/${t} Passed)`,
    validationDialogCaption: (tc, ce, te) =>
      `${tc} benchmarks covering ${ce} of ${te} engines (including 12/12 Multi-Omics & Statistical Genetics engines), stratified by verification tier: 9 cases verified against live-executed R package outputs (RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2], and scPower DE kernel [1, Δpower < 0.01]) and 41 cases verified against published peer-reviewed values and analytical formulas (MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Murphy, Liao, Lin, Jung, Diletti, Cohen, Chow, Farrington-Manning, A'Hern, Schoenfeld, Walter, Sozu, Fritz & MacKinnon, Quan, Wilks, Hanley). Remaining engines can be cross-checked with exported R/Python scripts:`,
    validationColBenchmark: 'Benchmark & Citation',
    validationColLiterature: 'Literature',
    validationColStatus: 'Status',
    validationColAction: 'Action',
    toolsDialogTitle: 'Permuted-Block Randomization & Effect-Size Toolbox',
    toolsTabRandomization: 'Permuted-Block Randomization',
    toolsTabEffectConverter: 'Effect-Size Converter (d / f / OR / NNT)',
    toolsTotalSubjects: 'Total Subjects (N)',
    toolsTreatRatio: 'Treatment Ratio',
    toolsCtrlRatio: 'Control Ratio',
    toolsBlockMult: (s) => `Block Mult (Size=${s})`,
    toolsStrataCount: 'Strata Count (S)',
    toolsSeed: 'Reproducible Seed',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `Generated ${n} reproducible permuted-block assignments (${rt}:${rc}, block size ${bs})`,
    toolsExportCsvBtn: 'Export Randomization CSV',
    toolsColSubjectId: 'Subject ID',
    toolsColStratum: 'Stratum',
    toolsColBlock: 'Block',
    toolsColArm: 'Assigned Arm',
    toolsArmTreatment: 'Treatment (T)',
    toolsArmControl: 'Control (C)',
    toolsUnstratified: 'Unstratified',
    toolsContinuousHeading: '1. Standardized Effect-Size Conversions (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "Input Standardized Mean Diff (Cohen's d)",
    toolsBinaryHeading: '2. Binary Clinical Endpoint Conversions (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: 'Treatment Proportion (p1)',
    toolsInputP2: 'Control Proportion (p2)',
    toolsRiskDiff: 'Risk Diff (RD)',
    toolsRiskRatio: 'Risk Ratio (RR)',
    toolsOddsRatio: 'Odds Ratio (OR)',
    toolsNnt: 'Number Needed to Treat (NNT)',
    aiDialogTitle: 'AI Study-Design Assistant (Natural-Language Parser & Heuristic Parameter Check)',
    aiModeLabel: 'AI Inference Mode (Offline Rule Engine, Chrome Gemini Nano, WebGPU WebLLM, or Cloud BYOK)',
    aiOptRuleDefault: 'Built-in Offline Clinical Rule Engine (Default 0 MB · All Browsers)',
    aiOptChromeNano: 'Offline Enhanced ①: Chrome Built-in AI (Prompt API / Gemini Nano · Desktop Chrome)',
    aiOptWebGpuLlm: 'Offline Enhanced ②: WebGPU In-Browser LLM (WebLLM · WebGPU Desktop Browser)',
    aiOptCloudGemini: 'Cloud API: Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'Cloud / Local Server: OpenAI-Compatible / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'Select In-Browser WebGPU Model Weights (Cached locally in browser Cache API)',
    aiApiKeyPlaceholder: 'API Key (stored locally in browser localStorage only)',
    aiTextareaLabel: 'Study Design Description',
    aiAnalyzeBtn: 'Parse Design & Recommend Procedure',
    aiAnalyzingBtn: 'Running Model Inference...',
    aiRecommendedHeading: 'Recommended Procedure: ',
    aiApplyBtn: 'Apply to Workstation & Solve',
    aiSourceRule: 'Built-in Offline Rule Engine',
    aiSourceChromeNano: 'Chrome Built-in Gemini Nano (On-Device)',
    aiSourceWebLlm: 'WebGPU In-Browser WebLLM (On-Device)',
    aiSourceExternalApi: 'External LLM API',
    aiSwitchDialogTitle: 'Switch Browser to Run On-Device Offline LLM',
    aiDetectedEnv: (b, m) => `Detected Environment: ${b}${m ? ' (Mobile)' : ''}`,
    aiSwitchPromptDescNano:
      'Chrome Built-in AI (Prompt API / Gemini Nano) requires the native desktop Chrome model runtime, which is unavailable in your current browser.',
    aiSwitchPromptDescWebGpu:
      'WebGPU In-Browser LLM (WebLLM) requires desktop WebGPU hardware acceleration, which is unavailable in your current browser.',
    aiSwitchGuideBtn: 'View Browser Switch Guide',
    aiResetDefaultModeBtn: 'Reset to Default Rule Engine',
    aiUseRuleNowBtn: 'Use Built-in Rule Engine Now',
    aiCopyUrlBtn: 'Copy URL to Open in Desktop Chrome',
    aiCopiedUrlBtn: '✓ URL Copied! Paste in Desktop Chrome',
  },
  zh: {
    subtitleTemplate: (d, e, s) =>
      `AI 辅助临床试验与多组学样本量及统计效能评估平台 · ${d} 大方法域 · ${e} 引擎 · ${s} 预设`,
    validatedChip: (p, t, ce, te) => `文献基准 ${p}/${t} (覆盖 ${ce}/${te} 引擎)`,
    aiCopilotBtn: 'AI 统计设计助手',
    designToolsBtn: '随机化与效应量工具箱',
    validationSuiteBtn: '文献基准算例',
    tutorialBtn: '使用教程与文档',
    themeSystem: '主题：跟随系统',
    themeLight: '主题：浅色外观',
    themeDark: '主题：深色外观',
    langAriaLabel: '界面语言选择',
    coreEnginesTab: '核心引擎',
    fullCategoriesTab: '方法域目录',
    searchPlaceholder: '搜索多组学、统计遗传学或临床试验设计（如 RNA-seq、scPower、GWAS、SKAT、TOST）...',
    noMatchText: '未找到匹配的统计模块。',
    liveEngineBadge: '✓ 已激活引擎',
    solveForLegend: '求解目标 (Solve For)',
    targetSampleSize: '样本量 (Sample Size)',
    targetPower: '把握度 (Power)',
    targetEffectSize: '最小可检出效应 (MDES)',
    multiGridBadge: '支持多值序列',
    resetDefaultsBtn: '恢复默认参数',
    wasmMonteCarloBtn: '10,000 次 WASM 蒙特卡洛模拟核验',
    kpiTotalSampleSize: '有效可评价总样本量 (Total N)',
    kpiDropoutEnrollment: '含脱落率需入组总例数',
    kpiDropoutInflatedNote: (pct) => `按 ${pct}% 脱落率向上取整`,
    kpiConfidenceLevel: '目标置信水平',
    kpiAchievedPower: '实际达到把握度 (Achieved Power)',
    kpiGridRows: '组网格场景',
    tabSummaryTable: (r) => `多参数汇总表 (${r})`,
    tabPowerCurves: '交互式把握度曲线',
    tabProtocolStatements: '统计方法草案',
    tabReproducibleCode: '可复现 R & Python 代码',
    numericSummaryCaption: '数值计算汇总（点击任意行可切换下方统计方法草案与导出脚本）',
    exportCsvBtn: '导出 CSV 表格',
    colTotalN: '有效总例数 N',
    colEnrolledN: '含脱落需入组',
    colAchievedPower: '实际把握度',
    chartTitle: '统计把握度特征曲线 (Power vs. Total Sample Size N)',
    chartSubtitle: '鼠标悬停数据点可查看精确样本量与把握度，支持一键导出矢量图 SVG',
    exportSvgBtn: '导出 SVG 矢量图',
    chartXAxis: '总有效样本量 (Total Evaluable Sample Size N)',
    chartYAxis: '把握度 Power (1 - β)',
    primaryProtocolHeading: (_, row) => `中文研究方案统计估算草案（行 #${row}）`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `中文研究方案统计估算草案（行 #${row}）`,
    copyBtn: '复制',
    copiedBtn: '已复制 ✓',
    referencesHeading: '方法学原始参考文献 (References)',
    rScriptHeading: '可独立复现的 R / Bioconductor 验证代码',
    pyScriptHeading: '可独立复现的 Python / SciPy 验证代码',
    closeBtn: '关闭',
    loadBtn: '载入复现',
    validationDialogTitle: (p, t) => `公开文献与参考软件包分级基准核验套件 (${p}/${t} 通过)`,
    validationDialogCaption: (tc, ce, te) =>
      `共 ${tc} 项基准算例（覆盖 ${te} 个核心引擎中的 ${ce} 个，多组学与统计遗传学 12/12 全覆盖），按证据等级分层核对：① 9 项与实跑 R 软件包输出一致（RNASeqPower 1.54.0 三例、pwr 三例、PowerTOST 两例、scPower DE 内核一例 [Δpower < 0.01，同为 14/组]）；② 41 项与已发表论文数值或解析公式一致（MSstats、SCOPIT、EPIC EWAS、GCTA-GREML、MAGeCK、GeneticsDesign::GPC 文档值/Purcell 公式、SKAT、GWAPower、Brion、Burgess、Kelly、Riley pmsampsize、Simon、Whitehead、Fine-Gray、RMST、NPHMC、Dupont、Austin/Li、Murphy、Liao、Lin、Jung、Diletti、Cohen、Chow、Farrington-Manning、A'Hern、Schoenfeld、Walter、Sozu、Fritz & MacKinnon、Quan、Wilks、Hanley 等）。其余引擎请结合导出的 R/Python 脚本独立复核：`,
    validationColBenchmark: '验证场景与文献出处',
    validationColLiterature: '文献标准值',
    validationColStatus: '状态',
    validationColAction: '操作',
    toolsDialogTitle: '临床试验随机化序列生成器与效应量换算工具箱',
    toolsTabRandomization: '分层区组随机化表 (Permuted-Block)',
    toolsTabEffectConverter: '统计效应量全能换算 (d / f / OR / NNT)',
    toolsTotalSubjects: '计划随机总例数 (N)',
    toolsTreatRatio: '试验组比例权重',
    toolsCtrlRatio: '对照组比例权重',
    toolsBlockMult: (s) => `区组倍数 (区组长度=${s})`,
    toolsStrataCount: '分层随机亚层数 (S)',
    toolsSeed: '可复现随机种子 (Seed)',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `共生成 ${n} 例确定性可复现分层区组随机序列（分配比 ${rt}:${rc}，区组大小 ${bs}）`,
    toolsExportCsvBtn: '导出随机化盲底 CSV',
    toolsColSubjectId: '受试者编码',
    toolsColStratum: '分层',
    toolsColBlock: '区组号',
    toolsColArm: '随机分配组别',
    toolsArmTreatment: '试验组 (T)',
    toolsArmControl: '对照组 (C)',
    toolsUnstratified: '不分亚层',
    toolsContinuousHeading: '1. 连续变量与回归/OR 标准化效应量换算 (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "输入标准化均值差 Cohen's d",
    toolsBinaryHeading: '2. 二分类临床率指标换算（RD / RR / OR / Arcsine h / 需治数 NNT）',
    toolsInputP1: '试验组预期率 (p1)',
    toolsInputP2: '对照组预期率 (p2)',
    toolsRiskDiff: '绝对率差 RD',
    toolsRiskRatio: '相对危险度 RR',
    toolsOddsRatio: '比值比 OR',
    toolsNnt: '需治病例数 NNT',
    aiDialogTitle: 'AI 统计设计助手（自然语言研究设计解析与启发式参数检查）',
    aiModeLabel: '选择推理引擎模式（支持离线规则、Chrome 内置端侧大模型、WebGPU 浏览器大模型及云端 API）',
    aiOptRuleDefault: '内置离线临床规则专家引擎（默认 0 MB · 全浏览器即开即用）',
    aiOptChromeNano: '离线增强 ①：Chrome 内置端侧大模型（Prompt API / Gemini Nano · 需桌面版 Chrome）',
    aiOptWebGpuLlm: '离线增强 ②：WebGPU 浏览器端侧大模型（WebLLM 本地显卡加速 · 需支持 WebGPU 浏览器）',
    aiOptCloudGemini: '云端大模型：Google Gemini API (BYOK)',
    aiOptOpenAiOllama: '云端 / 本地服务：OpenAI 兼容接口 / DeepSeek / 本地 Ollama',
    aiWebLlmModelLabel: '选择浏览器端侧 WebGPU 本地模型权重（首次运行下载并缓存至本地，后续断网可用）',
    aiApiKeyPlaceholder: 'API Key（仅保存在本地浏览器 localStorage，请勿在共享设备上保存）',
    aiTextareaLabel: '研究设计自然语言描述',
    aiAnalyzeBtn: '智能识别统计模型并提取参数',
    aiAnalyzingBtn: '正在端侧模型推理中...',
    aiRecommendedHeading: '推荐统计模块：',
    aiApplyBtn: '一键载入工作台并立即求解',
    aiSourceRule: '内置离线临床规则专家引擎',
    aiSourceChromeNano: 'Chrome 内置端侧 Gemini Nano (离线推理)',
    aiSourceWebLlm: 'WebGPU 浏览器端侧大模型 (WebLLM 离线推理)',
    aiSourceExternalApi: '外部大模型 API',
    aiSwitchDialogTitle: '请切换至兼容浏览器以使用离线端侧大模型',
    aiDetectedEnv: (b, m) => `当前检测环境：${b}${m ? '（移动设备）' : ''}`,
    aiSwitchPromptDescNano:
      '您选择的「Chrome 内置端侧大模型（Prompt API / Gemini Nano）」依赖桌面版 Chrome 原生模型运行时，当前浏览器无法直接调用。',
    aiSwitchPromptDescWebGpu:
      '您选择的「WebGPU 浏览器端侧大模型（WebLLM）」需要桌面级 WebGPU 显卡计算接口，当前浏览器未启用或不支持 WebGPU。',
    aiSwitchGuideBtn: '查看浏览器切换指南',
    aiResetDefaultModeBtn: '切回默认内置规则模式',
    aiUseRuleNowBtn: '暂不切换，本次用内置规则引擎直接计算',
    aiCopyUrlBtn: '复制当前网址（去桌面版 Chrome 打开）',
    aiCopiedUrlBtn: '✓ 已复制网址，请粘贴至桌面版 Chrome 打开',
  },
  'zh-TW': {
    subtitleTemplate: (d, e, s) =>
      `AI 輔助臨床試驗與多體學樣本數及統計檢定力評估平台 · ${d} 大方法域 · ${e} 引擎 · ${s} 預設`,
    validatedChip: (p, t, ce, te) => `文獻基準 ${p}/${t} (涵蓋 ${ce}/${te} 引擎)`,
    aiCopilotBtn: 'AI 統計設計助手',
    designToolsBtn: '隨機化與效應量工具箱',
    validationSuiteBtn: '文獻基準算例',
    tutorialBtn: '使用教學與文件',
    themeSystem: '主題：跟隨系統',
    themeLight: '主題：淺色外觀',
    themeDark: '主題：深色外觀',
    langAriaLabel: '介面語言選擇',
    coreEnginesTab: '核心引擎',
    fullCategoriesTab: '方法域目錄',
    searchPlaceholder: '搜尋多體學、統計遺傳學或試驗設計（如 RNA-seq、scPower、GWAS、SKAT、TOST）...',
    noMatchText: '找不到符合的統計模組。',
    liveEngineBadge: '✓ 已啟用引擎',
    solveForLegend: '求解目標 (Solve For)',
    targetSampleSize: '樣本數 (Sample Size)',
    targetPower: '檢定力 (Power)',
    targetEffectSize: '最小可檢出效應 (MDES)',
    multiGridBadge: '支援多值序列',
    resetDefaultsBtn: '重設預設參數',
    wasmMonteCarloBtn: '10,000 次 WASM 蒙地卡羅模擬核驗',
    kpiTotalSampleSize: '有效可評估總樣本數 (Total N)',
    kpiDropoutEnrollment: '含脫落率需納入總人數',
    kpiDropoutInflatedNote: (pct) => `依 ${pct}% 脫落率無條件進位`,
    kpiConfidenceLevel: '目標信賴水準',
    kpiAchievedPower: '實際達到檢定力 (Achieved Power)',
    kpiGridRows: '組網格情境',
    tabSummaryTable: (r) => `多參數彙總表 (${r})`,
    tabPowerCurves: '互動式檢定力曲線',
    tabProtocolStatements: '統計方法草案',
    tabReproducibleCode: '可重現 R & Python 程式碼',
    numericSummaryCaption: '數值計算彙總（點擊任意列可切換下方統計方法草案與驗證腳本）',
    exportCsvBtn: '匯出 CSV 表格',
    colTotalN: '有效總人數 N',
    colEnrolledN: '含脫落需納入',
    colAchievedPower: '實際檢定力',
    chartTitle: '統計檢定力特徵曲線 (Power vs. Total Sample Size N)',
    chartSubtitle: '滑鼠游標懸停資料點可檢視精確樣本數與檢定力，支援一鍵匯出 SVG',
    exportSvgBtn: '匯出 SVG 向量圖',
    chartXAxis: '總有效樣本數 (Total Evaluable Sample Size N)',
    chartYAxis: '檢定力 Power (1 - β)',
    primaryProtocolHeading: (_, row) => `繁體中文研究計畫統計估算草案（列 #${row}）`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `简体中文统计估算草案（行 #${row}）`,
    copyBtn: '複製',
    copiedBtn: '已複製 ✓',
    referencesHeading: '方法學原始參考文獻 (References)',
    rScriptHeading: '可獨立重現的 R / Bioconductor 驗證程式碼',
    pyScriptHeading: '可獨立重現的 Python / SciPy 驗證程式碼',
    closeBtn: '關閉',
    loadBtn: '載入重現',
    validationDialogTitle: (p, t) => `公開文獻與參考套件分級基準核驗套件 (${p}/${t} 通過)`,
    validationDialogCaption: (tc, ce, te) =>
      `共 ${tc} 項基準算例（涵蓋 ${te} 個核心引擎中的 ${ce} 個，多體學與統計遺傳學 12/12 全涵蓋），依證據等級分層比對：① 9 項與實跑 R 套件輸出一致（RNASeqPower 1.54.0 三例、pwr 三例、PowerTOST 兩例、scPower DE 內核一例 [Δpower < 0.01，同為 14/組]）；② 41 項與已發表數值或解析公式一致（MSstats、SCOPIT、EPIC EWAS、GCTA-GREML、MAGeCK、GeneticsDesign::GPC 文件值/Purcell 公式、SKAT、GWAPower、Brion、Burgess、Kelly、Riley pmsampsize、Simon、Whitehead、Fine-Gray、RMST、NPHMC、Dupont、Austin/Li、Murphy、Liao、Lin、Jung、Diletti、Cohen、Chow、Farrington-Manning、A'Hern、Schoenfeld、Walter、Sozu、Fritz & MacKinnon、Quan、Wilks、Hanley 等）。其餘引擎請結合匯出的 R/Python 腳本獨立複核：`,
    validationColBenchmark: '驗證情境與文獻出處',
    validationColLiterature: '文獻標準值',
    validationColStatus: '狀態',
    validationColAction: '操作',
    toolsDialogTitle: '臨床試驗區組隨機化序列產生器與效應量換算工具箱',
    toolsTabRandomization: '分層區組隨機化表 (Permuted-Block)',
    toolsTabEffectConverter: '統計效應量全能換算 (d / f / OR / NNT)',
    toolsTotalSubjects: '計畫隨機總人數 (N)',
    toolsTreatRatio: '試驗組比例權重',
    toolsCtrlRatio: '對照組比例權重',
    toolsBlockMult: (s) => `區組倍數 (區組大小=${s})`,
    toolsStrataCount: '分層隨機亞層數 (S)',
    toolsSeed: '可重現隨機種子 (Seed)',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `共產生 ${n} 例可重現分層區組隨機序列（分配比 ${rt}:${rc}，區組大小 ${bs}）`,
    toolsExportCsvBtn: '匯出隨機化盲底 CSV',
    toolsColSubjectId: '受試者編碼',
    toolsColStratum: '分層',
    toolsColBlock: '區組號',
    toolsColArm: '隨機分配組別',
    toolsArmTreatment: '試驗組 (T)',
    toolsArmControl: '對照組 (C)',
    toolsUnstratified: '不分亞層',
    toolsContinuousHeading: '1. 連續變數與迴歸/OR 標準化效應量換算 (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "輸入標準化平均數差 Cohen's d",
    toolsBinaryHeading: '2. 二元臨床率指標換算（RD / RR / OR / Arcsine h / 需治數 NNT）',
    toolsInputP1: '試驗組預期率 (p1)',
    toolsInputP2: '對照組預期率 (p2)',
    toolsRiskDiff: '絕對率差 RD',
    toolsRiskRatio: '相對風險 RR',
    toolsOddsRatio: '勝算比 OR',
    toolsNnt: '需治人數 NNT',
    aiDialogTitle: 'AI 統計設計助手（自然語言研究設計解析與啟發式參數檢查）',
    aiModeLabel: '選擇推論引擎模式（支援離線規則、Chrome 內建端側大模型、WebGPU 瀏覽器大模型及雲端 API）',
    aiOptRuleDefault: '內建離線臨床規則專家引擎（預設 0 MB · 全瀏覽器即開即用）',
    aiOptChromeNano: '離線增強 ①：Chrome 內建端側大模型（Prompt API / Gemini Nano · 需桌面版 Chrome）',
    aiOptWebGpuLlm: '離線增強 ②：WebGPU 瀏覽器端側大模型（WebLLM 本地顯卡加速 · 需支援 WebGPU 瀏覽器）',
    aiOptCloudGemini: '雲端大模型：Google Gemini API (BYOK)',
    aiOptOpenAiOllama: '雲端 / 本地服務：OpenAI 相容介面 / DeepSeek / 本地 Ollama',
    aiWebLlmModelLabel: '選擇瀏覽器端側 WebGPU 本地模型權重（首次下載並快取至本地，後續可斷網使用）',
    aiApiKeyPlaceholder: 'API Key（僅儲存於本地瀏覽器 localStorage）',
    aiTextareaLabel: '研究設計自然語言描述',
    aiAnalyzeBtn: '智慧識別統計模型並擷取參數',
    aiAnalyzingBtn: '正在端側模型推論中...',
    aiRecommendedHeading: '推薦統計模組：',
    aiApplyBtn: '一鍵載入工作台並立即求解',
    aiSourceRule: '內建離線臨床規則專家引擎',
    aiSourceChromeNano: 'Chrome 內建端側 Gemini Nano (離線推論)',
    aiSourceWebLlm: 'WebGPU 瀏覽器端側大模型 (WebLLM 離線推論)',
    aiSourceExternalApi: '外部大模型 API',
    aiSwitchDialogTitle: '請切換至相容瀏覽器以使用離線端側大模型',
    aiDetectedEnv: (b, m) => `目前偵測環境：${b}${m ? '（行動裝置）' : ''}`,
    aiSwitchPromptDescNano:
      '您選擇的「Chrome 內建端側大模型（Prompt API / Gemini Nano）」依賴桌面版 Chrome 原生模型執行環境，目前瀏覽器無法呼叫。',
    aiSwitchPromptDescWebGpu:
      '您選擇的「WebGPU 瀏覽器端側大模型（WebLLM）」需要桌面級 WebGPU 顯示卡運算介面，目前瀏覽器未啟用或不支援 WebGPU。',
    aiSwitchGuideBtn: '檢視瀏覽器切換指南',
    aiResetDefaultModeBtn: '切回預設規則模式',
    aiUseRuleNowBtn: '暫不切換，本次用內建規則引擎直接計算',
    aiCopyUrlBtn: '複製目前網址（前往桌面版 Chrome 開啟）',
    aiCopiedUrlBtn: '✓ 已複製網址，請貼至桌面版 Chrome 開啟',
  },
  ja: {
    subtitleTemplate: (d, e, s) =>
      `臨床試験・オミクス研究のための AI 支援検出力・サンプルサイズ評価スイート · ${d} 方法論ドメイン · ${e} エンジン · ${s} プリセット`,
    validatedChip: (p, t, ce, te) => `文献ベンチマーク ${p}/${t} (${ce}/${te} エンジン)`,
    aiCopilotBtn: 'AI 統計設計コパイロット',
    designToolsBtn: '割付・効果量ツール',
    validationSuiteBtn: '文献ベンチマーク',
    tutorialBtn: 'チュートリアル & 文書',
    themeSystem: 'テーマ: システム連動',
    themeLight: 'テーマ: ライト',
    themeDark: 'テーマ: ダーク',
    langAriaLabel: '表示言語',
    coreEnginesTab: 'コアエンジン',
    fullCategoriesTab: '方法論ドメイン',
    searchPlaceholder: '統計手法・オミクス・遺伝統計・試験デザインを検索 (例: RNA-seq, GWAS, TOST)...',
    noMatchText: '一致する統計モジュールが見つかりません。',
    liveEngineBadge: '✓ 稼働エンジン',
    solveForLegend: '算出対象 (Solve For)',
    targetSampleSize: '症例数・サンプルサイズ (N)',
    targetPower: '検出力 Power (1 - β)',
    targetEffectSize: '最小検出効果量 (MDES)',
    multiGridBadge: '複数値グリッド対応',
    resetDefaultsBtn: '初期値に戻す',
    wasmMonteCarloBtn: '10,000回 WASM モンテカルロ検証',
    kpiTotalSampleSize: '有効解析対象総症例数 (Total N)',
    kpiDropoutEnrollment: '脱落率補正後の目標登録症例数',
    kpiDropoutInflatedNote: (pct) => `脱落率 ${pct}% を見込み切り上げ`,
    kpiConfidenceLevel: '目標信頼水準',
    kpiAchievedPower: '達成検出力 (Achieved Power)',
    kpiGridRows: 'シナリオ',
    tabSummaryTable: (r) => `サマリー表 (${r})`,
    tabPowerCurves: '検出力曲線',
    tabProtocolStatements: '統計記載草案',
    tabReproducibleCode: 'R & Python 検証コード',
    numericSummaryCaption: '計算結果一覧（行をクリックすると統計記載草案とコードが切り替わります）',
    exportCsvBtn: 'CSV 出力',
    colTotalN: '総症例数 N',
    colEnrolledN: '目標登録数',
    colAchievedPower: '達成検出力',
    chartTitle: '検出力特性曲線 (検出力 vs 総症例数 N)',
    chartSubtitle: 'データ点にホバーして座標を確認、またはベクター SVG を出力できます',
    exportSvgBtn: 'SVG 出力',
    chartXAxis: '有効総症例数 (Total Evaluable Sample Size N)',
    chartYAxis: '統計的検出力 Power (1 - β)',
    primaryProtocolHeading: (_, row) => `日本語 症例数設定根拠 草案（行 #${row}）`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `中国語統計記載草案 (Row #${row})`,
    copyBtn: 'コピー',
    copiedBtn: 'コピー済 ✓',
    referencesHeading: '統計手法の参考文献 (References)',
    rScriptHeading: '再現可能な R / Bioconductor 検証スクリプト',
    pyScriptHeading: '再現可能な Python (SciPy) 検証スクリプト',
    closeBtn: '閉じる',
    loadBtn: '読込',
    validationDialogTitle: (p, t) =>
      `文献・参照Rパッケージ階層別ベンチマーク検証 (${p}/${t} 合格)`,
    validationDialogCaption: (tc, ce, te) =>
      `全 ${tc} ベンチマーク（${te} エンジン中 ${ce} をカバー、オミクス・遺伝統計 12/12 網羅）：① 9 例は実行済 R パッケージ出力と一致（RNASeqPower 1.54.0 [3]、pwr [3]、PowerTOST [2]、scPower DE カーネル [1, Δpower < 0.01]）、② 41 例は既発表論文の数値表・解析公式と一致（MSstats、SCOPIT、EPIC EWAS、GCTA-GREML、MAGeCK、Purcell/GPC、SKAT、GWAPower、Brion、Burgess、Kelly、Riley pmsampsize、Simon、Whitehead、Fine-Gray、RMST、NPHMC、Dupont、Austin/Li、Murphy、Liao、Lin、Jung 等）：`,
    validationColBenchmark: '検証シナリオ・出典文献',
    validationColLiterature: '文献値',
    validationColStatus: '判定',
    validationColAction: '操作',
    toolsDialogTitle: '置換ブロック無作為化割付表＆効果量変換ツールボックス',
    toolsTabRandomization: '層別置換ブロック割付表',
    toolsTabEffectConverter: '効果量コンバーター (d / f / OR / NNT)',
    toolsTotalSubjects: '総登録予定症例数 (N)',
    toolsTreatRatio: '試験群の割付比',
    toolsCtrlRatio: '対照群の割付比',
    toolsBlockMult: (s) => `ブロック倍率 (サイズ=${s})`,
    toolsStrataCount: '層別因子数 (S)',
    toolsSeed: '乱数シード (Seed)',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `再現可能な置換ブロック割付表 ${n} 例を生成（割付比 ${rt}:${rc}、ブロックサイズ ${bs}）`,
    toolsExportCsvBtn: '割付表 CSV 出力',
    toolsColSubjectId: '被験者コード',
    toolsColStratum: '層 (Stratum)',
    toolsColBlock: 'ブロック',
    toolsColArm: '割付群',
    toolsArmTreatment: '試験群 (T)',
    toolsArmControl: '対照群 (C)',
    toolsUnstratified: '層別なし',
    toolsContinuousHeading: '1. 標準化効果量の相互変換 (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "標準化平均差 Cohen's d を入力",
    toolsBinaryHeading: '2. 二値エンドポイント指標変換 (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: '試験群の期待割合 (p1)',
    toolsInputP2: '対照群の期待割合 (p2)',
    toolsRiskDiff: 'リスク差 (RD)',
    toolsRiskRatio: 'リスク比 (RR)',
    toolsOddsRatio: 'オッズ比 (OR)',
    toolsNnt: '治療必要数 (NNT)',
    aiDialogTitle: 'AI 統計設計アシスタント（自然言語研究デザイン解析 & パラメータ確認）',
    aiModeLabel: 'AI 推論エンジン選択（オフラインルール・Chrome 内蔵 Gemini Nano・WebGPU WebLLM・クラウド API）',
    aiOptRuleDefault: '内蔵オフライン臨床統計ルールエンジン（既定 0 MB・全ブラウザ対応）',
    aiOptChromeNano: 'オフライン拡張 ①: Chrome 内蔵オンデバイス AI (Prompt API / Gemini Nano)',
    aiOptWebGpuLlm: 'オフライン拡張 ②: WebGPU ブラウザ内 LLM (WebLLM ローカル GPU 推論)',
    aiOptCloudGemini: 'クラウド API: Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'クラウド / ローカル: OpenAI 互換 / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'WebGPU モデル選択（初回のみブラウザキャッシュに保存、以後オフライン利用可）',
    aiApiKeyPlaceholder: 'API キー（ブラウザの localStorage にのみ保存されます）',
    aiTextareaLabel: '試験デザインの自然言語説明',
    aiAnalyzeBtn: '試験デザインを解析して統計手法を推奨',
    aiAnalyzingBtn: 'モデル推論を実行中...',
    aiRecommendedHeading: '推奨統計モジュール: ',
    aiApplyBtn: 'ワークステーションに適用して計算',
    aiSourceRule: '内蔵オフラインルールエンジン',
    aiSourceChromeNano: 'Chrome 内蔵 Gemini Nano (オンデバイス)',
    aiSourceWebLlm: 'WebGPU ブラウザ内 WebLLM',
    aiSourceExternalApi: '外部 LLM API',
    aiSwitchDialogTitle: 'オンデバイス LLM を実行するには対応ブラウザへ切り替えてください',
    aiDetectedEnv: (b, m) => `現在のブラウザ環境: ${b}${m ? ' (モバイル)' : ''}`,
    aiSwitchPromptDescNano:
      'Chrome 内蔵 AI (Prompt API / Gemini Nano) を利用するには、デスクトップ版 Google Chrome 138+ への切り替えが必要です。',
    aiSwitchPromptDescWebGpu:
      'WebGPU ブラウザ内 LLM (WebLLM) を利用するには、WebGPU ハードウェアアクセラレーション対応のデスクトップ版 Chrome / Edge / Safari 26+ へ切り替えてください。',
    aiSwitchGuideBtn: 'ブラウザ切替ガイドを表示',
    aiResetDefaultModeBtn: '既定のルールエンジンに戻す',
    aiUseRuleNowBtn: '切り替えずに内蔵ルールエンジンで今すぐ計算',
    aiCopyUrlBtn: 'URL をコピーしてデスクトップ版 Chrome で開く',
    aiCopiedUrlBtn: '✓ URL をコピーしました！Chrome に貼り付けてください',
  },
  ko: {
    subtitleTemplate: (d, e, s) =>
      `임상시험 및 오믹스 연구를 위한 AI 기반 검정력·표본크기 평가 스위트 · ${d}개 방법론 도메인 · ${e}개 엔진 · ${s}개 프리셋`,
    validatedChip: (p, t, ce, te) => `문헌 벤치마크 ${p}/${t} (${ce}/${te} 엔진)`,
    aiCopilotBtn: 'AI 통계 설계 코파일럿',
    designToolsBtn: '무작위배정 및 효과크기 도구',
    validationSuiteBtn: '문헌 벤치마크',
    tutorialBtn: '튜토리얼 및 문서',
    themeSystem: '테마: 시스템',
    themeLight: '테마: 라이트',
    themeDark: '테마: 다크',
    langAriaLabel: '인터페이스 언어',
    coreEnginesTab: '핵심 엔진',
    fullCategoriesTab: '방법론 도메인',
    searchPlaceholder: '오믹스, 통계유전학 또는 임상시험 설계 검색 (예: RNA-seq, GWAS, TOST)...',
    noMatchText: '일치하는 통계 모듈이 없습니다.',
    liveEngineBadge: '✓ 활성 엔진',
    solveForLegend: '계산 목표 (Solve For)',
    targetSampleSize: '표본크기 (Sample Size N)',
    targetPower: '검정력 Power (1 - β)',
    targetEffectSize: '최소 검출 효과크기 (MDES)',
    multiGridBadge: '다중 그리드',
    resetDefaultsBtn: '기본값 복원',
    wasmMonteCarloBtn: '10,000회 WASM 몬테카를로 검증',
    kpiTotalSampleSize: '유효 총 표본크기 (Total N)',
    kpiDropoutEnrollment: '중도탈락 보정 목표 등록 수',
    kpiDropoutInflatedNote: (pct) => `탈락률 ${pct}% 반영 올림`,
    kpiConfidenceLevel: '목표 신뢰수준',
    kpiAchievedPower: '달성 검정력 (Achieved Power)',
    kpiGridRows: '개 시나리오',
    tabSummaryTable: (r) => `요약 표 (${r})`,
    tabPowerCurves: '검정력 곡선',
    tabProtocolStatements: '통계 기술 초안',
    tabReproducibleCode: 'R & Python 재현 코드',
    numericSummaryCaption: '수치 요약 그리드 (행을 클릭하면 통계 초안과 코드가 업데이트됩니다)',
    exportCsvBtn: 'CSV 내보내기',
    colTotalN: '총 표본수 N',
    colEnrolledN: '등록 표본수',
    colAchievedPower: '달성 검정력',
    chartTitle: '통계적 검정력 특성 곡선 (Power vs. Total Sample Size N)',
    chartSubtitle: '데이터 포인트에 마우스를 올려 좌표를 확인하거나 벡터 SVG로 내보내세요',
    exportSvgBtn: 'SVG 내보내기',
    chartXAxis: '총 유효 표본크기 (Total Evaluable Sample Size N)',
    chartYAxis: '통계적 검정력 Power (1 - β)',
    primaryProtocolHeading: (_, row) => `한국어 표본크기 산출 근거 초안 (행 #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `중국어 통계 기술 초안 (Row #${row})`,
    copyBtn: '복사',
    copiedBtn: '복사됨 ✓',
    referencesHeading: '방법론 참고문헌 (References)',
    rScriptHeading: '재현 가능한 R / Bioconductor 검증 스크립트',
    pyScriptHeading: '재현 가능한 Python (SciPy) 검증 스크립트',
    closeBtn: '닫기',
    loadBtn: '불러오기',
    validationDialogTitle: (p, t) =>
      `출판 문헌 및 참조 R 패키지 계층별 벤치마크 검증 (${p}/${t} 통과)`,
    validationDialogCaption: (tc, ce, te) =>
      `총 ${tc}개 벤치마크(${te}개 엔진 중 ${ce}개 커버, 오믹스·통계유전학 12/12 포함): ① 9개는 실제 실행된 R 패키지 출력과 일치(RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2], scPower DE 커널 [1, Δpower < 0.01]), ② 41개는 출판된 수치 표 및 해석적 공식과 일치(MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Murphy, Liao, Lin, Jung 등):`,
    validationColBenchmark: '검증 시나리오 및 출처',
    validationColLiterature: '문헌 기준값',
    validationColStatus: '상태',
    validationColAction: '작업',
    toolsDialogTitle: '블록 무작위배정표 및 효과크기 변환 도구상자',
    toolsTabRandomization: '층화 블록 무작위배정',
    toolsTabEffectConverter: '효과크기 변환기 (d / f / OR / NNT)',
    toolsTotalSubjects: '총 대상자 수 (N)',
    toolsTreatRatio: '시험군 배정비',
    toolsCtrlRatio: '대조군 배정비',
    toolsBlockMult: (s) => `블록 배수 (크기=${s})`,
    toolsStrataCount: '층화 수 (S)',
    toolsSeed: '재현 시드 (Seed)',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `총 ${n}명 블록 무작위배정 생성 완료 (${rt}:${rc}, 블록 크기 ${bs})`,
    toolsExportCsvBtn: '무작위배정 CSV 내보내기',
    toolsColSubjectId: '대상자 ID',
    toolsColStratum: '층화',
    toolsColBlock: '블록',
    toolsColArm: '배정군',
    toolsArmTreatment: '시험군 (T)',
    toolsArmControl: '대조군 (C)',
    toolsUnstratified: '비층화',
    toolsContinuousHeading: '1. 표준화 효과크기 변환 (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "표준화 평균차 Cohen's d 입력",
    toolsBinaryHeading: '2. 이분형 임상 지표 변환 (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: '시험군 예상 비율 (p1)',
    toolsInputP2: '대조군 예상 비율 (p2)',
    toolsRiskDiff: '위험차 (RD)',
    toolsRiskRatio: '상대위험도 (RR)',
    toolsOddsRatio: '오즈비 (OR)',
    toolsNnt: '치료필요수 (NNT)',
    aiDialogTitle: 'AI 연구 설계 도우미 (자연어 설계 파서 & 파라미터 점검)',
    aiModeLabel: 'AI 추론 엔진 모드 (오프라인 규칙, Chrome 내장 Gemini Nano, WebGPU WebLLM, 클라우드 API)',
    aiOptRuleDefault: '내장 오프라인 임상 규칙 엔진 (기본 0 MB · 모든 브라우저 지원)',
    aiOptChromeNano: '오프라인 강화 ①: Chrome 내장 온디바이스 AI (Prompt API / Gemini Nano)',
    aiOptWebGpuLlm: '오프라인 강화 ②: WebGPU 브라우저 내 LLM (WebLLM 로컬 GPU 가속)',
    aiOptCloudGemini: '클라우드 API: Google Gemini (BYOK)',
    aiOptOpenAiOllama: '클라우드 / 로컬 서버: OpenAI 호환 / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'WebGPU 모델 선택 (첫 실행 시 브라우저 캐시에 저장 후 오프라인 작동)',
    aiApiKeyPlaceholder: 'API 키 (로컬 브라우저 localStorage에만 저장됨)',
    aiTextareaLabel: '연구 설계 자연어 설명',
    aiAnalyzeBtn: '설계 분석 및 통계 모듈 추천',
    aiAnalyzingBtn: '모델 추론 실행 중...',
    aiRecommendedHeading: '추천 통계 모듈: ',
    aiApplyBtn: '워크스테이션에 적용 및 계산',
    aiSourceRule: '내장 오프라인 규칙 엔진',
    aiSourceChromeNano: 'Chrome 내장 Gemini Nano (온디바이스)',
    aiSourceWebLlm: 'WebGPU 브라우저 WebLLM',
    aiSourceExternalApi: '외부 LLM API',
    aiSwitchDialogTitle: '온디바이스 오프라인 LLM 실행을 위해 브라우저를 전환해 주세요',
    aiDetectedEnv: (b, m) => `감지된 브라우저 환경: ${b}${m ? ' (모바일)' : ''}`,
    aiSwitchPromptDescNano:
      'Chrome 내장 AI (Prompt API / Gemini Nano)는 데스크톱 Google Chrome 138+ 전용 런타임이 필요하며 현재 브라우저에서는 사용할 수 없습니다.',
    aiSwitchPromptDescWebGpu:
      'WebGPU 브라우저 LLM (WebLLM)은 WebGPU 하드웨어 가속을 지원하는 데스크톱 Chrome / Edge / Safari 26+가 필요합니다.',
    aiSwitchGuideBtn: '브라우저 전환 안내 보기',
    aiResetDefaultModeBtn: '기본 규칙 엔진으로 복귀',
    aiUseRuleNowBtn: '전환하지 않고 내장 규칙 엔진으로 즉시 계산',
    aiCopyUrlBtn: '데스크톱 Chrome에서 열기 위해 URL 복사',
    aiCopiedUrlBtn: '✓ URL 복사 완료! 데스크톱 Chrome에 붙여넣으세요',
  },
  es: {
    subtitleTemplate: (d, e, s) =>
      `Evaluación de potencia y tamaño muestral asistida por IA para ensayos y ómica · ${d} Dominios · ${e} Motores · ${s} Preajustes`,
    validatedChip: (p, t, ce, te) => `Benchmarks ${p}/${t} (${ce}/${te} Motores)`,
    aiCopilotBtn: 'Copiloto IA Bioestadístico',
    designToolsBtn: 'Herramientas de Diseño',
    validationSuiteBtn: 'Benchmarks Bibliográficos',
    tutorialBtn: 'Tutorial y Guía',
    themeSystem: 'Tema: Sistema',
    themeLight: 'Tema: Claro',
    themeDark: 'Tema: Oscuro',
    langAriaLabel: 'Idioma de la interfaz',
    coreEnginesTab: 'Motores Base',
    fullCategoriesTab: 'Dominios Metodológicos',
    searchPlaceholder: 'Buscar procedimientos, ómica, genética o diseños (ej. RNA-seq, GWAS, TOST)...',
    noMatchText: 'No se encontraron procedimientos estadísticos coincidentes.',
    liveEngineBadge: '✓ Motor Activo',
    solveForLegend: 'Calcular (Solve For)',
    targetSampleSize: 'Tamaño de Muestra (N)',
    targetPower: 'Potencia (1 - β)',
    targetEffectSize: 'Tamaño del Efecto (MDES)',
    multiGridBadge: 'Rejilla Múltiple',
    resetDefaultsBtn: 'Restablecer Valores',
    wasmMonteCarloBtn: 'Verificación Monte Carlo WASM (10.000×)',
    kpiTotalSampleSize: 'Tamaño Muestral Evaluable Total',
    kpiDropoutEnrollment: 'Reclutamiento Ajustado por Pérdidas',
    kpiDropoutInflatedNote: (pct) => `Ajustado por ${pct}% de abandono`,
    kpiConfidenceLevel: 'Nivel de Confianza',
    kpiAchievedPower: 'Potencia Estadística Alcanzada',
    kpiGridRows: 'escenario(s)',
    tabSummaryTable: (r) => `Tabla Resumen (${r})`,
    tabPowerCurves: 'Curvas de Potencia',
    tabProtocolStatements: 'Borrador Estadístico',
    tabReproducibleCode: 'Código R y Python',
    numericSummaryCaption: 'Resumen numérico (haga clic en cualquier fila para ver el borrador y código)',
    exportCsvBtn: 'Exportar CSV',
    colTotalN: 'N Total',
    colEnrolledN: 'N Reclutado',
    colAchievedPower: 'Potencia Real',
    chartTitle: 'Curvas de Potencia Estadística (Potencia vs. Tamaño Muestral N)',
    chartSubtitle: 'Pase el cursor sobre los puntos para inspeccionar valores o exporte en SVG vectorial',
    exportSvgBtn: 'Exportar SVG',
    chartXAxis: 'Tamaño Muestral Evaluable Total (N)',
    chartYAxis: 'Potencia Estadística (1 - β)',
    primaryProtocolHeading: (_, row) => `Borrador de Justificación del Tamaño Muestral en Español (Fila #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `Borrador en Chino Simplificado (Fila #${row})`,
    copyBtn: 'Copiar',
    copiedBtn: 'Copiado ✓',
    referencesHeading: 'Referencias Bibliográficas Metodológicas',
    rScriptHeading: 'Script de Verificación Reproducible en R / Bioconductor',
    pyScriptHeading: 'Script de Verificación Reproducible en Python (SciPy)',
    closeBtn: 'Cerrar',
    loadBtn: 'Cargar',
    validationDialogTitle: (p, t) =>
      `Suite Estratificada de Benchmarks: Literatura y Paquetes R (${p}/${t} Superados)`,
    validationDialogCaption: (tc, ce, te) =>
      `${tc} benchmarks que cubren ${ce} de ${te} motores (12/12 de Ómica y Genética): 9 verificados frente a salidas ejecutadas de paquetes R (RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2] y núcleo DE de scPower [1, Δpower < 0.01]) y 41 frente a tablas numéricas y fórmulas publicadas (MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Jung, etc.):`,
    validationColBenchmark: 'Escenario y Cita',
    validationColLiterature: 'Literatura',
    validationColStatus: 'Estado',
    validationColAction: 'Acción',
    toolsDialogTitle: 'Aleatorización por Bloques Permutados y Conversor de Tamaño del Efecto',
    toolsTabRandomization: 'Aleatorización por Bloques',
    toolsTabEffectConverter: 'Conversor de Efecto (d / f / OR / NNT)',
    toolsTotalSubjects: 'Sujetos Totales (N)',
    toolsTreatRatio: 'Razón Tratamiento',
    toolsCtrlRatio: 'Razón Control',
    toolsBlockMult: (s) => `Múltiplo Bloque (Tam=${s})`,
    toolsStrataCount: 'Número de Estratos (S)',
    toolsSeed: 'Semilla Reproducible',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `Generadas ${n} asignaciones por bloques permutados (${rt}:${rc}, tamaño de bloque ${bs})`,
    toolsExportCsvBtn: 'Exportar CSV de Aleatorización',
    toolsColSubjectId: 'ID Sujeto',
    toolsColStratum: 'Estrato',
    toolsColBlock: 'Bloque',
    toolsColArm: 'Grupo Asignado',
    toolsArmTreatment: 'Tratamiento (T)',
    toolsArmControl: 'Control (C)',
    toolsUnstratified: 'Sin estratificar',
    toolsContinuousHeading: '1. Conversión de Tamaños del Efecto Estandarizados (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "Diferencia de Medias Estandarizada (Cohen's d)",
    toolsBinaryHeading: '2. Conversión de Proporciones Clínicas (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: 'Proporción Tratamiento (p1)',
    toolsInputP2: 'Proporción Control (p2)',
    toolsRiskDiff: 'Dif. de Riesgo (RD)',
    toolsRiskRatio: 'Riesgo Relativo (RR)',
    toolsOddsRatio: 'Odds Ratio (OR)',
    toolsNnt: 'Número Necesario a Tratar (NNT)',
    aiDialogTitle: 'Asistente IA de Diseño de Estudio (Análisis de Texto y Revisión de Parámetros)',
    aiModeLabel: 'Modo de Inferencia IA (Motor de Reglas Offline, Chrome Gemini Nano, WebGPU WebLLM o API Cloud)',
    aiOptRuleDefault: 'Motor Experto de Reglas Clínicas Offline (Por defecto 0 MB · Todos los navegadores)',
    aiOptChromeNano: 'Modo Offline ①: IA Integrada de Chrome (Prompt API / Gemini Nano · Chrome Escritorio)',
    aiOptWebGpuLlm: 'Modo Offline ②: LLM en Navegador vía WebGPU (WebLLM · GPU Local)',
    aiOptCloudGemini: 'API en la Nube: Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'Nube / Servidor Local: Compatible con OpenAI / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'Modelo WebGPU en Navegador (en caché local tras la primera descarga)',
    aiApiKeyPlaceholder: 'Clave API (guardada únicamente en localStorage de su navegador)',
    aiTextareaLabel: 'Descripción del Diseño del Estudio',
    aiAnalyzeBtn: 'Analizar Diseño y Recomendar Procedimiento',
    aiAnalyzingBtn: 'Ejecutando inferencia...',
    aiRecommendedHeading: 'Procedimiento Recomendado: ',
    aiApplyBtn: 'Aplicar a la Estación y Calcular',
    aiSourceRule: 'Motor de Reglas Offline',
    aiSourceChromeNano: 'Chrome Gemini Nano (En Dispositivo)',
    aiSourceWebLlm: 'WebGPU WebLLM (En Navegador)',
    aiSourceExternalApi: 'API LLM Externa',
    aiSwitchDialogTitle: 'Cambie de Navegador para Ejecutar el LLM Offline en el Dispositivo',
    aiDetectedEnv: (b, m) => `Entorno Detectado: ${b}${m ? ' (Móvil)' : ''}`,
    aiSwitchPromptDescNano:
      'La IA integrada de Chrome (Prompt API / Gemini Nano) requiere Google Chrome de escritorio (138+) y no está disponible en su navegador actual.',
    aiSwitchPromptDescWebGpu:
      'WebLLM requiere aceleración WebGPU en un navegador de escritorio compatible (Chrome 113+, Edge 113+ o Safari 26+).',
    aiSwitchGuideBtn: 'Ver Guía de Cambio de Navegador',
    aiResetDefaultModeBtn: 'Volver al Motor por Defecto',
    aiUseRuleNowBtn: 'Calcular Ahora con el Motor de Reglas Integrado',
    aiCopyUrlBtn: 'Copiar URL para Abrir en Chrome de Escritorio',
    aiCopiedUrlBtn: '✓ ¡URL Copiada! Péguela en Chrome de escritorio',
  },
  fr: {
    subtitleTemplate: (d, e, s) =>
      `Évaluation de puissance et taille d'échantillon assistée par IA pour essais et omiques · ${d} Domaines · ${e} Moteurs · ${s} Préréglages`,
    validatedChip: (p, t, ce, te) => `Benchmarks ${p}/${t} (${ce}/${te} Moteurs)`,
    aiCopilotBtn: 'Copilote IA Biostatistique',
    designToolsBtn: 'Outils de Planification',
    validationSuiteBtn: 'Benchmarks Bibliographiques',
    tutorialBtn: 'Tutoriel & Docs',
    themeSystem: 'Thème : Système',
    themeLight: 'Thème : Clair',
    themeDark: 'Thème : Sombre',
    langAriaLabel: "Langue de l'interface",
    coreEnginesTab: 'Moteurs Clés',
    fullCategoriesTab: 'Domaines Méthodologiques',
    searchPlaceholder: 'Rechercher un test, omique, génétique ou plan (ex. RNA-seq, GWAS, TOST)...',
    noMatchText: 'Aucune procédure statistique correspondante.',
    liveEngineBadge: '✓ Moteur Actif',
    solveForLegend: 'Calculer (Solve For)',
    targetSampleSize: "Taille d'Échantillon (N)",
    targetPower: 'Puissance (1 - β)',
    targetEffectSize: "Taille d'Effet (MDES)",
    multiGridBadge: 'Grille Multiple',
    resetDefaultsBtn: 'Réinitialiser',
    wasmMonteCarloBtn: 'Vérification Monte Carlo WASM (10 000×)',
    kpiTotalSampleSize: 'Effectif Total Évaluable (Total N)',
    kpiDropoutEnrollment: 'Effectif à Inclure (Ajusté aux Perdus de Vue)',
    kpiDropoutInflatedNote: (pct) => `Majoré pour ${pct}% d'attrition`,
    kpiConfidenceLevel: 'Niveau de Confiance',
    kpiAchievedPower: 'Puissance Statistique Atteinte',
    kpiGridRows: 'scénario(s)',
    tabSummaryTable: (r) => `Tableau Récapitulatif (${r})`,
    tabPowerCurves: 'Courbes de Puissance',
    tabProtocolStatements: 'Brouillon Statistique',
    tabReproducibleCode: 'Code R & Python',
    numericSummaryCaption: 'Grille récapitulative (cliquez sur une ligne pour inspecter le brouillon et le code)',
    exportCsvBtn: 'Exporter CSV',
    colTotalN: 'N Total',
    colEnrolledN: 'N Inclus',
    colAchievedPower: 'Puissance',
    chartTitle: 'Courbes de Puissance Statistique (Puissance vs Effectif Total N)',
    chartSubtitle: 'Survolez les points pour voir les coordonnées exactes ou exportez en SVG',
    exportSvgBtn: 'Exporter SVG',
    chartXAxis: 'Effectif Total Évaluable (N)',
    chartYAxis: 'Puissance Statistique (1 - β)',
    primaryProtocolHeading: (_, row) => `Brouillon de Justification Statistique en Français (Ligne #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `Brouillon en Chinois (Ligne #${row})`,
    copyBtn: 'Copier',
    copiedBtn: 'Copié ✓',
    referencesHeading: 'Références Méthodologiques',
    rScriptHeading: 'Script de Vérification Reproductible R / Bioconductor',
    pyScriptHeading: 'Script de Vérification Reproductible Python (SciPy)',
    closeBtn: 'Fermer',
    loadBtn: 'Charger',
    validationDialogTitle: (p, t) =>
      `Suite Stratifiée de Benchmarks : Littérature & Paquets R (${p}/${t} Réussis)`,
    validationDialogCaption: (tc, ce, te) =>
      `${tc} benchmarks couvrant ${ce} des ${te} moteurs (dont 12/12 Multi-Omiques & Génétique) : 9 vérifiés sur les sorties exécutées de paquets R (RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2] et noyau DE scPower [1, Δpower < 0,01]) et 41 sur les valeurs publiées et formules analytiques (MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Jung, etc.) :`,
    validationColBenchmark: 'Scénario & Référence',
    validationColLiterature: 'Littérature',
    validationColStatus: 'Statut',
    validationColAction: 'Action',
    toolsDialogTitle: "Randomisation par Blocs Permutés & Convertisseur de Taille d'Effet",
    toolsTabRandomization: 'Randomisation par Blocs',
    toolsTabEffectConverter: "Convertisseur d'Effet (d / f / OR / NNT)",
    toolsTotalSubjects: 'Effectif Total (N)',
    toolsTreatRatio: 'Ratio Traitement',
    toolsCtrlRatio: 'Ratio Contrôle',
    toolsBlockMult: (s) => `Mult. de Bloc (Taille=${s})`,
    toolsStrataCount: 'Nombre de Strates (S)',
    toolsSeed: 'Graine Reproductible',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `${n} affectations générées par blocs permutés (${rt}:${rc}, taille de bloc ${bs})`,
    toolsExportCsvBtn: 'Exporter CSV Randomisation',
    toolsColSubjectId: 'ID Sujet',
    toolsColStratum: 'Strate',
    toolsColBlock: 'Bloc',
    toolsColArm: 'Bras Assigné',
    toolsArmTreatment: 'Traitement (T)',
    toolsArmControl: 'Contrôle (C)',
    toolsUnstratified: 'Non stratifié',
    toolsContinuousHeading: "1. Conversions Standardisées de Taille d'Effet (Cohen 1988 / Chinn 2000)",
    toolsInputCohenD: "Différence Moyenne Standardisée (Cohen's d)",
    toolsBinaryHeading: '2. Conversions de Proportions Cliniques (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: 'Proportion Traitement (p1)',
    toolsInputP2: 'Proportion Contrôle (p2)',
    toolsRiskDiff: 'Diff. de Risque (RD)',
    toolsRiskRatio: 'Risque Relatif (RR)',
    toolsOddsRatio: 'Odds Ratio (OR)',
    toolsNnt: 'Nombre de Sujets à Traiter (NNT)',
    aiDialogTitle: "Assistant IA de Plan d'Étude (Analyse de Texte & Vérification des Paramètres)",
    aiModeLabel: "Mode d'Inférence IA (Moteur de Règles Hors-Ligne, Chrome Gemini Nano, WebGPU WebLLM ou API Cloud)",
    aiOptRuleDefault: 'Moteur Expert de Règles Cliniques Hors-Ligne (Défaut 0 Mo · Tous Navigateurs)',
    aiOptChromeNano: 'Hors-Ligne ① : IA Intégrée Chrome (Prompt API / Gemini Nano · Chrome Bureau)',
    aiOptWebGpuLlm: 'Hors-Ligne ② : LLM Navigateur WebGPU (WebLLM · GPU Local)',
    aiOptCloudGemini: 'API Cloud : Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'Cloud / Serveur Local : Compatible OpenAI / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'Modèle WebGPU Local (mis en cache dans le navigateur après le 1er téléchargement)',
    aiApiKeyPlaceholder: 'Clé API (stockée uniquement dans localStorage)',
    aiTextareaLabel: "Description du Plan d'Étude",
    aiAnalyzeBtn: 'Analyser le Plan & Recommander un Test',
    aiAnalyzingBtn: 'Inférence en cours...',
    aiRecommendedHeading: 'Procédure Recommandée : ',
    aiApplyBtn: 'Appliquer et Calculer',
    aiSourceRule: 'Moteur de Règles Hors-Ligne',
    aiSourceChromeNano: 'Chrome Gemini Nano (Local)',
    aiSourceWebLlm: 'WebGPU WebLLM (Local)',
    aiSourceExternalApi: 'API LLM Externe',
    aiSwitchDialogTitle: 'Veuillez Changer de Navigateur pour Exécuter le LLM Local Hors-Ligne',
    aiDetectedEnv: (b, m) => `Environnement Détecté : ${b}${m ? ' (Mobile)' : ''}`,
    aiSwitchPromptDescNano:
      "L'IA intégrée de Chrome (Prompt API / Gemini Nano) nécessite Google Chrome sur ordinateur (138+) et n'est pas disponible dans ce navigateur.",
    aiSwitchPromptDescWebGpu:
      'WebLLM nécessite WebGPU sur un navigateur de bureau compatible (Chrome 113+, Edge 113+ ou Safari 26+).',
    aiSwitchGuideBtn: 'Guide de Changement de Navigateur',
    aiResetDefaultModeBtn: 'Revenir au Moteur par Défaut',
    aiUseRuleNowBtn: 'Calculer Maintenant avec le Moteur de Règles',
    aiCopyUrlBtn: "Copier l'URL pour Ouvrir dans Chrome Bureau",
    aiCopiedUrlBtn: '✓ URL Copiée ! Collez-la dans Chrome sur ordinateur',
  },
  de: {
    subtitleTemplate: (d, e, s) =>
      `KI-gestützte Teststärke- & Fallzahlplanung für Studien und Omics-Forschung · ${d} Methodendomänen · ${e} Module · ${s} Presets`,
    validatedChip: (p, t, ce, te) => `Benchmarks ${p}/${t} (${ce}/${te} Module)`,
    aiCopilotBtn: 'KI-Biostatistik-Copilot',
    designToolsBtn: 'Design-Werkzeuge',
    validationSuiteBtn: 'Literatur-Benchmarks',
    tutorialBtn: 'Tutorial & Doku',
    themeSystem: 'Design: System',
    themeLight: 'Design: Hell',
    themeDark: 'Design: Dunkel',
    langAriaLabel: 'Oberflächensprache',
    coreEnginesTab: 'Kernmodule',
    fullCategoriesTab: 'Methodendomänen',
    searchPlaceholder: 'Omics-, Genetik- oder Studiendesigns suchen (z. B. RNA-seq, GWAS, TOST)...',
    noMatchText: 'Kein passendes statistisches Verfahren gefunden.',
    liveEngineBadge: '✓ Aktives Modul',
    solveForLegend: 'Berechnungsziel (Solve For)',
    targetSampleSize: 'Fallzahl / Stichprobengröße (N)',
    targetPower: 'Teststärke / Power (1 - β)',
    targetEffectSize: 'Effektstärke (MDES)',
    multiGridBadge: 'Mehrfach-Raster',
    resetDefaultsBtn: 'Zurücksetzen',
    wasmMonteCarloBtn: '10.000× WASM-Monte-Carlo-Prüfung',
    kpiTotalSampleSize: 'Auswertbare Gesamtfallzahl (Total N)',
    kpiDropoutEnrollment: 'Einschlussfallzahl (Dropout-korrigiert)',
    kpiDropoutInflatedNote: (pct) => `Aufgerundet für ${pct}% Drop-out`,
    kpiConfidenceLevel: 'Konfidenzniveau',
    kpiAchievedPower: 'Erreichte Teststärke (Power)',
    kpiGridRows: 'Szenario(en)',
    tabSummaryTable: (r) => `Ergebnistabelle (${r})`,
    tabPowerCurves: 'Power-Kurven',
    tabProtocolStatements: 'Textentwurf',
    tabReproducibleCode: 'R- & Python-Code',
    numericSummaryCaption: 'Numerische Übersicht (Zeile anklicken für Entwurfstext und Skripte)',
    exportCsvBtn: 'CSV Exportieren',
    colTotalN: 'Gesamt N',
    colEnrolledN: 'Rekrutiert N',
    colAchievedPower: 'Erreichte Power',
    chartTitle: 'Teststärke-Kurven (Power vs. Gesamtfallzahl N)',
    chartSubtitle: 'Punkte berühren für exakte Werte oder als Vektor-SVG exportieren',
    exportSvgBtn: 'SVG Exportieren',
    chartXAxis: 'Auswertbare Gesamtfallzahl (N)',
    chartYAxis: 'Statistische Power (1 - β)',
    primaryProtocolHeading: (_, row) => `Deutscher Entwurf zur Fallzahlplanung (Zeile #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `Chinesischer Entwurfstext (Zeile #${row})`,
    copyBtn: 'Kopieren',
    copiedBtn: 'Kopiert ✓',
    referencesHeading: 'Methodische Literaturreferenzen',
    rScriptHeading: 'Reproduzierbares R- / Bioconductor-Prüfskript',
    pyScriptHeading: 'Reproduzierbares Python-(SciPy)-Prüfskript',
    closeBtn: 'Schließen',
    loadBtn: 'Laden',
    validationDialogTitle: (p, t) =>
      `Abgestufte Literatur- & Referenzpaket-Benchmark-Suite (${p}/${t} Bestanden)`,
    validationDialogCaption: (tc, ce, te) =>
      `${tc} Benchmarks über ${ce} von ${te} Modulen (inkl. 12/12 Multi-Omics- & Genetik-Modulen): 9 gegen ausgeführte R-Paket-Ausgaben geprüft (RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2] und scPower-DE-Kernel [1, Δpower < 0,01]) und 41 gegen publizierte Tabellenwerte und analytische Formeln (MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Jung u. a.):`,
    validationColBenchmark: 'Szenario & Quelle',
    validationColLiterature: 'Literaturwert',
    validationColStatus: 'Status',
    validationColAction: 'Aktion',
    toolsDialogTitle: 'Blockrandomisierung & Effektstärken-Umrechner',
    toolsTabRandomization: 'Permutierte Blockrandomisierung',
    toolsTabEffectConverter: 'Effektstärken-Rechner (d / f / OR / NNT)',
    toolsTotalSubjects: 'Gesamtprobanden (N)',
    toolsTreatRatio: 'Verhältnis Verum',
    toolsCtrlRatio: 'Verhältnis Kontrolle',
    toolsBlockMult: (s) => `Blockfaktor (Größe=${s})`,
    toolsStrataCount: 'Anzahl Stratifizierungen (S)',
    toolsSeed: 'Zufalls-Seed',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `${n} reproduzierbare Blockzuweisungen erstellt (${rt}:${rc}, Blockgröße ${bs})`,
    toolsExportCsvBtn: 'Randomisierungs-CSV Exportieren',
    toolsColSubjectId: 'Probanden-ID',
    toolsColStratum: 'Stratum',
    toolsColBlock: 'Block',
    toolsColArm: 'Zugewiesener Arm',
    toolsArmTreatment: 'Behandlung (T)',
    toolsArmControl: 'Kontrolle (C)',
    toolsUnstratified: 'Unstratifiziert',
    toolsContinuousHeading: '1. Standardisierte Effektstärken-Umrechnung (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "Standardisierte Mittelwertdifferenz (Cohen's d)",
    toolsBinaryHeading: '2. Binäre Endpunkt-Kennzahlen (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: 'Anteil Behandlung (p1)',
    toolsInputP2: 'Anteil Kontrolle (p2)',
    toolsRiskDiff: 'Risikodifferenz (RD)',
    toolsRiskRatio: 'Relatives Risiko (RR)',
    toolsOddsRatio: 'Odds Ratio (OR)',
    toolsNnt: 'Number Needed to Treat (NNT)',
    aiDialogTitle: 'KI-Studiendesign-Assistent (Design-Parser & Parameterprüfung)',
    aiModeLabel: 'KI-Inferenzmodus (Offline-Regelwerk, Chrome Gemini Nano, WebGPU WebLLM oder Cloud-API)',
    aiOptRuleDefault: 'Integrierte Offline-Regel-Engine (Standard 0 MB · Alle Browser)',
    aiOptChromeNano: 'Offline-KI ①: Chrome On-Device KI (Prompt API / Gemini Nano · Desktop-Chrome)',
    aiOptWebGpuLlm: 'Offline-KI ②: WebGPU Browser-LLM (WebLLM · Lokale GPU)',
    aiOptCloudGemini: 'Cloud-API: Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'Cloud / Lokaler Server: OpenAI-kompatibel / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'WebGPU-Modell wählen (wird nach dem ersten Download lokal im Browser gespeichert)',
    aiApiKeyPlaceholder: 'API-Schlüssel (wird nur lokal in localStorage gespeichert)',
    aiTextareaLabel: 'Beschreibung des Studiendesigns',
    aiAnalyzeBtn: 'Studiendesign Analysieren & Test Empfehlen',
    aiAnalyzingBtn: 'Modellinferenz läuft...',
    aiRecommendedHeading: 'Empfohlenes Verfahren: ',
    aiApplyBtn: 'Übernehmen & Berechnen',
    aiSourceRule: 'Offline-Regel-Engine',
    aiSourceChromeNano: 'Chrome Gemini Nano (Lokal)',
    aiSourceWebLlm: 'WebGPU WebLLM (Lokal)',
    aiSourceExternalApi: 'Externe LLM-API',
    aiSwitchDialogTitle: 'Browserwechsel für lokales On-Device-LLM erforderlich',
    aiDetectedEnv: (b, m) => `Erkannte Umgebung: ${b}${m ? ' (Mobil)' : ''}`,
    aiSwitchPromptDescNano:
      'Chrome Built-in AI (Prompt API / Gemini Nano) erfordert Google Chrome Desktop (138+) und wird im aktuellen Browser nicht unterstützt.',
    aiSwitchPromptDescWebGpu:
      'WebLLM erfordert WebGPU-Hardwarebeschleunigung in einem Desktop-Browser (Chrome 113+, Edge 113+ oder Safari 26+).',
    aiSwitchGuideBtn: 'Anleitung zum Browserwechsel',
    aiResetDefaultModeBtn: 'Zurück zum Standard-Regelmodus',
    aiUseRuleNowBtn: 'Jetzt mit integrierter Regel-Engine berechnen',
    aiCopyUrlBtn: 'URL kopieren für Desktop-Chrome',
    aiCopiedUrlBtn: '✓ URL kopiert! In Desktop-Chrome einfügen',
  },
  pt: {
    subtitleTemplate: (d, e, s) =>
      `Avaliação de poder e tamanho amostral assistida por IA para ensaios e ômicas · ${d} Domínios · ${e} Motores · ${s} Predefinições`,
    validatedChip: (p, t, ce, te) => `Benchmarks ${p}/${t} (${ce}/${te} Motores)`,
    aiCopilotBtn: 'Copiloto IA Bioestatístico',
    designToolsBtn: 'Ferramentas de Desenho',
    validationSuiteBtn: 'Benchmarks Científicos',
    tutorialBtn: 'Tutorial e Guia',
    themeSystem: 'Tema: Sistema',
    themeLight: 'Tema: Claro',
    themeDark: 'Tema: Escuro',
    langAriaLabel: 'Idioma da interface',
    coreEnginesTab: 'Motores Base',
    fullCategoriesTab: 'Domínios Metodológicos',
    searchPlaceholder: 'Pesquisar testes, ômicas, genética ou desenhos (ex: RNA-seq, GWAS, TOST)...',
    noMatchText: 'Nenhum procedimento estatístico encontrado.',
    liveEngineBadge: '✓ Motor Ativo',
    solveForLegend: 'Calcular (Solve For)',
    targetSampleSize: 'Tamanho da Amostra (N)',
    targetPower: 'Poder Estatístico (1 - β)',
    targetEffectSize: 'Tamanho do Efeito (MDES)',
    multiGridBadge: 'Grade Múltipla',
    resetDefaultsBtn: 'Restaurar Padrões',
    wasmMonteCarloBtn: 'Verificação Monte Carlo WASM (10.000×)',
    kpiTotalSampleSize: 'Tamanho Amostral Avaliável Total',
    kpiDropoutEnrollment: 'Recrutamento Ajustado por Perdas',
    kpiDropoutInflatedNote: (pct) => `Ajustado para ${pct}% de perda`,
    kpiConfidenceLevel: 'Nível de Confiança',
    kpiAchievedPower: 'Poder Estatístico Alcançado',
    kpiGridRows: 'cenário(s)',
    tabSummaryTable: (r) => `Tabela Resumo (${r})`,
    tabPowerCurves: 'Curvas de Poder',
    tabProtocolStatements: 'Rascunho Estatístico',
    tabReproducibleCode: 'Código R & Python',
    numericSummaryCaption: 'Grade numérica (clique em qualquer linha para ver o rascunho e código)',
    exportCsvBtn: 'Exportar CSV',
    colTotalN: 'N Total',
    colEnrolledN: 'N Recrutado',
    colAchievedPower: 'Poder Real',
    chartTitle: 'Curvas de Poder Estatístico (Poder vs. Tamanho Amostral N)',
    chartSubtitle: 'Passe o mouse nos pontos para ver coordenadas exatas ou exporte em SVG vetorial',
    exportSvgBtn: 'Exportar SVG',
    chartXAxis: 'Tamanho Amostral Avaliável Total (N)',
    chartYAxis: 'Poder Estatístico (1 - β)',
    primaryProtocolHeading: (_, row) => `Rascunho de Justificativa Estatística em Português (Linha #${row})`,
    englishProtocolHeading: (row) => `English Draft Statistical Methods Statement (Row #${row})`,
    chineseProtocolHeading: (row) => `Rascunho em Chinês Simplificado (Linha #${row})`,
    copyBtn: 'Copiar',
    copiedBtn: 'Copiado ✓',
    referencesHeading: 'Referências Bibliográficas Metodológicas',
    rScriptHeading: 'Script Reprodutível de Verificação em R / Bioconductor',
    pyScriptHeading: 'Script Reprodutível de Verificação em Python (SciPy)',
    closeBtn: 'Fechar',
    loadBtn: 'Carregar',
    validationDialogTitle: (p, t) =>
      `Suíte Estratificada de Benchmarks: Literatura e Pacotes R (${p}/${t} Aprovados)`,
    validationDialogCaption: (tc, ce, te) =>
      `${tc} benchmarks cobrindo ${ce} dos ${te} motores (incluindo 12/12 de Ômicas e Genética): 9 verificados contra saídas executadas de pacotes R (RNASeqPower 1.54.0 [3], pwr [3], PowerTOST [2] e núcleo DE do scPower [1, Δpower < 0,01]) e 41 contra tabelas numéricas e fórmulas publicadas (MSstats, SCOPIT, EPIC EWAS, GCTA-GREML, MAGeCK, Purcell/GPC, SKAT, GWAPower, Brion, Burgess, Kelly, Riley pmsampsize, Simon, Whitehead, Fine-Gray, RMST, NPHMC, Dupont, Austin/Li, Jung, etc.):`,
    validationColBenchmark: 'Cenário e Citação',
    validationColLiterature: 'Literatura',
    validationColStatus: 'Status',
    validationColAction: 'Ação',
    toolsDialogTitle: 'Randomização em Blocos Permutados e Conversor de Tamanho de Efeito',
    toolsTabRandomization: 'Randomização em Blocos',
    toolsTabEffectConverter: 'Conversor de Efeito (d / f / OR / NNT)',
    toolsTotalSubjects: 'Total de Participantes (N)',
    toolsTreatRatio: 'Razão Tratamento',
    toolsCtrlRatio: 'Razão Controle',
    toolsBlockMult: (s) => `Múltiplo do Bloco (Tam=${s})`,
    toolsStrataCount: 'Número de Estratos (S)',
    toolsSeed: 'Semente Reprodutível',
    toolsGeneratedSummary: (n, rt, rc, bs) =>
      `Geradas ${n} alocações em blocos permutados (${rt}:${rc}, bloco ${bs})`,
    toolsExportCsvBtn: 'Exportar CSV de Randomização',
    toolsColSubjectId: 'ID Participante',
    toolsColStratum: 'Estrato',
    toolsColBlock: 'Bloco',
    toolsColArm: 'Braço Alocado',
    toolsArmTreatment: 'Tratamento (T)',
    toolsArmControl: 'Controle (C)',
    toolsUnstratified: 'Não estratificado',
    toolsContinuousHeading: '1. Conversão de Tamanho de Efeito Padronizado (Cohen 1988 / Chinn 2000)',
    toolsInputCohenD: "Diferença Média Padronizada (Cohen's d)",
    toolsBinaryHeading: '2. Conversão de Desfechos Binários (RD / RR / OR / Cohen h / NNT)',
    toolsInputP1: 'Proporção Tratamento (p1)',
    toolsInputP2: 'Proporção Controle (p2)',
    toolsRiskDiff: 'Dif. de Risco (RD)',
    toolsRiskRatio: 'Risco Relativo (RR)',
    toolsOddsRatio: 'Odds Ratio (OR)',
    toolsNnt: 'Número Necessário para Tratar (NNT)',
    aiDialogTitle: 'Assistente IA de Desenho de Estudo (Parser de Estudo & Revisão de Parâmetros)',
    aiModeLabel: 'Modo de Inferência IA (Motor de Regras Offline, Chrome Gemini Nano, WebGPU WebLLM ou API Cloud)',
    aiOptRuleDefault: 'Motor Especialista de Regras Clínicas Offline (Padrão 0 MB · Todos os Navegadores)',
    aiOptChromeNano: 'Offline ①: IA Integrada do Chrome (Prompt API / Gemini Nano · Chrome Desktop)',
    aiOptWebGpuLlm: 'Offline ②: LLM no Navegador via WebGPU (WebLLM · GPU Local)',
    aiOptCloudGemini: 'API na Nuvem: Google Gemini (BYOK)',
    aiOptOpenAiOllama: 'Nuvem / Servidor Local: Compatível com OpenAI / DeepSeek / Ollama',
    aiWebLlmModelLabel: 'Modelo WebGPU Local (armazenado no cache do navegador após o 1º download)',
    aiApiKeyPlaceholder: 'Chave de API (salva apenas no localStorage local)',
    aiTextareaLabel: 'Descrição do Desenho do Estudo',
    aiAnalyzeBtn: 'Analisar Desenho e Recomendar Procedimento',
    aiAnalyzingBtn: 'Executando inferência...',
    aiRecommendedHeading: 'Procedimento Recomendado: ',
    aiApplyBtn: 'Aplicar na Estação e Calcular',
    aiSourceRule: 'Motor de Regras Offline',
    aiSourceChromeNano: 'Chrome Gemini Nano (Local)',
    aiSourceWebLlm: 'WebGPU WebLLM (Local)',
    aiSourceExternalApi: 'API LLM Externa',
    aiSwitchDialogTitle: 'Troque de Navegador para Executar o LLM Offline no Dispositivo',
    aiDetectedEnv: (b, m) => `Ambiente Detectado: ${b}${m ? ' (Móvel)' : ''}`,
    aiSwitchPromptDescNano:
      'A IA integrada do Chrome (Prompt API / Gemini Nano) requer o Google Chrome Desktop (138+) e não está disponível neste navegador.',
    aiSwitchPromptDescWebGpu:
      'O WebLLM requer aceleração WebGPU em um navegador desktop compatível (Chrome 113+, Edge 113+ ou Safari 26+).',
    aiSwitchGuideBtn: 'Ver Guia de Troca de Navegador',
    aiResetDefaultModeBtn: 'Voltar ao Modo Padrão',
    aiUseRuleNowBtn: 'Calcular Agora com o Motor de Regras Integrado',
    aiCopyUrlBtn: 'Copiar URL para Abrir no Chrome Desktop',
    aiCopiedUrlBtn: '✓ URL Copiada! Cole no Chrome Desktop',
  },
};

export function getUiText(lang: Language): UiTranslationBundle {
  return UI_TRANSLATIONS[lang] ?? UI_TRANSLATIONS.en;
}

// Clinical & biostatistical Simplified -> Traditional Chinese phrase and character conversion
const ZH_TW_PHRASE_PAIRS: Array<[string, string]> = [
  ['置信区间', '信賴區間'],
  ['把握度', '檢定力'],
  ['方差分析', '變異數分析'],
  ['方差', '變異數'],
  ['标准差', '標準差'],
  ['均值', '平均數'],
  ['回归', '迴歸'],
  ['检验', '檢定'],
  ['显著性', '顯著性'],
  ['样本量', '樣本數'],
  ['随机', '隨機'],
  ['临床试验', '臨床試驗'],
  ['非劣效', '非劣效'],
  ['优效', '優效'],
  ['参数', '參數'],
  ['变量', '變數'],
  ['总体', '母體'],
  ['双侧', '雙側'],
  ['单侧', '單側'],
  ['概率', '機率'],
  ['风险比', '風險比'],
  ['比值比', '勝算比'],
  ['灵敏度', '靈敏度'],
  ['特异度', '特異度'],
  ['脱落率', '脫落率'],
  ['随访', '追蹤'],
  ['入组', '納入'],
  ['过离散', '過離散'],
  ['负二项', '負二項'],
  ['卡方', '卡方'],
  ['设计', '設計'],
  ['数据', '資料'],
  ['结果', '結果'],
  ['计算', '計算'],
  ['估计', '估計'],
  ['区间', '區間'],
  ['连续', '連續'],
  ['独立', '獨立'],
  ['配对', '配對'],
  ['重复', '重複'],
  ['测量', '測量'],
  ['阶梯', '階梯'],
  ['整群', '叢集'],
  ['分层', '分層'],
  ['曲线', '曲線'],
  ['面积', '面積'],
  ['诊断', '診斷'],
  ['基因组', '基因體'],
  ['表达', '表現'],
  ['动力学', '動力學'],
  ['质量', '品質'],
  ['模拟', '模擬'],
  ['贝叶斯', '貝氏'],
  ['先验', '先驗'],
  ['后验', '後驗'],
];

const ZH_TW_CHAR_MAP: Record<string, string> = {
  样: '樣', 统: '統', 计: '計', 检: '檢', 验: '驗', 试: '試', 临: '臨', 随: '隨',
  机: '機', 组: '組', 对: '對', 设: '設', 参: '參', 数: '數', 标: '標', 准: '準',
  显: '顯', 优: '優', 双: '雙', 单: '單', 侧: '側', 变: '變', 总: '總', 体: '體',
  独: '獨', 联: '聯', 趋: '趨', 势: '勢', 归: '歸', 线: '線', 逻: '邏', 辑: '輯',
  风: '風', 险: '險', 间: '間', 访: '訪', 脱: '脫', 预: '預', 实: '實', 际: '際',
  达: '達', 误: '誤', 异: '異', 质: '質', 应: '應', 复: '複', 终: '終', 点: '點',
  层: '層', 阶: '階', 内: '內', 关: '關', 系: '係', 评: '評', 价: '價', 积: '積',
  诊: '診', 断: '斷', 灵: '靈', 医: '醫', 学: '學', 寿: '壽', 见: '見', 监: '監',
  测: '測', 药: '藥', 剂: '劑', 桥: '橋', 亚: '亞', 过: '過', 胀: '脹', 阵: '陣',
  动: '動', 区: '區', 换: '換', 导: '導', 报: '報', 码: '碼', 类: '類', 场: '場',
  选: '選', 择: '擇', 输: '輸', 结: '結', 构: '構', 满: '滿', 条: '條', 约: '約',
  为: '為', 与: '與', 无: '無', 从: '從', 据: '據', 该: '該', 项: '項', 个: '個',
  轮: '輪', 级: '級', 维: '維',
};

export function toTraditionalChinese(input: string): string {
  let out = input;
  for (const [simp, trad] of ZH_TW_PHRASE_PAIRS) {
    out = out.split(simp).join(trad);
  }
  let chars = '';
  for (const ch of out) {
    chars += ZH_TW_CHAR_MAP[ch] ?? ch;
  }
  return chars;
}

// Phrase-level biostatistical terminology translator for ja, ko, es, fr, de, pt
const BIOSTAT_TERM_GLOSSARY: Record<
  Exclude<Language, 'en' | 'zh' | 'zh-TW'>,
  Array<[RegExp, string]>
> = {
  ja: [
    [/Significance Level/gi, '有意水準'],
    [/Target Power/gi, '目標検出力'],
    [/Sample Size/gi, 'サンプルサイズ（症例数）'],
    [/Allocation Ratio/gi, '割付比'],
    [/Expected Dropout Rate/gi, '予想脱落率'],
    [/Standard Deviation/gi, '標準偏差'],
    [/Mean Difference/gi, '平均値差'],
    [/Hazard Ratio/gi, 'ハザード比'],
    [/Non-Inferiority/gi, '非劣性'],
    [/Superiority by a Margin/gi, 'マージン優越性'],
    [/Equivalence/gi, '同等性'],
    [/Bioequivalence/gi, '生物学的同等性'],
    [/Two-Sample/gi, '2標本'],
    [/One-Sample/gi, '1標本'],
    [/Paired/gi, '対応のある'],
    [/Two-Sided/gi, '両側'],
    [/One-Sided/gi, '片側'],
    [/Proportions/gi, '割合（比率）'],
    [/Means/gi, '平均値'],
    [/Survival Analysis/gi, '生存時間解析'],
    [/Confidence Interval/gi, '信頼区間'],
    [/Tolerance Interval/gi, '許容区間'],
    [/Regression/gi, '回帰モデル'],
    [/Cluster-Randomized/gi, 'クラスター無作為化'],
    [/Group-Sequential/gi, '群逐次中間解析'],
    [/Cross-Over/gi, 'クロスオーバー'],
  ],
  ko: [
    [/Significance Level/gi, '유의수준'],
    [/Target Power/gi, '목표 검정력'],
    [/Sample Size/gi, '표본크기'],
    [/Allocation Ratio/gi, '배정 비율'],
    [/Expected Dropout Rate/gi, '예상 중도탈락률'],
    [/Standard Deviation/gi, '표준편차'],
    [/Mean Difference/gi, '평균 차이'],
    [/Hazard Ratio/gi, '위험비 (HR)'],
    [/Non-Inferiority/gi, '비열등성'],
    [/Superiority by a Margin/gi, '마진 우월성'],
    [/Equivalence/gi, '동등성'],
    [/Bioequivalence/gi, '생물학적 동등성'],
    [/Two-Sample/gi, '두 독립표본'],
    [/One-Sample/gi, '단일표본'],
    [/Paired/gi, '대응표본'],
    [/Two-Sided/gi, '양측'],
    [/One-Sided/gi, '단측'],
    [/Proportions/gi, '비율'],
    [/Means/gi, '평균'],
    [/Survival Analysis/gi, '생존분석'],
    [/Confidence Interval/gi, '신뢰구간'],
    [/Tolerance Interval/gi, '허용구간'],
    [/Regression/gi, '회귀분석'],
    [/Cluster-Randomized/gi, '군집 무작위배정'],
    [/Group-Sequential/gi, '집단 순차 검정'],
    [/Cross-Over/gi, '교차설계'],
  ],
  es: [
    [/Significance Level/gi, 'Nivel de Significación'],
    [/Target Power/gi, 'Potencia Objetivo'],
    [/Sample Size/gi, 'Tamaño de Muestra'],
    [/Allocation Ratio/gi, 'Razón de Asignación'],
    [/Expected Dropout Rate/gi, 'Tasa de Abandono Esperada'],
    [/Standard Deviation/gi, 'Desviación Estándar'],
    [/Mean Difference/gi, 'Diferencia de Medias'],
    [/Hazard Ratio/gi, 'Razón de Riesgos (HR)'],
    [/Non-Inferiority/gi, 'No Inferioridad'],
    [/Superiority by a Margin/gi, 'Superioridad por Margen'],
    [/Equivalence/gi, 'Equivalencia'],
    [/Bioequivalence/gi, 'Bioequivalencia'],
    [/Two-Sample/gi, 'Dos Muestras'],
    [/One-Sample/gi, 'Una Muestra'],
    [/Paired/gi, 'Pareado'],
    [/Two-Sided/gi, 'Bilateral'],
    [/One-Sided/gi, 'Unilateral'],
    [/Proportions/gi, 'Proporciones'],
    [/Means/gi, 'Medias'],
    [/Survival Analysis/gi, 'Análisis de Supervivencia'],
    [/Confidence Interval/gi, 'Intervalo de Confianza'],
    [/Tolerance Interval/gi, 'Intervalo de Tolerancia'],
    [/Regression/gi, 'Regresión'],
    [/Cluster-Randomized/gi, 'Aleatorizado por Conglomerados'],
    [/Group-Sequential/gi, 'Secuencial por Grupos'],
    [/Cross-Over/gi, 'Diseño Cruzado'],
  ],
  fr: [
    [/Significance Level/gi, 'Seuil de Significativité'],
    [/Target Power/gi, 'Puissance Cible'],
    [/Sample Size/gi, "Taille d'Échantillon"],
    [/Allocation Ratio/gi, "Ratio d'Allocation"],
    [/Expected Dropout Rate/gi, "Taux d'Attrition Attendu"],
    [/Standard Deviation/gi, 'Écart-Type'],
    [/Mean Difference/gi, 'Différence de Moyennes'],
    [/Hazard Ratio/gi, 'Rapport de Risques (HR)'],
    [/Non-Inferiority/gi, 'Non-Infériorité'],
    [/Superiority by a Margin/gi, 'Supériorité avec Marge'],
    [/Equivalence/gi, 'Équivalence'],
    [/Bioequivalence/gi, 'Bioéquivalence'],
    [/Two-Sample/gi, 'Deux Échantillons'],
    [/One-Sample/gi, 'Un Échantillon'],
    [/Paired/gi, 'Apparié'],
    [/Two-Sided/gi, 'Bilatéral'],
    [/One-Sided/gi, 'Unilatéral'],
    [/Proportions/gi, 'Proportions'],
    [/Means/gi, 'Moyennes'],
    [/Survival Analysis/gi, 'Analyse de Survie'],
    [/Confidence Interval/gi, 'Intervalle de Confiance'],
    [/Tolerance Interval/gi, 'Intervalle de Tolérance'],
    [/Regression/gi, 'Régression'],
    [/Cluster-Randomized/gi, 'Randomisé en Grappes'],
    [/Group-Sequential/gi, 'Séquentiel par Groupes'],
    [/Cross-Over/gi, 'Plan Croisé'],
  ],
  de: [
    [/Significance Level/gi, 'Signifikanzniveau'],
    [/Target Power/gi, 'Ziel-Teststärke (Power)'],
    [/Sample Size/gi, 'Fallzahl (Stichprobengröße)'],
    [/Allocation Ratio/gi, 'Zuteilungsverhältnis'],
    [/Expected Dropout Rate/gi, 'Erwartete Drop-out-Rate'],
    [/Standard Deviation/gi, 'Standardabweichung'],
    [/Mean Difference/gi, 'Mittelwertdifferenz'],
    [/Hazard Ratio/gi, 'Hazard Ratio (HR)'],
    [/Non-Inferiority/gi, 'Nichtunterlegenheit'],
    [/Superiority by a Margin/gi, 'Überlegenheit mit Marge'],
    [/Equivalence/gi, 'Äquivalenz'],
    [/Bioequivalence/gi, 'Bioäquivalenz'],
    [/Two-Sample/gi, 'Zwei-Stichproben'],
    [/One-Sample/gi, 'Ein-Stichproben'],
    [/Paired/gi, 'Gepaart'],
    [/Two-Sided/gi, 'Zweiseitig'],
    [/One-Sided/gi, 'Einseitig'],
    [/Proportions/gi, 'Anteile (Proportionen)'],
    [/Means/gi, 'Mittelwerte'],
    [/Survival Analysis/gi, 'Überlebenszeitanalyse'],
    [/Confidence Interval/gi, 'Konfidenzintervall'],
    [/Tolerance Interval/gi, 'Toleranzintervall'],
    [/Regression/gi, 'Regression'],
    [/Cluster-Randomized/gi, 'Cluster-randomisiert'],
    [/Group-Sequential/gi, 'Gruppensequenziell'],
    [/Cross-Over/gi, 'Cross-Over'],
  ],
  pt: [
    [/Significance Level/gi, 'Nível de Significância'],
    [/Target Power/gi, 'Poder Estatístico Alvo'],
    [/Sample Size/gi, 'Tamanho da Amostra'],
    [/Allocation Ratio/gi, 'Razão de Alocação'],
    [/Expected Dropout Rate/gi, 'Taxa Esperada de Perda'],
    [/Standard Deviation/gi, 'Desvio Padrão'],
    [/Mean Difference/gi, 'Diferença de Médias'],
    [/Hazard Ratio/gi, 'Razão de Risco (HR)'],
    [/Non-Inferiority/gi, 'Não Inferioridade'],
    [/Superiority by a Margin/gi, 'Superioridade por Margem'],
    [/Equivalence/gi, 'Equivalência'],
    [/Bioequivalence/gi, 'Bioequivalência'],
    [/Two-Sample/gi, 'Duas Amostras'],
    [/One-Sample/gi, 'Uma Amostra'],
    [/Paired/gi, 'Pareado'],
    [/Two-Sided/gi, 'Bilateral'],
    [/One-Sided/gi, 'Unilateral'],
    [/Proportions/gi, 'Proporções'],
    [/Means/gi, 'Médias'],
    [/Survival Analysis/gi, 'Análise de Sobrevivência'],
    [/Confidence Interval/gi, 'Intervalo de Confiança'],
    [/Tolerance Interval/gi, 'Intervalo de Tolerância'],
    [/Regression/gi, 'Regressão'],
    [/Cluster-Randomized/gi, 'Randomizado por Clusters'],
    [/Group-Sequential/gi, 'Sequencial em Grupos'],
    [/Cross-Over/gi, 'Delineamento Cruzado'],
  ],
};

/** Localize any pair of (English, Simplified Chinese) biostatistical strings into all 9 supported languages */
export function localizeText(enText: string, zhText: string, lang: Language): string {
  if (lang === 'en') return enText;
  if (lang === 'zh') return zhText;
  if (lang === 'zh-TW') return toTraditionalChinese(zhText);
  const rules = BIOSTAT_TERM_GLOSSARY[lang];
  if (!rules) return enText;
  let out = enText;
  for (const [pattern, replacement] of rules) {
    out = out.replace(pattern, replacement);
  }
  return out;
}

export interface ProtocolTranslationUi {
  translateBtn: string;
  hideTranslationBtn: string;
  alreadyEnglishHint: string;
}

export const PROTOCOL_TRANSLATION_UI: Record<Language, ProtocolTranslationUi> = {
  en: {
    translateBtn: 'Translate to Current Language (English)',
    hideTranslationBtn: 'Hide Translation',
    alreadyEnglishHint:
      'Current interface language is English. Switch language in the top bar to translate into another language.',
  },
  zh: {
    translateBtn: '翻译为当前语言（简体中文）',
    hideTranslationBtn: '收起译文',
    alreadyEnglishHint: '',
  },
  'zh-TW': {
    translateBtn: '翻譯為目前語言（繁體中文）',
    hideTranslationBtn: '收起譯文',
    alreadyEnglishHint: '',
  },
  ja: {
    translateBtn: '現在の言語（日本語）に翻訳',
    hideTranslationBtn: '翻訳を閉じる',
    alreadyEnglishHint: '',
  },
  ko: {
    translateBtn: '현재 언어(한국어)로 번역',
    hideTranslationBtn: '번역 접기',
    alreadyEnglishHint: '',
  },
  es: {
    translateBtn: 'Traducir al idioma actual (Español)',
    hideTranslationBtn: 'Ocultar traducción',
    alreadyEnglishHint: '',
  },
  fr: {
    translateBtn: 'Traduire dans la langue actuelle (Français)',
    hideTranslationBtn: 'Masquer la traduction',
    alreadyEnglishHint: '',
  },
  de: {
    translateBtn: 'In aktuelle Sprache übersetzen (Deutsch)',
    hideTranslationBtn: 'Übersetzung ausblenden',
    alreadyEnglishHint: '',
  },
  pt: {
    translateBtn: 'Traduzir para o idioma atual (Português)',
    hideTranslationBtn: 'Ocultar tradução',
    alreadyEnglishHint: '',
  },
};

export function getProtocolTranslateUi(lang: Language): ProtocolTranslationUi {
  return PROTOCOL_TRANSLATION_UI[lang] ?? PROTOCOL_TRANSLATION_UI.en;
}

/** Generate a draft research-design statistical methods statement with dynamic program version disclaimer */
export function formatProtocolStatement(
  proc: ProcedureDefinition,
  row: ComputedRow,
  lang: Language
): string {
  const disclaimerEn = `\n\n[Generated by PARETO v${APP_VERSION} — draft for research design exploration only; provided "AS IS" without warranty and with no guarantee of IRB or regulatory acceptance. Verify independently with a qualified biostatistician and reference software before submission.]`;
  const disclaimerZh = `\n\n[由 PARETO v${APP_VERSION} 生成 — 仅供科研方案设计与探索参考，按“原样（AS IS）”提供且不附带任何担保，不保证通过伦理委员会或监管机构审评；定稿或申报前须由生物统计师并使用独立统计软件复核。]`;

  if (lang === 'en') return `${proc.generateReport(row, 'en')}${disclaimerEn}`;
  if (lang === 'zh') return `${proc.generateReport(row, 'zh')}${disclaimerZh}`;
  if (lang === 'zh-TW') {
    return toTraditionalChinese(`${proc.generateReport(row, 'zh')}${disclaimerZh}`);
  }

  const pwrPct = (row.achievedPower * 100).toFixed(2);
  const dropPct = (row.dropoutRate * 100).toFixed(1);
  const ref = proc.references[0];
  const cite = ref ? `${ref.authors} (${ref.year})` : 'PARETO Statistical Kernel';
  const procTitle = localizeText(proc.nameEn, proc.nameZh, lang);
  const isConfidenceProc = Boolean(proc.directSampleSize);
  const armsDesc =
    row.n2 !== undefined
      ? `n1 = ${row.n1}, n2 = ${row.n2} (N = ${row.totalN})`
      : `N = ${row.totalN}`;

  let body: string;
  switch (lang) {
    case 'ja':
      body = isConfidenceProc
        ? `【症例数設定根拠（草案）】${procTitle}（${cite}）に基づき、信頼水準 ${pwrPct}% で目標精度（${row.effectLabelEn} = ${row.effectSize}）を達成するために必要な有効症例数は ${armsDesc} 例である。${row.dropoutRate > 0 ? `想定脱落率 ${dropPct}% を考慮した目標登録総症例数は ${row.dropoutAdjustedN} 例となる。` : ''}`
        : `【症例数設定根拠（草案）】${procTitle}（${cite}）に基づき、有意水準 α = ${row.alpha}、想定効果量 ${row.effectLabelEn} = ${row.effectSize} のもとで解析対象症例数を ${armsDesc} 例と設定した場合、統計的検出力（達成パワー）は ${pwrPct}% となる。${row.dropoutRate > 0 ? `さらに想定脱落率 ${dropPct}% を見込むと、目標登録総症例数は ${row.dropoutAdjustedN} 例となる。` : ''}`;
      break;
    case 'ko':
      body = isConfidenceProc
        ? `[표본크기 산출 근거 초안] ${procTitle} (${cite}) 방법에 따라 신뢰수준 ${pwrPct}%에서 목표 정밀도(${row.effectLabelEn} = ${row.effectSize})를 달성하기 위한 유효 표본크기는 ${armsDesc}명이다.${row.dropoutRate > 0 ? ` 예상 중도탈락률 ${dropPct}%를 반영한 최종 목표 등록 대상자 수는 총 ${row.dropoutAdjustedN}명이다.` : ''}`
        : `[표본크기 산출 근거 초안] ${procTitle} (${cite}) 방법에 따라 유의수준 α = ${row.alpha}, 가정된 효과크기 (${row.effectLabelEn} = ${row.effectSize}) 조건에서 유효 표본크기 ${armsDesc}명을 확보할 경우 ${pwrPct}%의 통계적 검정력을 달성한다.${row.dropoutRate > 0 ? ` 예상 중도탈락률 ${dropPct}%를 반영한 최종 목표 등록 대상자 수는 총 ${row.dropoutAdjustedN}명이다.` : ''}`;
      break;
    case 'es':
      body = isConfidenceProc
        ? `Justificación del tamaño muestral (borrador): Mediante "${procTitle}" (${cite}), para alcanzar una precisión objetivo (${row.effectLabelEn} = ${row.effectSize}) con un nivel de confianza del ${pwrPct}%, se requiere un tamaño muestral evaluable de ${armsDesc} sujetos.${row.dropoutRate > 0 ? ` Ajustando por una tasa esperada de pérdidas del ${dropPct}%, se deberán reclutar ${row.dropoutAdjustedN} participantes.` : ''}`
        : `Justificación del tamaño muestral (borrador): Mediante el procedimiento "${procTitle}" (${cite}) con un nivel de significación α = ${row.alpha} y un tamaño del efecto esperado (${row.effectLabelEn} = ${row.effectSize}), un tamaño muestral evaluable de ${armsDesc} sujetos proporciona una potencia estadística del ${pwrPct}%.${row.dropoutRate > 0 ? ` Ajustando por una tasa esperada de pérdidas del ${dropPct}%, se deberán reclutar un total de ${row.dropoutAdjustedN} participantes.` : ''}`;
      break;
    case 'fr':
      body = isConfidenceProc
        ? `Justification de la taille d'échantillon (brouillon) : Selon « ${procTitle} » (${cite}), pour garantir une précision cible (${row.effectLabelEn} = ${row.effectSize}) au niveau de confiance de ${pwrPct} %, un effectif évaluable de ${armsDesc} sujets est requis.${row.dropoutRate > 0 ? ` Avec un taux d'attrition anticipé de ${dropPct} %, l'effectif total à inclure est de ${row.dropoutAdjustedN} participants.` : ''}`
        : `Justification de la taille d'échantillon (brouillon) : Selon la méthode « ${procTitle} » (${cite}), au seuil α = ${row.alpha} pour une taille d'effet attendue (${row.effectLabelEn} = ${row.effectSize}), un effectif évaluable de ${armsDesc} sujets permet d'atteindre une puissance statistique de ${pwrPct} %.${row.dropoutRate > 0 ? ` En tenant compte d'un taux d'attrition anticipé de ${dropPct} %, l'effectif total à inclure est de ${row.dropoutAdjustedN} participants.` : ''}`;
      break;
    case 'de':
      body = isConfidenceProc
        ? `Fallzahlplanung (Entwurf): Basierend auf „${procTitle}“ (${cite}) ist zur Erreichung der Zielpräzision (${row.effectLabelEn} = ${row.effectSize}) bei einem Konfidenzniveau von ${pwrPct} % eine auswertbare Stichprobengröße von ${armsDesc} Probanden erforderlich.${row.dropoutRate > 0 ? ` Unter Berücksichtigung einer Drop-out-Rate von ${dropPct} % sind ${row.dropoutAdjustedN} Teilnehmende einzuschließen.` : ''}`
        : `Fallzahlplanung (Entwurf): Basierend auf dem Verfahren „${procTitle}“ (${cite}) bei einem Signifikanzniveau von α = ${row.alpha} und einer angenommenen Effektstärke (${row.effectLabelEn} = ${row.effectSize}) erreicht eine auswertbare Stichprobengröße von ${armsDesc} Probanden eine statistische Teststärke (Power) von ${pwrPct} %.${row.dropoutRate > 0 ? ` Unter Berücksichtigung einer erwarteten Drop-out-Rate von ${dropPct} % sind insgesamt ${row.dropoutAdjustedN} Teilnehmende einzuschließen.` : ''}`;
      break;
    case 'pt':
      body = isConfidenceProc
        ? `Cálculo do tamanho amostral (rascunho): Utilizando "${procTitle}" (${cite}), para atingir a precisão alvo (${row.effectLabelEn} = ${row.effectSize}) com nível de confiança de ${pwrPct}%, são necessários ${armsDesc} participantes avaliáveis.${row.dropoutRate > 0 ? ` Considerando perda esperada de ${dropPct}%, deverão ser recrutados ${row.dropoutAdjustedN} participantes.` : ''}`
        : `Cálculo do tamanho amostral (rascunho): Utilizando o método "${procTitle}" (${cite}) com nível de significância α = ${row.alpha} e tamanho de efeito esperado (${row.effectLabelEn} = ${row.effectSize}), uma amostra avaliável de ${armsDesc} participantes proporciona poder estatístico de ${pwrPct}%.${row.dropoutRate > 0 ? ` Considerando uma taxa esperada de perda de seguimento de ${dropPct}%, deverão ser recrutados ${row.dropoutAdjustedN} participantes no total.` : ''}`;
      break;
    default:
      body = proc.generateReport(row, 'en');
  }
  return `${body}${disclaimerEn}`;
}
