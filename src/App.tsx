import {
  BookOpen,
  Check,
  Code2,
  Copy,
  Download,
  FileText,
  Languages,
  LineChart,
  Play,
  RotateCcw,
  Search,
  ShieldCheck,
  SlidersHorizontal,
  Sparkles,
  Table2,
} from 'lucide-react';
import { useEffect, useMemo, useRef, useState } from 'react';
import {
  ALL_PROCEDURES,
  DESIGN_PRESETS,
  HYPOTHESIS_FILTERS,
  METHOD_DOMAINS,
  PROCEDURE_DOMAIN_MAP,
  PROCEDURE_MAP,
} from './catalog/procedureCatalog';
import { AiCopilotModal } from './components/AiCopilotModal';
import { DesignToolsModal } from './components/DesignToolsModal';
import { MathFormula } from './components/MathFormula';
import { PowerCurveChart } from './components/PowerCurveChart';
import { TutorialHelpModal } from './components/TutorialHelpModal';
import { executeProcedureGrid } from './engine/solver/universalSolver';
import type {
  DesignPresetEntry,
  HypothesisFilterKey,
  Language,
  MethodDomainMeta,
  ProcedureDefinition,
  SolveTarget,
} from './engine/types';
import {
  initWasmKernel,
  isWasmAccelerated,
  simulateRnaSeqNbPower,
  simulateWelchPower,
} from './engine/wasm/wasmBridge';
import {
  APP_VERSION,
  DEFAULT_LANGUAGE,
  formatProtocolStatement,
  getProtocolTranslateUi,
  getUiText,
  localizeText,
  SUPPORTED_LANGUAGES,
} from './i18n/locales';
import {
  BENCHMARKED_ENGINE_COUNT,
  runAllLiteratureBenchmarks,
} from './validation/literatureBenchmarks';

const DOMAIN_META_MAP: Record<string, MethodDomainMeta> = Object.fromEntries(
  METHOD_DOMAINS.map((d) => [d.id, d])
);

function buildDefaultInputs(proc: ProcedureDefinition): Record<string, number | string> {
  const out: Record<string, number | string> = {};
  for (const f of proc.parameters) {
    out[f.key] = f.defaultValue;
  }
  return out;
}

export function App() {
  const [lang, setLang] = useState<Language>(() => {
    try {
      const saved = localStorage.getItem('pareto-lang');
      if (saved && SUPPORTED_LANGUAGES.some((item) => item.code === saved)) {
        return saved as Language;
      }
    } catch {}
    return DEFAULT_LANGUAGE;
  });
  const ui = getUiText(lang);
  const protocolTransUi = getProtocolTranslateUi(lang);
  const activeLangMeta =
    SUPPORTED_LANGUAGES.find((item) => item.code === lang) ?? SUPPORTED_LANGUAGES[0];

  const [themePref, setThemePref] = useState<'light dark' | 'light' | 'dark'>(() => {
    try {
      const saved = localStorage.getItem('color-scheme');
      if (saved === 'light' || saved === 'dark') return saved;
    } catch {}
    return 'light dark';
  });
  const [wasmReady, setWasmReady] = useState(false);

  // Navigation state
  const [navMode, setNavMode] = useState<'kernels' | 'full_catalog'>('kernels');
  const [searchQuery, setSearchQuery] = useState('');
  const [hypothesisFilter, setHypothesisFilter] = useState<HypothesisFilterKey>('all');
  const [expandedDomainId, setExpandedDomainId] = useState<string>('domain-omics-genetics');

  // Active procedure & form state
  const [activeProcId, setActiveProcId] = useState<string>('two-sample-means');
  const activeProc = PROCEDURE_MAP[activeProcId] ?? ALL_PROCEDURES[0];
  const [solveTarget, setSolveTarget] = useState<SolveTarget>('sample_size');
  const [inputs, setInputs] = useState<Record<string, number | string>>(() =>
    buildDefaultInputs(PROCEDURE_MAP['two-sample-means'])
  );
  const [selectedRowIdx, setSelectedRowIdx] = useState(0);
  const [activeTab, setActiveTab] = useState<'table' | 'curves' | 'report' | 'code'>('table');
  const [copiedKey, setCopiedKey] = useState<string | null>(null);
  const [mcPowerResult, setMcPowerResult] = useState<number | null>(null);
  const [translatedProtocolKey, setTranslatedProtocolKey] = useState<string | null>(null);
  const [showEnglishLangHint, setShowEnglishLangHint] = useState(false);

  // Native <dialog> refs
  const aiDialogRef = useRef<HTMLDialogElement | null>(null);
  const valDialogRef = useRef<HTMLDialogElement | null>(null);
  const toolsDialogRef = useRef<HTMLDialogElement | null>(null);
  const tutorialDialogRef = useRef<HTMLDialogElement | null>(null);

  useEffect(() => {
    document.documentElement.lang = activeLangMeta.htmlLang;
  }, [activeLangMeta.htmlLang]);

  useEffect(() => {
    initWasmKernel().then((ok) => setWasmReady(ok || isWasmAccelerated()));
  }, []);

  const handleLanguageChange = (nextLang: Language) => {
    setLang(nextLang);
    setShowEnglishLangHint(false);
    try {
      if (nextLang === DEFAULT_LANGUAGE) localStorage.removeItem('pareto-lang');
      else localStorage.setItem('pareto-lang', nextLang);
    } catch {}
  };

  const handleThemeChange = (next: 'light dark' | 'light' | 'dark') => {
    setThemePref(next);
    const meta = document.querySelector('meta[name="color-scheme"]');
    if (meta) meta.setAttribute('content', next);
    try {
      if (next === 'light dark') localStorage.removeItem('color-scheme');
      else localStorage.setItem('color-scheme', next);
    } catch {}
  };

  const selectProcedure = (
    procId: string,
    presets?: Record<string, number | string>,
    targetOverride?: SolveTarget
  ) => {
    const proc = PROCEDURE_MAP[procId];
    if (!proc) return;
    setActiveProcId(procId);
    const defaults = buildDefaultInputs(proc);
    setInputs(presets ? { ...defaults, ...presets } : defaults);
    const nextTarget =
      targetOverride && proc.supportedTargets.includes(targetOverride)
        ? targetOverride
        : proc.supportedTargets[0];
    setSolveTarget(nextTarget);
    setSelectedRowIdx(0);
    setMcPowerResult(null);
  };

  const handleSelectPreset = (preset: DesignPresetEntry) => {
    if (PROCEDURE_MAP[preset.procedureId]) {
      selectProcedure(preset.procedureId, preset.presetParams);
    }
  };

  // Live calculation output
  const output = useMemo(
    () => executeProcedureGrid(activeProc, solveTarget, inputs),
    [activeProc, solveTarget, inputs]
  );

  const activeRow = output.rows[selectedRowIdx] ?? output.rows[0];
  const englishProtocolText = activeRow
    ? formatProtocolStatement(activeProc, activeRow, 'en')
    : '';
  const protocolSnapshotKey = `${lang}::${activeProc.id}::${selectedRowIdx}::${englishProtocolText}`;
  const isProtocolTranslated =
    lang !== 'en' && translatedProtocolKey === protocolSnapshotKey;
  const benchmarks = useMemo(() => runAllLiteratureBenchmarks(), []);
  const passedCount = benchmarks.filter((b) => b.passed).length;

  // Filtered navigation lists (search query + hypothesis filter)
  const qLower = searchQuery.trim().toLowerCase();
  const procSupportsHypothesis = useMemo(() => {
    const map: Record<string, Set<string>> = {};
    for (const p of DESIGN_PRESETS) {
      if (!map[p.procedureId]) map[p.procedureId] = new Set();
      map[p.procedureId].add(p.hypothesisType);
    }
    return map;
  }, []);

  const filteredProcedures = useMemo(() => {
    return ALL_PROCEDURES.filter((p) => {
      if (
        hypothesisFilter !== 'all' &&
        !procSupportsHypothesis[p.id]?.has(hypothesisFilter)
      ) {
        return false;
      }
      if (!qLower) return true;
      return (
        p.nameEn.toLowerCase().includes(qLower) ||
        p.nameZh.toLowerCase().includes(qLower) ||
        p.summaryEn.toLowerCase().includes(qLower) ||
        p.summaryZh.toLowerCase().includes(qLower) ||
        localizeText(p.nameEn, p.nameZh, lang).toLowerCase().includes(qLower) ||
        localizeText(p.summaryEn, p.summaryZh, lang).toLowerCase().includes(qLower)
      );
    });
  }, [qLower, lang, hypothesisFilter, procSupportsHypothesis]);

  const presetsByDomain = useMemo(() => {
    const map: Record<string, DesignPresetEntry[]> = {};
    for (const d of METHOD_DOMAINS) map[d.id] = [];
    for (const s of DESIGN_PRESETS) {
      if (hypothesisFilter !== 'all' && s.hypothesisType !== hypothesisFilter) {
        continue;
      }
      if (
        !qLower ||
        s.titleEn.toLowerCase().includes(qLower) ||
        s.titleZh.toLowerCase().includes(qLower) ||
        localizeText(s.titleEn, s.titleZh, lang).toLowerCase().includes(qLower)
      ) {
        if (!map[s.domainId]) map[s.domainId] = [];
        map[s.domainId].push(s);
      }
    }
    return map;
  }, [qLower, lang, hypothesisFilter]);

  const handleCopy = async (key: string, text: string) => {
    try {
      await navigator.clipboard.writeText(text);
      setCopiedKey(key);
      setTimeout(() => setCopiedKey(null), 1800);
    } catch {}
  };

  const handleExportCsv = () => {
    if (!output.rows.length) return;
    const notice = `"PARETO v${APP_VERSION} (research design tool; provided AS IS without warranty; no guarantee of IRB/regulatory acceptance; verify independently)"`;
    const headers = [
      'Scenario',
      'n1',
      'n2',
      'Total_N',
      'Dropout_Rate',
      'Enrollment_N_Adjusted',
      'Achieved_Power',
      'Target_Power',
      'Alpha',
      'Effect_Size',
      'Generator_Notice',
    ];
    const lines = [
      headers.join(','),
      ...output.rows.map((r, i) =>
        [
          i + 1,
          r.n1,
          r.n2 ?? '',
          r.totalN,
          r.dropoutRate,
          r.dropoutAdjustedN,
          r.achievedPower.toFixed(5),
          r.targetPower.toFixed(4),
          r.alpha,
          r.effectSize,
          notice,
        ].join(',')
      ),
    ];
    const blob = new Blob([lines.join('\n')], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `pareto-${activeProc.id}-results.csv`;
    a.click();
    URL.revokeObjectURL(url);
  };

  const handleRunWasmMonteCarloCheck = () => {
    if (!activeRow) return;
    if (activeProc.id === 'rnaseq-nb-de') {
      const cv1 = Math.max(0.001, Number(activeRow.params.cvBio1 ?? 0.4));
      const rawCv2 = Number(activeRow.params.cvBio2 ?? 0);
      const cv2 = rawCv2 > 0 ? rawCv2 : cv1;
      const alphaStar = Number(activeRow.extraMetrics?.perGeneAlphaStar ?? activeRow.alpha);
      const simPwr = simulateRnaSeqNbPower({
        n1: activeRow.n1,
        n2: activeRow.n2 ?? activeRow.n1,
        depth: Math.max(0.1, Number(activeRow.params.readDepth ?? 20)),
        foldChange: activeRow.effectSize,
        cv1,
        cv2,
        alpha: Number.isFinite(alphaStar) && alphaStar > 0 ? alphaStar : activeRow.alpha,
        sims: 10000,
      });
      setMcPowerResult(simPwr);
      return;
    }
    if (activeProc.id !== 'two-sample-means') return;
    const sd1 = Number(activeRow.params.sd1 ?? 10);
    const varMode = String(activeRow.params.varianceAssumption ?? 'equal_t');
    const sd2 = varMode === 'equal_t' ? sd1 : Number(activeRow.params.sd2 ?? sd1);
    const hyp = String(activeRow.params.hypothesis ?? 'inequality');
    const margin =
      hyp === 'non_inferiority'
        ? -Math.abs(Number(activeRow.params.margin ?? 0))
        : hyp === 'superiority_margin'
          ? Math.abs(Number(activeRow.params.margin ?? 0))
          : 0;
    const simPwr = simulateWelchPower({
      n1: activeRow.n1,
      n2: activeRow.n2 ?? activeRow.n1,
      diff: activeRow.effectSize,
      sd1,
      sd2,
      margin,
      alpha: activeRow.alpha,
      twoSided: hyp === 'inequality' && activeRow.params.alternative !== 'one_sided',
      sims: 10000,
    });
    setMcPowerResult(simPwr);
  };

  return (
    <div className="app-shell">
      {/* Top Application Bar */}
      <header className="topbar">
        <div className="brand-group">
          <span className="brand-mark" aria-hidden="true">
            PARETO
          </span>
          <div>
            <h1 className="brand-title">
              PARETO — Power And Resource Evaluation for Trials and Omics
            </h1>
            <div className="brand-subtitle">
              {ui.subtitleTemplate(
                METHOD_DOMAINS.length,
                ALL_PROCEDURES.length,
                DESIGN_PRESETS.length
              )}
            </div>
          </div>
        </div>

        <div className="topbar-actions">
          <span className="status-chip" title="Mathematical Engine Status">
            <Check size={14} aria-hidden="true" />
            <span>
              {wasmReady ? 'Rust/WASM + TS Exact' : 'TS Exact IEEE-754'} ·{' '}
              {ui.validatedChip(
                passedCount,
                benchmarks.length,
                BENCHMARKED_ENGINE_COUNT,
                ALL_PROCEDURES.length
              )}
            </span>
          </span>

          <button
            type="button"
            id="open-ai-copilot-btn"
            className="btn-primary btn-compact"
            onClick={() => aiDialogRef.current?.showModal()}
          >
            <Sparkles size={15} aria-hidden="true" />
            <span>{ui.aiCopilotBtn}</span>
          </button>

          <button
            type="button"
            id="open-tutorial-btn"
            className="btn-tonal btn-compact"
            onClick={() => tutorialDialogRef.current?.showModal()}
          >
            <BookOpen size={15} aria-hidden="true" />
            <span>{ui.tutorialBtn}</span>
          </button>

          <button
            type="button"
            id="open-design-tools-btn"
            className="btn-tonal btn-compact"
            onClick={() => toolsDialogRef.current?.showModal()}
          >
            <SlidersHorizontal size={15} aria-hidden="true" />
            <span>{ui.designToolsBtn}</span>
          </button>

          <button
            type="button"
            id="open-validation-suite-btn"
            className="btn-tonal btn-compact"
            onClick={() => valDialogRef.current?.showModal()}
          >
            <ShieldCheck size={15} aria-hidden="true" />
            <span>{ui.validationSuiteBtn}</span>
          </button>

          <select
            id="theme-scheme-select"
            aria-label={localizeText('Color scheme', '外观主题模式', lang)}
            className="btn-secondary btn-compact"
            value={themePref}
            onChange={(e) =>
              handleThemeChange(e.target.value as 'light dark' | 'light' | 'dark')
            }
          >
            <option value="light dark">{ui.themeSystem}</option>
            <option value="light">{ui.themeLight}</option>
            <option value="dark">{ui.themeDark}</option>
          </select>

          <select
            id="lang-switcher-select"
            aria-label={ui.langAriaLabel}
            className="btn-secondary btn-compact"
            value={lang}
            onChange={(e) => handleLanguageChange(e.target.value as Language)}
          >
            {SUPPORTED_LANGUAGES.map((item) => (
              <option key={item.code} value={item.code}>
                {item.nativeLabel}
              </option>
            ))}
          </select>
        </div>
      </header>

      {/* Main 3-Pane Workstation */}
      <div className="workstation-grid">
        {/* Left Navigation Sidebar */}
        <aside
          className="catalog-sidebar"
          aria-label={localizeText('Statistical Procedure Directory', '统计检验目录导航', lang)}
        >
          <div className="sidebar-header">
            <div className="mode-switcher" role="group" aria-label="Catalog View Mode">
              <button
                type="button"
                id="nav-mode-kernels-btn"
                className="mode-btn"
                aria-pressed={navMode === 'kernels'}
                onClick={() => setNavMode('kernels')}
              >
                {navMode === 'kernels' && <Check size={14} aria-hidden="true" />}
                <span>{ui.coreEnginesTab(ALL_PROCEDURES.length)}</span>
              </button>
              <button
                type="button"
                id="nav-mode-full-btn"
                className="mode-btn"
                aria-pressed={navMode === 'full_catalog'}
                onClick={() => setNavMode('full_catalog')}
              >
                {navMode === 'full_catalog' && <Check size={14} aria-hidden="true" />}
                <span>{ui.fullCategoriesTab(METHOD_DOMAINS.length)}</span>
              </button>
            </div>

            <search>
              <label htmlFor="procedure-search-input" className="visually-hidden">
                {ui.searchPlaceholder}
              </label>
              <div className="m3-search-wrap">
                <Search size={16} className="m3-search-icon" aria-hidden="true" />
                <input
                  id="procedure-search-input"
                  type="search"
                  className="search-input"
                  autoCorrect="off"
                  autoCapitalize="none"
                  spellCheck={false}
                  placeholder={ui.searchPlaceholder}
                  value={searchQuery}
                  onChange={(e) => setSearchQuery(e.target.value)}
                />
              </div>
            </search>

            <div>
              <label htmlFor="hypothesis-filter-select" className="visually-hidden">
                {localizeText('Hypothesis Filter', '按假设检验类型筛选', lang)}
              </label>
              <select
                id="hypothesis-filter-select"
                className="field-control"
                style={{ fontSize: '0.78rem', paddingBlock: '0.38rem' }}
                value={hypothesisFilter}
                onChange={(e) =>
                  setHypothesisFilter(e.target.value as HypothesisFilterKey)
                }
              >
                {HYPOTHESIS_FILTERS.map((hf) => (
                  <option key={hf.key} value={hf.key}>
                    {localizeText(hf.labelEn, hf.labelZh, lang)}
                  </option>
                ))}
              </select>
            </div>
          </div>

          <div className="catalog-scroll">
            {navMode === 'kernels' ? (
              filteredProcedures.length === 0 ? (
                <div className="muted-caption" style={{ padding: '0.75rem' }}>
                  {ui.noMatchText}
                </div>
              ) : (
                filteredProcedures.map((proc) => {
                  const domain = DOMAIN_META_MAP[PROCEDURE_DOMAIN_MAP[proc.id]];
                  return (
                    <button
                      key={proc.id}
                      type="button"
                      id={`proc-nav-${proc.id}`}
                      className="proc-item-btn"
                      aria-current={activeProc.id === proc.id}
                      onClick={() => selectProcedure(proc.id)}
                    >
                      <span className="proc-item-title">
                        {localizeText(proc.nameEn, proc.nameZh, lang)}
                      </span>
                      <span className="proc-item-sub">
                        <span>
                          {domain
                            ? localizeText(domain.nameEn, domain.nameZh, lang)
                            : proc.id}
                        </span>
                        <span>{proc.supportedTargets.length} modes</span>
                      </span>
                    </button>
                  );
                })
              )
            ) : (
              METHOD_DOMAINS.map((dom) => {
                const domPresets = presetsByDomain[dom.id] ?? [];
                if ((qLower || hypothesisFilter !== 'all') && domPresets.length === 0) {
                  return null;
                }
                const isOpen =
                  Boolean(qLower) ||
                  hypothesisFilter !== 'all' ||
                  expandedDomainId === dom.id;
                return (
                  <div key={dom.id} style={{ marginBlockEnd: '0.35rem' }}>
                    <button
                      type="button"
                      className="proc-item-btn"
                      aria-expanded={isOpen}
                      onClick={() =>
                        setExpandedDomainId((prev) => (prev === dom.id ? '' : dom.id))
                      }
                    >
                      <span className="proc-item-title" style={{ fontWeight: 600 }}>
                        {dom.order.toString().padStart(2, '0')}.{' '}
                        {localizeText(dom.nameEn, dom.nameZh, lang)}
                      </span>
                      <span className="proc-item-sub">
                        <span>{localizeText(dom.groupEn, dom.groupZh, lang)}</span>
                        <span>{domPresets.length}</span>
                      </span>
                    </button>
                    {isOpen && (
                      <div style={{ paddingInlineStart: '0.65rem' }}>
                        {domPresets.map((sc) => (
                          <button
                            key={sc.id}
                            type="button"
                            className="proc-item-btn"
                            onClick={() => handleSelectPreset(sc)}
                          >
                            <span className="proc-item-title" style={{ fontSize: '0.79rem' }}>
                              {localizeText(sc.titleEn, sc.titleZh, lang)}
                            </span>
                            <span className="proc-item-sub">
                              <span>{ui.liveEngineBadge}</span>
                              <span>{sc.hypothesisType.replace('_', '-')}</span>
                            </span>
                          </button>
                        ))}
                      </div>
                    )}
                  </div>
                );
              })
            )}
          </div>
        </aside>

        {/* Middle Parameter Specification Form */}
        <section
          className="params-pane"
          aria-label={localizeText('Design Parameter Inputs', '设计参数设定', lang)}
        >
          <div className="pane-card">
              <h2 className="proc-header-title">
                {localizeText(activeProc.nameEn, activeProc.nameZh, lang)}
              </h2>
              <p className="proc-summary">
                {localizeText(activeProc.summaryEn, activeProc.summaryZh, lang)}
              </p>
              <MathFormula
                latex={activeProc.formulaLatex}
                label={localizeText(
                  'Statistical Distribution Model',
                  '统计分布与检验模型公式',
                  lang
                )}
              />

              <form
                id="procedure-params-form"
                onSubmit={(e) => {
                  e.preventDefault();
                }}
              >
                {activeProc.supportedTargets.length > 1 && (
                  <fieldset className="form-fieldset">
                    <legend>{ui.solveForLegend}</legend>
                    <div className="m3-segmented-group">
                      {activeProc.supportedTargets.map((t) => (
                        <label key={t} className="m3-segment-label">
                          <input
                            type="radio"
                            name="solveTarget"
                            value={t}
                            checked={solveTarget === t}
                            onChange={() => {
                              setSolveTarget(t);
                              setSelectedRowIdx(0);
                            }}
                          />
                          {solveTarget === t && <Check size={14} aria-hidden="true" />}
                          <span>
                            {t === 'sample_size'
                              ? ui.targetSampleSize
                              : t === 'power'
                                ? ui.targetPower
                                : ui.targetEffectSize}
                          </span>
                        </label>
                      ))}
                    </div>
                  </fieldset>
                )}

                {activeProc.parameters.map((field) => {
                  if (field.hideWhenTarget === solveTarget) return null;
                  if (field.visibleWhen && !field.visibleWhen(inputs)) return null;
                  const inputId = `param-${activeProc.id}-${field.key}`;
                  const hintId = `${inputId}-hint`;
                  const currentVal = inputs[field.key] ?? field.defaultValue;

                  return (
                    <div key={field.key} className="field-group">
                      <label htmlFor={inputId} className="field-label">
                        <span>{localizeText(field.labelEn, field.labelZh, lang)}</span>
                        {field.allowGrid && (
                          <span className="grid-badge">{ui.multiGridBadge}</span>
                        )}
                      </label>

                      {field.type === 'select' && field.options ? (
                        <select
                          id={inputId}
                          name={field.key}
                          className="field-control"
                          aria-describedby={hintId}
                          value={String(currentVal)}
                          onChange={(e) => {
                            setInputs((prev) => ({ ...prev, [field.key]: e.target.value }));
                            setSelectedRowIdx(0);
                          }}
                        >
                          {field.options.map((opt) => (
                            <option key={opt.value} value={opt.value}>
                              {localizeText(opt.labelEn, opt.labelZh, lang)}
                            </option>
                          ))}
                        </select>
                      ) : field.allowGrid ? (
                        <input
                          id={inputId}
                          name={field.key}
                          type="text"
                          className="field-control"
                          aria-describedby={hintId}
                          value={String(currentVal)}
                          onChange={(e) => {
                            setInputs((prev) => ({ ...prev, [field.key]: e.target.value }));
                            setSelectedRowIdx(0);
                          }}
                        />
                      ) : (
                        <input
                          id={inputId}
                          name={field.key}
                          type="number"
                          className="field-control"
                          min={field.min}
                          max={field.max}
                          step={field.step ?? 'any'}
                          aria-describedby={hintId}
                          value={String(currentVal)}
                          onChange={(e) => {
                            setInputs((prev) => ({
                              ...prev,
                              [field.key]: e.target.value === '' ? '' : Number(e.target.value),
                            }));
                            setSelectedRowIdx(0);
                          }}
                        />
                      )}

                      <span id={hintId} className="field-hint">
                        {localizeText(field.hintEn, field.hintZh, lang)}
                      </span>
                    </div>
                  );
                })}

                <div style={{ display: 'flex', gap: '0.5rem', flexWrap: 'wrap' }}>
                  <button
                    type="button"
                    id="reset-defaults-btn"
                    className="btn-secondary btn-compact"
                    onClick={() => selectProcedure(activeProc.id)}
                  >
                    <RotateCcw size={14} aria-hidden="true" />
                    <span>{ui.resetDefaultsBtn}</span>
                  </button>
                  {(activeProc.id === 'two-sample-means' ||
                    activeProc.id === 'rnaseq-nb-de') && (
                    <button
                      type="button"
                      id="run-wasm-mc-btn"
                      className="btn-tonal btn-compact"
                      onClick={handleRunWasmMonteCarloCheck}
                    >
                      <Play size={14} aria-hidden="true" />
                      <span>{ui.wasmMonteCarloBtn}</span>
                    </button>
                  )}
                </div>
              </form>
            </div>
        </section>

        {/* Right Output Workstation */}
        <main
          className="results-pane"
          aria-label={localizeText(
            'Calculation Results and Protocol Output',
            '计算结果与方案报告输出',
            lang
          )}
        >
          {activeRow && (
            <>
              {/* Key KPI Metric Cards */}
              <div className="kpi-strip">
                <div className="kpi-box">
                  <div className="kpi-label">{ui.kpiTotalSampleSize}</div>
                  <div className="kpi-value">{activeRow.totalN.toLocaleString()}</div>
                  <div className="kpi-note">
                    {activeRow.n2 !== undefined
                      ? `n1 = ${activeRow.n1.toLocaleString()} · n2 = ${activeRow.n2.toLocaleString()}`
                      : `N = ${activeRow.n1.toLocaleString()}`}
                  </div>
                </div>

                <div className="kpi-box kpi-box-accent">
                  <div className="kpi-label">{ui.kpiDropoutEnrollment}</div>
                  <div className="kpi-value">
                    {activeRow.dropoutAdjustedN.toLocaleString()}
                  </div>
                  <div className="kpi-note">
                    {ui.kpiDropoutInflatedNote((activeRow.dropoutRate * 100).toFixed(1))}
                  </div>
                </div>

                <div className="kpi-box">
                  <div className="kpi-label">
                    {activeProc.directSampleSize
                      ? ui.kpiConfidenceLevel
                      : ui.kpiAchievedPower}
                  </div>
                  <div className="kpi-value">
                    {(activeRow.achievedPower * 100).toFixed(2)}%
                  </div>
                  <div className="kpi-note">
                    α = {activeRow.alpha} · {output.rows.length} {ui.kpiGridRows} (
                    {output.elapsedMs} ms)
                  </div>
                </div>

                <div className="kpi-box">
                  <div className="kpi-label">
                    {localizeText(activeRow.effectLabelEn, activeRow.effectLabelZh, lang)}
                  </div>
                  <div className="kpi-value">{activeRow.effectSize}</div>
                  <div className="kpi-note">
                    {mcPowerResult !== null
                      ? `WASM MC (10k): ${(mcPowerResult * 100).toFixed(2)}%`
                      : activeRow.extraMetrics
                        ? Object.entries(activeRow.extraMetrics)
                            .slice(0, 2)
                            .map(([k, v]) => `${k}: ${v}`)
                            .join(' · ')
                        : 'Exact analytical kernel'}
                  </div>
                </div>
              </div>

              {/* Study-Design Parameter Warnings */}
              {output.warningsEn.map((wEn, idx) => (
                <div key={idx} className="audit-alert" role="status">
                  {localizeText(wEn, output.warningsZh[idx] ?? wEn, lang)}
                </div>
              ))}

              {/* Accessible Output Tabs */}
              <div>
                <div
                  className="tabs-bar"
                  role="tablist"
                  aria-label={localizeText('Output View Tabs', '结果视图标签页', lang)}
                >
                  <button
                    type="button"
                    role="tab"
                    id="tab-btn-table"
                    className="tab-btn"
                    aria-selected={activeTab === 'table'}
                    onClick={() => setActiveTab('table')}
                  >
                    <Table2 size={16} aria-hidden="true" />
                    <span>{ui.tabSummaryTable(output.rows.length)}</span>
                  </button>
                  {!activeProc.directSampleSize && (
                    <button
                      type="button"
                      role="tab"
                      id="tab-btn-curves"
                      className="tab-btn"
                      aria-selected={activeTab === 'curves'}
                      onClick={() => setActiveTab('curves')}
                    >
                      <LineChart size={16} aria-hidden="true" />
                      <span>{ui.tabPowerCurves}</span>
                    </button>
                  )}
                  <button
                    type="button"
                    role="tab"
                    id="tab-btn-report"
                    className="tab-btn"
                    aria-selected={activeTab === 'report'}
                    onClick={() => setActiveTab('report')}
                  >
                    <FileText size={16} aria-hidden="true" />
                    <span>{ui.tabProtocolStatements}</span>
                  </button>
                  <button
                    type="button"
                    role="tab"
                    id="tab-btn-code"
                    className="tab-btn"
                    aria-selected={activeTab === 'code'}
                    onClick={() => setActiveTab('code')}
                  >
                    <Code2 size={16} aria-hidden="true" />
                    <span>{ui.tabReproducibleCode}</span>
                  </button>
                </div>

                {/* Panel 1: Summary Table + Plots inline */}
                <div
                  role="tabpanel"
                  aria-labelledby="tab-btn-table"
                  hidden={activeTab !== 'table'}
                >
                  <div className="tabpanel-inner">
                    <div
                      style={{
                        display: 'flex',
                        justifyContent: 'space-between',
                        alignItems: 'center',
                        marginBlockEnd: '0.75rem',
                        flexWrap: 'wrap',
                        gap: '0.5rem',
                      }}
                    >
                      <span className="section-subtitle">{ui.numericSummaryCaption}</span>
                      <button
                        type="button"
                        id="export-csv-btn"
                        className="btn-tonal btn-compact"
                        onClick={handleExportCsv}
                      >
                        <Download size={15} aria-hidden="true" />
                        <span>{ui.exportCsvBtn}</span>
                      </button>
                    </div>

                    <div className="table-scroll">
                      <table className="data-table">
                        <thead>
                          <tr>
                            <th>#</th>
                            <th>n1</th>
                            {activeRow.n2 !== undefined && <th>n2</th>}
                            <th>{ui.colTotalN}</th>
                            <th>{ui.colEnrolledN}</th>
                            <th>{ui.colAchievedPower}</th>
                            <th>α</th>
                            <th>
                              {localizeText(
                                activeRow.effectLabelEn,
                                activeRow.effectLabelZh,
                                lang
                              )}
                            </th>
                          </tr>
                        </thead>
                        <tbody>
                          {output.rows.map((r, i) => (
                            <tr
                              key={r.id}
                              data-selected={i === selectedRowIdx}
                              style={{ cursor: 'pointer' }}
                              onClick={() => {
                                setSelectedRowIdx(i);
                                setMcPowerResult(null);
                              }}
                            >
                              <td>{i + 1}</td>
                              <td>{r.n1}</td>
                              {activeRow.n2 !== undefined && <td>{r.n2 ?? '—'}</td>}
                              <td>{r.totalN}</td>
                              <td>{r.dropoutAdjustedN}</td>
                              <td>{(r.achievedPower * 100).toFixed(2)}%</td>
                              <td>{r.alpha}</td>
                              <td>{r.effectSize}</td>
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </div>

                    {output.curves.length > 0 && (
                      <div style={{ marginBlockStart: '1.35rem' }}>
                        <PowerCurveChart
                          curves={output.curves}
                          targetPower={activeRow.targetPower}
                          lang={lang}
                        />
                      </div>
                    )}
                  </div>
                </div>

                {/* Panel 2: Dedicated Power Curves */}
                {!activeProc.directSampleSize && (
                  <div
                    role="tabpanel"
                    aria-labelledby="tab-btn-curves"
                    hidden={activeTab !== 'curves'}
                  >
                    <div className="tabpanel-inner">
                      <PowerCurveChart
                        curves={output.curves}
                        targetPower={activeRow.targetPower}
                        lang={lang}
                      />
                    </div>
                  </div>
                )}

                {/* Panel 3: English Protocol Statement + On-Demand Current-Language Translation */}
                <div
                  role="tabpanel"
                  aria-labelledby="tab-btn-report"
                  hidden={activeTab !== 'report'}
                >
                  <div className="tabpanel-inner">
                    <div
                      style={{
                        display: 'flex',
                        justifyContent: 'space-between',
                        alignItems: 'center',
                        flexWrap: 'wrap',
                        gap: '0.5rem',
                      }}
                    >
                      <h3 className="section-subtitle">
                        {ui.englishProtocolHeading(selectedRowIdx + 1)}
                      </h3>
                      <div style={{ display: 'flex', gap: '0.45rem', flexWrap: 'wrap' }}>
                        <button
                          type="button"
                          id="translate-protocol-btn"
                          className={
                            isProtocolTranslated
                              ? 'btn-tonal btn-compact'
                              : 'btn-primary btn-compact'
                          }
                          onClick={() => {
                            if (lang === 'en') {
                              setShowEnglishLangHint((prev) => !prev);
                              document.getElementById('lang-switcher-select')?.focus();
                              return;
                            }
                            setShowEnglishLangHint(false);
                            setTranslatedProtocolKey(
                              isProtocolTranslated ? null : protocolSnapshotKey
                            );
                          }}
                        >
                          <Languages size={15} aria-hidden="true" />
                          <span>
                            {isProtocolTranslated
                              ? protocolTransUi.hideTranslationBtn
                              : protocolTransUi.translateBtn}
                          </span>
                        </button>
                        <button
                          type="button"
                          className="btn-secondary btn-compact"
                          onClick={() => handleCopy('rep-en', englishProtocolText)}
                        >
                          {copiedKey === 'rep-en' ? (
                            <Check size={14} aria-hidden="true" />
                          ) : (
                            <Copy size={14} aria-hidden="true" />
                          )}
                          <span>{copiedKey === 'rep-en' ? ui.copiedBtn : ui.copyBtn}</span>
                        </button>
                      </div>
                    </div>
                    <div className="report-box">{englishProtocolText}</div>

                    {lang === 'en' && showEnglishLangHint && (
                      <div
                        className="audit-alert"
                        role="status"
                        style={{ marginBlockStart: '0.75rem' }}
                      >
                        {protocolTransUi.alreadyEnglishHint}
                      </div>
                    )}

                    {isProtocolTranslated && (
                      <>
                        <div
                          style={{
                            display: 'flex',
                            justifyContent: 'space-between',
                            alignItems: 'center',
                            marginBlockStart: '1.1rem',
                            gap: '0.5rem',
                          }}
                        >
                          <h3 className="section-subtitle">
                            {ui.primaryProtocolHeading(
                              activeLangMeta.nativeLabel,
                              selectedRowIdx + 1
                            )}
                          </h3>
                          <button
                            type="button"
                            className="btn-secondary btn-compact"
                            onClick={() =>
                              handleCopy(
                                'rep-translated',
                                formatProtocolStatement(activeProc, activeRow, lang)
                              )
                            }
                          >
                            {copiedKey === 'rep-translated' ? (
                              <Check size={14} aria-hidden="true" />
                            ) : (
                              <Copy size={14} aria-hidden="true" />
                            )}
                            <span>
                              {copiedKey === 'rep-translated' ? ui.copiedBtn : ui.copyBtn}
                            </span>
                          </button>
                        </div>
                        <div className="report-box">
                          {formatProtocolStatement(activeProc, activeRow, lang)}
                        </div>
                      </>
                    )}

                    <h3 className="section-subtitle" style={{ marginBlockStart: '1.1rem' }}>
                      {ui.referencesHeading}
                    </h3>
                    <ul
                      style={{
                        fontSize: '0.82rem',
                        color: 'var(--text-secondary)',
                        paddingInlineStart: '1.2rem',
                      }}
                    >
                      {activeProc.references.map((ref, idx) => (
                        <li key={idx} style={{ marginBlockEnd: '0.35rem' }}>
                          {ref.authors} ({ref.year}). <em>{ref.title}</em>. {ref.journal}.
                        </li>
                      ))}
                    </ul>
                  </div>
                </div>

                {/* Panel 4: Reproducible R & Python Code */}
                <div
                  role="tabpanel"
                  aria-labelledby="tab-btn-code"
                  hidden={activeTab !== 'code'}
                >
                  <div className="tabpanel-inner">
                    <div
                      style={{
                        display: 'flex',
                        justifyContent: 'space-between',
                        alignItems: 'center',
                        gap: '0.5rem',
                      }}
                    >
                      <h3 className="section-subtitle">{ui.rScriptHeading}</h3>
                      <button
                        type="button"
                        className="btn-secondary btn-compact"
                        onClick={() =>
                          handleCopy('code-r', activeProc.generateRCode(activeRow))
                        }
                      >
                        {copiedKey === 'code-r' ? (
                          <Check size={14} aria-hidden="true" />
                        ) : (
                          <Copy size={14} aria-hidden="true" />
                        )}
                        <span>{copiedKey === 'code-r' ? ui.copiedBtn : ui.copyBtn}</span>
                      </button>
                    </div>
                    <pre className="code-block">
                      <code>{activeProc.generateRCode(activeRow)}</code>
                    </pre>

                    <div
                      style={{
                        display: 'flex',
                        justifyContent: 'space-between',
                        alignItems: 'center',
                        marginBlockStart: '1.2rem',
                        gap: '0.5rem',
                      }}
                    >
                      <h3 className="section-subtitle">{ui.pyScriptHeading}</h3>
                      <button
                        type="button"
                        className="btn-secondary btn-compact"
                        onClick={() =>
                          handleCopy('code-py', activeProc.generatePythonCode(activeRow))
                        }
                      >
                        {copiedKey === 'code-py' ? (
                          <Check size={14} aria-hidden="true" />
                        ) : (
                          <Copy size={14} aria-hidden="true" />
                        )}
                        <span>{copiedKey === 'code-py' ? ui.copiedBtn : ui.copyBtn}</span>
                      </button>
                    </div>
                    <pre className="code-block">
                      <code>{activeProc.generatePythonCode(activeRow)}</code>
                    </pre>
                  </div>
                </div>
              </div>
            </>
          )}

          <footer
            className="muted-caption"
            style={{
              marginBlockStart: 'auto',
              paddingBlockStart: '0.75rem',
              borderBlockStart: '1px solid var(--md-sys-color-outline-variant)',
              lineHeight: 1.5,
            }}
          >
            <div>
              <strong>PARETO v{APP_VERSION}</strong> —{' '}
              {localizeText(
                'Research study-design & educational tool only (not a medical device or clinical decision tool). Provided "AS IS" without warranty; does not guarantee IRB or regulatory acceptance. Verify all assumptions and calculations independently with a qualified biostatistician and exported R/Python scripts before submission.',
                '仅供科研方案设计与教学探索（不属于医疗器械或临床诊疗决策工具）。按“原样（AS IS）”提供且不附带任何担保，不保证通过伦理委员会或监管审评；定稿或申报前请由生物统计师结合导出的 R/Python 脚本独立复核。',
                lang
              )}
            </div>
            <div style={{ marginBlockStart: '0.2rem' }}>
              © 2026 Jie Ping · Free for noncommercial &amp; academic use under PolyForm
              Noncommercial License 1.0.0 · Commercial licensing: pingjie811@gmail.com ·{' '}
              <a
                href="./THIRD_PARTY_NOTICES.md"
                target="_blank"
                rel="noreferrer"
                style={{ color: 'inherit', textDecoration: 'underline' }}
              >
                Third-Party Notices
              </a>
            </div>
          </footer>
        </main>
      </div>

      {/* Native Modal 1: AI Study-Design Assistant + Browser-Switch On-Device LLM Prompt */}
      <AiCopilotModal
        dialogRef={aiDialogRef}
        lang={lang}
        onApplyRecommendation={selectProcedure}
      />

      {/* Native Modal 2: Published Literature & Bioconductor Benchmark Suite */}
      <dialog
        ref={valDialogRef}
        aria-labelledby="val-dialog-title"
        onClick={(e) => {
          if ('closedBy' in HTMLDialogElement.prototype) return;
          if (e.target === valDialogRef.current) valDialogRef.current?.close('dismiss');
        }}
        {...({ closedby: 'any' } as Record<string, string>)}
      >
        <div className="dialog-inner">
          <div className="dialog-header">
            <h1 id="val-dialog-title">
              {ui.validationDialogTitle(passedCount, benchmarks.length)}
            </h1>
            <form method="dialog">
              <button value="close" className="btn-secondary btn-compact">
                {ui.closeBtn}
              </button>
            </form>
          </div>

          <div className="dialog-body">
            <p className="muted-caption" style={{ marginBlockEnd: '0.85rem' }}>
              {ui.validationDialogCaption(
                benchmarks.length,
                BENCHMARKED_ENGINE_COUNT,
                ALL_PROCEDURES.length
              )}
            </p>
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>{ui.validationColBenchmark}</th>
                    <th>{ui.validationColLiterature}</th>
                    <th>PARETO</th>
                    <th>{ui.validationColStatus}</th>
                    <th>{ui.validationColAction}</th>
                  </tr>
                </thead>
                <tbody>
                  {benchmarks.map((b) => (
                    <tr key={b.id}>
                      <td style={{ whiteSpace: 'normal', minInlineSize: '260px' }}>
                        <div style={{ fontWeight: 600 }}>
                          {localizeText(b.titleEn, b.titleZh, lang)}
                        </div>
                        <div className="muted-caption">{b.citation}</div>
                      </td>
                      <td className="mono">{b.expectedValue}</td>
                      <td className="mono" style={{ fontWeight: 700 }}>
                        {b.expectedMetric === 'achievedPower'
                          ? b.computedValue.toFixed(6)
                          : b.computedValue}
                      </td>
                      <td>
                        <span className="status-chip">
                          {b.passed ? '✓ OK' : `DIFF ${b.absDiff}`}
                        </span>
                      </td>
                      <td>
                        <button
                          type="button"
                          className="btn-secondary btn-compact"
                          onClick={() => {
                            selectProcedure(
                              b.procedureId,
                              b.inputs,
                              b.solveTarget ?? 'sample_size'
                            );
                            valDialogRef.current?.close();
                          }}
                        >
                          {ui.loadBtn}
                        </button>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      </dialog>

      {/* Native Modal 3: Permuted-Block Randomization & Effect-Size Toolbox */}
      <DesignToolsModal dialogRef={toolsDialogRef} lang={lang} />

      {/* Native Modal 4: Interactive Tutorial, 1-Click Live Examples & Domain Reference */}
      <TutorialHelpModal
        dialogRef={tutorialDialogRef}
        lang={lang}
        onLoadExample={selectProcedure}
      />
    </div>
  );
}

export default App;
