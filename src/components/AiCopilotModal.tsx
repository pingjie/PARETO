import { useEffect, useRef, useState, type RefObject } from 'react';
import {
  AI_EXAMPLE_PROMPTS,
  DEFAULT_GEMINI_MODEL,
  DEFAULT_LLM_CONFIG,
  DEFAULT_OPENAI_MODEL,
  parseStudyDescriptionOffline,
  queryExternalBiostatLlm,
  type AiCopilotRecommendation,
  type LlmProviderConfig,
} from '../ai/biostatCopilot';
import {
  probeOnDeviceCapabilities,
  WEBLLM_MODEL_PRESETS,
  type OnDeviceCapabilities,
} from '../ai/onDeviceLlm';
import { PROCEDURE_MAP } from '../catalog/procedureCatalog';
import type { Language, SolveTarget } from '../engine/types';
import { getUiText, localizeText } from '../i18n/locales';

interface AiCopilotModalProps {
  dialogRef: RefObject<HTMLDialogElement | null>;
  lang: Language;
  onApplyRecommendation: (
    procId: string,
    params: Record<string, number | string>,
    solveTarget: SolveTarget
  ) => void;
}

export function AiCopilotModal({
  dialogRef,
  lang,
  onApplyRecommendation,
}: AiCopilotModalProps) {
  const ui = getUiText(lang);
  const browserSwitchDialogRef = useRef<HTMLDialogElement | null>(null);

  const [selectedExampleIdx, setSelectedExampleIdx] = useState(0);
  const [customPrompt, setCustomPrompt] = useState<string | null>(null);
  const activeExample = AI_EXAMPLE_PROMPTS[selectedExampleIdx] ?? AI_EXAMPLE_PROMPTS[0];
  const aiPrompt =
    customPrompt ??
    (lang === 'zh' || lang === 'zh-TW'
      ? localizeText(activeExample.promptEn, activeExample.promptZh, lang)
      : activeExample.promptEn);

  const [aiLoading, setAiLoading] = useState(false);
  const [aiProgressText, setAiProgressText] = useState<string>('');
  const [aiProgressRatio, setAiProgressRatio] = useState<number | undefined>(undefined);
  const [aiErrorMsg, setAiErrorMsg] = useState<string | null>(null);
  const [aiRec, setAiRec] = useState<AiCopilotRecommendation | null>(null);
  const [copiedUrl, setCopiedUrl] = useState(false);
  const [caps, setCaps] = useState<OnDeviceCapabilities | null>(null);
  const [switchModalMode, setSwitchModalMode] = useState<
    'chrome_prompt_api' | 'webgpu_webllm'
  >('chrome_prompt_api');

  const [llmConfig, setLlmConfig] = useState<LlmProviderConfig>(() => {
    try {
      const raw = localStorage.getItem('pareto-llm-config');
      if (raw) {
        const loaded = { ...DEFAULT_LLM_CONFIG, ...JSON.parse(raw) } as LlmProviderConfig;
        if (
          (loaded.provider === 'gemini' || loaded.provider === 'none') &&
          (!loaded.model ||
            loaded.model === DEFAULT_OPENAI_MODEL ||
            (!loaded.apiKey && loaded.model === 'gemini-4-neon'))
        ) {
          loaded.model = DEFAULT_GEMINI_MODEL;
        } else if (
          loaded.provider === 'openai_compatible' &&
          (!loaded.model ||
            loaded.model === DEFAULT_GEMINI_MODEL ||
            loaded.model === 'gemini-4-neon')
        ) {
          loaded.model = DEFAULT_OPENAI_MODEL;
        }
        return loaded;
      }
    } catch {}
    return DEFAULT_LLM_CONFIG;
  });

  useEffect(() => {
    probeOnDeviceCapabilities().then(setCaps);
  }, []);

  const handleSaveLlmConfig = (next: LlmProviderConfig) => {
    setLlmConfig(next);
    setAiErrorMsg(null);
    try {
      localStorage.setItem('pareto-llm-config', JSON.stringify(next));
    } catch {}
  };

  const handleProviderChange = async (nextProvider: LlmProviderConfig['provider']) => {
    let nextModel = llmConfig.model;
    if (
      nextProvider === 'gemini' &&
      (!nextModel ||
        nextModel === DEFAULT_OPENAI_MODEL ||
        (!llmConfig.apiKey && nextModel === 'gemini-4-neon'))
    ) {
      nextModel = DEFAULT_GEMINI_MODEL;
    } else if (
      nextProvider === 'openai_compatible' &&
      (!nextModel || nextModel === DEFAULT_GEMINI_MODEL || nextModel === 'gemini-4-neon')
    ) {
      nextModel = DEFAULT_OPENAI_MODEL;
    }
    handleSaveLlmConfig({ ...llmConfig, provider: nextProvider, model: nextModel });
    if (nextProvider === 'chrome_prompt_api' || nextProvider === 'webgpu_webllm') {
      const latestCaps = await probeOnDeviceCapabilities();
      setCaps(latestCaps);
      const supported =
        nextProvider === 'chrome_prompt_api'
          ? latestCaps.promptApiSupported && !latestCaps.isMobile
          : latestCaps.webGpuSupported && !latestCaps.isMobile;
      if (!supported) {
        setSwitchModalMode(nextProvider);
        browserSwitchDialogRef.current?.showModal();
      }
    }
  };

  const handleCopyPageUrl = async () => {
    try {
      await navigator.clipboard.writeText(window.location.href);
      setCopiedUrl(true);
      setTimeout(() => setCopiedUrl(false), 2200);
    } catch {}
  };

  const handleRunRuleFallbackNow = () => {
    browserSwitchDialogRef.current?.close();
    setAiErrorMsg(null);
    setAiRec(parseStudyDescriptionOffline(aiPrompt));
  };

  const handleRunAiCopilot = async () => {
    setAiErrorMsg(null);

    if (
      llmConfig.provider === 'chrome_prompt_api' ||
      llmConfig.provider === 'webgpu_webllm'
    ) {
      const latestCaps = await probeOnDeviceCapabilities();
      setCaps(latestCaps);
      const isCompatible =
        llmConfig.provider === 'chrome_prompt_api'
          ? latestCaps.promptApiSupported && !latestCaps.isMobile
          : latestCaps.webGpuSupported && !latestCaps.isMobile;
      if (!isCompatible) {
        setSwitchModalMode(llmConfig.provider);
        browserSwitchDialogRef.current?.showModal();
        return;
      }
    }

    setAiLoading(true);
    setAiProgressText('');
    setAiProgressRatio(undefined);
    try {
      const rec = await queryExternalBiostatLlm(aiPrompt, llmConfig, (msg, ratio) => {
        setAiProgressText(msg);
        if (typeof ratio === 'number') setAiProgressRatio(ratio);
      });
      setAiRec(rec);
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      if (
        llmConfig.provider === 'chrome_prompt_api' ||
        llmConfig.provider === 'webgpu_webllm'
      ) {
        setSwitchModalMode(llmConfig.provider);
        setAiErrorMsg(`${ui.aiSwitchDialogTitle} (${msg})`);
        browserSwitchDialogRef.current?.showModal();
      } else {
        setAiRec(parseStudyDescriptionOffline(aiPrompt));
      }
    } finally {
      setAiLoading(false);
      setAiProgressText('');
      setAiProgressRatio(undefined);
    }
  };

  const sourceBadgeLabel = (src: AiCopilotRecommendation['source']): string => {
    if (src === 'chrome_prompt_api') return ui.aiSourceChromeNano;
    if (src === 'webgpu_webllm') return ui.aiSourceWebLlm;
    if (src === 'llm_api') return ui.aiSourceExternalApi;
    return ui.aiSourceRule;
  };

  const isOnDeviceMode =
    llmConfig.provider === 'chrome_prompt_api' || llmConfig.provider === 'webgpu_webllm';
  const currentOnDeviceCompatible =
    llmConfig.provider === 'chrome_prompt_api'
      ? Boolean(caps?.promptApiSupported && !caps?.isMobile)
      : llmConfig.provider === 'webgpu_webllm'
        ? Boolean(caps?.webGpuSupported && !caps?.isMobile)
        : true;

  const recommendedProc = aiRec ? PROCEDURE_MAP[aiRec.procedureId] : undefined;

  return (
    <>
      <dialog ref={dialogRef} aria-labelledby="ai-dialog-title">
        <div className="dialog-inner">
          <div className="dialog-header">
            <h1 id="ai-dialog-title">{ui.aiDialogTitle}</h1>
            <form method="dialog">
              <button value="close" className="btn-secondary btn-compact">
                {ui.closeBtn}
              </button>
            </form>
          </div>

          <div className="dialog-body">
            {/* Primary AI Inference Engine Selector */}
            <div className="field-group" style={{ marginBlockEnd: '0.65rem' }}>
              <label className="field-label" htmlFor="llm-provider-select">
                {ui.aiModeLabel}
              </label>
              <select
                id="llm-provider-select"
                className="field-control"
                value={llmConfig.provider}
                onChange={(e) =>
                  handleProviderChange(e.target.value as LlmProviderConfig['provider'])
                }
              >
                <option value="none">{ui.aiOptRuleDefault}</option>
                <option value="chrome_prompt_api">{ui.aiOptChromeNano}</option>
                <option value="webgpu_webllm">{ui.aiOptWebGpuLlm}</option>
                <option value="gemini">{ui.aiOptCloudGemini}</option>
                <option value="openai_compatible">{ui.aiOptOpenAiOllama}</option>
              </select>
            </div>

            {/* WebLLM Model Weight Selector */}
            {llmConfig.provider === 'webgpu_webllm' && (
              <div className="field-group" style={{ marginBlockEnd: '0.65rem' }}>
                <label className="field-label" htmlFor="webllm-model-select">
                  {ui.aiWebLlmModelLabel}
                </label>
                <select
                  id="webllm-model-select"
                  className="field-control"
                  value={llmConfig.webllmModelKey || 'qwen2.5_1.5b'}
                  onChange={(e) =>
                    handleSaveLlmConfig({ ...llmConfig, webllmModelKey: e.target.value })
                  }
                >
                  {WEBLLM_MODEL_PRESETS.map((m) => (
                    <option key={m.key} value={m.key}>
                      {localizeText(m.labelEn, m.labelZh, lang)}
                    </option>
                  ))}
                </select>
              </div>
            )}

            {/* Cloud / Local Ollama Inputs */}
            {(llmConfig.provider === 'gemini' ||
              llmConfig.provider === 'openai_compatible') && (
              <div
                style={{
                  display: 'grid',
                  gap: '0.5rem',
                  marginBlockEnd: '0.75rem',
                  padding: '0.7rem',
                  borderRadius: '8px',
                  background: 'var(--bg-subtle)',
                }}
              >
                {llmConfig.provider === 'openai_compatible' && (
                  <input
                    type="url"
                    className="field-control"
                    placeholder="Base URL (e.g. http://localhost:11434/v1 or https://api.openai.com/v1)"
                    value={llmConfig.baseUrl}
                    onChange={(e) =>
                      handleSaveLlmConfig({ ...llmConfig, baseUrl: e.target.value })
                    }
                  />
                )}
                <input
                  type="text"
                  className="field-control"
                  placeholder={
                    llmConfig.provider === 'gemini'
                      ? 'Model name (e.g. gemini-3.8-flash)'
                      : 'Model name (e.g. gpt-4o-mini, deepseek-chat, qwen2.5)'
                  }
                  value={llmConfig.model}
                  onChange={(e) =>
                    handleSaveLlmConfig({ ...llmConfig, model: e.target.value })
                  }
                />
                <div style={{ display: 'flex', gap: '0.45rem', alignItems: 'center' }}>
                  <input
                    type="password"
                    className="field-control"
                    style={{ flex: 1 }}
                    placeholder={ui.aiApiKeyPlaceholder}
                    value={llmConfig.apiKey}
                    onChange={(e) =>
                      handleSaveLlmConfig({ ...llmConfig, apiKey: e.target.value })
                    }
                  />
                  {llmConfig.apiKey && (
                    <button
                      type="button"
                      className="btn-secondary btn-compact"
                      onClick={() => handleSaveLlmConfig({ ...llmConfig, apiKey: '' })}
                    >
                      {localizeText('Clear Key', '清除密钥', lang)}
                    </button>
                  )}
                </div>
                <div
                  className="muted-caption"
                  role="note"
                  style={{ lineHeight: 1.45 }}
                >
                  {localizeText(
                    'External API notice: When using Gemini or an external OpenAI-compatible endpoint, the study description entered below is transmitted directly from your browser to that third-party service under its terms. Do not enter patient-identifiable data (PHI) or confidential unredacted protocol text. Your API key is stored locally in browser localStorage on this device; clear it on shared machines.',
                    '外部 API 数据与密钥提示：启用云端 Gemini 或外部 OpenAI 兼容接口时，下方输入的研究描述将由浏览器直接发送至所选第三方服务端并适用其服务条款；请勿输入受试者个人隐私信息（PHI）或未脱敏机密方案原文。API Key 以明文保存在当前设备浏览器 localStorage 中，公共或共享设备上用毕请点击“清除密钥”。',
                    lang
                  )}
                </div>
              </div>
            )}

            {/* Inline Browser Compatibility & Switch Guidance Banner for On-Device Modes */}
            {isOnDeviceMode && (
              <div
                role="status"
                className={`browser-notice-card ${
                  currentOnDeviceCompatible ? 'browser-notice-ok' : 'browser-notice-warn'
                }`}
              >
                {llmConfig.provider === 'chrome_prompt_api' ? (
                  currentOnDeviceCompatible ? (
                    <div>
                      <strong>
                        ✓ {caps?.browserName} — Chrome Built-in Prompt API ({caps?.promptApiStatus})
                      </strong>
                      <div>{ui.aiOptChromeNano}</div>
                    </div>
                  ) : (
                    <div>
                      <strong>
                        ⚠ {ui.aiSwitchDialogTitle} ({caps?.browserName ?? 'Browser'})
                      </strong>
                      <div style={{ marginBlockStart: '0.25rem' }}>
                        {ui.aiSwitchPromptDescNano}
                      </div>
                      <div
                        style={{
                          display: 'flex',
                          gap: '0.5rem',
                          flexWrap: 'wrap',
                          marginBlockStart: '0.45rem',
                        }}
                      >
                        <button
                          type="button"
                          className="btn-secondary btn-compact"
                          onClick={() => {
                            setSwitchModalMode('chrome_prompt_api');
                            browserSwitchDialogRef.current?.showModal();
                          }}
                        >
                          {ui.aiSwitchGuideBtn}
                        </button>
                        <button
                          type="button"
                          className="btn-secondary btn-compact"
                          onClick={() => handleSaveLlmConfig({ ...llmConfig, provider: 'none' })}
                        >
                          {ui.aiResetDefaultModeBtn}
                        </button>
                      </div>
                    </div>
                  )
                ) : currentOnDeviceCompatible ? (
                  <div>
                    <strong>
                      ✓ WebGPU ({caps?.browserName} ·{' '}
                      {caps?.webGpuF16Supported ? 'shader-f16' : 'f32'})
                    </strong>
                    <div>{ui.aiOptWebGpuLlm}</div>
                  </div>
                ) : (
                  <div>
                    <strong>
                      ⚠ {ui.aiSwitchDialogTitle} ({caps?.browserName ?? 'Browser'})
                    </strong>
                    <div style={{ marginBlockStart: '0.25rem' }}>
                      {ui.aiSwitchPromptDescWebGpu}
                    </div>
                    <div
                      style={{
                        display: 'flex',
                        gap: '0.5rem',
                        flexWrap: 'wrap',
                        marginBlockStart: '0.45rem',
                      }}
                    >
                      <button
                        type="button"
                        className="btn-secondary btn-compact"
                        onClick={() => {
                          setSwitchModalMode('webgpu_webllm');
                          browserSwitchDialogRef.current?.showModal();
                        }}
                      >
                        {ui.aiSwitchGuideBtn}
                      </button>
                      <button
                        type="button"
                        className="btn-secondary btn-compact"
                        onClick={() => handleSaveLlmConfig({ ...llmConfig, provider: 'none' })}
                      >
                        {ui.aiResetDefaultModeBtn}
                      </button>
                    </div>
                  </div>
                )}
              </div>
            )}

            <div className="example-chips">
              {AI_EXAMPLE_PROMPTS.map((ex, idx) => (
                <button
                  key={idx}
                  type="button"
                  className="chip-btn"
                  onClick={() => {
                    setSelectedExampleIdx(idx);
                    setCustomPrompt(null);
                  }}
                >
                  {localizeText(ex.labelEn, ex.labelZh, lang)}
                </button>
              ))}
            </div>

            <label htmlFor="ai-study-textarea" className="field-label">
              {ui.aiTextareaLabel}
            </label>
            <textarea
              id="ai-study-textarea"
              className="ai-prompt-box"
              value={aiPrompt}
              onChange={(e) => setCustomPrompt(e.target.value)}
            />

            {aiLoading && aiProgressText && (
              <div className="ai-progress-wrap" role="status" aria-live="polite">
                <div>{aiProgressText}</div>
                {typeof aiProgressRatio === 'number' && (
                  <progress max={1} value={Math.min(1, Math.max(0, aiProgressRatio))} />
                )}
              </div>
            )}

            {aiErrorMsg && (
              <div className="browser-notice-card browser-notice-warn" role="alert">
                <div>{aiErrorMsg}</div>
                <button
                  type="button"
                  className="btn-secondary btn-compact"
                  style={{ marginBlockStart: '0.4rem' }}
                  onClick={handleRunRuleFallbackNow}
                >
                  {ui.aiUseRuleNowBtn}
                </button>
              </div>
            )}

            <div style={{ display: 'flex', gap: '0.6rem', marginBlock: '0.8rem', flexWrap: 'wrap' }}>
              <button
                type="button"
                id="analyze-study-ai-btn"
                className="btn-primary"
                disabled={aiLoading}
                onClick={handleRunAiCopilot}
              >
                {aiLoading ? ui.aiAnalyzingBtn : ui.aiAnalyzeBtn}
              </button>
            </div>

            {aiRec && (
              <div className="report-box" style={{ marginBlockStart: '0.8rem' }}>
                <div
                  style={{
                    display: 'flex',
                    justifyContent: 'space-between',
                    alignItems: 'center',
                    gap: '0.5rem',
                    flexWrap: 'wrap',
                    marginBlockEnd: '0.35rem',
                  }}
                >
                  <div style={{ fontWeight: 700 }}>
                    {ui.aiRecommendedHeading}
                    {recommendedProc
                      ? localizeText(recommendedProc.nameEn, recommendedProc.nameZh, lang)
                      : aiRec.procedureId}
                  </div>
                  <span className="status-chip">{sourceBadgeLabel(aiRec.source)}</span>
                </div>
                <p style={{ margin: '0 0 0.5rem', fontSize: '0.84rem' }}>
                  {localizeText(aiRec.rationaleEn, aiRec.rationaleZh, lang)}
                </p>
                <div className="mono" style={{ fontSize: '0.78rem', marginBlockEnd: '0.55rem' }}>
                  {JSON.stringify(aiRec.params)}
                </div>
                {aiRec.auditNotesEn.map((noteEn, idx) => (
                  <div
                    key={idx}
                    style={{
                      fontSize: '0.8rem',
                      color: 'var(--color-primary)',
                      marginBlockEnd: '0.3rem',
                    }}
                  >
                    • {localizeText(noteEn, aiRec.auditNotesZh[idx] ?? noteEn, lang)}
                  </div>
                ))}
                <div
                  className="muted-caption"
                  role="note"
                  style={{ marginBlockStart: '0.35rem', lineHeight: 1.45 }}
                >
                  {localizeText(
                    'AI-assisted parameter suggestion only — applying this recommendation populates workstation inputs without altering deterministic solver formulas. Verify all assumptions independently.',
                    'AI 辅助参数建议 — 仅用于填充工作台输入参数，不会改动确定性统计算子数学公式；应用后请逐项独立核验所有假设。',
                    lang
                  )}
                </div>
                <button
                  type="button"
                  id="apply-ai-params-btn"
                  className="btn-primary btn-compact"
                  style={{ marginBlockStart: '0.5rem' }}
                  onClick={() => {
                    onApplyRecommendation(aiRec.procedureId, aiRec.params, aiRec.solveTarget);
                    dialogRef.current?.close();
                  }}
                >
                  {ui.aiApplyBtn}
                </button>
              </div>
            )}
          </div>
        </div>
      </dialog>

      {/* Stacked Top-Layer Modal: Browser Switch Required Prompt */}
      <dialog ref={browserSwitchDialogRef} aria-labelledby="browser-switch-title">
        <div className="dialog-inner" style={{ maxInlineSize: '560px' }}>
          <div className="dialog-header">
            <h1 id="browser-switch-title">{ui.aiSwitchDialogTitle}</h1>
            <form method="dialog">
              <button value="close" className="btn-secondary btn-compact">
                {ui.closeBtn}
              </button>
            </form>
          </div>

          <div className="dialog-body" style={{ fontSize: '0.86rem', lineHeight: 1.58 }}>
            <div className="browser-notice-card browser-notice-warn" style={{ marginBlockStart: 0 }}>
              <strong>
                {ui.aiDetectedEnv(caps?.browserName ?? 'Current Browser', Boolean(caps?.isMobile))}
              </strong>
              <div>
                {switchModalMode === 'chrome_prompt_api'
                  ? ui.aiSwitchPromptDescNano
                  : ui.aiSwitchPromptDescWebGpu}
              </div>
            </div>

            {switchModalMode === 'chrome_prompt_api' ? (
              <div style={{ marginBlockEnd: '0.9rem' }}>
                <div style={{ fontWeight: 700, marginBlockEnd: '0.35rem' }}>
                  Desktop Google Chrome 138+ (Windows / macOS / Linux):
                </div>
                <ol style={{ margin: 0, paddingInlineStart: '1.25rem' }}>
                  <li>
                    <code className="mono">chrome://flags/#optimization-guide-on-device-model</code>{' '}
                    → <strong>Enabled BypassPerfRequirement</strong>
                  </li>
                  <li>
                    <code className="mono">chrome://flags/#prompt-api-for-gemini-nano</code> →{' '}
                    <strong>Enabled</strong> (check <code className="mono">chrome://components</code>)
                  </li>
                </ol>
              </div>
            ) : (
              <div style={{ marginBlockEnd: '0.9rem' }}>
                <div style={{ fontWeight: 700, marginBlockEnd: '0.35rem' }}>
                  WebGPU Desktop Browsers:
                </div>
                <ul style={{ margin: 0, paddingInlineStart: '1.25rem' }}>
                  <li>
                    <strong>Google Chrome 113+</strong> / <strong>Microsoft Edge 113+</strong>{' '}
                    (Windows / macOS / Linux)
                  </li>
                  <li>
                    <strong>Apple Safari 26+</strong> (macOS)
                  </li>
                </ul>
              </div>
            )}

            <div style={{ display: 'flex', gap: '0.55rem', flexWrap: 'wrap' }}>
              <button
                type="button"
                className="btn-primary btn-compact"
                onClick={handleCopyPageUrl}
              >
                {copiedUrl ? ui.aiCopiedUrlBtn : ui.aiCopyUrlBtn}
              </button>

              <button
                type="button"
                className="btn-secondary btn-compact"
                onClick={handleRunRuleFallbackNow}
              >
                {ui.aiUseRuleNowBtn}
              </button>

              <button
                type="button"
                className="btn-secondary btn-compact"
                onClick={() => {
                  handleSaveLlmConfig({ ...llmConfig, provider: 'none' });
                  browserSwitchDialogRef.current?.close();
                }}
              >
                {ui.aiResetDefaultModeBtn}
              </button>
            </div>
          </div>
        </div>
      </dialog>
    </>
  );
}
