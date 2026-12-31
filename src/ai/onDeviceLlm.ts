import { ALL_PROCEDURES, PROCEDURE_MAP } from '../catalog/procedureCatalog';
import type { SolveTarget } from '../engine/types';
import type { AiCopilotRecommendation } from './biostatCopilot';

export interface WebLlmModelPreset {
  key: string;
  labelZh: string;
  labelEn: string;
  f16ModelId: string;
  f32ModelId: string;
  sizeNote: string;
}

export const WEBLLM_MODEL_PRESETS: WebLlmModelPreset[] = [
  {
    key: 'qwen2.5_1.5b',
    labelZh: 'Qwen2.5-1.5B-Instruct（中英双语推荐 · Apache-2.0 · ~980 MB）',
    labelEn: 'Qwen2.5-1.5B-Instruct (Recommended Bilingual · Apache-2.0 · ~980 MB)',
    f16ModelId: 'Qwen2.5-1.5B-Instruct-q4f16_1-MLC',
    f32ModelId: 'Qwen2.5-1.5B-Instruct-q4f32_1-MLC',
    sizeNote: '~980 MB',
  },
  {
    key: 'qwen2.5_0.5b',
    labelZh: 'Qwen2.5-0.5B-Instruct（超轻量极速 · Apache-2.0 · ~380 MB）',
    labelEn: 'Qwen2.5-0.5B-Instruct (Ultra-Light Fast · Apache-2.0 · ~380 MB)',
    f16ModelId: 'Qwen2.5-0.5B-Instruct-q4f16_1-MLC',
    f32ModelId: 'Qwen2.5-0.5B-Instruct-q4f32_1-MLC',
    sizeNote: '~380 MB',
  },
  {
    key: 'qwen3_1.7b',
    labelZh: 'Qwen3-1.7B（端侧结构化推理 · Apache-2.0 · ~1.1 GB）',
    labelEn: 'Qwen3-1.7B (Structured Reasoning · Apache-2.0 · ~1.1 GB)',
    f16ModelId: 'Qwen3-1.7B-q4f16_1-MLC',
    f32ModelId: 'Qwen3-1.7B-q4f32_1-MLC',
    sizeNote: '~1.1 GB',
  },
  {
    key: 'phi3.5_mini',
    labelZh: 'Phi-3.5-mini-instruct（高阶推理 · MIT · 需 ≥4 GB 显存 · ~2.1 GB）',
    labelEn: 'Phi-3.5-mini-instruct (High Capacity · MIT · ≥4 GB VRAM · ~2.1 GB)',
    f16ModelId: 'Phi-3.5-mini-instruct-q4f16_1-MLC',
    f32ModelId: 'Phi-3.5-mini-instruct-q4f32_1-MLC',
    sizeNote: '~2.1 GB',
  },
];

export type PromptApiStatus =
  | 'available'
  | 'downloadable'
  | 'downloading'
  | 'unavailable'
  | 'unsupported_browser';

export interface OnDeviceCapabilities {
  browserName: string;
  isMobile: boolean;
  isChromiumDesktop: boolean;
  promptApiStatus: PromptApiStatus;
  promptApiSupported: boolean;
  webGpuSupported: boolean;
  webGpuF16Supported: boolean;
}

// Type shims for Chrome Built-in Prompt API (W3C LanguageModel & legacy window.ai) and WebGPU
interface PromptDownloadProgressEvent extends Event {
  loaded?: number;
  total?: number;
}

interface PromptApiMonitor {
  addEventListener: (
    type: 'downloadprogress',
    listener: (ev: PromptDownloadProgressEvent) => void
  ) => void;
}

interface ChromeLanguageModelSession {
  prompt: (
    input: string,
    options?: { responseConstraint?: Record<string, unknown> }
  ) => Promise<string>;
  destroy?: () => void;
}

interface ChromeLanguageModelStatic {
  availability: () => Promise<string>;
  create: (options?: {
    initialPrompts?: Array<{ role: 'system' | 'user' | 'assistant'; content: string }>;
    monitor?: (m: PromptApiMonitor) => void;
  }) => Promise<ChromeLanguageModelSession>;
}

interface WebGpuAdapterLike {
  features: { has: (name: string) => boolean };
}

interface NavigatorWithWebGpu {
  gpu?: {
    requestAdapter: () => Promise<WebGpuAdapterLike | null>;
  };
}

function getLanguageModelGlobal(): ChromeLanguageModelStatic | null {
  const g = globalThis as unknown as {
    LanguageModel?: ChromeLanguageModelStatic;
    ai?: { languageModel?: ChromeLanguageModelStatic & { capabilities?: () => Promise<{ available?: string }> } };
  };
  if (g.LanguageModel && typeof g.LanguageModel.create === 'function') {
    return g.LanguageModel;
  }
  if (g.ai?.languageModel && typeof g.ai.languageModel.create === 'function') {
    const legacy = g.ai.languageModel;
    return {
      availability: async () => {
        if (typeof legacy.availability === 'function') return legacy.availability();
        if (typeof legacy.capabilities === 'function') {
          const cap = await legacy.capabilities();
          return cap?.available ?? 'unavailable';
        }
        return 'unavailable';
      },
      create: (opts) => legacy.create(opts),
    };
  }
  return null;
}

export function detectBrowserIdentity(): {
  browserName: string;
  isMobile: boolean;
  isChromiumDesktop: boolean;
} {
  if (typeof navigator === 'undefined') {
    return { browserName: 'Server/Test', isMobile: false, isChromiumDesktop: false };
  }
  const ua = navigator.userAgent || '';
  const isMobile = /Android|iPhone|iPad|iPod|Mobile/i.test(ua);
  let browserName = 'Unknown Browser';
  if (/Edg\//i.test(ua)) browserName = 'Microsoft Edge';
  else if (/OPR\//i.test(ua)) browserName = 'Opera';
  else if (/Firefox\//i.test(ua)) browserName = 'Mozilla Firefox';
  else if (/Chrome\//i.test(ua) && !/Edg\//i.test(ua)) browserName = 'Google Chrome';
  else if (/Safari\//i.test(ua) && !/Chrome\//i.test(ua)) browserName = 'Apple Safari';

  const isChromiumDesktop =
    !isMobile && (browserName === 'Google Chrome' || browserName === 'Microsoft Edge');
  return { browserName, isMobile, isChromiumDesktop };
}

/** Probe browser support for Chrome Prompt API (Gemini Nano) and WebGPU (WebLLM) */
export async function probeOnDeviceCapabilities(): Promise<OnDeviceCapabilities> {
  const { browserName, isMobile, isChromiumDesktop } = detectBrowserIdentity();

  // 1. Probe Chrome Built-in Prompt API (LanguageModel)
  let promptApiStatus: PromptApiStatus = 'unsupported_browser';
  const lm = getLanguageModelGlobal();
  if (lm) {
    try {
      const raw = String(await lm.availability()).toLowerCase();
      if (raw === 'available' || raw === 'readily') promptApiStatus = 'available';
      else if (raw === 'downloadable' || raw === 'after-download') promptApiStatus = 'downloadable';
      else if (raw === 'downloading') promptApiStatus = 'downloading';
      else promptApiStatus = 'unavailable';
    } catch {
      promptApiStatus = 'unavailable';
    }
  }

  // 2. Probe WebGPU adapter + shader-f16 precision support per custom-ml-model-inference best practices
  let webGpuSupported = false;
  let webGpuF16Supported = false;
  if (typeof navigator !== 'undefined' && 'gpu' in navigator) {
    try {
      const navGpu = navigator as unknown as NavigatorWithWebGpu;
      const adapter = await navGpu.gpu?.requestAdapter();
      if (adapter) {
        webGpuSupported = true;
        webGpuF16Supported = Boolean(adapter.features?.has('shader-f16'));
      }
    } catch {
      webGpuSupported = false;
    }
  }

  const promptApiSupported =
    promptApiStatus === 'available' ||
    promptApiStatus === 'downloadable' ||
    promptApiStatus === 'downloading';

  return {
    browserName,
    isMobile,
    isChromiumDesktop,
    promptApiStatus,
    promptApiSupported,
    webGpuSupported,
    webGpuF16Supported,
  };
}

/** Compact ~480-token catalog prompt engineered to fit comfortably inside 4K on-device SLM context windows */
function buildCompactSlmSystemPrompt(): string {
  const compactList = ALL_PROCEDURES.map((p) => {
    const keys = p.parameters
      .filter((f) => f.key !== 'n1' && f.key !== 'dropoutRate')
      .slice(0, 5)
      .map((f) => f.key)
      .join(',');
    return `${p.id}: ${p.nameEn.split('(')[0].trim()} [${keys}]`;
  }).join('\n');

  return `You are a Clinical & Omics Biostatistician inside PARETO (Power And Resource Evaluation for Trials and Omics). Map the user's study description to the best procedureId from:
${compactList}
Return ONLY a JSON object with keys:
{"procedureId":"<valid id>","solveTarget":"sample_size","params":{},"rationaleZh":"<Chinese explanation>","rationaleEn":"<English explanation>","auditNotesZh":["<regulatory note>"],"auditNotesEn":["<regulatory note>"]}`;
}

const BIOSTAT_JSON_SCHEMA: Record<string, unknown> = {
  type: 'object',
  properties: {
    procedureId: { type: 'string' },
    solveTarget: { type: 'string', enum: ['sample_size', 'power', 'effect_size'] },
    params: { type: 'object' },
    rationaleZh: { type: 'string' },
    rationaleEn: { type: 'string' },
    auditNotesZh: { type: 'array', items: { type: 'string' } },
    auditNotesEn: { type: 'array', items: { type: 'string' } },
  },
  required: ['procedureId', 'solveTarget', 'rationaleZh', 'rationaleEn'],
};

function parseAndValidateSlmJson(
  rawText: string,
  fallbackBase: AiCopilotRecommendation,
  sourceTag: AiCopilotRecommendation['source']
): AiCopilotRecommendation {
  const cleaned = rawText
    .trim()
    .replace(/^```(?:json)?\s*/i, '')
    .replace(/\s*```$/, '')
    .trim();
  const start = cleaned.indexOf('{');
  const end = cleaned.lastIndexOf('}');
  if (start === -1 || end <= start) {
    throw new Error('On-device model did not return valid JSON.');
  }
  const parsed = JSON.parse(cleaned.slice(start, end + 1));
  const procId =
    typeof parsed.procedureId === 'string' && PROCEDURE_MAP[parsed.procedureId]
      ? parsed.procedureId
      : fallbackBase.procedureId;
  const proc = PROCEDURE_MAP[procId];
  const validParamKeys = new Set(proc.parameters.map((f) => f.key));

  // Merge heuristic slot-extracted numbers (when same procedure) with SLM-extracted params
  const mergedParams: Record<string, number | string> =
    procId === fallbackBase.procedureId ? { ...fallbackBase.params } : {};
  if (parsed.params && typeof parsed.params === 'object') {
    for (const [k, v] of Object.entries(parsed.params as Record<string, unknown>)) {
      if (!validParamKeys.has(k)) continue;
      if (typeof v === 'number' && Number.isFinite(v)) mergedParams[k] = v;
      else if (typeof v === 'string' && v.trim() !== '') mergedParams[k] = v;
    }
  }

  const target: SolveTarget =
    parsed.solveTarget === 'power' || parsed.solveTarget === 'effect_size'
      ? parsed.solveTarget
      : 'sample_size';

  return {
    procedureId: procId,
    solveTarget: proc.supportedTargets.includes(target) ? target : proc.supportedTargets[0],
    params: mergedParams,
    rationaleZh:
      typeof parsed.rationaleZh === 'string' && parsed.rationaleZh.trim()
        ? parsed.rationaleZh
        : fallbackBase.rationaleZh,
    rationaleEn:
      typeof parsed.rationaleEn === 'string' && parsed.rationaleEn.trim()
        ? parsed.rationaleEn
        : fallbackBase.rationaleEn,
    auditNotesZh:
      Array.isArray(parsed.auditNotesZh) && parsed.auditNotesZh.length > 0
        ? parsed.auditNotesZh.map(String)
        : fallbackBase.auditNotesZh,
    auditNotesEn:
      Array.isArray(parsed.auditNotesEn) && parsed.auditNotesEn.length > 0
        ? parsed.auditNotesEn.map(String)
        : fallbackBase.auditNotesEn,
    source: sourceTag,
  };
}

/**
 * Run on-device inference via Chrome Built-in Prompt API (Gemini Nano / Edge SLM)
 */
export async function queryChromeBuiltInPromptApi(
  userPrompt: string,
  fallbackBase: AiCopilotRecommendation,
  onProgress?: (msg: string) => void
): Promise<AiCopilotRecommendation> {
  const lm = getLanguageModelGlobal();
  if (!lm) {
    throw new Error('BROWSER_SWITCH_REQUIRED_PROMPT_API');
  }
  const status = String(await lm.availability()).toLowerCase();
  if (status === 'unavailable' || status === 'no') {
    throw new Error('PROMPT_API_MODEL_UNAVAILABLE');
  }

  onProgress?.('Initializing Chrome Built-in Gemini Nano session...');
  const session = await lm.create({
    initialPrompts: [{ role: 'system', content: buildCompactSlmSystemPrompt() }],
    monitor: (m) => {
      m.addEventListener('downloadprogress', (e) => {
        if (typeof e.loaded === 'number') {
          const pct = e.total ? Math.round((e.loaded / e.total) * 100) : Math.round(e.loaded * 100);
          onProgress?.(`Downloading Chrome Built-in Gemini Nano model: ${pct}%`);
        }
      });
    },
  });

  try {
    onProgress?.('Running local on-device Gemini Nano inference...');
    let raw: string;
    try {
      raw = await session.prompt(`Analyze clinical study and output JSON:\n${userPrompt}`, {
        responseConstraint: BIOSTAT_JSON_SCHEMA,
      });
    } catch {
      raw = await session.prompt(`Analyze clinical study and output ONLY JSON:\n${userPrompt}`);
    }
    return parseAndValidateSlmJson(raw, fallbackBase, 'chrome_prompt_api');
  } finally {
    session.destroy?.();
  }
}

// Cached WebLLM Worker Engine singleton so repeated prompts reuse GPU weights without reloading
let cachedWebLlmModelId: string | null = null;
let cachedWebLlmEnginePromise: Promise<{
  chat: {
    completions: {
      create: (req: {
        messages: Array<{ role: 'system' | 'user'; content: string }>;
        temperature?: number;
        response_format?: { type: 'json_object' };
      }) => Promise<{ choices?: Array<{ message?: { content?: string | null } }> }>;
    };
  };
}> | null = null;

/**
 * Run in-browser WebGPU LLM inference via @mlc-ai/web-llm inside a dedicated Module Web Worker
 */
export async function queryWebGpuWebLlm(
  userPrompt: string,
  presetKey: string,
  fallbackBase: AiCopilotRecommendation,
  onProgress?: (msg: string, ratio?: number) => void
): Promise<AiCopilotRecommendation> {
  const caps = await probeOnDeviceCapabilities();
  if (!caps.webGpuSupported) {
    throw new Error('BROWSER_SWITCH_REQUIRED_WEBGPU');
  }

  const preset =
    WEBLLM_MODEL_PRESETS.find((p) => p.key === presetKey) ?? WEBLLM_MODEL_PRESETS[0];
  const resolvedModelId = caps.webGpuF16Supported ? preset.f16ModelId : preset.f32ModelId;

  try {
    if (!cachedWebLlmEnginePromise || cachedWebLlmModelId !== resolvedModelId) {
      cachedWebLlmModelId = resolvedModelId;
      onProgress?.(`Loading WebLLM WebGPU runtime (${resolvedModelId})...`, 0.02);
      cachedWebLlmEnginePromise = (async () => {
        const webllm = await import('@mlc-ai/web-llm');
        const worker = new Worker(new URL('./webllm.worker.ts', import.meta.url), {
          type: 'module',
        });
        return webllm.CreateWebWorkerMLCEngine(worker, resolvedModelId, {
          initProgressCallback: (report) => {
            onProgress?.(report.text, report.progress);
          },
        });
      })();
    }

    const engine = await cachedWebLlmEnginePromise;
    onProgress?.(`Running local WebGPU inference (${resolvedModelId})...`, 1);
    const completion = await engine.chat.completions.create({
      messages: [
        { role: 'system', content: buildCompactSlmSystemPrompt() },
        { role: 'user', content: userPrompt },
      ],
      temperature: 0.1,
      response_format: { type: 'json_object' },
    });
    const content = completion.choices?.[0]?.message?.content ?? '';
    return parseAndValidateSlmJson(content, fallbackBase, 'webgpu_webllm');
  } catch (err) {
    // Reset cached promise on GPU error / device loss so subsequent retries start clean
    cachedWebLlmEnginePromise = null;
    cachedWebLlmModelId = null;
    throw err;
  }
}
