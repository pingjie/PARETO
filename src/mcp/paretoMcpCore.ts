import { parseStudyDescriptionOffline } from '../ai/biostatCopilot';
import {
  ALL_PROCEDURES,
  DESIGN_PRESETS,
  HYPOTHESIS_FILTERS,
  METHOD_DOMAINS,
  PROCEDURE_DOMAIN_MAP,
  PROCEDURE_MAP,
} from '../catalog/procedureCatalog';
import {
  executeProcedureGrid,
  parseParameterGrid,
} from '../engine/solver/universalSolver';
import {
  convertEffectSizes,
  generatePermutedBlockSchedule,
} from '../engine/tools/designTools';
import type {
  Language,
  ParameterField,
  ProcedureDefinition,
  SolveTarget,
} from '../engine/types';
import {
  isWasmAccelerated,
  simulateNormalityTestPower,
  simulateRnaSeqNbPower,
  simulateWelchPower,
} from '../engine/wasm/wasmBridge';
import {
  APP_VERSION,
  formatProtocolStatement,
  SUPPORTED_LANGUAGES,
} from '../i18n/locales';
import {
  BENCHMARKED_ENGINE_COUNT,
  LITERATURE_BENCHMARKS,
  runAllLiteratureBenchmarks,
} from '../validation/literatureBenchmarks';

export const PARETO_MCP_SERVER_NAME = 'pareto-power-omics-mcp';
export const PARETO_LICENSE_SPDX = 'PolyForm-Noncommercial-1.0.0';

export const PARETO_NOTICE =
  `PARETO v${APP_VERSION} (PolyForm Noncommercial License 1.0.0 — free for academic, educational, and noncommercial research; commercial use requires written permission from pingjie811@gmail.com). ` +
  'Provided "AS IS" as a research study-design and educational aid without warranty; outputs do not constitute clinical, regulatory, or legal advice. Always verify final study calculations independently using the exported R/Bioconductor or Python scripts.';

const SUPPORTED_MCP_PROTOCOLS = ['2025-06-18', '2025-03-26', '2024-11-05'] as const;

/**
 * Exact 9 benchmark cases verified directly against live-executed R package outputs:
 * - Bioconductor RNASeqPower 1.54.0 (3 cases)
 * - scPower::power.de / MKmisc 2.0 matched-parameter DE kernel (1 case, Δpower < 0.01)
 * - CRAN pwr (3 cases)
 * - CRAN PowerTOST (2 cases)
 */
export const LIVE_EXECUTED_R_BENCHMARK_IDS = new Set<string>([
  'bench-rnaseqpower-hart-2013-fc2',
  'bench-rnaseqpower-hart-2013-fc15',
  'bench-rnaseqpower-manual-exact-pwr',
  'bench-scpower-schmid-2021-pseudobulk',
  'bench-anova-cohen',
  'bench-chisq-cohen',
  'bench-pearson-corr',
  'bench-be-diletti-1991',
  'bench-be-2x2x4-replicate',
]);

export type BenchmarkVerificationTier =
  | 'live_r_package_output'
  | 'published_value_or_formula'
  | 'exported_script_crosscheck';

export interface EngineBenchmarkEvidence {
  tier: BenchmarkVerificationTier;
  tierSummary: string;
  benchmarkCases: Array<{
    id: string;
    caseTier: 'live_r_package_output' | 'published_value_or_formula';
    titleEn: string;
    citation: string;
    expectedMetric: string;
    expectedValue: number;
    tolerance: number;
  }>;
}

export class ParetoMcpValidationError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'ParetoMcpValidationError';
  }
}

export function getEngineBenchmarkEvidence(procedureId: string): EngineBenchmarkEvidence {
  const cases = LITERATURE_BENCHMARKS.filter((b) => b.procedureId === procedureId);
  if (cases.length === 0) {
    return {
      tier: 'exported_script_crosscheck',
      tierSummary:
        'Covered by automated 70-engine regression tests and self-contained R/Bioconductor & Python (SciPy) verification scripts.',
      benchmarkCases: [],
    };
  }
  const hasLiveSoftware = cases.some((c) => LIVE_EXECUTED_R_BENCHMARK_IDS.has(c.id));
  return {
    tier: hasLiveSoftware ? 'live_r_package_output' : 'published_value_or_formula',
    tierSummary: hasLiveSoftware
      ? 'Verified directly against live-executed R/Bioconductor/CRAN package outputs.'
      : 'Verified against published peer-reviewed numerical tables, package documentation values, and analytical formulas.',
    benchmarkCases: cases.map((c) => ({
      id: c.id,
      caseTier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(c.id)
        ? 'live_r_package_output'
        : 'published_value_or_formula',
      titleEn: c.titleEn,
      citation: c.citation,
      expectedMetric: c.expectedMetric,
      expectedValue: c.expectedValue,
      tolerance: c.tolerance,
    })),
  };
}

function serializeParameterSchema(field: ParameterField) {
  return {
    key: field.key,
    type: field.type,
    defaultValue: field.defaultValue,
    min: field.min,
    max: field.max,
    allowGrid: Boolean(field.allowGrid),
    hideWhenTarget: field.hideWhenTarget,
    options: field.options?.map((o) => ({ value: o.value, labelEn: o.labelEn })),
    labelEn: field.labelEn,
    hintEn: field.hintEn,
  };
}

function resolveProcedureOrThrow(procedureId: string): ProcedureDefinition {
  const proc = PROCEDURE_MAP[procedureId];
  if (proc) return proc;

  const needle = String(procedureId || '').toLowerCase();
  const suggestions = ALL_PROCEDURES.filter(
    (p) =>
      p.id.includes(needle) ||
      p.nameEn.toLowerCase().includes(needle) ||
      p.summaryEn.toLowerCase().includes(needle)
  )
    .slice(0, 6)
    .map((p) => p.id);

  throw new ParetoMcpValidationError(
    `Unknown procedureId "${procedureId}". ` +
      (suggestions.length > 0
        ? `Closest procedureIds: ${suggestions.join(', ')}. `
        : '') +
      'Call pareto_search_procedures first to discover valid procedureIds and parameter schemas.'
  );
}

function resolveAndValidateParameters(
  proc: ProcedureDefinition,
  solveTarget: SolveTarget,
  rawParams?: Record<string, unknown>,
  presetId?: string
): Record<string, number | string> {
  if (!proc.supportedTargets.includes(solveTarget)) {
    throw new ParetoMcpValidationError(
      `Engine "${proc.id}" does not support solveTarget "${solveTarget}". Supported targets: ${proc.supportedTargets.join(', ')}.`
    );
  }

  const defaults: Record<string, number | string> = Object.fromEntries(
    proc.parameters.map((p) => [p.key, p.defaultValue])
  );

  let presetOverrides: Record<string, number | string> = {};
  if (presetId) {
    const preset = DESIGN_PRESETS.find((s) => s.id === presetId);
    if (!preset) {
      throw new ParetoMcpValidationError(
        `Unknown presetId "${presetId}". Call pareto_search_procedures to inspect valid presetIds.`
      );
    }
    if (preset.procedureId !== proc.id) {
      throw new ParetoMcpValidationError(
        `Preset "${presetId}" belongs to procedure "${preset.procedureId}", not "${proc.id}".`
      );
    }
    presetOverrides = { ...preset.presetParams };
  }

  const fieldMap = new Map<string, ParameterField>(
    proc.parameters.map((f) => [f.key, f])
  );
  const validKeysList = proc.parameters
    .map((f) => `${f.key} (default=${JSON.stringify(f.defaultValue)})`)
    .join(', ');

  const cleanedOverrides: Record<string, number | string> = {};
  if (rawParams && typeof rawParams === 'object') {
    for (const [key, rawVal] of Object.entries(rawParams)) {
      if (rawVal === undefined || rawVal === null) continue;
      const field = fieldMap.get(key);
      if (!field) {
        throw new ParetoMcpValidationError(
          `Unknown parameter "${key}" for engine "${proc.id}". Valid parameters for "${proc.id}": ${validKeysList}.`
        );
      }

      if (field.type === 'select') {
        const strVal = String(rawVal);
        const allowed = field.options?.map((o) => o.value) ?? [];
        if (allowed.length > 0 && !allowed.includes(strVal)) {
          throw new ParetoMcpValidationError(
            `Invalid option "${strVal}" for parameter "${key}" on engine "${proc.id}". Allowed options: ${allowed.join(', ')}.`
          );
        }
        cleanedOverrides[key] = strVal;
      } else {
        if (typeof rawVal === 'number') {
          if (!Number.isFinite(rawVal)) {
            throw new ParetoMcpValidationError(
              `Parameter "${key}" must be a finite number.`
            );
          }
          if (field.min !== undefined && rawVal < field.min) {
            throw new ParetoMcpValidationError(
              `Parameter "${key}" (${rawVal}) is below minimum bound ${field.min} for engine "${proc.id}".`
            );
          }
          if (field.max !== undefined && rawVal > field.max) {
            throw new ParetoMcpValidationError(
              `Parameter "${key}" (${rawVal}) exceeds maximum bound ${field.max} for engine "${proc.id}".`
            );
          }
          cleanedOverrides[key] = rawVal;
        } else {
          const gridText = String(rawVal).trim();
          const parsedValues = parseParameterGrid(
            gridText,
            Number(field.defaultValue) || 0
          );
          if (parsedValues.length === 0) {
            throw new ParetoMcpValidationError(
              `Could not parse numeric or grid value "${gridText}" for parameter "${key}".`
            );
          }
          if (!field.allowGrid && parsedValues.length > 1) {
            throw new ParetoMcpValidationError(
              `Parameter "${key}" on engine "${proc.id}" does not accept multi-value grids; supply a single number.`
            );
          }
          for (const v of parsedValues) {
            if (field.min !== undefined && v < field.min) {
              throw new ParetoMcpValidationError(
                `Grid value ${v} in parameter "${key}" is below minimum bound ${field.min}.`
              );
            }
            if (field.max !== undefined && v > field.max) {
              throw new ParetoMcpValidationError(
                `Grid value ${v} in parameter "${key}" exceeds maximum bound ${field.max}.`
              );
            }
          }
          cleanedOverrides[key] =
            parsedValues.length === 1 ? parsedValues[0] : gridText;
        }
      }
    }
  }

  return {
    ...defaults,
    ...presetOverrides,
    ...cleanedOverrides,
  };
}

function buildMethodologicalAdvisories(
  proc: ProcedureDefinition,
  mergedParams: Record<string, number | string>,
  rows: Array<{
    targetPower: number;
    extraMetrics?: Record<string, number | string | undefined>;
  }>
): string[] {
  const advisories: string[] = [];
  const alphaNum = Number(mergedParams.alpha);
  const rowCount = rows.length;

  if (proc.id === 'scrnaseq-pseudobulk-design') {
    advisories.push(
      'Replication unit reminder: n1 and n2 represent independent biological donors per group (donor-level pseudobulk aggregation), never individual cells, avoiding single-cell pseudoreplication.'
    );
  }

  if (proc.id === 'spatial-scopit-fov-design' && mergedParams.designMode === 'spatial_fov_roi') {
    advisories.push(
      'Spatial replication reminder: in multi-specimen spatial transcriptomics/proteomics, n1 and n2 represent independent biological specimens/patients per group, while fovsPerSpecimen captures within-tissue spatial patchiness.'
    );
  }

  if (
    proc.id === 'rnaseq-nb-de' &&
    mergedParams.testScale === 'hart_single' &&
    Number.isFinite(alphaNum) &&
    alphaNum >= 0.01
  ) {
    advisories.push(
      'Multiple-testing reminder: testScale="hart_single" evaluates an unadjusted single-feature score test (Bioconductor RNASeqPower::rnapower). For transcriptome-wide differential expression across thousands of genes, consider testScale="nb_bh_fdr" to control Benjamini-Hochberg FDR.'
    );
  }

  if (
    proc.id === 'gwas-association-power' &&
    Number.isFinite(alphaNum) &&
    alphaNum > 1e-5
  ) {
    advisories.push(
      `GWAS significance reminder: alpha=${alphaNum} exceeds genome-wide significance (5e-8). Use alpha=5e-8 for discovery GWAS unless evaluating a pre-specified candidate variant replication.`
    );
  }

  if (
    proc.id === 'ewas-methylation-power' &&
    Number.isFinite(alphaNum) &&
    alphaNum > 1e-4
  ) {
    advisories.push(
      `EWAS array significance reminder: alpha=${alphaNum} is nominal; epigenome-wide scans typically require alpha=9e-8 for Illumina EPIC/EPICv2 (~850k-935k CpGs, Mansell et al. 2019) or alpha=2.4e-7 for 450K.`
    );
  }

  if (
    proc.id === 'rare-variant-burden-skat' &&
    Number.isFinite(alphaNum) &&
    alphaNum > 1e-4
  ) {
    advisories.push(
      `Exome-wide threshold reminder: alpha=${alphaNum} is nominal; exome-wide gene-region burden/SKAT scans across ~20,000 protein-coding genes typically use alpha=2.5e-6.`
    );
  }

  if (
    proc.id === 'prediction-model-riley' &&
    String(mergedParams.modelStage ?? '').includes('development')
  ) {
    advisories.push(
      'Riley pmsampsize df reminder: candidateParamsP must count total candidate predictor degrees of freedom (every spline/polynomial term, multi-level categorical dummy variable, and pre-specified interaction)—not just the number of raw clinical variables.'
    );
  }

  if (
    proc.id === 'ccc-and-mrmc-diagnostic' &&
    mergedParams.studyModality === 'mrmc_obuchowski_roc'
  ) {
    const ceilingHit = rows.find((r) => {
      const maxInf = Number(r.extraMetrics?.maxPowerInfiniteCasesAtJ);
      return Number.isFinite(maxInf) && maxInf < r.targetPower;
    });
    if (ceilingHit) {
      advisories.push(
        `MRMC reader ceiling warning: at numReadersJ=${mergedParams.numReadersJ}, inter-reader variability caps asymptotic power at maxPowerInfiniteCasesAtJ=${ceilingHit.extraMetrics?.maxPowerInfiniteCasesAtJ} even with infinite cases (N -> infinity). Increase numReadersJ (e.g. 6, 8, or 10 readers) to achieve target power.`
      );
    }
  }

  if (
    (mergedParams.hypothesis === 'non_inferiority' ||
      mergedParams.hypothesis === 'superiority_margin') &&
    Number.isFinite(alphaNum) &&
    alphaNum > 0.025
  ) {
    advisories.push(
      `Regulatory convention note: non-inferiority and superiority-by-margin designs typically use one-sided alpha=0.025 (matching a two-sided 95% CI) per ICH E9; current alpha=${alphaNum}.`
    );
  }

  if (
    (proc.id === 'crossover-2x2-be' ||
      (proc.id === 'higher-order-crossover' &&
        mergedParams.hypothesis === 'equivalence_be')) &&
    Number.isFinite(alphaNum) &&
    Math.abs(alphaNum - 0.05) > 1e-6
  ) {
    advisories.push(
      `Bioequivalence TOST note: standard regulatory 80%–125% PK bioequivalence (90% confidence interval) corresponds to one-sided alpha=0.05 in each of the two one-sided tests; current alpha=${alphaNum}.`
    );
  }

  if (rowCount === 1) {
    const highUncertaintyKeys = [
      'cvBio1',
      'cvDonorBio',
      'sdBioLog2',
      'cvWithin',
      'icc',
      'sd1',
      'sdDiff',
    ];
    const presentKey = highUncertaintyKeys.find((k) => k in mergedParams);
    if (presentKey) {
      advisories.push(
        `Sensitivity grid tip: "${presentKey}" is often uncertain at the planning stage; supply a comma-separated grid (e.g. "${presentKey}": "0.30, 0.40, 0.50") to inspect sample-size sensitivity.`
      );
    }
  }

  return advisories;
}

// ============================================================================
// Four Orthogonal MCP Tool Implementations
// ============================================================================

export function paretoSearchProcedures(args: {
  query?: string;
  domainId?: string;
  hypothesisType?: string;
  procedureId?: string;
  limit?: number;
}) {
  const maxItems = Math.min(70, Math.max(1, Math.round(Number(args.limit) || 15)));

  if (args.procedureId) {
    const proc = resolveProcedureOrThrow(args.procedureId);
    const domainId = PROCEDURE_DOMAIN_MAP[proc.id];
    const domain = METHOD_DOMAINS.find((d) => d.id === domainId);
    const presets = DESIGN_PRESETS.filter((s) => s.procedureId === proc.id);
    return {
      mode: 'procedure_detail',
      version: APP_VERSION,
      procedure: {
        id: proc.id,
        nameEn: proc.nameEn,
        nameZh: proc.nameZh,
        domainId,
        domainNameEn: domain?.nameEn ?? domainId,
        summaryEn: proc.summaryEn,
        supportedTargets: proc.supportedTargets,
        parameters: proc.parameters.map(serializeParameterSchema),
        references: proc.references,
        benchmarkEvidence: getEngineBenchmarkEvidence(proc.id),
      },
      presets: presets.map((p) => ({
        id: p.id,
        titleEn: p.titleEn,
        hypothesisType: p.hypothesisType,
        presetParams: p.presetParams,
      })),
      notice: PARETO_NOTICE,
    };
  }

  if (
    args.domainId &&
    !METHOD_DOMAINS.some((d) => d.id === args.domainId)
  ) {
    throw new ParetoMcpValidationError(
      `Unknown domainId "${args.domainId}". Valid domainIds: ${METHOD_DOMAINS.map((d) => d.id).join(', ')}.`
    );
  }

  const validHypFilters = new Set(HYPOTHESIS_FILTERS.map((f) => f.key));
  if (args.hypothesisType && !validHypFilters.has(args.hypothesisType as never)) {
    throw new ParetoMcpValidationError(
      `Unknown hypothesisType "${args.hypothesisType}". Valid values: ${Array.from(validHypFilters).join(', ')}.`
    );
  }

  const tokens = String(args.query ?? '')
    .toLowerCase()
    .split(/\s+/)
    .map((t) => t.trim())
    .filter(Boolean);

  const matchedProcedures = ALL_PROCEDURES.filter((proc) => {
    const domId = PROCEDURE_DOMAIN_MAP[proc.id];
    if (args.domainId && domId !== args.domainId) return false;
    if (args.hypothesisType && args.hypothesisType !== 'all') {
      const hasMatchingPreset = DESIGN_PRESETS.some(
        (s) =>
          s.procedureId === proc.id && s.hypothesisType === args.hypothesisType
      );
      if (!hasMatchingPreset) return false;
    }
    if (tokens.length === 0) return true;
    const dom = METHOD_DOMAINS.find((d) => d.id === domId);
    const haystack = [
      proc.id,
      proc.nameEn,
      proc.nameZh,
      proc.summaryEn,
      proc.summaryZh,
      dom?.nameEn ?? '',
      dom?.descriptionEn ?? '',
      ...proc.parameters.map((p) => `${p.key} ${p.labelEn}`),
      ...proc.references.map((r) => `${r.authors} ${r.title} ${r.journal}`),
    ]
      .join(' ')
      .toLowerCase();
    return tokens.every((tok) => haystack.includes(tok));
  });

  const matchedPresets = DESIGN_PRESETS.filter((preset) => {
    if (args.domainId && preset.domainId !== args.domainId) return false;
    if (
      args.hypothesisType &&
      args.hypothesisType !== 'all' &&
      preset.hypothesisType !== args.hypothesisType
    ) {
      return false;
    }
    if (tokens.length === 0) return true;
    const haystack = `${preset.id} ${preset.procedureId} ${preset.titleEn} ${preset.titleZh}`.toLowerCase();
    return tokens.every((tok) => haystack.includes(tok));
  });

  const includeFullSchema = matchedProcedures.length <= 5;

  return {
    mode: 'catalog_search',
    version: APP_VERSION,
    catalogTotals: {
      domains: METHOD_DOMAINS.length,
      engines: ALL_PROCEDURES.length,
      presets: DESIGN_PRESETS.length,
      benchmarkedEngines: BENCHMARKED_ENGINE_COUNT,
      totalBenchmarks: LITERATURE_BENCHMARKS.length,
    },
    domains:
      tokens.length === 0 && !args.domainId
        ? METHOD_DOMAINS.map((d) => ({
            id: d.id,
            order: d.order,
            nameEn: d.nameEn,
            engineCount: ALL_PROCEDURES.filter(
              (p) => PROCEDURE_DOMAIN_MAP[p.id] === d.id
            ).length,
          }))
        : undefined,
    matchedEngineCount: matchedProcedures.length,
    engines: matchedProcedures.slice(0, maxItems).map((proc) => {
      const domId = PROCEDURE_DOMAIN_MAP[proc.id];
      const dom = METHOD_DOMAINS.find((d) => d.id === domId);
      const evidence = getEngineBenchmarkEvidence(proc.id);
      return {
        id: proc.id,
        nameEn: proc.nameEn,
        domainId: domId,
        domainNameEn: dom?.nameEn ?? domId,
        summaryEn: proc.summaryEn,
        supportedTargets: proc.supportedTargets,
        benchmarkTier: evidence.tier,
        parameterKeys: proc.parameters.map((p) => p.key),
        parameters: includeFullSchema
          ? proc.parameters.map(serializeParameterSchema)
          : undefined,
      };
    }),
    matchedPresetCount: matchedPresets.length,
    presets: matchedPresets.slice(0, maxItems).map((s) => ({
      id: s.id,
      procedureId: s.procedureId,
      domainId: s.domainId,
      hypothesisType: s.hypothesisType,
      titleEn: s.titleEn,
      presetParams: s.presetParams,
    })),
    tip: includeFullSchema
      ? 'Full parameter schemas are included above. Provide procedureId and params to pareto_evaluate_design.'
      : 'Call pareto_search_procedures with procedureId="<id>" to inspect full parameter bounds and enum options before running pareto_evaluate_design.',
  };
}

export function paretoEvaluateDesign(args: {
  procedureId: string;
  solveTarget?: SolveTarget;
  params?: Record<string, unknown>;
  presetId?: string;
  runMonteCarlo?: boolean;
  monteCarloSims?: number;
  includeCurves?: boolean;
}) {
  const proc = resolveProcedureOrThrow(args.procedureId);
  const target: SolveTarget = args.solveTarget ?? proc.supportedTargets[0];
  const mergedParams = resolveAndValidateParameters(
    proc,
    target,
    args.params,
    args.presetId
  );

  const output = executeProcedureGrid(proc, target, mergedParams);
  const sims = Math.min(
    50000,
    Math.max(500, Math.round(Number(args.monteCarloSims) || 10000))
  );

  const rowsWithOptionalMc = output.rows.map((row) => {
    let monteCarloCheck:
      | {
          simulatedPower: number;
          simulations: number;
          wasmAccelerated: boolean;
          method: string;
        }
      | undefined;

    if (args.runMonteCarlo) {
      if (proc.id === 'rnaseq-nb-de') {
        const cv1 = Math.max(0.001, Number(row.params.cvBio1 ?? 0.4));
        const rawCv2 = Number(row.params.cvBio2 ?? 0);
        const cv2 = rawCv2 > 0 ? rawCv2 : cv1;
        const alphaStar = Number(row.extraMetrics?.perGeneAlphaStar ?? row.alpha);
        const simPower = simulateRnaSeqNbPower({
          n1: row.n1,
          n2: row.n2 ?? row.n1,
          depth: Math.max(0.1, Number(row.params.readDepth ?? 20)),
          foldChange: row.effectSize,
          cv1,
          cv2,
          alpha: Number.isFinite(alphaStar) && alphaStar > 0 ? alphaStar : row.alpha,
          sims,
          seed: 20261231,
        });
        monteCarloCheck = {
          simulatedPower: Number(simPower.toFixed(5)),
          simulations: sims,
          wasmAccelerated: isWasmAccelerated(),
          method: 'Gamma-Poisson Negative Binomial score test Monte Carlo',
        };
      } else if (proc.id === 'two-sample-means') {
        const hyp = String(row.params.hypothesis ?? 'inequality');
        const alt = String(row.params.alternative ?? 'two_sided');
        const sd1 = Number(row.params.sd1) || 10;
        const sd2 =
          row.params.varianceAssumption === 'unequal_welch'
            ? Number(row.params.sd2) || sd1
            : sd1;
        const margin =
          hyp === 'non_inferiority'
            ? -Math.abs(Number(row.params.margin) || 0)
            : hyp === 'superiority_margin'
              ? Math.abs(Number(row.params.margin) || 0)
              : 0;
        if (hyp !== 'equivalence') {
          const simPower = simulateWelchPower({
            n1: row.n1,
            n2: row.n2 ?? row.n1,
            diff: Number(row.params.meanDiff) || 0,
            sd1,
            sd2,
            margin,
            alpha: row.alpha,
            twoSided: hyp === 'inequality' && alt === 'two_sided',
            sims,
            seed: 20261231,
          });
          monteCarloCheck = {
            simulatedPower: Number(simPower.toFixed(5)),
            simulations: sims,
            wasmAccelerated: isWasmAccelerated(),
            method: 'Two-sample Welch t-statistic Monte Carlo',
          };
        }
      } else if (proc.id === 'normality-tests-simulation') {
        const dist = (row.params.altDistribution as
          | 'lognormal'
          | 'exponential'
          | 'uniform'
          | 'student_t') ?? 'lognormal';
        const simPower = simulateNormalityTestPower({
          n: row.totalN,
          distribution: dist,
          distParam: Number(row.params.shapeParam) || 0.5,
          alpha: row.alpha,
          sims,
          seed: 20261231,
        });
        monteCarloCheck = {
          simulatedPower: Number(simPower.toFixed(5)),
          simulations: sims,
          wasmAccelerated: isWasmAccelerated(),
          method: 'Omnibus skewness-kurtosis normality Monte Carlo',
        };
      }
    }

    return {
      rowIndex: Number(row.id.replace('row-', '')) - 1,
      n1: row.n1,
      n2: row.n2,
      totalN: row.totalN,
      dropoutRate: row.dropoutRate,
      dropoutAdjustedN: row.dropoutAdjustedN,
      achievedPower: Number(row.achievedPower.toFixed(6)),
      targetPower: row.targetPower,
      alpha: row.alpha,
      effectSize: row.effectSize,
      effectLabelEn: row.effectLabelEn,
      extraMetrics: row.extraMetrics,
      params: row.params,
      monteCarloCheck,
    };
  });

  const advisories = [
    ...output.warningsEn,
    ...buildMethodologicalAdvisories(proc, mergedParams, rowsWithOptionalMc),
  ];

  return {
    version: APP_VERSION,
    procedureId: proc.id,
    procedureNameEn: proc.nameEn,
    domainId: PROCEDURE_DOMAIN_MAP[proc.id],
    solveTarget: target,
    gridRowCount: rowsWithOptionalMc.length,
    elapsedMs: output.elapsedMs,
    rows: rowsWithOptionalMc,
    curves: args.includeCurves ? output.curves : undefined,
    benchmarkEvidence: getEngineBenchmarkEvidence(proc.id),
    methodologicalAdvisories: advisories,
    nextStepTip:
      'Call pareto_export_verification with the same procedureId and params (plus optional rowIndex) to retrieve the draft statistical methods paragraph and self-contained R/Bioconductor & Python verification scripts.',
    notice: PARETO_NOTICE,
  };
}

export function paretoExportVerification(args: {
  procedureId: string;
  solveTarget?: SolveTarget;
  params?: Record<string, unknown>;
  presetId?: string;
  rowIndex?: number;
  lang?: Language;
}) {
  const proc = resolveProcedureOrThrow(args.procedureId);
  const target: SolveTarget = args.solveTarget ?? proc.supportedTargets[0];
  const mergedParams = resolveAndValidateParameters(
    proc,
    target,
    args.params,
    args.presetId
  );

  const output = executeProcedureGrid(proc, target, mergedParams);
  const idx = Math.min(
    output.rows.length - 1,
    Math.max(0, Math.round(Number(args.rowIndex) || 0))
  );
  const selectedRow = output.rows[idx];

  const validLangs = new Set(SUPPORTED_LANGUAGES.map((l) => l.code));
  if (args.lang && !validLangs.has(args.lang)) {
    throw new ParetoMcpValidationError(
      `Unsupported language code "${args.lang}". Supported codes: ${Array.from(validLangs).join(', ')}.`
    );
  }

  const englishDraftStatement = formatProtocolStatement(proc, selectedRow, 'en');
  const translatedDraftStatement =
    args.lang && args.lang !== 'en'
      ? formatProtocolStatement(proc, selectedRow, args.lang)
      : undefined;

  return {
    version: APP_VERSION,
    procedureId: proc.id,
    procedureNameEn: proc.nameEn,
    solveTarget: target,
    selectedRowIndex: idx,
    totalGridRows: output.rows.length,
    selectedRow: {
      n1: selectedRow.n1,
      n2: selectedRow.n2,
      totalN: selectedRow.totalN,
      dropoutRate: selectedRow.dropoutRate,
      dropoutAdjustedN: selectedRow.dropoutAdjustedN,
      achievedPower: Number(selectedRow.achievedPower.toFixed(6)),
      alpha: selectedRow.alpha,
      effectSize: selectedRow.effectSize,
      effectLabelEn: selectedRow.effectLabelEn,
      extraMetrics: selectedRow.extraMetrics,
      params: selectedRow.params,
    },
    englishDraftStatement,
    translatedDraftStatement,
    rVerificationScript: proc.generateRCode(selectedRow),
    pythonVerificationScript: proc.generatePythonCode(selectedRow),
    references: proc.references,
    benchmarkEvidence: getEngineBenchmarkEvidence(proc.id),
    licenseSpdx: PARETO_LICENSE_SPDX,
    notice: PARETO_NOTICE,
  };
}

export function paretoDesignToolbox(args: {
  mode:
    | 'effect_size_converter'
    | 'permuted_block_randomization'
    | 'natural_language_parse';
  cohenD?: number;
  pTreat?: number;
  pCtrl?: number;
  totalSubjects?: number;
  ratioTreat?: number;
  ratioCtrl?: number;
  blockMultiplier?: number;
  strataCount?: number;
  seed?: number;
  studyDescription?: string;
}) {
  if (args.mode === 'effect_size_converter') {
    return {
      mode: 'effect_size_converter',
      version: APP_VERSION,
      conversions: convertEffectSizes({
        cohenD: args.cohenD,
        pTreat: args.pTreat,
        pCtrl: args.pCtrl,
      }),
      references: [
        'Cohen J. (1988). Statistical Power Analysis for the Behavioral Sciences (2nd ed.).',
        'Chinn S. (2000). A simple method for converting an odds ratio to effect size for use in meta-analysis. Statistics in Medicine 19:3127-3131.',
      ],
      notice: PARETO_NOTICE,
    };
  }

  if (args.mode === 'permuted_block_randomization') {
    const schedule = generatePermutedBlockSchedule({
      totalSubjects: args.totalSubjects,
      ratioTreat: args.ratioTreat,
      ratioCtrl: args.ratioCtrl,
      blockMultiplier: args.blockMultiplier,
      strataCount: args.strataCount,
      seed: args.seed,
    });
    return {
      mode: 'permuted_block_randomization',
      version: APP_VERSION,
      summary: {
        totalSubjects: schedule.totalSubjects,
        allocationRatio: `${schedule.ratioTreat}:${schedule.ratioCtrl}`,
        blockSize: schedule.blockSize,
        strataCount: schedule.strataCount,
        seed: schedule.seed,
      },
      previewFirst12Rows: schedule.rows.slice(0, 12),
      csv: schedule.csv,
      notice: PARETO_NOTICE,
    };
  }

  if (args.mode === 'natural_language_parse') {
    const text = String(args.studyDescription ?? '').trim();
    if (!text) {
      throw new ParetoMcpValidationError(
        'studyDescription is required when mode="natural_language_parse".'
      );
    }
    const parsed = parseStudyDescriptionOffline(text);
    const proc = PROCEDURE_MAP[parsed.procedureId];
    return {
      mode: 'natural_language_parse',
      version: APP_VERSION,
      candidateRecommendation: {
        procedureId: parsed.procedureId,
        procedureNameEn: proc?.nameEn ?? parsed.procedureId,
        solveTarget: parsed.solveTarget,
        candidateParams: parsed.params,
        rationaleEn: parsed.rationaleEn,
        auditNotesEn: parsed.auditNotesEn,
      },
      importantNote:
        'Heuristic natural-language candidate parse only. Inspect full parameter schema via pareto_search_procedures and execute deterministic calculations via pareto_evaluate_design.',
      notice: PARETO_NOTICE,
    };
  }

  throw new ParetoMcpValidationError(
    `Invalid mode "${String(args.mode)}". Allowed modes: effect_size_converter, permuted_block_randomization, natural_language_parse.`
  );
}

// ============================================================================
// MCP Tool Definitions, Resources, Prompts & JSON-RPC 2.0 Protocol Handler
// ============================================================================

export const PARETO_MCP_TOOLS = [
  {
    name: 'pareto_search_procedures',
    title: 'Search PARETO Statistical Engines & Presets',
    description:
      'Search PARETO across 11 methodology domains, 70 deterministic statistical engines, and 390 study-design presets (covering bulk RNA-seq RNASeqPower/BH-FDR, multi-donor scRNA-seq pseudobulk scPower, MSstats/TMT proteomics, SCOPIT spatial omics, EPICv2/450K EWAS, GCTA-GREML/PRS, MAGeCK CRISPR/Perturb-seq, GWAS LD trend/QTL, WES/WGS rare-variant Burden & SKAT, Mendelian Randomization, microbiome PERMANOVA/Dirichlet-Multinomial, and 58 clinical biostatistics engines). Provide procedureId to inspect exact parameter keys, valid min/max bounds, enum options, and benchmark verification tier before calling pareto_evaluate_design.',
    annotations: {
      readOnlyHint: true,
      destructiveHint: false,
      idempotentHint: true,
      openWorldHint: false,
    },
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      properties: {
        query: {
          type: 'string',
          description:
            'Keyword query (e.g. "RNA-seq", "scPower", "MSstats", "SCOPIT", "EWAS", "Riley", "Simon", "Fine-Gray", "RMST", "TOST").',
        },
        procedureId: {
          type: 'string',
          description:
            'Exact procedureId (e.g. "rnaseq-nb-de", "msstats-proteomics-design", "prediction-model-riley", "simon-two-stage-phase2") to inspect full parameter schema and presets.',
        },
        domainId: {
          type: 'string',
          description:
            'Optional domain filter (e.g. "domain-omics-genetics", "domain-continuous", "domain-proportions", "domain-survival-rates", "domain-crossover-pk").',
        },
        hypothesisType: {
          type: 'string',
          enum: [
            'all',
            'inequality',
            'non_inferiority',
            'equivalence',
            'superiority',
            'estimation',
          ],
          description: 'Optional orthogonal hypothesis framing filter.',
        },
        limit: {
          type: 'integer',
          minimum: 1,
          maximum: 70,
          description: 'Maximum number of engines/presets to return (default: 15).',
        },
      },
    },
  },
  {
    name: 'pareto_evaluate_design',
    title: 'Evaluate Power, Sample Size, or MDES Grid',
    description:
      'Execute PARETO deterministic IEEE-754 sample-size, statistical power, or minimum detectable effect-size (MDES) calculations for any of the 70 engines. Supports multi-parameter Cartesian sensitivity grids (e.g. readDepth="20, 50", cvBio1="0.3, 0.4, 0.5", alpha="5e-8, 9e-8, 2.5e-6") and optional 10,000x WebAssembly/deterministic Monte Carlo cross-checks on Bulk RNA-Seq NB, Two-Sample Welch t, and Normality engines. Strictly validates all parameter keys and bounds.',
    annotations: {
      readOnlyHint: true,
      destructiveHint: false,
      idempotentHint: true,
      openWorldHint: false,
    },
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      required: ['procedureId'],
      properties: {
        procedureId: {
          type: 'string',
          description:
            'Target statistical engine ID from pareto_search_procedures (e.g. "rnaseq-nb-de", "scrnaseq-pseudobulk-design", "two-proportions", "logrank-survival").',
        },
        solveTarget: {
          type: 'string',
          enum: ['sample_size', 'power', 'effect_size'],
          description:
            'Quantity to solve for (default: "sample_size", or engine first supported target).',
        },
        params: {
          type: 'object',
          description:
            'Engine parameter overrides (keys must match procedure parameter schema). Numeric grid-enabled fields accept comma lists ("0.3, 0.4, 0.5") or range syntax ("10 to 50 by 10").',
        },
        presetId: {
          type: 'string',
          description:
            'Optional design preset ID from pareto_search_procedures to load baseline presetParams before applying params.',
        },
        runMonteCarlo: {
          type: 'boolean',
          description:
            'If true, runs compiled Rust/WebAssembly (or deterministic IEEE-754 fallback) Monte Carlo simulation verification when supported by the engine (rnaseq-nb-de, two-sample-means, normality-tests-simulation).',
        },
        monteCarloSims: {
          type: 'integer',
          minimum: 500,
          maximum: 50000,
          description: 'Number of Monte Carlo replicates when runMonteCarlo=true (default: 10000).',
        },
        includeCurves: {
          type: 'boolean',
          description:
            'If true, includes (n, power) characteristic curve coordinates for plotting (default: false).',
        },
      },
    },
  },
  {
    name: 'pareto_export_verification',
    title: 'Export Draft Methods Statement & R / Python Verification Scripts',
    description:
      'Generate a complete reproducible verification bundle for a PARETO study design: draft English statistical methods justification paragraph (plus optional localized translation across 9 languages), runnable self-contained R/Bioconductor and Python (SciPy) verification scripts, peer-reviewed literature references, and stratified benchmark verification tier.',
    annotations: {
      readOnlyHint: true,
      destructiveHint: false,
      idempotentHint: true,
      openWorldHint: false,
    },
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      required: ['procedureId'],
      properties: {
        procedureId: {
          type: 'string',
          description: 'Target statistical engine ID.',
        },
        solveTarget: {
          type: 'string',
          enum: ['sample_size', 'power', 'effect_size'],
          description: 'Quantity solved for (default: "sample_size").',
        },
        params: {
          type: 'object',
          description: 'Engine parameter overrides matching pareto_evaluate_design.',
        },
        presetId: {
          type: 'string',
          description: 'Optional design preset ID.',
        },
        rowIndex: {
          type: 'integer',
          minimum: 0,
          description: 'Zero-based row index from a multi-parameter grid (default: 0).',
        },
        lang: {
          type: 'string',
          enum: ['en', 'zh', 'zh-TW', 'ja', 'ko', 'es', 'fr', 'de', 'pt'],
          description: 'Optional language code for an additional translated draft statement.',
        },
      },
    },
  },
  {
    name: 'pareto_design_toolbox',
    title: 'Effect-Size Converter, Permuted-Block Randomization & Study Parser',
    description:
      'Auxiliary deterministic study-design utilities: (1) "effect_size_converter" converts Cohen d <-> f, r, eta^2, Chinn OR and binary proportions (pTreat, pCtrl) -> RD, RR, OR, Cohen h, NNT; (2) "permuted_block_randomization" generates reproducible seeded stratified permuted-block randomization CSV tables; (3) "natural_language_parse" maps a free-text clinical or omics study description to a candidate PARETO procedureId and baseline parameters.',
    annotations: {
      readOnlyHint: true,
      destructiveHint: false,
      idempotentHint: true,
      openWorldHint: false,
    },
    inputSchema: {
      type: 'object',
      additionalProperties: false,
      required: ['mode'],
      properties: {
        mode: {
          type: 'string',
          enum: [
            'effect_size_converter',
            'permuted_block_randomization',
            'natural_language_parse',
          ],
          description: 'Toolbox utility mode to run.',
        },
        cohenD: {
          type: 'number',
          description: 'Standardized mean difference (Cohen d) for effect_size_converter.',
        },
        pTreat: {
          type: 'number',
          description: 'Treatment proportion (0.001–0.999) for effect_size_converter.',
        },
        pCtrl: {
          type: 'number',
          description: 'Control proportion (0.001–0.999) for effect_size_converter.',
        },
        totalSubjects: {
          type: 'integer',
          minimum: 4,
          maximum: 2000,
          description: 'Total subjects to randomize for permuted_block_randomization.',
        },
        ratioTreat: {
          type: 'integer',
          minimum: 1,
          description: 'Treatment arm allocation weight (default: 1).',
        },
        ratioCtrl: {
          type: 'integer',
          minimum: 1,
          description: 'Control arm allocation weight (default: 1).',
        },
        blockMultiplier: {
          type: 'integer',
          minimum: 1,
          description: 'Block-size multiplier over (ratioTreat + ratioCtrl) (default: 2).',
        },
        strataCount: {
          type: 'integer',
          minimum: 1,
          maximum: 12,
          description: 'Number of stratification factors/strata (default: 2).',
        },
        seed: {
          type: 'integer',
          minimum: 1,
          description: 'Deterministic PRNG seed for reproducible randomization.',
        },
        studyDescription: {
          type: 'string',
          description: 'Free-text clinical or omics study description for natural_language_parse.',
        },
      },
    },
  },
] as const;

export function callParetoMcpTool(
  toolName: string,
  rawArgs: Record<string, unknown> | undefined
): { result: unknown; isError: boolean } {
  const args = rawArgs ?? {};
  try {
    switch (toolName) {
      case 'pareto_search_procedures':
        return {
          result: paretoSearchProcedures(args as Parameters<typeof paretoSearchProcedures>[0]),
          isError: false,
        };
      case 'pareto_evaluate_design':
        return {
          result: paretoEvaluateDesign(
            args as unknown as Parameters<typeof paretoEvaluateDesign>[0]
          ),
          isError: false,
        };
      case 'pareto_export_verification':
        return {
          result: paretoExportVerification(
            args as unknown as Parameters<typeof paretoExportVerification>[0]
          ),
          isError: false,
        };
      case 'pareto_design_toolbox':
        return {
          result: paretoDesignToolbox(
            args as unknown as Parameters<typeof paretoDesignToolbox>[0]
          ),
          isError: false,
        };
      default:
        return {
          result: {
            error: `Unknown MCP tool "${toolName}". Available tools: ${PARETO_MCP_TOOLS.map((t) => t.name).join(', ')}.`,
          },
          isError: true,
        };
    }
  } catch (err) {
    const message = err instanceof Error ? err.message : String(err);
    return {
      result: {
        error: message,
        hint: 'Use pareto_search_procedures with procedureId="<id>" to inspect valid parameter names, types, bounds, and enum options.',
      },
      isError: true,
    };
  }
}

export interface JsonRpcRequest {
  jsonrpc?: string;
  id?: string | number | null;
  method?: string;
  params?: Record<string, unknown>;
}

export interface JsonRpcResponse {
  jsonrpc: '2.0';
  id: string | number | null;
  result?: unknown;
  error?: {
    code: number;
    message: string;
    data?: unknown;
  };
}

export function handleSingleMcpJsonRpc(
  req: JsonRpcRequest
): JsonRpcResponse | null {
  if (!req || typeof req !== 'object' || req.jsonrpc !== '2.0' || typeof req.method !== 'string') {
    return {
      jsonrpc: '2.0',
      id: req?.id ?? null,
      error: { code: -32600, message: 'Invalid JSON-RPC 2.0 Request' },
    };
  }

  const isNotification = req.id === undefined;
  if (isNotification) {
    return null;
  }

  const id = req.id ?? null;
  const params = (req.params ?? {}) as Record<string, unknown>;

  switch (req.method) {
    case 'initialize': {
      const requestedVersion = String(params.protocolVersion ?? '2025-03-26');
      const negotiatedVersion = (SUPPORTED_MCP_PROTOCOLS as readonly string[]).includes(
        requestedVersion
      )
        ? requestedVersion
        : '2025-03-26';
      return {
        jsonrpc: '2.0',
        id,
        result: {
          protocolVersion: negotiatedVersion,
          capabilities: {
            tools: { listChanged: false },
            resources: { subscribe: false, listChanged: false },
            prompts: { listChanged: false },
          },
          serverInfo: {
            name: PARETO_MCP_SERVER_NAME,
            version: APP_VERSION,
          },
          instructions:
            'PARETO deterministic power, sample-size, and resource evaluation server (11 domains, 70 engines, 390 presets). Always inspect unfamiliar procedures with pareto_search_procedures first, run sensitivity grids via pareto_evaluate_design when nuisance parameters (CV, ICC, SD, MAF) are uncertain, and export R/Bioconductor & Python verification scripts via pareto_export_verification. ' +
            PARETO_NOTICE,
        },
      };
    }

    case 'ping':
      return { jsonrpc: '2.0', id, result: {} };

    case 'tools/list':
      return {
        jsonrpc: '2.0',
        id,
        result: {
          tools: PARETO_MCP_TOOLS,
        },
      };

    case 'tools/call': {
      const toolName = String(params.name ?? '');
      if (!toolName) {
        return {
          jsonrpc: '2.0',
          id,
          error: { code: -32602, message: 'Missing required parameter "name" in tools/call' },
        };
      }
      const toolArgs = (params.arguments ?? {}) as Record<string, unknown>;
      const { result, isError } = callParetoMcpTool(toolName, toolArgs);
      return {
        jsonrpc: '2.0',
        id,
        result: {
          content: [
            {
              type: 'text',
              text: JSON.stringify(result, null, 2),
            },
          ],
          structuredContent: result,
          isError,
        },
      };
    }

    case 'resources/list':
      return {
        jsonrpc: '2.0',
        id,
        result: {
          resources: [
            {
              uri: 'pareto://catalog/domains',
              name: 'PARETO 11-Domain & 70-Engine Catalog Summary',
              description:
                'Complete list of the 11 orthogonal methodology domains, 70 statistical engines, and benchmark verification tiers.',
              mimeType: 'application/json',
            },
            {
              uri: 'pareto://validation/benchmarks',
              name: 'PARETO 50-Case Stratified Benchmark Suite Results',
              description:
                'Live execution of all 50 stratified benchmarks (9 verified against live-executed R package outputs + 41 against published values and analytical formulas).',
              mimeType: 'application/json',
            },
            {
              uri: 'pareto://license/notice',
              name: 'PARETO PolyForm Noncommercial License & Research Disclaimer',
              description: 'Licensing and intended-use disclaimer for PARETO outputs.',
              mimeType: 'text/plain',
            },
          ],
        },
      };

    case 'resources/read': {
      const uri = String(params.uri ?? '');
      if (uri === 'pareto://catalog/domains') {
        const payload = {
          version: APP_VERSION,
          licenseSpdx: PARETO_LICENSE_SPDX,
          domains: METHOD_DOMAINS.map((dom) => ({
            id: dom.id,
            order: dom.order,
            nameEn: dom.nameEn,
            descriptionEn: dom.descriptionEn,
            engines: ALL_PROCEDURES.filter(
              (p) => PROCEDURE_DOMAIN_MAP[p.id] === dom.id
            ).map((p) => ({
              id: p.id,
              nameEn: p.nameEn,
              supportedTargets: p.supportedTargets,
              benchmarkTier: getEngineBenchmarkEvidence(p.id).tier,
            })),
          })),
        };
        return {
          jsonrpc: '2.0',
          id,
          result: {
            contents: [
              {
                uri,
                mimeType: 'application/json',
                text: JSON.stringify(payload, null, 2),
              },
            ],
          },
        };
      }
      if (uri === 'pareto://validation/benchmarks') {
        const benchResults = runAllLiteratureBenchmarks().map((r) => ({
          id: r.id,
          procedureId: r.procedureId,
          evidenceTier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)
            ? 'live_r_package_output'
            : 'published_value_or_formula',
          titleEn: r.titleEn,
          citation: r.citation,
          expectedMetric: r.expectedMetric,
          expectedValue: r.expectedValue,
          computedValue: r.computedValue,
          absDiff: r.absDiff,
          tolerance: r.tolerance,
          passed: r.passed,
        }));
        const payload = {
          version: APP_VERSION,
          totalCases: benchResults.length,
          passedCases: benchResults.filter((b) => b.passed).length,
          coveredEngines: BENCHMARKED_ENGINE_COUNT,
          totalEngines: ALL_PROCEDURES.length,
          tierBreakdown: {
            live_r_package_output: benchResults.filter(
              (b) => b.evidenceTier === 'live_r_package_output'
            ).length,
            published_value_or_formula: benchResults.filter(
              (b) => b.evidenceTier === 'published_value_or_formula'
            ).length,
          },
          benchmarks: benchResults,
        };
        return {
          jsonrpc: '2.0',
          id,
          result: {
            contents: [
              {
                uri,
                mimeType: 'application/json',
                text: JSON.stringify(payload, null, 2),
              },
            ],
          },
        };
      }
      if (uri === 'pareto://license/notice') {
        return {
          jsonrpc: '2.0',
          id,
          result: {
            contents: [
              {
                uri,
                mimeType: 'text/plain',
                text: PARETO_NOTICE,
              },
            ],
          },
        };
      }
      return {
        jsonrpc: '2.0',
        id,
        error: { code: -32602, message: `Unknown resource URI: ${uri}` },
      };
    }

    case 'prompts/list':
      return {
        jsonrpc: '2.0',
        id,
        result: {
          prompts: [
            {
              name: 'pareto-study-design-review',
              description:
                'Rigorous power, sample-size, and sensitivity-grid workflow for clinical trials, multi-omics, and statistical genetics using PARETO deterministic tools.',
              arguments: [
                {
                  name: 'study_goal',
                  description: 'Natural-language description of the planned experiment or clinical trial.',
                  required: true,
                },
              ],
            },
          ],
        },
      };

    case 'prompts/get': {
      const name = String(params.name ?? '');
      if (name !== 'pareto-study-design-review') {
        return {
          jsonrpc: '2.0',
          id,
          error: { code: -32602, message: `Unknown prompt: ${name}` },
        };
      }
      const promptArgs = (params.arguments ?? {}) as Record<string, unknown>;
      const studyGoal = String(promptArgs.study_goal ?? '');
      return {
        jsonrpc: '2.0',
        id,
        result: {
          description: 'PARETO deterministic power & sample-size design workflow',
          messages: [
            {
              role: 'user',
              content: {
                type: 'text',
                text:
                  `Design and evaluate sample size and statistical power for the following study using PARETO MCP tools (never approximate special-function math by hand):\n\n` +
                  `Study goal: ${studyGoal}\n\n` +
                  `Required workflow:\n` +
                  `1. Call pareto_search_procedures (or pareto_design_toolbox mode="natural_language_parse") to identify the exact procedureId and inspect all parameter bounds.\n` +
                  `2. Enforce statistical guardrails: donor-level replication in scRNA-seq, BH-FDR or genome/exome-wide alpha in omics/GWAS/SKAT, one-sided alpha=0.025 in non-inferiority, one-sided alpha=0.05 in PK bioequivalence TOST.\n` +
                  `3. Call pareto_evaluate_design using multi-value sensitivity grids on uncertain nuisance parameters (CV, ICC, SD, dropout).\n` +
                  `4. Call pareto_export_verification to attach the draft methods statement, citations, benchmark evidence tier, and runnable R/Bioconductor + Python verification scripts.`,
              },
            },
          ],
        },
      };
    }

    default:
      return {
        jsonrpc: '2.0',
        id,
        error: {
          code: -32601,
          message: `Method not found: ${req.method}`,
        },
      };
  }
}

export function handleMcpJsonRpcPayload(
  parsed: unknown
): JsonRpcResponse | JsonRpcResponse[] | null {
  if (Array.isArray(parsed)) {
    if (parsed.length === 0) {
      return {
        jsonrpc: '2.0',
        id: null,
        error: { code: -32600, message: 'Empty JSON-RPC batch' },
      };
    }
    const responses = parsed
      .map((item) => handleSingleMcpJsonRpc(item as JsonRpcRequest))
      .filter((r): r is JsonRpcResponse => r !== null);
    return responses.length > 0 ? responses : null;
  }
  return handleSingleMcpJsonRpc(parsed as JsonRpcRequest);
}
