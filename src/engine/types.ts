export type SolveTarget = 'sample_size' | 'power' | 'effect_size';

export type Language =
  | 'en'
  | 'zh'
  | 'zh-TW'
  | 'ja'
  | 'ko'
  | 'es'
  | 'fr'
  | 'de'
  | 'pt';

export interface ParameterOption {
  value: string;
  labelEn: string;
  labelZh: string;
}

export interface ParameterField {
  key: string;
  labelEn: string;
  labelZh: string;
  hintEn: string;
  hintZh: string;
  type: 'number' | 'select';
  defaultValue: number | string;
  min?: number;
  max?: number;
  step?: number;
  /** Whether users can enter multi-value grids like "0.8, 0.9" or "10 to 30 by 5" */
  allowGrid?: boolean;
  /** Hide this input when solving for a particular target */
  hideWhenTarget?: SolveTarget;
  options?: ParameterOption[];
  visibleWhen?: (values: Record<string, number | string>) => boolean;
}

export interface ProcedureReference {
  authors: string;
  year: number;
  title: string;
  journal: string;
}

export interface PowerEvaluationResult {
  power: number;
  n1: number;
  n2?: number;
  totalN: number;
  effectSize: number;
  effectLabelEn: string;
  effectLabelZh: string;
  extraMetrics?: Record<string, string | number | undefined>;
}

export interface ComputedRow {
  id: string;
  n1: number;
  n2?: number;
  totalN: number;
  dropoutRate: number;
  dropoutAdjustedN: number;
  achievedPower: number;
  targetPower: number;
  alpha: number;
  effectSize: number;
  effectLabelEn: string;
  effectLabelZh: string;
  params: Record<string, number | string>;
  extraMetrics?: Record<string, string | number | undefined>;
}

export interface PowerCurvePoint {
  n: number;
  power: number;
}

export interface PowerCurveSeries {
  id: string;
  label: string;
  points: PowerCurvePoint[];
}

export interface ExecutionOutput {
  procedureId: string;
  solveTarget: SolveTarget;
  rows: ComputedRow[];
  curves: PowerCurveSeries[];
  warningsEn: string[];
  warningsZh: string[];
  elapsedMs: number;
}

export interface ProcedureDefinition {
  id: string;
  categoryId: string;
  crossCategories?: string[];
  nameEn: string;
  nameZh: string;
  summaryEn: string;
  summaryZh: string;
  formulaLatex: string;
  supportedTargets: SolveTarget[];
  effectParamKey?: string;
  effectSearchBounds?: (params: Record<string, number | string>) => [number, number];
  minN1?: number;
  parameters: ParameterField[];
  evaluatePower: (
    n1: number,
    params: Record<string, number | string>
  ) => PowerEvaluationResult;
  directSampleSize?: (
    params: Record<string, number | string>
  ) => PowerEvaluationResult;
  generateReport: (row: ComputedRow, lang: Language) => string;
  generateRCode: (row: ComputedRow) => string;
  generatePythonCode: (row: ComputedRow) => string;
  references: ProcedureReference[];
}

export type HypothesisFilterKey =
  | 'all'
  | 'inequality'
  | 'non_inferiority'
  | 'equivalence'
  | 'superiority'
  | 'estimation';

export interface MethodDomainMeta {
  id: string;
  order: number;
  nameEn: string;
  nameZh: string;
  groupEn: string;
  groupZh: string;
  descriptionEn: string;
  descriptionZh: string;
}

export interface DesignPresetEntry {
  id: string;
  domainId: string;
  hypothesisType: Exclude<HypothesisFilterKey, 'all'>;
  titleEn: string;
  titleZh: string;
  procedureId: string;
  presetParams: Record<string, number | string>;
}
