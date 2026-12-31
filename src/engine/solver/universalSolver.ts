import type {
  ComputedRow,
  ExecutionOutput,
  PowerCurvePoint,
  PowerCurveSeries,
  ProcedureDefinition,
  SolveTarget,
} from '../types';

/**
 * Parse multi-value parameter grid strings:
 * - Single numeric: "0.80" -> [0.8]
 * - Comma or space separated: "0.80, 0.85, 0.90" or "10 15 20" -> [0.8, 0.85, 0.9]
 * - Range syntax: "10 to 30 by 5" -> [10, 15, 20, 25, 30]
 */
export function parseParameterGrid(
  raw: number | string | undefined,
  fallback: number
): number[] {
  if (typeof raw === 'number') {
    return Number.isFinite(raw) ? [raw] : [fallback];
  }
  if (raw === undefined || raw === null) return [fallback];
  const text = String(raw).trim();
  if (!text) return [fallback];

  const rangeMatch = text.match(
    /^([+-]?\d*\.?\d+(?:e[+-]?\d+)?)\s+to\s+([+-]?\d*\.?\d+(?:e[+-]?\d+)?)\s+by\s+([+-]?\d*\.?\d+(?:e[+-]?\d+)?)$/i
  );
  if (rangeMatch) {
    const start = Number(rangeMatch[1]);
    const end = Number(rangeMatch[2]);
    const step = Math.abs(Number(rangeMatch[3]));
    if (Number.isFinite(start) && Number.isFinite(end) && step > 0) {
      const out: number[] = [];
      const dir = end >= start ? 1 : -1;
      for (
        let v = start, count = 0;
        dir > 0 ? v <= end + step * 1e-9 : v >= end - step * 1e-9;
        v += dir * step, count++
      ) {
        if (count >= 40) break;
        out.push(Number(v.toPrecision(12)));
      }
      return out.length > 0 ? out : [fallback];
    }
  }

  // Also support Multiple "A to B by C" segments separated by commas
  const segments = text
    .split(/[,;]+/)
    .map((s) => s.trim())
    .filter(Boolean);

  const values: number[] = [];
  for (const seg of segments) {
    const subMatch = seg.match(
      /^([+-]?\d*\.?\d+)\s+to\s+([+-]?\d*\.?\d+)\s+by\s+([+-]?\d*\.?\d+)$/i
    );
    if (subMatch) {
      values.push(...parseParameterGrid(seg, fallback));
    } else {
      const tokens = seg.split(/\s+/).filter(Boolean);
      for (const tok of tokens) {
        const num = Number(tok);
        if (Number.isFinite(num)) values.push(num);
      }
    }
  }

  return values.length > 0 ? values.slice(0, 40) : [fallback];
}

/** Brent's root-finding algorithm on [a, b] where f(a) and f(b) bracket 0 */
export function brentRoot(
  f: (x: number) => number,
  a0: number,
  b0: number,
  tol = 1e-9,
  maxIter = 120
): number {
  let a = a0;
  let b = b0;
  let fa = f(a);
  let fb = f(b);

  if (Math.abs(fa) < tol) return a;
  if (Math.abs(fb) < tol) return b;

  // If not bracketed, return the closer endpoint
  if (fa * fb > 0) {
    return Math.abs(fa) < Math.abs(fb) ? a : b;
  }

  let c = a;
  let fc = fa;
  let d = b - a;
  let e = d;

  for (let iter = 0; iter < maxIter; iter++) {
    if (fb * fc > 0) {
      c = a;
      fc = fa;
      d = b - a;
      e = d;
    }
    if (Math.abs(fc) < Math.abs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }

    const tol1 = 2 * Number.EPSILON * Math.abs(b) + 0.5 * tol;
    const xm = 0.5 * (c - b);
    if (Math.abs(xm) <= tol1 || Math.abs(fb) < 1e-12) {
      return b;
    }

    if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
      const s = fb / fa;
      let p: number;
      let q: number;
      if (a === c) {
        p = 2 * xm * s;
        q = 1 - s;
      } else {
        q = fa / fc;
        const r = fb / fc;
        p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1));
        q = (q - 1) * (r - 1) * (s - 1);
      }
      if (p > 0) q = -q;
      p = Math.abs(p);
      if (2 * p < Math.min(3 * xm * q - Math.abs(tol1 * q), Math.abs(e * q))) {
        e = d;
        d = p / q;
      } else {
        d = xm;
        e = d;
      }
    } else {
      d = xm;
      e = d;
    }

    a = b;
    fa = fb;
    if (Math.abs(d) > tol1) {
      b += d;
    } else {
      b += xm > 0 ? tol1 : -tol1;
    }
    fb = f(b);
  }
  return b;
}

/**
 * Discrete integer solver finding smallest integer n1 >= minN1
 * such that evaluatePower(n1).power >= targetPower.
 * Includes local downward scan to handle discrete exact-test sawtooth behavior cleanly.
 */
export function solveDiscreteSampleSize(
  procedure: ProcedureDefinition,
  targetPower: number,
  params: Record<string, number | string>
): number {
  const minN = Math.max(1, procedure.minN1 ?? 2);
  if (procedure.evaluatePower(minN, params).power >= targetPower) {
    return minN;
  }

  let lo = minN;
  let hi = Math.max(minN + 2, 16);
  const MAX_N = 5_000_000;

  while (hi < MAX_N && procedure.evaluatePower(hi, params).power < targetPower) {
    lo = hi;
    hi = Math.min(MAX_N, hi * 2);
  }

  if (procedure.evaluatePower(hi, params).power < targetPower) {
    return hi;
  }

  while (lo + 1 < hi) {
    const mid = Math.floor(0.5 * (lo + hi));
    const pwr = procedure.evaluatePower(mid, params).power;
    if (pwr >= targetPower) {
      hi = mid;
    } else {
      lo = mid;
    }
  }

  // Downward local scan (window of 8) in case discrete exact binomial test achieved target 1-2 subjects earlier
  let best = hi;
  for (let cand = Math.max(minN, hi - 8); cand < hi; cand++) {
    if (procedure.evaluatePower(cand, params).power >= targetPower) {
      best = cand;
      break;
    }
  }
  return best;
}

/** Compute dropout-inflated total sample size */
export function computeDropoutAdjustedN(
  n1: number,
  n2: number | undefined,
  totalN: number,
  dropoutRate: number
): number {
  if (!Number.isFinite(dropoutRate) || dropoutRate <= 0) return totalN;
  const clamped = Math.min(0.95, Math.max(0, dropoutRate));
  if (n2 !== undefined && n2 > 0 && n1 + n2 === totalN) {
    return Math.ceil(n1 / (1 - clamped)) + Math.ceil(n2 / (1 - clamped));
  }
  return Math.ceil(totalN / (1 - clamped));
}

/** Execute Cartesian multi-parameter grid and generate power curves + study-design parameter warnings */
export function executeProcedureGrid(
  procedure: ProcedureDefinition,
  solveTarget: SolveTarget,
  rawInputs: Record<string, number | string>
): ExecutionOutput {
  const t0 = performance.now();

  const activeTarget: SolveTarget = procedure.supportedTargets.includes(solveTarget)
    ? solveTarget
    : procedure.supportedTargets[0];

  // Build parameter axes
  const paramAxes: Array<{ key: string; values: Array<number | string> }> = [];
  for (const field of procedure.parameters) {
    const rawVal = rawInputs[field.key] ?? field.defaultValue;
    if (field.hideWhenTarget === activeTarget) {
      paramAxes.push({
        key: field.key,
        values: [typeof field.defaultValue === 'number' ? field.defaultValue : String(field.defaultValue)],
      });
      continue;
    }
    if (field.type === 'select') {
      paramAxes.push({ key: field.key, values: [String(rawVal)] });
    } else if (field.allowGrid) {
      paramAxes.push({
        key: field.key,
        values: parseParameterGrid(rawVal, Number(field.defaultValue)),
      });
    } else {
      const parsed = Number(rawVal);
      paramAxes.push({
        key: field.key,
        values: [Number.isFinite(parsed) ? parsed : Number(field.defaultValue)],
      });
    }
  }

  // Cartesian product (bounded to 96 scenarios for instantaneous UI responsiveness)
  let combinations: Array<Record<string, number | string>> = [{}];
  for (const axis of paramAxes) {
    const next: Array<Record<string, number | string>> = [];
    for (const combo of combinations) {
      for (const val of axis.values) {
        if (next.length < 96) {
          next.push({ ...combo, [axis.key]: val });
        }
      }
    }
    combinations = next;
  }

  const rows: ComputedRow[] = [];
  const warningsEn = new Set<string>();
  const warningsZh = new Set<string>();

  combinations.forEach((params, idx) => {
    const alpha = Number(params.alpha ?? 0.05);
    const targetPower = Number(params.power ?? 0.8);
    const dropoutRate = Number(params.dropoutRate ?? 0);

    // ICH E9 / Statistical Sanity Audits
    const hyp = String(params.hypothesis ?? '');
    const sided = String(params.alternative ?? 'two_sided');
    if (
      (hyp === 'non_inferiority' || hyp === 'superiority_margin') &&
      alpha > 0.0251
    ) {
      warningsEn.add(
        'Regulatory Note (ICH E9 / FDA / NMPA): Non-inferiority and superiority-by-margin trials typically require a one-sided alpha = 0.025 (equivalent to two-sided 95% CI).'
      );
      warningsZh.add(
        '监管合规提示（ICH E9 / FDA / NMPA）：非劣效与优效界值临床试验通常要求单侧检验水准 α = 0.025（对应双侧 95% 置信区间下限/上限），当前 α > 0.025，请确认是否符合审评要求。'
      );
    }
    if (hyp === 'equivalence' && alpha > 0.0501) {
      warningsEn.add(
        'Bioequivalence / Equivalence (TOST) trials typically use one-sided alpha = 0.05 per test (90% CI) for PK bioequivalence or 0.025 (95% CI) for therapeutic equivalence.'
      );
      warningsZh.add(
        '等效检验（TOST）提示：药物生物等效性（PK BE）通常采用单侧 α = 0.05（90% 置信区间），临床疗效等效通常采用 α = 0.025（95% 置信区间）。'
      );
    }
    if (sided === 'one_sided' && hyp === 'inequality' && alpha > 0.0251) {
      warningsEn.add(
        'One-sided inequality test with alpha > 0.025 detected. Regulatory confirmatory trials generally expect one-sided alpha = 0.025.'
      );
      warningsZh.add(
        '单侧差异性检验水准 α > 0.025：确证性临床试验采用单侧检验时，监管机构通常要求 α = 0.025。'
      );
    }

    if (procedure.directSampleSize && activeTarget === 'sample_size') {
      const evalRes = procedure.directSampleSize(params);
      rows.push({
        id: `row-${idx + 1}`,
        n1: evalRes.n1,
        n2: evalRes.n2,
        totalN: evalRes.totalN,
        dropoutRate,
        dropoutAdjustedN: computeDropoutAdjustedN(
          evalRes.n1,
          evalRes.n2,
          evalRes.totalN,
          dropoutRate
        ),
        achievedPower: evalRes.power,
        targetPower:
          params.confidenceLevel !== undefined
            ? Number(params.confidenceLevel)
            : targetPower,
        alpha:
          params.confidenceLevel !== undefined
            ? Number((1 - Number(params.confidenceLevel)).toFixed(4))
            : alpha,
        effectSize: evalRes.effectSize,
        effectLabelEn: evalRes.effectLabelEn,
        effectLabelZh: evalRes.effectLabelZh,
        params,
        extraMetrics: evalRes.extraMetrics,
      });
      return;
    }

    if (activeTarget === 'sample_size') {
      const solvedN1 = solveDiscreteSampleSize(procedure, targetPower, params);
      const evalRes = procedure.evaluatePower(solvedN1, params);
      if (evalRes.totalN < 24 && String(params.testMethod ?? '').includes('z')) {
        warningsEn.add(
          'Small total sample size (N < 24) with asymptotic Z approximation: consider comparing against exact or t-distribution / likelihood score methods.'
        );
        warningsZh.add(
          '小样本提示（N < 24）：当前使用渐近正态 Z 近似，建议对比精确分布法（Exact）或似然得分法（Farrington-Manning Score）。'
        );
      }
      rows.push({
        id: `row-${idx + 1}`,
        n1: evalRes.n1,
        n2: evalRes.n2,
        totalN: evalRes.totalN,
        dropoutRate,
        dropoutAdjustedN: computeDropoutAdjustedN(
          evalRes.n1,
          evalRes.n2,
          evalRes.totalN,
          dropoutRate
        ),
        achievedPower: evalRes.power,
        targetPower,
        alpha,
        effectSize: evalRes.effectSize,
        effectLabelEn: evalRes.effectLabelEn,
        effectLabelZh: evalRes.effectLabelZh,
        params,
        extraMetrics: evalRes.extraMetrics,
      });
    } else if (activeTarget === 'power') {
      const inputN1 = Math.max(
        procedure.minN1 ?? 2,
        Math.round(Number(params.n1 ?? 50))
      );
      const evalRes = procedure.evaluatePower(inputN1, params);
      rows.push({
        id: `row-${idx + 1}`,
        n1: evalRes.n1,
        n2: evalRes.n2,
        totalN: evalRes.totalN,
        dropoutRate,
        dropoutAdjustedN: computeDropoutAdjustedN(
          evalRes.n1,
          evalRes.n2,
          evalRes.totalN,
          dropoutRate
        ),
        achievedPower: evalRes.power,
        targetPower: evalRes.power,
        alpha,
        effectSize: evalRes.effectSize,
        effectLabelEn: evalRes.effectLabelEn,
        effectLabelZh: evalRes.effectLabelZh,
        params,
        extraMetrics: evalRes.extraMetrics,
      });
    } else if (activeTarget === 'effect_size' && procedure.effectParamKey) {
      const inputN1 = Math.max(
        procedure.minN1 ?? 2,
        Math.round(Number(params.n1 ?? 50))
      );
      const effKey = procedure.effectParamKey;
      const [lo, hi] = procedure.effectSearchBounds
        ? procedure.effectSearchBounds(params)
        : [1e-4, 100];
      const solvedEff = brentRoot(
        (val) =>
          procedure.evaluatePower(inputN1, { ...params, [effKey]: val }).power -
          targetPower,
        lo,
        hi
      );
      const solvedParams = { ...params, [effKey]: Number(solvedEff.toPrecision(6)) };
      const evalRes = procedure.evaluatePower(inputN1, solvedParams);
      rows.push({
        id: `row-${idx + 1}`,
        n1: evalRes.n1,
        n2: evalRes.n2,
        totalN: evalRes.totalN,
        dropoutRate,
        dropoutAdjustedN: computeDropoutAdjustedN(
          evalRes.n1,
          evalRes.n2,
          evalRes.totalN,
          dropoutRate
        ),
        achievedPower: evalRes.power,
        targetPower,
        alpha,
        effectSize: evalRes.effectSize,
        effectLabelEn: evalRes.effectLabelEn,
        effectLabelZh: evalRes.effectLabelZh,
        params: solvedParams,
        extraMetrics: evalRes.extraMetrics,
      });
    }
  });

  // Build Power Curves (up to 6 representative series for clear visual comparison)
  const curves: PowerCurveSeries[] = [];
  if (!procedure.directSampleSize) {
    const sampleRows = rows.slice(0, 6);
    sampleRows.forEach((row, idx) => {
      const minN = Math.max(2, procedure.minN1 ?? 3);
      const anchorN1 = Math.max(minN + 4, row.n1);
      const maxN1 = Math.max(minN + 20, Math.ceil(anchorN1 * 1.65));
      const startN1 = Math.max(minN, Math.floor(anchorN1 * 0.2));
      const steps = 28;
      const points: PowerCurvePoint[] = [];
      const seen = new Set<number>();

      for (let s = 0; s <= steps; s++) {
        const candN1 = Math.max(
          minN,
          Math.round(startN1 + ((maxN1 - startN1) * s) / steps)
        );
        if (seen.has(candN1)) continue;
        seen.add(candN1);
        const ev = procedure.evaluatePower(candN1, row.params);
        points.push({
          n: ev.totalN,
          power: Number(Math.min(1, Math.max(0, ev.power)).toFixed(5)),
        });
      }
      // Guarantee exact solved point is included
      if (!points.some((pt) => pt.n === row.totalN)) {
        points.push({
          n: row.totalN,
          power: Number(row.achievedPower.toFixed(5)),
        });
        points.sort((a, b) => a.n - b.n);
      }

      curves.push({
        id: `series-${idx + 1}`,
        label: `#${idx + 1} (${row.effectLabelEn}=${Number(row.effectSize).toPrecision(4)}, α=${row.alpha})`,
        points,
      });
    });
  }

  return {
    procedureId: procedure.id,
    solveTarget: activeTarget,
    rows,
    curves,
    warningsEn: Array.from(warningsEn),
    warningsZh: Array.from(warningsZh),
    elapsedMs: Number((performance.now() - t0).toFixed(2)),
  };
}
