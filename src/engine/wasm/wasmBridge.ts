import {
  chiSquareQuantile,
  DeterministicRng,
  normalCdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';

export interface WasmKernelExports {
  wasm_normal_cdf: (z: number) => number;
  wasm_simulate_welch_power: (
    n1: number,
    n2: number,
    diff: number,
    sd1: number,
    sd2: number,
    margin: number,
    zCrit: number,
    twoSided: number,
    sims: number,
    seed: bigint
  ) => number;
  wasm_simulate_normality_power?: (
    n: number,
    distCode: number,
    distParam: number,
    chi2Crit: number,
    sims: number,
    seed: bigint
  ) => number;
  wasm_simulate_rnaseq_nb_power?: (
    n1: number,
    n2: number,
    depth: number,
    foldChange: number,
    cv1: number,
    cv2: number,
    zCrit: number,
    sims: number,
    seed: bigint
  ) => number;
}

let wasmExports: WasmKernelExports | null = null;
let loadAttempted = false;

/** Initialize the compiled Rust WebAssembly statistical accelerator directly from raw bytes (Node.js MCP / CLI) */
export async function initWasmKernelFromBytes(bytes: BufferSource): Promise<boolean> {
  if (wasmExports) return true;
  if (typeof WebAssembly === 'undefined') return false;
  try {
    const { instance } = await WebAssembly.instantiate(bytes, {});
    wasmExports = instance.exports as unknown as WasmKernelExports;
    loadAttempted = true;
    return true;
  } catch {
    return false;
  }
}

/** Asynchronously initialize the compiled Rust WebAssembly statistical accelerator in browser */
export async function initWasmKernel(): Promise<boolean> {
  if (wasmExports) return true;
  if (loadAttempted || typeof window === 'undefined' || typeof WebAssembly === 'undefined') {
    return false;
  }
  loadAttempted = true;
  try {
    const baseUrl =
      (import.meta as unknown as { env?: { BASE_URL?: string } }).env?.BASE_URL ?? './';
    const wasmUrl = `${baseUrl}pareto_kernel.wasm`;
    const resp = await fetch(wasmUrl);
    if (!resp.ok) return false;
    const bytes = await resp.arrayBuffer();
    return initWasmKernelFromBytes(bytes);
  } catch {
    return false;
  }
}

export function isWasmAccelerated(): boolean {
  return wasmExports !== null;
}

/** Execute Monte Carlo Welch Two-Sample Simulation using Rust WASM when loaded, or deterministic TS fallback */
export function simulateWelchPower(params: {
  n1: number;
  n2: number;
  diff: number;
  sd1: number;
  sd2: number;
  margin?: number;
  alpha: number;
  twoSided: boolean;
  sims?: number;
  seed?: number;
}): number {
  const {
    n1,
    n2,
    diff,
    sd1,
    sd2,
    margin = 0,
    alpha,
    twoSided,
    sims = 5000,
    seed = 20261230,
  } = params;
  const v1 = (sd1 * sd1) / n1;
  const v2 = (sd2 * sd2) / n2;
  const df =
    ((v1 + v2) * (v1 + v2)) /
    ((v1 * v1) / Math.max(1, n1 - 1) + (v2 * v2) / Math.max(1, n2 - 1));
  const tCrit = studentTQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha, df);

  if (wasmExports) {
    return wasmExports.wasm_simulate_welch_power(
      n1,
      n2,
      diff,
      sd1,
      sd2,
      margin,
      tCrit,
      twoSided ? 1 : 0,
      sims,
      BigInt(seed)
    );
  }

  const rng = new DeterministicRng(seed);
  let hits = 0;
  for (let s = 0; s < sims; s++) {
    let sum1 = 0;
    let sq1 = 0;
    for (let i = 0; i < n1; i++) {
      const x = rng.nextNormal(diff, sd1);
      sum1 += x;
      sq1 += x * x;
    }
    const m1 = sum1 / n1;
    const var1 = Math.max(1e-18, (sq1 - n1 * m1 * m1) / (n1 - 1));

    let sum2 = 0;
    let sq2 = 0;
    for (let j = 0; j < n2; j++) {
      const y = rng.nextNormal(0, sd2);
      sum2 += y;
      sq2 += y * y;
    }
    const m2 = sum2 / n2;
    const var2 = Math.max(1e-18, (sq2 - n2 * m2 * m2) / (n2 - 1));

    const tStat = (m1 - m2 - margin) / Math.sqrt(var1 / n1 + var2 / n2);
    if (twoSided ? Math.abs(tStat) >= tCrit : tStat >= tCrit) {
      hits++;
    }
  }
  return hits / sims;
}

/**
 * Deterministic Monte Carlo Omnibus Normality Test Power (Jarque-Bera Skewness-Kurtosis)
 * Accelerated via Rust WebAssembly in browser, with identical deterministic TS fallback in Node/CI.
 */
export function simulateNormalityTestPower(params: {
  n: number;
  distribution: 'lognormal' | 'exponential' | 'uniform' | 'student_t';
  distParam: number;
  alpha: number;
  sims?: number;
  seed?: number;
}): number {
  const { n, distribution, distParam, alpha, sims = 1200, seed = 20261230 } = params;
  if (n < 6) return 0;

  // Finite-sample adjusted df=2 chi-square critical value for Jarque-Bera
  const baseCrit = chiSquareQuantile(1 - alpha, 2);
  // Small-sample finite variance correction factor (Thadewald & Büning 2007)
  const crit = baseCrit * (1 - 2.2 / Math.max(8, n));

  const distCode =
    distribution === 'lognormal'
      ? 1
      : distribution === 'exponential'
        ? 2
        : distribution === 'uniform'
          ? 3
          : 4;

  if (wasmExports?.wasm_simulate_normality_power) {
    return wasmExports.wasm_simulate_normality_power(
      n,
      distCode,
      distParam,
      crit,
      sims,
      BigInt(seed)
    );
  }

  const rng = new DeterministicRng(seed);
  const buf = new Float64Array(n);
  let hits = 0;

  for (let s = 0; s < sims; s++) {
    let sum = 0;
    for (let i = 0; i < n; i++) {
      let val: number;
      if (distCode === 1) {
        val = Math.exp(distParam * rng.nextNormal());
      } else if (distCode === 2) {
        val = rng.nextExponential(1);
      } else if (distCode === 3) {
        val = rng.nextUniform();
      } else {
        const df = Math.max(2, Math.round(distParam));
        let chi = 0;
        for (let k = 0; k < df; k++) {
          const z = rng.nextNormal();
          chi += z * z;
        }
        val = rng.nextNormal() / Math.max(1e-9, Math.sqrt(chi / df));
      }
      buf[i] = val;
      sum += val;
    }
    const mean = sum / n;
    let m2 = 0;
    let m3 = 0;
    let m4 = 0;
    for (let i = 0; i < n; i++) {
      const d = buf[i] - mean;
      const d2 = d * d;
      m2 += d2;
      m3 += d2 * d;
      m4 += d2 * d2;
    }
    m2 /= n;
    m3 /= n;
    m4 /= n;
    if (m2 > 1e-20) {
      const skew = m3 / Math.pow(m2, 1.5);
      const kurt = m4 / (m2 * m2) - 3;
      const jb = (n / 6) * (skew * skew + 0.25 * kurt * kurt);
      if (jb >= crit) hits++;
    }
  }
  return hits / sims;
}

/**
 * Deterministic Gamma-Poisson Negative Binomial RNA-Seq Differential Expression Monte Carlo Simulator
 * Accelerated via Rust WebAssembly in browser (`wasm_simulate_rnaseq_nb_power`), with deterministic TS fallback.
 */
export function simulateRnaSeqNbPower(params: {
  n1: number;
  n2: number;
  depth: number;
  foldChange: number;
  cv1: number;
  cv2?: number;
  alpha: number;
  sims?: number;
  seed?: number;
}): number {
  const {
    n1,
    n2,
    depth,
    foldChange,
    cv1,
    cv2 = cv1,
    alpha,
    sims = 10000,
    seed = 20261230,
  } = params;
  if (n1 < 2 || n2 < 2 || depth <= 0 || foldChange <= 0 || sims <= 0) return 0;

  const clampedAlpha = Math.min(0.5, Math.max(1e-12, alpha));
  const zCrit = normalQuantile(1 - clampedAlpha / 2);

  if (wasmExports?.wasm_simulate_rnaseq_nb_power) {
    return wasmExports.wasm_simulate_rnaseq_nb_power(
      n1,
      n2,
      depth,
      foldChange,
      cv1,
      cv2,
      zCrit,
      sims,
      BigInt(seed)
    );
  }

  const rng = new DeterministicRng(seed);
  const mu1 = depth;
  const mu2 = depth * foldChange;
  const phi1 = cv1 * cv1;
  const phi2 = cv2 * cv2;
  let hits = 0;

  for (let s = 0; s < sims; s++) {
    let sum1 = 0;
    for (let i = 0; i < n1; i++) {
      sum1 += rng.nextNegativeBinomial(mu1, cv1);
    }
    let sum2 = 0;
    for (let j = 0; j < n2; j++) {
      sum2 += rng.nextNegativeBinomial(mu2, cv2);
    }
    const m1 = (sum1 + 0.5) / n1;
    const m2 = (sum2 + 0.5) / n2;
    const pooledMu = (n1 * m1 + n2 * m2) / (n1 + n2);
    const se = Math.sqrt((1 / pooledMu + phi1) / n1 + (1 / pooledMu + phi2) / n2);
    if (se > 1e-12) {
      const zStat = Math.abs(Math.log(m2 / m1)) / se;
      if (zStat >= zCrit) hits++;
    }
  }

  return hits / sims;
}

export function fastNormalCdf(z: number): number {
  return wasmExports ? wasmExports.wasm_normal_cdf(z) : normalCdf(z);
}
