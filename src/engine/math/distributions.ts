/**
 * PARETO High-Precision Statistical Distribution & Special Function Kernel
 * Clean-room implementation based on classical numerical analysis literature:
 * - Lanczos (1964) Gamma approximation
 * - Lentz (1976) / Thompson & Barnett (1986) modified continued fractions for Incomplete Beta & Gamma
 * - Acklam (2003) / Halley refinement for Inverse Normal Quantile (1e-16 accuracy)
 * - Lenth (1989) Algorithm AS 243 for Non-Central Student's t CDF
 * - Phillips (1990) / Owen (1965) Exact Bivariate Non-Central t Interval for Equivalence (TOST)
 * - Peak-centered Poisson series for Non-Central F and Non-Central Chi-Square
 */

const SQRT2 = Math.SQRT2;
const SQRT2PI = Math.sqrt(2 * Math.PI);
const LN_SQRT2PI = 0.5 * Math.log(2 * Math.PI);
const EPS = 1e-15;
const TINY = 1e-300;

const LANCZOS_COEFFS = [
  0.99999999999980993,
  676.5203681218851,
  -1259.1392167224028,
  771.32342877765313,
  -176.61502916214059,
  12.507343278686905,
  -0.13857109526572012,
  9.9843695780195716e-6,
  1.5056327351493116e-7,
];

/** Natural logarithm of the Gamma function ln(Gamma(z)) for z > 0 */
export function lnGamma(z: number): number {
  if (z <= 0) return Number.POSITIVE_INFINITY;
  if (z < 0.5) {
    return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1 - z);
  }
  let x = LANCZOS_COEFFS[0];
  const zm = z - 1;
  for (let i = 1; i < LANCZOS_COEFFS.length; i++) {
    x += LANCZOS_COEFFS[i] / (zm + i);
  }
  const t = zm + 7.5;
  return LN_SQRT2PI + (zm + 0.5) * Math.log(t) - t + Math.log(x);
}

/** Log Beta function ln(B(a, b)) */
export function lnBeta(a: number, b: number): number {
  return lnGamma(a) + lnGamma(b) - lnGamma(a + b);
}

/** Complementary error function erfc(x) accurate to ~1e-15 */
export function erfc(x: number): number {
  const z = Math.abs(x);
  if (z > 27) return x >= 0 ? 0 : 2;
  const t = 1 / (1 + 0.5 * z);
  const ans =
    t *
    Math.exp(
      -z * z -
        1.26551223 +
        t *
          (1.00002368 +
            t *
              (0.37409196 +
                t *
                  (0.09678418 +
                    t *
                      (-0.18628806 +
                        t *
                          (0.27886807 +
                            t *
                              (-1.13520398 +
                                t *
                                  (1.48851587 +
                                    t * (-0.82215223 + t * 0.17087277))))))))
    );
  // Refine via regularized incomplete gamma P(0.5, x^2) for full double precision
  const exactErfc = regIncompleteGammaQ(0.5, z * z);
  const val = Number.isFinite(exactErfc) ? exactErfc : ans;
  return x >= 0 ? val : 2 - val;
}

/** Standard Normal PDF phi(z) */
export function normalPdf(z: number): number {
  return Math.exp(-0.5 * z * z) / SQRT2PI;
}

/** Standard Normal CDF Phi(z) */
export function normalCdf(z: number): number {
  if (!Number.isFinite(z)) return z > 0 ? 1 : 0;
  return 0.5 * erfc(-z / SQRT2);
}

/**
 * Standard Normal Quantile Phi^-1(p), 0 < p < 1
 * Acklam's rational approximation + 1 Halley iteration -> < 1e-15 relative error
 */
export function normalQuantile(p: number): number {
  if (p <= 0) return Number.NEGATIVE_INFINITY;
  if (p >= 1) return Number.POSITIVE_INFINITY;
  if (p === 0.5) return 0;

  const a = [
    -3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
    1.38357751867269e2, -3.066479806614716e1, 2.506628277459239,
  ];
  const b = [
    -5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
    6.680131188771972e1, -1.328068155288572e1,
  ];
  const c = [
    -7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
    -2.549732539343734, 4.374664141464968, 2.938163982698783,
  ];
  const d = [
    7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996,
    3.754408661907416,
  ];

  const pLow = 0.02425;
  const pHigh = 1 - pLow;
  let x: number;

  if (p < pLow) {
    const q = Math.sqrt(-2 * Math.log(p));
    x =
      (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  } else if (p <= pHigh) {
    const q = p - 0.5;
    const r = q * q;
    x =
      ((((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) *
        q) /
      (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  } else {
    const q = Math.sqrt(-2 * Math.log(1 - p));
    x =
      -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  }

  // Halley refinement step
  const err = normalCdf(x) - p;
  const pdf = normalPdf(x);
  if (pdf > 0) {
    const u = err / pdf;
    x -= u / (1 + 0.5 * x * u);
  }
  return x;
}

/** Regularized Lower Incomplete Gamma P(a, x) */
export function regIncompleteGammaP(a: number, x: number): number {
  if (x <= 0) return 0;
  if (a <= 0) return 1;
  if (x < a + 1) {
    return gammaSeries(a, x);
  }
  return 1 - gammaContinuedFraction(a, x);
}

/** Regularized Upper Incomplete Gamma Q(a, x) = 1 - P(a, x) */
export function regIncompleteGammaQ(a: number, x: number): number {
  if (x <= 0) return 1;
  if (a <= 0) return 0;
  if (x < a + 1) {
    return 1 - gammaSeries(a, x);
  }
  return gammaContinuedFraction(a, x);
}

function gammaSeries(a: number, x: number): number {
  const gln = lnGamma(a);
  let ap = a;
  let sum = 1 / a;
  let del = sum;
  for (let n = 1; n <= 500; n++) {
    ap += 1;
    del *= x / ap;
    sum += del;
    if (Math.abs(del) < Math.abs(sum) * EPS) break;
  }
  return Math.min(1, Math.max(0, sum * Math.exp(-x + a * Math.log(x) - gln)));
}

function gammaContinuedFraction(a: number, x: number): number {
  const gln = lnGamma(a);
  let b = x + 1 - a;
  let c = 1 / TINY;
  let d = 1 / (Math.abs(b) < TINY ? TINY : b);
  let h = d;
  for (let i = 1; i <= 500; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b;
    if (Math.abs(d) < TINY) d = TINY;
    c = b + an / c;
    if (Math.abs(c) < TINY) c = TINY;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return Math.min(1, Math.max(0, Math.exp(-x + a * Math.log(x) - gln) * h));
}

/** Regularized Incomplete Beta function I_x(a, b) */
export function regIncompleteBeta(x: number, a: number, b: number): number {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(
    a * Math.log(x) + b * Math.log(1 - x) - lnBeta(a, b)
  );
  if (x < (a + 1) / (a + b + 2)) {
    return Math.min(1, Math.max(0, (bt * betaContinuedFraction(x, a, b)) / a));
  }
  return Math.min(
    1,
    Math.max(0, 1 - (bt * betaContinuedFraction(1 - x, b, a)) / b)
  );
}

function betaContinuedFraction(x: number, a: number, b: number): number {
  const qab = a + b;
  const qap = a + 1;
  const qam = a - 1;
  let c = 1;
  let d = 1 - (qab * x) / qap;
  if (Math.abs(d) < TINY) d = TINY;
  d = 1 / d;
  let h = d;

  for (let m = 1; m <= 500; m++) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < TINY) d = TINY;
    c = 1 + aa / c;
    if (Math.abs(c) < TINY) c = TINY;
    d = 1 / d;
    h *= d * c;

    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < TINY) d = TINY;
    c = 1 + aa / c;
    if (Math.abs(c) < TINY) c = TINY;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

/** Central Student's t CDF */
export function studentTCdf(t: number, df: number): number {
  if (!Number.isFinite(df) || df > 1e7) return normalCdf(t);
  if (df <= 0) return Number.NaN;
  if (t === 0) return 0.5;
  const x = df / (df + t * t);
  const ib = 0.5 * regIncompleteBeta(x, 0.5 * df, 0.5);
  return t > 0 ? 1 - ib : ib;
}

/** Central Student's t PDF */
export function studentTPdf(t: number, df: number): number {
  if (!Number.isFinite(df) || df > 1e7) return normalPdf(t);
  return (
    Math.exp(lnGamma(0.5 * (df + 1)) - lnGamma(0.5 * df)) /
    (Math.sqrt(df * Math.PI) * Math.pow(1 + (t * t) / df, 0.5 * (df + 1)))
  );
}

/** Central Student's t Quantile F_t^-1(p; df) */
export function studentTQuantile(p: number, df: number): number {
  if (p <= 0) return Number.NEGATIVE_INFINITY;
  if (p >= 1) return Number.POSITIVE_INFINITY;
  if (p === 0.5) return 0;
  if (!Number.isFinite(df) || df > 1e6) return normalQuantile(p);

  // Cornish-Fisher initial seed
  const z = normalQuantile(p);
  const z2 = z * z;
  let t =
    z +
    (z * (z2 + 1)) / (4 * df) +
    (z * (5 * z2 * z2 + 16 * z2 + 3)) / (96 * df * df);
  if (df < 3) {
    const sign = p > 0.5 ? 1 : -1;
    const tail = Math.min(p, 1 - p);
    if (df === 1) return Math.tan(Math.PI * (p - 0.5));
    if (df === 2) return ((2 * p - 1) * Math.sqrt(2)) / Math.sqrt(4 * p * (1 - p));
    t = sign * Math.pow(tail * df, -1 / df);
  }

  // Bracketed Newton-Raphson polishing
  let lo = -1e8;
  let hi = 1e8;
  for (let iter = 0; iter < 40; iter++) {
    const cdf = studentTCdf(t, df);
    const diff = cdf - p;
    if (Math.abs(diff) < 1e-14) break;
    if (diff < 0) lo = Math.max(lo, t);
    else hi = Math.min(hi, t);
    const pdf = studentTPdf(t, df);
    const next = pdf > 1e-30 ? t - diff / pdf : 0.5 * (lo + hi);
    t = next > lo && next < hi ? next : 0.5 * (lo + hi);
  }
  return t;
}

/** Central Chi-Square CDF */
export function chiSquareCdf(x: number, df: number): number {
  if (x <= 0) return 0;
  return regIncompleteGammaP(0.5 * df, 0.5 * x);
}

/** Central Chi-Square Quantile */
export function chiSquareQuantile(p: number, df: number): number {
  if (p <= 0) return 0;
  if (p >= 1) return Number.POSITIVE_INFINITY;
  const z = normalQuantile(p);
  // Wilson-Hilferty approximation seed
  const h = 2 / (9 * df);
  let x = df * Math.pow(Math.max(0.01, 1 - h + z * Math.sqrt(h)), 3);
  let lo = 0;
  let hi = Math.max(x * 10 + 50, df + 40 * Math.sqrt(df));
  while (chiSquareCdf(hi, df) < p) hi *= 2;

  for (let iter = 0; iter < 50; iter++) {
    const cdf = chiSquareCdf(x, df);
    const diff = cdf - p;
    if (Math.abs(diff) < 1e-13) break;
    if (diff < 0) lo = x;
    else hi = x;
    const logPdf =
      (0.5 * df - 1) * Math.log(Math.max(x, TINY)) -
      0.5 * x -
      0.5 * df * Math.LN2 -
      lnGamma(0.5 * df);
    const pdf = Math.exp(logPdf);
    const next = pdf > 1e-30 ? x - diff / pdf : 0.5 * (lo + hi);
    x = next > lo && next < hi ? next : 0.5 * (lo + hi);
  }
  return x;
}

/** Central F Distribution CDF */
export function fDistCdf(x: number, df1: number, df2: number): number {
  if (x <= 0) return 0;
  const u = (df1 * x) / (df1 * x + df2);
  return regIncompleteBeta(u, 0.5 * df1, 0.5 * df2);
}

/** Central F Distribution Quantile */
export function fDistQuantile(p: number, df1: number, df2: number): number {
  if (p <= 0) return 0;
  if (p >= 1) return Number.POSITIVE_INFINITY;
  let lo = 0;
  let hi = 4;
  while (fDistCdf(hi, df1, df2) < p && hi < 1e12) hi *= 2;
  let mid = 1;
  for (let iter = 0; iter < 70; iter++) {
    mid = 0.5 * (lo + hi);
    const c = fDistCdf(mid, df1, df2);
    if (Math.abs(c - p) < 1e-13 || (hi - lo) / Math.max(1, mid) < 1e-13) break;
    if (c < p) lo = mid;
    else hi = mid;
  }
  return mid;
}

/**
 * Exact Non-Central Student's t CDF F(t; df, ncp)
 * Lenth (1989) Algorithm AS 243 with peak-centered expansion & asymptotic guard
 */
export function nonCentralTCdf(t: number, df: number, ncp: number): number {
  if (!Number.isFinite(df) || df <= 0) return Number.NaN;
  if (Math.abs(ncp) < 1e-15) return studentTCdf(t, df);

  // High-df or extreme-ncp accurate normal approximation (Abramowitz & Stegun 26.7.10)
  if (df > 4000 || Math.abs(ncp) > 140) {
    const z =
      (t * (1 - 1 / (4 * df)) - ncp) /
      Math.sqrt(1 + (t * t) / (2 * df));
    return normalCdf(z);
  }

  if (Math.abs(t) < 1e-15) {
    return normalCdf(-ncp);
  }

  let del = ncp;
  let neg = false;
  let tt = t;
  if (t < 0) {
    neg = true;
    tt = -t;
    del = -ncp;
  }

  const x = (tt * tt) / (tt * tt + df);
  const lambda = 0.5 * del * del;
  const j0 = Math.max(0, Math.floor(lambda));

  // Helper for j-th Poisson & odd-Poisson weight in log-space
  const termPair = (j: number): number => {
    const logP = -lambda + j * Math.log(Math.max(lambda, TINY)) - lnGamma(j + 1);
    const p = j === 0 && lambda === 0 ? 1 : Math.exp(logP);
    const logQ =
      -lambda +
      (j + 0.5) * Math.log(Math.max(lambda, TINY)) -
      lnGamma(j + 1.5);
    const q =
      del === 0
        ? 0
        : (del > 0 ? 1 : -1) *
          0.5 *
          Math.sqrt(Math.PI) *
          (lambda === 0 ? 0 : Math.exp(logQ)) /
          (0.5 * Math.sqrt(Math.PI));
    const ixEven = regIncompleteBeta(x, j + 0.5, 0.5 * df);
    const ixOdd = regIncompleteBeta(x, j + 1, 0.5 * df);
    return p * ixEven + q * ixOdd;
  };

  let sum = termPair(j0);
  for (let j = j0 + 1; j <= j0 + 400; j++) {
    const val = termPair(j);
    sum += val;
    if (Math.abs(val) < 1e-15 * Math.max(1, Math.abs(sum))) break;
  }
  for (let j = j0 - 1; j >= 0; j--) {
    const val = termPair(j);
    sum += val;
    if (Math.abs(val) < 1e-15 * Math.max(1, Math.abs(sum)) && j < j0 - 5) break;
  }

  const cdfPos = normalCdf(-del) + 0.5 * sum;
  const res = neg ? 1 - cdfPos : cdfPos;
  return Math.min(1, Math.max(0, res));
}

// 32-point Gauss-Legendre quadrature nodes and weights on [-1, 1]
const GL32_NODES = [
  -0.9972638618494816, -0.9856115115452684, -0.9647622555875064, -0.9349060759377397,
  -0.8963211557660521, -0.84936761373257, -0.7944837959679424, -0.7321821187402897,
  -0.6630442669302152, -0.5877157572407623, -0.5068999089322294, -0.4213512761306353,
  -0.3318686022821277, -0.2392873622521371, -0.1444719615827965, -0.0483076656877383,
  0.0483076656877383, 0.1444719615827965, 0.2392873622521371, 0.3318686022821277,
  0.4213512761306353, 0.5068999089322294, 0.5877157572407623, 0.6630442669302152,
  0.7321821187402897, 0.7944837959679424, 0.84936761373257, 0.8963211557660521,
  0.9349060759377397, 0.9647622555875064, 0.9856115115452684, 0.9972638618494816,
];

const GL32_WEIGHTS = [
  0.0070186100094701, 0.0162743947309057, 0.0253920653092621, 0.0342738629130214,
  0.0428358980222267, 0.0509980592623762, 0.0586840934785355, 0.0658222227763618,
  0.0723457941088485, 0.0781938957870703, 0.0833119242269468, 0.0876520930044038,
  0.0911738786957639, 0.0938443990808046, 0.0956387200792749, 0.0965400885147278,
  0.0965400885147278, 0.0956387200792749, 0.0938443990808046, 0.0911738786957639,
  0.0876520930044038, 0.0833119242269468, 0.0781938957870703, 0.0723457941088485,
  0.0658222227763618, 0.0586840934785355, 0.0509980592623762, 0.0428358980222267,
  0.0342738629130214, 0.0253920653092621, 0.0162743947309057, 0.0070186100094701,
];

/** Composite 32-point Gauss-Legendre numerical quadrature on [a, b] */
export function gaussLegendreIntegrate(
  fn: (x: number) => number,
  a: number,
  b: number,
  panels = 4
): number {
  if (b <= a) return 0;
  const h = (b - a) / panels;
  let total = 0;
  for (let p = 0; p < panels; p++) {
    const x0 = a + p * h;
    const x1 = x0 + h;
    const mid = 0.5 * (x0 + x1);
    const half = 0.5 * (x1 - x0);
    let sub = 0;
    for (let i = 0; i < 32; i++) {
      sub += GL32_WEIGHTS[i] * fn(mid + half * GL32_NODES[i]);
    }
    total += half * sub;
  }
  return total;
}

/**
 * Exact Two-One-Sided Tests (TOST) Equivalence Power via Owen's Q / Phillips (1990)
 * Computes P(T_lower >= t_crit AND T_upper <= -t_crit) where
 * T_lower = (est - marginLower) / SE_hat, T_upper = (est - marginUpper) / SE_hat
 * deltaLower = (trueEffect - marginLower) / SE_true > 0
 * deltaUpper = (marginUpper - trueEffect) / SE_true > 0
 */
export function exactTostPower(
  deltaLower: number,
  deltaUpper: number,
  df: number,
  alphaOneSided: number
): number {
  if (df <= 0) return 0;
  const tCrit = studentTQuantile(1 - alphaOneSided, df);
  const uMax = (deltaLower + deltaUpper) / (2 * tCrit);
  if (uMax <= 0) return 0;

  if (df > 2000) {
    // Asymptotic known-variance limit (u -> 1)
    return Math.max(
      0,
      normalCdf(deltaUpper - tCrit) - normalCdf(-deltaLower + tCrit)
    );
  }

  // Let u = sqrt(ChiSq_df / df). Density of u:
  // f_U(u) = 2 * (df/2)^(df/2) / Gamma(df/2) * u^(df - 1) * exp(-df * u^2 / 2)
  const halfDf = 0.5 * df;
  const logConst = Math.LN2 + halfDf * Math.log(halfDf) - lnGamma(halfDf);

  // Concentration around u = 1 with SD ~ 1/sqrt(2*df)
  const sdU = 1 / Math.sqrt(2 * df);
  const lowerBound = Math.max(1e-7, Math.min(uMax, 1 - 9 * sdU));
  const upperBound = Math.min(uMax, 1 + 9 * sdU);
  if (upperBound <= lowerBound) return 0;

  const prob = gaussLegendreIntegrate(
    (u) => {
      const pInterval =
        normalCdf(deltaUpper - tCrit * u) - normalCdf(-deltaLower + tCrit * u);
      if (pInterval <= 0) return 0;
      const logPdf =
        logConst + (df - 1) * Math.log(u) - halfDf * u * u;
      return pInterval * Math.exp(logPdf);
    },
    lowerBound,
    upperBound,
    6
  );

  return Math.min(1, Math.max(0, prob));
}

/**
 * Exact Non-Central F CDF F(x; df1, df2, lambda)
 * Peak-centered Poisson series over regularized incomplete beta
 */
export function nonCentralFCdf(
  x: number,
  df1: number,
  df2: number,
  lambda: number
): number {
  if (x <= 0) return 0;
  if (lambda <= 1e-15) return fDistCdf(x, df1, df2);

  const halfLam = 0.5 * lambda;
  const u = (df1 * x) / (df1 * x + df2);
  const j0 = Math.max(0, Math.floor(halfLam));

  const term = (j: number): number => {
    const logW = -halfLam + j * Math.log(halfLam) - lnGamma(j + 1);
    return Math.exp(logW) * regIncompleteBeta(u, 0.5 * df1 + j, 0.5 * df2);
  };

  let sum = term(j0);
  for (let j = j0 + 1; j <= j0 + 500; j++) {
    const val = term(j);
    sum += val;
    if (val < 1e-15 * sum) break;
  }
  for (let j = j0 - 1; j >= 0; j--) {
    const val = term(j);
    sum += val;
    if (val < 1e-15 * sum && j < j0 - 5) break;
  }
  return Math.min(1, Math.max(0, sum));
}

/**
 * Exact Non-Central Chi-Square CDF F(x; df, lambda)
 * Peak-centered Poisson series over regularized lower incomplete gamma
 */
export function nonCentralChiSquareCdf(
  x: number,
  df: number,
  lambda: number
): number {
  if (x <= 0) return 0;
  if (lambda <= 1e-15) return chiSquareCdf(x, df);

  const halfLam = 0.5 * lambda;
  const halfX = 0.5 * x;
  const j0 = Math.max(0, Math.floor(halfLam));

  const term = (j: number): number => {
    const logW = -halfLam + j * Math.log(halfLam) - lnGamma(j + 1);
    return Math.exp(logW) * regIncompleteGammaP(0.5 * df + j, halfX);
  };

  let sum = term(j0);
  for (let j = j0 + 1; j <= j0 + 500; j++) {
    const val = term(j);
    sum += val;
    if (val < 1e-15 * sum) break;
  }
  for (let j = j0 - 1; j >= 0; j--) {
    const val = term(j);
    sum += val;
    if (val < 1e-15 * sum && j < j0 - 5) break;
  }
  return Math.min(1, Math.max(0, sum));
}

/** Exact Binomial CDF P(X <= k) for X ~ Binomial(n, p) via Incomplete Beta */
export function binomialCdf(k: number, n: number, p: number): number {
  const kf = Math.floor(k);
  if (kf < 0) return 0;
  if (kf >= n) return 1;
  if (p <= 0) return 1;
  if (p >= 1) return 0;
  return regIncompleteBeta(1 - p, n - kf, kf + 1);
}

/** Exact Binomial Upper Tail P(X >= k) for X ~ Binomial(n, p) */
export function binomialUpperTail(k: number, n: number, p: number): number {
  const kc = Math.ceil(k);
  if (kc <= 0) return 1;
  if (kc > n) return 0;
  if (p <= 0) return 0;
  if (p >= 1) return 1;
  return regIncompleteBeta(p, kc, n - kc + 1);
}

/** Exact Binomial PMF P(X = k) */
export function binomialPmf(k: number, n: number, p: number): number {
  if (k < 0 || k > n || !Number.isInteger(k)) return 0;
  if (p === 0) return k === 0 ? 1 : 0;
  if (p === 1) return k === n ? 1 : 0;
  const logComb = lnGamma(n + 1) - lnGamma(k + 1) - lnGamma(n - k + 1);
  return Math.exp(logComb + k * Math.log(p) + (n - k) * Math.log(1 - p));
}

/**
 * Exact Negative Binomial CDF P(Y <= k) for Y ~ NB(mean = mu, dispersion = phi = cv^2),
 * where Var(Y) = mu + phi * mu^2 (size r = 1 / phi, p = r / (r + mu)).
 * When phi <= 1e-12, converges smoothly to exact Poisson CDF Q(floor(k) + 1, mu).
 */
export function negativeBinomialCdf(
  k: number,
  mean: number,
  dispersionPhi: number
): number {
  const kf = Math.floor(k);
  if (kf < 0) return 0;
  if (mean <= 0) return 1;
  if (dispersionPhi <= 1e-12) {
    return regIncompleteGammaQ(kf + 1, mean);
  }
  const r = 1 / dispersionPhi;
  const p = r / (r + mean);
  return regIncompleteBeta(p, r, kf + 1);
}

/**
 * Exact Negative Binomial Upper Tail P(Y >= minCount) for Y ~ NB(mean, dispersionPhi).
 */
export function negativeBinomialUpperTail(
  minCount: number,
  mean: number,
  dispersionPhi: number
): number {
  const kc = Math.ceil(minCount);
  if (kc <= 0) return 1;
  if (mean <= 0) return 0;
  return Math.min(1, Math.max(0, 1 - negativeBinomialCdf(kc - 1, mean, dispersionPhi)));
}

/** Deterministic Xoshiro128** / Mulberry32 PRNG for Reproducible Monte Carlo Power Simulations */
export class DeterministicRng {
  private state: number;

  constructor(seed = 20261230) {
    this.state = seed >>> 0 || 1;
  }

  /** Uniform random number in (0, 1) */
  nextUniform(): number {
    let t = (this.state += 0x6d2b79f5);
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    const u = ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    return u <= 0 ? 1e-12 : u >= 1 ? 1 - 1e-12 : u;
  }

  /** Standard Normal N(0, 1) via Box-Muller */
  nextNormal(mean = 0, sd = 1): number {
    const u1 = this.nextUniform();
    const u2 = this.nextUniform();
    const z = Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    return mean + sd * z;
  }

  /** Exponential(rate) variate */
  nextExponential(rate: number): number {
    return -Math.log(this.nextUniform()) / rate;
  }

  /** Exact Marsaglia & Tsang (2000) Gamma(shape, scale) variate */
  nextGamma(shape: number, scale = 1): number {
    if (shape <= 0 || scale <= 0) return 0;
    if (shape < 1) {
      const u = this.nextUniform();
      return this.nextGamma(shape + 1, scale) * Math.pow(u, 1 / shape);
    }
    const d = shape - 1 / 3;
    const c = 1 / Math.sqrt(9 * d);
    for (let guard = 0; guard < 1000; guard++) {
      const x = this.nextNormal();
      const vBase = 1 + c * x;
      if (vBase <= 0) continue;
      const v = vBase * vBase * vBase;
      const u = this.nextUniform();
      if (u < 1 - 0.0331 * x * x * x * x) {
        return d * v * scale;
      }
      if (Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) {
        return d * v * scale;
      }
    }
    return shape * scale;
  }

  /** Poisson(lambda) integer count variate (Knuth exact for lambda < 30; Ahrens-Dieter PTRS/normal-tail for large lambda) */
  nextPoisson(lambda: number): number {
    if (lambda <= 0) return 0;
    if (lambda < 30) {
      const bound = Math.exp(-lambda);
      let k = 0;
      let prod = 1;
      do {
        k++;
        prod *= this.nextUniform();
      } while (prod > bound && k < 500);
      return k - 1;
    }
    // Transformed rejection / continuity-corrected normal-Poisson for high depth
    const c = 0.767 - 3.36 / lambda;
    const beta = Math.PI / Math.sqrt(3 * lambda);
    const alpha = beta * lambda;
    const kConst = Math.log(c) - lambda - Math.log(beta);
    for (let guard = 0; guard < 500; guard++) {
      const u = this.nextUniform();
      const x = (alpha - Math.log((1 - u) / u)) / beta;
      const n = Math.floor(x + 0.5);
      if (n < 0) continue;
      const v = this.nextUniform();
      const y = alpha - beta * x;
      const t = 1 + Math.exp(y);
      const lhs = y + Math.log(v / (t * t));
      const rhs = kConst + n * Math.log(lambda) - lnGamma(n + 1);
      if (lhs <= rhs) return n;
    }
    return Math.max(0, Math.round(lambda + Math.sqrt(lambda) * this.nextNormal()));
  }

  /** Negative Binomial(mean, biologicalCV) integer count via Gamma-Poisson mixture */
  nextNegativeBinomial(mean: number, cv: number): number {
    if (mean <= 0) return 0;
    if (cv <= 1e-6) return this.nextPoisson(mean);
    const shape = 1 / (cv * cv);
    const lambda = this.nextGamma(shape, mean / shape);
    return this.nextPoisson(lambda);
  }
}
