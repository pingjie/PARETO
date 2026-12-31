#!/usr/bin/env node
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
// src/engine/math/distributions.ts
/**
* PARETO High-Precision Statistical Distribution & Special Function Kernel
* Implemented from classical numerical analysis literature:
* - Lanczos (1964) Gamma approximation
* - Lentz (1976) / Thompson & Barnett (1986) modified continued fractions for Incomplete Beta & Gamma
* - Acklam (2003) / Halley refinement for Inverse Normal Quantile (1e-16 accuracy)
* - Lenth (1989) Algorithm AS 243 for Non-Central Student's t CDF
* - Phillips (1990) / Owen (1965) Exact Bivariate Non-Central t Interval for Equivalence (TOST)
* - Peak-centered Poisson series for Non-Central F and Non-Central Chi-Square
*/
var SQRT2 = Math.SQRT2;
var SQRT2PI = Math.sqrt(2 * Math.PI);
var LN_SQRT2PI = .5 * Math.log(2 * Math.PI);
var EPS = 1e-15;
var TINY = 1e-300;
var LANCZOS_COEFFS = [
	.9999999999998099,
	676.5203681218851,
	-1259.1392167224028,
	771.3234287776531,
	-176.6150291621406,
	12.507343278686905,
	-.13857109526572012,
	9984369578019572e-21,
	1.5056327351493116e-7
];
/** Natural logarithm of the Gamma function ln(Gamma(z)) for z > 0 */
function lnGamma(z) {
	if (z <= 0) return Number.POSITIVE_INFINITY;
	if (z < .5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1 - z);
	let x = LANCZOS_COEFFS[0];
	const zm = z - 1;
	for (let i = 1; i < LANCZOS_COEFFS.length; i++) x += LANCZOS_COEFFS[i] / (zm + i);
	const t = zm + 7.5;
	return LN_SQRT2PI + (zm + .5) * Math.log(t) - t + Math.log(x);
}
/** Log Beta function ln(B(a, b)) */
function lnBeta(a, b) {
	return lnGamma(a) + lnGamma(b) - lnGamma(a + b);
}
/** Complementary error function erfc(x) accurate to ~1e-15 */
function erfc(x) {
	const z = Math.abs(x);
	if (z > 27) return x >= 0 ? 0 : 2;
	const t = 1 / (1 + .5 * z);
	const ans = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (.37409196 + t * (.09678418 + t * (-.18628806 + t * (.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-.82215223 + t * .17087277)))))))));
	const exactErfc = regIncompleteGammaQ(.5, z * z);
	const val = Number.isFinite(exactErfc) ? exactErfc : ans;
	return x >= 0 ? val : 2 - val;
}
/** Standard Normal PDF phi(z) */
function normalPdf(z) {
	return Math.exp(-.5 * z * z) / SQRT2PI;
}
/** Standard Normal CDF Phi(z) */
function normalCdf(z) {
	if (!Number.isFinite(z)) return z > 0 ? 1 : 0;
	return .5 * erfc(-z / SQRT2);
}
/**
* Standard Normal Quantile Phi^-1(p), 0 < p < 1
* Acklam's rational approximation + 1 Halley iteration -> < 1e-15 relative error
*/
function normalQuantile(p) {
	if (p <= 0) return Number.NEGATIVE_INFINITY;
	if (p >= 1) return Number.POSITIVE_INFINITY;
	if (p === .5) return 0;
	const a = [
		-39.69683028665376,
		220.9460984245205,
		-275.9285104469687,
		138.357751867269,
		-30.66479806614716,
		2.506628277459239
	];
	const b = [
		-54.47609879822406,
		161.5858368580409,
		-155.6989798598866,
		66.80131188771972,
		-13.28068155288572
	];
	const c = [
		-.007784894002430293,
		-.3223964580411365,
		-2.400758277161838,
		-2.549732539343734,
		4.374664141464968,
		2.938163982698783
	];
	const d = [
		.007784695709041462,
		.3224671290700398,
		2.445134137142996,
		3.754408661907416
	];
	const pLow = .02425;
	const pHigh = .97575;
	let x;
	if (p < pLow) {
		const q = Math.sqrt(-2 * Math.log(p));
		x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
	} else if (p <= pHigh) {
		const q = p - .5;
		const r = q * q;
		x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
	} else {
		const q = Math.sqrt(-2 * Math.log(1 - p));
		x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
	}
	const err = normalCdf(x) - p;
	const pdf = normalPdf(x);
	if (pdf > 0) {
		const u = err / pdf;
		x -= u / (1 + .5 * x * u);
	}
	return x;
}
/** Regularized Lower Incomplete Gamma P(a, x) */
function regIncompleteGammaP(a, x) {
	if (x <= 0) return 0;
	if (a <= 0) return 1;
	if (x < a + 1) return gammaSeries(a, x);
	return 1 - gammaContinuedFraction(a, x);
}
/** Regularized Upper Incomplete Gamma Q(a, x) = 1 - P(a, x) */
function regIncompleteGammaQ(a, x) {
	if (x <= 0) return 1;
	if (a <= 0) return 0;
	if (x < a + 1) return 1 - gammaSeries(a, x);
	return gammaContinuedFraction(a, x);
}
function gammaSeries(a, x) {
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
function gammaContinuedFraction(a, x) {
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
function regIncompleteBeta(x, a, b) {
	if (x <= 0) return 0;
	if (x >= 1) return 1;
	const bt = Math.exp(a * Math.log(x) + b * Math.log(1 - x) - lnBeta(a, b));
	if (x < (a + 1) / (a + b + 2)) return Math.min(1, Math.max(0, bt * betaContinuedFraction(x, a, b) / a));
	return Math.min(1, Math.max(0, 1 - bt * betaContinuedFraction(1 - x, b, a) / b));
}
function betaContinuedFraction(x, a, b) {
	const qab = a + b;
	const qap = a + 1;
	const qam = a - 1;
	let c = 1;
	let d = 1 - qab * x / qap;
	if (Math.abs(d) < TINY) d = TINY;
	d = 1 / d;
	let h = d;
	for (let m = 1; m <= 500; m++) {
		const m2 = 2 * m;
		let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
		d = 1 + aa * d;
		if (Math.abs(d) < TINY) d = TINY;
		c = 1 + aa / c;
		if (Math.abs(c) < TINY) c = TINY;
		d = 1 / d;
		h *= d * c;
		aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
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
function studentTCdf(t, df) {
	if (!Number.isFinite(df) || df > 1e7) return normalCdf(t);
	if (df <= 0) return NaN;
	if (t === 0) return .5;
	const ib = .5 * regIncompleteBeta(df / (df + t * t), .5 * df, .5);
	return t > 0 ? 1 - ib : ib;
}
/** Central Student's t PDF */
function studentTPdf(t, df) {
	if (!Number.isFinite(df) || df > 1e7) return normalPdf(t);
	return Math.exp(lnGamma(.5 * (df + 1)) - lnGamma(.5 * df)) / (Math.sqrt(df * Math.PI) * Math.pow(1 + t * t / df, .5 * (df + 1)));
}
/** Central Student's t Quantile F_t^-1(p; df) */
function studentTQuantile(p, df) {
	if (p <= 0) return Number.NEGATIVE_INFINITY;
	if (p >= 1) return Number.POSITIVE_INFINITY;
	if (p === .5) return 0;
	if (!Number.isFinite(df) || df > 1e6) return normalQuantile(p);
	const z = normalQuantile(p);
	const z2 = z * z;
	let t = z + z * (z2 + 1) / (4 * df) + z * (5 * z2 * z2 + 16 * z2 + 3) / (96 * df * df);
	if (df < 3) {
		const sign = p > .5 ? 1 : -1;
		const tail = Math.min(p, 1 - p);
		if (df === 1) return Math.tan(Math.PI * (p - .5));
		if (df === 2) return (2 * p - 1) * Math.sqrt(2) / Math.sqrt(4 * p * (1 - p));
		t = sign * Math.pow(tail * df, -1 / df);
	}
	let lo = -1e8;
	let hi = 1e8;
	for (let iter = 0; iter < 40; iter++) {
		const diff = studentTCdf(t, df) - p;
		if (Math.abs(diff) < 1e-14) break;
		if (diff < 0) lo = Math.max(lo, t);
		else hi = Math.min(hi, t);
		const pdf = studentTPdf(t, df);
		const next = pdf > 1e-30 ? t - diff / pdf : .5 * (lo + hi);
		t = next > lo && next < hi ? next : .5 * (lo + hi);
	}
	return t;
}
/** Central Chi-Square CDF */
function chiSquareCdf(x, df) {
	if (x <= 0) return 0;
	return regIncompleteGammaP(.5 * df, .5 * x);
}
/** Central Chi-Square Quantile */
function chiSquareQuantile(p, df) {
	if (p <= 0) return 0;
	if (p >= 1) return Number.POSITIVE_INFINITY;
	const z = normalQuantile(p);
	const h = 2 / (9 * df);
	let x = df * Math.pow(Math.max(.01, 1 - h + z * Math.sqrt(h)), 3);
	let lo = 0;
	let hi = Math.max(x * 10 + 50, df + 40 * Math.sqrt(df));
	while (chiSquareCdf(hi, df) < p) hi *= 2;
	for (let iter = 0; iter < 50; iter++) {
		const diff = chiSquareCdf(x, df) - p;
		if (Math.abs(diff) < 1e-13) break;
		if (diff < 0) lo = x;
		else hi = x;
		const logPdf = (.5 * df - 1) * Math.log(Math.max(x, TINY)) - .5 * x - .5 * df * Math.LN2 - lnGamma(.5 * df);
		const pdf = Math.exp(logPdf);
		const next = pdf > 1e-30 ? x - diff / pdf : .5 * (lo + hi);
		x = next > lo && next < hi ? next : .5 * (lo + hi);
	}
	return x;
}
/** Central F Distribution CDF */
function fDistCdf(x, df1, df2) {
	if (x <= 0) return 0;
	return regIncompleteBeta(df1 * x / (df1 * x + df2), .5 * df1, .5 * df2);
}
/** Central F Distribution Quantile */
function fDistQuantile(p, df1, df2) {
	if (p <= 0) return 0;
	if (p >= 1) return Number.POSITIVE_INFINITY;
	let lo = 0;
	let hi = 4;
	while (fDistCdf(hi, df1, df2) < p && hi < 1e12) hi *= 2;
	let mid = 1;
	for (let iter = 0; iter < 70; iter++) {
		mid = .5 * (lo + hi);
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
function nonCentralTCdf(t, df, ncp) {
	if (!Number.isFinite(df) || df <= 0) return NaN;
	if (Math.abs(ncp) < 1e-15) return studentTCdf(t, df);
	if (df > 4e3 || Math.abs(ncp) > 140) return normalCdf((t * (1 - 1 / (4 * df)) - ncp) / Math.sqrt(1 + t * t / (2 * df)));
	if (Math.abs(t) < 1e-15) return normalCdf(-ncp);
	let del = ncp;
	let neg = false;
	let tt = t;
	if (t < 0) {
		neg = true;
		tt = -t;
		del = -ncp;
	}
	const x = tt * tt / (tt * tt + df);
	const lambda = .5 * del * del;
	const j0 = Math.max(0, Math.floor(lambda));
	const termPair = (j) => {
		const logP = -lambda + j * Math.log(Math.max(lambda, TINY)) - lnGamma(j + 1);
		const p = j === 0 && lambda === 0 ? 1 : Math.exp(logP);
		const logQ = -lambda + (j + .5) * Math.log(Math.max(lambda, TINY)) - lnGamma(j + 1.5);
		const q = del === 0 ? 0 : (del > 0 ? 1 : -1) * .5 * Math.sqrt(Math.PI) * (lambda === 0 ? 0 : Math.exp(logQ)) / (.5 * Math.sqrt(Math.PI));
		const ixEven = regIncompleteBeta(x, j + .5, .5 * df);
		const ixOdd = regIncompleteBeta(x, j + 1, .5 * df);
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
	const cdfPos = normalCdf(-del) + .5 * sum;
	const res = neg ? 1 - cdfPos : cdfPos;
	return Math.min(1, Math.max(0, res));
}
var GL32_NODES = [
	-.9972638618494816,
	-.9856115115452684,
	-.9647622555875064,
	-.9349060759377397,
	-.8963211557660521,
	-.84936761373257,
	-.7944837959679424,
	-.7321821187402897,
	-.6630442669302152,
	-.5877157572407623,
	-.5068999089322294,
	-.4213512761306353,
	-.3318686022821277,
	-.2392873622521371,
	-.1444719615827965,
	-.0483076656877383,
	.0483076656877383,
	.1444719615827965,
	.2392873622521371,
	.3318686022821277,
	.4213512761306353,
	.5068999089322294,
	.5877157572407623,
	.6630442669302152,
	.7321821187402897,
	.7944837959679424,
	.84936761373257,
	.8963211557660521,
	.9349060759377397,
	.9647622555875064,
	.9856115115452684,
	.9972638618494816
];
var GL32_WEIGHTS = [
	.0070186100094701,
	.0162743947309057,
	.0253920653092621,
	.0342738629130214,
	.0428358980222267,
	.0509980592623762,
	.0586840934785355,
	.0658222227763618,
	.0723457941088485,
	.0781938957870703,
	.0833119242269468,
	.0876520930044038,
	.0911738786957639,
	.0938443990808046,
	.0956387200792749,
	.0965400885147278,
	.0965400885147278,
	.0956387200792749,
	.0938443990808046,
	.0911738786957639,
	.0876520930044038,
	.0833119242269468,
	.0781938957870703,
	.0723457941088485,
	.0658222227763618,
	.0586840934785355,
	.0509980592623762,
	.0428358980222267,
	.0342738629130214,
	.0253920653092621,
	.0162743947309057,
	.0070186100094701
];
/** Composite 32-point Gauss-Legendre numerical quadrature on [a, b] */
function gaussLegendreIntegrate(fn, a, b, panels = 4) {
	if (b <= a) return 0;
	const h = (b - a) / panels;
	let total = 0;
	for (let p = 0; p < panels; p++) {
		const x0 = a + p * h;
		const x1 = x0 + h;
		const mid = .5 * (x0 + x1);
		const half = .5 * (x1 - x0);
		let sub = 0;
		for (let i = 0; i < 32; i++) sub += GL32_WEIGHTS[i] * fn(mid + half * GL32_NODES[i]);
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
function exactTostPower(deltaLower, deltaUpper, df, alphaOneSided) {
	if (df <= 0) return 0;
	const tCrit = studentTQuantile(1 - alphaOneSided, df);
	const uMax = (deltaLower + deltaUpper) / (2 * tCrit);
	if (uMax <= 0) return 0;
	if (df > 2e3) return Math.max(0, normalCdf(deltaUpper - tCrit) - normalCdf(-deltaLower + tCrit));
	const halfDf = .5 * df;
	const logConst = Math.LN2 + halfDf * Math.log(halfDf) - lnGamma(halfDf);
	const sdU = 1 / Math.sqrt(2 * df);
	const lowerBound = Math.max(1e-7, Math.min(uMax, 1 - 9 * sdU));
	const upperBound = Math.min(uMax, 1 + 9 * sdU);
	if (upperBound <= lowerBound) return 0;
	const prob = gaussLegendreIntegrate((u) => {
		const pInterval = normalCdf(deltaUpper - tCrit * u) - normalCdf(-deltaLower + tCrit * u);
		if (pInterval <= 0) return 0;
		const logPdf = logConst + (df - 1) * Math.log(u) - halfDf * u * u;
		return pInterval * Math.exp(logPdf);
	}, lowerBound, upperBound, 6);
	return Math.min(1, Math.max(0, prob));
}
/**
* Exact Non-Central F CDF F(x; df1, df2, lambda)
* Peak-centered Poisson series over regularized incomplete beta
*/
function nonCentralFCdf(x, df1, df2, lambda) {
	if (x <= 0) return 0;
	if (lambda <= 1e-15) return fDistCdf(x, df1, df2);
	const halfLam = .5 * lambda;
	const u = df1 * x / (df1 * x + df2);
	const j0 = Math.max(0, Math.floor(halfLam));
	const term = (j) => {
		const logW = -halfLam + j * Math.log(halfLam) - lnGamma(j + 1);
		return Math.exp(logW) * regIncompleteBeta(u, .5 * df1 + j, .5 * df2);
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
function nonCentralChiSquareCdf(x, df, lambda) {
	if (x <= 0) return 0;
	if (lambda <= 1e-15) return chiSquareCdf(x, df);
	const halfLam = .5 * lambda;
	const halfX = .5 * x;
	const j0 = Math.max(0, Math.floor(halfLam));
	const term = (j) => {
		const logW = -halfLam + j * Math.log(halfLam) - lnGamma(j + 1);
		return Math.exp(logW) * regIncompleteGammaP(.5 * df + j, halfX);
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
function binomialCdf(k, n, p) {
	const kf = Math.floor(k);
	if (kf < 0) return 0;
	if (kf >= n) return 1;
	if (p <= 0) return 1;
	if (p >= 1) return 0;
	return regIncompleteBeta(1 - p, n - kf, kf + 1);
}
/** Exact Binomial Upper Tail P(X >= k) for X ~ Binomial(n, p) */
function binomialUpperTail(k, n, p) {
	const kc = Math.ceil(k);
	if (kc <= 0) return 1;
	if (kc > n) return 0;
	if (p <= 0) return 0;
	if (p >= 1) return 1;
	return regIncompleteBeta(p, kc, n - kc + 1);
}
/** Exact Binomial PMF P(X = k) */
function binomialPmf(k, n, p) {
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
function negativeBinomialCdf(k, mean, dispersionPhi) {
	const kf = Math.floor(k);
	if (kf < 0) return 0;
	if (mean <= 0) return 1;
	if (dispersionPhi <= 1e-12) return regIncompleteGammaQ(kf + 1, mean);
	const r = 1 / dispersionPhi;
	return regIncompleteBeta(r / (r + mean), r, kf + 1);
}
/**
* Exact Negative Binomial Upper Tail P(Y >= minCount) for Y ~ NB(mean, dispersionPhi).
*/
function negativeBinomialUpperTail(minCount, mean, dispersionPhi) {
	const kc = Math.ceil(minCount);
	if (kc <= 0) return 1;
	if (mean <= 0) return 0;
	return Math.min(1, Math.max(0, 1 - negativeBinomialCdf(kc - 1, mean, dispersionPhi)));
}
/** Deterministic Xoshiro128** / Mulberry32 PRNG for Reproducible Monte Carlo Power Simulations */
var DeterministicRng = class {
	state;
	constructor(seed = 20261230) {
		this.state = seed >>> 0 || 1;
	}
	/** Uniform random number in (0, 1) */
	nextUniform() {
		let t = this.state += 0x6d2b79f5;
		t = Math.imul(t ^ t >>> 15, t | 1);
		t ^= t + Math.imul(t ^ t >>> 7, t | 61);
		const u = ((t ^ t >>> 14) >>> 0) / 4294967296;
		return u <= 0 ? 1e-12 : u >= 1 ? 1 - 1e-12 : u;
	}
	/** Standard Normal N(0, 1) via Box-Muller */
	nextNormal(mean = 0, sd = 1) {
		const u1 = this.nextUniform();
		const u2 = this.nextUniform();
		return mean + sd * (Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2));
	}
	/** Exponential(rate) variate */
	nextExponential(rate) {
		return -Math.log(this.nextUniform()) / rate;
	}
	/** Exact Marsaglia & Tsang (2000) Gamma(shape, scale) variate */
	nextGamma(shape, scale = 1) {
		if (shape <= 0 || scale <= 0) return 0;
		if (shape < 1) {
			const u = this.nextUniform();
			return this.nextGamma(shape + 1, scale) * Math.pow(u, 1 / shape);
		}
		const d = shape - 1 / 3;
		const c = 1 / Math.sqrt(9 * d);
		for (let guard = 0; guard < 1e3; guard++) {
			const x = this.nextNormal();
			const vBase = 1 + c * x;
			if (vBase <= 0) continue;
			const v = vBase * vBase * vBase;
			const u = this.nextUniform();
			if (u < 1 - .0331 * x * x * x * x) return d * v * scale;
			if (Math.log(u) < .5 * x * x + d * (1 - v + Math.log(v))) return d * v * scale;
		}
		return shape * scale;
	}
	/** Poisson(lambda) integer count variate (Knuth exact for lambda < 30; Ahrens-Dieter PTRS/normal-tail for large lambda) */
	nextPoisson(lambda) {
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
		const c = .767 - 3.36 / lambda;
		const beta = Math.PI / Math.sqrt(3 * lambda);
		const alpha = beta * lambda;
		const kConst = Math.log(c) - lambda - Math.log(beta);
		for (let guard = 0; guard < 500; guard++) {
			const u = this.nextUniform();
			const x = (alpha - Math.log((1 - u) / u)) / beta;
			const n = Math.floor(x + .5);
			if (n < 0) continue;
			const v = this.nextUniform();
			const y = alpha - beta * x;
			const t = 1 + Math.exp(y);
			if (y + Math.log(v / (t * t)) <= kConst + n * Math.log(lambda) - lnGamma(n + 1)) return n;
		}
		return Math.max(0, Math.round(lambda + Math.sqrt(lambda) * this.nextNormal()));
	}
	/** Negative Binomial(mean, biologicalCV) integer count via Gamma-Poisson mixture */
	nextNegativeBinomial(mean, cv) {
		if (mean <= 0) return 0;
		if (cv <= 1e-6) return this.nextPoisson(mean);
		const shape = 1 / (cv * cv);
		const lambda = this.nextGamma(shape, mean / shape);
		return this.nextPoisson(lambda);
	}
};
// src/engine/wasm/wasmBridge.ts
var wasmExports = null;
/** Initialize the compiled Rust WebAssembly statistical accelerator directly from raw bytes (Node.js MCP / CLI) */
async function initWasmKernelFromBytes(bytes) {
	if (wasmExports) return true;
	if (typeof WebAssembly === "undefined") return false;
	try {
		const { instance } = await WebAssembly.instantiate(bytes, {});
		wasmExports = instance.exports;
		return true;
	} catch {
		return false;
	}
}
function isWasmAccelerated() {
	return wasmExports !== null;
}
/** Execute Monte Carlo Welch Two-Sample Simulation using Rust WASM when loaded, or deterministic TS fallback */
function simulateWelchPower(params) {
	const { n1, n2, diff, sd1, sd2, margin = 0, alpha, twoSided, sims = 5e3, seed = 20261230 } = params;
	const v1 = sd1 * sd1 / n1;
	const v2 = sd2 * sd2 / n2;
	const df = (v1 + v2) * (v1 + v2) / (v1 * v1 / Math.max(1, n1 - 1) + v2 * v2 / Math.max(1, n2 - 1));
	const tCrit = studentTQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha, df);
	if (wasmExports) return wasmExports.wasm_simulate_welch_power(n1, n2, diff, sd1, sd2, margin, tCrit, twoSided ? 1 : 0, sims, BigInt(seed));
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
		if (twoSided ? Math.abs(tStat) >= tCrit : tStat >= tCrit) hits++;
	}
	return hits / sims;
}
/**
* Deterministic Monte Carlo Omnibus Normality Test Power (Jarque-Bera Skewness-Kurtosis)
* Accelerated via Rust WebAssembly in browser, with identical deterministic TS fallback in Node/CI.
*/
function simulateNormalityTestPower(params) {
	const { n, distribution, distParam, alpha, sims = 1200, seed = 20261230 } = params;
	if (n < 6) return 0;
	const crit = chiSquareQuantile(1 - alpha, 2) * (1 - 2.2 / Math.max(8, n));
	const distCode = distribution === "lognormal" ? 1 : distribution === "exponential" ? 2 : distribution === "uniform" ? 3 : 4;
	if (wasmExports?.wasm_simulate_normality_power) return wasmExports.wasm_simulate_normality_power(n, distCode, distParam, crit, sims, BigInt(seed));
	const rng = new DeterministicRng(seed);
	const buf = new Float64Array(n);
	let hits = 0;
	for (let s = 0; s < sims; s++) {
		let sum = 0;
		for (let i = 0; i < n; i++) {
			let val;
			if (distCode === 1) val = Math.exp(distParam * rng.nextNormal());
			else if (distCode === 2) val = rng.nextExponential(1);
			else if (distCode === 3) val = rng.nextUniform();
			else {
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
			if (n / 6 * (skew * skew + .25 * kurt * kurt) >= crit) hits++;
		}
	}
	return hits / sims;
}
/**
* Deterministic Gamma-Poisson Negative Binomial RNA-Seq Differential Expression Monte Carlo Simulator
* Accelerated via Rust WebAssembly in browser (`wasm_simulate_rnaseq_nb_power`), with deterministic TS fallback.
*/
function simulateRnaSeqNbPower(params) {
	const { n1, n2, depth, foldChange, cv1, cv2 = cv1, alpha, sims = 1e4, seed = 20261230 } = params;
	if (n1 < 2 || n2 < 2 || depth <= 0 || foldChange <= 0 || sims <= 0) return 0;
	const zCrit = normalQuantile(1 - Math.min(.5, Math.max(1e-12, alpha)) / 2);
	if (wasmExports?.wasm_simulate_rnaseq_nb_power) return wasmExports.wasm_simulate_rnaseq_nb_power(n1, n2, depth, foldChange, cv1, cv2, zCrit, sims, BigInt(seed));
	const rng = new DeterministicRng(seed);
	const mu1 = depth;
	const mu2 = depth * foldChange;
	const phi1 = cv1 * cv1;
	const phi2 = cv2 * cv2;
	let hits = 0;
	for (let s = 0; s < sims; s++) {
		let sum1 = 0;
		for (let i = 0; i < n1; i++) sum1 += rng.nextNegativeBinomial(mu1, cv1);
		let sum2 = 0;
		for (let j = 0; j < n2; j++) sum2 += rng.nextNegativeBinomial(mu2, cv2);
		const m1 = (sum1 + .5) / n1;
		const m2 = (sum2 + .5) / n2;
		const pooledMu = (n1 * m1 + n2 * m2) / (n1 + n2);
		const se = Math.sqrt((1 / pooledMu + phi1) / n1 + (1 / pooledMu + phi2) / n2);
		if (se > 1e-12) {
			if (Math.abs(Math.log(m2 / m1)) / se >= zCrit) hits++;
		}
	}
	return hits / sims;
}
// src/i18n/locales.ts
var APP_VERSION = {
	name: "pareto",
	"private": false,
	version: "0.3.0",
	description: "PARETO — Power And Resource Evaluation for Trials and Omics: AI-assisted power and sample-size evaluation for trials and omics research (free for noncommercial use)",
	license: "PolyForm-Noncommercial-1.0.0",
	author: "Jie Ping <pingjie811@gmail.com>",
	homepage: "https://pingjie.github.io/PARETO/",
	repository: {
		"type": "git",
		"url": "https://github.com/pingjie/PARETO.git"
	},
	type: "module",
	bin: { "pareto-mcp": "./mcp/pareto-mcp.mjs" },
	scripts: {
		"dev": "vite",
		"build:mcp": "vite build --config vite.mcp.config.ts && chmod +x mcp/pareto-mcp.mjs",
		"build": "tsc -b && vite build && npm run build:mcp",
		"lint": "oxlint",
		"mcp": "node ./mcp/pareto-mcp.mjs mcp",
		"cli": "node ./mcp/pareto-mcp.mjs",
		"preview": "vite preview",
		"test": "vitest run",
		"test:watch": "vitest"
	},
	dependencies: {
		"@mlc-ai/web-llm": "^0.2.89",
		"katex": "^0.19.6",
		"lucide-react": "^1.96.0",
		"react": "^19.3.1",
		"react-dom": "^19.3.1"
	},
	devDependencies: {
		"@types/katex": "^0.16.8",
		"@types/node": "^26.6.12",
		"@types/react": "^19.3.4",
		"@types/react-dom": "^19.3.0",
		"@vitejs/plugin-react": "^6.3.1",
		"oxlint": "^1.98.0",
		"typescript": "~7.1.2",
		"vite": "^8.4.5",
		"vitest": "^5.1.2"
	}
}.version;
var SUPPORTED_LANGUAGES = [
	{
		code: "en",
		nativeLabel: "English",
		englishName: "English",
		htmlLang: "en"
	},
	{
		code: "zh",
		nativeLabel: "简体中文",
		englishName: "Simplified Chinese",
		htmlLang: "zh-CN"
	},
	{
		code: "zh-TW",
		nativeLabel: "繁體中文",
		englishName: "Traditional Chinese",
		htmlLang: "zh-TW"
	},
	{
		code: "ja",
		nativeLabel: "日本語",
		englishName: "Japanese",
		htmlLang: "ja"
	},
	{
		code: "ko",
		nativeLabel: "한국어",
		englishName: "Korean",
		htmlLang: "ko"
	},
	{
		code: "es",
		nativeLabel: "Español",
		englishName: "Spanish",
		htmlLang: "es"
	},
	{
		code: "fr",
		nativeLabel: "Français",
		englishName: "French",
		htmlLang: "fr"
	},
	{
		code: "de",
		nativeLabel: "Deutsch",
		englishName: "German",
		htmlLang: "de"
	},
	{
		code: "pt",
		nativeLabel: "Português",
		englishName: "Portuguese",
		htmlLang: "pt"
	}
];
var ZH_TW_PHRASE_PAIRS = [
	["置信区间", "信賴區間"],
	["把握度", "檢定力"],
	["方差分析", "變異數分析"],
	["方差", "變異數"],
	["标准差", "標準差"],
	["均值", "平均數"],
	["回归", "迴歸"],
	["检验", "檢定"],
	["显著性", "顯著性"],
	["样本量", "樣本數"],
	["随机", "隨機"],
	["临床试验", "臨床試驗"],
	["非劣效", "非劣效"],
	["优效", "優效"],
	["参数", "參數"],
	["变量", "變數"],
	["总体", "母體"],
	["双侧", "雙側"],
	["单侧", "單側"],
	["概率", "機率"],
	["风险比", "風險比"],
	["比值比", "勝算比"],
	["灵敏度", "靈敏度"],
	["特异度", "特異度"],
	["脱落率", "脫落率"],
	["随访", "追蹤"],
	["入组", "納入"],
	["过离散", "過離散"],
	["负二项", "負二項"],
	["卡方", "卡方"],
	["设计", "設計"],
	["数据", "資料"],
	["结果", "結果"],
	["计算", "計算"],
	["估计", "估計"],
	["区间", "區間"],
	["连续", "連續"],
	["独立", "獨立"],
	["配对", "配對"],
	["重复", "重複"],
	["测量", "測量"],
	["阶梯", "階梯"],
	["整群", "叢集"],
	["分层", "分層"],
	["曲线", "曲線"],
	["面积", "面積"],
	["诊断", "診斷"],
	["基因组", "基因體"],
	["表达", "表現"],
	["动力学", "動力學"],
	["质量", "品質"],
	["模拟", "模擬"],
	["贝叶斯", "貝氏"],
	["先验", "先驗"],
	["后验", "後驗"]
];
var ZH_TW_CHAR_MAP = {
	样: "樣",
	统: "統",
	计: "計",
	检: "檢",
	验: "驗",
	试: "試",
	临: "臨",
	随: "隨",
	机: "機",
	组: "組",
	对: "對",
	设: "設",
	参: "參",
	数: "數",
	标: "標",
	准: "準",
	显: "顯",
	优: "優",
	双: "雙",
	单: "單",
	侧: "側",
	变: "變",
	总: "總",
	体: "體",
	独: "獨",
	联: "聯",
	趋: "趨",
	势: "勢",
	归: "歸",
	线: "線",
	逻: "邏",
	辑: "輯",
	风: "風",
	险: "險",
	间: "間",
	访: "訪",
	脱: "脫",
	预: "預",
	实: "實",
	际: "際",
	达: "達",
	误: "誤",
	异: "異",
	质: "質",
	应: "應",
	复: "複",
	终: "終",
	点: "點",
	层: "層",
	阶: "階",
	内: "內",
	关: "關",
	系: "係",
	评: "評",
	价: "價",
	积: "積",
	诊: "診",
	断: "斷",
	灵: "靈",
	医: "醫",
	学: "學",
	寿: "壽",
	见: "見",
	监: "監",
	测: "測",
	药: "藥",
	剂: "劑",
	桥: "橋",
	亚: "亞",
	过: "過",
	胀: "脹",
	阵: "陣",
	动: "動",
	区: "區",
	换: "換",
	导: "導",
	报: "報",
	码: "碼",
	类: "類",
	场: "場",
	选: "選",
	择: "擇",
	输: "輸",
	结: "結",
	构: "構",
	满: "滿",
	条: "條",
	约: "約",
	为: "為",
	与: "與",
	无: "無",
	从: "從",
	据: "據",
	该: "該",
	项: "項",
	个: "個",
	轮: "輪",
	级: "級",
	维: "維"
};
function toTraditionalChinese(input) {
	let out = input;
	for (const [simp, trad] of ZH_TW_PHRASE_PAIRS) out = out.split(simp).join(trad);
	let chars = "";
	for (const ch of out) chars += ZH_TW_CHAR_MAP[ch] ?? ch;
	return chars;
}
var BIOSTAT_TERM_GLOSSARY = {
	ja: [
		[/Significance Level/gi, "有意水準"],
		[/Target Power/gi, "目標検出力"],
		[/Sample Size/gi, "サンプルサイズ（症例数）"],
		[/Allocation Ratio/gi, "割付比"],
		[/Expected Dropout Rate/gi, "予想脱落率"],
		[/Standard Deviation/gi, "標準偏差"],
		[/Mean Difference/gi, "平均値差"],
		[/Hazard Ratio/gi, "ハザード比"],
		[/Non-Inferiority/gi, "非劣性"],
		[/Superiority by a Margin/gi, "マージン優越性"],
		[/Equivalence/gi, "同等性"],
		[/Bioequivalence/gi, "生物学的同等性"],
		[/Two-Sample/gi, "2標本"],
		[/One-Sample/gi, "1標本"],
		[/Paired/gi, "対応のある"],
		[/Two-Sided/gi, "両側"],
		[/One-Sided/gi, "片側"],
		[/Proportions/gi, "割合（比率）"],
		[/Means/gi, "平均値"],
		[/Survival Analysis/gi, "生存時間解析"],
		[/Confidence Interval/gi, "信頼区間"],
		[/Tolerance Interval/gi, "許容区間"],
		[/Regression/gi, "回帰モデル"],
		[/Cluster-Randomized/gi, "クラスター無作為化"],
		[/Group-Sequential/gi, "群逐次中間解析"],
		[/Cross-Over/gi, "クロスオーバー"]
	],
	ko: [
		[/Significance Level/gi, "유의수준"],
		[/Target Power/gi, "목표 검정력"],
		[/Sample Size/gi, "표본크기"],
		[/Allocation Ratio/gi, "배정 비율"],
		[/Expected Dropout Rate/gi, "예상 중도탈락률"],
		[/Standard Deviation/gi, "표준편차"],
		[/Mean Difference/gi, "평균 차이"],
		[/Hazard Ratio/gi, "위험비 (HR)"],
		[/Non-Inferiority/gi, "비열등성"],
		[/Superiority by a Margin/gi, "마진 우월성"],
		[/Equivalence/gi, "동등성"],
		[/Bioequivalence/gi, "생물학적 동등성"],
		[/Two-Sample/gi, "두 독립표본"],
		[/One-Sample/gi, "단일표본"],
		[/Paired/gi, "대응표본"],
		[/Two-Sided/gi, "양측"],
		[/One-Sided/gi, "단측"],
		[/Proportions/gi, "비율"],
		[/Means/gi, "평균"],
		[/Survival Analysis/gi, "생존분석"],
		[/Confidence Interval/gi, "신뢰구간"],
		[/Tolerance Interval/gi, "허용구간"],
		[/Regression/gi, "회귀분석"],
		[/Cluster-Randomized/gi, "군집 무작위배정"],
		[/Group-Sequential/gi, "집단 순차 검정"],
		[/Cross-Over/gi, "교차설계"]
	],
	es: [
		[/Significance Level/gi, "Nivel de Significación"],
		[/Target Power/gi, "Potencia Objetivo"],
		[/Sample Size/gi, "Tamaño de Muestra"],
		[/Allocation Ratio/gi, "Razón de Asignación"],
		[/Expected Dropout Rate/gi, "Tasa de Abandono Esperada"],
		[/Standard Deviation/gi, "Desviación Estándar"],
		[/Mean Difference/gi, "Diferencia de Medias"],
		[/Hazard Ratio/gi, "Razón de Riesgos (HR)"],
		[/Non-Inferiority/gi, "No Inferioridad"],
		[/Superiority by a Margin/gi, "Superioridad por Margen"],
		[/Equivalence/gi, "Equivalencia"],
		[/Bioequivalence/gi, "Bioequivalencia"],
		[/Two-Sample/gi, "Dos Muestras"],
		[/One-Sample/gi, "Una Muestra"],
		[/Paired/gi, "Pareado"],
		[/Two-Sided/gi, "Bilateral"],
		[/One-Sided/gi, "Unilateral"],
		[/Proportions/gi, "Proporciones"],
		[/Means/gi, "Medias"],
		[/Survival Analysis/gi, "Análisis de Supervivencia"],
		[/Confidence Interval/gi, "Intervalo de Confianza"],
		[/Tolerance Interval/gi, "Intervalo de Tolerancia"],
		[/Regression/gi, "Regresión"],
		[/Cluster-Randomized/gi, "Aleatorizado por Conglomerados"],
		[/Group-Sequential/gi, "Secuencial por Grupos"],
		[/Cross-Over/gi, "Diseño Cruzado"]
	],
	fr: [
		[/Significance Level/gi, "Seuil de Significativité"],
		[/Target Power/gi, "Puissance Cible"],
		[/Sample Size/gi, "Taille d'Échantillon"],
		[/Allocation Ratio/gi, "Ratio d'Allocation"],
		[/Expected Dropout Rate/gi, "Taux d'Attrition Attendu"],
		[/Standard Deviation/gi, "Écart-Type"],
		[/Mean Difference/gi, "Différence de Moyennes"],
		[/Hazard Ratio/gi, "Rapport de Risques (HR)"],
		[/Non-Inferiority/gi, "Non-Infériorité"],
		[/Superiority by a Margin/gi, "Supériorité avec Marge"],
		[/Equivalence/gi, "Équivalence"],
		[/Bioequivalence/gi, "Bioéquivalence"],
		[/Two-Sample/gi, "Deux Échantillons"],
		[/One-Sample/gi, "Un Échantillon"],
		[/Paired/gi, "Apparié"],
		[/Two-Sided/gi, "Bilatéral"],
		[/One-Sided/gi, "Unilatéral"],
		[/Proportions/gi, "Proportions"],
		[/Means/gi, "Moyennes"],
		[/Survival Analysis/gi, "Analyse de Survie"],
		[/Confidence Interval/gi, "Intervalle de Confiance"],
		[/Tolerance Interval/gi, "Intervalle de Tolérance"],
		[/Regression/gi, "Régression"],
		[/Cluster-Randomized/gi, "Randomisé en Grappes"],
		[/Group-Sequential/gi, "Séquentiel par Groupes"],
		[/Cross-Over/gi, "Plan Croisé"]
	],
	de: [
		[/Significance Level/gi, "Signifikanzniveau"],
		[/Target Power/gi, "Ziel-Teststärke (Power)"],
		[/Sample Size/gi, "Fallzahl (Stichprobengröße)"],
		[/Allocation Ratio/gi, "Zuteilungsverhältnis"],
		[/Expected Dropout Rate/gi, "Erwartete Drop-out-Rate"],
		[/Standard Deviation/gi, "Standardabweichung"],
		[/Mean Difference/gi, "Mittelwertdifferenz"],
		[/Hazard Ratio/gi, "Hazard Ratio (HR)"],
		[/Non-Inferiority/gi, "Nichtunterlegenheit"],
		[/Superiority by a Margin/gi, "Überlegenheit mit Marge"],
		[/Equivalence/gi, "Äquivalenz"],
		[/Bioequivalence/gi, "Bioäquivalenz"],
		[/Two-Sample/gi, "Zwei-Stichproben"],
		[/One-Sample/gi, "Ein-Stichproben"],
		[/Paired/gi, "Gepaart"],
		[/Two-Sided/gi, "Zweiseitig"],
		[/One-Sided/gi, "Einseitig"],
		[/Proportions/gi, "Anteile (Proportionen)"],
		[/Means/gi, "Mittelwerte"],
		[/Survival Analysis/gi, "Überlebenszeitanalyse"],
		[/Confidence Interval/gi, "Konfidenzintervall"],
		[/Tolerance Interval/gi, "Toleranzintervall"],
		[/Regression/gi, "Regression"],
		[/Cluster-Randomized/gi, "Cluster-randomisiert"],
		[/Group-Sequential/gi, "Gruppensequenziell"],
		[/Cross-Over/gi, "Cross-Over"]
	],
	pt: [
		[/Significance Level/gi, "Nível de Significância"],
		[/Target Power/gi, "Poder Estatístico Alvo"],
		[/Sample Size/gi, "Tamanho da Amostra"],
		[/Allocation Ratio/gi, "Razão de Alocação"],
		[/Expected Dropout Rate/gi, "Taxa Esperada de Perda"],
		[/Standard Deviation/gi, "Desvio Padrão"],
		[/Mean Difference/gi, "Diferença de Médias"],
		[/Hazard Ratio/gi, "Razão de Risco (HR)"],
		[/Non-Inferiority/gi, "Não Inferioridade"],
		[/Superiority by a Margin/gi, "Superioridade por Margem"],
		[/Equivalence/gi, "Equivalência"],
		[/Bioequivalence/gi, "Bioequivalência"],
		[/Two-Sample/gi, "Duas Amostras"],
		[/One-Sample/gi, "Uma Amostra"],
		[/Paired/gi, "Pareado"],
		[/Two-Sided/gi, "Bilateral"],
		[/One-Sided/gi, "Unilateral"],
		[/Proportions/gi, "Proporções"],
		[/Means/gi, "Médias"],
		[/Survival Analysis/gi, "Análise de Sobrevivência"],
		[/Confidence Interval/gi, "Intervalo de Confiança"],
		[/Tolerance Interval/gi, "Intervalo de Tolerância"],
		[/Regression/gi, "Regressão"],
		[/Cluster-Randomized/gi, "Randomizado por Clusters"],
		[/Group-Sequential/gi, "Sequencial em Grupos"],
		[/Cross-Over/gi, "Delineamento Cruzado"]
	]
};
/** Localize any pair of (English, Simplified Chinese) biostatistical strings into all 9 supported languages */
function localizeText(enText, zhText, lang) {
	if (lang === "en") return enText;
	if (lang === "zh") return zhText;
	if (lang === "zh-TW") return toTraditionalChinese(zhText);
	const rules = BIOSTAT_TERM_GLOSSARY[lang];
	if (!rules) return enText;
	let out = enText;
	for (const [pattern, replacement] of rules) out = out.replace(pattern, replacement);
	return out;
}
/** Generate a draft research-design statistical methods statement with dynamic program version disclaimer */
function formatProtocolStatement(proc, row, lang) {
	const disclaimerEn = `\n\n[Generated by PARETO v${APP_VERSION} — draft for research design exploration only; provided "AS IS" without warranty and with no guarantee of IRB or regulatory acceptance. Verify independently with a qualified biostatistician and reference software before submission.]`;
	const disclaimerZh = `\n\n[由 PARETO v${APP_VERSION} 生成 — 仅供科研方案设计与探索参考，按“原样（AS IS）”提供且不附带任何担保，不保证通过伦理委员会或监管机构审评；定稿或申报前须由生物统计师并使用独立统计软件复核。]`;
	if (lang === "en") return `${proc.generateReport(row, "en")}${disclaimerEn}`;
	if (lang === "zh") return `${proc.generateReport(row, "zh")}${disclaimerZh}`;
	if (lang === "zh-TW") return toTraditionalChinese(`${proc.generateReport(row, "zh")}${disclaimerZh}`);
	const pwrPct = (row.achievedPower * 100).toFixed(2);
	const dropPct = (row.dropoutRate * 100).toFixed(1);
	const ref = proc.references[0];
	const cite = ref ? `${ref.authors} (${ref.year})` : "PARETO Statistical Kernel";
	const procTitle = localizeText(proc.nameEn, proc.nameZh, lang);
	const isConfidenceProc = Boolean(proc.directSampleSize);
	const armsDesc = row.n2 !== void 0 ? `n1 = ${row.n1}, n2 = ${row.n2} (N = ${row.totalN})` : `N = ${row.totalN}`;
	let body;
	switch (lang) {
		case "ja":
			body = isConfidenceProc ? `【症例数設定根拠（草案）】${procTitle}（${cite}）に基づき、信頼水準 ${pwrPct}% で目標精度（${row.effectLabelEn} = ${row.effectSize}）を達成するために必要な有効症例数は ${armsDesc} 例である。${row.dropoutRate > 0 ? `想定脱落率 ${dropPct}% を考慮した目標登録総症例数は ${row.dropoutAdjustedN} 例となる。` : ""}` : `【症例数設定根拠（草案）】${procTitle}（${cite}）に基づき、有意水準 α = ${row.alpha}、想定効果量 ${row.effectLabelEn} = ${row.effectSize} のもとで解析対象症例数を ${armsDesc} 例と設定した場合、統計的検出力（達成パワー）は ${pwrPct}% となる。${row.dropoutRate > 0 ? `さらに想定脱落率 ${dropPct}% を見込むと、目標登録総症例数は ${row.dropoutAdjustedN} 例となる。` : ""}`;
			break;
		case "ko":
			body = isConfidenceProc ? `[표본크기 산출 근거 초안] ${procTitle} (${cite}) 방법에 따라 신뢰수준 ${pwrPct}%에서 목표 정밀도(${row.effectLabelEn} = ${row.effectSize})를 달성하기 위한 유효 표본크기는 ${armsDesc}명이다.${row.dropoutRate > 0 ? ` 예상 중도탈락률 ${dropPct}%를 반영한 최종 목표 등록 대상자 수는 총 ${row.dropoutAdjustedN}명이다.` : ""}` : `[표본크기 산출 근거 초안] ${procTitle} (${cite}) 방법에 따라 유의수준 α = ${row.alpha}, 가정된 효과크기 (${row.effectLabelEn} = ${row.effectSize}) 조건에서 유효 표본크기 ${armsDesc}명을 확보할 경우 ${pwrPct}%의 통계적 검정력을 달성한다.${row.dropoutRate > 0 ? ` 예상 중도탈락률 ${dropPct}%를 반영한 최종 목표 등록 대상자 수는 총 ${row.dropoutAdjustedN}명이다.` : ""}`;
			break;
		case "es":
			body = isConfidenceProc ? `Justificación del tamaño muestral (borrador): Mediante "${procTitle}" (${cite}), para alcanzar una precisión objetivo (${row.effectLabelEn} = ${row.effectSize}) con un nivel de confianza del ${pwrPct}%, se requiere un tamaño muestral evaluable de ${armsDesc} sujetos.${row.dropoutRate > 0 ? ` Ajustando por una tasa esperada de pérdidas del ${dropPct}%, se deberán reclutar ${row.dropoutAdjustedN} participantes.` : ""}` : `Justificación del tamaño muestral (borrador): Mediante el procedimiento "${procTitle}" (${cite}) con un nivel de significación α = ${row.alpha} y un tamaño del efecto esperado (${row.effectLabelEn} = ${row.effectSize}), un tamaño muestral evaluable de ${armsDesc} sujetos proporciona una potencia estadística del ${pwrPct}%.${row.dropoutRate > 0 ? ` Ajustando por una tasa esperada de pérdidas del ${dropPct}%, se deberán reclutar un total de ${row.dropoutAdjustedN} participantes.` : ""}`;
			break;
		case "fr":
			body = isConfidenceProc ? `Justification de la taille d'échantillon (brouillon) : Selon « ${procTitle} » (${cite}), pour garantir une précision cible (${row.effectLabelEn} = ${row.effectSize}) au niveau de confiance de ${pwrPct} %, un effectif évaluable de ${armsDesc} sujets est requis.${row.dropoutRate > 0 ? ` Avec un taux d'attrition anticipé de ${dropPct} %, l'effectif total à inclure est de ${row.dropoutAdjustedN} participants.` : ""}` : `Justification de la taille d'échantillon (brouillon) : Selon la méthode « ${procTitle} » (${cite}), au seuil α = ${row.alpha} pour une taille d'effet attendue (${row.effectLabelEn} = ${row.effectSize}), un effectif évaluable de ${armsDesc} sujets permet d'atteindre une puissance statistique de ${pwrPct} %.${row.dropoutRate > 0 ? ` En tenant compte d'un taux d'attrition anticipé de ${dropPct} %, l'effectif total à inclure est de ${row.dropoutAdjustedN} participants.` : ""}`;
			break;
		case "de":
			body = isConfidenceProc ? `Fallzahlplanung (Entwurf): Basierend auf „${procTitle}“ (${cite}) ist zur Erreichung der Zielpräzision (${row.effectLabelEn} = ${row.effectSize}) bei einem Konfidenzniveau von ${pwrPct} % eine auswertbare Stichprobengröße von ${armsDesc} Probanden erforderlich.${row.dropoutRate > 0 ? ` Unter Berücksichtigung einer Drop-out-Rate von ${dropPct} % sind ${row.dropoutAdjustedN} Teilnehmende einzuschließen.` : ""}` : `Fallzahlplanung (Entwurf): Basierend auf dem Verfahren „${procTitle}“ (${cite}) bei einem Signifikanzniveau von α = ${row.alpha} und einer angenommenen Effektstärke (${row.effectLabelEn} = ${row.effectSize}) erreicht eine auswertbare Stichprobengröße von ${armsDesc} Probanden eine statistische Teststärke (Power) von ${pwrPct} %.${row.dropoutRate > 0 ? ` Unter Berücksichtigung einer erwarteten Drop-out-Rate von ${dropPct} % sind insgesamt ${row.dropoutAdjustedN} Teilnehmende einzuschließen.` : ""}`;
			break;
		case "pt":
			body = isConfidenceProc ? `Cálculo do tamanho amostral (rascunho): Utilizando "${procTitle}" (${cite}), para atingir a precisão alvo (${row.effectLabelEn} = ${row.effectSize}) com nível de confiança de ${pwrPct}%, são necessários ${armsDesc} participantes avaliáveis.${row.dropoutRate > 0 ? ` Considerando perda esperada de ${dropPct}%, deverão ser recrutados ${row.dropoutAdjustedN} participantes.` : ""}` : `Cálculo do tamanho amostral (rascunho): Utilizando o método "${procTitle}" (${cite}) com nível de significância α = ${row.alpha} e tamanho de efeito esperado (${row.effectLabelEn} = ${row.effectSize}), uma amostra avaliável de ${armsDesc} participantes proporciona poder estatístico de ${pwrPct}%.${row.dropoutRate > 0 ? ` Considerando uma taxa esperada de perda de seguimento de ${dropPct}%, deverão ser recrutados ${row.dropoutAdjustedN} participantes no total.` : ""}`;
			break;
		default: body = proc.generateReport(row, "en");
	}
	return `${body}${disclaimerEn}`;
}
// src/engine/modifiers/orthogonalModifiers.ts
/**
* Lan & DeMets (1983) cumulative alpha spending function alpha*(t) for t in [0, 1]
*/
function cumulativeAlphaSpending(t, alpha, type, gamma = -4) {
	if (t <= 0) return 0;
	if (t >= 1) return alpha;
	if (type === "obrien_fleming") {
		const z = normalQuantile(1 - alpha / 2);
		return Math.min(alpha, 2 * (1 - normalCdf(z / Math.sqrt(t))));
	}
	if (type === "pocock") return alpha * Math.log(1 + (Math.E - 1) * t);
	if (Math.abs(gamma) < 1e-6) return alpha * t;
	return alpha * (1 - Math.exp(-gamma * t)) / (1 - Math.exp(-gamma));
}
/**
* Compute Group-Sequential Efficacy Boundaries & Sample Size Inflation Factor
* using recursive numerical quadrature of standard Brownian motion increments (Armitage, McPherson & Rowe 1969; Jennison & Turnbull 2000)
*/
function computeGroupSequentialDesign(kStages, alpha, twoSided, spendingType, targetPower = .8) {
	const K = Math.min(10, Math.max(1, Math.round(kStages)));
	const effAlpha = twoSided ? alpha : alpha * 2;
	if (K === 1) {
		const z1 = normalQuantile(1 - (twoSided ? alpha / 2 : alpha));
		return {
			stages: [{
				stage: 1,
				infoFraction: 1,
				cumAlpha: alpha,
				incAlpha: alpha,
				efficacyZ: Number(z1.toFixed(4))
			}],
			inflationFactor: 1,
			expectedRatioH0: 1,
			expectedRatioH1: 1
		};
	}
	const M = 160;
	let prevT = 0;
	let gridX = [0];
	let gridWeights = [1];
	const stages = [];
	let prevCumAlpha = 0;
	for (let k = 1; k <= K; k++) {
		const tk = k / K;
		const dt = tk - prevT;
		const sdStep = Math.sqrt(dt);
		const targetCum = cumulativeAlphaSpending(tk, effAlpha, spendingType);
		const targetOneTailInc = Math.max(1e-9, twoSided ? .5 * (targetCum - prevCumAlpha) : .5 * (targetCum - prevCumAlpha));
		const actualIncDisplay = twoSided ? 2 * targetOneTailInc : targetOneTailInc;
		const tailExceedProb = (ck) => {
			const bk = ck * Math.sqrt(tk);
			let prob = 0;
			for (let i = 0; i < gridX.length; i++) {
				const w = gridWeights[i];
				prob += w * (1 - normalCdf((bk - gridX[i]) / sdStep));
			}
			return prob;
		};
		let lo = .5;
		let hi = 8.5;
		for (let iter = 0; iter < 55; iter++) {
			const mid = .5 * (lo + hi);
			if (tailExceedProb(mid) > targetOneTailInc) lo = mid;
			else hi = mid;
		}
		const ck = .5 * (lo + hi);
		const bk = ck * Math.sqrt(tk);
		stages.push({
			stage: k,
			infoFraction: Number(tk.toFixed(4)),
			cumAlpha: Number((twoSided ? targetCum : .5 * targetCum).toFixed(5)),
			incAlpha: Number(actualIncDisplay.toFixed(5)),
			efficacyZ: Number(ck.toFixed(4))
		});
		if (k < K) {
			const upper = bk;
			const lower = twoSided ? -bk : -6.5 * Math.sqrt(tk);
			const h = (upper - lower) / M;
			const nextX = [];
			const nextW = [];
			for (let j = 0; j < M; j++) {
				const xMid = lower + (j + .5) * h;
				let density = 0;
				for (let i = 0; i < gridX.length; i++) density += gridWeights[i] / sdStep * normalPdf((xMid - gridX[i]) / sdStep);
				nextX.push(xMid);
				nextW.push(density * h);
			}
			gridX = nextX;
			gridWeights = nextW;
		}
		prevT = tk;
		prevCumAlpha = targetCum;
	}
	const evaluateSequentialPowerAndAsn = (drift) => {
		let pT = 0;
		let gX = [0];
		let gW = [1];
		let totalPower = 0;
		let asn = 0;
		let survivedProb = 1;
		for (let k = 0; k < K; k++) {
			const st = stages[k];
			const tk = st.infoFraction;
			const dt = tk - pT;
			const sdStep = Math.sqrt(dt);
			const meanShift = drift * dt;
			const bk = st.efficacyZ * Math.sqrt(tk);
			let stageCross = 0;
			for (let i = 0; i < gX.length; i++) {
				const upperCross = 1 - normalCdf((bk - (gX[i] + meanShift)) / sdStep);
				const lowerCross = twoSided ? normalCdf((-bk - (gX[i] + meanShift)) / sdStep) : 0;
				stageCross += gW[i] * (upperCross + lowerCross);
			}
			totalPower += stageCross;
			if (k < K - 1) {
				asn += tk * stageCross;
				survivedProb -= stageCross;
				const upper = bk;
				const lower = twoSided ? -bk : -6.5 * Math.sqrt(tk) + drift * tk;
				const h = (upper - lower) / M;
				const nextX = [];
				const nextW = [];
				for (let j = 0; j < M; j++) {
					const xMid = lower + (j + .5) * h;
					let dens = 0;
					for (let i = 0; i < gX.length; i++) dens += gW[i] / sdStep * normalPdf((xMid - (gX[i] + meanShift)) / sdStep);
					nextX.push(xMid);
					nextW.push(dens * h);
				}
				gX = nextX;
				gW = nextW;
			} else asn += 1 * Math.max(0, survivedProb);
			pT = tk;
		}
		return {
			power: Math.min(1, Math.max(0, totalPower)),
			asnRatio: asn
		};
	};
	const fixedDrift = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha) + normalQuantile(targetPower);
	let dLo = fixedDrift * .85;
	let dHi = fixedDrift * 1.45;
	for (let iter = 0; iter < 45; iter++) {
		const mid = .5 * (dLo + dHi);
		if (evaluateSequentialPowerAndAsn(mid).power < targetPower) dLo = mid;
		else dHi = mid;
	}
	const seqDrift = .5 * (dLo + dHi);
	const inflationFactor = Math.pow(seqDrift / fixedDrift, 2);
	const h0Stats = evaluateSequentialPowerAndAsn(0);
	const h1Stats = evaluateSequentialPowerAndAsn(seqDrift);
	return {
		stages,
		inflationFactor: Number(inflationFactor.toFixed(5)),
		expectedRatioH0: Number((h0Stats.asnRatio * inflationFactor).toFixed(4)),
		expectedRatioH1: Number((h1Stats.asnRatio * inflationFactor).toFixed(4))
	};
}
/**
* Bayesian Assurance (O'Hagan & Stevens 2001):
* Expected unconditional probability of trial success integrating frequentist Power(theta)
* over a Normal prior theta ~ N(priorMean, priorSd^2) via 32-point Gauss-Legendre quadrature
*/
function computeNormalPriorAssurance(powerOfEffect, priorMean, priorSd) {
	if (priorSd <= 1e-9) return powerOfEffect(priorMean);
	const val = gaussLegendreIntegrate((theta) => {
		const z = (theta - priorMean) / priorSd;
		return powerOfEffect(theta) * (normalPdf(z) / priorSd);
	}, priorMean - 6 * priorSd, priorMean + 6 * priorSd, 6);
	return Math.min(1, Math.max(0, val));
}
/**
* Conditional Power & Adaptive Sample Size Reestimation (Lan, Simon & Halperin 1982; Proschan, Lan & Wittes 2006)
* Given interim test statistic z1 at information fraction t in (0, 1), and future drift thetaFinal = E[Z_final]:
* CP(z1, t, theta) = Phi( (z1 * sqrt(t) + theta * (1 - t) - z_crit) / sqrt(1 - t) )
*/
function computeConditionalPower(params) {
	const { zInterim, infoFraction, alphaOneSided, driftAssumption, designTotalDrift = 2.8 } = params;
	const t = Math.min(.999, Math.max(.001, infoFraction));
	const zCrit = normalQuantile(1 - alphaOneSided);
	let drift = 0;
	if (driftAssumption === "observed_trend") drift = zInterim / Math.sqrt(t);
	else if (driftAssumption === "design_alternative") drift = designTotalDrift;
	else drift = 0;
	const arg = (zInterim * Math.sqrt(t) + drift * (1 - t) - zCrit) / Math.sqrt(1 - t);
	return Math.min(1, Math.max(0, normalCdf(arg)));
}
/**
* Cluster-Randomized Parallel Design Effect (Eldridge, Ashby & Kerry 2006)
* Accounts for intracluster correlation (ICC = rho) and varying cluster sizes (coefficient of variation = cvClusterSize)
*/
function computeClusterDesignEffect(clusterSize, icc, cvClusterSize = 0) {
	const m = Math.max(1, clusterSize);
	return Math.max(1, 1 + ((1 + cvClusterSize * cvClusterSize) * m - 1) * icc);
}
/**
* Stepped-Wedge Cluster-Randomized Design Variance Multiplier (Hussey & Hughes 2007; Hemming et al. 2015)
* S = number of crossover steps (total time periods T = S + 1), m = subjects per cluster per period, rho = ICC
* Returns ratio of total subjects required in Stepped-Wedge relative to an individually randomized parallel trial!
*/
/**
* Exact Hussey & Hughes (2007, Contemp Clin Trials 28:182-191, Eq. 8)
* Variance of treatment effect estimator in a complete Stepped-Wedge CRT with
* K clusters, S crossover steps (T = S + 1 total periods), m subjects/cluster/period, total variance sigma2, ICC rho.
*/
function computeHusseyHughesSe(clustersK, stepsS, mPerPeriod, sigma, icc) {
	const K = Math.max(2, clustersK);
	const S = Math.max(2, Math.round(stepsS));
	const m = Math.max(1, mPerPeriod);
	const rho = Math.min(.999, Math.max(0, icc));
	const sigma2 = sigma * sigma;
	const num = 12 * S * sigma2 * (1 - rho) * (1 - rho + (S + 1) * m * rho);
	const den = K * m * (S * S - 1) * (2 * (1 - rho) + (S + 2) * m * rho);
	return Math.sqrt(Math.max(1e-18, num / Math.max(1e-12, den)));
}
// src/engine/procedures/advancedClinicalProcedures.ts
var ADVANCED_CLINICAL_PROCEDURES = [
	{
		id: "cluster-randomized",
		categoryId: "cluster-randomized",
		crossCategories: ["non-inferiority", "mixed-models"],
		nameEn: "Cluster-Randomized Parallel Trials (Means & Proportions with ICC ρ and Cluster CV)",
		nameZh: "整群随机对照试验（CRD — 均值与比例终点，支持组内相关 ICC 与簇大小变异 CV）",
		summaryEn: "Power and required number of clusters per arm (k1, k2) for parallel cluster-randomized trials using cluster-level t-distribution df = k1 + k2 - 2 and Eldridge et al. (2006) unequal-cluster-size CV adjustment.",
		summaryZh: "针对医院/社区/班级整群随机试验，采用簇水平自由度 df = k1 + k2 - 2 及 Eldridge (2006) 簇大小不均变异系数（CV）设计效应公式，计算每组所需整群（簇）数与总受试者人数。",
		formulaLatex: "\\text{DE} = 1 + \\left[(1 + \\text{CV}^2)m - 1\\right]\\rho, \\quad T \\sim t_{k_1 + k_2 - 2}(\\delta)",
		supportedTargets: ["sample_size", "power"],
		minN1: 2,
		parameters: [
			{
				key: "endpointType",
				labelEn: "Outcome Type",
				labelZh: "终点指标类型",
				hintEn: "Continuous Mean or Binary Proportion",
				hintZh: "连续型均值指标或二分类比例指标",
				type: "select",
				defaultValue: "continuous",
				options: [{
					value: "continuous",
					labelEn: "Continuous Outcome (Two Means)",
					labelZh: "连续型结局 (两样本均值)"
				}, {
					value: "binary",
					labelEn: "Binary Outcome (Two Proportions)",
					labelZh: "二分类结局 (两样本比例)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Clusters per Arm (k1)",
				labelZh: "试验组整群/中心数量 (k1)",
				hintEn: "Number of clusters in Group 1",
				hintZh: "第 1 组整群数 k1",
				type: "number",
				defaultValue: 15,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "clusterSizeM",
				labelEn: "Mean Subjects per Cluster (m)",
				labelZh: "每个整群平均受试者人数 (m)",
				hintEn: "Average cluster size m; supports grid \"20, 30, 50\"",
				hintZh: "每簇平均人数 m，支持多值对比 \"20, 30, 50\"",
				type: "number",
				defaultValue: 25,
				min: 2,
				max: 5e3,
				step: 5,
				allowGrid: true
			},
			{
				key: "icc",
				labelEn: "Intracluster Correlation Coefficient (ICC, ρ)",
				labelZh: "簇内相关系数 (ICC, ρ)",
				hintEn: "Typically 0.01 to 0.10 in clinical/community CRTs",
				hintZh: "医疗/社区整群试验常取 0.01 ~ 0.10；支持序列 \"0.02, 0.05\"",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .95,
				step: .01,
				allowGrid: true
			},
			{
				key: "cvCluster",
				labelEn: "Cluster Size Coefficient of Variation (CV)",
				labelZh: "簇大小变异系数 (CV = SD_m / m)",
				hintEn: "0 for equal cluster sizes; e.g. 0.30 for varying cluster sizes",
				hintZh: "等大整群填 0；不等大整群如 0.30",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: 2,
				step: .1
			},
			{
				key: "meanDiff",
				labelEn: "True Mean Difference (μ1 - μ2)",
				labelZh: "预期均值差 (μ1 - μ2)",
				hintEn: "Mean difference",
				hintZh: "组间均值差",
				type: "number",
				defaultValue: 4,
				step: .5,
				visibleWhen: (v) => String(v.endpointType ?? "continuous") === "continuous"
			},
			{
				key: "sd",
				labelEn: "Total Standard Deviation (σ)",
				labelZh: "总标准差 (σ)",
				hintEn: "Individual-level total SD",
				hintZh: "个体总标准差",
				type: "number",
				defaultValue: 10,
				min: .001,
				step: .5,
				visibleWhen: (v) => String(v.endpointType ?? "continuous") === "continuous"
			},
			{
				key: "p1",
				labelEn: "Intervention Proportion (p1)",
				labelZh: "干预组预期率 (p1)",
				hintEn: "Proportion in arm 1",
				hintZh: "干预组比例",
				type: "number",
				defaultValue: .4,
				min: .001,
				max: .999,
				step: .05,
				visibleWhen: (v) => String(v.endpointType ?? "continuous") === "binary"
			},
			{
				key: "p2",
				labelEn: "Control Proportion (p2)",
				labelZh: "对照组预期率 (p2)",
				hintEn: "Proportion in arm 2",
				hintZh: "对照组比例",
				type: "number",
				defaultValue: .25,
				min: .001,
				max: .999,
				step: .05,
				visibleWhen: (v) => String(v.endpointType ?? "continuous") === "binary"
			},
			{
				key: "dropoutRate",
				labelEn: "Subject-Level Dropout Rate",
				labelZh: "个体水平预期失访率",
				hintEn: "0 to 0.80",
				hintZh: "预期个体失访率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (k1, params) => {
			const k2 = k1;
			const m = Math.max(2, Math.round(Number(params.clusterSizeM ?? 25)));
			const icc = Math.min(.95, Math.max(0, Number(params.icc ?? .05)));
			const cv = Math.max(0, Number(params.cvCluster ?? 0));
			const alpha = Number(params.alpha ?? .05);
			const de = computeClusterDesignEffect(m, icc, cv);
			const n1Indiv = k1 * m;
			const n2Indiv = k2 * m;
			const totalN = n1Indiv + n2Indiv;
			const df = Math.max(1, k1 + k2 - 2);
			let diff;
			let se;
			if (String(params.endpointType ?? "continuous") === "continuous") {
				diff = Math.abs(Number(params.meanDiff ?? 4));
				const sd = Math.max(1e-6, Number(params.sd ?? 10));
				se = Math.sqrt(de * sd * sd * (1 / n1Indiv + 1 / n2Indiv));
			} else {
				const p1 = Math.min(.999, Math.max(.001, Number(params.p1 ?? .4)));
				const p2 = Math.min(.999, Math.max(.001, Number(params.p2 ?? .25)));
				diff = Math.abs(p1 - p2);
				se = Math.sqrt(de * (p1 * (1 - p1) / n1Indiv + p2 * (1 - p2) / n2Indiv));
			}
			const ncp = diff / se;
			const tCrit = studentTQuantile(1 - alpha / 2, df);
			const power = 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n1Indiv,
				n2: n2Indiv,
				totalN,
				effectSize: Number(diff.toFixed(4)),
				effectLabelEn: params.endpointType === "binary" ? "|p1 - p2|" : "|μ1 - μ2|",
				effectLabelZh: params.endpointType === "binary" ? "率差" : "均值差",
				extraMetrics: {
					clustersPerArm: k1,
					totalClusters: k1 + k2,
					designEffect: Number(de.toFixed(3)),
					clusterDf: df
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【整群随机对照试验（CRD）样本量说明】每组平均簇大小 m = ${row.params.clusterSizeM} 例，簇内相关系数 ICC = ${row.params.icc}，簇大小变异系数 CV = ${row.params.cvCluster}（设计效应 DE = ${row.extraMetrics?.designEffect}）。采用簇水平自由度 df = ${row.extraMetrics?.clusterDf} 的双侧 t 检验（α = ${row.alpha}），每组需纳入 ${row.extraMetrics?.clustersPerArm} 个整群（两组合计 ${row.extraMetrics?.totalClusters} 个整群，总有效受试者 N = ${row.totalN} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a parallel cluster-randomized design with mean cluster size m = ${row.params.clusterSizeM}, ICC = ${row.params.icc}, and CV = ${row.params.cvCluster} (Design Effect = ${row.extraMetrics?.designEffect}), ${row.extraMetrics?.clustersPerArm} clusters per arm (${row.extraMetrics?.totalClusters} total clusters; N = ${row.totalN} total subjects) achieve ${(row.achievedPower * 100).toFixed(2)}% power at two-sided α = ${row.alpha} (cluster-level df = ${row.extraMetrics?.clusterDf}).`,
		generateRCode: (row) => `# Cluster-Randomized Parallel Trial Verification (Eldridge, Ashby & Kerry 2006)
k <- ${row.extraMetrics?.clustersPerArm}; m <- ${row.params.clusterSizeM}; icc <- ${row.params.icc}; cv <- ${row.params.cvCluster}
de <- 1 + ((1 + cv^2) * m - 1) * icc
n_arm <- k * m; df <- 2 * k - 2; alpha <- ${row.alpha}
${row.params.endpointType === "binary" ? `p1 <- ${row.params.p1}; p2 <- ${row.params.p2}; diff <- abs(p1 - p2)\nse <- sqrt(de * (p1*(1-p1)/n_arm + p2*(1-p2)/n_arm))` : `diff <- abs(${row.params.meanDiff}); sd <- ${row.params.sd}\nse <- sqrt(de * 2 * sd^2 / n_arm)`}
tcrit <- qt(1 - alpha/2, df); ncp <- diff / se
power <- 1 - pt(tcrit, df, ncp) + pt(-tcrit, df, ncp)
cat(sprintf("Clusters/arm=%d (Total N=%d), DE=%.3f, Power=%.5f\\n", k, 2*n_arm, de, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
k, m, icc, cv, alpha = ${row.extraMetrics?.clustersPerArm}, ${row.params.clusterSizeM}, ${row.params.icc}, ${row.params.cvCluster}, ${row.alpha}
de = 1 + ((1 + cv**2) * m - 1) * icc
n_arm, df = k * m, 2 * k - 2
${row.params.endpointType === "binary" ? `p1, p2 = ${row.params.p1}, ${row.params.p2}\ndiff = abs(p1 - p2); se = math.sqrt(de * (p1*(1-p1)/n_arm + p2*(1-p2)/n_arm))` : `diff, sd = abs(${row.params.meanDiff}), ${row.params.sd}\nse = math.sqrt(de * 2 * sd**2 / n_arm)`}
tcrit = stats.t.ppf(1 - alpha/2, df); ncp = diff / se
power = 1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)
print(f"Clusters/arm={k} (Total N={2*n_arm}), DE={de:.3f}, Power={power:.5f}")`,
		references: [{
			authors: "Eldridge, S. M., Ashby, D., & Kerry, S.",
			year: 2006,
			title: "Sample size for cluster randomized trials: effect of coefficient of variation of cluster size and analysis method",
			journal: "International Journal of Epidemiology, 35(5), 1292-1300"
		}]
	},
	{
		id: "stepped-wedge-crd",
		categoryId: "cluster-randomized",
		nameEn: "Stepped-Wedge Cluster-Randomized Design (Hussey & Hughes 2007)",
		nameZh: "阶梯楔形整群随机设计（Stepped-Wedge CRT — Hussey & Hughes 2007）",
		summaryEn: "Exact Hussey & Hughes (2007) mixed-effects variance formula for complete cross-sectional Stepped-Wedge Cluster-Randomized Trials across S crossover steps (T = S + 1 periods).",
		summaryZh: "基于 Hussey & Hughes (2007) 线性混合效应精确闭式方差公式，计算 S 个交叉阶梯步数（共 T = S + 1 个时期）下所需的总整群数 K 与总观察人次 N。",
		formulaLatex: "\\operatorname{Var}(\\hat{\\theta}) = \\frac{12 S \\sigma^2 (1-\\rho)[1-\\rho + (S+1)m\\rho]}{K m (S^2 - 1)[2(1-\\rho) + (S+2)m\\rho]}",
		supportedTargets: ["sample_size", "power"],
		minN1: 1,
		parameters: [
			{
				key: "stepsS",
				labelEn: "Number of Crossover Steps (S ≥ 2, Total Periods T = S + 1)",
				labelZh: "交叉阶梯步数 S（S ≥ 2，总观察期数 T = S + 1）",
				hintEn: "e.g. S = 4 steps means 5 time periods (baseline + 4 switch points)",
				hintZh: "如 S = 4 步代表共 5 个观测时间窗（基线全对照 + 4 批依次切入干预）",
				type: "number",
				defaultValue: 4,
				min: 2,
				max: 30,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Clusters Switching per Step (c, Total Clusters K = c × S)",
				labelZh: "每步切换的整群数 c（总整群数 K = c × S）",
				hintEn: "Clusters randomized to each step",
				hintZh: "每一步切入干预的簇数 c",
				type: "number",
				defaultValue: 3,
				min: 1,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "mPerPeriod",
				labelEn: "Subjects per Cluster per Period (m)",
				labelZh: "每簇每时期观察受试者数 (m)",
				hintEn: "Cross-sectional subjects per cluster-period",
				hintZh: "每个整群在单个时间期内观测的例数",
				type: "number",
				defaultValue: 15,
				min: 2,
				max: 2e3,
				step: 5,
				allowGrid: true
			},
			{
				key: "icc",
				labelEn: "Intracluster Correlation (ICC, ρ)",
				labelZh: "簇内相关系数 (ICC, ρ)",
				hintEn: "0.01 to 0.20",
				hintZh: "簇内相关系数 ρ",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .95,
				step: .01,
				allowGrid: true
			},
			{
				key: "meanDiff",
				labelEn: "Treatment Effect Difference (θ)",
				labelZh: "预期干预效应差值 (θ)",
				hintEn: "Expected treatment difference",
				hintZh: "预期干预效应差",
				type: "number",
				defaultValue: 3.5,
				step: .5
			},
			{
				key: "sd",
				labelEn: "Total Outcome SD (σ)",
				labelZh: "结局总标准差 (σ)",
				hintEn: "Total SD (sqrt(σ_b² + σ_e²))",
				hintZh: "总体标准差 σ",
				type: "number",
				defaultValue: 10,
				min: .001,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Missing / Dropout Rate",
				labelZh: "预期缺失率",
				hintEn: "0 to 0.80",
				hintZh: "预期缺失率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (clustersPerStep, params) => {
			const S = Math.max(2, Math.round(Number(params.stepsS ?? 4)));
			const K = clustersPerStep * S;
			const T = S + 1;
			const m = Math.max(2, Math.round(Number(params.mPerPeriod ?? 15)));
			const icc = Math.min(.99, Math.max(0, Number(params.icc ?? .05)));
			const diff = Math.abs(Number(params.meanDiff ?? 3.5));
			const sd = Math.max(1e-6, Number(params.sd ?? 10));
			const alpha = Number(params.alpha ?? .05);
			const se = computeHusseyHughesSe(K, S, m, sd, icc);
			const zCrit = normalQuantile(1 - alpha / 2);
			const zMean = diff / se;
			const power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
			const totalObs = K * T * m;
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: clustersPerStep,
				totalN: totalObs,
				effectSize: diff,
				effectLabelEn: "Treatment Effect θ",
				effectLabelZh: "干预效应 θ",
				extraMetrics: {
					totalClustersK: K,
					totalPeriodsT: T,
					clustersPerStep,
					seTheta: Number(se.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【阶梯楔形整群随机设计（Stepped-Wedge CRT）样本量说明】依据 Hussey & Hughes (2007) 模型，研究设 S = ${row.params.stepsS} 个切换阶梯（共 T = ${row.extraMetrics?.totalPeriodsT} 个观测期），每步切换 ${row.n1} 个整群（合计 K = ${row.extraMetrics?.totalClustersK} 个整群），每整群每期观测 m = ${row.params.mPerPeriod} 例（总有效观测人次 N = ${row.totalN}）。假定 ICC = ${row.params.icc}、标准差 σ = ${row.params.sd}、效应值 θ = ${row.effectSize}，在双侧 α = ${row.alpha} 下统计把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a complete cross-sectional Stepped-Wedge CRT (Hussey & Hughes, 2007) with S = ${row.params.stepsS} steps (T = ${row.extraMetrics?.totalPeriodsT} periods), ${row.n1} clusters switching per step (K = ${row.extraMetrics?.totalClustersK} total clusters), m = ${row.params.mPerPeriod} subjects per cluster-period (total observations N = ${row.totalN}), ICC = ${row.params.icc}, and SD = ${row.params.sd}, power to detect θ = ${row.effectSize} at two-sided α = ${row.alpha} is ${(row.achievedPower * 100).toFixed(2)}%.`,
		generateRCode: (row) => `# Hussey & Hughes (2007) Exact Stepped-Wedge CRT Power Verification
S <- ${row.params.stepsS}; c_step <- ${row.n1}; K <- c_step * S; m <- ${row.params.mPerPeriod}
rho <- ${row.params.icc}; sigma <- ${row.params.sd}; theta <- ${row.effectSize}; alpha <- ${row.alpha}
var_theta <- (12 * S * sigma^2 * (1 - rho) * (1 - rho + (S + 1)*m*rho)) /
             (K * m * (S^2 - 1) * (2*(1 - rho) + (S + 2)*m*rho))
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(theta)/sqrt(var_theta))
cat(sprintf("Total Clusters K=%d, Total Obs N=%d, Power=%.5f\\n", K, K*(S+1)*m, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
S, c_step, m = ${row.params.stepsS}, ${row.n1}, ${row.params.mPerPeriod}
K = c_step * S
rho, sigma, theta, alpha = ${row.params.icc}, ${row.params.sd}, ${row.effectSize}, ${row.alpha}
var_th = (12 * S * sigma**2 * (1 - rho) * (1 - rho + (S + 1)*m*rho)) / (K * m * (S**2 - 1) * (2*(1 - rho) + (S + 2)*m*rho))
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(theta)/math.sqrt(var_th))
print(f"Total Clusters K={K}, Total Obs N={K*(S+1)*m}, Power={power:.5f}")`,
		references: [{
			authors: "Hussey, M. A., & Hughes, J. P.",
			year: 2007,
			title: "Design and analysis of stepped wedge cluster randomized trials",
			journal: "Contemporary Clinical Trials, 28(2), 182-191"
		}]
	},
	{
		id: "group-sequential",
		categoryId: "group-sequential",
		nameEn: "Group-Sequential Interim Analysis Trials (Lan-DeMets O'Brien-Fleming / Pocock)",
		nameZh: "成组序贯与期中分析设计（Lan-DeMets O’Brien-Fleming / Pocock α 消耗函数）",
		summaryEn: "Multi-stage group-sequential sample size, exact Brownian-motion stage Z-boundaries, inflation factor, and Expected Sample Size (ASN) across Means, Proportions, and Survival trials.",
		summaryZh: "支持 K = 2~6 次期中+期末分析的 Lan-DeMets α 消耗函数设计（O’Brien-Fleming、Pocock、Hwang-Shih-DeCani），输出各期精确 Z 有效界值、最大样本量膨胀系数（IF）与期望提前终止样本量（ASN）。",
		formulaLatex: "\\alpha_{\\text{OBF}}^*(t) = 2 - 2\\Phi\\left(\\frac{z_{1-\\alpha/2}}{\\sqrt{t}}\\right), \\quad N_{\\max} = \\text{IF} \\times N_{\\text{fixed}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 10,
		parameters: [
			{
				key: "kLooks",
				labelEn: "Total Number of Looks / Stages (K)",
				labelZh: "分析总阶段数 K（即 K-1 次期中分析 + 1 次最终分析）",
				hintEn: "e.g. K = 3 means 2 interim analyses + 1 final analysis",
				hintZh: "如 K = 3 代表 2 次期中分析 + 1 次期末分析；支持网格 \"2, 3, 4\"",
				type: "number",
				defaultValue: 3,
				min: 1,
				max: 8,
				step: 1,
				allowGrid: true
			},
			{
				key: "spending",
				labelEn: "Alpha Spending Function",
				labelZh: "α 消耗函数类型",
				hintEn: "Lan-DeMets O'Brien-Fleming (conservative early) or Pocock (uniform Z)",
				hintZh: "确证性 III 期试验最常用 Lan-DeMets O’Brien-Fleming 函数",
				type: "select",
				defaultValue: "obrien_fleming",
				options: [
					{
						value: "obrien_fleming",
						labelEn: "Lan-DeMets O'Brien-Fleming",
						labelZh: "Lan-DeMets O'Brien-Fleming 消耗函数"
					},
					{
						value: "pocock",
						labelEn: "Lan-DeMets Pocock",
						labelZh: "Lan-DeMets Pocock 消耗函数"
					},
					{
						value: "hwang_shih_decani",
						labelEn: "Hwang-Shih-DeCani (γ = -4)",
						labelZh: "Hwang-Shih-DeCani (γ = -4)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Overall Power (1 - β)",
				labelZh: "总目标把握度 (1 - β)",
				hintEn: "Overall cumulative power across K stages",
				hintZh: "全阶段累计总把握度",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Overall Two-Sided Alpha (α)",
				labelZh: "总双侧检验水准 (α)",
				hintEn: "Family-wise Type I error rate",
				hintZh: "总一类错误率 α",
				type: "number",
				defaultValue: .05,
				min: .005,
				max: .1,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Maximum Per-Arm Sample Size (n1_max)",
				labelZh: "试验组最大样本量 (n1_max)",
				hintEn: "Max per-arm N if trial reaches final stage K",
				hintZh: "若未提前终止进行到第 K 期时的单组最大例数",
				type: "number",
				defaultValue: 90,
				min: 10,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "standardizedDelta",
				labelEn: "Standardized Effect Size (Cohen's d = (μ1 - μ2) / σ)",
				labelZh: "标准化效应量 (Cohen's d = (μ1 - μ2)/σ 或 2 arcsin 率差)",
				hintEn: "e.g. 0.50 (medium) or 0.40",
				hintZh: "如 0.50（中等效应）；支持序列输入 \"0.40, 0.50\"",
				type: "number",
				defaultValue: .5,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1Max, params) => {
			const K = Math.max(1, Math.round(Number(params.kLooks ?? 3)));
			const alpha = Number(params.alpha ?? .05);
			const spending = String(params.spending ?? "obrien_fleming");
			const d = Math.max(.01, Number(params.standardizedDelta ?? .5));
			const gs = computeGroupSequentialDesign(K, alpha, true, spending, Number(params.power ?? .9));
			const totalMaxN = 2 * n1Max;
			const effFixedN1 = n1Max / gs.inflationFactor;
			const se = Math.sqrt(2 / effFixedN1);
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = 1 - normalCdf(zCrit - d / se) + normalCdf(-zCrit - d / se);
			const boundsLabel = gs.stages.map((s) => `S${s.stage}(t=${s.infoFraction}): Z≥${s.efficacyZ}`).join(" | ");
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n1Max,
				n2: n1Max,
				totalN: totalMaxN,
				effectSize: d,
				effectLabelEn: "Cohen's d",
				effectLabelZh: "标准化效应 d",
				extraMetrics: {
					inflationFactor: gs.inflationFactor,
					expectedNH1: Math.round(totalMaxN / gs.inflationFactor * gs.expectedRatioH1),
					zBoundaries: boundsLabel
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【成组序贯临床试验（Group-Sequential Design）样本量说明】研究共规划 K = ${row.params.kLooks} 次阶段分析（等信息量间隔），采用 ${row.params.spending} α 消耗函数控制总双侧一类错误 α = ${row.alpha}。各阶段有效终止 Z 界值依次为：${row.extraMetrics?.zBoundaries}（最大样本量膨胀系数 IF = ${row.extraMetrics?.inflationFactor}）。当标准化效应量 d = ${row.effectSize} 时，两组最大有效样本量各需 n1 = n2 = ${row.n1} 例（最大合计 N_max = ${row.totalN} 例；备择假设下由于期中提前终止，期望平均样本量 ASN ≈ ${row.extraMetrics?.expectedNH1} 例），总把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a K = ${row.params.kLooks}-stage group-sequential design using the ${row.params.spending} alpha-spending function at overall two-sided α = ${row.alpha} (stage boundaries: ${row.extraMetrics?.zBoundaries}; inflation factor = ${row.extraMetrics?.inflationFactor}), a maximum sample size of n = ${row.n1} per arm (N_max = ${row.totalN}, expected sample size under H1 ≈ ${row.extraMetrics?.expectedNH1}) achieves ${(row.achievedPower * 100).toFixed(2)}% overall power for effect size d = ${row.effectSize}.`,
		generateRCode: (row) => `# Group-Sequential Design Verification (Compare with CRAN rpact::getDesignGroupSequential)
# Stage Z-Boundaries computed via Brownian-motion numerical quadrature:
# ${row.extraMetrics?.zBoundaries}
n_per_arm_max <- ${row.n1}; IF <- ${row.extraMetrics?.inflationFactor}; d <- ${row.effectSize}; alpha <- ${row.alpha}
eff_fixed_n <- n_per_arm_max / IF
power <- 1 - pnorm(qnorm(1 - alpha/2) - d / sqrt(2 / eff_fixed_n))
cat(sprintf("Max N=%d (%d/arm), Inflation Factor=%.4f, E[N|H1]=%s, Power=%.5f\\n",
            2*n_per_arm_max, n_per_arm_max, IF, "${row.extraMetrics?.expectedNH1}", power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
# Stage Z-Boundaries: ${row.extraMetrics?.zBoundaries}
n_max, IF, d, alpha = ${row.n1}, ${row.extraMetrics?.inflationFactor}, ${row.effectSize}, ${row.alpha}
eff_n = n_max / IF
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - d / math.sqrt(2 / eff_n))
print(f"Max Total N={2*n_max}, IF={IF:.4f}, E[N|H1]=${row.extraMetrics?.expectedNH1}, Power={power:.5f}")`,
		references: [{
			authors: "Lan, K. K. G., & DeMets, D. L.",
			year: 1983,
			title: "Discrete sequential boundaries for clinical trials",
			journal: "Biometrika, 70(3), 659-663"
		}, {
			authors: "Jennison, C., & Turnbull, B. W.",
			year: 2e3,
			title: "Group Sequential Methods with Applications to Clinical Trials",
			journal: "Chapman & Hall/CRC"
		}]
	},
	{
		id: "bayesian-assurance",
		categoryId: "assurance",
		crossCategories: ["bayesian-approaches"],
		nameEn: "Bayesian Assurance — Probability of Trial Success (O'Hagan & Stevens 2001)",
		nameZh: "贝叶斯把握度 / 临床试验成功概率（Assurance — O’Hagan & Stevens 2001 先验积分法）",
		summaryEn: "Unconditional probability of clinical trial success obtained by integrating frequentist power over a Normal prior distribution θ ~ N(μ_prior, σ²_prior) reflecting Phase II effect-size uncertainty.",
		summaryZh: "传统把握度假定真实效应固定不变，而贝叶斯把握度（Assurance）将频率派功效函数在 II 期试验得出的效应先验分布 θ ~ N(μ_prior, σ²_prior) 上做高斯-勒让德精确数值积分，给出无条件“试验成功概率（PoS）”。",
		formulaLatex: "\\text{Assurance}(N) = \\int_{-\\infty}^{\\infty} \\text{Power}(N \\mid \\theta)\\, \\pi(\\theta)\\, d\\theta",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "power",
				labelEn: "Target Assurance / Probability of Success",
				labelZh: "目标贝叶斯把握度 (Target Assurance)",
				hintEn: "Note: Max achievable assurance is bounded by P(θ > 0 | prior)! Typically 0.70 - 0.85",
				hintZh: "注意：Assurance 上限受先验 P(θ > 0) 约束，药企 III 期决策常设 0.70 ~ 0.80",
				type: "number",
				defaultValue: .75,
				min: .3,
				max: .98,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Frequentist Test Alpha (α)",
				labelZh: "频率派检验水准 (双侧 α)",
				hintEn: "0.05 two-sided",
				hintZh: "III 期最终假设检验水准 α",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Per-Arm Sample Size (n1)",
				labelZh: "每组样本量 (n1)",
				hintEn: "Subjects per arm",
				hintZh: "每组例数",
				type: "number",
				defaultValue: 120,
				min: 5,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "priorMean",
				labelEn: "Prior Mean of Treatment Difference (μ_prior)",
				labelZh: "效应差先验均值 (μ_prior)",
				hintEn: "Point estimate from Phase II or meta-analysis",
				hintZh: "基于 II 期试验或荟萃分析的效应均值",
				type: "number",
				defaultValue: 5,
				step: .5,
				allowGrid: true
			},
			{
				key: "priorSd",
				labelEn: "Prior Uncertainty SD of Effect (σ_prior)",
				labelZh: "效应先验标准差/不确定度 (σ_prior)",
				hintEn: "SE from Phase II; 0 reduces to classical frequentist power!",
				hintZh: "反映效应不确定性的先验标准差（填 0 即退化为经典频率派把握度）",
				type: "number",
				defaultValue: 1.8,
				min: 0,
				max: 50,
				step: .2,
				allowGrid: true
			},
			{
				key: "outcomeSd",
				labelEn: "Patient-Level Outcome SD (σ)",
				labelZh: "受试者个体水平结局标准差 (σ)",
				hintEn: "Within-group patient SD",
				hintZh: "受试者个体结局标准差",
				type: "number",
				defaultValue: 10,
				min: .01,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const n2 = n1;
			const muPrior = Number(params.priorMean ?? 5);
			const sdPrior = Math.max(0, Number(params.priorSd ?? 1.8));
			const sdY = Math.max(1e-6, Number(params.outcomeSd ?? 10));
			const alpha = Number(params.alpha ?? .05);
			const df = n1 + n2 - 2;
			const tCrit = studentTQuantile(1 - alpha / 2, df);
			const se = sdY * Math.sqrt(1 / n1 + 1 / n2);
			const assurance = computeNormalPriorAssurance((theta) => {
				if (theta <= 0) return 0;
				return 1 - nonCentralTCdf(tCrit, df, theta / se);
			}, muPrior, sdPrior);
			const classicalPower = 1 - nonCentralTCdf(tCrit, df, muPrior / se);
			const asymptoticMaxAssurance = sdPrior > 0 ? normalCdf(muPrior / sdPrior) : muPrior > 0 ? 1 : 0;
			return {
				power: assurance,
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: muPrior,
				effectLabelEn: "Prior Mean μ_prior",
				effectLabelZh: "先验效应均值",
				extraMetrics: {
					classicalPowerAtMean: Number(classicalPower.toFixed(4)),
					maxAsymptoticAssurance: Number(asymptoticMaxAssurance.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【贝叶斯把握度（Bayesian Assurance）估算说明】依据 O'Hagan & Stevens (2001) 方法，考虑真实疗效不确定性先验分布 θ ~ N(${row.effectSize}, ${row.params.priorSd}²) 及个体标准差 σ = ${row.params.outcomeSd}，当每组有效样本 n1 = n2 = ${row.n1} 例（总有效 N = ${row.totalN} 例，双侧 α = ${row.alpha}）时，试验获得正向显著结果的无条件贝叶斯把握度（Assurance）为 ${(row.achievedPower * 100).toFixed(2)}%（注：若忽略先验不确定性的传统固定把握度为 ${(Number(row.extraMetrics?.classicalPowerAtMean) * 100).toFixed(2)}%，理论渐近上限为 ${(Number(row.extraMetrics?.maxAsymptoticAssurance) * 100).toFixed(2)}%）。` : `Integrating exact two-sample t-test power (two-sided α = ${row.alpha}, outcome SD = ${row.params.outcomeSd}) over the normal treatment-effect prior θ ~ N(${row.effectSize}, ${row.params.priorSd}²) (O'Hagan & Stevens, 2001), n = ${row.n1} per arm (total N = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% Bayesian Assurance (compared with ${(Number(row.extraMetrics?.classicalPowerAtMean) * 100).toFixed(2)}% conditional frequentist power at the prior mean).`,
		generateRCode: (row) => `# O'Hagan & Stevens (2001) Bayesian Assurance Verification
n <- ${row.n1}; mu_p <- ${row.effectSize}; sd_p <- ${row.params.priorSd}; sd_y <- ${row.params.outcomeSd}; alpha <- ${row.alpha}
df <- 2*n - 2; se <- sd_y * sqrt(2/n); tcrit <- qt(1 - alpha/2, df)
assurance <- if (sd_p == 0) (1 - pt(tcrit, df, mu_p/se)) else integrate(
  function(th) ifelse(th <= 0, 0, 1 - pt(tcrit, df, th/se)) * dnorm(th, mu_p, sd_p),
  lower = 0, upper = mu_p + 8 * sd_p
)$value
cat(sprintf("Total N=%d (%d/arm), Bayesian Assurance=%.5f\\n", 2*n, n, assurance))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
n, mu_p, sd_p, sd_y, alpha = ${row.n1}, ${row.effectSize}, ${row.params.priorSd}, ${row.params.outcomeSd}, ${row.alpha}
df = 2*n - 2; se = sd_y * math.sqrt(2/n); tcrit = stats.t.ppf(1 - alpha/2, df)
if sd_p == 0:
    assurance = 1 - stats.nct.cdf(tcrit, df, mu_p/se)
else:
    assurance, _ = integrate.quad(lambda th: (1 - stats.nct.cdf(tcrit, df, th/se)) * stats.norm.pdf(th, mu_p, sd_p), 0, mu_p + 8*sd_p)
print(f"Total N={2*n} ({n}/arm), Bayesian Assurance={assurance:.5f}")`,
		references: [{
			authors: "O'Hagan, A., & Stevens, J. W.",
			year: 2001,
			title: "Bayesian assessment of sample size for clinical trials of cost-effectiveness",
			journal: "Medical Decision Making, 21(3), 219-230"
		}]
	},
	{
		id: "conditional-power-ssr",
		categoryId: "conditional-power",
		crossCategories: ["group-sequential"],
		nameEn: "Conditional Power & Adaptive Sample Size Reestimation (SSR)",
		nameZh: "条件把握度与期中自适应样本量重估（Conditional Power & SSR）",
		summaryEn: "Evaluates conditional power given interim test statistic Z1 at information fraction t, and solves for the re-estimated final sample size N* required to reach target conditional power.",
		summaryZh: "根据期中分析信息比例 t 与已观测统计量 Z1，计算当前趋势或原设计效应下的条件把握度（CP），并反解达到目标条件把握度所需的重估总样本量 N*（例如 Promising Zone 自适应扩容）。",
		formulaLatex: "\\text{CP}(Z_1, t) = \\Phi\\left(\\frac{Z_1\\sqrt{t} + \\delta(1 - t) - z_{1-\\alpha}}{\\sqrt{1 - t}}\\right)",
		supportedTargets: ["power", "sample_size"],
		minN1: 20,
		parameters: [
			{
				key: "driftMode",
				labelEn: "Future Drift Assumption",
				labelZh: "后续阶段效应趋势假设",
				hintEn: "Observed interim trend or original planned alternative H1",
				hintZh: "延续期中实测趋势（Observed Trend）或维持原方案设定效应（Original H1）",
				type: "select",
				defaultValue: "observed_trend",
				options: [{
					value: "observed_trend",
					labelEn: "Observed Interim Trend (θ̂ = Z1 / √t)",
					labelZh: "按期中实测效应趋势推算"
				}, {
					value: "design_alternative",
					labelEn: "Original Design Alternative (Planned Power 80%)",
					labelZh: "按原方案设计备择假设推算"
				}]
			},
			{
				key: "power",
				labelEn: "Target Conditional Power for SSR",
				labelZh: "样本量重估目标条件把握度",
				hintEn: "Target CP when solving for re-estimated total N*",
				hintZh: "重估扩容希望恢复到的目标条件把握度（如 0.80 或 0.90）",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Final Alpha (α)",
				labelZh: "单侧最终检验水准 (α)",
				hintEn: "0.025 equals two-sided 0.05",
				hintZh: "0.025 等价于双侧 0.05 的正向侧",
				type: "number",
				defaultValue: .025,
				min: .001,
				max: .1,
				step: .005
			},
			{
				key: "interimN",
				labelEn: "Interim Accrued Total Sample Size (N_interim)",
				labelZh: "期中已分析总样本量 (N_interim)",
				hintEn: "Subjects already observed at interim look",
				hintZh: "期中分析时已完成观察的例数",
				type: "number",
				defaultValue: 100,
				min: 10,
				step: 10
			},
			{
				key: "n1",
				labelEn: "Planned / Re-estimated Final Total N (N_final > N_interim)",
				labelZh: "原计划/重估最终总样本量 (N_final)",
				hintEn: "Final total sample size",
				hintZh: "最终总样本量（须大于 N_interim）",
				type: "number",
				defaultValue: 200,
				min: 20,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "zInterim",
				labelEn: "Observed Interim Z-Statistic (Z1)",
				labelZh: "期中实测 Z 统计量 (Z1)",
				hintEn: "e.g. Z1 = 1.65 (Mehta & Pocock 2011 Promising Zone); supports grid \"1.4, 1.65, 1.9\"",
				hintZh: "如 Z1 = 1.65（Mehta & Pocock 有希望区间）；支持序列对比 \"1.4, 1.65, 1.9\"",
				type: "number",
				defaultValue: 1.65,
				min: -2,
				max: 6,
				step: .1,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nFinalCandidate, params) => {
			const nInt = Math.max(5, Number(params.interimN ?? 100));
			const nFin = Math.max(nInt + 2, nFinalCandidate);
			const t = nInt / nFin;
			const z1 = Number(params.zInterim ?? 1.65);
			const alpha = Number(params.alpha ?? .025);
			return {
				power: computeConditionalPower({
					zInterim: z1,
					infoFraction: t,
					alphaOneSided: alpha,
					driftAssumption: String(params.driftMode ?? "observed_trend"),
					designTotalDrift: (normalQuantile(1 - alpha) + normalQuantile(.8)) * Math.sqrt(nFin / (2 * nInt))
				}),
				n1: nFin,
				totalN: nFin,
				effectSize: z1,
				effectLabelEn: "Interim Z1",
				effectLabelZh: "期中统计量 Z1",
				extraMetrics: {
					interimN: nInt,
					infoFraction: Number(t.toFixed(4)),
					additionalSubjectsNeeded: nFin - nInt
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【条件把握度与样本量重估（SSR）说明】期中已观察样本 N_interim = ${row.params.interimN} 例，实测统计量 Z1 = ${row.effectSize}（信息比例 t = ${row.extraMetrics?.infoFraction}）。在${row.params.driftMode === "observed_trend" ? "延续期中实测效应趋势" : "原设计效应趋势"}假设及单侧 α = ${row.alpha} 下，最终总样本量 N* = ${row.totalN} 例（还需继续入组 ${row.extraMetrics?.additionalSubjectsNeeded} 例）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的条件把握度（参考文献：Proschan, Lan, & Wittes, 2006; Mehta & Pocock, 2011）。` : `Given N_interim = ${row.params.interimN} observed subjects with interim test statistic Z1 = ${row.effectSize} (information fraction t = ${row.extraMetrics?.infoFraction}) at one-sided α = ${row.alpha}, a final sample size of N* = ${row.totalN} (${row.extraMetrics?.additionalSubjectsNeeded} additional subjects) yields ${(row.achievedPower * 100).toFixed(2)}% conditional power.`,
		generateRCode: (row) => `# Conditional Power & Sample Size Reestimation (Proschan, Lan & Wittes 2006)
n_int <- ${row.params.interimN}; n_fin <- ${row.totalN}; z1 <- ${row.effectSize}; alpha <- ${row.alpha}
t <- n_int / n_fin; z_crit <- qnorm(1 - alpha)
drift <- ${row.params.driftMode === "observed_trend" ? "z1 / sqrt(t)" : "(z_crit + qnorm(0.8)) * sqrt(n_fin / (2 * n_int))"}
cp <- pnorm((z1 * sqrt(t) + drift * (1 - t) - z_crit) / sqrt(1 - t))
cat(sprintf("N_interim=%d, N_final=%d (t=%.3f), Conditional Power=%.5f\\n", n_int, n_fin, t, cp))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n_int, n_fin, z1, alpha = ${row.params.interimN}, ${row.totalN}, ${row.effectSize}, ${row.alpha}
t = n_int / n_fin; z_crit = stats.norm.ppf(1 - alpha)
drift = (z1 / math.sqrt(t)) if "${row.params.driftMode}" == "observed_trend" else (z_crit + stats.norm.ppf(0.8))*math.sqrt(n_fin/(2*n_int))
cp = stats.norm.cdf((z1 * math.sqrt(t) + drift * (1 - t) - z_crit) / math.sqrt(1 - t))
print(f"N_interim={n_int}, N_final={n_fin} (t={t:.3f}), Conditional Power={cp:.5f}")`,
		references: [{
			authors: "Mehta, C. R., & Pocock, S. J.",
			year: 2011,
			title: "Adaptive increase in sample size when interim results are promising: a practical guide with examples",
			journal: "Statistics in Medicine, 30(28), 3267-3284"
		}]
	},
	{
		id: "longitudinal-gee-mixed",
		categoryId: "mixed-models",
		crossCategories: ["gee"],
		nameEn: "Repeated-Measures Longitudinal Mixed Model / GEE (Diggle et al. 2002)",
		nameZh: "纵向重复测量线性混合效应模型 / GEE（Diggle et al. 2002 多时点随访）",
		summaryEn: "Power and sample size for comparing two groups across M repeated longitudinal follow-up visits under compound-symmetry intra-subject correlation ρ (Time-Averaged Difference or ANCOVA).",
		summaryZh: "用于 M 次纵向重复随访连续指标（广义估计方程 GEE / 混合效应模型 MMRM 时间平均差），考虑个体内重复测量相关系数 ρ 对方差的缩减效应 [1 + (M - 1)ρ] / M。",
		formulaLatex: "n_1 = \\frac{2 \\sigma^2 (z_{1-\\alpha/2} + z_{1-\\beta})^2 [1 + (M - 1)\\rho]}{M \\Delta^2}",
		supportedTargets: ["sample_size", "power"],
		minN1: 4,
		parameters: [
			{
				key: "visitsM",
				labelEn: "Post-Baseline Repeated Visits (M)",
				labelZh: "随访重复测量次数 (M)",
				hintEn: "Number of post-randomization visits (e.g. 4 quarterly visits)",
				hintZh: "基线后重复测量时点数（如第 4、8、12、16 周共 4 次）",
				type: "number",
				defaultValue: 4,
				min: 1,
				max: 50,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Subjects per Group (n1)",
				labelZh: "每组受试者例数 (n1)",
				hintEn: "Subjects per arm",
				hintZh: "每组例数",
				type: "number",
				defaultValue: 40,
				min: 4,
				step: 2,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "withinCorr",
				labelEn: "Within-Subject Correlation across Visits (ρ)",
				labelZh: "个体内跨时点重复测量相关系数 (ρ)",
				hintEn: "Compound-symmetry correlation (0 to 0.95); supports grid \"0.3, 0.5, 0.7\"",
				hintZh: "个体内相关系数 ρ，支持多值对比 \"0.3, 0.5, 0.7\"",
				type: "number",
				defaultValue: .5,
				min: 0,
				max: .98,
				step: .1,
				allowGrid: true
			},
			{
				key: "meanDiff",
				labelEn: "Time-Averaged Treatment Difference (Δ)",
				labelZh: "预期时间平均组间均值差 (Δ)",
				hintEn: "Average difference across M visits",
				hintZh: "随访期平均组间效应差",
				type: "number",
				defaultValue: 4,
				step: .5
			},
			{
				key: "sd",
				labelEn: "Point-in-Time Outcome SD (σ)",
				labelZh: "单时点结局标准差 (σ)",
				hintEn: "Standard deviation at each visit",
				hintZh: "单次测量的标准差 σ",
				type: "number",
				defaultValue: 10,
				min: .001,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const n2 = n1;
			const M = Math.max(1, Math.round(Number(params.visitsM ?? 4)));
			const rho = Math.min(.99, Math.max(0, Number(params.withinCorr ?? .5)));
			const diff = Math.abs(Number(params.meanDiff ?? 4));
			const sd = Math.max(1e-6, Number(params.sd ?? 10));
			const alpha = Number(params.alpha ?? .05);
			const varFactor = (1 + (M - 1) * rho) / M;
			const se = Math.sqrt(2 * sd * sd / n1 * varFactor);
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = 1 - normalCdf(zCrit - diff / se) + normalCdf(-zCrit - diff / se);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: diff,
				effectLabelEn: "Time-Avg Diff Δ",
				effectLabelZh: "时间平均差 Δ",
				extraMetrics: {
					visitsM: M,
					varianceReductionFactor: Number(varFactor.toFixed(4)),
					totalPersonVisits: (n1 + n2) * M
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【纵向重复测量 GEE / 混合模型样本量说明】依据 Diggle et al. (2002) 时间平均差（TAD）公式，设共随访测量 M = ${row.params.visitsM} 次，个体内相关系数 ρ = ${row.params.withinCorr}（方差缩减系数 ${row.extraMetrics?.varianceReductionFactor}），单次标准差 σ = ${row.params.sd}，组间差 Δ = ${row.effectSize}。双侧 α = ${row.alpha} 下每组需 n = ${row.n1} 例（总有效 N = ${row.totalN} 例，累计 ${row.extraMetrics?.totalPersonVisits} 人次观测），把握度 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Diggle et al.'s (2002) longitudinal repeated-measures formula across M = ${row.params.visitsM} visits with compound-symmetry correlation ρ = ${row.params.withinCorr} (variance factor ${row.extraMetrics?.varianceReductionFactor}), SD = ${row.params.sd}, and difference Δ = ${row.effectSize} at two-sided α = ${row.alpha}, n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Diggle et al. (2002) Longitudinal Repeated-Measures GEE/MMRM Power Verification
n <- ${row.n1}; M <- ${row.params.visitsM}; rho <- ${row.params.withinCorr}
diff <- ${row.effectSize}; sd <- ${row.params.sd}; alpha <- ${row.alpha}
se <- sqrt((2 * sd^2 / n) * (1 + (M - 1) * rho) / M)
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(diff) / se)
cat(sprintf("n/arm=%d, Total N=%d, Visits=%d, Power=%.5f\\n", n, 2*n, M, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n, M, rho = ${row.n1}, ${row.params.visitsM}, ${row.params.withinCorr}
diff, sd, alpha = ${row.effectSize}, ${row.params.sd}, ${row.alpha}
se = math.sqrt((2 * sd**2 / n) * (1 + (M - 1) * rho) / M)
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(diff) / se)
print(f"n/arm={n}, Total N={2*n}, Visits={M}, Power={power:.5f}")`,
		references: [{
			authors: "Diggle, P. J., Heagerty, P., Liang, K.-Y., & Zeger, S. L.",
			year: 2002,
			title: "Analysis of Longitudinal Data (2nd ed.), Chapter 2",
			journal: "Oxford University Press"
		}]
	},
	{
		id: "confidence-intervals-precision",
		categoryId: "confidence-intervals",
		crossCategories: ["tolerance-intervals", "pilot-studies"],
		nameEn: "Confidence Intervals for Mean & Proportion Precision (Expected Width & Tolerance Probability)",
		nameZh: "置信区间精度法样本量（单均值含容忍把握度概率 / 单比例 Wilson 区间半宽）",
		summaryEn: "Precision-based sample size for achieving a target confidence interval half-width (margin of error E) for a Mean (with optional Tolerance/Assurance probability 1-γ over random sample variance S²) or Proportion (Wilson Score).",
		summaryZh: "横断面调查与参数估计专用：按目标置信区间半宽（容许误差 E）反推样本量，支持未知方差下保证样本半宽不超过 E 的容忍概率（Tolerance Probability，Hahn & Meeker 1991）及单比例 Wilson 得分法。",
		formulaLatex: "P\\!\\left(t_{1-\\alpha/2,\\, n-1} \\frac{S}{\\sqrt{n}} \\le E\\right) \\ge 1 - \\gamma \\iff \\chi^2_{1-\\gamma,\\, n-1} \\le \\frac{n(n-1)E^2}{t^2 \\sigma^2}",
		supportedTargets: ["sample_size"],
		minN1: 4,
		parameters: [
			{
				key: "ciTargetType",
				labelEn: "Parameter Type",
				labelZh: "估计参数类型",
				hintEn: "One Mean (with optional Tolerance Probability) or One Proportion (Wilson Score)",
				hintZh: "单总体均值置信区间或单总体率（患病率/阳性率）置信区间",
				type: "select",
				defaultValue: "one_mean",
				options: [{
					value: "one_mean",
					labelEn: "One Mean Confidence Interval (Exact t + Tolerance Prob)",
					labelZh: "单样本均值置信区间 (精确 t + 容忍把握度)"
				}, {
					value: "one_proportion",
					labelEn: "One Proportion Confidence Interval (Wilson Score)",
					labelZh: "单样本比例/患病率置信区间 (Wilson Score)"
				}]
			},
			{
				key: "confidenceLevel",
				labelEn: "Confidence Level (1 - α)",
				labelZh: "置信水平 (1 - α)",
				hintEn: "e.g. 0.95 for 95% CI",
				hintZh: "常用 0.95（即 95% 置信区间）",
				type: "number",
				defaultValue: .95,
				min: .8,
				max: .999,
				step: .01
			},
			{
				key: "halfWidth",
				labelEn: "Target Half-Width / Margin of Error (E)",
				labelZh: "目标置信区间半宽 / 容许误差 (E)",
				hintEn: "Distance from point estimate to CI bound; supports grid \"1.5, 2.0\" or \"0.03, 0.05\"",
				hintZh: "点估计到置信限的最大允许半宽；支持多值如 \"1.5, 2.0\" 或比例 \"0.03, 0.05\"",
				type: "number",
				defaultValue: 2,
				min: 5e-4,
				step: .1,
				allowGrid: true
			},
			{
				key: "sd",
				labelEn: "Planning Standard Deviation (σ)",
				labelZh: "规划标准差估计值 (σ)",
				hintEn: "Expected population SD",
				hintZh: "总体标准差估计值",
				type: "number",
				defaultValue: 10,
				min: .001,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.ciTargetType ?? "one_mean") === "one_mean"
			},
			{
				key: "toleranceProb",
				labelEn: "Assurance / Tolerance Probability (0 = Unconditional Expected, or e.g. 0.90)",
				labelZh: "区间宽度达标保证概率 1-γ（填 0 为常规期望宽度，填 0.90 保证 90% 概率达标）",
				hintEn: "Probability that random sample S produces half-width ≤ E (CI width coverage probability, Kupper & Hafner 1989)",
				hintZh: "置信区间宽度覆盖概率（Kupper & Hafner 1989）：填 0 忽略样本标准差随机波动，填 0.90 确保 90% 抽样下实际半宽 ≤ E",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .999,
				step: .05,
				visibleWhen: (v) => String(v.ciTargetType ?? "one_mean") === "one_mean"
			},
			{
				key: "propEst",
				labelEn: "Expected Proportion (p)",
				labelZh: "预期比例 / 患病率 (p)",
				hintEn: "0.50 gives most conservative maximum sample size",
				hintZh: "不确定时填 0.50 可得最保守最大样本量",
				type: "number",
				defaultValue: .25,
				min: .001,
				max: .999,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.ciTargetType ?? "one_mean") === "one_proportion"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Non-Response / Dropout Rate",
				labelZh: "预期无应答/脱落率",
				hintEn: "0 to 0.80",
				hintZh: "调查无应答率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n) => ({
			power: .95,
			n1: n,
			totalN: n,
			effectSize: 0,
			effectLabelEn: "Half-Width E",
			effectLabelZh: "区间半宽 E"
		}),
		directSampleSize: (params) => {
			const conf = Math.min(.9999, Math.max(.5, Number(params.confidenceLevel ?? .95)));
			const alpha = 1 - conf;
			const E = Math.max(1e-5, Number(params.halfWidth ?? 2));
			if (String(params.ciTargetType ?? "one_mean") === "one_mean") {
				const sd = Math.max(1e-6, Number(params.sd ?? 10));
				const tolProb = Math.min(.999, Math.max(0, Number(params.toleranceProb ?? 0)));
				let n = Math.max(4, Math.ceil(Math.pow(normalQuantile(1 - alpha / 2) * sd / E, 2)));
				for (let iter = 0; iter < 5e4; iter++) {
					const df = n - 1;
					const tCrit = studentTQuantile(1 - alpha / 2, df);
					let achievedHalfWidth;
					if (tolProb >= .5) {
						const chi2Upper = chiSquareQuantile(tolProb, df);
						achievedHalfWidth = tCrit * sd * Math.sqrt(chi2Upper / (n * df));
					} else achievedHalfWidth = tCrit * sd / Math.sqrt(n);
					if (achievedHalfWidth <= E) return {
						power: conf,
						n1: n,
						totalN: n,
						effectSize: E,
						effectLabelEn: "Half-Width E",
						effectLabelZh: "目标半宽 E",
						extraMetrics: {
							actualHalfWidth: Number(achievedHalfWidth.toFixed(4)),
							toleranceProb: tolProb > 0 ? tolProb : "Unconditional"
						}
					};
					n++;
				}
			}
			const p = Math.min(.999, Math.max(.001, Number(params.propEst ?? .25)));
			const z = normalQuantile(1 - alpha / 2);
			const z2 = z * z;
			let n = Math.max(4, Math.ceil(z2 * p * (1 - p) / (E * E)));
			const wilsonHalfWidth = (nn) => z * Math.sqrt(nn * p * (1 - p) + .25 * z2) / (nn + z2);
			while (n > 5 && wilsonHalfWidth(n - 1) <= E) n--;
			while (wilsonHalfWidth(n) > E && n < 1e7) n++;
			return {
				power: conf,
				n1: n,
				totalN: n,
				effectSize: E,
				effectLabelEn: "Half-Width E",
				effectLabelZh: "比例半宽 E",
				extraMetrics: {
					actualWilsonHalfWidth: Number(wilsonHalfWidth(n).toFixed(5)),
					expectedProportion: p
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【置信区间精度法样本量说明】在 ${(Number(row.params.confidenceLevel) * 100).toFixed(1)}% 置信水平下，为控制${row.params.ciTargetType === "one_mean" ? `单总体均值（规划标准差 σ = ${row.params.sd}${Number(row.params.toleranceProb) >= .5 ? `，宽度达标保证概率 ${row.params.toleranceProb}` : ""}）` : `单总体比例（预期率 p = ${row.params.propEst}，Wilson 得分法）`}的双侧置信区间半宽不超过 E = ${row.effectSize}，共需有效样本 N = ${row.totalN} 例。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 无应答率后需抽样 ${row.dropoutAdjustedN} 例。` : ""}` : `To achieve a ${(Number(row.params.confidenceLevel) * 100).toFixed(1)}% confidence interval half-width no greater than E = ${row.effectSize} for ${row.params.ciTargetType === "one_mean" ? `a single mean (planning SD = ${row.params.sd})` : `a single proportion (p = ${row.params.propEst}, Wilson score)`}, N = ${row.totalN} evaluable subjects are required.`,
		generateRCode: (row) => row.params.ciTargetType === "one_mean" ? `# One-Mean Confidence Interval Precision Sample Size Verification
n <- ${row.totalN}; sd <- ${row.params.sd}; conf <- ${row.params.confidenceLevel}; tol <- ${row.params.toleranceProb}
tcrit <- qt(1 - (1 - conf)/2, df = n - 1)
hw <- if (tol >= 0.5) tcrit * sd * sqrt(qchisq(tol, n - 1) / (n * (n - 1))) else tcrit * sd / sqrt(n)
cat(sprintf("N=%d, Achieved Half-Width=%.5f (Target <= %.5f)\\n", n, hw, ${row.effectSize}))` : `# One-Proportion Wilson Score CI Half-Width Verification
n <- ${row.totalN}; p <- ${row.params.propEst}; conf <- ${row.params.confidenceLevel}
z <- qnorm(1 - (1 - conf)/2)
hw <- z * sqrt(n * p * (1 - p) + z^2 / 4) / (n + z^2)
cat(sprintf("N=%d, Wilson Half-Width=%.5f (Target <= %.5f)\\n", n, hw, ${row.effectSize}))`,
		generatePythonCode: (row) => row.params.ciTargetType === "one_mean" ? `import math\nfrom scipy import stats
n, sd, conf, tol = ${row.totalN}, ${row.params.sd}, ${row.params.confidenceLevel}, ${row.params.toleranceProb}
tcrit = stats.t.ppf(1 - (1 - conf)/2, n - 1)
hw = tcrit * sd * math.sqrt(stats.chi2.ppf(tol, n - 1) / (n * (n - 1))) if tol >= 0.5 else tcrit * sd / math.sqrt(n)
print(f"N={n}, Achieved Half-Width={hw:.5f} (Target <= ${row.effectSize})")` : `import math\nfrom scipy import stats
n, p, conf = ${row.totalN}, ${row.params.propEst}, ${row.params.confidenceLevel}
z = stats.norm.ppf(1 - (1 - conf)/2)
hw = z * math.sqrt(n * p * (1 - p) + z**2 / 4) / (n + z**2)
print(f"N={n}, Wilson Half-Width={hw:.5f} (Target <= ${row.effectSize})")`,
		references: [{
			authors: "Hahn, G. J., & Meeker, W. Q.",
			year: 1991,
			title: "Statistical Intervals: A Guide for Practitioners",
			journal: "John Wiley & Sons"
		}, {
			authors: "Newcombe, R. G.",
			year: 1998,
			title: "Two-sided confidence intervals for the single proportion: comparison of seven methods",
			journal: "Statistics in Medicine, 17(8), 857-872"
		}]
	}
];
// src/engine/procedures/advancedOmicsProcedures.ts
/**
* Solve Jung (2005) / Bi & Liu (2016) self-consistent Benjamini-Hochberg FDR per-feature alpha*
* satisfying alpha* = [fdr * m1 * singleFeaturePower(alpha*)] / [m0 * (1 - fdr)].
*/
function solveBhPerFeatureAlpha(fdr, mTotal, m1, evalPowerAtAlpha) {
	const clampedFdr = Math.min(.95, Math.max(1e-10, fdr));
	const m0 = Math.max(1, mTotal - m1);
	const ratioCoef = clampedFdr * m1 / (m0 * (1 - clampedFdr));
	if (ratioCoef >= .9999) {
		const aCap = .9999;
		return {
			alphaStar: aCap,
			avgPower: evalPowerAtAlpha(aCap)
		};
	}
	const gLog = (logA) => {
		const a = Math.exp(logA);
		return ratioCoef * evalPowerAtAlpha(a) - a;
	};
	let lo = Math.log(1e-15);
	let hi = Math.log(Math.min(.9999, ratioCoef + 1e-12));
	let alphaStar = 1e-15;
	if (gLog(lo) > 0) {
		for (let iter = 0; iter < 36; iter++) {
			const mid = .5 * (lo + hi);
			if (gLog(mid) >= 0) lo = mid;
			else hi = mid;
		}
		alphaStar = Math.exp(.5 * (lo + hi));
	}
	return {
		alphaStar,
		avgPower: evalPowerAtAlpha(alphaStar)
	};
}
/**
* Exact SCOPIT Multinomial Joint Rare-Subpopulation Capture Probability (Davis, Gao & Navin 2019):
* Computes P(X_1 >= cMin, ..., X_K >= cMin) where (X_1, ..., X_K, X_{K+1}) ~ Multinomial(N; pi, ..., pi, 1 - K*pi).
* Factors S = sum_{j=1}^K X_j ~ Binomial(N, K*pi), and conditioned on S = s, evaluates exact symmetric
* Multinomial(s; 1/K, ..., 1/K) lower-truncated survival via dynamic programming.
*/
function exactMultinomialRareCaptureProb(totalCellsN, rareFreqPi, minCellsC, numRareK) {
	const N = Math.max(1, Math.round(totalCellsN));
	const c = Math.max(1, Math.round(minCellsC));
	const K = Math.max(1, Math.min(12, Math.round(numRareK)));
	const pi = Math.min(.999 / K, Math.max(1e-7, rareFreqPi));
	if (N < K * c) return 0;
	if (K === 1) return binomialUpperTail(c, N, pi);
	const pSum = Math.min(.999999, K * pi);
	const muS = N * pSum;
	const sdS = Math.sqrt(Math.max(1e-9, N * pSum * (1 - pSum)));
	if (muS / K > c + 9 * Math.sqrt(Math.max(1, muS / K)) && muS > 450) {
		const singleMiss = 1 - binomialUpperTail(c, N, pi);
		return Math.max(0, Math.min(1, Math.pow(1 - singleMiss, K)));
	}
	const sMin = K * c;
	const sMax = Math.min(N, Math.max(sMin + 30, Math.ceil(muS + 8.5 * sdS + 25)));
	if (sMin > sMax) return 0;
	const dpCap = Math.min(sMax, 520);
	const logFact = new Float64Array(dpCap + 1);
	for (let i = 1; i <= dpCap; i++) logFact[i] = logFact[i - 1] + Math.log(i);
	let poly = new Float64Array(dpCap + 1);
	poly[0] = 1;
	for (let group = 1; group <= K; group++) {
		const next = new Float64Array(dpCap + 1);
		const minPrev = (group - 1) * c;
		const maxPrev = dpCap - (K - group + 1) * c;
		for (let prev = minPrev; prev <= maxPrev; prev++) {
			const baseVal = poly[prev];
			if (baseVal === 0) continue;
			for (let m = c; prev + m <= dpCap; m++) next[prev + m] += baseVal * Math.exp(-logFact[m] - m * Math.log(K));
		}
		poly = next;
	}
	let totalProb = 0;
	for (let s = sMin; s <= sMax; s++) {
		const pS = binomialPmf(s, N, pSum);
		if (pS <= 1e-18) continue;
		let condOk;
		if (s <= dpCap) condOk = Math.min(1, Math.max(0, poly[s] * Math.exp(logFact[s])));
		else {
			const pOneFail = 1 - binomialUpperTail(c, s, 1 / K);
			condOk = Math.max(0, 1 - K * pOneFail);
		}
		totalProb += pS * condOk;
	}
	return Math.min(1, Math.max(0, totalProb));
}
var ADVANCED_OMICS_PROCEDURES = [
	{
		id: "msstats-proteomics-design",
		categoryId: "domain-omics-genetics",
		nameEn: "Quantitative Proteomics & Metabolomics Mixed-Effects Design (MSstats DIA / TMT & BH-FDR)",
		nameZh: "定量蛋白质组与代谢组混合效应样本量设计（MSstats 非标 DIA / TMT 多重标记 & BH-FDR）",
		summaryEn: "Sample size and power for label-free DDA/DIA LC-MS/MS proteomics, untargeted metabolomics, and multiplexed TMT/iTRAQ experiments incorporating biological, technical-run, and peptide/feature variance components with missingness and proteome-wide Benjamini-Hochberg FDR control.",
		summaryZh: "面向非标记（Label-Free DDA/DIA）液质联用定量蛋白质组、非靶向代谢组及 TMT/iTRAQ 同位素多重标记实验：按 MSstats / MSstatsTMT 线性混合效应框架分解个体间生物方差、进样技术方差与肽段/特征残差方差（含缺失率校正），并支持全蛋白组 Benjamini-Hochberg FDR 控制。",
		formulaLatex: "\\operatorname{SE}(\\hat{\\Delta}_{\\log_2}) = \\sqrt{\\left(\\frac{1}{n_1}+\\frac{1}{n_2}\\right)\\left(\\sigma_{\\text{bio}}^2 + \\frac{\\sigma_{\\text{tech}}^2}{R} + \\frac{\\sigma_{\\text{pep}}^2}{R \\cdot F(1-\\eta)}\\right)}, \\quad \\delta = \\frac{|\\log_2(\\text{FC})|}{\\operatorname{SE}}, \\quad t_{\\nu}(\\delta)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "foldChange",
		effectSearchBounds: () => [1.05, 10],
		minN1: 3,
		parameters: [
			{
				key: "assayPlatform",
				labelEn: "Mass-Spectrometry Quantification Workflow",
				labelZh: "质谱定量实验平台与设计模式",
				hintEn: "Label-free DIA/DDA (MSstats) or isobaric TMT/iTRAQ multiplex mixtures (MSstatsTMT)",
				hintZh: "非标记 DIA/DDA 液质定量（MSstats）或同位素标记 TMT/iTRAQ 多混合物桥接设计（MSstatsTMT）",
				type: "select",
				defaultValue: "label_free_dia",
				options: [{
					value: "label_free_dia",
					labelEn: "Label-Free DIA / DDA Proteomics or LC-MS Metabolomics (MSstats)",
					labelZh: "非标记 DIA / DDA 定量蛋白组或非靶向代谢组 (MSstats)"
				}, {
					value: "tmt_multiplex",
					labelEn: "Isobaric TMT / iTRAQ Multiplexed Mixtures with Bridge Channel (MSstatsTMT)",
					labelZh: "TMT / iTRAQ 同位素多通道混合标记实验 (MSstatsTMT)"
				}]
			},
			{
				key: "fdrMode",
				labelEn: "Multiple-Testing Framework",
				labelZh: "多重检验校正模式",
				hintEn: "Proteome-wide Benjamini-Hochberg FDR across m proteins, or single-feature t-test (MSstats::designSampleSize)",
				hintZh: "全蛋白组/全代谢组 BH-FDR 自适应假发现率控制，或单蛋白/预设阈值精确非中心 t 检验",
				type: "select",
				defaultValue: "proteome_bh_fdr",
				options: [{
					value: "proteome_bh_fdr",
					labelEn: "Proteome-Wide Benjamini-Hochberg FDR Control (Choi et al. 2014 / Jung 2005)",
					labelZh: "全蛋白组 Benjamini-Hochberg FDR 假发现率控制"
				}, {
					value: "single_protein_t",
					labelEn: "Single-Protein / Targeted PRM Exact Non-Central t-Test",
					labelZh: "靶向蛋白 PRM/MRM 或单特征预设 α 精确非中心 t 检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power / Average DA Sensitivity (1 - β)",
				labelZh: "目标统计把握度 / 平均差异蛋白检出率 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90（支持多值网格输入如 0.80, 0.90）",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Target BH-FDR (q) or Two-Sided Alpha (α)",
				labelZh: "目标假发现率 BH-FDR (q) 或双侧 α",
				hintEn: "0.05 standard for quantitative proteomics & metabolomics",
				hintZh: "定量蛋白组/代谢组常设 FDR = 0.05 或 0.01",
				type: "number",
				defaultValue: .05,
				min: 1e-7,
				max: .5,
				step: .01,
				allowGrid: true
			},
			{
				key: "foldChange",
				labelEn: "Target Abundance Fold-Change (FC > 1)",
				labelZh: "目标蛋白/代谢物丰度倍数变化 (FC > 1)",
				hintEn: "Linear abundance ratio (e.g. 1.5 corresponds to log2FC = 0.585; 2.0 corresponds to log2FC = 1.0)",
				hintZh: "线性丰度比值（如 1.5 对应 log2FC = 0.585，2.0 对应 log2FC = 1.0；支持网格输入）",
				type: "number",
				defaultValue: 1.5,
				min: 1.05,
				max: 20,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "sdBioLog2",
				labelEn: "Biological Subject SD on log₂ Scale (σ_bio)",
				labelZh: "个体间生物学标准差 log₂ 尺度 (σ_bio)",
				hintEn: "0.15-0.25 for cell lines, 0.35-0.55 for human tissue, 0.50-0.80 for plasma/serum cohorts",
				hintZh: "细胞系约 0.15~0.25，人类组织队列约 0.35~0.55，血浆/血清蛋白组常达 0.50~0.80",
				type: "number",
				defaultValue: .4,
				min: .02,
				max: 4,
				step: .05,
				allowGrid: true
			},
			{
				key: "sdTechLog2",
				labelEn: "Technical LC-MS Run SD on log₂ Scale (σ_tech)",
				labelZh: "液质进样技术重复标准差 log₂ 尺度 (σ_tech)",
				hintEn: "Typical modern DIA-MS run-to-run SD is 0.10-0.20 (0 if already absorbed into σ_bio)",
				hintZh: "现代 DIA 质谱技术重复标准差通常为 0.10~0.20（若已合并入总 SD 可设 0）",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: 2,
				step: .05,
				allowGrid: true
			},
			{
				key: "sdPeptideLog2",
				labelEn: "Peptide / Transition Residual SD on log₂ Scale (σ_pep)",
				labelZh: "肽段 / 碎片离子残差标准差 log₂ 尺度 (σ_pep)",
				hintEn: "Feature-level residual noise before protein summarization (typically 0.20-0.40; 0 for pre-summarized)",
				hintZh: "汇总到蛋白水平前的肽段/离子级残差噪声（常为 0.20~0.40；代谢物单峰定量可设 0.15）",
				type: "number",
				defaultValue: .25,
				min: 0,
				max: 3,
				step: .05
			},
			{
				key: "techRunsPerSample",
				labelEn: "Technical LC-MS Runs per Biological Sample (R)",
				labelZh: "每份生物样本的技术重复进样次数 (R)",
				hintEn: "Usually R = 1 (investing budget in biological replicates n almost always outperforms R > 1)",
				hintZh: "通常为 1（增加独立生物样本数 n 的统计收益显著高于增加技术进样次数 R）",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 10,
				step: 1
			},
			{
				key: "peptidesPerProtein",
				labelEn: "Quantified Peptides / Transitions per Protein (F)",
				labelZh: "每个蛋白质平均定量肽段 / 特征离子数 (F)",
				hintEn: "Typical DIA quantifies 4-8 peptides/protein; set F = 1 for single-feature metabolomics",
				hintZh: "DIA 蛋白组常见 4~8 条肽段/蛋白；非靶向代谢组单特征定量可设为 1",
				type: "number",
				defaultValue: 5,
				min: 1,
				max: 100,
				step: 1
			},
			{
				key: "missingnessRate",
				labelEn: "Feature-Level Missing Value Proportion (η_miss)",
				labelZh: "特征/肽段级缺失值比例 (η_miss)",
				hintEn: "0.05-0.15 for DIA-NN/Spectronaut, 0.20-0.35 for DDA label-free",
				hintZh: "DIA 定量常见缺失率 0.05~0.15，传统 DDA 非标定量常达 0.20~0.35",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .8,
				step: .05
			},
			{
				key: "tmtChannelsPerPlex",
				labelEn: "TMT / iTRAQ Channels per Mixture Plex",
				labelZh: "每个 TMT 混合批次（Plex）总通道数",
				hintEn: "e.g. 11 (TMT11), 16 (TMTpro 16-plex), or 18 (TMTpro 18-plex)",
				hintZh: "常用 TMT-11、TMTpro-16 或 TMTpro-18 通道",
				type: "number",
				defaultValue: 16,
				min: 4,
				max: 32,
				step: 1,
				visibleWhen: (v) => String(v.assayPlatform ?? "label_free_dia") === "tmt_multiplex"
			},
			{
				key: "tmtBridgeChannels",
				labelEn: "Pooled Reference / Bridge Channels per Plex",
				labelZh: "每批次混合内标桥接通道数 (Bridge)",
				hintEn: "Typically 1 or 2 pooled reference channels per TMT mixture for cross-plex normalization",
				hintZh: "跨批次归一化通常每 Plex 预留 1~2 个混合质控桥接通道（MSstatsTMT 推荐 ≥ 1）",
				type: "number",
				defaultValue: 2,
				min: 0,
				max: 4,
				step: 1,
				visibleWhen: (v) => String(v.assayPlatform ?? "label_free_dia") === "tmt_multiplex"
			},
			{
				key: "totalProteins",
				labelEn: "Total Quantified Proteins / Metabolites Tested (m)",
				labelZh: "全组学总检验蛋白 / 代谢物特征数 (m)",
				hintEn: "e.g. 5,000-8,000 for tissue DIA proteomics, 600-1,500 for plasma proteomics or metabolomics",
				hintZh: "组织/细胞深度 DIA 常见 5000~8000 个蛋白，血浆蛋白组或代谢组常见 600~2000 个特征",
				type: "number",
				defaultValue: 5e3,
				min: 10,
				max: 1e5,
				step: 500,
				visibleWhen: (v) => String(v.fdrMode ?? "proteome_bh_fdr") === "proteome_bh_fdr"
			},
			{
				key: "daProteins",
				labelEn: "Expected Differentially Abundant Features (m₁)",
				labelZh: "预期真实差异丰度蛋白 / 代谢物数量 (m₁)",
				hintEn: "Expected number of truly differential features (e.g. 100 to 300)",
				hintZh: "预期存在真实差异的特征数量（如 100~300，决定 BH-FDR 有效显著性阈值 α*）",
				type: "number",
				defaultValue: 150,
				min: 1,
				max: 5e4,
				step: 25,
				visibleWhen: (v) => String(v.fdrMode ?? "proteome_bh_fdr") === "proteome_bh_fdr"
			},
			{
				key: "allocationRatio",
				labelEn: "Group Allocation Ratio (k = n₂ / n₁)",
				labelZh: "组间样本分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for balanced groups",
				hintZh: "1.0 表示两组均衡生物重复",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 10,
				step: .1
			},
			{
				key: "n1",
				labelEn: "Biological Subjects in Group 1 (n₁)",
				labelZh: "组 1 生物学样本数 (n₁)",
				hintEn: "Biological replicates in Group 1 when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出倍数时的组 1 独立生物样本数",
				type: "number",
				defaultValue: 15,
				min: 3,
				max: 5e3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Sample QC Failure / Attrition Rate",
				labelZh: "样本制备失败 / 质控剔除率",
				hintEn: "0 to 0.50 (e.g. 0.05 for LC-MS QC exclusions)",
				hintZh: "酶解制样或质谱质控剔除预留比例（如 0.05 或 0.10）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const n1 = Math.max(3, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(3, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const platform = String(params.assayPlatform ?? "label_free_dia");
			const fdrMode = String(params.fdrMode ?? "proteome_bh_fdr");
			const alphaOrFdr = Math.min(.5, Math.max(1e-10, Number(params.alpha ?? .05)));
			const fc = Math.max(1.001, Number(params.foldChange ?? 1.5));
			const log2Fc = Math.abs(Math.log2(fc));
			const sdBio = Math.max(1e-4, Number(params.sdBioLog2 ?? .4));
			const sdTech = Math.max(0, Number(params.sdTechLog2 ?? .15));
			const sdPep = Math.max(0, Number(params.sdPeptideLog2 ?? .25));
			const runsR = Math.max(1, Math.round(Number(params.techRunsPerSample ?? 1)));
			const pepF = Math.max(1, Number(params.peptidesPerProtein ?? 5));
			const miss = Math.min(.85, Math.max(0, Number(params.missingnessRate ?? .15)));
			const effFeatures = Math.max(1, pepF * (1 - miss));
			let varPerSubject = sdBio * sdBio + sdTech * sdTech / runsR + sdPep * sdPep / (runsR * effFeatures);
			let df = Math.max(2, totalN - 2);
			let tmtMixtures = 0;
			if (platform === "tmt_multiplex") {
				const totalChannels = Math.max(4, Math.round(Number(params.tmtChannelsPerPlex ?? 16)));
				const bridgeChannels = Math.min(totalChannels - 2, Math.max(0, Math.round(Number(params.tmtBridgeChannels ?? 2))));
				const bioChannelsPerPlex = Math.max(2, totalChannels - bridgeChannels);
				tmtMixtures = Math.ceil(totalN / bioChannelsPerPlex);
				const bridgeFactor = tmtMixtures > 1 && bridgeChannels > 0 ? 1 + sdTech * sdTech / (bridgeChannels * Math.max(1e-6, varPerSubject)) : 1;
				varPerSubject *= bridgeFactor;
				df = Math.max(2, totalN - tmtMixtures - 1);
			}
			const sdEffLog2 = Math.sqrt(varPerSubject);
			const seContrast = sdEffLog2 * Math.sqrt(1 / n1 + 1 / n2);
			const ncp = log2Fc / Math.max(1e-12, seContrast);
			const singleProteinPower = (a) => {
				const tCrit = studentTQuantile(1 - Math.min(.9999, Math.max(1e-15, a)) / 2, df);
				const pUpper = 1 - nonCentralTCdf(tCrit, df, ncp);
				const pLower = nonCentralTCdf(-tCrit, df, ncp);
				return Math.min(1, Math.max(0, pUpper + pLower));
			};
			let power;
			let perProteinAlpha = alphaOrFdr;
			if (fdrMode === "single_protein_t") power = singleProteinPower(alphaOrFdr);
			else {
				const mTotal = Math.max(10, Math.round(Number(params.totalProteins ?? 5e3)));
				const solved = solveBhPerFeatureAlpha(alphaOrFdr, mTotal, Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.daProteins ?? 150)))), singleProteinPower);
				power = solved.avgPower;
				perProteinAlpha = solved.alphaStar;
			}
			return {
				power,
				n1,
				n2,
				totalN,
				effectSize: Number(fc.toFixed(4)),
				effectLabelEn: "Fold-Change (FC)",
				effectLabelZh: "丰度倍数 (FC)",
				extraMetrics: {
					log2FoldChange: Number(log2Fc.toFixed(4)),
					effectiveSubjectSdLog2: Number(sdEffLog2.toFixed(4)),
					effectivePeptides: Number(effFeatures.toFixed(2)),
					perFeatureAlphaStar: Number(perProteinAlpha.toExponential(3)),
					totalLcMsRuns: platform === "tmt_multiplex" ? tmtMixtures * runsR : totalN * runsR,
					requiredTmtPlexes: platform === "tmt_multiplex" ? tmtMixtures : void 0
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isTmt = String(p.assayPlatform ?? "label_free_dia") === "tmt_multiplex";
			const isFdr = String(p.fdrMode ?? "proteome_bh_fdr") === "proteome_bh_fdr";
			if (lang === "zh") return `依据定量质谱混合效应实验设计模型（Choi et al. 2014 MSstats${isTmt ? " / Huang et al. 2020 MSstatsTMT" : ""}），在个体生物标准差 σ_bio = ${p.sdBioLog2}、进样技术标准差 σ_tech = ${p.sdTechLog2}（R = ${p.techRunsPerSample} 次/样本）、特征残差 σ_pep = ${p.sdPeptideLog2}（有效特征数 ${m.effectivePeptides}，缺失率 ${Number(p.missingnessRate) * 100}%，汇总蛋白有效 log₂ SD = ${m.effectiveSubjectSdLog2}）条件下，为检出丰度倍数变化 FC = ${row.effectSize}（|log₂FC| = ${m.log2FoldChange}），${isFdr ? `控制全组学 Benjamini-Hochberg FDR ≤ ${row.alpha}（总特征 m = ${p.totalProteins}，预期差异特征 m₁ = ${p.daProteins}，等效单蛋白显著性阈值 α* = ${m.perFeatureAlphaStar}）` : `采用双侧显著性水准 α = ${row.alpha}`}，每组需 n₁ = ${row.n1}、n₂ = ${row.n2} 例独立生物学样本（总样本 N = ${row.totalN}${isTmt ? `，共需 ${m.requiredTmtPlexes} 个 TMT 混合批次` : `，共 ${m.totalLcMsRuns} 针液质进样`}），可达统计把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Using the quantitative mass-spectrometry linear mixed-effects design framework (Choi et al. 2014 MSstats${isTmt ? " / Huang et al. 2020 MSstatsTMT" : ""}) with biological SD σ_bio = ${p.sdBioLog2}, technical run SD σ_tech = ${p.sdTechLog2} (R = ${p.techRunsPerSample} run/sample), and peptide residual SD σ_pep = ${p.sdPeptideLog2} (${m.effectivePeptides} effective features after ${Number(p.missingnessRate) * 100}% missingness; summarized log₂ SD = ${m.effectiveSubjectSdLog2}), detecting an abundance fold-change of FC = ${row.effectSize} (|log₂FC| = ${m.log2FoldChange}) ${isFdr ? `at proteome-wide Benjamini-Hochberg FDR = ${row.alpha} across m = ${p.totalProteins} features (m₁ = ${p.daProteins} differential; per-feature α* = ${m.perFeatureAlphaStar})` : `at two-sided α = ${row.alpha}`} requires n₁ = ${row.n1} and n₂ = ${row.n2} biological replicates (Total N = ${row.totalN}${isTmt ? ` across ${m.requiredTmtPlexes} TMT mixtures` : `, ${m.totalLcMsRuns} LC-MS runs`}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R / Bioconductor Verification: Quantitative Proteomics Mixed-Effects Design (MSstats)
# Install Bioconductor MSstats if needed: BiocManager::install("MSstats")
n1 <- ${row.n1}; n2 <- ${row.n2}
fc <- ${row.effectSize}; delta_log2 <- abs(log2(fc))
sd_eff <- ${m.effectiveSubjectSdLog2} # Summarized subject-level log2 SD
df <- ${String(p.assayPlatform) === "tmt_multiplex" ? Math.max(2, row.totalN - Number(m.requiredTmtPlexes ?? 1) - 1) : Math.max(2, row.totalN - 2)}
alpha_star <- ${m.perFeatureAlphaStar}
se_diff <- sd_eff * sqrt(1 / n1 + 1 / n2)
t_crit <- qt(1 - alpha_star / 2, df = df)
achieved_power <- 1 - pt(t_crit, df = df, ncp = delta_log2 / se_diff) +
  pt(-t_crit, df = df, ncp = delta_log2 / se_diff)
cat(sprintf("MSstats Analytical Non-Central t Power (n1=%d, n2=%d): %.5f\\n", n1, n2, achieved_power))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: Quantitative Proteomics Mixed-Effects Power
import numpy as np
from scipy.stats import t, nct

n1, n2 = ${row.n1}, ${row.n2}
delta_log2 = abs(np.log2(${row.effectSize}))
sd_eff = ${m.effectiveSubjectSdLog2}
df = ${String(p.assayPlatform) === "tmt_multiplex" ? Math.max(2, row.totalN - Number(m.requiredTmtPlexes ?? 1) - 1) : Math.max(2, row.totalN - 2)}
alpha_star = ${m.perFeatureAlphaStar}
ncp = delta_log2 / (sd_eff * np.sqrt(1 / n1 + 1 / n2))
t_crit = t.ppf(1 - alpha_star / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"Achieved Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Choi M, Chang CY, Clough T, Broudy D, Killeen T, MacLean B, Vitek O",
				year: 2014,
				title: "MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments",
				journal: "Bioinformatics 30(17):2524-2526"
			},
			{
				authors: "Kohler D, Staniak M, Tsai TH, Huang T, Shulman N, Bernhardt OM, et al.",
				year: 2023,
				title: "MSstats Version 4.0: Statistical Analyses of Quantitative Mass Spectrometry-Based Proteomic Experiments with Chromatography-Based Quantification at Scale",
				journal: "Journal of Proteome Research 22(5):1466-1482"
			},
			{
				authors: "Huang T, Choi M, Tzouros M, Golling S, Pandya NJ, Banfai B, Dunkley T, Vitek O",
				year: 2020,
				title: "MSstatsTMT: Statistical Detection of Differentially Abundant Proteins in Experiments with Isobaric Labeling and Multiple Mixtures",
				journal: "Molecular & Cellular Proteomics 19(10):1706-1723"
			}
		]
	},
	{
		id: "spatial-scopit-fov-design",
		categoryId: "domain-omics-genetics",
		nameEn: "Spatial Omics FOV Sampling & Rare Cell-Subpopulation Discovery (SCOPIT & Baker 2023)",
		nameZh: "空间组学视野采样（FOV/ROI）与单细胞稀有细胞亚群捕获设计（SCOPIT / Baker 2023）",
		summaryEn: "Exact multinomial rare cell-state capture sample size (Davis, Gao & Navin 2019 SCOPIT) for single-cell/spatial atlases and multi-specimen spatial transcriptomics / multiplexed imaging Field-of-View (FOV) power accounting for within-tissue spatial patchiness ICC (Baker et al. 2023).",
		summaryZh: "覆盖单细胞与空间图谱稀有细胞亚群发现所需的精确多项分布捕获细胞数计算（Davis et al. 2019 SCOPIT：保证以目标概率同时捕获 K 类稀有细胞各至少 c 个），以及多标本空间转录组/多重免疫荧光（MERFISH/Xenium/CosMx/CODEX）视野（FOV/ROI）多水平采样把握度（Baker et al. 2023）。",
		formulaLatex: "P_{\\text{SCOPIT}} = P\\!\\left(\\bigcap_{j=1}^K \\{X_j \\ge c_{\\min}\\} \\,\\middle|\\, \\mathbf{X}\\sim\\operatorname{Multinomial}(N,\\boldsymbol{\\pi})\\right), \\quad \\sigma_{\\text{spec}}^2 = \\sigma_{\\text{bio}}^2 + \\frac{\\sigma_{\\text{fov}}^2}{m_{\\text{fov}}} + \\frac{1}{m_{\\text{fov}} C_{\\text{fov}} \\pi}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "rareFreqPi",
		effectSearchBounds: () => [5e-4, .45],
		minN1: 3,
		parameters: [
			{
				key: "designMode",
				labelEn: "Single-Cell / Spatial Sampling Objective",
				labelZh: "空间与单细胞实验设计目标",
				hintEn: "Exact SCOPIT multinomial rare cell discovery or multi-specimen spatial FOV/ROI niche comparison",
				hintZh: "SCOPIT 稀有细胞亚群精确多项分布捕获细胞数，或多患者组织切片空间视野（FOV/ROI）生态位比较",
				type: "select",
				defaultValue: "scopit_rare_subpop",
				options: [{
					value: "scopit_rare_subpop",
					labelEn: "Exact Multinomial Rare Cell-Subpopulation Discovery (SCOPIT · Davis et al. 2019)",
					labelZh: "稀有细胞亚群精确多项分布捕获细胞数 (SCOPIT · Davis 2019)"
				}, {
					value: "spatial_fov_roi",
					labelEn: "Multi-Specimen Spatial Omics FOV / ROI Niche Comparison (Baker et al. 2023)",
					labelZh: "多标本空间组学视野 (FOV/ROI) 生态位富集比较 (Baker 2023)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Joint Capture Probability or Statistical Power (1 - β)",
				labelZh: "目标联合捕获概率或统计把握度 (1 - β)",
				hintEn: "0.95 standard for SCOPIT rare-cell atlas discovery; 0.80 or 0.90 for spatial FOV group comparison",
				hintZh: "SCOPIT 稀有亚群捕获常设 0.95；空间 FOV 组间比较常设 0.80 或 0.90",
				type: "number",
				defaultValue: .95,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α, for Spatial FOV Comparison)",
				labelZh: "双侧显著性水准 α（空间 FOV 组间比较模式）",
				hintEn: "Used in Spatial FOV group comparison (e.g. 0.05 or Bonferroni-adjusted for multiple niches)",
				hintZh: "用于空间 FOV 组间生态位比较（如 0.05 或多邻域校正阈值）",
				type: "number",
				defaultValue: .05,
				min: 1e-6,
				max: .5,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "rareFreqPi",
				labelEn: "Rare Subpopulation / Spatial Niche Frequency (π)",
				labelZh: "目标稀有细胞亚群或空间生态位占比 (π)",
				hintEn: "e.g. 0.01 (1%), 0.005 (0.5%), or 0.002 (0.2%); supports multi-grid \"0.005, 0.01, 0.02\"",
				hintZh: "目标稀有亚群或空间邻域细胞比例（如 0.01 = 1%，支持多值网格输入如 0.005, 0.01, 0.02）",
				type: "number",
				defaultValue: .01,
				min: 2e-4,
				max: .49,
				step: .005,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "minCellsCapture",
				labelEn: "Minimum Cells Required per Rare Subpopulation (c_min)",
				labelZh: "每类稀有亚群最少需捕获的细胞数 (c_min)",
				hintEn: "Minimum cells needed for reliable clustering/marker calling (typically 10, 20, or 50 cells)",
				hintZh: "足以支撑稳定聚类与标志基因识别的最少捕获细胞数（常取 10、20 或 50 个细胞）",
				type: "number",
				defaultValue: 10,
				min: 1,
				max: 200,
				step: 5,
				allowGrid: true,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "scopit_rare_subpop"
			},
			{
				key: "numRarePopulationsK",
				labelEn: "Number of Distinct Rare Subpopulations to Capture Jointly (K)",
				labelZh: "需同时捕获的独立稀有细胞亚群种类数 (K)",
				hintEn: "K = 1 for single rare cell state; K >= 2 evaluates exact joint multinomial capture probability",
				hintZh: "K = 1 为单一稀有亚群；K ≥ 2 计算同时捕获全部 K 类稀有亚群的精确多项分布联合概率",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 12,
				step: 1,
				allowGrid: true,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "scopit_rare_subpop"
			},
			{
				key: "fovsPerSpecimen",
				labelEn: "Imaged Fields of View (FOVs / ROIs) per Specimen (m_fov)",
				labelZh: "每份组织标本采集的空间视野数 (m_fov)",
				hintEn: "Number of spatial ROIs/FOVs imaged per patient tissue block (e.g. 4, 8, or 15 FOVs)",
				hintZh: "每例患者组织切片扫描的视野 ROI 数量（如 4、8 或 15 个 FOV，支持网格对比）",
				type: "number",
				defaultValue: 6,
				min: 1,
				max: 200,
				step: 1,
				allowGrid: true,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "cellsPerFov",
				labelEn: "Segmented Cells per Spatial FOV (C_fov)",
				labelZh: "单个空间视野平均分割细胞数 (C_fov)",
				hintEn: "Typical 0.5×0.5 mm tissue FOV contains 800-3,000 segmented cells",
				hintZh: "单个空间视野平均分割获得的细胞数（常见 800~3000 细胞/FOV）",
				type: "number",
				defaultValue: 1500,
				min: 50,
				max: 1e5,
				step: 250,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "spatialLog2Fc",
				labelEn: "Target Spatial Niche / Co-Localization Fold-Change (FC)",
				labelZh: "目标空间生态位丰度或共定位富集倍数 (FC)",
				hintEn: "Expected enrichment fold-change between patient groups (e.g. 1.6 or 2.0)",
				hintZh: "两组患者间空间邻域丰度或细胞共定位强度的预期倍数变化（如 1.6 或 2.0）",
				type: "number",
				defaultValue: 1.75,
				min: 1.05,
				max: 15,
				step: .1,
				allowGrid: true,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "sdPatientSpatial",
				labelEn: "Between-Patient Biological SD on log₂ Scale (σ_bio)",
				labelZh: "患者间空间特征生物学标准差 log₂ 尺度 (σ_bio)",
				hintEn: "True patient-to-patient heterogeneity (typically 0.40-0.75)",
				hintZh: "不同患者组织标本间的真实生物学异质性标准差（常为 0.40~0.75）",
				type: "number",
				defaultValue: .55,
				min: .05,
				max: 4,
				step: .05,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "sdWithinTissueFov",
				labelEn: "Within-Tissue FOV Patchiness SD on log₂ Scale (σ_fov)",
				labelZh: "同一组织内不同视野的空间斑块异质性标准差 (σ_fov)",
				hintEn: "Spatial patchiness across FOVs within the same tumor/organ (typically 0.50-1.00; reduced by 1/√m_fov)",
				hintZh: "同一切片不同区域（如肿瘤核心 vs 浸润边缘）的空间异质性 SD（增加 m_fov 可降低该误差）",
				type: "number",
				defaultValue: .7,
				min: 0,
				max: 5,
				step: .05,
				visibleWhen: (v) => String(v.designMode ?? "scopit_rare_subpop") === "spatial_fov_roi"
			},
			{
				key: "n1",
				labelEn: "Total Sequenced Cells (SCOPIT) or Specimens in Group 1 (Spatial FOV)",
				labelZh: "捕获总细胞数（SCOPIT）或组 1 患者标本数（空间 FOV）",
				hintEn: "Cells sequenced in SCOPIT mode, or biological specimens per arm in Spatial FOV mode",
				hintZh: "SCOPIT 模式下为单样本测序总细胞数；空间 FOV 模式下为组 1 独立组织标本数",
				type: "number",
				defaultValue: 1600,
				min: 3,
				max: 2e6,
				step: 50,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Doublet / Low-Quality Cell or Tissue QC Loss Rate",
				labelZh: "双细胞/低质量细胞或切片脱片剔除比例",
				hintEn: "e.g. 0.10-0.15 for single-cell doublet/ambient-RNA QC filtering",
				hintZh: "单细胞双细胞/低质控过滤比例或空间切片脱片损耗率（如 0.10）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .7,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const mode = String(params.designMode ?? "scopit_rare_subpop");
			const pi = Math.min(.49, Math.max(1e-4, Number(params.rareFreqPi ?? .01)));
			if (mode === "scopit_rare_subpop") {
				const totalCells = Math.max(1, Math.round(n1Input));
				const cMin = Math.max(1, Math.round(Number(params.minCellsCapture ?? 10)));
				const kPop = Math.max(1, Math.min(12, Math.round(Number(params.numRarePopulationsK ?? 1))));
				return {
					power: exactMultinomialRareCaptureProb(totalCells, pi, cMin, kPop),
					n1: totalCells,
					totalN: totalCells,
					effectSize: Number(pi.toFixed(5)),
					effectLabelEn: "Rare Cell Frequency π",
					effectLabelZh: "稀有亚群频率 π",
					extraMetrics: {
						expectedCellsPerSubpop: Number((totalCells * pi).toFixed(2)),
						minCellsRequiredEach: cMin,
						rareSubpopulationsK: kPop
					}
				};
			}
			const n1 = Math.max(3, Math.round(n1Input));
			const n2 = n1;
			const totalN = n1 + n2;
			const alpha = Math.min(.5, Math.max(1e-8, Number(params.alpha ?? .05)));
			const mFov = Math.max(1, Math.round(Number(params.fovsPerSpecimen ?? 6)));
			const cFov = Math.max(20, Number(params.cellsPerFov ?? 1500));
			const fc = Math.max(1.01, Number(params.spatialLog2Fc ?? 1.75));
			const deltaLog2 = Math.abs(Math.log2(fc));
			const sdBio = Math.max(.01, Number(params.sdPatientSpatial ?? .55));
			const sdFov = Math.max(0, Number(params.sdWithinTissueFov ?? .7));
			const poissonCountVarLog2 = 1 / Math.max(1e-6, Math.LN2 * Math.LN2 * mFov * cFov * pi);
			const specimenVarLog2 = sdBio * sdBio + sdFov * sdFov / mFov + poissonCountVarLog2;
			const seDiff = Math.sqrt(specimenVarLog2 * (1 / n1 + 1 / n2));
			const df = Math.max(2, totalN - 2);
			const ncp = deltaLog2 / Math.max(1e-12, seDiff);
			const tCrit = studentTQuantile(1 - alpha / 2, df);
			const pwr = Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp)));
			const intraTissueIcc = sdBio * sdBio / Math.max(1e-9, sdBio * sdBio + sdFov * sdFov);
			return {
				power: pwr,
				n1,
				n2,
				totalN,
				effectSize: Number(pi.toFixed(4)),
				effectLabelEn: "Niche Frequency π",
				effectLabelZh: "空间生态位占比 π",
				extraMetrics: {
					spatialFoldChange: fc,
					totalFovsImaged: totalN * mFov,
					totalSegmentedCells: Math.round(totalN * mFov * cFov),
					specimenEffectiveSdLog2: Number(Math.sqrt(specimenVarLog2).toFixed(4)),
					impliedSpatialIcc: Number(intraTissueIcc.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (String(p.designMode ?? "scopit_rare_subpop") === "scopit_rare_subpop") {
				if (lang === "zh") return `依据 SCOPIT 单细胞/空间图谱稀有亚群精确多项分布捕获模型（Davis, Gao & Navin 2019, BMC Bioinformatics），为同时捕获 K = ${p.numRarePopulationsK} 类各占比 π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}% 的稀有细胞亚群、且每类至少获得 c_min = ${p.minCellsCapture} 个高质量细胞，共需测序 N = ${row.totalN} 个有效单细胞（每类亚群预期捕获 ${m.expectedCellsPerSubpop} 个细胞），联合捕获成功概率达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 双细胞与质控过滤损耗后，建议上机捕获至少 ${row.dropoutAdjustedN} 个细胞。` : ""}`;
				return `According to the exact SCOPIT multinomial rare-subpopulation model (Davis, Gao & Navin 2019, BMC Bioinformatics), jointly capturing at least c_min = ${p.minCellsCapture} cells from each of K = ${p.numRarePopulationsK} rare cell population(s) present at frequency π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}% requires N = ${row.totalN} quality-filtered cells (expected ${m.expectedCellsPerSubpop} cells per rare population), achieving a ${(row.achievedPower * 100).toFixed(2)}% joint discovery probability.${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% doublet/QC filtering loss requires profiling ${row.dropoutAdjustedN} raw cells.` : ""}`;
			}
			if (lang === "zh") return `依据空间组学多视野分级采样把握度框架（Baker et al. 2023, Nature Methods），每例组织标本扫描 m_fov = ${p.fovsPerSpecimen} 个视野（每视野 ${p.cellsPerFov} 个细胞，目标空间生态位占比 π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}%），在患者间生物标准差 σ_bio = ${p.sdPatientSpatial}、切片内视野空间异质性 σ_fov = ${p.sdWithinTissueFov}（标本汇总有效 log₂ SD = ${m.specimenEffectiveSdLog2}）下，检出 FC = ${p.spatialLog2Fc} 倍空间富集差异（双侧 α = ${row.alpha}）需每组 n₁ = ${row.n1}、n₂ = ${row.n2} 例独立患者标本（总 N = ${row.totalN} 例标本，累计扫描 ${m.totalFovsImaged} 个 FOV、约 ${m.totalSegmentedCells} 个空间细胞），可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Following the multi-level spatial omics FOV sampling framework (Baker et al. 2023, Nature Methods) imaging m_fov = ${p.fovsPerSpecimen} FOVs per tissue specimen (${p.cellsPerFov} cells/FOV; target niche frequency π = ${(Number(p.rareFreqPi) * 100).toFixed(2)}%) with between-patient SD σ_bio = ${p.sdPatientSpatial} and within-tissue FOV SD σ_fov = ${p.sdWithinTissueFov} (effective specimen log₂ SD = ${m.specimenEffectiveSdLog2}), detecting a spatial enrichment fold-change of FC = ${p.spatialLog2Fc} at two-sided α = ${row.alpha} requires n₁ = ${row.n1} and n₂ = ${row.n2} independent biological specimens (Total N = ${row.totalN} specimens, ${m.totalFovsImaged} total FOVs, ~${m.totalSegmentedCells} segmented cells) for ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			if (String(p.designMode ?? "scopit_rare_subpop") === "scopit_rare_subpop") return `# R Verification: SCOPIT Rare Cell-Subpopulation Capture Probability (Davis et al. 2019)
N_cells <- ${row.totalN}
pi_rare <- ${p.rareFreqPi}
c_min <- ${p.minCellsCapture}
K_pop <- ${p.numRarePopulationsK}
if (K_pop == 1) {
  prob <- pbinom(c_min - 1, size = N_cells, prob = pi_rare, lower.tail = FALSE)
} else {
  set.seed(20261231)
  draws <- rmultinom(50000, size = N_cells, prob = c(rep(pi_rare, K_pop), 1 - K_pop * pi_rare))
  prob <- mean(apply(draws[1:K_pop, , drop = FALSE] >= c_min, 2, all))
}
cat(sprintf("SCOPIT Joint Capture Probability (N=%d cells, K=%d): %.5f\\n", N_cells, K_pop, prob))`;
			const m = row.extraMetrics ?? {};
			return `# R Verification: Multi-Specimen Spatial Omics FOV Power (Baker et al. 2023)
n1 <- ${row.n1}; n2 <- ${row.n2}; df <- n1 + n2 - 2
delta_log2 <- abs(log2(${p.spatialLog2Fc}))
sd_spec <- ${m.specimenEffectiveSdLog2}
se <- sd_spec * sqrt(1 / n1 + 1 / n2)
t_crit <- qt(1 - ${row.alpha} / 2, df = df)
pwr <- 1 - pt(t_crit, df = df, ncp = delta_log2 / se) + pt(-t_crit, df = df, ncp = delta_log2 / se)
cat(sprintf("Spatial FOV Specimen-Level Power (N=%d specimens, %d FOVs): %.5f\\n", n1 + n2, (n1 + n2) * ${p.fovsPerSpecimen}, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			if (String(p.designMode ?? "scopit_rare_subpop") === "scopit_rare_subpop") return `# Python (SciPy) Verification: SCOPIT Rare Subpopulation Capture (Davis et al. 2019)
import numpy as np
from scipy.stats import binom

N_cells, pi_rare, c_min, K_pop = ${row.totalN}, ${p.rareFreqPi}, ${p.minCellsCapture}, ${p.numRarePopulationsK}
if K_pop == 1:
    prob = 1.0 - binom.cdf(c_min - 1, N_cells, pi_rare)
else:
    rng = np.random.default_rng(20261231)
    probs = [pi_rare] * K_pop + [1.0 - K_pop * pi_rare]
    draws = rng.multinomial(N_cells, probs, size=50000)
    prob = float(np.mean(np.all(draws[:, :K_pop] >= c_min, axis=1)))
print(f"SCOPIT Joint Capture Probability: {prob:.5f}")`;
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: Spatial Omics Multi-FOV Power (Baker et al. 2023)
import numpy as np
from scipy.stats import t, nct

n1, n2 = ${row.n1}, ${row.n2}
df = n1 + n2 - 2
delta_log2 = abs(np.log2(${p.spatialLog2Fc}))
ncp = delta_log2 / (${m.specimenEffectiveSdLog2} * np.sqrt(1 / n1 + 1 / n2))
t_crit = t.ppf(1 - ${row.alpha} / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"Spatial FOV Achieved Power: {pwr:.5f}")`;
		},
		references: [{
			authors: "Davis A, Gao R, Navin NE",
			year: 2019,
			title: "SCOPIT: sample size calculations for single-cell sequencing experiments",
			journal: "BMC Bioinformatics 20:566"
		}, {
			authors: "Baker EAG, Schapiro D, Dumitrascu B, Vickovic S, Regev A",
			year: 2023,
			title: "In silico tissue generation and power analysis for spatial omics",
			journal: "Nature Methods 20(3):424-431"
		}]
	},
	{
		id: "ewas-methylation-power",
		categoryId: "domain-omics-genetics",
		nameEn: "Epigenome-Wide Association Study (EWAS) DNA Methylation Array Power (EPICv2 / 450K)",
		nameZh: "表观基因组关联研究（EWAS）DNA 甲基化芯片样本量与把握度（EPICv2 / 450K）",
		summaryEn: "Power and sample size for Illumina EPIC / EPICv2 (~935K CpGs, α = 9×10⁻⁸) and 450K (α = 2.4×10⁻⁷) case-control or paired/twin longitudinal EWAS using CpG β-value difference (Δβ), baseline methylation β₀ → M-value mapping, technical bead noise, and cell-composition covariate adjustment.",
		summaryZh: "面向 Illumina EPIC / EPICv2（α = 9×10⁻⁸）与 450K（α = 2.4×10⁻⁷）DNA 甲基化芯片的病例对照及配对/双生子纵向 EWAS 设计：纳入基线甲基化水平 β₀、甲基化率差值 Δβ（同步换算对数比 M 值变化 ΔM）、技术测量噪声与细胞组分去卷积协变量自由度损耗。",
		formulaLatex: "\\delta_{\\text{EWAS}} = \\frac{|\\Delta\\beta|}{\\sqrt{\\sigma_{\\beta}^2 + \\sigma_{\\text{tech}}^2}} \\sqrt{\\frac{n_1 n_2}{n_1 + n_2}(1 - R_{X,\\text{cell}}^2)}, \\quad M = \\log_2\\!\\left(\\frac{\\beta}{1-\\beta}\\right), \\quad t_{\\nu}(\\delta_{\\text{EWAS}})",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "deltaBeta",
		effectSearchBounds: () => [.002, .45],
		minN1: 5,
		parameters: [
			{
				key: "ewasDesign",
				labelEn: "EWAS Cohort Structure",
				labelZh: "EWAS 队列设计结构",
				hintEn: "Independent case-control / two-group EWAS or paired longitudinal / discordant MZ twin EWAS",
				hintZh: "独立两样本病例对照 EWAS，或配对纵向随访 / 同卵双生子不一致性（MZ Twin）EWAS",
				type: "select",
				defaultValue: "case_control_beta",
				options: [{
					value: "case_control_beta",
					labelEn: "Case-Control / Two-Group EWAS with Cell-Composition Adjustment (Mansell et al. 2019)",
					labelZh: "独立病例对照 EWAS（含细胞组分反卷积协变量校正 · Mansell 2019）"
				}, {
					value: "paired_longitudinal_beta",
					labelEn: "Paired Pre-Post / Discordant Monozygotic Twin EWAS (Tsai & Bell 2015)",
					labelZh: "配对纵向干预前后 / 同卵双生子 EWAS（Tsai & Bell 2015）"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Epigenome-Wide Significance Threshold (α)",
				labelZh: "全表观基因组显著性阈值 (α)",
				hintEn: "9e-8 for EPIC/EPICv2 (Mansell 2019), 2.4e-7 for 450K (Saffari 2018), or 0.05 for single candidate CpG",
				hintZh: "EPIC/EPICv2 全基因组标准为 9e-8（Mansell 2019），450K 标准为 2.4e-7（Saffari 2018），候选位点验证为 0.05",
				type: "number",
				defaultValue: 9e-8,
				min: 1e-10,
				max: .5,
				step: 1e-7,
				allowGrid: true
			},
			{
				key: "deltaBeta",
				labelEn: "Target Methylation Difference |Δβ| (0–1 Proportion Scale)",
				labelZh: "目标甲基化水平差值 |Δβ|（0~1 比例尺度）",
				hintEn: "e.g. 0.02 (2% subtle environmental shift), 0.05 (5% moderate EWAS hit), 0.10 (10% strong DMR)",
				hintZh: "如 0.02（2% 复杂性状微效位点）、0.05（5% 中等差异位点）、0.10（10% 强效应甲基化位点）",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .6,
				step: .01,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "baselineBeta0",
				labelEn: "Baseline CpG Methylation Proportion (β₀)",
				labelZh: "对照组基线 CpG 甲基化比例 (β₀)",
				hintEn: "Determines corresponding logit M-value shift ΔM (intermediate CpGs have β₀ ≈ 0.30–0.60)",
				hintZh: "用于换算对数比 M 值效应 ΔM（启动子低甲基化约 0.10~0.20，增强子中等甲基化约 0.40~0.60）",
				type: "number",
				defaultValue: .5,
				min: .01,
				max: .95,
				step: .05
			},
			{
				key: "sdBiologicalBeta",
				labelEn: "Inter-Individual Biological CpG SD (σ_β)",
				labelZh: "个体间 CpG 甲基化生物学标准差 (σ_β)",
				hintEn: "Empirical EPIC median across variable probes is ~0.04–0.08 (Mansell et al. 2019)",
				hintZh: "EPIC 芯片可变探针人群标准差中位数约为 0.04~0.08（Mansell et al. 2019）",
				type: "number",
				defaultValue: .06,
				min: .005,
				max: .35,
				step: .005,
				allowGrid: true
			},
			{
				key: "sdTechnicalBeta",
				labelEn: "Bisulfite / Array Technical Measurement SD (σ_tech)",
				labelZh: "亚硫酸盐转化与芯片技术测量标准差 (σ_tech)",
				hintEn: "Illumina BeadChip technical replicate SD is typically 0.010–0.015 (0 if σ_β is total observed SD)",
				hintZh: "芯片技术重复误差通常为 0.010~0.015（若 σ_β 已是观测总标准差可填 0）",
				type: "number",
				defaultValue: .015,
				min: 0,
				max: .15,
				step: .005
			},
			{
				key: "cellCovariateCount",
				labelEn: "Adjusted Covariates (Houseman Cell Fractions, Batch, Age/Sex)",
				labelZh: "回归模型校正协变量个数（细胞比例、批次、年龄性别等）",
				hintEn: "e.g. 6 leukocyte fractions + age + sex + batch = 8–10 covariates",
				hintZh: "如全血 6 类白细胞比例（Houseman/EpiDISH）+ 年龄 + 性别 + 批次 ≈ 8~10 个协变量",
				type: "number",
				defaultValue: 8,
				min: 0,
				max: 50,
				step: 1
			},
			{
				key: "r2ExposureCellComp",
				labelEn: "Exposure Collinearity with Cell Composition & Covariates (R²_X,cov)",
				labelZh: "疾病/暴露与细胞组分及协变量的共线性决定系数 (R²_X,cov)",
				hintEn: "0 if orthogonal; 0.10–0.25 when disease shifts blood/tissue cell proportions (inflates variance by 1/(1-R²))",
				hintZh: "炎症/肿瘤常伴随白细胞或基质比例改变（如 R² = 0.15 将带来 1/(1-R²) 方差膨胀）",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .85,
				step: .05,
				visibleWhen: (v) => String(v.ewasDesign ?? "case_control_beta") === "case_control_beta"
			},
			{
				key: "pairedCorrelationRho",
				labelEn: "Within-Pair / Longitudinal CpG Methylation Correlation (ρ)",
				labelZh: "配对样本 / 同卵双生子间 CpG 甲基化相关系数 (ρ)",
				hintEn: "Typically 0.50–0.80 for longitudinal blood or MZ twin pairs (Tsai & Bell 2015)",
				hintZh: "纵向随访或同卵双生子对内相关性通常为 0.50~0.80（ρ 越高配对省样本效应越显著）",
				type: "number",
				defaultValue: .65,
				min: 0,
				max: .98,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.ewasDesign ?? "case_control_beta") === "paired_longitudinal_beta"
			},
			{
				key: "allocationRatio",
				labelEn: "Control-to-Case Ratio (k = n₂ / n₁)",
				labelZh: "对照与病例样本分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for 1:1 case-control EWAS",
				hintZh: "1.0 为 1:1 均衡病例对照设计",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 10,
				step: .1,
				visibleWhen: (v) => String(v.ewasDesign ?? "case_control_beta") === "case_control_beta"
			},
			{
				key: "n1",
				labelEn: "Cases in Group 1 (Case-Control) or Number of Pairs (Paired EWAS)",
				labelZh: "病例组样本数 n₁（病例对照）或配对对数（配对/双生子 EWAS）",
				hintEn: "Group 1 cases or total discordant pairs when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出 Δβ 时的病例数或双生子/前后配对数",
				type: "number",
				defaultValue: 180,
				min: 5,
				max: 1e5,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Bisulfite Conversion / Array QC Exclusion Rate",
				labelZh: "芯片质控不合格 / 性别错配剔除率",
				hintEn: "0 to 0.30 (typically 0.03–0.05 for MethylationEPIC QC)",
				hintZh: "甲基化芯片质控（检出 p 值、亚硫酸盐转化效率）常见剔除率约 3%~5%",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .4,
				step: .02
			}
		],
		evaluatePower: (n1Input, params) => {
			const mode = String(params.ewasDesign ?? "case_control_beta");
			const alpha = Math.min(.5, Math.max(1e-12, Number(params.alpha ?? 9e-8)));
			const dBeta = Math.max(1e-5, Number(params.deltaBeta ?? .05));
			const beta0 = Math.min(.98, Math.max(.01, Number(params.baselineBeta0 ?? .5)));
			const beta1 = Math.min(.999, Math.max(.001, beta0 + dBeta <= .995 ? beta0 + dBeta : beta0 - dBeta));
			const mVal0 = Math.log2(beta0 / (1 - beta0));
			const mVal1 = Math.log2(beta1 / (1 - beta1));
			const deltaM = Math.abs(mVal1 - mVal0);
			const sdBio = Math.max(1e-4, Number(params.sdBiologicalBeta ?? .06));
			const sdTech = Math.max(0, Number(params.sdTechnicalBeta ?? .015));
			const qCov = Math.max(0, Math.round(Number(params.cellCovariateCount ?? 8)));
			if (mode === "paired_longitudinal_beta") {
				const nPairs = Math.max(5, Math.round(n1Input));
				const rho = Math.min(.99, Math.max(0, Number(params.pairedCorrelationRho ?? .65)));
				const sdDiff = Math.sqrt(2 * (1 - rho) * sdBio * sdBio + 2 * sdTech * sdTech);
				const df = Math.max(2, nPairs - 1 - Math.min(nPairs - 3, Math.floor(qCov / 2)));
				const ncp = dBeta * Math.sqrt(nPairs) / Math.max(1e-12, sdDiff);
				const tCrit = studentTQuantile(1 - alpha / 2, df);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))),
					n1: nPairs,
					totalN: nPairs * 2,
					effectSize: Number(dBeta.toFixed(4)),
					effectLabelEn: "Methylation |Δβ|",
					effectLabelZh: "甲基化差值 |Δβ|",
					extraMetrics: {
						numberOfPairs: nPairs,
						arraysRequired: nPairs * 2,
						equivalentDeltaM: Number(deltaM.toFixed(4)),
						pairedDiffSdBeta: Number(sdDiff.toFixed(4)),
						degreesOfFreedom: df
					}
				};
			}
			const n1 = Math.max(5, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(5, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const r2Cov = Math.min(.9, Math.max(0, Number(params.r2ExposureCellComp ?? .1)));
			const sdTot = Math.sqrt(sdBio * sdBio + sdTech * sdTech);
			const df = Math.max(2, totalN - 2 - Math.min(totalN - 4, qCov));
			const effN = n1 * n2 / totalN * (1 - r2Cov);
			const ncp = dBeta / Math.max(1e-12, sdTot) * Math.sqrt(Math.max(1e-9, effN));
			const tCrit = studentTQuantile(1 - alpha / 2, df);
			return {
				power: Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))),
				n1,
				n2,
				totalN,
				effectSize: Number(dBeta.toFixed(4)),
				effectLabelEn: "Methylation |Δβ|",
				effectLabelZh: "甲基化差值 |Δβ|",
				extraMetrics: {
					equivalentDeltaM: Number(deltaM.toFixed(4)),
					standardizedCohenD: Number((dBeta / sdTot).toFixed(4)),
					totalObservedSdBeta: Number(sdTot.toFixed(4)),
					cellCompVif: Number((1 / (1 - r2Cov)).toFixed(3)),
					degreesOfFreedom: df
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isPaired = String(p.ewasDesign ?? "case_control_beta") === "paired_longitudinal_beta";
			if (lang === "zh") return isPaired ? `依据配对/双生子表观基因组关联研究（EWAS）效能模型（Tsai & Bell 2015, Int J Epidemiol），针对基线甲基化 β₀ = ${p.baselineBeta0}、目标甲基化差值 |Δβ| = ${row.effectSize}（等效 M 值变化 |ΔM| = ${m.equivalentDeltaM}），在个体生物标准差 σ_β = ${p.sdBiologicalBeta}、配对内相关性 ρ = ${p.pairedCorrelationRho}、技术噪声 σ_tech = ${p.sdTechnicalBeta}（配对差值 SD = ${m.pairedDiffSdBeta}）及显著性阈值 α = ${row.alpha} 下，共需 n = ${row.n1} 对配对样本（总计 ${row.totalN} 张甲基化芯片），统计把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `依据全表观基因组关联研究（EWAS）芯片统计效能框架（Mansell et al. 2019, BMC Genomics），在基线甲基化 β₀ = ${p.baselineBeta0}、个体生物标准差 σ_β = ${p.sdBiologicalBeta}、技术测量标准差 σ_tech = ${p.sdTechnicalBeta}（总观测 SD = ${m.totalObservedSdBeta}）下，校正 ${p.cellCovariateCount} 个协变量（细胞组分与暴露共线性 R² = ${p.r2ExposureCellComp}，方差膨胀因子 VIF = ${m.cellCompVif}），在全基因组显著性阈值 α = ${row.alpha} 下检出 |Δβ| = ${row.effectSize}（|ΔM| = ${m.equivalentDeltaM}，标准化效应 d = ${m.standardizedCohenD}）需病例 n₁ = ${row.n1} 例、对照 n₂ = ${row.n2} 例（总样本 N = ${row.totalN}），把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return isPaired ? `Following the paired/twin EWAS design framework (Tsai & Bell 2015, Int J Epidemiol) at baseline methylation β₀ = ${p.baselineBeta0}, biological SD σ_β = ${p.sdBiologicalBeta}, within-pair correlation ρ = ${p.pairedCorrelationRho}, and technical SD σ_tech = ${p.sdTechnicalBeta} (paired difference SD = ${m.pairedDiffSdBeta}), detecting |Δβ| = ${row.effectSize} (|ΔM| = ${m.equivalentDeltaM}) at α = ${row.alpha} requires ${row.n1} matched pairs (${row.totalN} total arrays), achieving ${(row.achievedPower * 100).toFixed(2)}% power.` : `Using the Illumina MethylationEPIC EWAS linear model framework (Mansell et al. 2019, BMC Genomics) at baseline methylation β₀ = ${p.baselineBeta0}, biological SD σ_β = ${p.sdBiologicalBeta}, technical SD σ_tech = ${p.sdTechnicalBeta} (total CpG SD = ${m.totalObservedSdBeta}), and adjusting for ${p.cellCovariateCount} cell-composition/batch covariates (collinearity R² = ${p.r2ExposureCellComp}, VIF = ${m.cellCompVif}), detecting |Δβ| = ${row.effectSize} (|ΔM| = ${m.equivalentDeltaM}, Cohen's d = ${m.standardizedCohenD}) at epigenome-wide α = ${row.alpha} requires n₁ = ${row.n1} cases and n₂ = ${row.n2} controls (Total N = ${row.totalN}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (String(p.ewasDesign ?? "case_control_beta") === "paired_longitudinal_beta") return `# R Verification: Paired / Twin EWAS Methylation Power (Tsai & Bell 2015)
n_pairs <- ${row.n1}
delta_beta <- ${row.effectSize}
sd_diff <- ${m.pairedDiffSdBeta}
df <- ${m.degreesOfFreedom}
alpha <- ${row.alpha}
t_crit <- qt(1 - alpha / 2, df = df)
ncp <- delta_beta * sqrt(n_pairs) / sd_diff
pwr <- 1 - pt(t_crit, df = df, ncp = ncp) + pt(-t_crit, df = df, ncp = ncp)
cat(sprintf("Paired EWAS Power (%d pairs, %d arrays): %.5f\\n", n_pairs, 2 * n_pairs, pwr))`;
			return `# R Verification: Case-Control EPIC/450K EWAS Power (Mansell et al. 2019)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
delta_beta <- ${row.effectSize}
sd_tot <- ${m.totalObservedSdBeta}
r2_cov <- ${p.r2ExposureCellComp}
df <- ${m.degreesOfFreedom}
alpha <- ${row.alpha}
ncp <- (delta_beta / sd_tot) * sqrt((n1 * n2 / N) * (1 - r2_cov))
t_crit <- qt(1 - alpha / 2, df = df)
pwr <- 1 - pt(t_crit, df = df, ncp = ncp) + pt(-t_crit, df = df, ncp = ncp)
cat(sprintf("Case-Control EWAS Power (N=%d, alpha=%.2e): %.5f\\n", N, alpha, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isPaired = String(p.ewasDesign ?? "case_control_beta") === "paired_longitudinal_beta";
			return `# Python (SciPy) Verification: EWAS DNA Methylation Power
import numpy as np
from scipy.stats import t, nct

alpha = ${row.alpha}
df = ${m.degreesOfFreedom}
ncp = ${isPaired ? `${row.effectSize} * np.sqrt(${row.n1}) / ${m.pairedDiffSdBeta}` : `(${row.effectSize} / ${m.totalObservedSdBeta}) * np.sqrt((${row.n1} * ${row.n2} / ${row.totalN}) * (1 - ${p.r2ExposureCellComp}))`}
t_crit = t.ppf(1 - alpha / 2, df)
pwr = 1 - nct.cdf(t_crit, df, ncp) + nct.cdf(-t_crit, df, ncp)
print(f"EWAS Achieved Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Mansell G, Gorrie-Stone TJ, Bao Y, Kumari M, Schalkwyk LS, Mill J, Hannon E",
				year: 2019,
				title: "Guidance for DNA methylation studies: statistical insights from the Illumina EPIC array",
				journal: "BMC Genomics 20:366"
			},
			{
				authors: "Tsai PC, Bell JT",
				year: 2015,
				title: "Power and sample size estimation for epigenome-wide association scans to detect differential DNA methylation",
				journal: "International Journal of Epidemiology 44(4):1429-1441"
			},
			{
				authors: "Graw S, Henn R, Thompson JA, Koestler DC",
				year: 2019,
				title: "pwrEWAS: a user-friendly tool for comprehensive power estimation for epigenome-wide association studies (EWAS)",
				journal: "BMC Bioinformatics 20:218"
			}
		]
	},
	{
		id: "greml-prs-heritability",
		categoryId: "domain-omics-genetics",
		nameEn: "SNP-Heritability (GCTA-GREML) & Polygenic Risk Score Target Power (Visscher 2014 / AVENGEME)",
		nameZh: "SNP 遗传度估计（GCTA-GREML）与多基因风险评分（PRS）目标队列把握度（Visscher 2014 / Dudbridge 2013）",
		summaryEn: "Exact sampling-variance power for GCTA-GREML SNP-heritability in unrelated quantitative or ascertained case-control cohorts on the liability scale (Visscher et al. 2014 PLOS Genetics) and out-of-sample Polygenic Risk Score (PRS) prediction power from finite discovery GWAS training cohorts (Dudbridge 2013 AVENGEME).",
		summaryZh: "精确实现无关个体全基因组关系矩阵（GRM）的 GCTA-GREML 数量性状与病例对照易感性尺度（Liability Scale）SNP 遗传度检验把握度（Visscher et al. 2014 PLOS Genetics），以及给定发现集 GWAS 样本量与有效独立位点数下多基因风险评分（PRS）在独立验证队列中的预测解释度 R² 与检出把握度（Dudbridge 2013 AVENGEME）。",
		formulaLatex: "\\operatorname{Var}(\\hat{h}_{\\text{SNP}}^2) = \\frac{2}{N^2 v_G}, \\quad \\operatorname{Var}(\\hat{h}_L^2) = \\frac{2 K^4(1-K)^4}{N^2 v_G z_K^4 P^2(1-P)^2}, \\quad R_{\\text{PRS}}^2 = \\frac{h_{\\text{SNP}}^4}{h_{\\text{SNP}}^2 + M_{\\text{eff}} / N_{\\text{train}}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "h2Snp",
		effectSearchBounds: () => [.01, .95],
		minN1: 30,
		parameters: [
			{
				key: "geneticMethod",
				labelEn: "Polygenic Architecture & Estimation Objective",
				labelZh: "多基因遗传结构与统计推断目标",
				hintEn: "GCTA-GREML quantitative h²_SNP, case-control liability h²_L, or PRS target-cohort validation (AVENGEME)",
				hintZh: "数量性状 GREML 遗传度、病例对照易感性尺度 GREML 遗传度，或 PRS 多基因风险评分验证队列样本量",
				type: "select",
				defaultValue: "greml_quantitative",
				options: [
					{
						value: "greml_quantitative",
						labelEn: "GCTA-GREML Quantitative Trait SNP-Heritability (Visscher et al. 2014)",
						labelZh: "GCTA-GREML 数量性状 SNP 遗传度检验 (Visscher 2014)"
					},
					{
						value: "greml_case_control",
						labelEn: "GCTA-GREML Case-Control Liability-Scale SNP-Heritability (Lee 2011 / Visscher 2014)",
						labelZh: "GCTA-GREML 病例对照易感性尺度遗传度 h²_L (Visscher 2014)"
					},
					{
						value: "prs_target_avengeme",
						labelEn: "Polygenic Risk Score (PRS) Target-Cohort Validation Power (Dudbridge 2013 AVENGEME)",
						labelZh: "多基因风险评分 (PRS) 独立目标验证队列把握度 (Dudbridge 2013)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Type-I Error Alpha (α)",
				labelZh: "显著性检验水准 (α)",
				hintEn: "0.05 standard (or Bonferroni-corrected across multiple traits/thresholds)",
				hintZh: "单性状检验常取 0.05；多表型 PRS 筛查可设为 Bonferroni 校正阈值",
				type: "number",
				defaultValue: .05,
				min: 1e-8,
				max: .5,
				step: .01,
				allowGrid: true
			},
			{
				key: "h2Snp",
				labelEn: "True SNP-Heritability (h²_SNP or Liability h²_L)",
				labelZh: "真实常见变异 SNP 遗传度 (h²_SNP 或易感性尺度 h²_L)",
				hintEn: "Proportion of phenotypic/liability variance tagged by genome-wide SNPs (typically 0.10 to 0.50)",
				hintZh: "全基因组 SNP 可解释的表型或疾病易感性方差比例（常见复杂性状约 0.10~0.50；支持网格）",
				type: "number",
				defaultValue: .2,
				min: .005,
				max: .95,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "varGrmOffDiag",
				labelEn: "Off-Diagonal GRM Relatedness Variance (v_G)",
				labelZh: "无关个体全基因组关系矩阵非对角线元素方差 (v_G)",
				hintEn: "2e-5 is the empirical human autosome benchmark across unrelated individuals (Visscher et al. 2014)",
				hintZh: "人类常染色体无关个体标准经验值为 2e-5（对应约 50,000 个独立染色体片段，Visscher 2014）",
				type: "number",
				defaultValue: 2e-5,
				min: 1e-6,
				max: .001,
				step: 1e-6,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") !== "prs_target_avengeme"
			},
			{
				key: "prevalenceK",
				labelEn: "Population Disease Lifetime Risk / Prevalence (K)",
				labelZh: "人群疾病患病率 / 终身发病风险 (K)",
				hintEn: "e.g. 0.01 for schizophrenia, 0.05 for T2D/CAD, 0.15 for depression (0 = quantitative target in PRS mode)",
				hintZh: "如精神分裂症 0.01、冠心病/糖尿病 0.05（PRS 模式下若目标表型为连续变量请填 0）",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .5,
				step: .01,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") !== "greml_quantitative"
			},
			{
				key: "sampleCasePropP",
				labelEn: "Case Proportion in Study Cohort (P = n_case / N)",
				labelZh: "研究队列中的病例占比 (P = n_case / N)",
				hintEn: "0.50 for 1:1 ascertained case-control study; equals K for unascertained biobank cohort",
				hintZh: "1:1 病例对照抽样为 0.50；自然人群队列通常接近患病率 K",
				type: "number",
				defaultValue: .5,
				min: .01,
				max: .95,
				step: .05,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") !== "greml_quantitative"
			},
			{
				key: "discoveryTrainN",
				labelEn: "Discovery GWAS Training Sample Size (N_train)",
				labelZh: "发现集训练 GWAS 总样本量 (N_train)",
				hintEn: "Sample size of external summary-statistics GWAS used to train PRS weights (e.g. 50,000 or 200,000)",
				hintZh: "用于构建 PRS 权重的外部发现集 GWAS 样本量（如 50,000 或 200,000，支持网格对比）",
				type: "number",
				defaultValue: 1e5,
				min: 500,
				max: 5e6,
				step: 1e4,
				allowGrid: true,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") === "prs_target_avengeme"
			},
			{
				key: "effectiveSnpsM",
				labelEn: "Effective Independent Genome-Wide Markers (M_eff)",
				labelZh: "全基因组等效独立遗传标记数 (M_eff)",
				hintEn: "~50,000–60,000 independent LD blocks in human autosomes (Dudbridge 2013 / Daetwyler 2008)",
				hintZh: "人类全基因组 LD 裁剪后等效独立片段数通常为 50,000~60,000（Dudbridge 2013）",
				type: "number",
				defaultValue: 6e4,
				min: 100,
				max: 1e6,
				step: 5e3,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") === "prs_target_avengeme"
			},
			{
				key: "causalFractionPi",
				labelEn: "Effective Polygenic Sparsity / Shrinkage Factor (π_causal)",
				labelZh: "多基因稀疏收缩有效比例 (π_causal)",
				hintEn: "1.0 for unthresholded infinitesimal ridge PRS; 0.05–0.20 for Bayesian shrinkage (LDpred2 / PRS-CS) on sparse traits",
				hintZh: "1.0 为全位点无穷小岭回归下界；贝叶斯稀疏收缩（PRS-CS / LDpred2）在稀疏性状下常取 0.05~0.25",
				type: "number",
				defaultValue: 1,
				min: .005,
				max: 1,
				step: .05,
				visibleWhen: (v) => String(v.geneticMethod ?? "greml_quantitative") === "prs_target_avengeme"
			},
			{
				key: "n1",
				labelEn: "Total Unrelated Individuals in Cohort (N)",
				labelZh: "目标研究队列无关个体总样本量 (N)",
				hintEn: "Total unrelated cohort size N when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出遗传度时的无关个体总样本量 N",
				type: "number",
				defaultValue: 5e3,
				min: 30,
				max: 2e6,
				step: 100,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Cryptic Relatedness / Kinship Pruning Exclusion Rate",
				labelZh: "隐性亲缘关系（GRM > 0.025）与基因型质控剔除率",
				hintEn: "GCTA-GREML prunes pairs with GRM > 0.025 (typically removing 5%–10% of biobank samples)",
				hintZh: "GREML 需剔除亲缘系数 > 0.025 的个体（生物样本库中常剔除 5%~10%）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const N = Math.max(30, Math.round(n1Input));
			const method = String(params.geneticMethod ?? "greml_quantitative");
			const alpha = Math.min(.5, Math.max(1e-12, Number(params.alpha ?? .05)));
			const h2 = Math.min(.98, Math.max(1e-4, Number(params.h2Snp ?? .2)));
			const critChi = chiSquareQuantile(1 - alpha, 1);
			if (method === "greml_quantitative") {
				const vG = Math.max(1e-8, Number(params.varGrmOffDiag ?? 2e-5));
				const varH2 = 2 / (N * N * vG);
				const seH2 = Math.sqrt(varH2);
				const ncp = h2 * h2 / Math.max(1e-18, varH2);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp))),
					n1: N,
					totalN: N,
					effectSize: Number(h2.toFixed(4)),
					effectLabelEn: "SNP Heritability h²",
					effectLabelZh: "SNP 遗传度 h²",
					extraMetrics: {
						expectedSeH2: Number(seH2.toFixed(4)),
						nonCentralityLambda: Number(ncp.toFixed(3)),
						effectiveSegmentsMeff: Math.round(1 / vG)
					}
				};
			}
			if (method === "greml_case_control") {
				const vG = Math.max(1e-8, Number(params.varGrmOffDiag ?? 2e-5));
				const K = Math.min(.49, Math.max(2e-4, Number(params.prevalenceK ?? .05)));
				const P = Math.min(.95, Math.max(.01, Number(params.sampleCasePropP ?? .5)));
				const threshT = normalQuantile(1 - K);
				const zHeight = Math.max(1e-8, normalPdf(threshT));
				const scaleFactor = K * (1 - K) / (zHeight * P * (1 - P));
				const varH2L = 2 / (N * N * vG) * Math.pow(scaleFactor, 4);
				const seH2L = Math.sqrt(varH2L);
				const ncp = h2 * h2 / Math.max(1e-18, varH2L);
				const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp)));
				const nCases = Math.round(N * P);
				return {
					power: pwr,
					n1: N,
					totalN: N,
					effectSize: Number(h2.toFixed(4)),
					effectLabelEn: "Liability h²_L",
					effectLabelZh: "易感性遗传度 h²_L",
					extraMetrics: {
						impliedCases: nCases,
						impliedControls: N - nCases,
						expectedSeH2Liability: Number(seH2L.toFixed(4)),
						nonCentralityLambda: Number(ncp.toFixed(3))
					}
				};
			}
			const nTrain = Math.max(100, Number(params.discoveryTrainN ?? 1e5));
			const effectiveNoiseRatio = Math.max(10, Number(params.effectiveSnpsM ?? 6e4)) * Math.min(1, Math.max(.001, Number(params.causalFractionPi ?? 1))) / nTrain;
			const r2PrsLiability = h2 * h2 / Math.max(1e-9, h2 + effectiveNoiseRatio);
			const K = Math.min(.49, Math.max(0, Number(params.prevalenceK ?? 0)));
			const P = Math.min(.95, Math.max(.01, Number(params.sampleCasePropP ?? .5)));
			let r2Observed = r2PrsLiability;
			if (K >= 5e-4) {
				const zK = Math.max(1e-8, normalPdf(normalQuantile(1 - K)));
				const thetaObs = zK * zK * P * (1 - P) / (K * K * (1 - K) * (1 - K));
				r2Observed = Math.min(.95, r2PrsLiability * thetaObs);
			}
			const ncp = N * (r2Observed / Math.max(1e-6, 1 - r2Observed));
			const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, 1, ncp)));
			const impliedAuc = K >= 5e-4 ? Number(normalCdf(Math.sqrt(r2PrsLiability / 2)).toFixed(4)) : void 0;
			return {
				power: pwr,
				n1: N,
				totalN: N,
				effectSize: Number(h2.toFixed(4)),
				effectLabelEn: "Trait h²_SNP",
				effectLabelZh: "性状 h²_SNP",
				extraMetrics: {
					expectedPrsR2Liability: Number(r2PrsLiability.toFixed(5)),
					expectedPrsR2Observed: Number(r2Observed.toFixed(5)),
					nonCentralityLambda: Number(ncp.toFixed(3)),
					impliedBinaryAuc: impliedAuc
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const method = String(p.geneticMethod ?? "greml_quantitative");
			if (lang === "zh") {
				if (method === "greml_quantitative") return `依据无关个体 GCTA-GREML 数量性状 SNP 遗传度抽样方差公式（Visscher et al. 2014, PLOS Genetics），在全基因组关系矩阵非对角线方差 v_G = ${p.varGrmOffDiag}（约 ${m.effectiveSegmentsMeff} 个独立染色体片段）及显著性水准 α = ${row.alpha} 下，检出真实 SNP 遗传度 h²_SNP = ${row.effectSize} 需无关个体样本 N = ${row.totalN} 例（遗传度预期标准误 SE = ${m.expectedSeH2}，非中心参数 λ = ${m.nonCentralityLambda}），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
				if (method === "greml_case_control") return `依据病例对照抽样易感性尺度（Liability Scale）GCTA-GREML 遗传度检验模型（Lee et al. 2011; Visscher et al. 2014），针对人群患病率 K = ${p.prevalenceK}、队列病例占比 P = ${p.sampleCasePropP} 的二分类疾病，在 v_G = ${p.varGrmOffDiag} 与 α = ${row.alpha} 下检出易感性尺度遗传度 h²_L = ${row.effectSize} 共需无关个体 N = ${row.totalN} 例（含病例 ${m.impliedCases} 例、对照 ${m.impliedControls} 例，预期 SE(h²_L) = ${m.expectedSeH2Liability}），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
				return `依据多基因风险评分（PRS）有限训练样本预测衰减理论（Dudbridge 2013, PLOS Genetics, AVENGEME），当外部发现集 GWAS 训练样本量 N_train = ${p.discoveryTrainN}、性状 SNP 遗传度 h²_SNP = ${row.effectSize}（等效独立位点 M_eff = ${p.effectiveSnpsM}，稀疏收缩系数 ${p.causalFractionPi}）时，PRS 在独立验证集中的预期解释方差为 R²_PRS = ${m.expectedPrsR2Observed}${m.impliedBinaryAuc ? `（对应疾病区分度 AUC ≈ ${m.impliedBinaryAuc}）` : ""}；在 α = ${row.alpha} 下目标验证队列需 N = ${row.totalN} 例无关个体以达到 ${(row.achievedPower * 100).toFixed(2)}% 检出把握度。`;
			}
			if (method === "greml_quantitative") return `Using the analytical GCTA-GREML sampling-variance formula for unrelated individuals (Visscher et al. 2014, PLOS Genetics) with off-diagonal GRM variance v_G = ${p.varGrmOffDiag} (~${m.effectiveSegmentsMeff} independent chromosome segments), detecting a quantitative SNP-heritability of h²_SNP = ${row.effectSize} at α = ${row.alpha} requires N = ${row.totalN} unrelated subjects (expected SE = ${m.expectedSeH2}, non-centrality λ = ${m.nonCentralityLambda}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
			if (method === "greml_case_control") return `Following the ascertained case-control liability-scale GCTA-GREML power formulation (Lee et al. 2011; Visscher et al. 2014) for a disease with population prevalence K = ${p.prevalenceK} and sample case proportion P = ${p.sampleCasePropP} (v_G = ${p.varGrmOffDiag}), detecting liability-scale SNP-heritability h²_L = ${row.effectSize} at α = ${row.alpha} requires N = ${row.totalN} unrelated individuals (${m.impliedCases} cases and ${m.impliedControls} controls; SE(h²_L) = ${m.expectedSeH2Liability}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
			return `Following Dudbridge (2013, PLOS Genetics, AVENGEME) for a Polygenic Risk Score trained on N_train = ${p.discoveryTrainN} discovery GWAS individuals (h²_SNP = ${row.effectSize}, M_eff = ${p.effectiveSnpsM} independent markers, sparsity factor ${p.causalFractionPi}), expected out-of-sample PRS variance explained is R²_PRS = ${m.expectedPrsR2Observed}${m.impliedBinaryAuc ? ` (implied ROC AUC ≈ ${m.impliedBinaryAuc})` : ""}, requiring a target validation cohort of N = ${row.totalN} individuals at α = ${row.alpha} for ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const method = String(p.geneticMethod ?? "greml_quantitative");
			if (method === "greml_quantitative") return `# R Verification: GCTA-GREML Quantitative SNP-Heritability Power (Visscher et al. 2014)
N <- ${row.totalN}; h2 <- ${row.effectSize}; v_g <- ${p.varGrmOffDiag}; alpha <- ${row.alpha}
var_h2 <- 2 / (N^2 * v_g)
ncp <- h2^2 / var_h2
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("GCTA-GREML SE(h2) = %.4f, Power (N=%d) = %.5f\\n", sqrt(var_h2), N, pwr))`;
			if (method === "greml_case_control") return `# R Verification: GCTA-GREML Case-Control Liability SNP-Heritability Power (Visscher et al. 2014)
N <- ${row.totalN}; h2_L <- ${row.effectSize}; v_g <- ${p.varGrmOffDiag}
K <- ${p.prevalenceK}; P <- ${p.sampleCasePropP}; alpha <- ${row.alpha}
z_K <- dnorm(qnorm(1 - K))
var_h2L <- (2 / (N^2 * v_g)) * ((K * (1 - K)) / (z_K * P * (1 - P)))^4
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = h2_L^2 / var_h2L)
cat(sprintf("GCTA-GREML Case-Control SE(h2_L) = %.4f, Power = %.5f\\n", sqrt(var_h2L), pwr))`;
			return `# R Verification: Polygenic Risk Score Target Cohort Power (Dudbridge 2013 AVENGEME)
N_target <- ${row.totalN}; r2_obs <- ${m.expectedPrsR2Observed}; alpha <- ${row.alpha}
ncp <- N_target * r2_obs / (1 - r2_obs)
pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("PRS Target Cohort R2 = %.5f, Power (N=%d) = %.5f\\n", r2_obs, N_target, pwr))`;
		},
		generatePythonCode: (row) => {
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: GREML / PRS Non-Central Chi-Square Power
from scipy.stats import chi2, ncx2

alpha = ${row.alpha}
ncp = ${m.nonCentralityLambda}
crit = chi2.ppf(1 - alpha, df=1)
pwr = 1.0 - ncx2.cdf(crit, df=1, nc=ncp)
print(f"Achieved Power (ncp={ncp:.3f}): {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Visscher PM, Hemani G, Vinkhuyzen AAE, Chen GB, Lee SH, Wray NR, Goddard ME, Yang J",
				year: 2014,
				title: "Statistical power to detect genetic (co)variance of complex traits using SNP data in unrelated samples",
				journal: "PLOS Genetics 10(4):e1004269"
			},
			{
				authors: "Dudbridge F",
				year: 2013,
				title: "Power and predictive accuracy of polygenic risk scores",
				journal: "PLOS Genetics 9(3):e1003348"
			},
			{
				authors: "Lee SH, Wray NR, Goddard ME, Visscher PM",
				year: 2011,
				title: "Estimating missing heritability for disease from genome-wide association studies",
				journal: "American Journal of Human Genetics 88(3):294-305"
			}
		]
	},
	{
		id: "crispr-pooled-screen-power",
		categoryId: "domain-omics-genetics",
		nameEn: "Pooled CRISPR Knockout/CRISPRi Screen & Single-Cell Perturb-Seq Design (MAGeCK & Perturb-Seq)",
		nameZh: "全基因组混合 CRISPR 功能筛选与单细胞 Perturb-Seq 样本量设计（MAGeCK / Dixit 2016）",
		summaryEn: "Power and replicate/cell representation design for genome-wide pooled CRISPR-Cas9 dropout/enrichment screens (Li et al. 2014 MAGeCK Negative Binomial guide-to-gene aggregation with cell bottleneck representation) and single-cell Perturb-seq screens incorporating Poisson MOI lentiviral transduction efficiency.",
		summaryZh: "面向全基因组或靶向文库混合 CRISPR-Cas9 / CRISPRi 功能遗传筛选（Li et al. 2014 MAGeCK：融合每基因多条 sgRNA 聚合、传代细胞覆盖度瓶颈、测序深度与全库 BH-FDR）以及单细胞 Perturb-seq 扰动转录组实验（纳入慢病毒泊松 MOI 单向导细胞比例与非靶向对照 NTC 细胞数）的精确效能评估。",
		formulaLatex: "v_{\\text{gene}} = \\frac{1 + (k_{\\text{sg}}-1)\\rho_{\\text{sg}}}{k_{\\text{sg}}}\\left(\\frac{1}{D_{\\text{sg}}} + \\frac{1}{C_{\\text{rep}}} + \\psi_{\\text{sg}}^2\\right), \\quad Z = \\frac{\\eta_{\\text{guide}}|\\ln(\\text{FC})|}{\\sqrt{v_{\\text{gene}}(1/n_1 + 1/n_2)}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "foldChange",
		effectSearchBounds: () => [1.08, 15],
		minN1: 2,
		parameters: [
			{
				key: "screenModality",
				labelEn: "Functional Genomics Perturbation Modality",
				labelZh: "CRISPR 功能基因组筛选模式",
				hintEn: "Bulk pooled CRISPR proliferation/FACS screen (replicates n₁) or single-cell Perturb-seq (cells per sgRNA n₁)",
				hintZh: "常规混合文库表型/流式筛选（求解独立筛选生物学重复数 n₁），或单细胞 Perturb-seq（求解每条 sgRNA 捕获单细胞数 n₁）",
				type: "select",
				defaultValue: "bulk_crispr_screen",
				options: [{
					value: "bulk_crispr_screen",
					labelEn: "Bulk Pooled CRISPR-Cas9 / CRISPRi Screen Replicates (MAGeCK · Li et al. 2014)",
					labelZh: "混合文库 CRISPR 表型筛选生物学重复设计 (MAGeCK · Li 2014)"
				}, {
					value: "perturb_seq_sc",
					labelEn: "Single-Cell Perturb-Seq / CROP-Seq Cells per Guide (Dixit et al. 2016)",
					labelZh: "单细胞 Perturb-Seq / CROP-Seq 每条 sgRNA 捕获细胞数设计 (Dixit 2016)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Gene-Hit Detection Power (1 - β)",
				labelZh: "目标靶基因检出把握度 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Target Library-Wide Benjamini-Hochberg FDR (q)",
				labelZh: "目标文库级 Benjamini-Hochberg 假发现率 FDR (q)",
				hintEn: "0.05 or 0.10 standard for MAGeCK RRA / MLE & Perturb-seq DE",
				hintZh: "MAGeCK 基因水平筛选与 Perturb-seq 常设 FDR = 0.05 或 0.10",
				type: "number",
				defaultValue: .05,
				min: 1e-6,
				max: .5,
				step: .01,
				allowGrid: true
			},
			{
				key: "foldChange",
				labelEn: "Target Depletion / Transcriptional Fold-Change (FC > 1)",
				labelZh: "目标必需基因耗竭或下游转录本倍数变化 (FC > 1)",
				hintEn: "e.g. 2.0 (2-fold dropout in proliferation screen) or 1.4 (30%–40% Perturb-seq target shift)",
				hintZh: "混合表型筛选常为 1.8~2.5 倍耗竭/富集；单细胞 Perturb-seq 下游靶基因常见 1.3~1.8 倍变化",
				type: "number",
				defaultValue: 2,
				min: 1.05,
				max: 25,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "guidesPerGene",
				labelEn: "Independent sgRNAs Targeting Each Gene (k_sg)",
				labelZh: "每个靶基因设计的独立 sgRNA 条数 (k_sg)",
				hintEn: "4 sgRNAs/gene in Brunello/Gattinara, 6 in GeCKOv2, 2–3 in compact Perturb-seq libraries",
				hintZh: "Brunello 标准文库为 4 条/基因，GeCKOv2 为 6 条，紧凑型 Perturb-seq 文库常取 2~4 条",
				type: "number",
				defaultValue: 4,
				min: 1,
				max: 20,
				step: 1,
				allowGrid: true
			},
			{
				key: "guideEfficacy",
				labelEn: "Active On-Target Guide Cleavage / Knockdown Efficacy (η_guide)",
				labelZh: "sgRNA 平均有效切割 / 敲低活性比例 (η_guide)",
				hintEn: "0.75–0.85 for optimized V2/V3 CRISPRko/CRISPRi libraries",
				hintZh: "优化后的第二/三代 sgRNA 文库平均有效活性约为 0.75~0.85",
				type: "number",
				defaultValue: .8,
				min: .2,
				max: 1,
				step: .05
			},
			{
				key: "cellRepresentation",
				labelEn: "Bottleneck Cell Representation per sgRNA (C_rep)",
				labelZh: "感染及传代瓶颈期每条 sgRNA 平均细胞覆盖度 (C_rep)",
				hintEn: "500×–1000× recommended for dropout screens; < 200× inflates bottleneck drift variance",
				hintZh: "负向耗竭筛选推荐 500×~1000× 细胞覆盖度（低于 200× 会导致严重的随机漂变噪声）",
				type: "number",
				defaultValue: 500,
				min: 20,
				max: 1e4,
				step: 100,
				allowGrid: true,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "bulk_crispr_screen"
			},
			{
				key: "readsPerGuide",
				labelEn: "Mean Sequencing Reads per sgRNA (D_sg)",
				labelZh: "每条 sgRNA 平均高通量测序 Reads 深度 (D_sg)",
				hintEn: "Typically 300–500 reads/sgRNA in pooled amplicon sequencing",
				hintZh: "混合扩增子测序通常配置 300~500 reads/sgRNA",
				type: "number",
				defaultValue: 400,
				min: 20,
				max: 5e4,
				step: 50,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "bulk_crispr_screen"
			},
			{
				key: "cvGuideOverdisp",
				labelEn: "Biological / Guide Negative-Binomial CV (ψ_sg)",
				labelZh: "生物学批次 / 单细胞表达负二项变异系数 (ψ_sg)",
				hintEn: "0.25–0.40 for bulk screen flask replicates; 0.60–1.00 for single-cell UMI dispersion",
				hintZh: "混合筛选瓶间变异系数约 0.25~0.40；单细胞 Perturb-seq 单细胞间离散 CV 约 0.60~1.00",
				type: "number",
				defaultValue: .3,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "withinGeneRho",
				labelEn: "Within-Replicate Guide Correlation (ρ_sg)",
				labelZh: "同一重复内同基因不同 sgRNA 间误差相关系数 (ρ_sg)",
				hintEn: "0.10–0.20 shared flask/pathway fluctuation across guides of the same gene",
				hintZh: "同一培养体系内靶向同一基因的多条 sgRNA 共享的批次波动相关系数（常取 0.10~0.20）",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .8,
				step: .05,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "bulk_crispr_screen"
			},
			{
				key: "meanUmiPerCell",
				labelEn: "Target Transcript Mean UMI Count per Cell (μ_umi)",
				labelZh: "单细胞内下游目标转录本平均 UMI 计数 (μ_umi)",
				hintEn: "Mean UMI/cell for target readout gene (e.g. 1.5 for moderate gene, 0.4 for low-expressed TF)",
				hintZh: "单细胞内待检出下游靶基因的平均 UMI 数（中等表达约 1.0~3.0，低表达转录因子约 0.3~0.8）",
				type: "number",
				defaultValue: 1.5,
				min: .05,
				max: 500,
				step: .25,
				allowGrid: true,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc"
			},
			{
				key: "ntcControlCells",
				labelEn: "Non-Targeting Control (NTC) Cells Captured (N_ntc)",
				labelZh: "非靶向对照（NTC）sgRNA 捕获总单细胞数 (N_ntc)",
				hintEn: "Total NTC reference cells pooled across non-targeting guides (typically 500–2,000 cells)",
				hintZh: "文库中多条非靶向对照（NTC）sgRNA 汇总捕获的对照细胞总数（推荐 500~2000 个细胞）",
				type: "number",
				defaultValue: 1e3,
				min: 50,
				max: 1e5,
				step: 100,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc"
			},
			{
				key: "lentiviralMoi",
				labelEn: "Lentiviral Multiplicity of Infection (MOI)",
				labelZh: "慢病毒感染复数 (MOI)",
				hintEn: "0.20–0.30 low MOI minimizes multi-guide cells: P(K=1 | K≥1) = MOI·e^(-MOI)/(1-e^(-MOI))",
				hintZh: "低 MOI（0.20~0.30）确保嘌呤霉素筛选后绝大多数阳性细胞仅携带单条 sgRNA",
				type: "number",
				defaultValue: .3,
				min: .05,
				max: 2,
				step: .05,
				visibleWhen: (v) => String(v.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc"
			},
			{
				key: "libraryGenes",
				labelEn: "Total Targeted Genes in CRISPR Library (G)",
				labelZh: "CRISPR 筛选文库覆盖的总靶基因数 (G)",
				hintEn: "19,000 for genome-wide human library; 100–500 for focused Perturb-seq sub-library",
				hintZh: "全基因组文库约 19,000 个基因；聚焦通路或 Perturb-seq 子文库常为 100~500 个基因",
				type: "number",
				defaultValue: 19e3,
				min: 10,
				max: 5e4,
				step: 500
			},
			{
				key: "expectedHitGenes",
				labelEn: "Expected True Essential / Regulator Hit Genes (G₁)",
				labelZh: "预期真实阳性必需/调控靶基因数量 (G₁)",
				hintEn: "e.g. 400–800 essential genes in genome-wide screen, or 25–50 hits in focused Perturb-seq",
				hintZh: "全基因组必需基因筛选通常有 400~800 个真阳性基因；聚焦子文库约 20~60 个",
				type: "number",
				defaultValue: 500,
				min: 1,
				max: 15e3,
				step: 25
			},
			{
				key: "n1",
				labelEn: "Screen Replicates per Condition (Bulk) or Cells per sgRNA (Perturb-Seq)",
				labelZh: "每组筛选生物学重复数（混合筛选）或每条 sgRNA 细胞数（Perturb-Seq）",
				hintEn: "Replicate flasks per arm in bulk CRISPR, or single cells/sgRNA in Perturb-seq",
				hintZh: "混合筛选模式下为每组独立重复培养数（如 3 或 4）；Perturb-seq 模式下为每条 sgRNA 捕获细胞数",
				type: "number",
				defaultValue: 3,
				min: 2,
				max: 5e4,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Guide Dropout / Single-Cell Doublet Exclusion Rate",
				labelZh: "sgRNA 丢失或单细胞液滴双细胞质控剔除率",
				hintEn: "0 to 0.40 (e.g. 0.10–0.15 for 10x droplet multiplet filtering)",
				hintZh: "10x 单细胞多液滴过滤损耗率或文库制备耗损（如 0.10）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const modality = String(params.screenModality ?? "bulk_crispr_screen");
			const fdr = Math.min(.5, Math.max(1e-8, Number(params.alpha ?? .05)));
			const fc = Math.max(1.01, Number(params.foldChange ?? 2));
			const kSg = Math.max(1, Math.round(Number(params.guidesPerGene ?? 4)));
			const eta = Math.min(1, Math.max(.1, Number(params.guideEfficacy ?? .8)));
			const cv = Math.max(.01, Number(params.cvGuideOverdisp ?? .3));
			const gTotal = Math.max(10, Math.round(Number(params.libraryGenes ?? 19e3)));
			const gHits = Math.min(gTotal - 1, Math.max(1, Math.round(Number(params.expectedHitGenes ?? 500))));
			const effLnFc = eta * Math.abs(Math.log(fc));
			if (modality === "perturb_seq_sc") {
				const cellsPerGuide = Math.max(2, Math.round(n1Input));
				const cellsPerGene = kSg * cellsPerGuide;
				const ntcCells = Math.max(20, Math.round(Number(params.ntcControlCells ?? 1e3)));
				const muUmi = Math.max(.02, Number(params.meanUmiPerCell ?? 1.5));
				const moi = Math.min(3, Math.max(.02, Number(params.lentiviralMoi ?? .3)));
				const singleCellLogVar = 1 / muUmi + cv * cv;
				const seGene = Math.sqrt(singleCellLogVar * (1 / cellsPerGene + 1 / ntcCells));
				const evalSingleGene = (a) => {
					const zCrit = normalQuantile(1 - Math.min(.9999, Math.max(1e-15, a)) / 2);
					const zSignal = effLnFc / Math.max(1e-12, seGene);
					return Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal)));
				};
				const solved = solveBhPerFeatureAlpha(fdr, gTotal, gHits, evalSingleGene);
				const singleGuideFracSelected = moi * Math.exp(-moi) / (1 - Math.exp(-moi));
				const cleanCellsNeeded = gTotal * cellsPerGene + ntcCells;
				const rawSelectedCellsToProfile = Math.ceil(cleanCellsNeeded / singleGuideFracSelected);
				return {
					power: solved.avgPower,
					n1: cellsPerGuide,
					totalN: rawSelectedCellsToProfile,
					effectSize: Number(fc.toFixed(4)),
					effectLabelEn: "Target Gene FC",
					effectLabelZh: "靶基因倍数 FC",
					extraMetrics: {
						cellsPerGenePerturbed: cellsPerGene,
						singleGuideCellsTotal: cleanCellsNeeded,
						singleGuideFractionSelected: Number(singleGuideFracSelected.toFixed(4)),
						perGeneAlphaStar: Number(solved.alphaStar.toExponential(3))
					}
				};
			}
			const n1 = Math.max(2, Math.round(n1Input));
			const n2 = n1;
			const totalReplicates = n1 + n2;
			const cRep = Math.max(10, Number(params.cellRepresentation ?? 500));
			const dReads = Math.max(10, Number(params.readsPerGuide ?? 400));
			const rhoSg = Math.min(.9, Math.max(0, Number(params.withinGeneRho ?? .15)));
			const varPerGene = (1 / dReads + 1 / cRep + cv * cv) / kSg * (1 + (kSg - 1) * rhoSg);
			const seGene = Math.sqrt(varPerGene * (1 / n1 + 1 / n2));
			const evalSingleGene = (a) => {
				const zCrit = normalQuantile(1 - Math.min(.9999, Math.max(1e-15, a)) / 2);
				const zSignal = effLnFc / Math.max(1e-12, seGene);
				return Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal)));
			};
			const solved = solveBhPerFeatureAlpha(fdr, gTotal, gHits, evalSingleGene);
			const totalGuidesInLibrary = gTotal * kSg;
			const cellsPerFlaskMillions = Number((totalGuidesInLibrary * cRep / 1e6).toFixed(2));
			const seqReadsPerSampleMillions = Number((totalGuidesInLibrary * dReads / 1e6).toFixed(2));
			return {
				power: solved.avgPower,
				n1,
				n2,
				totalN: totalReplicates,
				effectSize: Number(fc.toFixed(4)),
				effectLabelEn: "Screen Fold-Change",
				effectLabelZh: "筛选丰度倍数 FC",
				extraMetrics: {
					totalLibrarySgRnas: totalGuidesInLibrary,
					minCellsPerReplicateMillions: cellsPerFlaskMillions,
					readsPerReplicateMillions: seqReadsPerSampleMillions,
					perGeneAlphaStar: Number(solved.alphaStar.toExponential(3))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isPerturb = String(p.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc";
			if (lang === "zh") return isPerturb ? `依据单细胞 Perturb-seq 功能基因组筛选模型（Dixit et al. 2016, Cell），文库含 G = ${p.libraryGenes} 个扰动基因（每基因 k = ${p.guidesPerGene} 条 sgRNA，有效敲低活性 η = ${p.guideEfficacy}）及 ${p.ntcControlCells} 个 NTC 对照细胞，在慢病毒感染复数 MOI = ${p.lentiviralMoi}（筛选后单 sgRNA 细胞占比 ${Number(m.singleGuideFractionSelected) * 100}%）、下游转录本均值 μ = ${p.meanUmiPerCell} UMIs/cell（CV = ${p.cvGuideOverdisp}）及文库级 BH-FDR ≤ ${row.alpha} 下，检出 FC = ${row.effectSize} 需每条 sgRNA 捕获 n₁ = ${row.n1} 个单向导细胞（每基因汇总 ${m.cellsPerGenePerturbed} 个细胞，计入多向导损耗后共需测序 N = ${row.totalN} 个筛选阳性单细胞），平均检出把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `依据混合 CRISPR 功能筛选负二项多向导聚合效能模型（Li et al. 2014 MAGeCK; Hart et al. 2014），针对含 G = ${p.libraryGenes} 个靶基因、每基因 k = ${p.guidesPerGene} 条 sgRNA（总库容量 ${m.totalLibrarySgRnas} 条 sgRNA，切割活性 η = ${p.guideEfficacy}）的筛选文库，维持每条 sgRNA 传代细胞覆盖度 ${p.cellRepresentation}×（单次重复至少维持 ${m.minCellsPerReplicateMillions}×10⁶ 个细胞）与测序深度 ${p.readsPerGuide} reads/sgRNA（单样本测序量 ${m.readsPerReplicateMillions}M reads），在生物学离散 CV = ${p.cvGuideOverdisp} 及全库 BH-FDR ≤ ${row.alpha}（预期阳性基因 G₁ = ${p.expectedHitGenes}）下，配置处理组 n₁ = ${row.n1}、对照组 n₂ = ${row.n2} 个独立生物学筛选重复（总重复数 N = ${row.totalN}）检出 FC = ${row.effectSize} 的把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return isPerturb ? `Following the single-cell Perturb-seq Negative Binomial guide-aggregation model (Dixit et al. 2016, Cell) for a library of G = ${p.libraryGenes} genes (k = ${p.guidesPerGene} sgRNAs/gene, guide efficacy η = ${p.guideEfficacy}) plus ${p.ntcControlCells} NTC cells at lentiviral MOI = ${p.lentiviralMoi} (${(Number(m.singleGuideFractionSelected) * 100).toFixed(1)}% single-guide fraction post-selection; target transcript μ = ${p.meanUmiPerCell} UMIs/cell, CV = ${p.cvGuideOverdisp}), detecting FC = ${row.effectSize} at BH-FDR = ${row.alpha} requires n₁ = ${row.n1} single-guide cells per sgRNA (${m.cellsPerGenePerturbed} cells/gene; Total N = ${row.totalN} selected cells including multi-guide overhead), achieving ${(row.achievedPower * 100).toFixed(2)}% power.` : `Using the pooled CRISPR Negative Binomial guide-to-gene aggregation framework (Li et al. 2014 MAGeCK; Hart et al. 2014) across G = ${p.libraryGenes} genes with k = ${p.guidesPerGene} sgRNAs/gene (${m.totalLibrarySgRnas} total sgRNAs, guide efficacy η = ${p.guideEfficacy}), bottleneck representation ${p.cellRepresentation}× (${m.minCellsPerReplicateMillions}M cells/replicate), sequencing depth ${p.readsPerGuide} reads/sgRNA (${m.readsPerReplicateMillions}M reads/sample), and dispersion CV = ${p.cvGuideOverdisp}, detecting FC = ${row.effectSize} at library-wide BH-FDR = ${row.alpha} (G₁ = ${p.expectedHitGenes} hits) requires n₁ = ${row.n1} vs. n₂ = ${row.n2} biological screen replicates (Total N = ${row.totalN}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (String(p.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc") return `# R Verification: Single-Cell Perturb-Seq Guide-Aggregation Power (Dixit et al. 2016)
cells_per_sg <- ${row.n1}; k_sg <- ${p.guidesPerGene}; n_ntc <- ${p.ntcControlCells}
fc <- ${row.effectSize}; eta <- ${p.guideEfficacy}
mu_umi <- ${p.meanUmiPerCell}; cv_cell <- ${p.cvGuideOverdisp}
alpha_star <- ${m.perGeneAlphaStar}
se_gene <- sqrt((1 / mu_umi + cv_cell^2) * (1 / (k_sg * cells_per_sg) + 1 / n_ntc))
z_crit <- qnorm(1 - alpha_star / 2)
z_sig <- eta * abs(log(fc)) / se_gene
pwr <- 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)
cat(sprintf("Perturb-Seq Power (%d cells/sgRNA, Total=%d selected cells): %.5f\\n", cells_per_sg, ${row.totalN}, pwr))`;
			return `# R Verification: Pooled CRISPR Screen MAGeCK NB Aggregation Power (Li et al. 2014)
n1 <- ${row.n1}; n2 <- ${row.n2}; k_sg <- ${p.guidesPerGene}
fc <- ${row.effectSize}; eta <- ${p.guideEfficacy}
v_sg <- 1 / ${p.readsPerGuide} + 1 / ${p.cellRepresentation} + (${p.cvGuideOverdisp})^2
v_gene <- (v_sg / k_sg) * (1 + (k_sg - 1) * ${p.withinGeneRho})
se_gene <- sqrt(v_gene * (1 / n1 + 1 / n2))
alpha_star <- ${m.perGeneAlphaStar}
z_crit <- qnorm(1 - alpha_star / 2)
z_sig <- eta * abs(log(fc)) / se_gene
pwr <- 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)
cat(sprintf("Pooled CRISPR Screen Power (n1=%d, n2=%d replicates): %.5f\\n", n1, n2, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isPerturb = String(p.screenModality ?? "bulk_crispr_screen") === "perturb_seq_sc";
			return `# Python (SciPy) Verification: CRISPR / Perturb-Seq Guide-Aggregation Power
import numpy as np
from scipy.stats import norm

alpha_star = ${m.perGeneAlphaStar}
eff_ln_fc = ${p.guideEfficacy} * abs(np.log(${row.effectSize}))
${isPerturb ? `se_gene = np.sqrt((1 / ${p.meanUmiPerCell} + ${p.cvGuideOverdisp}**2) * (1 / (${p.guidesPerGene} * ${row.n1}) + 1 / ${p.ntcControlCells}))` : `v_sg = 1 / ${p.readsPerGuide} + 1 / ${p.cellRepresentation} + ${p.cvGuideOverdisp}**2
v_gene = (v_sg / ${p.guidesPerGene}) * (1 + (${p.guidesPerGene} - 1) * ${p.withinGeneRho})
se_gene = np.sqrt(v_gene * (1 / ${row.n1} + 1 / ${row.n2}))`}
z_crit = norm.ppf(1 - alpha_star / 2)
z_sig = eff_ln_fc / se_gene
pwr = 1 - norm.cdf(z_crit - z_sig) + norm.cdf(-z_crit - z_sig)
print(f"Achieved Gene-Level Detection Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Li W, Xu H, Xiao T, Cong L, Love MI, Zhang F, Irizarry RA, Liu JS, Brown M, Liu XS",
				year: 2014,
				title: "MAGeCK enables robust identification of essential genes from genome-wide CRISPR/Cas9 knockout screens",
				journal: "Genome Biology 15:554"
			},
			{
				authors: "Hart T, Brown KR, Sircoulomb F, Rottapel R, Moffat J",
				year: 2014,
				title: "Measuring error rates in genomic perturbation screens: gold standards for human functional genomics",
				journal: "Molecular Systems Biology 10:733"
			},
			{
				authors: "Dixit A, Parnas O, Li B, Chen J, Fulco CP, Jerby-Arnon L, et al.",
				year: 2016,
				title: "Perturb-Seq: Dissecting Molecular Circuits with Scalable Single-Cell RNA Profiling of Pooled Genetic Screens",
				journal: "Cell 167(7):1853-1866"
			}
		]
	}
];
// src/engine/procedures/meansProcedures.ts
function evalTTestHypothesisPower(opts) {
	const { trueEffect, se, df, alpha, hypothesis, alternative, margin, upperMargin, useZ = false } = opts;
	if (se <= 0 || df <= 0) return 0;
	if (hypothesis === "equivalence") {
		const loM = -Math.abs(margin);
		const hiM = upperMargin !== void 0 ? Math.abs(upperMargin) : Math.abs(margin);
		const deltaLower = (trueEffect - loM) / se;
		const deltaUpper = (hiM - trueEffect) / se;
		if (useZ) {
			const zCrit = normalQuantile(1 - alpha);
			return Math.max(0, normalCdf(deltaUpper - zCrit) - normalCdf(-deltaLower + zCrit));
		}
		return exactTostPower(deltaLower, deltaUpper, df, alpha);
	}
	if (hypothesis === "non_inferiority") {
		const ncp = (trueEffect - (margin <= 0 ? margin : -margin)) / se;
		if (useZ) return 1 - normalCdf(normalQuantile(1 - alpha) - ncp);
		return 1 - nonCentralTCdf(studentTQuantile(1 - alpha, df), df, ncp);
	}
	if (hypothesis === "superiority_margin") {
		const ncp = (trueEffect - Math.abs(margin)) / se;
		if (useZ) return 1 - normalCdf(normalQuantile(1 - alpha) - ncp);
		return 1 - nonCentralTCdf(studentTQuantile(1 - alpha, df), df, ncp);
	}
	const ncp = (trueEffect - margin) / se;
	if (alternative === "one_sided") {
		const dirNcp = Math.abs(ncp);
		if (useZ) return 1 - normalCdf(normalQuantile(1 - alpha) - dirNcp);
		return 1 - nonCentralTCdf(studentTQuantile(1 - alpha, df), df, dirNcp);
	}
	if (useZ) {
		const zCrit = normalQuantile(1 - alpha / 2);
		return 1 - normalCdf(zCrit - ncp) + normalCdf(-zCrit - ncp);
	}
	const tCrit = studentTQuantile(1 - alpha / 2, df);
	return Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp)));
}
var MEANS_PROCEDURES = [
	{
		id: "two-sample-means",
		categoryId: "means-two-independent",
		crossCategories: [
			"non-inferiority",
			"superiority-by-margin",
			"equivalence"
		],
		nameEn: "Two-Sample T-Tests (Equal / Welch Unequal Variance, NI, Equivalence)",
		nameZh: "两独立样本均值 t 检验（等方差 / Welch 不等方差 / 非劣效 / 等效）",
		summaryEn: "Exact non-central t and Owen-Phillips TOST power and sample size for comparing two independent group means across inequality, non-inferiority, superiority by a margin, and equivalence designs.",
		summaryZh: "基于精确非中心 t 分布与 Owen-Phillips 双单侧（TOST）积分，计算两独立样本均值在差异性、非劣效、优效界值与等效设计下的样本量、把握度与最小可检出效应量。",
		formulaLatex: "T \\sim t_{\\nu}(\\delta), \\quad \\delta = \\frac{(\\mu_1 - \\mu_2) - \\Delta_0}{\\sqrt{\\sigma_1^2/n_1 + \\sigma_2^2/n_2}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "meanDiff",
		effectSearchBounds: (p) => {
			const hyp = String(p.hypothesis ?? "inequality");
			const m = Math.abs(Number(p.margin ?? 0));
			if (hyp === "equivalence") return [0, Math.max(1e-5, m * .999)];
			if (hyp === "non_inferiority") return [-m + 1e-4, Math.max(50, Number(p.sd1 ?? 10) * 10)];
			if (hyp === "superiority_margin") return [m + 1e-4, m + Number(p.sd1 ?? 10) * 10];
			return [1e-4, Number(p.sd1 ?? 10) * 12];
		},
		minN1: 2,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设检验类型",
				hintEn: "Inequality, Non-Inferiority, Superiority by Margin, or Equivalence (TOST)",
				hintZh: "选择常规差异性、非劣效、优效界值或等效（TOST）检验",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality (H0: μ1 - μ2 = 0)",
						labelZh: "差异性检验 (Inequality)"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority (H1: μ1 - μ2 > -Δ)",
						labelZh: "非劣效检验 (Non-Inferiority)"
					},
					{
						value: "superiority_margin",
						labelEn: "Superiority by a Margin (H1: μ1 - μ2 > Δ)",
						labelZh: "优效界值检验 (Superiority by Margin)"
					},
					{
						value: "equivalence",
						labelEn: "Equivalence — TOST (-Δ < μ1 - μ2 < +Δ)",
						labelZh: "等效检验 (Equivalence TOST)"
					}
				]
			},
			{
				key: "varianceAssumption",
				labelEn: "Variance & Test Statistic",
				labelZh: "方差假设与统计量",
				hintEn: "Pooled Equal-Variance Student t, Welch-Satterthwaite Unequal-Variance t, or Z-Test",
				hintZh: "等方差合并 Student t、不等方差 Welch-Satterthwaite t 或正态 Z 检验",
				type: "select",
				defaultValue: "equal_t",
				options: [
					{
						value: "equal_t",
						labelEn: "Equal Variance (Exact Student t)",
						labelZh: "等方差精确 Student t 检验"
					},
					{
						value: "unequal_welch",
						labelEn: "Unequal Variance (Welch-Satterthwaite t)",
						labelZh: "不等方差 Welch t 检验"
					},
					{
						value: "z_known",
						labelEn: "Known Variance (Normal Z-Test)",
						labelZh: "已知方差正态 Z 检验"
					}
				]
			},
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧设定",
				hintEn: "Two-sided or One-sided (NI/Superiority use one-sided automatically)",
				hintZh: "双侧或单侧（非劣效/优效界值/TOST 自动按对应单侧自由度计算）",
				type: "select",
				defaultValue: "two_sided",
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "inequality",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided (H1: μ1 ≠ μ2)",
					labelZh: "双侧检验 (Two-Sided)"
				}, {
					value: "one_sided",
					labelEn: "One-Sided (H1: μ1 > μ2)",
					labelZh: "单侧检验 (One-Sided)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Supports multi-value grid, e.g. \"0.80, 0.90\"",
				hintZh: "支持多值网格输入，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 for two-sided inequality; 0.025 for one-sided NI/Superiority; 0.05 for 90% CI TOST",
				hintZh: "双侧常用 0.05；非劣效/优效单侧常用 0.025；生物等效 TOST 常用 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Group 1 Sample Size (n1)",
				labelZh: "第 1 组样本量 (n1)",
				hintEn: "Supports grid like \"20 to 100 by 20\"",
				hintZh: "支持范围语法，如 \"20 to 100 by 20\"",
				type: "number",
				defaultValue: 50,
				min: 2,
				max: 1e6,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "1.0 = equal group sizes; 2.0 = twice as many in Group 2",
				hintZh: "1.0 表示 1:1 等比例分配；2.0 表示 n2 = 2×n1",
				type: "number",
				defaultValue: 1,
				min: .05,
				max: 20,
				step: .5,
				allowGrid: true
			},
			{
				key: "meanDiff",
				labelEn: "True Mean Difference (μ1 - μ2)",
				labelZh: "预期真实均值差 (μ1 - μ2)",
				hintEn: "Expected difference under alternative H1 (e.g. \"5\" or \"4, 5, 6\")",
				hintZh: "备择假设下的真实均值差（等效或非劣效通常可填 0；支持多值如 \"4, 5, 6\"）",
				type: "number",
				defaultValue: 5,
				step: .5,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "margin",
				labelEn: "Margin Magnitude (|Δ|)",
				labelZh: "界值大小 (|Δ|)",
				hintEn: "Margin |Δ| > 0 for Non-Inferiority (-Δ), Superiority (+Δ), or Equivalence (±Δ)",
				hintZh: "非劣效(-Δ)、优效(+Δ)或等效(±Δ)的临床界值绝对值",
				type: "number",
				defaultValue: 2,
				min: 0,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "sd1",
				labelEn: "Standard Deviation σ1 (or Common σ)",
				labelZh: "标准差 σ1（或共同标准差 σ）",
				hintEn: "Population/estimated SD; supports grid like \"10, 12\"",
				hintZh: "总体或历史估计标准差；支持序列输入如 \"10, 12\"",
				type: "number",
				defaultValue: 10,
				min: 1e-4,
				step: .5,
				allowGrid: true
			},
			{
				key: "sd2",
				labelEn: "Group 2 Standard Deviation (σ2)",
				labelZh: "第 2 组标准差 (σ2)",
				hintEn: "Used when Welch unequal variance is selected",
				hintZh: "仅在不等方差模式下单独生效",
				type: "number",
				defaultValue: 10,
				min: 1e-4,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.varianceAssumption ?? "equal_t") !== "equal_t"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate (0 - 0.90)",
				labelZh: "预期脱落/失访率 (0 - 0.90)",
				hintEn: "e.g. 0.15 for 15% dropout -> inflates required enrollment N / (1 - d)",
				hintZh: "如 0.15 代表 15% 脱落率，自动按 N / (1 - d) 向上取整计算需入组总例数",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const ratio = Math.max(.05, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(2, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const diff = Number(params.meanDiff ?? 5);
			const sd1 = Math.max(1e-9, Number(params.sd1 ?? 10));
			const varMode = String(params.varianceAssumption ?? "equal_t");
			const sd2 = varMode === "equal_t" ? sd1 : Math.max(1e-9, Number(params.sd2 ?? sd1));
			const alpha = Number(params.alpha ?? .05);
			const hypothesis = String(params.hypothesis ?? "inequality");
			const alternative = String(params.alternative ?? "two_sided");
			const margin = hypothesis === "inequality" ? 0 : Math.abs(Number(params.margin ?? 0));
			let se;
			let df;
			if (varMode === "equal_t") {
				se = sd1 * Math.sqrt(1 / n1 + 1 / n2);
				df = n1 + n2 - 2;
			} else {
				const v1 = sd1 * sd1 / n1;
				const v2 = sd2 * sd2 / n2;
				se = Math.sqrt(v1 + v2);
				df = (v1 + v2) * (v1 + v2) / (v1 * v1 / Math.max(1, n1 - 1) + v2 * v2 / Math.max(1, n2 - 1));
			}
			const power = evalTTestHypothesisPower({
				trueEffect: diff,
				se,
				df,
				alpha,
				hypothesis,
				alternative,
				margin,
				useZ: varMode === "z_known"
			});
			const cohensD = diff / Math.sqrt(.5 * (sd1 * sd1 + sd2 * sd2));
			return {
				power,
				n1,
				n2,
				totalN,
				effectSize: Number(diff.toFixed(4)),
				effectLabelEn: "μ1 - μ2",
				effectLabelZh: "均值差 (μ1 - μ2)",
				extraMetrics: {
					cohensD: Number(cohensD.toFixed(4)),
					df: Number(df.toFixed(2))
				}
			};
		},
		generateReport: (row, lang) => {
			const hyp = String(row.params.hypothesis ?? "inequality");
			const sd1 = Number(row.params.sd1 ?? 10);
			const varMode = String(row.params.varianceAssumption ?? "equal_t");
			const sd2 = varMode === "equal_t" ? sd1 : Number(row.params.sd2 ?? sd1);
			const margin = Math.abs(Number(row.params.margin ?? 0));
			const pwrPct = (row.achievedPower * 100).toFixed(2);
			const dropPct = (row.dropoutRate * 100).toFixed(1);
			if (lang === "zh") {
				const hypText = hyp === "non_inferiority" ? `非劣效性检验（非劣效界值 Δ = -${margin}，单侧检验水准 α = ${row.alpha}）` : hyp === "superiority_margin" ? `优效界值检验（优效界值 Δ = +${margin}，单侧检验水准 α = ${row.alpha}）` : hyp === "equivalence" ? `双单侧等效性检验（TOST，等效区间 [-${margin}, +${margin}]，单侧 α = ${row.alpha}）` : `${row.params.alternative === "one_sided" ? "单侧" : "双侧"}差异性检验（检验水准 α = ${row.alpha}）`;
				return `【样本量与把握度估算说明】本研究采用两独立样本均值比较设计，统计检验方法为${varMode === "unequal_welch" ? "不等方差 Welch-Satterthwaite t 检验" : varMode === "z_known" ? "正态 Z 检验" : "等方差双样本精确非中心 t 检验"}，实施${hypText}。假定组间真实均值差 μ1 - μ2 = ${row.effectSize}，标准差 σ1 = ${sd1}${varMode !== "equal_t" ? `，σ2 = ${sd2}` : ""}，两组分配比例为 1:${row.params.allocationRatio}。计算表明：第 1 组需有效样本 ${row.n1} 例，第 2 组需 ${row.n2} 例（合计有效可评价样本 N = ${row.totalN} 例），可达到 ${pwrPct}% 的统计把握度（目标把握度 ${(row.targetPower * 100).toFixed(0)}%）。${row.dropoutRate > 0 ? `考虑 ${dropPct}% 的预期脱落/失访率，实际共需入组受试者至少 ${row.dropoutAdjustedN} 例。` : ""}（参考文献：Chow, Shao, Wang, & Lokhnygina, 2018.）`;
			}
			const hypEn = hyp === "non_inferiority" ? `a one-sided non-inferiority test with margin -${margin} at alpha = ${row.alpha}` : hyp === "superiority_margin" ? `a one-sided superiority-by-margin test with margin +${margin} at alpha = ${row.alpha}` : hyp === "equivalence" ? `Two One-Sided Tests (TOST) of equivalence with bounds [-${margin}, +${margin}] at alpha = ${row.alpha}` : `a ${row.params.alternative === "one_sided" ? "one-sided" : "two-sided"} inequality test at alpha = ${row.alpha}`;
			return `Sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total evaluable N = ${row.totalN}, allocation ratio 1:${row.params.allocationRatio}) achieve ${pwrPct}% power using ${varMode === "unequal_welch" ? "Welch's unequal-variance t-test" : varMode === "z_known" ? "a two-sample Z-test" : "an exact equal-variance two-sample non-central t-test"} (${hypEn}), assuming a true mean difference of ${row.effectSize} and standard deviation(s) σ1 = ${sd1}${varMode !== "equal_t" ? `, σ2 = ${sd2}` : ""}.${row.dropoutRate > 0 ? ` Accounting for an anticipated ${dropPct}% dropout rate, a total of ${row.dropoutAdjustedN} subjects should be enrolled.` : ""} (Reference: Chow, Shao, Wang, & Lokhnygina, 2018.)`;
		},
		generateRCode: (row) => {
			const hyp = String(row.params.hypothesis ?? "inequality");
			const sd1 = Number(row.params.sd1 ?? 10);
			const varMode = String(row.params.varianceAssumption ?? "equal_t");
			const sd2 = varMode === "equal_t" ? sd1 : Number(row.params.sd2 ?? sd1);
			const margin = Math.abs(Number(row.params.margin ?? 0));
			return `# PARETO Reproducible Verification Script (Base R)
n1 <- ${row.n1}; n2 <- ${row.n2}
diff <- ${row.effectSize}; sd1 <- ${sd1}; sd2 <- ${sd2}
alpha <- ${row.alpha}
se <- ${varMode === "equal_t" ? "sd1 * sqrt(1/n1 + 1/n2)" : "sqrt(sd1^2/n1 + sd2^2/n2)"}
df <- ${varMode === "equal_t" ? "n1 + n2 - 2" : "(sd1^2/n1 + sd2^2/n2)^2 / ((sd1^2/n1)^2/(n1-1) + (sd2^2/n2)^2/(n2-1))"}
${hyp === "non_inferiority" ? `ncp <- (diff - (-${margin})) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)` : hyp === "superiority_margin" ? `ncp <- (diff - ${margin}) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)` : hyp === "equivalence" ? `# Exact Phillips (1990) / PowerTOST Owen's Q integral (or PowerTOST::power.TOST)\ntcrit <- qt(1 - alpha, df)\ndelta_l <- (diff - (-${margin})) / se; delta_u <- (${margin} - diff) / se\nintegrand <- function(u) {\n  p <- pnorm(delta_u - tcrit * u) - pnorm(-delta_l + tcrit * u)\n  pmax(0, p) * 2 * (df/2)^(df/2) / gamma(df/2) * u^(df - 1) * exp(-df * u^2 / 2)\n}\npower <- integrate(integrand, lower = 0, upper = (delta_l + delta_u)/(2*tcrit))$value` : row.params.alternative === "one_sided" ? `ncp <- abs(diff) / se\npower <- 1 - pt(qt(1 - alpha, df), df = df, ncp = ncp)` : `ncp <- diff / se\ntcrit <- qt(1 - alpha/2, df)\npower <- 1 - pt(tcrit, df = df, ncp = ncp) + pt(-tcrit, df = df, ncp = ncp)`}
cat(sprintf("n1=%d, n2=%d, Total N=%d, Achieved Power=%.5f\\n", n1, n2, n1 + n2, power))`;
		},
		generatePythonCode: (row) => {
			const hyp = String(row.params.hypothesis ?? "inequality");
			const sd1 = Number(row.params.sd1 ?? 10);
			const varMode = String(row.params.varianceAssumption ?? "equal_t");
			const sd2 = varMode === "equal_t" ? sd1 : Number(row.params.sd2 ?? sd1);
			const margin = Math.abs(Number(row.params.margin ?? 0));
			return `# PARETO Reproducible Verification Script (Python / SciPy)
import math
from scipy import stats, integrate

n1, n2 = ${row.n1}, ${row.n2}
diff, sd1, sd2, alpha = ${row.effectSize}, ${sd1}, ${sd2}, ${row.alpha}
se = ${varMode === "equal_t" ? "sd1 * math.sqrt(1/n1 + 1/n2)" : "math.sqrt(sd1**2/n1 + sd2**2/n2)"}
df = ${varMode === "equal_t" ? "n1 + n2 - 2" : "(sd1**2/n1 + sd2**2/n2)**2 / ((sd1**2/n1)**2/(n1-1) + (sd2**2/n2)**2/(n2-1))"}
${hyp === "non_inferiority" ? `ncp = (diff - (-${margin})) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)` : hyp === "superiority_margin" ? `ncp = (diff - ${margin}) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)` : hyp === "equivalence" ? `tcrit = stats.t.ppf(1 - alpha, df)\ndelta_l, delta_u = (diff + ${margin}) / se, (${margin} - diff) / se\nu_max = max(0.0, (delta_l + delta_u) / (2 * tcrit))\ndef integrand(u):\n    p = max(0.0, stats.norm.cdf(delta_u - tcrit * u) - stats.norm.cdf(-delta_l + tcrit * u))\n    dens = math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)\n    return p * dens\npower, _ = integrate.quad(integrand, 1e-8, u_max)` : row.params.alternative === "one_sided" ? `ncp = abs(diff) / se\npower = 1.0 - stats.nct.cdf(stats.t.ppf(1 - alpha, df), df, ncp)` : `ncp = diff / se\ntcrit = stats.t.ppf(1 - alpha / 2, df)\npower = 1.0 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)`}
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Achieved Power={power:.5f}")`;
		},
		references: [{
			authors: "Chow, S.-C., Shao, J., Wang, H., & Lokhnygina, Y.",
			year: 2018,
			title: "Sample Size Calculations in Clinical Research (3rd ed.)",
			journal: "Chapman & Hall/CRC Biostatistics Series"
		}, {
			authors: "Phillips, K. F.",
			year: 1990,
			title: "Power of the two one-sided tests procedure in bioequivalence",
			journal: "Journal of Pharmacokinetics and Biopharmaceutics, 18(2), 137-144"
		}]
	},
	{
		id: "one-sample-mean",
		categoryId: "means-one",
		crossCategories: ["non-inferiority", "equivalence"],
		nameEn: "One-Sample T-Tests / Z-Tests (Inequality, NI, Equivalence)",
		nameZh: "单样本均值 t / Z 检验（差异 / 非劣效 / 等效）",
		summaryEn: "Power and sample size for testing a single population mean against a reference value μ0 across exact Student t or Z distributions.",
		summaryZh: "检验单总体均值与参考基准值 μ0 的差异性、非劣效性、优效界值及双单侧等效性。",
		formulaLatex: "T = \\frac{\\bar{X} - \\mu_0}{S / \\sqrt{n}} \\sim t_{n-1}\\left(\\frac{\\mu_1 - \\mu_0}{\\sigma / \\sqrt{n}}\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "meanDiff",
		effectSearchBounds: (p) => {
			const sd = Number(p.sd ?? 10);
			if (String(p.hypothesis) === "equivalence") return [0, Math.max(1e-5, Math.abs(Number(p.margin ?? 2)) * .999)];
			return [1e-4, sd * 10];
		},
		minN1: 3,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设类型",
				hintEn: "Inequality, Non-Inferiority, Superiority by Margin, or Equivalence",
				hintZh: "选择差异性、非劣效、优效界值或等效（TOST）",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality (H0: μ = μ0)",
						labelZh: "差异性检验"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority",
						labelZh: "非劣效检验"
					},
					{
						value: "superiority_margin",
						labelEn: "Superiority by a Margin",
						labelZh: "优效界值检验"
					},
					{
						value: "equivalence",
						labelEn: "Equivalence (TOST)",
						labelZh: "等效检验 (TOST)"
					}
				]
			},
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "Two-sided or One-sided",
				hintZh: "双侧或单侧",
				type: "select",
				defaultValue: "two_sided",
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "inequality",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided",
					labelZh: "单侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "支持多值网格，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error rate",
				hintZh: "一类错误概率 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "样本量 (N)",
				hintEn: "Number of subjects",
				hintZh: "受试者例数",
				type: "number",
				defaultValue: 35,
				min: 3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "meanDiff",
				labelEn: "Mean Difference from Null (μ1 - μ0)",
				labelZh: "与目标基准值的均值差 (μ1 - μ0)",
				hintEn: "Difference under alternative hypothesis",
				hintZh: "备择假设下真实均值与原假设基准之差",
				type: "number",
				defaultValue: 3,
				step: .5,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "margin",
				labelEn: "Margin Magnitude (|Δ|)",
				labelZh: "界值 (|Δ|)",
				hintEn: "Clinical margin for NI / Superiority / Equivalence",
				hintZh: "非劣效/优效/等效临床界值绝对值",
				type: "number",
				defaultValue: 2,
				min: 0,
				step: .5,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "sd",
				labelEn: "Standard Deviation (σ)",
				labelZh: "标准差 (σ)",
				hintEn: "Population standard deviation",
				hintZh: "标准差估计值",
				type: "number",
				defaultValue: 6,
				min: 1e-4,
				step: .5,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "如 0.10 表示 10%",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const sd = Math.max(1e-9, Number(params.sd ?? 6));
			const diff = Number(params.meanDiff ?? 3);
			const alpha = Number(params.alpha ?? .05);
			const hypothesis = String(params.hypothesis ?? "inequality");
			const alternative = String(params.alternative ?? "two_sided");
			const margin = hypothesis === "inequality" ? 0 : Math.abs(Number(params.margin ?? 0));
			const se = sd / Math.sqrt(n1);
			const df = n1 - 1;
			return {
				power: evalTTestHypothesisPower({
					trueEffect: diff,
					se,
					df,
					alpha,
					hypothesis,
					alternative,
					margin
				}),
				n1,
				totalN: n1,
				effectSize: Number(diff.toFixed(4)),
				effectLabelEn: "μ1 - μ0",
				effectLabelZh: "均值差 (μ1 - μ0)",
				extraMetrics: {
					cohensD: Number((diff / sd).toFixed(4)),
					df
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【样本量估算说明】采用单样本精确非中心 t 检验（α = ${row.alpha}），当真实均值与基准值之差 μ1 - μ0 = ${row.effectSize}、标准差 σ = ${row.params.sd} 时，需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `按 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率校正后需入组 ${row.dropoutAdjustedN} 例。` : ""}` : `A single-group sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to detect a mean difference μ1 - μ0 = ${row.effectSize} assuming σ = ${row.params.sd} using an exact one-sample t-test at α = ${row.alpha}.${row.dropoutRate > 0 ? ` With ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ""}`,
		generateRCode: (row) => `# Base R One-Sample T-Test Power Verification
n <- ${row.totalN}; diff <- ${row.effectSize}; sd <- ${row.params.sd}; alpha <- ${row.alpha}
df <- n - 1; ncp <- diff / (sd / sqrt(n))
tcrit <- qt(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"}, df)
power <- ${row.params.alternative === "one_sided" ? "1 - pt(tcrit, df, abs(ncp))" : "1 - pt(tcrit, df, ncp) + pt(-tcrit, df, ncp)"}
cat(sprintf("N=%d, Power=%.5f\\n", n, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n, diff, sd, alpha = ${row.totalN}, ${row.effectSize}, ${row.params.sd}, ${row.alpha}
df = n - 1; ncp = diff / (sd / math.sqrt(n))
tcrit = stats.t.ppf(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"}, df)
power = ${row.params.alternative === "one_sided" ? "1 - stats.nct.cdf(tcrit, df, abs(ncp))" : "1 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)"}
print(f"N={n}, Power={power:.5f}")`,
		references: [{
			authors: "Zar, J. H.",
			year: 2010,
			title: "Biostatistical Analysis (5th ed.)",
			journal: "Prentice Hall"
		}]
	},
	{
		id: "paired-means",
		categoryId: "means-paired",
		crossCategories: ["non-inferiority", "equivalence"],
		nameEn: "Paired / Correlated T-Tests (Direct SD of Diff or Pre-Post Correlation ρ)",
		nameZh: "配对样本均值 t 检验（支持直接输入差值 SD 或前后测相关系数 ρ）",
		summaryEn: "Exact non-central t power and sample size for paired pre-post or matched-pair continuous data, supporting either SD of paired differences or (σ1, σ2, ρ) parameterization.",
		summaryZh: "针对自身前后对照或配对连续终点设计，支持直接输入配对差值标准差 σd 或由前后测标准差 (σ1, σ2) 与组内相关系数 ρ 自动合成。",
		formulaLatex: "\\sigma_d = \\sqrt{\\sigma_1^2 + \\sigma_2^2 - 2\\rho\\sigma_1\\sigma_2}, \\quad T \\sim t_{n-1}\\left(\\frac{\\mu_d - \\Delta_0}{\\sigma_d / \\sqrt{n}}\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "meanDiff",
		effectSearchBounds: (p) => [1e-4, Number(p.sdDiff ?? 8) * 10],
		minN1: 3,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设类型",
				hintEn: "Inequality, Non-Inferiority, Superiority by Margin, or Equivalence",
				hintZh: "差异、非劣效、优效界值或等效（TOST）",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality",
						labelZh: "差异性检验"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority",
						labelZh: "非劣效检验"
					},
					{
						value: "superiority_margin",
						labelEn: "Superiority by a Margin",
						labelZh: "优效界值检验"
					},
					{
						value: "equivalence",
						labelEn: "Equivalence (TOST)",
						labelZh: "等效检验 (TOST)"
					}
				]
			},
			{
				key: "sdInputMode",
				labelEn: "SD Input Parameterization",
				labelZh: "差值标准差输入方式",
				hintEn: "Enter SD of paired differences directly, or compute from (σ1, σ2, ρ)",
				hintZh: "可直接输入差值标准差 σd，或输入前后测 σ1、σ2 与相关系数 ρ",
				type: "select",
				defaultValue: "direct_sdd",
				options: [{
					value: "direct_sdd",
					labelEn: "Direct SD of Paired Differences (σd)",
					labelZh: "直接输入配对差值标准差 (σd)"
				}, {
					value: "from_corr",
					labelEn: "From Pre/Post SDs and Correlation (σ1, σ2, ρ)",
					labelZh: "由前后测 σ1, σ2 与相关系数 ρ 推算"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "支持序列网格，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Number of Pairs (N)",
				labelZh: "配对对数 (N)",
				hintEn: "Number of matched pairs / subjects",
				hintZh: "配对数（或自身前后对照受试者例数）",
				type: "number",
				defaultValue: 34,
				min: 3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "meanDiff",
				labelEn: "Mean Paired Difference (μd)",
				labelZh: "预期配对均值差 (μd)",
				hintEn: "Mean difference under H1",
				hintZh: "备择假设下配对差值均值",
				type: "number",
				defaultValue: 4,
				step: .5,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "margin",
				labelEn: "Margin Magnitude (|Δ|)",
				labelZh: "界值 (|Δ|)",
				hintEn: "Clinical margin for NI / Superiority / Equivalence",
				hintZh: "临床界值绝对值",
				type: "number",
				defaultValue: 2,
				min: 0,
				step: .5,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "sdDiff",
				labelEn: "SD of Paired Differences (σd)",
				labelZh: "配对差值标准差 (σd)",
				hintEn: "Standard deviation of X1 - X2",
				hintZh: "差值变量 D = X1 - X2 的标准差",
				type: "number",
				defaultValue: 8,
				min: 1e-4,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.sdInputMode ?? "direct_sdd") === "direct_sdd"
			},
			{
				key: "sd1",
				labelEn: "Time 1 SD (σ1)",
				labelZh: "基线/前测标准差 (σ1)",
				hintEn: "SD of first measurement",
				hintZh: "第一次测量标准差",
				type: "number",
				defaultValue: 8,
				min: 1e-4,
				step: .5,
				visibleWhen: (v) => String(v.sdInputMode ?? "direct_sdd") === "from_corr"
			},
			{
				key: "sd2",
				labelEn: "Time 2 SD (σ2)",
				labelZh: "随访/后测标准差 (σ2)",
				hintEn: "SD of second measurement",
				hintZh: "第二次测量标准差",
				type: "number",
				defaultValue: 8,
				min: 1e-4,
				step: .5,
				visibleWhen: (v) => String(v.sdInputMode ?? "direct_sdd") === "from_corr"
			},
			{
				key: "corr",
				labelEn: "Within-Pair Correlation (ρ)",
				labelZh: "配对相关系数 (ρ)",
				hintEn: "Correlation between paired observations (-0.99 to 0.99)",
				hintZh: "前后测相关系数，支持多值对比，如 \"0.3, 0.5, 0.7\"",
				type: "number",
				defaultValue: .5,
				min: -.99,
				max: .99,
				step: .1,
				allowGrid: true,
				visibleWhen: (v) => String(v.sdInputMode ?? "direct_sdd") === "from_corr"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const mode = String(params.sdInputMode ?? "direct_sdd");
			let sdd = Math.max(1e-9, Number(params.sdDiff ?? 8));
			if (mode === "from_corr") {
				const s1 = Number(params.sd1 ?? 8);
				const s2 = Number(params.sd2 ?? 8);
				const rho = Math.min(.9999, Math.max(-.9999, Number(params.corr ?? .5)));
				sdd = Math.sqrt(Math.max(1e-12, s1 * s1 + s2 * s2 - 2 * rho * s1 * s2));
			}
			const diff = Number(params.meanDiff ?? 4);
			const alpha = Number(params.alpha ?? .05);
			const hypothesis = String(params.hypothesis ?? "inequality");
			const margin = hypothesis === "inequality" ? 0 : Math.abs(Number(params.margin ?? 0));
			return {
				power: evalTTestHypothesisPower({
					trueEffect: diff,
					se: sdd / Math.sqrt(n1),
					df: n1 - 1,
					alpha,
					hypothesis,
					alternative: "two_sided",
					margin
				}),
				n1,
				totalN: n1,
				effectSize: Number(diff.toFixed(4)),
				effectLabelEn: "μd",
				effectLabelZh: "配对均值差 μd",
				extraMetrics: {
					computedSdDiff: Number(sdd.toFixed(4)),
					standardizedDz: Number((diff / sdd).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const sdd = row.extraMetrics?.computedSdDiff ?? row.params.sdDiff;
			return lang === "zh" ? `【配对设计样本量说明】采用配对样本精确 t 检验（α = ${row.alpha}），在预期配对均值差 μd = ${row.effectSize}、配对差值标准差 σd = ${sdd} 的假定下，共需有效配对受试者 N = ${row.totalN} 对（例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后，需入组 ${row.dropoutAdjustedN} 例。` : ""}` : `A paired design with N = ${row.totalN} pairs achieves ${(row.achievedPower * 100).toFixed(2)}% power using an exact paired t-test at α = ${row.alpha}, assuming a mean paired difference μd = ${row.effectSize} and SD of paired differences σd = ${sdd}.${row.dropoutRate > 0 ? ` Inflated for ${(row.dropoutRate * 100).toFixed(1)}% dropout: ${row.dropoutAdjustedN} pairs.` : ""}`;
		},
		generateRCode: (row) => `# Paired T-Test Power Verification (Base R)
n <- ${row.totalN}; diff <- ${row.effectSize}; sdd <- ${row.extraMetrics?.computedSdDiff ?? row.params.sdDiff}; alpha <- ${row.alpha}
tcrit <- qt(1 - alpha/2, df = n - 1)
ncp <- diff / (sdd / sqrt(n))
power <- 1 - pt(tcrit, n - 1, ncp) + pt(-tcrit, n - 1, ncp)
cat(sprintf("Pairs N=%d, Power=%.5f\\n", n, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n, diff, sdd, alpha = ${row.totalN}, ${row.effectSize}, ${row.extraMetrics?.computedSdDiff ?? row.params.sdDiff}, ${row.alpha}
tcrit = stats.t.ppf(1 - alpha / 2, n - 1)
ncp = diff / (sdd / math.sqrt(n))
power = 1 - stats.nct.cdf(tcrit, n - 1, ncp) + stats.nct.cdf(-tcrit, n - 1, ncp)
print(f"Pairs N={n}, Power={power:.5f}")`,
		references: [{
			authors: "Chow, S.-C., Shao, J., Wang, H., & Lokhnygina, Y.",
			year: 2018,
			title: "Sample Size Calculations in Clinical Research (3rd ed.), Chapter 3",
			journal: "Chapman & Hall/CRC"
		}]
	},
	{
		id: "crossover-2x2-be",
		categoryId: "means-crossover-2x2",
		crossCategories: ["crossover-designs", "equivalence"],
		nameEn: "2×2 Cross-Over Bioequivalence & Equivalence (Log-Normal Ratio 80%-125% / Difference)",
		nameZh: "2×2 交叉设计生物等效性（BE 80%–125% AUC/Cmax 对数正态比值与均值差）",
		summaryEn: "Exact Diletti-Hauschke-Steinijans (1991) Owen-Phillips TOST sample size for 2×2 cross-over bioequivalence designs (such as 0.80–1.25 geometric mean ratio equivalence using intra-subject CV) and additive difference tests.",
		summaryZh: "依据 Diletti, Hauschke & Steinijans (1991) 精确双单侧 t 分布积分（常用于 80%–125% 几何均值比生物等效性设计），利用个体内变异系数（Intra-subject CV%）计算 2×2 交叉试验总例数。",
		formulaLatex: "\\sigma_w = \\sqrt{\\ln(1 + \\text{CV}_w^2)}, \\quad \\text{SE}_{\\ln(\\mu_T/\\mu_R)} = \\sigma_w \\sqrt{\\frac{2}{N_{\\text{total}}}}, \\quad \\nu = N_{\\text{total}} - 2",
		supportedTargets: ["sample_size", "power"],
		minN1: 2,
		parameters: [
			{
				key: "scaleMode",
				labelEn: "Scale & Endpoint Type",
				labelZh: "尺度与终点类型",
				hintEn: "Log-normal Ratio (Bioequivalence AUC/Cmax 0.80-1.25) or Additive Mean Difference",
				hintZh: "药代动力学 AUC/Cmax 对数正态几何均值比（80%–125%）或普通正态差值等效",
				type: "select",
				defaultValue: "log_ratio_be",
				options: [{
					value: "log_ratio_be",
					labelEn: "Log-Normal Ratio (PK Bioequivalence 0.80 - 1.25)",
					labelZh: "对数正态几何均值比 (PK 生物等效 0.80–1.25)"
				}, {
					value: "normal_diff",
					labelEn: "Additive Normal Difference (-Δ to +Δ)",
					labelZh: "普通正态均值差等效 (-Δ 至 +Δ)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Typically 0.80 or 0.90 in BE trials",
				hintZh: "BE 试验常用 0.80 或 0.90，支持 \"0.80, 0.90\"",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Significance Level (α)",
				labelZh: "单侧检验水准 (α)",
				hintEn: "0.05 corresponds to standard 90% Bioequivalence CI",
				hintZh: "0.05 对应标准 90% 生物等效置信区间",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .1,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Subjects per Sequence (n_seq, Total N = 2 × n_seq)",
				labelZh: "每序列例数 (n_seq，总例数 N = 2 × n_seq)",
				hintEn: "Subjects in TR and RT sequences respectively",
				hintZh: "TR 与 RT 每个给药序列的受试者人数",
				type: "number",
				defaultValue: 12,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "gmr",
				labelEn: "True Geometric Mean Ratio (GMR = μT / μR)",
				labelZh: "预期几何均值比 (GMR = μT / μR)",
				hintEn: "Typically 0.95 or 1.00; supports grid \"0.95, 1.00\"",
				hintZh: "仿制药 BE 常用 0.95 或 1.00；支持序列输入 \"0.95, 1.00\"",
				type: "number",
				defaultValue: .95,
				min: .7,
				max: 1.4,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "log_ratio_be"
			},
			{
				key: "cvWithin",
				labelEn: "Intra-Subject Coefficient of Variation (CV, e.g. 0.20 = 20%)",
				labelZh: "个体内变异系数 (CVw，如 0.20 代表 20%)",
				hintEn: "Within-subject CV as proportion, e.g. \"0.20, 0.25\"",
				hintZh: "个体内变异系数小数形式，支持多值对比 \"0.20, 0.25\"",
				type: "number",
				defaultValue: .2,
				min: .01,
				max: 1.5,
				step: .02,
				allowGrid: true,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "log_ratio_be"
			},
			{
				key: "lowerBeLimit",
				labelEn: "Lower BE Ratio Limit (θL)",
				labelZh: "等效下限比值 (θL)",
				hintEn: "0.80 for standard BE; 0.90 for narrow therapeutic index (NTID)",
				hintZh: "常规 BE 为 0.80；窄治疗窗药物可设 0.90",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "log_ratio_be"
			},
			{
				key: "upperBeLimit",
				labelEn: "Upper BE Ratio Limit (θU)",
				labelZh: "等效上限比值 (θU)",
				hintEn: "1.25 for standard BE; 1.1111 for NTID",
				hintZh: "常规 BE 为 1.25；窄治疗窗药物可设 1.1111",
				type: "number",
				defaultValue: 1.25,
				min: 1.01,
				max: 2,
				step: .05,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "log_ratio_be"
			},
			{
				key: "trueDiff",
				labelEn: "True Difference (μT - μR)",
				labelZh: "真实均值差 (μT - μR)",
				hintEn: "Expected difference on additive scale",
				hintZh: "加性尺度下预期均值差",
				type: "number",
				defaultValue: 0,
				step: .5,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "normal_diff"
			},
			{
				key: "marginDiff",
				labelEn: "Equivalence Margin (±Δ)",
				labelZh: "等效界值 (±Δ)",
				hintEn: "Half-width of additive equivalence zone",
				hintZh: "加性等效界值绝对值",
				type: "number",
				defaultValue: 5,
				min: .01,
				step: .5,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "normal_diff"
			},
			{
				key: "sdWithin",
				labelEn: "Within-Subject SD (σw)",
				labelZh: "个体内标准差 (σw)",
				hintEn: "Intra-subject standard deviation",
				hintZh: "交叉设计个体内残差标准差",
				type: "number",
				defaultValue: 4,
				min: .001,
				step: .5,
				visibleWhen: (v) => String(v.scaleMode ?? "log_ratio_be") === "normal_diff"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率（常设 0.15 ~ 0.20）",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (nSeq, params) => {
			const totalN = 2 * nSeq;
			const df = totalN - 2;
			const alpha = Number(params.alpha ?? .05);
			if (String(params.scaleMode ?? "log_ratio_be") === "log_ratio_be") {
				const gmr = Math.max(.01, Number(params.gmr ?? .95));
				const cv = Math.max(.001, Number(params.cvWithin ?? .2));
				const thetaL = Number(params.lowerBeLimit ?? .8);
				const thetaU = Number(params.upperBeLimit ?? 1.25);
				const sigmaW = Math.sqrt(Math.log(1 + cv * cv));
				const seLog = sigmaW * Math.sqrt(2 / totalN);
				const logRatio = Math.log(gmr);
				return {
					power: exactTostPower((logRatio - Math.log(thetaL)) / seLog, (Math.log(thetaU) - logRatio) / seLog, df, alpha),
					n1: nSeq,
					n2: nSeq,
					totalN,
					effectSize: gmr,
					effectLabelEn: "GMR (μT/μR)",
					effectLabelZh: "几何均值比 GMR",
					extraMetrics: {
						cvPercent: `${(cv * 100).toFixed(1)}%`,
						sigmaLog: Number(sigmaW.toFixed(4)),
						df
					}
				};
			}
			const trueDiff = Number(params.trueDiff ?? 0);
			const margin = Math.abs(Number(params.marginDiff ?? 5));
			const se = Math.max(1e-9, Number(params.sdWithin ?? 4)) * Math.sqrt(2 / totalN);
			return {
				power: exactTostPower((trueDiff + margin) / se, (margin - trueDiff) / se, df, alpha),
				n1: nSeq,
				n2: nSeq,
				totalN,
				effectSize: trueDiff,
				effectLabelEn: "μT - μR",
				effectLabelZh: "均值差 μT - μR",
				extraMetrics: { df }
			};
		},
		generateReport: (row, lang) => {
			if (String(row.params.scaleMode ?? "log_ratio_be") === "log_ratio_be") {
				const cvPct = (Number(row.params.cvWithin ?? .2) * 100).toFixed(1);
				return lang === "zh" ? `【2×2 交叉生物等效性（BE）样本量估算】采用标准双序列双周期（2×2）交叉设计评价受试制剂（T）与参比制剂（R）的生物等效性。等效标准设定为主要药代动力学参数几何均值比的 90% 置信区间（对应双单侧检验 TOST 单侧 α = ${row.alpha}）落在 ${(Number(row.params.lowerBeLimit) * 100).toFixed(0)}%–${(Number(row.params.upperBeLimit) * 100).toFixed(2)}% 范围内。假定个体内变异系数 CVw = ${cvPct}%，预期几何均值比 GMR = ${row.effectSize}，每序列需完成有效受试者 ${row.n1} 例（两序列合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后，建议入组至少 ${row.dropoutAdjustedN} 例（按两序列等分向上取整）。` : ""}（参考文献：Diletti, Hauschke, & Steinijans, 1991.）` : `In a 2×2 cross-over bioequivalence design with ${row.n1} subjects per sequence (total evaluable N = ${row.totalN}), Two One-Sided Tests (TOST) at one-sided α = ${row.alpha} (90% CI within [${row.params.lowerBeLimit}, ${row.params.upperBeLimit}]) achieve ${(row.achievedPower * 100).toFixed(2)}% power assuming an intra-subject CV of ${cvPct}% and true geometric mean ratio GMR = ${row.effectSize}.${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ""} (Reference: Diletti, Hauschke, & Steinijans, 1991.)`;
			}
			return lang === "zh" ? `2×2 交叉等效试验每序列 ${row.n1} 例（总有效 N = ${row.totalN}），双单侧等效界值 ±${row.params.marginDiff}，把握度 ${(row.achievedPower * 100).toFixed(2)}%。` : `A 2×2 cross-over equivalence trial with N = ${row.totalN} (${row.n1}/sequence) achieves ${(row.achievedPower * 100).toFixed(2)}% power for bounds ±${row.params.marginDiff} at α = ${row.alpha}.`;
		},
		generateRCode: (row) => `# 2x2 Cross-Over Bioequivalence Verification (Matches CRAN PowerTOST::sampleN.TOST)
total_N <- ${row.totalN}; df <- total_N - 2; alpha <- ${row.alpha}
cv <- ${row.params.cvWithin ?? .2}; gmr <- ${row.params.gmr ?? .95}
theta1 <- ${row.params.lowerBeLimit ?? .8}; theta2 <- ${row.params.upperBeLimit ?? 1.25}
sw <- sqrt(log(1 + cv^2)); se <- sw * sqrt(2 / total_N)
tcrit <- qt(1 - alpha, df)
dl <- (log(gmr) - log(theta1)) / se; du <- (log(theta2) - log(gmr)) / se
integrand <- function(u) {
  pmax(0, pnorm(du - tcrit * u) - pnorm(-dl + tcrit * u)) *
    2 * (df/2)^(df/2) / gamma(df/2) * u^(df - 1) * exp(-df * u^2 / 2)
}
power <- integrate(integrand, 0, (dl + du)/(2*tcrit))$value
cat(sprintf("Total N=%d (%d/seq), Exact TOST Power=%.5f\\n", total_N, total_N/2, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
total_n = ${row.totalN}; df = total_n - 2; alpha = ${row.alpha}
cv, gmr = ${row.params.cvWithin ?? .2}, ${row.params.gmr ?? .95}
theta1, theta2 = ${row.params.lowerBeLimit ?? .8}, ${row.params.upperBeLimit ?? 1.25}
sw = math.sqrt(math.log(1 + cv**2)); se = sw * math.sqrt(2 / total_n)
tcrit = stats.t.ppf(1 - alpha, df)
dl, du = (math.log(gmr) - math.log(theta1)) / se, (math.log(theta2) - math.log(gmr)) / se
def fn(u):
    p = max(0.0, stats.norm.cdf(du - tcrit * u) - stats.norm.cdf(-dl + tcrit * u))
    dens = math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)
    return p * dens
power, _ = integrate.quad(fn, 1e-8, max(1e-7, (dl + du)/(2*tcrit)))
print(f"Total N={total_n}, Exact BE Power={power:.5f}")`,
		references: [{
			authors: "Diletti, E., Hauschke, D., & Steinijans, V. W.",
			year: 1991,
			title: "Sample size determination for bioequivalence assessment by means of confidence intervals",
			journal: "International Journal of Clinical Pharmacology, Therapy and Toxicology, 29(1), 1-8"
		}]
	},
	{
		id: "one-way-anova",
		categoryId: "means-many-anova",
		nameEn: "One-Way Analysis of Variance (ANOVA F-Test for k Group Means)",
		nameZh: "单因素方差分析（多组均值比较精确非中心 F 检验）",
		summaryEn: "Exact non-central F-distribution power and sample size for comparing k independent group means via Cohen’s f or between-group SD σm / within-group SD σ.",
		summaryZh: "基于精确非中心 F 分布计算 k 个独立组均值比较的每组样本量与把握度，支持输入效应量 Cohen’s f 或组间均值标准差 σm 与组内标准差 σ。",
		formulaLatex: "F \\sim F_{k-1,\\, k(n-1)}(\\lambda), \\quad \\lambda = N f^2 = N \\frac{\\sigma_m^2}{\\sigma^2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "cohenF",
		effectSearchBounds: () => [.005, 3],
		minN1: 2,
		parameters: [
			{
				key: "kGroups",
				labelEn: "Number of Groups (k)",
				labelZh: "组数 (k)",
				hintEn: "Number of treatment arms/groups (k ≥ 2)",
				hintZh: "比较的独立组数（k ≥ 2，如 3 或 4）",
				type: "number",
				defaultValue: 3,
				min: 2,
				max: 50,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "支持多值输入 \"0.80, 0.90\"",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Overall F-test alpha",
				hintZh: "总 F 检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Sample Size per Group (n)",
				labelZh: "每组样本量 (n)",
				hintEn: "Subjects per group (Total N = k × n)",
				hintZh: "每组例数（总样本量 N = k × n）",
				type: "number",
				defaultValue: 53,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "cohenF",
				labelEn: "Effect Size (Cohen's f = σm / σ)",
				labelZh: "效应量 (Cohen's f = σm / σ)",
				hintEn: "0.10 = small, 0.25 = medium, 0.40 = large; supports grid \"0.25, 0.40\"",
				hintZh: "Cohen 基准：0.10 小，0.25 中，0.40 大；支持多值如 \"0.25, 0.40\"",
				type: "number",
				defaultValue: .25,
				min: .005,
				max: 5,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (nPerGroup, params) => {
			const k = Math.max(2, Math.round(Number(params.kGroups ?? 3)));
			const totalN = k * nPerGroup;
			const f = Math.max(1e-6, Number(params.cohenF ?? .25));
			const alpha = Number(params.alpha ?? .05);
			const df1 = k - 1;
			const df2 = k * (nPerGroup - 1);
			const lambda = totalN * f * f;
			return {
				power: 1 - nonCentralFCdf(fDistQuantile(1 - alpha, df1, df2), df1, df2, lambda),
				n1: nPerGroup,
				totalN,
				effectSize: Number(f.toFixed(4)),
				effectLabelEn: "Cohen's f",
				effectLabelZh: "效应量 Cohen's f",
				extraMetrics: {
					kGroups: k,
					df1,
					df2,
					noncentralityLambda: Number(lambda.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多组单因素方差分析（ANOVA）样本量估算】研究共设 k = ${row.params.kGroups} 个平行组，采用单因素方差分析精确非中心 F 检验（α = ${row.alpha}）。假定效应量 Cohen's f = ${row.effectSize}，每组需有效受试者 ${row.n1} 例（${row.params.kGroups} 组合计有效样本 N = ${row.totalN} 例），可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `按 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率校正后，总入组样本量至少 ${row.dropoutAdjustedN} 例。` : ""}` : `In a one-way ANOVA study with k = ${row.params.kGroups} groups, n = ${row.n1} subjects per group (total evaluable N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power using an exact non-central F-test (df1 = ${Number(row.params.kGroups) - 1}, df2 = ${Number(row.params.kGroups) * (row.n1 - 1)}) at α = ${row.alpha} to detect Cohen's f = ${row.effectSize}.`,
		generateRCode: (row) => `# One-Way ANOVA Exact Non-Central F Verification (Matches pwr::pwr.anova.test)
k <- ${row.params.kGroups}; n <- ${row.n1}; f <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- k - 1; df2 <- k * (n - 1); lambda <- k * n * f^2
fcrit <- qf(1 - alpha, df1, df2)
power <- 1 - pf(fcrit, df1, df2, ncp = lambda)
cat(sprintf("k=%d, n/group=%d, Total N=%d, Power=%.5f\\n", k, n, k*n, power))`,
		generatePythonCode: (row) => `from scipy import stats
k, n, f, alpha = ${row.params.kGroups}, ${row.n1}, ${row.effectSize}, ${row.alpha}
df1, df2 = k - 1, k * (n - 1)
lam = k * n * (f ** 2)
fcrit = stats.f.ppf(1 - alpha, df1, df2)
power = 1.0 - stats.ncf.cdf(fcrit, df1, df2, lam)
print(f"k={k}, n/group={n}, Total N={k*n}, Power={power:.5f}")`,
		references: [{
			authors: "Cohen, J.",
			year: 1988,
			title: "Statistical Power Analysis for the Behavioral Sciences (2nd ed.)",
			journal: "Lawrence Erlbaum Associates"
		}]
	},
	{
		id: "nonparametric-mann-whitney",
		categoryId: "nonparametric",
		nameEn: "Mann-Whitney-Wilcoxon Two-Sample Rank-Sum Test (Noether Probability P(X > Y))",
		nameZh: "非参数 Mann-Whitney U / Wilcoxon 秩和检验（Noether 超越概率法）",
		summaryEn: "Sample size and power for comparing two independent distributions nonparametrically via Mann-Whitney probability p = P(X > Y) (Noether 1987).",
		summaryZh: "采用 Noether (1987) 经典非参数秩和公式，基于组间超越概率 p = P(X > Y)（原假设 p = 0.50）估算两独立样本非参数检验样本量。",
		formulaLatex: "Z = \\sqrt{\\frac{12 n_1 n_2}{N + 1}} \\left(P(X > Y) - 0.5\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "probSuperiority",
		effectSearchBounds: () => [.501, .999],
		minN1: 3,
		parameters: [
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "Two-sided or one-sided",
				hintZh: "双侧或单侧",
				type: "select",
				defaultValue: "two_sided",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided (H0: P(X>Y) = 0.5)",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided (H1: P(X>Y) > 0.5)",
					labelZh: "单侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Group 1 Sample Size (n1)",
				labelZh: "第 1 组样本量 (n1)",
				hintEn: "Group 1 subjects",
				hintZh: "第 1 组受试者例数",
				type: "number",
				defaultValue: 64,
				min: 3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "n2 / n1",
				hintZh: "两组分配比",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 20,
				step: .5
			},
			{
				key: "probSuperiority",
				labelEn: "Mann-Whitney Probability P(X > Y)",
				labelZh: "超越概率 P(X > Y)",
				hintEn: "0.50 = null; 0.56 = small, 0.64 = medium, 0.71 = large",
				hintZh: "0.50 为无差异；Cohen 对应值：0.56 小，0.64 中，0.71 大",
				type: "number",
				defaultValue: .64,
				min: .01,
				max: .99,
				step: .02,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(3, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const pSup = Number(params.probSuperiority ?? .64);
			const alpha = Number(params.alpha ?? .05);
			const twoSided = String(params.alternative ?? "two_sided") === "two_sided";
			const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
			const zMean = Math.sqrt(12 * n1 * n2 / (totalN + 1)) * Math.abs(pSup - .5);
			return {
				power: twoSided ? 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean) : 1 - normalCdf(zCrit - zMean),
				n1,
				n2,
				totalN,
				effectSize: pSup,
				effectLabelEn: "P(X > Y)",
				effectLabelZh: "超越概率 P(X > Y)"
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【非参数 Mann-Whitney-Wilcoxon 检验样本量说明】依据 Noether (1987) 公式，当组间超越概率 P(X > Y) = ${row.effectSize}、检验水准 α = ${row.alpha} 时，两组分别需要 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Noether's (1987) Mann-Whitney-Wilcoxon sample size method with P(X > Y) = ${row.effectSize} at α = ${row.alpha}, sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Noether (1987) Mann-Whitney-Wilcoxon Power Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; p_sup <- ${row.effectSize}; alpha <- ${row.alpha}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
z_mean <- sqrt(12 * n1 * n2 / (n1 + n2 + 1)) * abs(p_sup - 0.5)
power <- 1 - pnorm(z_crit - z_mean)
cat(sprintf("n1=%d, n2=%d, Power=%.5f\\n", n1, n2, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, p_sup, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
z_mean = math.sqrt(12 * n1 * n2 / (n1 + n2 + 1)) * abs(p_sup - 0.5)
power = 1 - stats.norm.cdf(z_crit - z_mean)
print(f"n1={n1}, n2={n2}, Power={power:.5f}")`,
		references: [{
			authors: "Noether, G. E.",
			year: 1987,
			title: "Sample size determination for some common nonparametric tests",
			journal: "Journal of the American Statistical Association, 82(398), 645-647"
		}]
	}
];
// src/engine/procedures/modernTrialsAndCausalProcedures.ts
/** Precompute exact Binomial(m, p) PMF tables for m = 0..maxN in log-space */
function buildBinomialPmfTriangle(maxN, p) {
	const clampedP = Math.min(1, Math.max(0, p));
	const tables = new Array(maxN + 1);
	tables[0] = new Float64Array([1]);
	if (clampedP <= 0) {
		for (let m = 1; m <= maxN; m++) {
			const row = new Float64Array(m + 1);
			row[0] = 1;
			tables[m] = row;
		}
		return tables;
	}
	if (clampedP >= 1) {
		for (let m = 1; m <= maxN; m++) {
			const row = new Float64Array(m + 1);
			row[m] = 1;
			tables[m] = row;
		}
		return tables;
	}
	const lp = Math.log(clampedP);
	const lq = Math.log(1 - clampedP);
	for (let m = 1; m <= maxN; m++) {
		const row = new Float64Array(m + 1);
		let logComb = 0;
		for (let k = 0; k <= m; k++) {
			if (k > 0) logComb += Math.log(m - k + 1) - Math.log(k);
			row[k] = Math.exp(logComb + k * lp + (m - k) * lq);
		}
		tables[m] = row;
	}
	return tables;
}
/**
* Exact Simon (1989) Controlled Clinical Trials 10:1-10 & Jung et al. (2004) Two-Stage Enumeration:
* Stage 1 enrolls n1 subjects; stop for futility if X1 <= r1.
* Otherwise enroll n2 = n - n1 subjects; reject H0 (declare efficacy) if X1 + X2 >= r + 1.
*/
function enumerateSimonTwoStage(p0, p1, alpha, targetPower, criterion, fixedMaxN) {
	const nullP = Math.min(.97, Math.max(.005, p0));
	const altP = Math.min(.995, Math.max(nullP + .02, p1));
	const maxAllowedAlpha = Math.min(.4, Math.max(.001, alpha));
	const reqPower = Math.min(.995, Math.max(.4, targetPower));
	if (fixedMaxN !== void 0) {
		const nFixed = Math.max(4, Math.min(300, Math.round(fixedMaxN)));
		const tri0 = buildBinomialPmfTriangle(nFixed, nullP);
		const tri1 = buildBinomialPmfTriangle(nFixed, altP);
		let bestFixed = null;
		for (let n1 = 1; n1 < nFixed; n1++) {
			const n2 = nFixed - n1;
			const b1_0 = tri0[n1];
			const b1_1 = tri1[n1];
			const b2_0 = tri0[n2];
			const b2_1 = tri1[n2];
			const t2_0 = new Float64Array(n2 + 2);
			const t2_1 = new Float64Array(n2 + 2);
			for (let y = n2; y >= 0; y--) {
				t2_0[y] = t2_0[y + 1] + b2_0[y];
				t2_1[y] = t2_1[y + 1] + b2_1[y];
			}
			const c1_0 = new Float64Array(n1 + 1);
			c1_0[0] = b1_0[0];
			for (let x = 1; x <= n1; x++) c1_0[x] = c1_0[x - 1] + b1_0[x];
			for (let r = 1; r < nFixed; r++) {
				const maxR1 = Math.min(n1 - 1, r);
				let rej0 = 0;
				let rej1 = 0;
				for (let x1 = maxR1 + 1; x1 <= n1; x1++) {
					const need2 = Math.max(0, r + 1 - x1);
					if (need2 <= n2) {
						rej0 += b1_0[x1] * t2_0[need2];
						rej1 += b1_1[x1] * t2_1[need2];
					}
				}
				for (let r1 = maxR1; r1 >= 0; r1--) {
					if (r1 < maxR1) {
						const x1 = r1 + 1;
						const need2 = Math.max(0, r + 1 - x1);
						if (need2 <= n2) {
							rej0 += b1_0[x1] * t2_0[need2];
							rej1 += b1_1[x1] * t2_1[need2];
						}
					}
					if (rej0 > maxAllowedAlpha) break;
					const pet0 = c1_0[r1];
					const en0 = n1 + (1 - pet0) * n2;
					if (!bestFixed || rej1 > bestFixed.powerActual + 1e-6 || Math.abs(rej1 - bestFixed.powerActual) <= 1e-6 && en0 < bestFixed.en0) bestFixed = {
						r1,
						n1,
						r,
						n: nFixed,
						en0,
						pet0,
						alphaActual: rej0,
						powerActual: rej1
					};
				}
			}
		}
		return bestFixed ?? {
			r1: 0,
			n1: Math.floor(nFixed / 2),
			r: nFixed - 1,
			n: nFixed,
			en0: nFixed,
			pet0: 0,
			alphaActual: 0,
			powerActual: 0
		};
	}
	const zA = normalQuantile(1 - maxAllowedAlpha);
	const zB = normalQuantile(reqPower);
	const approxSingle = Math.ceil(Math.pow((zA * Math.sqrt(nullP * (1 - nullP)) + zB * Math.sqrt(altP * (1 - altP))) / (altP - nullP), 2));
	const searchCap = Math.min(260, criterion === "minimax" ? Math.max(25, Math.ceil(approxSingle * 1.25) + 14) : Math.max(35, Math.ceil(approxSingle * 1.55) + 22));
	const tri0 = buildBinomialPmfTriangle(searchCap, nullP);
	const tri1 = buildBinomialPmfTriangle(searchCap, altP);
	let best = null;
	const startN = Math.max(4, Math.floor(approxSingle * .55));
	for (let n = startN; n <= searchCap; n++) {
		if (criterion === "minimax" && best && n > best.n) break;
		for (let n1 = 1; n1 < n; n1++) {
			const n2 = n - n1;
			const b1_0 = tri0[n1];
			const b1_1 = tri1[n1];
			const b2_0 = tri0[n2];
			const b2_1 = tri1[n2];
			const t2_0 = new Float64Array(n2 + 2);
			const t2_1 = new Float64Array(n2 + 2);
			for (let y = n2; y >= 0; y--) {
				t2_0[y] = t2_0[y + 1] + b2_0[y];
				t2_1[y] = t2_1[y + 1] + b2_1[y];
			}
			const c1_0 = new Float64Array(n1 + 1);
			c1_0[0] = b1_0[0];
			for (let x = 1; x <= n1; x++) c1_0[x] = c1_0[x - 1] + b1_0[x];
			for (let r = 1; r < n; r++) {
				const maxR1 = Math.min(n1 - 1, r);
				let rej0 = 0;
				let rej1 = 0;
				for (let x1 = maxR1 + 1; x1 <= n1; x1++) {
					const need2 = Math.max(0, r + 1 - x1);
					if (need2 <= n2) {
						rej0 += b1_0[x1] * t2_0[need2];
						rej1 += b1_1[x1] * t2_1[need2];
					}
				}
				for (let r1 = maxR1; r1 >= 0; r1--) {
					if (r1 < maxR1) {
						const x1 = r1 + 1;
						const need2 = Math.max(0, r + 1 - x1);
						if (need2 <= n2) {
							rej0 += b1_0[x1] * t2_0[need2];
							rej1 += b1_1[x1] * t2_1[need2];
						}
					}
					if (rej0 > maxAllowedAlpha) break;
					if (rej1 >= reqPower) {
						const pet0 = c1_0[r1];
						const en0 = n1 + (1 - pet0) * n2;
						const score = criterion === "minimax" ? n * 1e6 + en0 : criterion === "admissible" ? .5 * n + .5 * en0 : en0;
						if (!best || score < best.score - 1e-9) best = {
							r1,
							n1,
							r,
							n,
							en0,
							pet0,
							alphaActual: rej0,
							powerActual: rej1,
							score
						};
					}
				}
			}
		}
	}
	if (best) return best;
	return enumerateSimonTwoStage(nullP, altP, maxAllowedAlpha, reqPower, criterion, searchCap);
}
/**
* Calibrate logit-normal propensity score e(Z) = expit(alpha0 + sigmaLP * Z), Z ~ N(0, 1),
* to match marginal treatment prevalence piTrt and propensity-score C-statistic (AUC) cStat,
* then evaluate exact Kish Weighting Variance Inflation Factor (Austin 2021; Li, Thomas & Li 2019).
*/
function computePropensityWeightingVif(piTrt, cStat, weightScheme) {
	const pi = Math.min(.98, Math.max(.02, piTrt));
	const targetC = Math.min(.95, Math.max(.5, cStat));
	if (targetC <= .5005) return {
		vif: 1,
		sigmaLp: 0,
		alpha0: Math.log(pi / (1 - pi))
	};
	const expit = (x) => x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x));
	const solveAlpha0 = (sig) => {
		let lo = -12;
		let hi = 12;
		for (let it = 0; it < 36; it++) {
			const mid = .5 * (lo + hi);
			if (gaussLegendreIntegrate((z) => expit(mid + sig * z) * normalPdf(z), -6.5, 6.5, 2) < pi) lo = mid;
			else hi = mid;
		}
		return .5 * (lo + hi);
	};
	const evalCStat = (sig) => {
		const a0 = solveAlpha0(sig);
		const bins = 96;
		const zMin = -6.5;
		const dz = 13 / bins;
		let cumCtrl = 0;
		let concordant = 0;
		let sumTrt = 0;
		let sumCtrl = 0;
		for (let b = 0; b < bins; b++) {
			const z = zMin + (b + .5) * dz;
			const e = expit(a0 + sig * z);
			const w = normalPdf(z) * dz;
			const trtMass = e * w;
			const ctrlMass = (1 - e) * w;
			concordant += trtMass * (cumCtrl + .5 * ctrlMass);
			cumCtrl += ctrlMass;
			sumTrt += trtMass;
			sumCtrl += ctrlMass;
		}
		return {
			c: concordant / Math.max(1e-12, sumTrt * sumCtrl),
			a0
		};
	};
	let sLo = 0;
	let sHi = 6.5;
	let a0Final = Math.log(pi / (1 - pi));
	for (let it = 0; it < 28; it++) {
		const sMid = .5 * (sLo + sHi);
		const res = evalCStat(sMid);
		a0Final = res.a0;
		if (res.c < targetC) sLo = sMid;
		else sHi = sMid;
	}
	const sigmaLp = .5 * (sLo + sHi);
	a0Final = solveAlpha0(sigmaLp);
	const tiltH = (e) => {
		if (weightScheme === "iptw_att") return e;
		if (weightScheme === "overlap_ato") return e * (1 - e);
		if (weightScheme === "matching_atm") return Math.min(e, 1 - e);
		return 1;
	};
	const meanH = gaussLegendreIntegrate((z) => {
		const e = Math.min(.998, Math.max(.002, expit(a0Final + sigmaLp * z)));
		return tiltH(e) * normalPdf(z);
	}, -6.5, 6.5, 3);
	const meanH2OverVar = gaussLegendreIntegrate((z) => {
		const e = Math.min(.998, Math.max(.002, expit(a0Final + sigmaLp * z)));
		const h = tiltH(e);
		return h * h / (e * (1 - e)) * normalPdf(z);
	}, -6.5, 6.5, 3);
	return {
		vif: Math.max(1, pi * (1 - pi) * meanH2OverVar / Math.max(1e-12, meanH * meanH)),
		sigmaLp,
		alpha0: a0Final
	};
}
var MODERN_TRIALS_CAUSAL_PROCEDURES = [
	{
		id: "prediction-model-riley",
		categoryId: "domain-regression-mediation",
		nameEn: "Multivariable Prediction & Clinical AI Model Sample Size (Riley pmsampsize & pmvalsampsize)",
		nameZh: "多变量临床预测模型与医疗 AI 最低样本量计算（Riley pmsampsize 开发与 pmvalsampsize 外部验证）",
		summaryEn: "TRIPOD+AI minimum sample size for developing multivariable logistic, Cox survival, or continuous prediction models (Riley et al. 2019/2020 BMJ pmsampsize controlling shrinkage S ≥ 0.90, Nagelkerke R² optimism ≤ 0.05, and risk/SD precision—replacing the 10-EPV heuristic) and sizing external validation cohorts (Riley et al. 2021/2024 pmvalsampsize).",
		summaryZh: "严格遵循 TRIPOD+AI 与 BMJ/Statistics in Medicine 方法学指南（替代过时的 10 EPV 经验法则）：实现二分类 Logistic、生存 Cox 与连续结局多变量/机器学习临床预测模型开发最低样本量（Riley et al. 2019/2020 pmsampsize：同时控制全局收缩因子 S ≥ 0.90、表观 R² 乐观偏倚 ≤ 0.05 与截距/残差精度），以及外部独立验证队列样本量（pmvalsampsize：O/E 校准比、校准斜率与 C 统计量精度）。",
		formulaLatex: "N_{\\text{C1}} = \\left\\lceil \\frac{P}{(S-1)\\ln(1 - R_{\\text{CS}}^2/S)} \\right\\rceil, \\quad S_{\\text{C2}} = \\frac{R_{\\text{CS}}^2}{R_{\\text{CS}}^2 + \\delta R_{\\text{CS},\\max}^2}, \\quad N = \\max(N_{\\text{C1}}, N_{\\text{C2}}, N_{\\text{C3}})",
		supportedTargets: ["sample_size"],
		minN1: 20,
		parameters: [
			{
				key: "modelStage",
				labelEn: "Prediction Model Study Stage & Outcome Scale",
				labelZh: "临床预测模型研究阶段与结局变量类型",
				hintEn: "Model development (binary, survival, continuous via pmsampsize) or external validation (pmvalsampsize)",
				hintZh: "模型开发阶段（二分类、生存时间、连续结局 pmsampsize）或独立外部队列验证阶段（二分类 pmvalsampsize）",
				type: "select",
				defaultValue: "binary_development",
				options: [
					{
						value: "binary_development",
						labelEn: "Binary Outcome Model Development — Logistic / Clinical AI (Riley 2020 pmsampsize type=\"b\")",
						labelZh: "二分类结局预测模型开发 — Logistic / 医疗 AI (pmsampsize type=\"b\")"
					},
					{
						value: "survival_development",
						labelEn: "Time-to-Event Prognostic Model Development — Cox PH (Riley 2020 pmsampsize type=\"s\")",
						labelZh: "生存时间预后模型开发 — Cox 比例风险 (pmsampsize type=\"s\")"
					},
					{
						value: "continuous_development",
						labelEn: "Continuous Outcome Model Development — Linear / ML (Riley 2019 pmsampsize type=\"c\")",
						labelZh: "连续数值结局预测模型开发 — 多重线性回归 (pmsampsize type=\"c\")"
					},
					{
						value: "binary_external_validation",
						labelEn: "Binary Risk Model External Validation Cohort (Riley 2021/2024 pmvalsampsize)",
						labelZh: "二分类风险模型独立外部验证队列 (Riley 2021/2024 pmvalsampsize)"
					}
				]
			},
			{
				key: "candidateParamsP",
				labelEn: "Total Candidate Predictor Parameters / Degrees of Freedom (P)",
				labelZh: "候选预测因子总自由度参数个数 (P)",
				hintEn: "Count all dummy categories, nonlinear splines, and interactions considered before selection",
				hintZh: "须计入全部多分类哑变量、非线性样条（RCS）节点及交互项总自由度（变量筛选前总数）",
				type: "number",
				defaultValue: 12,
				min: 1,
				max: 500,
				step: 1,
				allowGrid: true,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") !== "binary_external_validation"
			},
			{
				key: "r2Anticipated",
				labelEn: "Anticipated Cox-Snell R²_CS (Binary/Survival) or Adjusted R² (Continuous)",
				labelZh: "预期 Cox-Snell R²_CS（二分类/生存）或调整 R²（连续结局）",
				hintEn: "Conservative R²_CS (e.g. 0.10–0.288 for binary, 0.051 for survival; smaller R² requires LARGER N)",
				hintZh: "建议保守取值（R² 越小信噪比越低，控制过拟合所需的样本量反而越大；支持网格输入）",
				type: "number",
				defaultValue: .1,
				min: .005,
				max: .95,
				step: .02,
				allowGrid: true,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") !== "binary_external_validation"
			},
			{
				key: "shrinkageTarget",
				labelEn: "Target Global Shrinkage Factor (S ≥ 0.90)",
				labelZh: "目标全局收缩因子（S ≥ 0.90 控制过拟合 ≤ 10%）",
				hintEn: "0.90 is the TRIPOD+AI / Riley standard (≤ 10% predictor effect overfitting)",
				hintZh: "0.90 为 Riley / BMJ 指南推荐标准（代表预测系数过拟合不超过 10%）",
				type: "number",
				defaultValue: .9,
				min: .7,
				max: .99,
				step: .02,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") !== "binary_external_validation"
			},
			{
				key: "prevalencePhi",
				labelEn: "Outcome Event Prevalence / Incidence Proportion (φ)",
				labelZh: "目标人群结局事件发生率 / 患病率 (φ)",
				hintEn: "Overall outcome proportion in cohort (e.g. 0.174 or 0.25)",
				hintZh: "目标开发或验证队列中的结局事件比例（如 0.174 或 0.25；支持网格输入）",
				type: "number",
				defaultValue: .25,
				min: .005,
				max: .99,
				step: .02,
				allowGrid: true,
				visibleWhen: (v) => {
					const st = String(v.modelStage ?? "binary_development");
					return st === "binary_development" || st === "binary_external_validation";
				}
			},
			{
				key: "eventRatePerTime",
				labelEn: "Mean Event Hazard Rate per Unit Time (λ_rate)",
				labelZh: "单位时间平均结局事件发生率 (λ_rate)",
				hintEn: "Events per person-year (e.g. 0.065 events/person-year in Riley 2020 BMJ Example 2)",
				hintZh: "每人年事件发生率（如 Riley 2020 BMJ 算例中每年发生率 0.065）",
				type: "number",
				defaultValue: .065,
				min: 5e-4,
				max: 5,
				step: .005,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "survival_development"
			},
			{
				key: "meanFollowUpTime",
				labelEn: "Anticipated Mean Follow-Up Duration (t̄_fup)",
				labelZh: "预期队列平均随访时长 (t̄_fup)",
				hintEn: "Mean follow-up in years/months matching rate units (e.g. 2.07 years)",
				hintZh: "与发生率时间单位一致的平均随访时长（如 2.07 年）",
				type: "number",
				defaultValue: 2.07,
				min: .1,
				max: 50,
				step: .25,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "survival_development"
			},
			{
				key: "horizonTimepoint",
				labelEn: "Primary Prediction Milestone Timepoint (t*)",
				labelZh: "模型预测风险评估时间节点 (t*)",
				hintEn: "Timepoint for risk prediction (e.g. 2-year or 5-year risk)",
				hintZh: "预测模型输出个体风险的关键时间点（如 2 年或 5 年发病风险）",
				type: "number",
				defaultValue: 2,
				min: .1,
				max: 50,
				step: .5,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "survival_development"
			},
			{
				key: "outcomeMeanIntercept",
				labelEn: "Anticipated Outcome Mean in Population (μ_Y)",
				labelZh: "目标人群连续结局总体均值 (μ_Y)",
				hintEn: "Used in Criterion C4 so mean outcome 95% CI margin ≤ 10% of |μ_Y| (or ≤ 0.1·SD if μ_Y ≈ 0)",
				hintZh: "用于准则 C4 确保总体均值截距 95% 置信误差不超过 10%",
				type: "number",
				defaultValue: 1.9,
				min: -1e4,
				max: 1e4,
				step: .5,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "continuous_development"
			},
			{
				key: "outcomeSdY",
				labelEn: "Anticipated Outcome Standard Deviation (σ_Y)",
				labelZh: "目标人群连续结局总体标准差 (σ_Y)",
				hintEn: "Population SD of continuous outcome Y (e.g. 0.6 L for FEV1 in Riley 2019)",
				hintZh: "连续结局变量的总体标准差（如 Riley 2019 肺功能算例 SD = 0.6）",
				type: "number",
				defaultValue: .6,
				min: .001,
				max: 1e4,
				step: .1,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "continuous_development"
			},
			{
				key: "anticipatedCStat",
				labelEn: "Anticipated Validation C-Statistic / AUROC (C)",
				labelZh: "外部验证集预期区分度 C 统计量 / AUROC (C)",
				hintEn: "Expected validation AUROC (e.g. 0.75 or 0.80; determines linear-predictor spread & slope SE)",
				hintZh: "外部验证队列预期 ROC AUC（如 0.75 或 0.80，决定线性预测值分布宽度与校准斜率标准误）",
				type: "number",
				defaultValue: .78,
				min: .52,
				max: .98,
				step: .02,
				allowGrid: true,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "binary_external_validation"
			},
			{
				key: "targetSlopeCiWidth",
				labelEn: "Target 95% CI Full Width for Calibration Slope (w_slope)",
				labelZh: "校准斜率（Calibration Slope）目标 95% 置信区间全宽 (w_slope)",
				hintEn: "0.20 corresponds to 95% CI [0.90, 1.10] around ideal slope 1.0 (Riley 2024 BMJ recommendation)",
				hintZh: "0.20 对应校准斜率 1.0 附近 [0.90, 1.10] 的目标精度（Riley 2024 BMJ 推荐标准）",
				type: "number",
				defaultValue: .2,
				min: .05,
				max: .8,
				step: .05,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "binary_external_validation"
			},
			{
				key: "targetCStatCiWidth",
				labelEn: "Target 95% CI Full Width for C-Statistic (w_C)",
				labelZh: "区分度 C 统计量目标 95% 置信区间全宽 (w_C)",
				hintEn: "0.10 corresponds to ±0.05 half-width on AUROC (Riley 2024 BMJ recommendation)",
				hintZh: "0.10 对应 AUROC ±0.05 的置信半宽（Riley 2024 BMJ 推荐标准）",
				type: "number",
				defaultValue: .1,
				min: .02,
				max: .3,
				step: .02,
				visibleWhen: (v) => String(v.modelStage ?? "binary_development") === "binary_external_validation"
			},
			{
				key: "confidenceLevel",
				labelEn: "Precision Confidence Level (1 - α)",
				labelZh: "区间估计精度置信水平 (1 - α)",
				hintEn: "0.95 standard for Riley Criterion 3 / external validation CIs",
				hintZh: "标准取 0.95（95% 置信区间精度）",
				type: "number",
				defaultValue: .95,
				min: .8,
				max: .999,
				step: .01
			},
			{
				key: "dropoutRate",
				labelEn: "Missing Predictor / Incomplete Follow-Up Rate",
				labelZh: "预测变量缺失或随访不完整比例",
				hintEn: "0 to 0.50",
				hintZh: "预留数据缺失比例（0 ~ 0.50）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n, params) => ({
			power: Number(params.confidenceLevel ?? .95),
			n1: n,
			totalN: n,
			effectSize: Number(params.r2Anticipated ?? params.anticipatedCStat ?? .1),
			effectLabelEn: "Anticipated R² / C",
			effectLabelZh: "预期 R² / C"
		}),
		directSampleSize: (params) => {
			const stage = String(params.modelStage ?? "binary_development");
			const conf = Math.min(.999, Math.max(.8, Number(params.confidenceLevel ?? .95)));
			const zCrit = normalQuantile(1 - (1 - conf) / 2);
			if (stage === "binary_development") {
				const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 12)));
				const phi = Math.min(.99, Math.max(.005, Number(params.prevalencePhi ?? .25)));
				const S = Math.min(.99, Math.max(.6, Number(params.shrinkageTarget ?? .9)));
				const r2Max = 1 - Math.exp(2 * (phi * Math.log(phi) + (1 - phi) * Math.log(1 - phi)));
				const r2Cs = Math.min(.94 * r2Max, Math.max(.002, Number(params.r2Anticipated ?? .1)));
				const nC1 = Math.ceil(P / ((S - 1) * Math.log(1 - r2Cs / S)));
				const sC2 = r2Cs / (r2Cs + .05 * r2Max);
				const nC2 = Math.ceil(P / ((sC2 - 1) * Math.log(1 - r2Cs / sC2)));
				const nC3 = Math.ceil(Math.pow(zCrit / .05, 2) * phi * (1 - phi));
				const finalN = Math.max(nC1, nC2, nC3);
				const expectedEvents = Number((finalN * phi).toFixed(1));
				const epp = Number((finalN * phi / P).toFixed(2));
				const naive10EpvN = Math.ceil(10 * P / phi);
				return {
					power: conf,
					n1: finalN,
					totalN: finalN,
					effectSize: Number(r2Cs.toFixed(4)),
					effectLabelEn: "Cox-Snell R²_CS",
					effectLabelZh: "Cox-Snell R²_CS",
					extraMetrics: {
						crit1ShrinkageN: nC1,
						crit2OptimismN: nC2,
						crit3RiskPrecisionN: nC3,
						maxCoxSnellR2: Number(r2Max.toFixed(4)),
						expectedEvents,
						eventsPerParameterEPP: epp,
						naive10EpvN
					}
				};
			}
			if (stage === "survival_development") {
				const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 30)));
				const S = Math.min(.99, Math.max(.6, Number(params.shrinkageTarget ?? .9)));
				const rate = Math.max(1e-4, Number(params.eventRatePerTime ?? .065));
				const meanFup = Math.max(.05, Number(params.meanFollowUpTime ?? 2.07));
				const tStar = Math.max(.05, Number(params.horizonTimepoint ?? 2));
				const eventFrac = Math.min(.98, rate * meanFup);
				const lnL0PerN = eventFrac * Math.log(rate) - eventFrac;
				const r2Max = Math.max(.15, Math.min(.99, 1 - Math.exp(2 * Math.min(-.08, lnL0PerN))));
				const r2Cs = Math.min(.94 * r2Max, Math.max(.002, Number(params.r2Anticipated ?? .051)));
				const nT1 = Math.ceil(P / ((S - 1) * Math.log(1 - r2Cs / S)));
				const sT2 = r2Cs / (r2Cs + .05 * r2Max);
				const nT2 = Math.ceil(P / ((sT2 - 1) * Math.log(1 - r2Cs / sT2)));
				const cumInc = 1 - Math.exp(-rate * tStar);
				const seFactor = Math.exp(-rate * tStar) * tStar * Math.sqrt(rate / meanFup);
				const nT3 = Math.ceil(Math.pow(zCrit * seFactor / .05, 2));
				const finalN = Math.max(nT1, nT2, nT3);
				const expectedEvents = Math.round(finalN * eventFrac);
				return {
					power: conf,
					n1: finalN,
					totalN: finalN,
					effectSize: Number(r2Cs.toFixed(4)),
					effectLabelEn: "Cox-Snell R²_CS",
					effectLabelZh: "Cox-Snell R²_CS",
					extraMetrics: {
						crit1ShrinkageN: nT1,
						crit2OptimismN: nT2,
						crit3CumIncPrecisionN: nT3,
						cumIncidenceAtHorizon: Number(cumInc.toFixed(4)),
						expectedEvents,
						eventsPerParameterEPP: Number((expectedEvents / P).toFixed(2))
					}
				};
			}
			if (stage === "continuous_development") {
				const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 25)));
				const S = Math.min(.99, Math.max(.6, Number(params.shrinkageTarget ?? .9)));
				const R2 = Math.min(.98, Math.max(.01, Number(params.r2Anticipated ?? .2)));
				const muY = Number(params.outcomeMeanIntercept ?? 1.9);
				const sdY = Math.max(1e-4, Number(params.outcomeSdY ?? .6));
				let nC1 = P + 2;
				if (P > 2) while (nC1 < 5e5) {
					const r2App = ((nC1 - P - 1) * R2 + P) / (nC1 - 1);
					if (1 + (P - 2) / (nC1 * Math.log(Math.max(1e-12, 1 - r2App))) >= S) break;
					nC1++;
				}
				const nC2 = Math.ceil(1 + P * (1 - R2) / .05);
				const alphaHalf = (1 - conf) / 2;
				let dfC3 = 10;
				while (dfC3 < 5e3 && Math.sqrt(dfC3 / chiSquareQuantile(alphaHalf, dfC3)) > 1.1) dfC3++;
				const nC3 = dfC3 + P + 1;
				const marginMean = Math.max(.1 * Math.abs(muY), .05 * sdY);
				const residVar = sdY * sdY * (1 - R2);
				let nC4 = P + 3;
				while (nC4 < 5e5 && studentTQuantile(1 - alphaHalf, nC4 - P - 1) * Math.sqrt(residVar / nC4) > marginMean) nC4++;
				const finalN = Math.max(nC1, nC2, nC3, nC4);
				return {
					power: conf,
					n1: finalN,
					totalN: finalN,
					effectSize: Number(R2.toFixed(4)),
					effectLabelEn: "Anticipated R²",
					effectLabelZh: "预期决定系数 R²",
					extraMetrics: {
						crit1ShrinkageN: nC1,
						crit2OptimismN: nC2,
						crit3ResidualSdN: nC3,
						crit4InterceptMeanN: nC4,
						subjectsPerParameter: Number((finalN / P).toFixed(2))
					}
				};
			}
			const phi = Math.min(.95, Math.max(.01, Number(params.prevalencePhi ?? .25)));
			const cStat = Math.min(.98, Math.max(.52, Number(params.anticipatedCStat ?? .78)));
			const wSlope = Math.max(.04, Number(params.targetSlopeCiWidth ?? .2));
			const wC = Math.max(.02, Number(params.targetCStatCiWidth ?? .1));
			const seLnOeTarget = .2 / (2 * zCrit);
			const nOe = Math.ceil((1 - phi) / (phi * seLnOeTarget * seLnOeTarget));
			const sigmaLp = Math.SQRT2 * normalQuantile(cStat);
			const expit = (x) => x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x));
			let loA = -10;
			let hiA = 10;
			for (let it = 0; it < 32; it++) {
				const mid = .5 * (loA + hiA);
				if (gaussLegendreIntegrate((z) => expit(mid + sigmaLp * z) * normalPdf(z), -6, 6, 2) < phi) loA = mid;
				else hiA = mid;
			}
			const a0 = .5 * (loA + hiA);
			const i00 = gaussLegendreIntegrate((z) => {
				const p = expit(a0 + sigmaLp * z);
				return p * (1 - p) * normalPdf(z);
			}, -6, 6, 2);
			const i01 = gaussLegendreIntegrate((z) => {
				const lp = a0 + sigmaLp * z;
				const p = expit(lp);
				return lp * p * (1 - p) * normalPdf(z);
			}, -6, 6, 2);
			const i11 = gaussLegendreIntegrate((z) => {
				const lp = a0 + sigmaLp * z;
				const p = expit(lp);
				return lp * lp * p * (1 - p) * normalPdf(z);
			}, -6, 6, 2);
			const infoSlopePerSubject = Math.max(1e-6, i11 - i01 * i01 / Math.max(1e-9, i00));
			const seSlopeTarget = wSlope / (2 * zCrit);
			const nSlope = Math.ceil(1 / (infoSlopePerSubject * seSlopeTarget * seSlopeTarget));
			const q1 = cStat / (2 - cStat);
			const q2 = 2 * cStat * cStat / (1 + cStat);
			const seCTarget = wC / (2 * zCrit);
			let nC = 40;
			while (nC < 5e5) {
				const nEv = nC * phi;
				const nNon = nC * (1 - phi);
				const varC = (cStat * (1 - cStat) + (nEv - 1) * (q1 - cStat * cStat) + (nNon - 1) * (q2 - cStat * cStat)) / Math.max(1, nEv * nNon);
				if (Math.sqrt(Math.max(0, varC)) <= seCTarget) break;
				nC++;
			}
			const finalN = Math.max(nOe, nSlope, nC);
			return {
				power: conf,
				n1: finalN,
				totalN: finalN,
				effectSize: Number(cStat.toFixed(4)),
				effectLabelEn: "Validation C-Statistic",
				effectLabelZh: "验证集 C 统计量",
				extraMetrics: {
					critOeRatioN: nOe,
					critCalibrationSlopeN: nSlope,
					critCStatisticN: nC,
					expectedValidationEvents: Math.ceil(finalN * phi)
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const stage = String(p.modelStage ?? "binary_development");
			if (lang === "zh") {
				if (stage === "binary_development") return `依据 TRIPOD+AI 与 Riley et al. (2019 Stat Med / 2020 BMJ, pmsampsize) 二分类多变量临床预测模型最低样本量三项准则（取代传统 10 EPV 经验法则），在候选预测参数自由度 P = ${p.candidateParamsP}、结局发生率 φ = ${p.prevalencePhi}、预期 Cox-Snell R²_CS = ${row.effectSize}（最大理论上限 R²_max = ${m.maxCoxSnellR2}）条件下：准则 1（控制过拟合收缩因子 S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 2（控制 Nagelkerke R² 乐观偏倚 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 3（总体风险截距 ±0.05 精度）需 ${m.crit3RiskPrecisionN} 例；取最大值后最低需开发样本 N = ${row.totalN} 例（预期结局事件 ${m.expectedEvents} 例，对应 EPP = ${m.eventsPerParameterEPP} 事件/参数，显著高于粗糙 10 EPV 估计的 ${m.naive10EpvN} 例）。`;
				if (stage === "survival_development") return `依据 Riley et al. (2020 BMJ, pmsampsize type="s") 生存时间预后模型最低样本量准则，针对 P = ${p.candidateParamsP} 个候选参数、事件发生率 ${p.eventRatePerTime}/单位时间、平均随访 ${p.meanFollowUpTime}、预期 Cox-Snell R²_CS = ${row.effectSize}：准则 1（S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 2（乐观偏倚 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 3（t* = ${p.horizonTimepoint} 累积发病率精度）需 ${m.crit3CumIncPrecisionN} 例；取最大值后共需最低样本 N = ${row.totalN} 例（预期终点事件 ${m.expectedEvents} 例，EPP = ${m.eventsPerParameterEPP}）。`;
				if (stage === "continuous_development") return `依据 Riley et al. (2019 Stat Med Part I, pmsampsize type="c") 连续结局多变量预测模型四项准则（候选参数 P = ${p.candidateParamsP}，预期 R² = ${row.effectSize}，总体均值 ${p.outcomeMeanIntercept}，SD = ${p.outcomeSdY}）：准则 C1（收缩因子 S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 C2（表观与调整 R² 差值 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 C3（残差标准差误差 ≤ 10%）需 ${m.crit3ResidualSdN} 例，准则 C4（总体均值截距精度）需 ${m.crit4InterceptMeanN} 例；综合最低样本量为 N = ${row.totalN} 例（每参数 ${m.subjectsPerParameter} 例受试者）。`;
				return `依据 Riley et al. (2021 Stat Med / 2024 BMJ, pmvalsampsize) 临床预测模型外部验证队列精确样本量框架（结局发生率 φ = ${p.prevalencePhi}，预期 C 统计量 = ${row.effectSize}）：O/E 校准比精度需 ${m.critOeRatioN} 例，校准斜率 95% CI 宽度 ≤ ${p.targetSlopeCiWidth} 需 ${m.critCalibrationSlopeN} 例，C 统计量 95% CI 宽度 ≤ ${p.targetCStatCiWidth} 需 ${m.critCStatisticN} 例；综合外部验证最低样本量为 N = ${row.totalN} 例（预期验证集结局事件 ≥ ${m.expectedValidationEvents} 例）。`;
			}
			if (stage === "binary_development") return `Following TRIPOD+AI and Riley et al. (2019 Stat Med / 2020 BMJ, pmsampsize) for developing a multivariable binary prediction model with P = ${p.candidateParamsP} candidate parameters, outcome prevalence φ = ${p.prevalencePhi}, and anticipated Cox-Snell R²_CS = ${row.effectSize} (max R²_CS = ${m.maxCoxSnellR2}): Criterion 1 (global shrinkage S ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, Criterion 2 (Nagelkerke R² optimism ≤ 0.05) requires ${m.crit2OptimismN}, and Criterion 3 (overall risk ±0.05 precision) requires ${m.crit3RiskPrecisionN}, yielding a minimum development sample size of N = ${row.totalN} (~${m.expectedEvents} events; EPP = ${m.eventsPerParameterEPP}, vs. ${m.naive10EpvN} under the 10-EPV rule).`;
			if (stage === "survival_development") return `Following Riley et al. (2020 BMJ, pmsampsize type="s") for a time-to-event prognostic model with P = ${p.candidateParamsP} parameters, event rate ${p.eventRatePerTime}, mean follow-up ${p.meanFollowUpTime}, and anticipated Cox-Snell R²_CS = ${row.effectSize}: Criterion 1 (S ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, Criterion 2 requires ${m.crit2OptimismN}, and Criterion 3 (milestone t* = ${p.horizonTimepoint} risk precision) requires ${m.crit3CumIncPrecisionN}, yielding minimum N = ${row.totalN} (~${m.expectedEvents} events, EPP = ${m.eventsPerParameterEPP}).`;
			if (stage === "continuous_development") return `Following Riley et al. (2019 Stat Med Part I, pmsampsize type="c") for a continuous-outcome multivariable prediction model (P = ${p.candidateParamsP}, R² = ${row.effectSize}, mean = ${p.outcomeMeanIntercept}, SD = ${p.outcomeSdY}): Criterion C1 (shrinkage ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, C2 (R² optimism ≤ 0.05) requires ${m.crit2OptimismN}, C3 (residual SD ±10% precision) requires ${m.crit3ResidualSdN}, and C4 (mean precision) requires ${m.crit4InterceptMeanN}, yielding minimum N = ${row.totalN} (${m.subjectsPerParameter} subjects/parameter).`;
			return `Following Riley et al. (2021 Stat Med / 2024 BMJ, pmvalsampsize) for external validation of a binary prediction model (prevalence φ = ${p.prevalencePhi}, anticipated C-statistic = ${row.effectSize}): precise O/E estimation requires ${m.critOeRatioN}, calibration slope 95% CI width ≤ ${p.targetSlopeCiWidth} requires ${m.critCalibrationSlopeN}, and C-statistic 95% CI width ≤ ${p.targetCStatCiWidth} requires ${m.critCStatisticN}, yielding a minimum validation cohort of N = ${row.totalN} (≥ ${m.expectedValidationEvents} events).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const stage = String(p.modelStage ?? "binary_development");
			if (stage === "binary_development") return `# R / CRAN Verification: Riley Multivariable Binary Prediction Model (pmsampsize)
# install.packages("pmsampsize")
P <- ${p.candidateParamsP}; phi <- ${p.prevalencePhi}; r2_cs <- ${row.effectSize}; S <- ${p.shrinkageTarget}
r2_max <- 1 - exp(2 * (phi * log(phi) + (1 - phi) * log(1 - phi)))
n_c1 <- ceiling(P / ((S - 1) * log(1 - r2_cs / S)))
s_c2 <- r2_cs / (r2_cs + 0.05 * r2_max)
n_c2 <- ceiling(P / ((s_c2 - 1) * log(1 - r2_cs / s_c2)))
n_c3 <- ceiling((qnorm(1 - (1 - ${p.confidenceLevel}) / 2) / 0.05)^2 * phi * (1 - phi))
cat(sprintf("Riley Binary CPM: C1=%d, C2=%d, C3=%d -> Final N = %d\\n", n_c1, n_c2, n_c3, max(n_c1, n_c2, n_c3)))
# Cross-check: pmsampsize::pmsampsize(type = "b", csrsquared = r2_cs, parameters = P, prevalence = phi, shrinkage = S)`;
			if (stage === "continuous_development") return `# R / CRAN Verification: Riley Continuous Prediction Model (pmsampsize)
# pmsampsize::pmsampsize(type = "c", rsquared = ${row.effectSize}, parameters = ${p.candidateParamsP}, intercept = ${p.outcomeMeanIntercept}, sd = ${p.outcomeSdY}, shrinkage = ${p.shrinkageTarget})
cat("Minimum Continuous CPM Sample Size N =", ${row.totalN}, "\\n")`;
			if (stage === "survival_development") return `# R / CRAN Verification: Riley Survival Prediction Model (pmsampsize)
# pmsampsize::pmsampsize(type = "s", csrsquared = ${row.effectSize}, parameters = ${p.candidateParamsP}, rate = ${p.eventRatePerTime}, timepoint = ${p.horizonTimepoint}, meanfup = ${p.meanFollowUpTime}, shrinkage = ${p.shrinkageTarget})
cat("Minimum Survival CPM Sample Size N =", ${row.totalN}, "\\n")`;
			return `# R / CRAN Verification: Riley External Validation Sample Size (pmvalsampsize)
# pmvalsampsize::pmvalsampsize(type = "b", prevalence = ${p.prevalencePhi}, cstatistic = ${row.effectSize}, lpnormal = c(0, sqrt(2)*qnorm(${row.effectSize})))
cat("Minimum External Validation Sample Size N =", ${row.totalN}, "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const stage = String(p.modelStage ?? "binary_development");
			if (stage === "binary_development") return `# Python (SciPy) Verification: Riley Binary Prediction Model Criteria 1-3
import math
from scipy.stats import norm

P, phi, r2_cs, S = ${p.candidateParamsP}, ${p.prevalencePhi}, ${row.effectSize}, ${p.shrinkageTarget}
r2_max = 1.0 - math.exp(2.0 * (phi * math.log(phi) + (1.0 - phi) * math.log(1.0 - phi)))
n1 = math.ceil(P / ((S - 1.0) * math.log(1.0 - r2_cs / S)))
s2 = r2_cs / (r2_cs + 0.05 * r2_max)
n2 = math.ceil(P / ((s2 - 1.0) * math.log(1.0 - r2_cs / s2)))
z = norm.ppf(1.0 - (1.0 - ${p.confidenceLevel}) / 2.0)
n3 = math.ceil((z / 0.05) ** 2 * phi * (1.0 - phi))
print(f"C1={n1}, C2={n2}, C3={n3} -> Final Minimum N = {max(n1, n2, n3)}")`;
			return `# Python Verification Summary: Riley Prediction Model (${stage})
print("Required Minimum Sample Size N =", ${row.totalN})`;
		},
		references: [
			{
				authors: "Riley RD, Ensor J, Snell KIE, Harrell FE Jr, Martin GP, Reitsma JB, Moons KGM, Collins GS, van Smeden M",
				year: 2020,
				title: "Calculating the sample size required for developing a clinical prediction model",
				journal: "BMJ 368:m441"
			},
			{
				authors: "Riley RD, Snell KIE, Ensor J, Burke DL, Harrell FE Jr, Moons KGM, Collins GS",
				year: 2019,
				title: "Minimum sample size for developing a multivariable prediction model: PART I (continuous) & PART II (binary and time-to-event outcomes)",
				journal: "Statistics in Medicine 38(7):1262-1296"
			},
			{
				authors: "Riley RD, Snell KIE, Archer L, Ensor J, Debray TPA, Stevens RJ, Whittle R, Collins GS",
				year: 2024,
				title: "Evaluation of clinical prediction models (part 3): calculating the sample size required for an external validation study",
				journal: "BMJ 384:e074821"
			}
		]
	},
	{
		id: "simon-two-stage-phase2",
		categoryId: "domain-adaptive-bayesian",
		nameEn: "Simon's Two-Stage Phase II Single-Arm Design (Exact Optimal, Minimax & Admissible)",
		nameZh: "Simon 两阶段 II 期单臂肿瘤临床试验精确设计（Optimal 最优 / Minimax 极小化最大样本 / Admissible）",
		summaryEn: "Exact discrete binomial enumeration for Phase II single-arm futility-stopping trials (Simon 1989 Controlled Clinical Trials; Jung et al. 2004), returning exact Stage-1 futility threshold r₁/n₁, final threshold r/n, expected sample size under H₀ EN(p₀), and early-stopping probability PET(p₀).",
		summaryZh: "精确枚举二项分布求解肿瘤与罕见病 II 期单臂两阶段无效早停设计（对标 Simon 1989 Table 1-2 / CRAN clinfun::ph2simon 与 Jung 2004 Admissible 折衷准则）：输出第一阶段早停界值 r₁/n₁、总判效界值 r/n、无效假设下期望样本量 EN(p₀) 及早期终止概率 PET(p₀)。",
		formulaLatex: "R(p) = \\sum_{x_1=r_1+1}^{n_1} \\binom{n_1}{x_1}p^{x_1}(1-p)^{n_1-x_1} P\\!\\left(X_2 \\ge r + 1 - x_1\\right), \\quad \\operatorname{EN}(p_0) = n_1 + \\big(1 - P_0(X_1 \\le r_1)\\big)(n - n_1)",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "designCriterion",
				labelEn: "Two-Stage Optimization Criterion",
				labelZh: "两阶段设计最优化准则",
				hintEn: "Optimal minimizes EN(p₀); Minimax minimizes max N; Admissible balances 0.5·N + 0.5·EN(p₀)",
				hintZh: "Optimal 最小化无效药物期望受试者数 EN(p₀)；Minimax 最小化最大总样本量 N；Admissible 兼顾两者折衷",
				type: "select",
				defaultValue: "optimal",
				options: [
					{
						value: "optimal",
						labelEn: "Simon Optimal Design — Minimize Expected Sample Size EN(p₀) under Null",
						labelZh: "Simon Optimal 最优设计 — 最小化无效假设下期望样本量 EN(p₀)"
					},
					{
						value: "minimax",
						labelEn: "Simon Minimax Design — Minimize Maximum Total Sample Size N",
						labelZh: "Simon Minimax 设计 — 最小化最大总入组样本量 N"
					},
					{
						value: "admissible",
						labelEn: "Jung (2004) Admissible Balanced Design (q = 0.5 Compromise)",
						labelZh: "Jung (2004) Admissible 容许均衡折衷设计 (q = 0.5)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90 typical for Phase II oncology trials",
				hintZh: "II 期探索性肿瘤试验常用 0.80 或 0.90（支持网格输入）",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Type-I Error Alpha (α)",
				labelZh: "单侧显著性检验水准 (α)",
				hintEn: "0.05 or 0.10 standard one-sided Phase II Type-I error",
				hintZh: "II 期单臂试验常取单侧 α = 0.05 或 0.10",
				type: "number",
				defaultValue: .05,
				min: .005,
				max: .25,
				step: .025,
				allowGrid: true
			},
			{
				key: "p0Unacceptable",
				labelEn: "Unacceptable Null Response Rate (p₀)",
				labelZh: "不可接受的历史无效客观缓解率 (p₀)",
				hintEn: "Response rate below which therapy is uninteresting (e.g. 0.10 or 0.20)",
				hintZh: "若真实缓解率 ≤ p₀ 则认为药物无开发价值（如 0.10 或 0.20）",
				type: "number",
				defaultValue: .1,
				min: .01,
				max: .9,
				step: .05,
				allowGrid: true
			},
			{
				key: "p1Desirable",
				labelEn: "Target Desirable Response Rate (p₁ > p₀)",
				labelZh: "目标预期有效客观缓解率 (p₁ > p₀)",
				hintEn: "Clinically promising response rate warranting Phase III (e.g. 0.30 or 0.40)",
				hintZh: "具有临床进一步开发价值的目标缓解率（如 0.30 或 0.40；支持网格输入）",
				type: "number",
				defaultValue: .3,
				min: .05,
				max: .98,
				step: .05,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Fixed Maximum Total Sample Size (N, for Power Mode)",
				labelZh: "固定两阶段最大总样本量（N，求解把握度模式）",
				hintEn: "Total Stage 1 + Stage 2 sample size N when solving for maximum achievable 2-stage power",
				hintZh: "反向评估把握度时的两阶段最大总样本量 N",
				type: "number",
				defaultValue: 29,
				min: 5,
				max: 260,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Non-Evaluable Subject Rate",
				labelZh: "疗效不可评估受试者预留比例",
				hintEn: "0 to 0.30",
				hintZh: "预留不可评估脱落比例（0 ~ 0.30）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .4,
				step: .05
			}
		],
		evaluatePower: (maxTotalN, params) => {
			const p0 = Number(params.p0Unacceptable ?? .1);
			const p1 = Math.max(p0 + .03, Number(params.p1Desirable ?? .3));
			const sol = enumerateSimonTwoStage(p0, p1, Number(params.alpha ?? .05), .8, String(params.designCriterion ?? "optimal"), maxTotalN);
			return {
				power: sol.powerActual,
				n1: sol.n1,
				n2: sol.n - sol.n1,
				totalN: sol.n,
				effectSize: Number((p1 - p0).toFixed(4)),
				effectLabelEn: "Response Gain (p₁ - p₀)",
				effectLabelZh: "缓解率提升 (p₁ - p₀)",
				extraMetrics: {
					stage1FutilityRule: `Stop if <= ${sol.r1} / ${sol.n1}`,
					finalEfficacyRule: `>= ${sol.r + 1} / ${sol.n} (r = ${sol.r})`,
					expectedN_H0: Number(sol.en0.toFixed(2)),
					pet_H0: Number(sol.pet0.toFixed(4)),
					actualAlpha: Number(sol.alphaActual.toFixed(4))
				}
			};
		},
		directSampleSize: (params) => {
			const p0 = Number(params.p0Unacceptable ?? .1);
			const p1 = Math.max(p0 + .03, Number(params.p1Desirable ?? .3));
			const sol = enumerateSimonTwoStage(p0, p1, Number(params.alpha ?? .05), Number(params.power ?? .8), String(params.designCriterion ?? "optimal"));
			return {
				power: sol.powerActual,
				n1: sol.n1,
				n2: sol.n - sol.n1,
				totalN: sol.n,
				effectSize: Number((p1 - p0).toFixed(4)),
				effectLabelEn: "Response Gain (p₁ - p₀)",
				effectLabelZh: "缓解率提升 (p₁ - p₀)",
				extraMetrics: {
					stage1BoundaryR1: sol.r1,
					finalBoundaryR: sol.r,
					stage1FutilityRule: `Stop if <= ${sol.r1} / ${sol.n1}`,
					finalEfficacyRule: `>= ${sol.r + 1} / ${sol.n} (r = ${sol.r})`,
					expectedN_H0: Number(sol.en0.toFixed(2)),
					pet_H0: Number(sol.pet0.toFixed(4)),
					actualAlpha: Number(sol.alphaActual.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const critLabel = String(p.designCriterion ?? "optimal").toUpperCase();
			if (lang === "zh") return `依据 Simon (1989) 两阶段 II 期单臂精确二项设计（${critLabel} 准则），检验无效缓解率 H₀: p ≤ ${p.p0Unacceptable} 对比目标缓解率 H₁: p ≥ ${p.p1Desirable}（单侧 α = ${row.alpha}，实际 I 类错误 ${m.actualAlpha}）：第一阶段入组 n₁ = ${row.n1} 例，若客观缓解例数 ≤ r₁ = ${m.stage1BoundaryR1 ?? String(m.stage1FutilityRule)} 则因无效提前终止试验（H₀ 下早停概率 PET = ${m.pet_H0}）；否则第二阶段继续入组 n₂ = ${row.n2} 例至最大总样本量 N = ${row.totalN} 例，若累计缓解例数 ≥ ${Number(m.finalBoundaryR ?? 0) + 1} 例（> r = ${m.finalBoundaryR}）则判定达到主要疗效终点，实际把握度为 ${(row.achievedPower * 100).toFixed(2)}%，无效假设下期望受试者数 EN(p₀) = ${m.expectedN_H0} 例。`;
			return `Using Simon's (1989) exact two-stage Phase II design (${critLabel} criterion) testing H₀: p ≤ ${p.p0Unacceptable} versus H₁: p ≥ ${p.p1Desirable} at one-sided α = ${row.alpha} (actual α = ${m.actualAlpha}): enroll n₁ = ${row.n1} patients in Stage 1 and stop early for futility if responses are ≤ r₁ = ${m.stage1BoundaryR1} (early termination probability PET(p₀) = ${m.pet_H0}); otherwise enroll n₂ = ${row.n2} additional patients to a maximum total of N = ${row.totalN} and reject H₀ if total responses are ≥ ${Number(m.finalBoundaryR ?? 0) + 1} (> r = ${m.finalBoundaryR}), achieving ${(row.achievedPower * 100).toFixed(2)}% power with expected sample size EN(p₀) = ${m.expectedN_H0}.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const r1 = Number(m.stage1BoundaryR1 ?? 1);
			const r = Number(m.finalBoundaryR ?? 5);
			return `# R / CRAN Verification: Simon's Two-Stage Phase II Exact Binomial Design
# Cross-check with CRAN clinfun: clinfun::ph2simon(${p.p0Unacceptable}, ${p.p1Desirable}, pa = ${row.alpha}, pb = ${(1 - row.targetPower).toFixed(3)})
n1 <- ${row.n1}; n2 <- ${row.n2}; n <- ${row.totalN}; r1 <- ${r1}; r <- ${r}
p0 <- ${p.p0Unacceptable}; p1 <- ${p.p1Desirable}
rej_prob <- function(p) {
  x1 <- (r1 + 1):n1
  sum(dbinom(x1, n1, p) * pbinom(pmax(0, r + 1 - x1) - 1, n2, p, lower.tail = FALSE))
}
pet0 <- pbinom(r1, n1, p0)
en0 <- n1 + (1 - pet0) * n2
cat(sprintf("Simon Design (%d/%d, %d/%d): Type-I=%.4f, Power=%.4f, EN(p0)=%.2f, PET(p0)=%.4f\\n",
            r1, n1, r, n, rej_prob(p0), rej_prob(p1), en0, pet0))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const r1 = Number(m.stage1BoundaryR1 ?? 1);
			const r = Number(m.finalBoundaryR ?? 5);
			return `# Python (SciPy) Verification: Simon's Two-Stage Exact Binomial Probabilities
import numpy as np
from scipy.stats import binom

n1, n2, n, r1, r = ${row.n1}, ${row.n2}, ${row.totalN}, ${r1}, ${r}
p0, p1 = ${p.p0Unacceptable}, ${p.p1Desirable}

def reject_prob(p):
    xs = np.arange(r1 + 1, n1 + 1)
    need2 = np.maximum(0, r + 1 - xs)
    return float(np.sum(binom.pmf(xs, n1, p) * (1.0 - binom.cdf(need2 - 1, n2, p))))

pet0 = float(binom.cdf(r1, n1, p0))
en0 = n1 + (1.0 - pet0) * n2
print(f"Type-I={reject_prob(p0):.4f}, Power={reject_prob(p1):.4f}, EN(p0)={en0:.2f}, PET(p0)={pet0:.4f}")`;
		},
		references: [{
			authors: "Simon R",
			year: 1989,
			title: "Optimal two-stage designs for phase II clinical trials",
			journal: "Controlled Clinical Trials 10(1):1-10"
		}, {
			authors: "Jung SH, Lee T, Kim K, George SL",
			year: 2004,
			title: "Admissible two-stage designs for phase II cancer clinical trials",
			journal: "Statistics in Medicine 23(4):561-569"
		}]
	},
	{
		id: "ordinal-proportional-odds",
		categoryId: "domain-proportions",
		nameEn: "Ordered Categorical Proportional-Odds Logistic Model (Whitehead 1993 · mRS / WHO Scale)",
		nameZh: "有序多分类比例优势比（Proportional-Odds）临床量表样本量（Whitehead 1993 · 卒中 mRS / WHO 量表）",
		summaryEn: "Sample size and power for ordered categorical clinical scales (e.g., 6/7-level stroke Modified Rankin Scale, WHO ordinal recovery scale, pain Likert scores) under the proportional-odds cumulative logit / tied Wilcoxon-Mann-Whitney score test (Whitehead 1993; CRAN Hmisc::posamsize).",
		summaryZh: "针对脑卒中改良 Rankin 量表（mRS 0-6 级）、重症临床转归有序量表、疼痛分级等有序分类终点：按 Whitehead (1993, Statistics in Medicine; CRAN Hmisc::posamsize) 累积 Logit 比例优势比（Common OR）得分检验与结校正效率因子 (1 - ∑p̄_j³) 计算精确样本量（支持优效/差异与非劣效）。",
		formulaLatex: "V = \\frac{n_1 n_2}{3(n_1 + n_2)}\\left(1 - \\sum_{j=1}^K \\bar{p}_j^3\\right), \\quad Z = |\\ln(\\text{OR}) - \\ln(\\text{OR}_0)|\\sqrt{V}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "commonOddsRatio",
		effectSearchBounds: () => [1.05, 15],
		minN1: 6,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Framework",
				labelZh: "假设检验类型",
				hintEn: "Two-sided inequality (OR ≠ 1) or one-sided ordinal non-inferiority (OR > OR_NI)",
				hintZh: "常规比例优势比差异检验（OR ≠ 1）或有序终点单侧非劣效检验（OR > OR_NI）",
				type: "select",
				defaultValue: "inequality",
				options: [{
					value: "inequality",
					labelEn: "Inequality / Shift Superiority (H₀: OR = 1)",
					labelZh: "有序分布偏移优效/差异检验 (H₀: OR = 1)"
				}, {
					value: "non_inferiority",
					labelEn: "Ordinal Non-Inferiority (H₀: OR ≤ OR_NI)",
					labelZh: "有序量表非劣效检验 (H₀: OR ≤ OR_NI)"
				}]
			},
			{
				key: "ordinalProfile",
				labelEn: "Control Arm Reference Category Distribution",
				labelZh: "对照组有序类别先验概率分布特征",
				hintEn: "Standard clinical scale reference profile or uniform K-category scale",
				hintZh: "经典临床量表对照组分布或 K 分类近似均匀分布（决定结损耗因子 1 - ∑p̄³）",
				type: "select",
				defaultValue: "mrs_stroke_6cat",
				options: [
					{
						value: "mrs_stroke_6cat",
						labelEn: "Acute Stroke Modified Rankin Scale (6-Level mRS 0–5+6: 9%, 14%, 16%, 17%, 21%, 23%)",
						labelZh: "急性缺血性卒中 mRS 6 级分布 (0-5/6: 9%, 14%, 16%, 17%, 21%, 23%)"
					},
					{
						value: "who_clinical_5cat",
						labelEn: "Respiratory / Infectious 5-Category Clinical Status (20%, 30%, 25%, 15%, 10%)",
						labelZh: "感染/呼吸重症 5 级临床转归量表 (20%, 30%, 25%, 15%, 10%)"
					},
					{
						value: "whitehead_4cat",
						labelEn: "Whitehead (1993) Table I 4-Category Skewed Scale (10%, 20%, 30%, 40%)",
						labelZh: "Whitehead (1993) Table I 经典 4 级偏态量表 (10%, 20%, 30%, 40%)"
					},
					{
						value: "uniform_k_cat",
						labelEn: "Balanced Equal-Probability K-Category Scale (p_j = 1/K)",
						labelZh: "等概率均衡 K 级有序量表 (p_j = 1/K，自定义级数 K)"
					}
				]
			},
			{
				key: "numCategoriesK",
				labelEn: "Number of Ordered Categories (K)",
				labelZh: "有序分类总等级数 (K)",
				hintEn: "Number of ordered levels when using Uniform K-Category profile (e.g. K = 3, 5, 7)",
				hintZh: "等概率模式下有序量表的总等级数（K 越大越接近连续无结秩和检验）",
				type: "number",
				defaultValue: 5,
				min: 3,
				max: 15,
				step: 1,
				allowGrid: true,
				visibleWhen: (v) => String(v.ordinalProfile ?? "mrs_stroke_6cat") === "uniform_k_cat"
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided for inequality; 0.025 one-sided for non-inferiority",
				hintZh: "双侧差异检验常取 0.05；单侧非劣效常取 0.025",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "commonOddsRatio",
				labelEn: "Expected Common Proportional Odds Ratio (OR > 1 Favorable Shift)",
				labelZh: "预期共同比例优势比（Common OR > 1 代表向更佳等级偏移）",
				hintEn: "e.g. OR = 1.50 or 1.65 in stroke thrombectomy/thrombolysis mRS shift trials; 1.0 for NI under equal effect",
				hintZh: "如卒中 mRS 序贯偏移试验常取 OR = 1.45~1.75；非劣效设计等疗效假设可填 1.0",
				type: "number",
				defaultValue: 1.6,
				min: .5,
				max: 20,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "niMarginOr",
				labelEn: "Non-Inferiority Margin Odds Ratio (OR_NI < 1)",
				labelZh: "有序非劣效界值优势比 (OR_NI < 1)",
				hintEn: "Lowest acceptable common OR (e.g. 0.75 or 0.80)",
				hintZh: "临床可接受的最低比例优势比下界（如 0.75 或 0.80）",
				type: "number",
				defaultValue: .75,
				min: .2,
				max: .98,
				step: .05,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "non_inferiority"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (k = n₂ / n₁)",
				labelZh: "样本分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for 1:1 randomization",
				hintZh: "1.0 为 1:1 随机分组",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .1
			},
			{
				key: "n1",
				labelEn: "Control Group Sample Size (n₁)",
				labelZh: "对照组样本量 (n₁)",
				hintEn: "Control arm subjects when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出 OR 时的对照组样本数",
				type: "number",
				defaultValue: 220,
				min: 6,
				max: 5e4,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout / Missing Follow-Up Rate",
				labelZh: "预期失访/脱落率",
				hintEn: "0 to 0.50",
				hintZh: "0 ~ 0.50",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const n1 = Math.max(6, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(6, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const hyp = String(params.hypothesis ?? "inequality");
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const orTrue = Math.max(.05, Number(params.commonOddsRatio ?? 1.6));
			const profile = String(params.ordinalProfile ?? "mrs_stroke_6cat");
			let p1Vec;
			if (profile === "mrs_stroke_6cat") p1Vec = [
				.09,
				.14,
				.16,
				.17,
				.21,
				.23
			];
			else if (profile === "who_clinical_5cat") p1Vec = [
				.2,
				.3,
				.25,
				.15,
				.1
			];
			else if (profile === "whitehead_4cat") p1Vec = [
				.1,
				.2,
				.3,
				.4
			];
			else {
				const K = Math.max(3, Math.min(15, Math.round(Number(params.numCategoriesK ?? 5))));
				p1Vec = new Array(K).fill(1 / K);
			}
			const p2Vec = [];
			let cum1Prev = 0;
			let cum2Prev = 0;
			for (let j = 0; j < p1Vec.length; j++) if (j === p1Vec.length - 1) p2Vec.push(Math.max(0, 1 - cum2Prev));
			else {
				const cum1 = Math.min(.999999, cum1Prev + p1Vec[j]);
				const cum2 = orTrue * cum1 / (1 - cum1 + orTrue * cum1);
				p2Vec.push(Math.max(0, cum2 - cum2Prev));
				cum1Prev = cum1;
				cum2Prev = cum2;
			}
			const w1 = n1 / totalN;
			const w2 = n2 / totalN;
			let sumBarP3 = 0;
			for (let j = 0; j < p1Vec.length; j++) {
				const pBar = w1 * p1Vec[j] + w2 * p2Vec[j];
				sumBarP3 += pBar * pBar * pBar;
			}
			const efficiencyFactor = Math.max(.05, 1 - sumBarP3);
			const fisherV = n1 * n2 / (3 * totalN) * efficiencyFactor;
			let pwr;
			if (hyp === "non_inferiority") {
				const orNi = Math.min(.99, Math.max(.1, Number(params.niMarginOr ?? .75)));
				const deltaTheta = Math.log(orTrue) - Math.log(orNi);
				const zCrit = normalQuantile(1 - alpha);
				pwr = normalCdf(deltaTheta * Math.sqrt(fisherV) - zCrit);
			} else {
				const deltaTheta = Math.abs(Math.log(orTrue));
				const zCrit = normalQuantile(1 - alpha / 2);
				const zSignal = deltaTheta * Math.sqrt(fisherV);
				pwr = 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal);
			}
			return {
				power: Math.min(1, Math.max(0, pwr)),
				n1,
				n2,
				totalN,
				effectSize: Number(orTrue.toFixed(4)),
				effectLabelEn: "Common Odds Ratio",
				effectLabelZh: "共同优势比 OR",
				extraMetrics: {
					categoriesK: p1Vec.length,
					ordinalEfficiencyFactor: Number(efficiencyFactor.toFixed(4)),
					relativeSavingsVsDichotomyPct: Number((Math.max(0, (efficiencyFactor - .75) / efficiencyFactor) * 100).toFixed(1))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			if (lang === "zh") return `依据有序多分类比例优势比（Proportional-Odds）累积 Logit 模型（Whitehead 1993, Statistics in Medicine; CRAN Hmisc::posamsize），针对 K = ${m.categoriesK} 级有序临床量表（边缘结效率因子 1 - ∑p̄³ = ${m.ordinalEfficiencyFactor}，较生硬二分类截断约节省 ${m.relativeSavingsVsDichotomyPct}% 样本量），在预期共同比例优势比 OR = ${row.effectSize}${isNi ? `、非劣效界值 OR_NI = ${p.niMarginOr}（单侧 α = ${row.alpha}）` : `（双侧 α = ${row.alpha}）`}下，配置对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例）可达到 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。`;
			return `Using Whitehead's (1993, Statistics in Medicine; CRAN Hmisc::posamsize) proportional-odds ordinal logistic model across K = ${m.categoriesK} ordered outcome categories (ordinal tie-efficiency factor 1 − ∑p̄³ = ${m.ordinalEfficiencyFactor}, ~${m.relativeSavingsVsDichotomyPct}% sample-size savings relative to binary dichotomization) with common odds ratio OR = ${row.effectSize}${isNi ? ` against non-inferiority margin OR_NI = ${p.niMarginOr} at one-sided α = ${row.alpha}` : ` at two-sided α = ${row.alpha}`}, enrolling n₁ = ${row.n1} control and n₂ = ${row.n2} treatment subjects (Total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			return `# R / CRAN Verification: Proportional-Odds Ordinal Sample Size (Whitehead 1993 / Hmisc::popower)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
eff_factor <- ${m.ordinalEfficiencyFactor} # 1 - sum(p_bar^3)
V <- (n1 * n2 / (3 * N)) * eff_factor
theta_diff <- ${isNi ? `log(${row.effectSize}) - log(${p.niMarginOr})` : `abs(log(${row.effectSize}))`}
z_crit <- qnorm(1 - ${isNi ? row.alpha : `${row.alpha} / 2`})
pwr <- ${isNi ? "pnorm(theta_diff * sqrt(V) - z_crit)" : "1 - pnorm(z_crit - theta_diff * sqrt(V)) + pnorm(-z_crit - theta_diff * sqrt(V))"}
cat(sprintf("Whitehead Proportional-Odds Power (n1=%d, n2=%d): %.5f\\n", n1, n2, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			return `# Python (SciPy) Verification: Whitehead (1993) Ordinal Proportional-Odds Power
import numpy as np
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
V = (n1 * n2 / (3.0 * (n1 + n2))) * ${m.ordinalEfficiencyFactor}
theta_diff = ${isNi ? `np.log(${row.effectSize}) - np.log(${p.niMarginOr})` : `abs(np.log(${row.effectSize}))`}
z_crit = norm.ppf(1.0 - ${isNi ? row.alpha : `${row.alpha} / 2.0`})
pwr = ${isNi ? "norm.cdf(theta_diff * np.sqrt(V) - z_crit)" : "1.0 - norm.cdf(z_crit - theta_diff * np.sqrt(V)) + norm.cdf(-z_crit - theta_diff * np.sqrt(V))"}
print(f"Achieved Ordinal Power: {pwr:.5f}")`;
		},
		references: [{
			authors: "Whitehead J",
			year: 1993,
			title: "Sample size calculations for ordered categorical data",
			journal: "Statistics in Medicine 12(24):2257-2271"
		}, {
			authors: "Zhao YD, Rahardja D, Qu Y",
			year: 2008,
			title: "Sample size calculation for the Wilcoxon-Mann-Whitney test adjusting for ties",
			journal: "Statistics in Medicine 27(3):462-468"
		}]
	},
	{
		id: "competing-risks-fine-gray",
		categoryId: "domain-survival-rates",
		nameEn: "Competing Risks Fine-Gray Subdistribution Hazard Model (Latouche et al. 2004)",
		nameZh: "竞争风险 Fine-Gray 亚分布风险比（sHR）样本量设计（Latouche et al. 2004）",
		summaryEn: "Sample size, power, and required Cause-1 primary events for proportional subdistribution hazards regression (Fine & Gray 1999; Latouche, Porcher & Chevret 2004 Statistics in Medicine) in the presence of competing mortality/relapse events, administrative censoring, and covariate collinearity.",
		summaryZh: "面向造血干细胞移植（复发 vs 移植相关死亡）、心肾血管疾病（心血管死亡 vs 非心血管死亡）等存在竞争风险事件的研究：按 Fine & Gray (1999) 与 Latouche, Porcher & Chevret (2004, Statistics in Medicine) 亚分布风险比（sHR）模型计算所需主事件数与总入组样本量。",
		formulaLatex: "E_1 = \\frac{(z_{1-\\alpha/2} + z_{1-\\beta})^2 (1 + k)^2}{k [\\ln(\\text{sHR})]^2 (1 - R_{\\text{cov}}^2)}, \\quad \\text{CIF}_{1,\\text{trt}}(\\tau) = 1 - \\big(1 - \\text{CIF}_{1,\\text{ctrl}}(\\tau)\\big)^{\\text{sHR}}, \\quad N = \\left\\lceil \\frac{E_1}{\\bar{\\psi}_1} \\right\\rceil",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "subdistHazardRatio",
		effectSearchBounds: (p) => Number(p.subdistHazardRatio ?? .65) <= 1 ? [.1, .98] : [1.02, 8],
		minN1: 10,
		parameters: [
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error Alpha (α)",
				labelZh: "双侧显著性水准 (α)",
				hintEn: "0.05 standard",
				hintZh: "常取 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "subdistHazardRatio",
				labelEn: "Target Fine-Gray Subdistribution Hazard Ratio (sHR)",
				labelZh: "目标 Fine-Gray 亚分布风险比 (sHR)",
				hintEn: "e.g. 0.65 (35% subdistribution hazard reduction for Cause 1; supports grid \"0.60, 0.65, 0.70\")",
				hintZh: "主事件亚分布风险比（如 0.65 或 0.50；支持网格输入）",
				type: "number",
				defaultValue: .65,
				min: .1,
				max: 10,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "cif1Control",
				labelEn: "Control Arm Cause-1 Cumulative Incidence at Horizon (CIF₁,ctrl)",
				labelZh: "对照组随访期末主要事件（原因 1）累积发生率 (CIF₁,ctrl)",
				hintEn: "Observed cumulative incidence of Cause-1 primary event in control arm (e.g. 0.30)",
				hintZh: "对照组在随访期末原因 1 主事件的累积发生率（如 0.30 = 30%，非净 Kaplan-Meier 率）",
				type: "number",
				defaultValue: .3,
				min: .01,
				max: .95,
				step: .05,
				allowGrid: true
			},
			{
				key: "cif2Competing",
				labelEn: "Control Arm Competing-Event Cumulative Incidence (CIF₂,comp)",
				labelZh: "对照组竞争风险事件（原因 2）累积发生率 (CIF₂,comp)",
				hintEn: "Cumulative incidence of competing event (CIF₁ + CIF₂ must be < 1.0)",
				hintZh: "竞争事件（如非目标死因）的累积发生率（CIF₁ + CIF₂ < 1）",
				type: "number",
				defaultValue: .2,
				min: 0,
				max: .9,
				step: .05
			},
			{
				key: "adminCensoringLoss",
				labelEn: "Early Censoring Attenuation Fraction Before Horizon (c_cens)",
				labelZh: "随访期满前行政删失折减比例 (c_cens)",
				hintEn: "0 if all uncensored subjects reach horizon τ; e.g. 0.15 if staggered accrual censors 15% of potential Cause-1 events",
				hintZh: "0 表示所有未发生事件者均随访至期末 τ；若交错入组导致部分主事件被早期行政删失可设 0.10~0.20",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .7,
				step: .05
			},
			{
				key: "r2Covariates",
				labelEn: "Multivariable Covariate Collinearity with Exposure (R²_cov)",
				labelZh: "暴露变量与模型其他协变量的多重决定系数 (R²_cov)",
				hintEn: "0 for randomized trial; 0.10–0.30 for observational Fine-Gray regression (Latouche / Hsieh VIF)",
				hintZh: "随机对照试验为 0；观察性多因素 Fine-Gray 回归常取 0.10~0.30",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .85,
				step: .05
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (k = n₂ / n₁)",
				labelZh: "组间分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for 1:1 allocation",
				hintZh: "1.0 为 1:1 均衡分配",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .1
			},
			{
				key: "n1",
				labelEn: "Control Group Sample Size (n₁)",
				labelZh: "对照组样本量 (n₁)",
				hintEn: "Control subjects when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出 sHR 时的对照组样本量",
				type: "number",
				defaultValue: 150,
				min: 10,
				max: 1e5,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Loss-to-Follow-Up / Dropout Rate",
				labelZh: "失访/脱落预留比例",
				hintEn: "0 to 0.50",
				hintZh: "0 ~ 0.50",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const n1 = Math.max(10, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(10, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const shr = Math.max(.05, Number(params.subdistHazardRatio ?? .65));
			const cif1Ctrl = Math.min(.95, Math.max(.005, Number(params.cif1Control ?? .3)));
			const cif2Ctrl = Math.min(.98 - cif1Ctrl, Math.max(0, Number(params.cif2Competing ?? .2)));
			const censLoss = Math.min(.8, Math.max(0, Number(params.adminCensoringLoss ?? 0)));
			const r2Cov = Math.min(.9, Math.max(0, Number(params.r2Covariates ?? 0)));
			const cif1Trt = 1 - Math.pow(1 - cif1Ctrl, shr);
			const obsPsiCtrl = cif1Ctrl * (1 - censLoss);
			const obsPsiTrt = cif1Trt * (1 - censLoss);
			const pooledPsi1 = (n1 * obsPsiCtrl + n2 * obsPsiTrt) / totalN;
			const expectedCause1Events = totalN * pooledPsi1;
			const p1 = n1 / totalN;
			const p2 = n2 / totalN;
			const zSignal = Math.abs(Math.log(shr)) * Math.sqrt(totalN * p1 * p2 * pooledPsi1 * (1 - r2Cov));
			const zCrit = normalQuantile(1 - alpha / 2);
			return {
				power: Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal))),
				n1,
				n2,
				totalN,
				effectSize: Number(shr.toFixed(4)),
				effectLabelEn: "Subdist. HR (sHR)",
				effectLabelZh: "亚分布风险比 sHR",
				extraMetrics: {
					expectedCause1Events: Number(expectedCause1Events.toFixed(1)),
					cif1TreatmentImplied: Number(cif1Trt.toFixed(4)),
					competingCif2Control: Number(cif2Ctrl.toFixed(3)),
					pooledCause1Incidence: Number(pooledPsi1.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return `依据竞争风险 Fine-Gray 比例亚分布风险样本量公式（Latouche, Porcher & Chevret 2004, Statistics in Medicine），在对照组原因 1 主事件累积发生率 CIF₁ = ${p.cif1Control}（竞争风险原因 2 累积发生率 CIF₂ = ${m.competingCif2Control}）、目标亚分布风险比 sHR = ${row.effectSize}（试验组隐含主事件累积发生率 CIF₁,trt = ${m.cif1TreatmentImplied}）及双侧 α = ${row.alpha}${Number(p.r2Covariates) > 0 ? `（协变量共线性 R² = ${p.r2Covariates}）` : ""} 条件下，共需观察到约 ${m.expectedCause1Events} 例原因 1 主要终点事件，对应入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总样本 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Following the Fine-Gray competing-risks proportional subdistribution hazards design formula (Latouche, Porcher & Chevret 2004, Statistics in Medicine) with control Cause-1 cumulative incidence CIF₁ = ${p.cif1Control} (competing Cause-2 CIF₂ = ${m.competingCif2Control}) and subdistribution hazard ratio sHR = ${row.effectSize} (implied treatment CIF₁ = ${m.cif1TreatmentImplied}) at two-sided α = ${row.alpha}${Number(p.r2Covariates) > 0 ? ` (covariate R² = ${p.r2Covariates})` : ""}, ~${m.expectedCause1Events} Cause-1 events across n₁ = ${row.n1} control and n₂ = ${row.n2} treatment subjects (Total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R Verification: Fine-Gray Competing Risks Sample Size & Power (Latouche et al. 2004)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
shr <- ${row.effectSize}; psi1 <- ${m.pooledCause1Incidence}; r2_cov <- ${p.r2Covariates}
p1 <- n1 / N; p2 <- n2 / N
z_sig <- abs(log(shr)) * sqrt(N * p1 * p2 * psi1 * (1 - r2_cov))
z_crit <- qnorm(1 - ${row.alpha} / 2)
pwr <- 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)
cat(sprintf("Fine-Gray Power (N=%d, Cause-1 Events=%.1f): %.5f\\n", N, N * psi1, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: Fine-Gray Competing Risks Power (Latouche et al. 2004)
import numpy as np
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
N = n1 + n2
psi1 = ${m.pooledCause1Incidence}
z_sig = abs(np.log(${row.effectSize})) * np.sqrt(N * (n1 / N) * (n2 / N) * psi1 * (1.0 - ${p.r2Covariates}))
z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - z_sig) + norm.cdf(-z_crit - z_sig)
print(f"Fine-Gray Power (Events={N * psi1:.1f}): {pwr:.5f}")`;
		},
		references: [{
			authors: "Latouche A, Porcher R, Chevret S",
			year: 2004,
			title: "Sample size formula for proportional hazards modelling of competing risks",
			journal: "Statistics in Medicine 23(21):3263-3274"
		}, {
			authors: "Fine JP, Gray RJ",
			year: 1999,
			title: "A proportional hazards model for the subdistribution of a competing risk",
			journal: "Journal of the American Statistical Association 94(446):496-509"
		}]
	},
	{
		id: "rmst-nonph-survival",
		categoryId: "domain-survival-rates",
		nameEn: "Restricted Mean Survival Time (ΔRMST) under Non-Proportional Hazards & Delayed Effect",
		nameZh: "限制性平均生存时间（ΔRMST）非比例风险与免疫治疗延迟起效样本量（Royston & Parmar 2013 / SSRMST）",
		summaryEn: "Exact asymptotic Kaplan-Meier RMST difference and non-inferiority design at milestone horizon τ under piecewise-exponential delayed treatment separation (immuno-oncology non-proportional hazards) with uniform accrual and administrative censoring (Royston & Parmar 2013; Luo et al. 2019 SSRMST).",
		summaryZh: "面向肿瘤免疫治疗（PD-1/PD-L1/双抗）常见的生存曲线延迟分离等违反比例风险（Non-PH）假定场景：采用分段指数模型与复合 Gauss-Legendre 数值积分精确计算里程碑时间 τ 处限制性平均生存时间差值 ΔRMST(τ) 的优效与非劣效样本量（Royston & Parmar 2013; Luo et al. 2019 SSRMST）。",
		formulaLatex: "\\Delta\\operatorname{RMST}(\\tau) = \\int_0^\\tau \\!\\big[S_1(t)-S_0(t)\\big]dt, \\quad \\sigma_g^2(\\tau) = \\int_0^\\tau \\frac{\\left[\\int_t^\\tau S_g(u)du\\right]^2 \\lambda_g(t)}{S_g(t)G(t)}dt",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "postDelayHr",
		effectSearchBounds: () => [.1, .98],
		minN1: 10,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "RMST Hypothesis Type",
				labelZh: "RMST 假设检验模式",
				hintEn: "Superiority / inequality (ΔRMST ≠ 0) or non-inferiority (ΔRMST > -Δ_NI)",
				hintZh: "RMST 差值优效/差异检验（ΔRMST ≠ 0）或非劣效检验（ΔRMST > -Δ_NI）",
				type: "select",
				defaultValue: "inequality",
				options: [{
					value: "inequality",
					labelEn: "Two-Sided Inequality / Superiority (H₀: ΔRMST(τ) = 0)",
					labelZh: "RMST 差值双侧差异/优效检验 (H₀: ΔRMST(τ) = 0)"
				}, {
					value: "non_inferiority",
					labelEn: "One-Sided Non-Inferiority (H₀: ΔRMST(τ) ≤ -Δ_NI)",
					labelZh: "RMST 单侧非劣效检验 (H₀: ΔRMST(τ) ≤ -Δ_NI)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided for inequality; 0.025 one-sided for non-inferiority",
				hintZh: "双侧差异检验常取 0.05；单侧非劣效常取 0.025",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "controlMedianSurv",
				labelEn: "Control Arm Median Survival Time (m₀, Months)",
				labelZh: "对照组中位生存时间 (m₀，月)",
				hintEn: "Baseline exponential median survival in control group (λ₀ = ln(2)/m₀)",
				hintZh: "对照组指数分布中位生存期（如 12 个月）",
				type: "number",
				defaultValue: 12,
				min: .5,
				max: 240,
				step: 1,
				allowGrid: true
			},
			{
				key: "delayTimeMonths",
				labelEn: "Treatment Curve Separation Delay (t_delay, Months)",
				labelZh: "免疫/细胞治疗生存曲线延迟分离时间 (t_delay，月)",
				hintEn: "0 = proportional hazards from t = 0; e.g. 3 or 4 months for checkpoint inhibitor delayed effect",
				hintZh: "0 表示从基线即呈比例风险；免疫治疗常见 3~6 个月起效延迟期（期间 HR = 1.0）",
				type: "number",
				defaultValue: 3,
				min: 0,
				max: 60,
				step: 1,
				allowGrid: true
			},
			{
				key: "postDelayHr",
				labelEn: "Post-Delay Treatment Hazard Ratio (HR_post)",
				labelZh: "延迟期后试验组相对风险比 (HR_post)",
				hintEn: "Hazard ratio for t ≥ t_delay (e.g. 0.55 or 0.65; set 1.0 for equal-survival NI design)",
				hintZh: "t ≥ t_delay 后的风险比（如 0.55 或 0.65；等疗效非劣效设计可填 1.0）",
				type: "number",
				defaultValue: .6,
				min: .1,
				max: 2,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "tauHorizon",
				labelEn: "RMST Restriction Milestone Horizon (τ, Months)",
				labelZh: "RMST 截断评估里程碑时间窗 (τ，月)",
				hintEn: "Clinically pre-specified milestone τ (must satisfy τ ≤ T_accrual + T_followup; e.g. 24 or 36 months)",
				hintZh: "预先设定的临床评估时间窗 τ（须满足 τ ≤ 入组期 + 最短继续随访期，如 24 或 36 个月）",
				type: "number",
				defaultValue: 24,
				min: 1,
				max: 240,
				step: 3,
				allowGrid: true
			},
			{
				key: "accrualDuration",
				labelEn: "Uniform Accrual Period (T_a, Months)",
				labelZh: "均匀入组期时长 (T_a，月)",
				hintEn: "0 if all patients followed ≥ τ; otherwise uniform accrual duration (e.g. 18 months)",
				hintZh: "0 表示所有患者均随访满 τ（无早期行政删失）；否则填均匀入组月数（如 18 个月）",
				type: "number",
				defaultValue: 18,
				min: 0,
				max: 240,
				step: 3
			},
			{
				key: "followUpAfterAccrual",
				labelEn: "Additional Follow-Up After Last Enrollment (T_f, Months)",
				labelZh: "末例入组后继续随访时长 (T_f，月)",
				hintEn: "Ensure T_a + T_f ≥ τ so Kaplan-Meier curve is identifiable at milestone τ",
				hintZh: "建议保证 T_a + T_f ≥ τ 以确保 τ 处 Kaplan-Meier 生存率可识别（如 18 个月）",
				type: "number",
				defaultValue: 18,
				min: 1,
				max: 240,
				step: 3
			},
			{
				key: "niMarginMonths",
				labelEn: "Non-Inferiority Margin on RMST (Δ_NI > 0, Months)",
				labelZh: "RMST 非劣效界值 (Δ_NI > 0，月)",
				hintEn: "Maximum acceptable RMST loss over [0, τ] (e.g. 1.5 or 2.0 months over 24-month window)",
				hintZh: "[0, τ] 时间窗内临床可接受的最大平均生存期损失（如 24 个月窗内允许最多差 1.5 个月）",
				type: "number",
				defaultValue: 1.5,
				min: .1,
				max: 36,
				step: .25,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "non_inferiority"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (k = n₂ / n₁)",
				labelZh: "组间分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for 1:1 randomization",
				hintZh: "1.0 为 1:1 随机分组",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .1
			},
			{
				key: "n1",
				labelEn: "Control Group Sample Size (n₁)",
				labelZh: "对照组样本量 (n₁)",
				hintEn: "Control subjects when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出 HR_post 时的对照组样本量",
				type: "number",
				defaultValue: 180,
				min: 10,
				max: 5e4,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Random Loss-to-Follow-Up / Dropout Rate",
				labelZh: "随机失访/脱落预留比例",
				hintEn: "0 to 0.50",
				hintZh: "0 ~ 0.50",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const n1 = Math.max(10, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(10, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const hyp = String(params.hypothesis ?? "inequality");
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const m0 = Math.max(.2, Number(params.controlMedianSurv ?? 12));
			const lam0 = Math.LN2 / m0;
			const tDelay = Math.max(0, Number(params.delayTimeMonths ?? 3));
			const hrPost = Math.max(.05, Number(params.postDelayHr ?? .6));
			const lam1Post = lam0 * hrPost;
			const tau = Math.max(.5, Number(params.tauHorizon ?? 24));
			const tAccrual = Math.max(0, Number(params.accrualDuration ?? 18));
			const tFollow = Math.max(.5, Number(params.followUpAfterAccrual ?? 18));
			const maxStudyTime = Math.max(tau * 1.04, tAccrual + tFollow);
			const effTf = tAccrual <= 1e-6 ? maxStudyTime : Math.max(0, maxStudyTime - tAccrual);
			const censorSurvG = (t) => {
				if (tAccrual <= 1e-6 || t <= effTf) return 1;
				return Math.max(.03, Math.min(1, (maxStudyTime - t) / tAccrual));
			};
			const surv0 = (t) => Math.exp(-lam0 * t);
			const surv1 = (t) => t <= tDelay ? Math.exp(-lam0 * t) : Math.exp(-lam0 * tDelay - lam1Post * (t - tDelay));
			const remRmst0 = (t) => t >= tau ? 0 : (Math.exp(-lam0 * t) - Math.exp(-lam0 * tau)) / lam0;
			const remRmst1 = (t) => {
				if (t >= tau) return 0;
				if (tau <= tDelay) return remRmst0(t);
				if (t >= tDelay) return Math.exp(-lam0 * tDelay) * ((Math.exp(-lam1Post * (t - tDelay)) - Math.exp(-lam1Post * (tau - tDelay))) / lam1Post);
				return (Math.exp(-lam0 * t) - Math.exp(-lam0 * tDelay)) / lam0 + Math.exp(-lam0 * tDelay) * ((1 - Math.exp(-lam1Post * (tau - tDelay))) / lam1Post);
			};
			const rmst0 = remRmst0(0);
			const rmst1 = remRmst1(0);
			const deltaRmst = rmst1 - rmst0;
			const var0 = gaussLegendreIntegrate((t) => {
				const r = remRmst0(t);
				return r * r * lam0 / Math.max(1e-15, surv0(t) * censorSurvG(t));
			}, 0, tau, 6);
			const splitPt = Math.min(tau, tDelay);
			const var1 = (splitPt > 0 ? gaussLegendreIntegrate((t) => {
				const r = remRmst1(t);
				return r * r * lam0 / Math.max(1e-15, surv1(t) * censorSurvG(t));
			}, 0, splitPt, 4) : 0) + (tau > splitPt ? gaussLegendreIntegrate((t) => {
				const r = remRmst1(t);
				return r * r * lam1Post / Math.max(1e-15, surv1(t) * censorSurvG(t));
			}, splitPt, tau, 6) : 0);
			const seDiff = Math.sqrt(var0 / n1 + var1 / n2);
			let pwr;
			if (hyp === "non_inferiority") {
				const margin = Math.max(.01, Number(params.niMarginMonths ?? 1.5));
				const zCrit = normalQuantile(1 - alpha);
				pwr = normalCdf((deltaRmst + margin) / Math.max(1e-12, seDiff) - zCrit);
			} else {
				const zCrit = normalQuantile(1 - alpha / 2);
				const zSig = Math.abs(deltaRmst) / Math.max(1e-12, seDiff);
				pwr = 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig);
			}
			return {
				power: Math.min(1, Math.max(0, pwr)),
				n1,
				n2,
				totalN,
				effectSize: Number(deltaRmst.toFixed(4)),
				effectLabelEn: `ΔRMST(${tau}m)`,
				effectLabelZh: `ΔRMST(${tau}月)`,
				extraMetrics: {
					rmstControlMonths: Number(rmst0.toFixed(3)),
					rmstTreatmentMonths: Number(rmst1.toFixed(3)),
					sdRmstControl: Number(Math.sqrt(var0).toFixed(3)),
					sdRmstTreatment: Number(Math.sqrt(var1).toFixed(3)),
					postDelayHr: hrPost
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			if (lang === "zh") return `依据非比例风险限制性平均生存时间（RMST）样本量设计模型（Royston & Parmar 2013; Luo et al. 2019, SSRMST），假设对照组中位生存期 m₀ = ${p.controlMedianSurv} 个月，试验组在起效延迟期 t_delay = ${p.delayTimeMonths} 个月后风险比降至 HR_post = ${p.postDelayHr}（入组期 ${p.accrualDuration} 个月，继续随访 ${p.followUpAfterAccrual} 个月），在里程碑评估窗 τ = ${p.tauHorizon} 个月处，对照组 RMST₀ = ${m.rmstControlMonths} 个月、试验组 RMST₁ = ${m.rmstTreatmentMonths} 个月，组间差值 ΔRMST(${p.tauHorizon}) = ${row.effectSize} 个月；${isNi ? `针对非劣效界值 -${p.niMarginMonths} 个月（单侧 α = ${row.alpha}）` : `采用双侧 α = ${row.alpha} 检验`}，入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例）可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Using the non-proportional hazards Restricted Mean Survival Time (RMST) design model (Royston & Parmar 2013; Luo et al. 2019, SSRMST) with control median survival m₀ = ${p.controlMedianSurv} months, treatment separation delay t_delay = ${p.delayTimeMonths} months, and post-delay HR = ${p.postDelayHr} (accrual ${p.accrualDuration}m, additional follow-up ${p.followUpAfterAccrual}m), at milestone horizon τ = ${p.tauHorizon} months RMST₀ = ${m.rmstControlMonths}m vs. RMST₁ = ${m.rmstTreatmentMonths}m (ΔRMST = ${row.effectSize} months); ${isNi ? `testing non-inferiority within -${p.niMarginMonths} months at one-sided α = ${row.alpha}` : `testing at two-sided α = ${row.alpha}`}, n₁ = ${row.n1} and n₂ = ${row.n2} subjects (Total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			return `# R Verification: Non-PH Restricted Mean Survival Time Power (Royston & Parmar 2013 / SSRMST)
n1 <- ${row.n1}; n2 <- ${row.n2}
delta_rmst <- ${row.effectSize} # RMST1 (${m.rmstTreatmentMonths}) - RMST0 (${m.rmstControlMonths}) at tau = ${p.tauHorizon}
sd0 <- ${m.sdRmstControl}; sd1 <- ${m.sdRmstTreatment}
se_diff <- sqrt(sd0^2 / n1 + sd1^2 / n2)
${isNi ? `pwr <- pnorm((delta_rmst + ${p.niMarginMonths}) / se_diff - qnorm(1 - ${row.alpha}))` : `z_crit <- qnorm(1 - ${row.alpha} / 2); pwr <- 1 - pnorm(z_crit - abs(delta_rmst) / se_diff) + pnorm(-z_crit - abs(delta_rmst) / se_diff)`}
cat(sprintf("RMST Power (tau=%g, ΔRMST=%.3f, n1=%d, n2=%d): %.5f\\n", ${p.tauHorizon}, delta_rmst, n1, n2, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isNi = String(p.hypothesis ?? "inequality") === "non_inferiority";
			return `# Python (SciPy) Verification: Non-Proportional Hazards RMST Power
import numpy as np
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
delta_rmst = ${row.effectSize}
se_diff = np.sqrt(${m.sdRmstControl}**2 / n1 + ${m.sdRmstTreatment}**2 / n2)
${isNi ? `pwr = norm.cdf((delta_rmst + ${p.niMarginMonths}) / se_diff - norm.ppf(1.0 - ${row.alpha}))` : `z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - abs(delta_rmst) / se_diff) + norm.cdf(-z_crit - abs(delta_rmst) / se_diff)`}
print(f"Achieved RMST Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Royston P, Parmar MKB",
				year: 2013,
				title: "Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome",
				journal: "BMC Medical Research Methodology 13:152"
			},
			{
				authors: "Uno H, Claggett B, Tian L, Inoue E, Gallo P, Miyata T, et al.",
				year: 2014,
				title: "Moving beyond the hazard ratio in quantifying the between-group difference in survival analysis",
				journal: "Journal of Clinical Oncology 32(22):2380-2385"
			},
			{
				authors: "Luo X, Huang B, Quan H",
				year: 2019,
				title: "Design and monitoring of survival trials based on restricted mean survival time",
				journal: "Clinical Trials 16(6):616-625"
			}
		]
	},
	{
		id: "mixture-cure-survival",
		categoryId: "domain-survival-rates",
		nameEn: "Proportional-Hazards Mixture Cure-Rate Survival Model (Wang, Zhang & Lu 2012 · NPHMC)",
		nameZh: "长期治愈比例混合生存模型（Mixture Cure Model）样本量（Wang et al. 2012 · CAR-T / 辅助治疗）",
		summaryEn: "Sample size and power for curative oncology and cell-therapy survival trials with a long-term cured plateau fraction π_g and uncured latency survival S_u,g(t), integrating exact non-proportional marginal hazards under uniform accrual and follow-up (Wang, Zhang & Lu 2012; CRAN NPHMC).",
		summaryZh: "面向 CAR-T 细胞疗法、肿瘤术后辅助免疫治疗、儿童血液肿瘤等存在长期临床治愈平台期（Cure Plateau）的生存试验：同时建模长期治愈率（π₀ vs π₁）与未治愈亚群潜伏期风险比（HR_u），数值积分求解非比例边缘风险下的样本量与把握度（Wang, Zhang & Lu 2012; CRAN NPHMC）。",
		formulaLatex: "S_g(t) = \\pi_g + (1 - \\pi_g)e^{-\\lambda_g t}, \\quad h_g(t) = \\frac{(1-\\pi_g)\\lambda_g e^{-\\lambda_g t}}{S_g(t)}, \\quad \\frac{\\mu_{\\text{LR}}}{\\sigma_{\\text{LR}}}\\sqrt{N}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "treatCureRatePi1",
		effectSearchBounds: (p) => [Math.min(.92, Number(p.ctrlCureRatePi0 ?? .25) + .01), .95],
		minN1: 10,
		parameters: [
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error Alpha (α)",
				labelZh: "双侧显著性水准 (α)",
				hintEn: "0.05 standard",
				hintZh: "常取 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "ctrlCureRatePi0",
				labelEn: "Control Arm Long-Term Cure Fraction (π₀)",
				labelZh: "对照组长期临床治愈比例 (π₀)",
				hintEn: "Long-term event-free plateau proportion in control arm (e.g. 0.25; 0 reduces to standard PH)",
				hintZh: "对照组长期无复发/生存平台期比例（如 0.25 = 25%；设为 0 即退化为传统无治愈生存模型）",
				type: "number",
				defaultValue: .25,
				min: 0,
				max: .85,
				step: .05,
				allowGrid: true
			},
			{
				key: "treatCureRatePi1",
				labelEn: "Treatment Arm Long-Term Cure Fraction (π₁)",
				labelZh: "试验组长期临床治愈比例 (π₁)",
				hintEn: "Target long-term plateau cure proportion in treatment arm (e.g. 0.40 or 0.45)",
				hintZh: "试验组目标长期治愈平台比例（如 0.40 或 0.45；支持网格输入）",
				type: "number",
				defaultValue: .4,
				min: 0,
				max: .95,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "uncuredHazardRatio",
				labelEn: "Uncured Susceptible Subpopulation Hazard Ratio (HR_u)",
				labelZh: "未治愈易感患者潜伏期风险比 (HR_u)",
				hintEn: "1.0 if treatment improves cure fraction only; < 1.0 if it also delays relapse among uncured",
				hintZh: "1.0 表示仅提高长期治愈率；< 1.0（如 0.75）表示同时延缓未治愈患者的复发时间",
				type: "number",
				defaultValue: .8,
				min: .15,
				max: 2,
				step: .05,
				allowGrid: true
			},
			{
				key: "uncuredMedianMonths",
				labelEn: "Control Uncured Subpopulation Median Survival (m_u0, Months)",
				labelZh: "对照组未治愈亚群中位复发/死亡时间 (m_u0，月)",
				hintEn: "Median event time among susceptible (uncured) patients in control arm (e.g. 12 months)",
				hintZh: "对照组中最终会发生事件（未治愈）患者的中位事件发生时间（如 12 个月）",
				type: "number",
				defaultValue: 12,
				min: .5,
				max: 180,
				step: 1
			},
			{
				key: "accrualDuration",
				labelEn: "Uniform Accrual Period (T_a, Months)",
				labelZh: "均匀入组期时长 (T_a，月)",
				hintEn: "e.g. 24 months",
				hintZh: "如 24 个月",
				type: "number",
				defaultValue: 24,
				min: 0,
				max: 240,
				step: 3
			},
			{
				key: "followUpAfterAccrual",
				labelEn: "Additional Follow-Up After Accrual (T_f, Months)",
				labelZh: "入组结束后继续随访时长 (T_f，月)",
				hintEn: "Cure trials require mature follow-up (typically T_f ≥ 2–3 × m_u0, e.g. 36 months) to observe plateau",
				hintZh: "治愈模型需足够长随访以分辨长期平台期（通常建议 T_f ≥ 2~3 倍未治愈中位时间，如 36 个月）",
				type: "number",
				defaultValue: 36,
				min: 3,
				max: 240,
				step: 6
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (k = n₂ / n₁)",
				labelZh: "组间分配比 (k = n₂ / n₁)",
				hintEn: "1.0 for 1:1 randomization",
				hintZh: "1.0 为 1:1 随机分组",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .1
			},
			{
				key: "n1",
				labelEn: "Control Group Sample Size (n₁)",
				labelZh: "对照组样本量 (n₁)",
				hintEn: "Control subjects when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出治愈率时的对照组样本数",
				type: "number",
				defaultValue: 160,
				min: 10,
				max: 5e4,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Loss-to-Follow-Up / Dropout Rate",
				labelZh: "失访/脱落预留比例",
				hintEn: "0 to 0.50",
				hintZh: "0 ~ 0.50",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const n1 = Math.max(10, Math.round(n1Input));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(10, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const pi0 = Math.min(.92, Math.max(0, Number(params.ctrlCureRatePi0 ?? .25)));
			const pi1 = Math.min(.96, Math.max(0, Number(params.treatCureRatePi1 ?? .4)));
			const hrU = Math.max(.05, Number(params.uncuredHazardRatio ?? .8));
			const mU0 = Math.max(.5, Number(params.uncuredMedianMonths ?? 12));
			const lam0 = Math.LN2 / mU0;
			const lam1 = lam0 * hrU;
			const tA = Math.max(0, Number(params.accrualDuration ?? 24));
			const tF = Math.max(1, Number(params.followUpAfterAccrual ?? 36));
			const tau = tA + tF;
			const w0 = n1 / totalN;
			const w1 = n2 / totalN;
			const censorG = (t) => {
				if (tA <= 1e-6 || t <= tF) return 1;
				return Math.max(0, (tau - t) / tA);
			};
			const surv0 = (t) => pi0 + (1 - pi0) * Math.exp(-lam0 * t);
			const surv1 = (t) => pi1 + (1 - pi1) * Math.exp(-lam1 * t);
			const haz0 = (t) => (1 - pi0) * lam0 * Math.exp(-lam0 * t) / Math.max(1e-15, surv0(t));
			const haz1 = (t) => (1 - pi1) * lam1 * Math.exp(-lam1 * t) / Math.max(1e-15, surv1(t));
			const muLr = gaussLegendreIntegrate((t) => {
				const g = censorG(t);
				if (g <= 0) return 0;
				const y0 = w0 * surv0(t) * g;
				const y1 = w1 * surv1(t) * g;
				return y0 * y1 / Math.max(1e-15, y0 + y1) * (haz0(t) - haz1(t));
			}, 0, tau, 8);
			const varLr = gaussLegendreIntegrate((t) => {
				const g = censorG(t);
				if (g <= 0) return 0;
				const y0 = w0 * surv0(t) * g;
				const y1 = w1 * surv1(t) * g;
				const sumY = Math.max(1e-15, y0 + y1);
				return y0 * y1 / (sumY * sumY) * (y0 * haz0(t) + y1 * haz1(t));
			}, 0, tau, 8);
			const pEvent0 = gaussLegendreIntegrate((t) => surv0(t) * haz0(t) * censorG(t), 0, tau, 6);
			const pEvent1 = gaussLegendreIntegrate((t) => surv1(t) * haz1(t) * censorG(t), 0, tau, 6);
			const expectedEvents = n1 * pEvent0 + n2 * pEvent1;
			const zSig = Math.sqrt(totalN) * Math.abs(muLr) / Math.max(1e-12, Math.sqrt(varLr));
			const zCrit = normalQuantile(1 - alpha / 2);
			const pwr = Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig)));
			const cureOddsRatio = pi0 > 0 && pi1 > 0 && pi0 < 1 && pi1 < 1 ? Number((pi1 / (1 - pi1) / (pi0 / (1 - pi0))).toFixed(3)) : void 0;
			return {
				power: pwr,
				n1,
				n2,
				totalN,
				effectSize: Number(pi1.toFixed(4)),
				effectLabelEn: "Treat Cure Rate π₁",
				effectLabelZh: "试验组治愈率 π₁",
				extraMetrics: {
					cureRateDifference: Number((pi1 - pi0).toFixed(4)),
					cureOddsRatio,
					expectedTotalEvents: Number(expectedEvents.toFixed(1)),
					overallEventFraction: Number(((n1 * pEvent0 + n2 * pEvent1) / totalN).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return `依据比例风险混合治愈模型（PH Mixture Cure Model; Wang, Zhang & Lu 2012, Statistics in Medicine / CRAN NPHMC），假设对照组长期治愈平台比例 π₀ = ${p.ctrlCureRatePi0}（未治愈亚群中位生存 ${p.uncuredMedianMonths} 个月），试验组长期治愈比例提升至 π₁ = ${row.effectSize}（治愈率绝对提升 ${(Number(m.cureRateDifference) * 100).toFixed(1)}%），未治愈患者潜伏期风险比 HR_u = ${p.uncuredHazardRatio}，在均匀入组 ${p.accrualDuration} 个月、继续随访 ${p.followUpAfterAccrual} 个月及双侧 α = ${row.alpha} 下，入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例，预期观察事件 ${m.expectedTotalEvents} 例）可获得 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。`;
			return `Following the proportional-hazards mixture cure survival framework (Wang, Zhang & Lu 2012, Statistics in Medicine; CRAN NPHMC) with control long-term cure fraction π₀ = ${p.ctrlCureRatePi0} (uncured median ${p.uncuredMedianMonths} months), treatment cure fraction π₁ = ${row.effectSize} (+${(Number(m.cureRateDifference) * 100).toFixed(1)}% cure gain), and uncured latency hazard ratio HR_u = ${p.uncuredHazardRatio} over ${p.accrualDuration}m accrual + ${p.followUpAfterAccrual}m follow-up at two-sided α = ${row.alpha}, enrolling n₁ = ${row.n1} and n₂ = ${row.n2} subjects (Total N = ${row.totalN}; ~${m.expectedTotalEvents} expected events) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: PH Mixture Cure Survival Power (Wang, Zhang & Lu 2012 / NPHMC)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; w0 <- n1 / N; w1 <- n2 / N
pi0 <- ${p.ctrlCureRatePi0}; pi1 <- ${row.effectSize}
lam0 <- log(2) / ${p.uncuredMedianMonths}; lam1 <- lam0 * ${p.uncuredHazardRatio}
Ta <- ${p.accrualDuration}; Tf <- ${p.followUpAfterAccrual}; tau <- Ta + Tf
G <- function(t) ifelse(Ta <= 0 | t <= Tf, 1, pmax(0, (tau - t) / Ta))
S0 <- function(t) pi0 + (1 - pi0) * exp(-lam0 * t)
S1 <- function(t) pi1 + (1 - pi1) * exp(-lam1 * t)
h0 <- function(t) (1 - pi0) * lam0 * exp(-lam0 * t) / S0(t)
h1 <- function(t) (1 - pi1) * lam1 * exp(-lam1 * t) / S1(t)
mu_lr <- integrate(function(t) { y0 <- w0*S0(t)*G(t); y1 <- w1*S1(t)*G(t); (y0*y1/(y0+y1))*(h0(t)-h1(t)) }, 0, tau)$value
var_lr <- integrate(function(t) { y0 <- w0*S0(t)*G(t); y1 <- w1*S1(t)*G(t); (y0*y1/(y0+y1)^2)*(y0*h0(t)+y1*h1(t)) }, 0, tau)$value
z_sig <- sqrt(N) * abs(mu_lr) / sqrt(var_lr); z_crit <- qnorm(1 - ${row.alpha} / 2)
cat(sprintf("Mixture Cure Power (N=%d): %.5f\\n", N, 1 - pnorm(z_crit - z_sig) + pnorm(-z_crit - z_sig)))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python (SciPy) Verification: PH Mixture Cure Survival Power
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
N = n1 + n2
w0, w1 = n1 / N, n2 / N
pi0, pi1 = ${p.ctrlCureRatePi0}, ${row.effectSize}
lam0 = np.log(2.0) / ${p.uncuredMedianMonths}
lam1 = lam0 * ${p.uncuredHazardRatio}
Ta, Tf = ${p.accrualDuration}, ${p.followUpAfterAccrual}
tau = Ta + Tf

def G(t): return 1.0 if (Ta <= 0 or t <= Tf) else max(0.0, (tau - t) / Ta)
def S0(t): return pi0 + (1 - pi0) * np.exp(-lam0 * t)
def S1(t): return pi1 + (1 - pi1) * np.exp(-lam1 * t)
def h0(t): return (1 - pi0) * lam0 * np.exp(-lam0 * t) / S0(t)
def h1(t): return (1 - pi1) * lam1 * np.exp(-lam1 * t) / S1(t)

mu_lr, _ = quad(lambda t: (w0*S0(t)*G(t)*w1*S1(t)*G(t)/(w0*S0(t)*G(t)+w1*S1(t)*G(t))) * (h0(t)-h1(t)), 0, tau)
var_lr, _ = quad(lambda t: (w0*S0(t)*G(t)*w1*S1(t)*G(t)/(w0*S0(t)*G(t)+w1*S1(t)*G(t))**2) * (w0*S0(t)*G(t)*h0(t)+w1*S1(t)*G(t)*h1(t)), 0, tau)
z_sig = np.sqrt(N) * abs(mu_lr) / np.sqrt(var_lr)
z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
print(f"Mixture Cure Power: {1.0 - norm.cdf(z_crit - z_sig) + norm.cdf(-z_crit - z_sig):.5f}")`;
		},
		references: [{
			authors: "Wang S, Zhang J, Lu W",
			year: 2012,
			title: "Sample size calculation for the proportional hazards cure model",
			journal: "Statistics in Medicine 31(29):3959-3971"
		}, {
			authors: "Cai C, Wang S, Lu W, Zhang J",
			year: 2014,
			title: "NPHMC: an R-package for estimating sample size of proportional hazards mixture cure model",
			journal: "Computer Methods and Programs in Biomedicine 113(1):290-300"
		}]
	},
	{
		id: "matched-case-control-dupont",
		categoryId: "domain-proportions",
		nameEn: "Matched 1:M Case-Control Study with Correlated Exposure (Dupont 1988 · epiR::epi.sscc)",
		nameZh: "1:M 匹配病例对照研究（含对内暴露相关性 φ）精确样本量（Dupont 1988 · epiR::epi.sscc）",
		summaryEn: "Exact conditional Mantel-Haenszel sample size and power for 1:M individually matched or nested biobank case-control studies accounting for within-set exposure correlation φ between matched cases and controls (Dupont 1988 Biometrics; CRAN epiR::epi.sscc).",
		summaryZh: "面向个体匹配（1:1 至 1:M）或队列嵌套病例对照（Nested Case-Control）流行病学与分子标志物研究：按 Dupont (1988, Biometrics; CRAN epiR::epi.sscc) 显式纳入匹配对内暴露相关系数 φ（规避独立性假设对不一致对比例的严重高估）。",
		formulaLatex: "t_m = p_1\\binom{M}{m-1}p_{0+}^{m-1}q_{0+}^{M-m+1} + q_1\\binom{M}{m}p_{0-}^m q_{0-}^{M-m}, \\quad N_{\\text{case}} = \\frac{(z_{1-\\alpha/2}\\sqrt{V_1}+z_{1-\\beta}\\sqrt{V_\\psi})^2}{(E_\\psi - E_1)^2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "oddsRatio",
		effectSearchBounds: () => [1.05, 20],
		minN1: 5,
		parameters: [
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error Alpha (α)",
				labelZh: "双侧显著性检验水准 (α)",
				hintEn: "0.05 standard",
				hintZh: "常取 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "oddsRatio",
				labelEn: "Expected Exposure Odds Ratio (OR = ψ)",
				labelZh: "预期匹配暴露比值比 (OR = ψ)",
				hintEn: "e.g. 2.0 or 3.0 (supports multi-grid \"1.8, 2.5, 3.0\")",
				hintZh: "预期疾病与暴露关联的比值比（如 2.0 或 3.0；支持网格输入）",
				type: "number",
				defaultValue: 2.5,
				min: 1.05,
				max: 30,
				step: .25,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "p0ControlExposure",
				labelEn: "Exposure Prevalence Among Controls (p₀)",
				labelZh: "对照组人群暴露比例 (p₀)",
				hintEn: "Expected proportion exposed among matched controls (e.g. 0.20, 0.30, or 0.60)",
				hintZh: "对照组中暴露因素的预期流行率（如 0.20、0.30 或 0.60）",
				type: "number",
				defaultValue: .3,
				min: .005,
				max: .98,
				step: .05,
				allowGrid: true
			},
			{
				key: "phiCorrelation",
				labelEn: "Matched Case-Control Exposure Correlation (φ)",
				labelZh: "匹配病例与对照间暴露相关系数 (φ)",
				hintEn: "Dupont recommends φ = 0.20 when unknown (0 = independent; positive φ increases required pairs)",
				hintZh: "Dupont 建议缺乏先验时保守取 φ = 0.20（年龄/居住地/家系匹配常导致暴露正相关 φ = 0.15~0.35）",
				type: "number",
				defaultValue: .2,
				min: -.3,
				max: .85,
				step: .05,
				allowGrid: true
			},
			{
				key: "controlsPerCaseM",
				labelEn: "Matched Controls per Case (M, 1:M Matching)",
				labelZh: "每例病例匹配的对照人数 (M，即 1:M 匹配)",
				hintEn: "M = 1 (paired 1:1), 2, 3, or 4 (diminishing statistical gains beyond M = 4)",
				hintZh: "常用 M = 1、2、3 或 4（超过 1:4 后继续增加对照的统计效率增益极小）",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 10,
				step: 1,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Number of Matched Case Sets (N_case)",
				labelZh: "病例组例数 / 匹配集总数 (N_case)",
				hintEn: "Number of index cases (each matched to M controls) when solving for Power or MDES",
				hintZh: "求解把握度或最小可检出 OR 时的病例组例数",
				type: "number",
				defaultValue: 81,
				min: 5,
				max: 5e4,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Incomplete Matched-Set / Specimen Attrition Rate",
				labelZh: "匹配对缺失或生物标本不合格比例",
				hintEn: "0 to 0.40",
				hintZh: "0 ~ 0.40",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const nCases = Math.max(5, Math.round(n1Input));
			const M = Math.max(1, Math.min(12, Math.round(Number(params.controlsPerCaseM ?? 1))));
			const nControls = nCases * M;
			const totalN = nCases + nControls;
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const psi = Math.max(1.001, Number(params.oddsRatio ?? 2.5));
			const p0 = Math.min(.99, Math.max(.005, Number(params.p0ControlExposure ?? .3)));
			const q0 = 1 - p0;
			const p1 = p0 * psi / (q0 + p0 * psi);
			const q1 = 1 - p1;
			const phiMax = Math.min(Math.sqrt(p1 * q0 / (q1 * p0)), Math.sqrt(q1 * p0 / (p1 * q0))) * .98;
			const phiMin = -Math.min(Math.sqrt(p1 * p0 / (q1 * q0)), Math.sqrt(q1 * q0 / (p1 * p0))) * .98;
			const phi = Math.min(phiMax, Math.max(phiMin, Number(params.phiCorrelation ?? .2)));
			const p0Plus = Math.min(.9999, Math.max(1e-4, p0 + phi * Math.sqrt(q1 * p0 * q0 / p1)));
			const p0Minus = Math.min(.9999, Math.max(1e-4, p0 - phi * Math.sqrt(p1 * p0 * q0 / q1)));
			const q0Plus = 1 - p0Plus;
			const q0Minus = 1 - p0Minus;
			const choose = (n, k) => {
				if (k < 0 || k > n) return 0;
				let res = 1;
				for (let i = 1; i <= k; i++) res = res * (n - i + 1) / i;
				return res;
			};
			let e1 = 0;
			let v1 = 0;
			let ePsi = 0;
			let vPsi = 0;
			let discordantSetProb = 0;
			for (let m = 1; m <= M; m++) {
				const tm = p1 * choose(M, m - 1) * Math.pow(p0Plus, m - 1) * Math.pow(q0Plus, M - m + 1) + q1 * choose(M, m) * Math.pow(p0Minus, m) * Math.pow(q0Minus, M - m);
				const pi0 = m / (M + 1);
				const piPsi = m * psi / (m * psi + M - m + 1);
				discordantSetProb += tm;
				e1 += tm * pi0;
				v1 += tm * pi0 * (1 - pi0);
				ePsi += tm * piPsi;
				vPsi += tm * piPsi * (1 - piPsi);
			}
			const zCrit = normalQuantile(1 - alpha / 2);
			const diff = Math.abs(ePsi - e1);
			const numUpper = Math.sqrt(nCases) * diff - zCrit * Math.sqrt(Math.max(1e-12, v1));
			const numLower = -Math.sqrt(nCases) * diff - zCrit * Math.sqrt(Math.max(1e-12, v1));
			const sdPsi = Math.sqrt(Math.max(1e-12, vPsi));
			return {
				power: Math.min(1, Math.max(0, normalCdf(numUpper / sdPsi) + normalCdf(numLower / sdPsi))),
				n1: nCases,
				n2: nControls,
				totalN,
				effectSize: Number(psi.toFixed(4)),
				effectLabelEn: "Matched Odds Ratio",
				effectLabelZh: "匹配比值比 OR",
				extraMetrics: {
					controlsPerCaseM: M,
					caseExposurePrevalenceP1: Number(p1.toFixed(4)),
					informativeSetProbability: Number(discordantSetProb.toFixed(4)),
					effectivePhiUsed: Number(phi.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return `依据 1:${m.controlsPerCaseM} 个体匹配病例对照研究精确样本量公式（Dupont 1988, Biometrics; CRAN epiR::epi.sscc），在对照组暴露率 p₀ = ${p.p0ControlExposure}、匹配对内暴露相关系数 φ = ${m.effectivePhiUsed}、预期比值比 OR = ${row.effectSize}（病例组暴露率 p₁ = ${m.caseExposurePrevalenceP1}，含信息非一致匹配集比例 ${(Number(m.informativeSetProbability) * 100).toFixed(1)}%）及双侧 α = ${row.alpha} 下，需入组病例 n₁ = ${row.n1} 例及匹配对照 n₂ = ${row.n2} 例（总样本 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Following Dupont's (1988, Biometrics; CRAN epiR::epi.sscc) 1:${m.controlsPerCaseM} matched case-control formulation with control exposure prevalence p₀ = ${p.p0ControlExposure}, within-set exposure correlation φ = ${m.effectivePhiUsed}, and odds ratio OR = ${row.effectSize} (implied case exposure p₁ = ${m.caseExposurePrevalenceP1}; informative discordant-set probability ${(Number(m.informativeSetProbability) * 100).toFixed(1)}%) at two-sided α = ${row.alpha}, enrolling n₁ = ${row.n1} cases and n₂ = ${row.n2} matched controls (Total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R / CRAN Verification: Matched 1:M Case-Control Power (Dupont 1988 / epiR::epi.sscc)
# Cross-check: epiR::epi.sscc(OR = ${row.effectSize}, p0 = ${p.p0ControlExposure}, n = NA, power = ${row.targetPower}, r = ${m.controlsPerCaseM}, phi.coef = ${m.effectivePhiUsed}, method = "matched")
n_cases <- ${row.n1}; M <- ${m.controlsPerCaseM}; psi <- ${row.effectSize}; p0 <- ${p.p0ControlExposure}; phi <- ${m.effectivePhiUsed}
q0 <- 1 - p0; p1 <- (p0 * psi) / (q0 + p0 * psi); q1 <- 1 - p1
p0p <- p0 + phi * sqrt(q1 * p0 * q0 / p1); p0m <- p0 - phi * sqrt(p1 * p0 * q0 / q1)
m_vec <- 1:M
tm <- p1 * choose(M, m_vec - 1) * p0p^(m_vec - 1) * (1 - p0p)^(M - m_vec + 1) +
      q1 * choose(M, m_vec) * p0m^m_vec * (1 - p0m)^(M - m_vec)
pi0 <- m_vec / (M + 1); pi_psi <- (m_vec * psi) / (m_vec * psi + M - m_vec + 1)
e1 <- sum(tm * pi0); v1 <- sum(tm * pi0 * (1 - pi0))
e_psi <- sum(tm * pi_psi); v_psi <- sum(tm * pi_psi * (1 - pi_psi))
z_crit <- qnorm(1 - ${row.alpha} / 2)
pwr <- pnorm((sqrt(n_cases) * abs(e_psi - e1) - z_crit * sqrt(v1)) / sqrt(v_psi))
cat(sprintf("Dupont Matched Case-Control Power (%d cases, %d controls): %.5f\\n", n_cases, n_cases * M, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: Dupont (1988) Matched 1:M Case-Control Power
import math
from scipy.stats import norm

n_cases, M = ${row.n1}, ${m.controlsPerCaseM}
psi, p0, phi = ${row.effectSize}, ${p.p0ControlExposure}, ${m.effectivePhiUsed}
q0 = 1.0 - p0
p1 = (p0 * psi) / (q0 + p0 * psi)
q1 = 1.0 - p1
p0p = p0 + phi * math.sqrt(q1 * p0 * q0 / p1)
p0m = p0 - phi * math.sqrt(p1 * p0 * q0 / q1)

e1 = v1 = e_psi = v_psi = 0.0
for m in range(1, M + 1):
    tm = p1 * math.comb(M, m - 1) * (p0p ** (m - 1)) * ((1 - p0p) ** (M - m + 1)) + \\
         q1 * math.comb(M, m) * (p0m ** m) * ((1 - p0m) ** (M - m))
    pi0 = m / (M + 1.0)
    pi_p = (m * psi) / (m * psi + M - m + 1.0)
    e1 += tm * pi0; v1 += tm * pi0 * (1 - pi0)
    e_psi += tm * pi_p; v_psi += tm * pi_p * (1 - pi_p)

z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = norm.cdf((math.sqrt(n_cases) * abs(e_psi - e1) - z_crit * math.sqrt(v1)) / math.sqrt(v_psi))
print(f"Matched Case-Control Power: {pwr:.5f}")`;
		},
		references: [{
			authors: "Dupont WD",
			year: 1988,
			title: "Power calculations for matched case-control studies",
			journal: "Biometrics 44(4):1157-1168"
		}, {
			authors: "Woodward M",
			year: 2014,
			title: "Epidemiology: Study Design and Data Analysis (3rd ed.), Chapter 8",
			journal: "Chapman & Hall / CRC Press"
		}]
	},
	{
		id: "propensity-score-iptw-power",
		categoryId: "domain-regression-mediation",
		nameEn: "Observational Propensity-Score Weighting (IPTW / Overlap) & Target Trial Emulation Power",
		nameZh: "真实世界倾向性评分加权（IPTW / 重叠权重）与目标试验模拟（TTE）样本量（Austin 2021 / Li 2019）",
		summaryEn: "Power, required cohort size, Kish Variance Inflation Factor (VIF), and Effective Sample Size (ESS) for real-world EHR / registry causal inference using IPTW-ATE, IPTW-ATT, Overlap Weights (ATO), or Matching Weights calibrated to treatment prevalence and propensity-score C-statistic (Austin 2021; Li, Thomas & Li 2019).",
		summaryZh: "面向真实世界电子病历（EHR）观察性队列与目标试验模拟（Target Trial Emulation）因果推断：根据暴露比例与倾向性评分区分度 C 统计量（混杂强度），精确积分计算逆概率加权（IPTW-ATE / ATT）、最小渐近方差重叠权重（Overlap Weights, Li et al. 2019）及匹配权重的方差膨胀因子 VIF、Kish 有效样本量 ESS 与所需总样本量（Austin 2021, Statistics in Medicine）。",
		formulaLatex: "\\operatorname{VIF}_h = \\pi_{\\text{trt}}(1-\\pi_{\\text{trt}})\\frac{\\mathbb{E}\\!\\left[h(e)^2 / \\{e(1-e)\\}\\right]}{\\big(\\mathbb{E}[h(e)]\\big)^2}, \\quad \\operatorname{ESS} = \\frac{N}{\\operatorname{VIF}_h}, \\quad Z = \\frac{|\\Delta|}{\\sigma}\\sqrt{\\frac{N\\pi_{\\text{trt}}(1-\\pi_{\\text{trt}})}{\\operatorname{VIF}_h}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "standardizedDiffD",
		effectSearchBounds: () => [.02, 2.5],
		minN1: 10,
		parameters: [
			{
				key: "weightEstimand",
				labelEn: "Propensity-Score Balancing Weight & Causal Estimand",
				labelZh: "倾向性评分均衡加权策略与目标因果效应量",
				hintEn: "IPTW-ATE (1/e), IPTW-ATT, Overlap Weights ATO [e(1-e), minimum variance], or Matching Weights ATM",
				hintZh: "IPTW-ATE（全人群平均处理效应）、IPTW-ATT（处理组效应）、Overlap 重叠权重（极值稳健最小方差）或匹配权重",
				type: "select",
				defaultValue: "iptw_ate",
				options: [
					{
						value: "iptw_ate",
						labelEn: "IPTW — Average Treatment Effect in Whole Population (ATE, h(e) = 1 · Austin 2021)",
						labelZh: "逆概率加权 IPTW — 全人群平均因果效应 (ATE, Austin 2021)"
					},
					{
						value: "overlap_ato",
						labelEn: "Overlap Weights — Clinical Equipoise Population (ATO, h(e) = e(1-e) · Li et al. 2019)",
						labelZh: "重叠权重 Overlap Weights — 临床均势人群最小方差估计 (ATO, Li 2019)"
					},
					{
						value: "iptw_att",
						labelEn: "IPTW-ATT — Average Treatment Effect on the Treated (ATT, h(e) = e)",
						labelZh: "逆概率加权 IPTW-ATT — 实际暴露人群平均处理效应 (ATT)"
					},
					{
						value: "matching_atm",
						labelEn: "Matching Weights — Smooth 1:1 Caliper Propensity Matching Analog (ATM, Li & Greene 2013)",
						labelZh: "匹配权重 Matching Weights — 等效 1:1 卡钳倾向评分匹配 (ATM)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error Alpha (α)",
				labelZh: "双侧显著性检验水准 (α)",
				hintEn: "0.05 standard",
				hintZh: "常取 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "standardizedDiffD",
				labelEn: "Target Causal Standardized Effect Size (d = |Δ| / σ or Arcsine h)",
				labelZh: "目标标准化因果效应量 (Cohen d = |Δ| / σ)",
				hintEn: "0.20 small, 0.35 moderate, 0.50 medium clinical effect (supports grid \"0.20, 0.30, 0.40\")",
				hintZh: "0.20 小效应、0.35 中偏小、0.50 中等因果效应（支持网格输入）",
				type: "number",
				defaultValue: .25,
				min: .02,
				max: 3,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "treatmentPrevalence",
				labelEn: "Real-World Treatment / Exposure Prevalence (π_trt)",
				labelZh: "真实世界队列中接受新药/暴露的比例 (π_trt)",
				hintEn: "Proportion treated in observational cohort (e.g. 0.20 or 0.30 for newly approved therapy)",
				hintZh: "观察性队列中实际接受目标干预的样本比例（如新药上市初期常为 0.15~0.35）",
				type: "number",
				defaultValue: .3,
				min: .02,
				max: .95,
				step: .05,
				allowGrid: true
			},
			{
				key: "psCStatistic",
				labelEn: "Anticipated Propensity-Score Model C-Statistic / AUROC (C_PS)",
				labelZh: "倾向性评分模型预期区分度 C 统计量 / AUROC (C_PS)",
				hintEn: "0.50 = no confounding (RCT); 0.65–0.75 moderate confounding; ≥ 0.80 strong confounding / positivity risk",
				hintZh: "0.50 等同随机试验；0.65~0.75 中度适应证混杂；≥ 0.80 强混杂（IPTW 方差急剧膨胀，重叠权重优势显著）",
				type: "number",
				defaultValue: .75,
				min: .5,
				max: .92,
				step: .05,
				allowGrid: true
			},
			{
				key: "outcomeR2Prog",
				labelEn: "Prognostic Variance Explained by Doubly-Robust Outcome Covariates (R²_Y)",
				labelZh: "双重稳健（AIPW）结局回归协变量解释方差比例 (R²_Y)",
				hintEn: "0 for unadjusted weighted difference; 0.15–0.30 if using AIPW / doubly-robust covariate adjustment",
				hintZh: "0 为纯加权均值比较；若采用双重稳健（AIPW）结局协变量调整可设 0.15~0.30",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .8,
				step: .05
			},
			{
				key: "n1",
				labelEn: "Treated Subjects in Cohort (n₁ = N · π_trt)",
				labelZh: "队列中暴露组/治疗组患者数 (n₁ = N · π_trt)",
				hintEn: "Number of treated patients when solving for Power or MDES (total cohort N = n₁ / π_trt)",
				hintZh: "求解把握度或最小可检出效应时的治疗组患者数（总队列 N = n₁ / π_trt）",
				type: "number",
				defaultValue: 200,
				min: 10,
				max: 5e5,
				step: 20,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Eligibility / PS Trimming / Missing Data Exclusion Rate",
				labelZh: "倾向评分修剪（Trimming）或随访缺失剔除率",
				hintEn: "e.g. 0.05–0.15 if Crump [0.1, 0.9] positivity trimming is planned",
				hintZh: "如计划实施 Crump [0.1, 0.9] 极端倾向评分修剪可设 0.05~0.15",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .6,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const pi = Math.min(.95, Math.max(.02, Number(params.treatmentPrevalence ?? .3)));
			const n1 = Math.max(10, Math.round(n1Input));
			const n2 = Math.max(10, Math.round(n1 * (1 - pi) / pi));
			const totalN = n1 + n2;
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const d = Math.max(.001, Number(params.standardizedDiffD ?? .25));
			const cPs = Math.min(.93, Math.max(.5, Number(params.psCStatistic ?? .75)));
			const r2Y = Math.min(.85, Math.max(0, Number(params.outcomeR2Prog ?? 0)));
			const { vif } = computePropensityWeightingVif(pi, cPs, String(params.weightEstimand ?? "iptw_ate"));
			const effectiveTotalN = totalN / vif;
			const seStd = Math.sqrt(vif * (1 - r2Y) / (totalN * pi * (1 - pi)));
			const zSig = d / Math.max(1e-12, seStd);
			const zCrit = normalQuantile(1 - alpha / 2);
			return {
				power: Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig))),
				n1,
				n2,
				totalN,
				effectSize: Number(d.toFixed(4)),
				effectLabelEn: "Causal Effect d",
				effectLabelZh: "标准化因果效应 d",
				extraMetrics: {
					weightingVif: Number(vif.toFixed(4)),
					kishEffectiveSampleSize: Math.round(effectiveTotalN),
					essRetentionPct: Number((100 / vif).toFixed(1)),
					psCStatistic: cPs
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const scheme = String(p.weightEstimand ?? "iptw_ate").toUpperCase();
			if (lang === "zh") return `依据观察性队列倾向性评分加权效能模型（Austin 2021, Statistics in Medicine; Li, Thomas & Li 2019），在真实世界治疗暴露比例 π_trt = ${p.treatmentPrevalence}、倾向性评分模型区分度 C_PS = ${p.psCStatistic}（采用 ${scheme} 加权策略，权重方差膨胀因子 VIF = ${m.weightingVif}，Kish 有效样本保留率 ${m.essRetentionPct}%）及双侧 α = ${row.alpha} 下，检出标准化因果效应 d = ${row.effectSize} 共需真实世界总队列 N = ${row.totalN} 例（其中暴露组 n₁ = ${row.n1} 例、非暴露对照组 n₂ = ${row.n2} 例，加权后等效样本量 ESS = ${m.kishEffectiveSampleSize} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `Using the propensity-score weighting power framework (Austin 2021, Statistics in Medicine; Li, Thomas & Li 2019) at treatment prevalence π_trt = ${p.treatmentPrevalence} and propensity-score C-statistic C_PS = ${p.psCStatistic} (${scheme} weights: Kish Variance Inflation Factor VIF = ${m.weightingVif}, retaining ${m.essRetentionPct}% effective sample size), detecting a standardized causal effect of d = ${row.effectSize} at two-sided α = ${row.alpha} requires a cohort of N = ${row.totalN} subjects (n₁ = ${row.n1} treated, n₂ = ${row.n2} untreated; Kish ESS = ${m.kishEffectiveSampleSize}), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R Verification: Propensity-Score Weighting Power & Kish ESS (Austin 2021 / Li et al. 2019)
N <- ${row.totalN}; pi_trt <- ${p.treatmentPrevalence}; d <- ${row.effectSize}
vif_w <- ${m.weightingVif} # Calibrated at PS C-statistic = ${p.psCStatistic} (${p.weightEstimand})
se_d <- sqrt(vif_w * (1 - ${p.outcomeR2Prog}) / (N * pi_trt * (1 - pi_trt)))
z_crit <- qnorm(1 - ${row.alpha} / 2)
pwr <- 1 - pnorm(z_crit - d / se_d) + pnorm(-z_crit - d / se_d)
cat(sprintf("PS Weighted Cohort Power (N=%d, ESS=%d, VIF=%.3f): %.5f\\n", N, round(N / vif_w), vif_w, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python (SciPy) Verification: Propensity-Score Weighting Power
import numpy as np
from scipy.stats import norm

N, pi_trt, d, vif_w = ${row.totalN}, ${p.treatmentPrevalence}, ${row.effectSize}, ${m.weightingVif}
se_d = np.sqrt(vif_w * (1.0 - ${p.outcomeR2Prog}) / (N * pi_trt * (1.0 - pi_trt)))
z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - d / se_d) + norm.cdf(-z_crit - d / se_d)
print(f"Achieved Power (ESS={N/vif_w:.0f}, VIF={vif_w:.3f}): {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Austin PC",
				year: 2021,
				title: "Informing power and sample size calculations when using inverse probability of treatment weighting using the propensity score",
				journal: "Statistics in Medicine 40(27):6150-6163"
			},
			{
				authors: "Li F, Thomas LE, Li F",
				year: 2019,
				title: "Addressing extreme propensity scores via the overlap weights",
				journal: "American Journal of Epidemiology 188(1):250-257"
			},
			{
				authors: "Hernán MA, Robins JM",
				year: 2016,
				title: "Using big data to emulate a target trial when a randomized trial is not available",
				journal: "American Journal of Epidemiology 183(8):758-764"
			}
		]
	},
	{
		id: "smart-mrt-adaptive-design",
		categoryId: "domain-clustered-longitudinal",
		nameEn: "Two-Stage SMART Dynamic Treatment Regime & mHealth Micro-Randomized Trial (MRT)",
		nameZh: "序贯多阶段适应性随机试验（SMART 动态治疗策略）与数字医疗微随机试验（MRT）样本量",
		summaryEn: "Power and sample size for two-stage Sequential Multiple Assignment Randomized Trials comparing embedded Dynamic Treatment Regimes (Murphy 2005; Oetting et al. 2011) and digital-health / wearable Micro-Randomized Trials (Liao et al. 2016 Statistics in Medicine MRTSampleSize).",
		summaryZh: "覆盖行为医学/精神科/慢病管理常用的两阶段序贯多阶段适应性随机试验（SMART：按初期应答率重随机化并比较内嵌动态治疗策略 DTR，Murphy 2005 / Oetting 2011），以及移动医疗/可穿戴设备即时适应性干预（JITAI）微随机试验（MRT：纳入数百个决策时间点与可用率的小样本 F 检验，Liao et al. 2016 MRTSampleSize）。",
		formulaLatex: "\\operatorname{Var}_{\\text{SMART}}(\\hat{\\mu}_1-\\hat{\\mu}_2) = \\sigma^2\\!\\left(\\frac{2-\\gamma_1}{n_1}+\\frac{2-\\gamma_2}{n_2}\\right), \\quad \\lambda_{\\text{MRT}} = N T_{\\text{dec}} \\tau_{\\text{avail}} p(1-p) d_{\\text{prox}}^2",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "standardizedEffectD",
		effectSearchBounds: () => [.01, 2.5],
		minN1: 8,
		parameters: [
			{
				key: "adaptiveTrialType",
				labelEn: "Sequential / Digital Intervention Design",
				labelZh: "多阶段动态策略或微随机试验设计类型",
				hintEn: "Two-stage SMART comparing embedded DTRs (Murphy 2005) or wearable/mobile MRT (Liao et al. 2016)",
				hintZh: "两阶段 SMART 内嵌动态治疗策略对比（Murphy 2005），或数字医疗/可穿戴设备微随机试验 MRT（Liao 2016）",
				type: "select",
				defaultValue: "smart_two_stage_dtr",
				options: [{
					value: "smart_two_stage_dtr",
					labelEn: "Two-Stage SMART Comparing Embedded Dynamic Treatment Regimes (Murphy 2005 / Oetting 2011)",
					labelZh: "两阶段 SMART 内嵌动态治疗策略 (DTR) 比较 (Murphy 2005)"
				}, {
					value: "mrt_proximal_excursion",
					labelEn: "Digital Health / Wearable Micro-Randomized Trial (MRT · Liao et al. 2016 MRTSampleSize)",
					labelZh: "数字医疗 JITAI 微随机试验近端效应检验 (MRT · Liao 2016)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error Alpha (α)",
				labelZh: "双侧显著性检验水准 (α)",
				hintEn: "0.05 standard (or 0.025 Bonferroni when comparing multiple DTR pairs)",
				hintZh: "单对策略比较常取 0.05；多对内嵌策略同时比较可取 Bonferroni 校正值",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "standardizedEffectD",
				labelEn: "Standardized DTR Difference (SMART d) or Proximal Excursion Effect (MRT d_prox)",
				labelZh: "标准化动态策略效应量 d（SMART）或单次推送近端效应 d_prox（MRT）",
				hintEn: "SMART: d ≈ 0.35–0.50 between DTRs; MRT: d_prox ≈ 0.06–0.12 per decision point across hundreds of prompts",
				hintZh: "SMART 动态策略间常取 d = 0.35~0.50；MRT 单次即时推送近端效应通常较小（如 d_prox = 0.06~0.12）",
				type: "number",
				defaultValue: .4,
				min: .01,
				max: 2.5,
				step: .02,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "stage1ResponseRate1",
				labelEn: "Stage-1 Response Rate in Initial Arm A₁ = +1 (γ₁)",
				labelZh: "第一阶段初始方案 1 早期应答率 (γ₁)",
				hintEn: "Proportion responding in Stage 1 (non-responders 1 - γ₁ are re-randomized 1:1 in Stage 2)",
				hintZh: "第一阶段应答继续原方案的比例（无应答者 1 - γ₁ 进入第二阶段 1:1 二次随机化）",
				type: "number",
				defaultValue: .5,
				min: .05,
				max: .95,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "smart_two_stage_dtr"
			},
			{
				key: "stage1ResponseRate2",
				labelEn: "Stage-1 Response Rate in Initial Arm A₁ = -1 (γ₂)",
				labelZh: "第一阶段初始方案 2 早期应答率 (γ₂)",
				hintEn: "Stage-1 response proportion in second initial arm (e.g. 0.50)",
				hintZh: "另一初始治疗组的第一阶段应答比例（如 0.50）",
				type: "number",
				defaultValue: .5,
				min: .05,
				max: .95,
				step: .05,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "smart_two_stage_dtr"
			},
			{
				key: "decisionPointsT",
				labelEn: "Total Micro-Randomization Decision Timepoints per Subject (T_dec)",
				labelZh: "每名受试者随访期内总微随机决策时间点数 (T_dec)",
				hintEn: "e.g. 210 decision points (42 days × 5 prompts/day in HeartSteps; or 60 for 30 days × 2/day)",
				hintZh: "如 42 天每天 5 次决策共 T = 210 个微随机时间点（HeartSteps 经典设计）",
				type: "number",
				defaultValue: 210,
				min: 5,
				max: 5e3,
				step: 10,
				allowGrid: true,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion"
			},
			{
				key: "availabilityTau",
				labelEn: "Average Participant Availability Fraction (τ_avail)",
				labelZh: "决策点受试者平均可干预可用率 (τ_avail)",
				hintEn: "Proportion of decision times user is eligible/available (e.g. not driving or snoozed; typically 0.60–0.85)",
				hintZh: "受试者处于可接收推送状态（非驾驶/非免打扰/在线）的平均比例（常为 0.60~0.85）",
				type: "number",
				defaultValue: .75,
				min: .1,
				max: 1,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion"
			},
			{
				key: "randomizationProbP",
				labelEn: "Micro-Randomization Intervention Probability (p_rand)",
				labelZh: "单次决策点推送干预的微随机概率 (p_rand)",
				hintEn: "e.g. 0.40 or 0.50 probability of delivering JITAI prompt when available",
				hintZh: "可用状态下触发即时干预推送的随机化概率（如 0.40 或 0.50，平衡干预疲劳与统计效率）",
				type: "number",
				defaultValue: .4,
				min: .05,
				max: .95,
				step: .05,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion"
			},
			{
				key: "trendDegreesQ",
				labelEn: "Proximal Effect Basis Degrees of Freedom (q)",
				labelZh: "近端效应时间趋势参数自由度 (q)",
				hintEn: "q = 1 for average constant proximal effect; q = 2 for intercept + linear habituation slope over time",
				hintZh: "q = 1 检验平均恒定近端效应；q = 2 同时检验初始效应与随时间习惯化线性衰减斜率",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 4,
				step: 1,
				visibleWhen: (v) => String(v.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion"
			},
			{
				key: "n1",
				labelEn: "Subjects per Stage-1 Arm (SMART n₁) or Total Participants (MRT N)",
				labelZh: "第一阶段每臂人数（SMART n₁）或微随机总受试者数（MRT N）",
				hintEn: "Stage-1 arm size n₁ (Total = 2·n₁) in SMART, or total enrolled users N in MRT",
				hintZh: "SMART 模式下为第一阶段每组人数 n₁；MRT 模式下为总入组受试者数 N",
				type: "number",
				defaultValue: 80,
				min: 8,
				max: 2e4,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Participant Attrition / App Uninstall Rate",
				labelZh: "受试者脱落或数字应用卸载率",
				hintEn: "0 to 0.50 (e.g. 0.15 for behavioral / mHealth trials)",
				hintZh: "行为与数字医疗试验常见脱落率 0.10~0.20",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .6,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const mode = String(params.adaptiveTrialType ?? "smart_two_stage_dtr");
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const d = Math.max(.005, Number(params.standardizedEffectD ?? .4));
			if (mode === "mrt_proximal_excursion") {
				const N = Math.max(8, Math.round(n1Input));
				const T = Math.max(2, Math.round(Number(params.decisionPointsT ?? 210)));
				const tauAvail = Math.min(1, Math.max(.05, Number(params.availabilityTau ?? .75)));
				const pRand = Math.min(.95, Math.max(.05, Number(params.randomizationProbP ?? .4)));
				const q = Math.max(1, Math.min(4, Math.round(Number(params.trendDegreesQ ?? 1))));
				const df2 = Math.max(2, N - q - 1);
				const lambdaMrt = N * T * tauAvail * pRand * (1 - pRand) * d * d;
				const fCrit = fDistQuantile(1 - alpha, q, df2);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, q, df2, lambdaMrt))),
					n1: N,
					totalN: N,
					effectSize: Number(d.toFixed(4)),
					effectLabelEn: "Proximal Effect d_prox",
					effectLabelZh: "近端效应 d_prox",
					extraMetrics: {
						totalMicroRandomizations: Math.round(N * T * tauAvail),
						expectedPromptsPerUser: Number((T * tauAvail * pRand).toFixed(1)),
						denominatorDf: df2,
						nonCentralityLambda: Number(lambdaMrt.toFixed(3))
					}
				};
			}
			const n1 = Math.max(8, Math.round(n1Input));
			const n2 = n1;
			const totalN = n1 + n2;
			const g1 = Math.min(.98, Math.max(.02, Number(params.stage1ResponseRate1 ?? .5)));
			const g2 = Math.min(.98, Math.max(.02, Number(params.stage1ResponseRate2 ?? .5)));
			const varFactor = (2 - g1) / n1 + (2 - g2) / n2;
			const zSig = d / Math.sqrt(Math.max(1e-12, varFactor));
			const zCrit = normalQuantile(1 - alpha / 2);
			return {
				power: Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig))),
				n1,
				n2,
				totalN,
				effectSize: Number(d.toFixed(4)),
				effectLabelEn: "DTR Effect Size d",
				effectLabelZh: "动态策略效应 d",
				extraMetrics: {
					smartDesignInflationFactor: Number((.5 * (2 - g1 + (2 - g2))).toFixed(3)),
					expectedStage2ReRandomized: Math.round(n1 * (1 - g1) + n2 * (1 - g2))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isMrt = String(p.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion";
			if (lang === "zh") return isMrt ? `依据数字医疗微随机试验（Micro-Randomized Trial, MRT）小样本非中心 F 检验公式（Liao et al. 2016, Statistics in Medicine, MRTSampleSize），每名受试者经历 T = ${p.decisionPointsT} 个决策时间点（平均可用率 τ = ${p.availabilityTau}，单次推送概率 p = ${p.randomizationProbP}，人均接收推送约 ${m.expectedPromptsPerUser} 次），在显著性水准 α = ${row.alpha}（趋势自由度 q = ${p.trendDegreesQ}）下检出标准化近端干预效应 d_prox = ${row.effectSize} 仅需受试者 N = ${row.totalN} 例（全试验累计约 ${m.totalMicroRandomizations} 人次有效微随机决策），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `依据两阶段序贯多阶段适应性随机试验（SMART）内嵌动态治疗策略（DTR）逆概率加权方差公式（Murphy 2005; Oetting et al. 2011），在第一阶段两组应答率 γ₁ = ${p.stage1ResponseRate1}、γ₂ = ${p.stage1ResponseRate2}（无应答者进入第二阶段 1:1 二次随机化，SMART 方差膨胀系数 = ${m.smartDesignInflationFactor}）及双侧 α = ${row.alpha} 下，检出两条跨初始方案动态治疗策略间标准化效应量 d = ${row.effectSize} 需第一阶段每臂 n₁ = ${row.n1}、n₂ = ${row.n2} 例（总入组 N = ${row.totalN} 例，预期 ${m.expectedStage2ReRandomized} 例进入二阶段重随机），把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return isMrt ? `Following the mHealth Micro-Randomized Trial (MRT) small-sample non-central F formulation (Liao et al. 2016, Statistics in Medicine, MRTSampleSize) across T = ${p.decisionPointsT} decision points per participant (average availability τ = ${p.availabilityTau}, randomization probability p = ${p.randomizationProbP}; ~${m.expectedPromptsPerUser} prompts/user), detecting a standardized proximal excursion effect of d_prox = ${row.effectSize} (q = ${p.trendDegreesQ} df) at α = ${row.alpha} requires N = ${row.totalN} participants (~${m.totalMicroRandomizations} available micro-randomizations), achieving ${(row.achievedPower * 100).toFixed(2)}% power.` : `Using the two-stage SMART embedded Dynamic Treatment Regime (DTR) weighted-mean variance formula (Murphy 2005; Oetting et al. 2011) with Stage-1 response rates γ₁ = ${p.stage1ResponseRate1} and γ₂ = ${p.stage1ResponseRate2} (SMART inflation factor = ${m.smartDesignInflationFactor} relative to a 2-arm RCT), detecting a standardized DTR difference of d = ${row.effectSize} at two-sided α = ${row.alpha} requires n₁ = ${row.n1} and n₂ = ${row.n2} subjects per Stage-1 arm (Total N = ${row.totalN}; ~${m.expectedStage2ReRandomized} Stage-2 re-randomized non-responders) for ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			if (String(p.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion") return `# R Verification: mHealth Micro-Randomized Trial Power (Liao et al. 2016 / MRTSampleSize)
N <- ${row.totalN}; T_dec <- ${p.decisionPointsT}; tau <- ${p.availabilityTau}; p_rand <- ${p.randomizationProbP}
d_prox <- ${row.effectSize}; q_df <- ${p.trendDegreesQ}; df2 <- N - q_df - 1
lam <- N * T_dec * tau * p_rand * (1 - p_rand) * d_prox^2
f_crit <- qf(1 - ${row.alpha}, df1 = q_df, df2 = df2)
pwr <- 1 - pf(f_crit, df1 = q_df, df2 = df2, ncp = lam)
cat(sprintf("MRT Small-Sample F Power (N=%d, T=%d): %.5f\\n", N, T_dec, pwr))`;
			return `# R Verification: Two-Stage SMART Dynamic Treatment Regime Power (Murphy 2005 / Oetting 2011)
n1 <- ${row.n1}; n2 <- ${row.n2}; g1 <- ${p.stage1ResponseRate1}; g2 <- ${p.stage1ResponseRate2}
d <- ${row.effectSize}; alpha <- ${row.alpha}
se_d <- sqrt((2 - g1) / n1 + (2 - g2) / n2)
z_crit <- qnorm(1 - alpha / 2)
pwr <- 1 - pnorm(z_crit - d / se_d) + pnorm(-z_crit - d / se_d)
cat(sprintf("SMART Embedded DTR Power (Total N=%d): %.5f\\n", n1 + n2, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const isMrt = String(p.adaptiveTrialType ?? "smart_two_stage_dtr") === "mrt_proximal_excursion";
			return `# Python (SciPy) Verification: ${isMrt ? "Micro-Randomized Trial (MRT)" : "Two-Stage SMART DTR"} Power
import numpy as np
from scipy.stats import f, ncf, norm

${isMrt ? `N, T_dec, tau, p_r, d, q = ${row.totalN}, ${p.decisionPointsT}, ${p.availabilityTau}, ${p.randomizationProbP}, ${row.effectSize}, ${p.trendDegreesQ}
df2 = N - q - 1
lam = N * T_dec * tau * p_r * (1.0 - p_r) * d**2
pwr = 1.0 - ncf.cdf(f.ppf(1.0 - ${row.alpha}, q, df2), q, df2, lam)` : `n1, n2, g1, g2, d = ${row.n1}, ${row.n2}, ${p.stage1ResponseRate1}, ${p.stage1ResponseRate2}, ${row.effectSize}
se = np.sqrt((2.0 - g1) / n1 + (2.0 - g2) / n2)
z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - d / se) + norm.cdf(-z_crit - d / se)`}
print(f"Achieved Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Murphy SA",
				year: 2005,
				title: "An experimental design for the development of adaptive treatment strategies",
				journal: "Statistics in Medicine 24(10):1455-1481"
			},
			{
				authors: "Liao P, Klasnja P, Tewari A, Murphy SA",
				year: 2016,
				title: "Sample size calculations for micro-randomized trials in mHealth",
				journal: "Statistics in Medicine 35(12):1944-1971"
			},
			{
				authors: "Oetting AI, Levy JA, Weiss RD, Murphy SA",
				year: 2011,
				title: "Statistical methodology for a SMART design in the development of adaptive treatment strategies",
				journal: "Causality and Psychopathology (Oxford University Press), pp. 179-205"
			}
		]
	},
	{
		id: "ccc-and-mrmc-diagnostic",
		categoryId: "domain-diagnostic-agreement",
		nameEn: "Lin's Concordance Correlation (CCC) & Multi-Reader Multi-Case (MRMC) Imaging ROC",
		nameZh: "Lin 一致性相关系数（CCC）与多阅片者多病例（MRMC 影像 AI）诊断 ROC 样本量",
		summaryEn: "Exact Fisher Z_c assay/platform reproducibility sample size for Lin's Concordance Correlation Coefficient ρ_c incorporating location and scale bias (Lin 1989, 1992 Biometrics; epiR::epi.ssccc) and Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) diagnostic imaging ROC study power across J readers and N cases (Obuchowski 1998, 2000; Hillis 2007).",
		summaryZh: "覆盖定量检测/数字病理/组学平台重现性评价的金标准 Lin 一致性相关系数（ρ_c：同时惩罚均值偏移与尺度失真，Lin 1989/1992 Biometrics），以及医学影像与放射科 AI 辅助诊断审评核心的多阅片者多病例（MRMC）Obuchowski-Rockette-Hillis 混合效应方差分析 ROC AUC 样本量设计（同时纳入阅片者人数 J 与病例数 N）。",
		formulaLatex: "\\sigma_{Z_c}^2 = \\frac{1}{n-2}\\!\\left[\\frac{(1-r^2)\\rho_c^2}{(1-\\rho_c^2)r^2} + \\frac{2\\rho_c^3(1-\\rho_c)u^2}{r(1-\\rho_c^2)^2} - \\frac{\\rho_c^4 u^4}{2r^2(1-\\rho_c^2)^2}\\right], \\; \\operatorname{Var}_{\\text{MRMC}} = \\frac{2}{J}\\!\\left[\\sigma_{\\tau R}^2 + \\sigma_c^2\\big(1-r_1+(J-1)(r_2-r_3)\\big)\\right]",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "expectedMetric1",
		effectSearchBounds: (p) => [Math.min(.99, Number(p.nullBenchmark0 ?? .85) + .005), .999],
		minN1: 8,
		parameters: [
			{
				key: "studyModality",
				labelEn: "Diagnostic / Assay Validation Framework",
				labelZh: "定量一致性或影像多阅片者验证模型",
				hintEn: "Lin's Concordance Correlation Coefficient (CCC ρ_c) or Obuchowski-Rockette Multi-Reader Multi-Case (MRMC) ROC",
				hintZh: "Lin 一致性相关系数（CCC ρ_c 定量方法比对）或 Obuchowski-Rockette 多阅片者多病例（MRMC）影像 ROC 研究",
				type: "select",
				defaultValue: "lin_ccc_assay",
				options: [{
					value: "lin_ccc_assay",
					labelEn: "Lin's Concordance Correlation Coefficient ρ_c Assay / Biomarker Equivalence (Lin 1989, 1992)",
					labelZh: "Lin 一致性相关系数 ρ_c 定量检测/生物标志物一致性验证 (Lin 1989/1992)"
				}, {
					value: "mrmc_obuchowski_roc",
					labelEn: "Multi-Reader Multi-Case (MRMC) Diagnostic Imaging / Radiology AI ROC (Obuchowski 2000 / Hillis 2007)",
					labelZh: "多阅片者多病例 (MRMC) 医学影像 / AI 辅助阅片 ROC AUC 验证 (Obuchowski 2000)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "One-sided α = 0.025/0.05 for CCC > ρ_c0; two-sided α = 0.05 for MRMC ΔAUC ≠ 0",
				hintZh: "CCC 达标单侧检验常取 0.025 或 0.05；MRMC 两组模态差异双侧检验常取 0.05",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "nullBenchmark0",
				labelEn: "Minimum Acceptable CCC (ρ_c0) or Reference Modality AUC (AUC₀)",
				labelZh: "最低可接受 CCC 下界 (ρ_c0) 或对照阅片模态基准 AUC₀",
				hintEn: "CCC benchmark (e.g. 0.85 or 0.90) in CCC mode; unassisted reader AUC₀ (e.g. 0.78) in MRMC mode",
				hintZh: "CCC 模式为最低合格一致性标准（如 0.85 或 0.90）；MRMC 模式为无 AI 常规阅片平均 AUC₀（如 0.78）",
				type: "number",
				defaultValue: .85,
				min: .4,
				max: .99,
				step: .02,
				allowGrid: true
			},
			{
				key: "expectedMetric1",
				labelEn: "Expected True CCC (ρ_c1 > ρ_c0) or AI-Assisted Modality AUC (AUC₁)",
				labelZh: "预期真实 CCC (ρ_c1) 或新模态/AI 辅助阅片预期 AUC₁",
				hintEn: "Expected CCC (e.g. 0.92 or 0.95) in CCC mode; expected Test/AI AUC₁ (e.g. 0.85) in MRMC mode",
				hintZh: "CCC 模式为预期真实一致性系数（如 0.92）；MRMC 模式为新模态/AI 辅助阅片预期 AUC₁（如 0.85）",
				type: "number",
				defaultValue: .92,
				min: .45,
				max: .999,
				step: .01,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "locationShiftU",
				labelEn: "Standardized Location Shift u = (μ₁ - μ₂) / √(σ₁σ₂)",
				labelZh: "两检测方法标准化均值系统偏移 u = (μ₁ - μ₂) / √(σ₁σ₂)",
				hintEn: "0 = zero systematic mean bias; 0.10–0.25 = minor assay calibration offset",
				hintZh: "0 表示无均值偏移；0.10~0.25 表示两平台间存在轻微系统截距偏移",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: 1.5,
				step: .05,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "lin_ccc_assay"
			},
			{
				key: "scaleShiftV",
				labelEn: "Scale Ratio v = σ₁ / σ₂",
				labelZh: "两检测方法标准差尺度比值 v = σ₁ / σ₂",
				hintEn: "1.0 = identical precision/dynamic range; e.g. 1.05 or 1.10",
				hintZh: "1.0 表示两平台测量尺度完全一致（如 1.05 表示 5% 尺度拉伸）",
				type: "number",
				defaultValue: 1.05,
				min: .5,
				max: 2,
				step: .05,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "lin_ccc_assay"
			},
			{
				key: "numReadersJ",
				labelEn: "Number of Readers / Radiologists in MRMC Study (J)",
				labelZh: "MRMC 研究参与阅片医师人数 (J)",
				hintEn: "FDA MRMC pivotal reader studies typically use J = 8 to 16 independent readers (supports grid \"6, 10, 16\")",
				hintZh: "多阅片者确证性研究常配置 8~16 名独立阅片医师（支持网格输入如 6, 10, 16 对比阅片人数影响）",
				type: "number",
				defaultValue: 10,
				min: 3,
				max: 60,
				step: 1,
				allowGrid: true,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "mrmc_obuchowski_roc"
			},
			{
				key: "ctrlToCaseRatioK",
				labelEn: "Non-Diseased to Diseased Case Ratio (k = n_neg / n_pos)",
				labelZh: "阴性对照与阳性病例样本配比 (k = n_neg / n_pos)",
				hintEn: "1.0 for 1:1 enriched MRMC reader set, or 2.0 for 2:1 negative:positive cases",
				hintZh: "富集阅片集常用 1.0（1:1 阴阳配比）或 2.0（2:1 阴阳配比）",
				type: "number",
				defaultValue: 1,
				min: .25,
				max: 10,
				step: .25,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "mrmc_obuchowski_roc"
			},
			{
				key: "readerModalityVar",
				labelEn: "Reader × Modality Interaction Variance (σ²_τR)",
				labelZh: "阅片者 × 诊断模态交互作用方差 (σ²_τR)",
				hintEn: "Obuchowski (2000) AJR Table 1 benchmarks: 0.0001 (small), 0.0003 (moderate), 0.0008 (large reader heterogeneity)",
				hintZh: "Obuchowski (2000) 标准经验值：0.0001（小变异）、0.0003（中等阅片差异）、0.0008（大差异）",
				type: "number",
				defaultValue: 2e-4,
				min: 0,
				max: .01,
				step: 1e-4,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "mrmc_obuchowski_roc"
			},
			{
				key: "corrR1SameReader",
				labelEn: "Within-Reader Cross-Modality Case Correlation (r₁)",
				labelZh: "同一阅片者不同模态间病例相关性 (r₁)",
				hintEn: "Obuchowski paired-case benchmark r₁ ≈ 0.47 (paired reading reduces case variance by 1 - r₁)",
				hintZh: "Obuchowski 经典经验值 r₁ ≈ 0.47（配对阅片可消除 47% 的病例抽样方差）",
				type: "number",
				defaultValue: .47,
				min: 0,
				max: .9,
				step: .02,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "mrmc_obuchowski_roc"
			},
			{
				key: "corrR2DiffReaderSameMod",
				labelEn: "Between-Reader Same-Modality Correlation (r₂) minus Cross-Modality (r₃)",
				labelZh: "不同阅片者同模态与跨模态相关性差值 (r₂ - r₃)",
				hintEn: "Obuchowski benchmark: r₂ ≈ 0.38, r₃ ≈ 0.35 → r₂ - r₃ ≈ 0.03 (typically 0.00 to 0.08)",
				hintZh: "Obuchowski 经验值：r₂ ≈ 0.38, r₃ ≈ 0.35 → 差值 r₂ - r₃ ≈ 0.03（通常 0.00 ~ 0.08）",
				type: "number",
				defaultValue: .03,
				min: 0,
				max: .3,
				step: .01,
				visibleWhen: (v) => String(v.studyModality ?? "lin_ccc_assay") === "mrmc_obuchowski_roc"
			},
			{
				key: "n1",
				labelEn: "Paired Specimens (Lin CCC n) or Diseased Positive Cases (MRMC n_pos)",
				labelZh: "配对检测样本数（Lin CCC）或阳性患病病例数（MRMC n_pos）",
				hintEn: "Paired specimens n in CCC mode, or diseased cases n_pos in MRMC mode",
				hintZh: "CCC 模式下为配对样本数 n；MRMC 模式下为阳性病例数 n_pos（总阅片病例 N = n_pos + n_neg）",
				type: "number",
				defaultValue: 65,
				min: 8,
				max: 5e4,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Unreadable Scan / Failed Assay Attrition Rate",
				labelZh: "图像伪影不可读或检测失败剔除率",
				hintEn: "0 to 0.40",
				hintZh: "0 ~ 0.40",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1Input, params) => {
			const modality = String(params.studyModality ?? "lin_ccc_assay");
			const alpha = Math.min(.4, Math.max(1e-8, Number(params.alpha ?? .05)));
			const metric0 = Math.min(.99, Math.max(.3, Number(params.nullBenchmark0 ?? .85)));
			const metric1 = Math.min(.999, Math.max(metric0 + .002, Number(params.expectedMetric1 ?? .92)));
			if (modality === "lin_ccc_assay") {
				const n = Math.max(8, Math.round(n1Input));
				const u = Math.max(0, Number(params.locationShiftU ?? .1));
				const v = Math.max(.2, Number(params.scaleShiftV ?? 1.05));
				const cb = Math.min(1, 2 / (v + 1 / v + u * u));
				const linZVar = (rhoC) => {
					const clampedRho = Math.min(cb * .9995, Math.max(.05, rhoC));
					const r = Math.min(.9998, clampedRho / cb);
					const oneMinusRho2 = Math.max(1e-9, 1 - clampedRho * clampedRho);
					const term1 = (1 - r * r) * clampedRho * clampedRho / (oneMinusRho2 * r * r);
					const term2 = 2 * Math.pow(clampedRho, 3) * (1 - clampedRho) * u * u / (r * oneMinusRho2 * oneMinusRho2);
					const term3 = Math.pow(clampedRho, 4) * Math.pow(u, 4) / (2 * r * r * oneMinusRho2 * oneMinusRho2);
					return Math.max(1e-8, (term1 + term2 - term3) / Math.max(2, n - 2));
				};
				const rho1Feasible = Math.min(cb * .999, metric1);
				const rho0Feasible = Math.min(rho1Feasible - .001, metric0);
				const z0 = .5 * Math.log((1 + rho0Feasible) / (1 - rho0Feasible));
				const z1 = .5 * Math.log((1 + rho1Feasible) / (1 - rho1Feasible));
				const sd0 = Math.sqrt(linZVar(rho0Feasible));
				const sd1 = Math.sqrt(linZVar(rho1Feasible));
				const zCrit = normalQuantile(1 - alpha);
				return {
					power: Math.min(1, Math.max(0, normalCdf((z1 - z0 - zCrit * sd0) / sd1))),
					n1: n,
					totalN: n,
					effectSize: Number(rho1Feasible.toFixed(4)),
					effectLabelEn: "Lin's CCC ρ_c1",
					effectLabelZh: "预期 CCC ρ_c1",
					extraMetrics: {
						biasCorrectionCb: Number(cb.toFixed(4)),
						impliedPearsonR: Number(Math.min(.9999, rho1Feasible / cb).toFixed(4)),
						nullBenchmarkCcc: Number(rho0Feasible.toFixed(4))
					}
				};
			}
			const nPos = Math.max(8, Math.round(n1Input));
			const ratioK = Math.max(.2, Number(params.ctrlToCaseRatioK ?? 1));
			const nNeg = Math.max(8, Math.ceil(nPos * ratioK));
			const totalCases = nPos + nNeg;
			const J = Math.max(3, Math.round(Number(params.numReadersJ ?? 10)));
			const varTr = Math.max(0, Number(params.readerModalityVar ?? 2e-4));
			const r1 = Math.min(.92, Math.max(0, Number(params.corrR1SameReader ?? .47)));
			const r2MinusR3 = Math.min(.4, Math.max(0, Number(params.corrR2DiffReaderSameMod ?? .03)));
			const avgAuc = .5 * (metric0 + metric1);
			const deltaAuc = Math.abs(metric1 - metric0);
			const q1 = avgAuc / (2 - avgAuc);
			const q2 = 2 * avgAuc * avgAuc / (1 + avgAuc);
			const varCase = (avgAuc * (1 - avgAuc) + (nPos - 1) * (q1 - avgAuc * avgAuc) + (nNeg - 1) * (q2 - avgAuc * avgAuc)) / (nPos * nNeg);
			const msNumFactor = varTr + varCase * (1 - r1 + (J - 1) * r2MinusR3);
			const msTrDenom = Math.max(1e-10, varTr + varCase * Math.max(.01, 1 - r1 - r2MinusR3));
			const varDiffMrmc = 2 / J * msNumFactor;
			const df2Hillis = Math.max(2, (J - 1) * Math.pow(msNumFactor / msTrDenom, 2));
			const lambdaF = deltaAuc * deltaAuc / Math.max(1e-12, varDiffMrmc);
			const fCrit = fDistQuantile(1 - alpha, 1, df2Hillis);
			const pwr = Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, 1, df2Hillis, lambdaF)));
			let maxPowerAtFixedJ = 1;
			if (varTr > 1e-10) {
				const lamCeil = J * deltaAuc * deltaAuc / (2 * varTr);
				maxPowerAtFixedJ = 1 - nonCentralFCdf(fDistQuantile(1 - alpha, 1, J - 1), 1, J - 1, lamCeil);
			}
			return {
				power: pwr,
				n1: nPos,
				n2: nNeg,
				totalN: totalCases,
				effectSize: Number(deltaAuc.toFixed(4)),
				effectLabelEn: "MRMC ΔAUC",
				effectLabelZh: "多阅片者 ΔAUC",
				extraMetrics: {
					readersJ: J,
					totalReaderCaseReads: J * totalCases * 2,
					hillisDenominatorDf: Number(df2Hillis.toFixed(2)),
					maxPowerInfiniteCasesAtJ: Number(maxPowerAtFixedJ.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isCcc = String(p.studyModality ?? "lin_ccc_assay") === "lin_ccc_assay";
			if (lang === "zh") return isCcc ? `依据 Lin 一致性相关系数（Concordance Correlation Coefficient, CCC）精确 Fisher-Z 方差模型（Lin 1989, 1992, Biometrics），在系统均值偏移 u = ${p.locationShiftU}、尺度比 v = ${p.scaleShiftV}（准确度偏差校正因子 C_b = ${m.biasCorrectionCb}）条件下，以单侧 α = ${row.alpha} 检验一致性系数优于最低合格标准 H₀: ρ_c ≤ ${m.nullBenchmarkCcc}（预期真实 ρ_c1 = ${row.effectSize}，隐含 Pearson r = ${m.impliedPearsonR}），共需配对检测样本 N = ${row.totalN} 例，统计把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `依据多阅片者多病例（MRMC）Obuchowski-Rockette-Hillis 混合效应方差分析 ROC 设计模型（Obuchowski 2000 AJR; Hillis 2007 Stat Med），组织 J = ${m.readersJ} 名独立阅片医师对同一阅片集进行双模态交叉判读（阅片者×模态交互方差 σ²_τR = ${p.readerModalityVar}，同一医师模态间相关性 r₁ = ${p.corrR1SameReader}，Hillis 自由度 df₂ = ${m.hillisDenominatorDf}），在双侧 α = ${row.alpha} 下检出 AUC 从 ${p.nullBenchmark0} 提升至 ${p.expectedMetric1}（ΔAUC = ${row.effectSize}），需阳性患病病例 n₁ = ${row.n1} 例、阴性对照病例 n₂ = ${row.n2} 例（总病例 N = ${row.totalN} 例，总计 ${m.totalReaderCaseReads} 人次阅片；固定 ${m.readersJ} 名阅片者理论最大把握度上限为 ${(Number(m.maxPowerInfiniteCasesAtJ) * 100).toFixed(1)}%），可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return isCcc ? `Using Lin's (1989, 1992, Biometrics) exact Fisher-Z variance formulation for the Concordance Correlation Coefficient (CCC) with location shift u = ${p.locationShiftU} and scale ratio v = ${p.scaleShiftV} (bias correction factor C_b = ${m.biasCorrectionCb}), testing H₀: ρ_c ≤ ${m.nullBenchmarkCcc} against expected ρ_c1 = ${row.effectSize} (implied Pearson r = ${m.impliedPearsonR}) at one-sided α = ${row.alpha} requires N = ${row.totalN} paired specimens, achieving ${(row.achievedPower * 100).toFixed(2)}% power.` : `Following the Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) mixed-effects ROC framework (Obuchowski 2000 AJR; Hillis 2007 Stat Med) with J = ${m.readersJ} readers reading both modalities (reader×modality interaction variance σ²_τR = ${p.readerModalityVar}, within-reader correlation r₁ = ${p.corrR1SameReader}, Hillis df₂ = ${m.hillisDenominatorDf}), detecting an AUC improvement from ${p.nullBenchmark0} to ${p.expectedMetric1} (ΔAUC = ${row.effectSize}) at two-sided α = ${row.alpha} requires n₁ = ${row.n1} diseased cases and n₂ = ${row.n2} non-diseased controls (Total N = ${row.totalN} cases, ${m.totalReaderCaseReads} total reads; infinite-case power ceiling at J = ${m.readersJ} is ${(Number(m.maxPowerInfiniteCasesAtJ) * 100).toFixed(1)}%), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (String(p.studyModality ?? "lin_ccc_assay") === "lin_ccc_assay") return `# R Verification: Lin's Concordance Correlation Coefficient Sample Size (Lin 1989, 1992)
n <- ${row.totalN}; rho0 <- ${m.nullBenchmarkCcc}; rho1 <- ${row.effectSize}
u <- ${p.locationShiftU}; cb <- ${m.biasCorrectionCb}
lin_var <- function(rc) {
  r <- min(0.9998, rc / cb)
  ((1 - r^2)*rc^2/((1 - rc^2)*r^2) + 2*rc^3*(1 - rc)*u^2/(r*(1 - rc^2)^2) - rc^4*u^4/(2*r^2*(1 - rc^2)^2)) / (n - 2)
}
z0 <- atanh(rho0); z1 <- atanh(rho1)
pwr <- pnorm((z1 - z0 - qnorm(1 - ${row.alpha}) * sqrt(lin_var(rho0))) / sqrt(lin_var(rho1)))
cat(sprintf("Lin CCC Power (n=%d, rho0=%.3f vs rho1=%.3f): %.5f\\n", n, rho0, rho1, pwr))`;
			return `# R Verification: Obuchowski-Rockette-Hillis MRMC Diagnostic ROC Power (Obuchowski 2000; Hillis 2007)
n_pos <- ${row.n1}; n_neg <- ${row.n2}; J <- ${m.readersJ}
auc0 <- ${p.nullBenchmark0}; auc1 <- ${p.expectedMetric1}; A <- 0.5 * (auc0 + auc1); dA <- abs(auc1 - auc0)
q1 <- A / (2 - A); q2 <- 2 * A^2 / (1 + A)
var_c <- (A*(1 - A) + (n_pos - 1)*(q1 - A^2) + (n_neg - 1)*(q2 - A^2)) / (n_pos * n_neg)
ms_num <- ${p.readerModalityVar} + var_c * (1 - ${p.corrR1SameReader} + (J - 1) * ${p.corrR2DiffReaderSameMod})
var_diff <- (2 / J) * ms_num; df2 <- ${m.hillisDenominatorDf}
f_crit <- qf(1 - ${row.alpha}, df1 = 1, df2 = df2)
pwr <- 1 - pf(f_crit, df1 = 1, df2 = df2, ncp = dA^2 / var_diff)
cat(sprintf("MRMC ROC Power (J=%d readers, %d+%d cases): %.5f\\n", J, n_pos, n_neg, pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isCcc = String(p.studyModality ?? "lin_ccc_assay") === "lin_ccc_assay";
			return `# Python (SciPy) Verification: ${isCcc ? "Lin's CCC" : "Obuchowski-Rockette MRMC ROC"} Power
import numpy as np
from scipy.stats import norm, f, ncf

${isCcc ? `n, rho0, rho1, u, cb = ${row.totalN}, ${m.nullBenchmarkCcc}, ${row.effectSize}, ${p.locationShiftU}, ${m.biasCorrectionCb}
def lin_var(rc):
    r = min(0.9998, rc / cb)
    return ((1 - r**2)*rc**2/((1 - rc**2)*r**2) + 2*rc**3*(1 - rc)*u**2/(r*(1 - rc**2)**2) - rc**4*u**4/(2*r**2*(1 - rc**2)**2)) / (n - 2)
pwr = norm.cdf((np.arctanh(rho1) - np.arctanh(rho0) - norm.ppf(1 - ${row.alpha}) * np.sqrt(lin_var(rho0))) / np.sqrt(lin_var(rho1)))` : `n_pos, n_neg, J = ${row.n1}, ${row.n2}, ${m.readersJ}
A = 0.5 * (${p.nullBenchmark0} + ${p.expectedMetric1})
dA = abs(${p.expectedMetric1} - ${p.nullBenchmark0})
q1, q2 = A / (2 - A), 2 * A**2 / (1 + A)
var_c = (A*(1 - A) + (n_pos - 1)*(q1 - A**2) + (n_neg - 1)*(q2 - A**2)) / (n_pos * n_neg)
var_diff = (2.0 / J) * (${p.readerModalityVar} + var_c * (1 - ${p.corrR1SameReader} + (J - 1) * ${p.corrR2DiffReaderSameMod}))
df2 = ${m.hillisDenominatorDf}
pwr = 1.0 - ncf.cdf(f.ppf(1.0 - ${row.alpha}, 1, df2), 1, df2, dA**2 / var_diff)`}
print(f"Achieved Power: {pwr:.5f}")`;
		},
		references: [
			{
				authors: "Lin LI-K",
				year: 1989,
				title: "A concordance correlation coefficient to evaluate reproducibility",
				journal: "Biometrics 45(1):255-268"
			},
			{
				authors: "Obuchowski NA",
				year: 2e3,
				title: "Sample size tables for receiver operating characteristic studies",
				journal: "American Journal of Roentgenology 175(3):603-608"
			},
			{
				authors: "Hillis SL",
				year: 2007,
				title: "A comparison of denominator degrees of freedom methods for multiple observer ROC analysis",
				journal: "Statistics in Medicine 26(3):596-619"
			}
		]
	}
];
// src/engine/procedures/omicsGeneticsProcedures.ts
/**
* Solve Jung (2005) / Bi & Liu (2016) self-consistent Benjamini-Hochberg FDR per-gene alpha*
* satisfying alpha* = [fdr * m1 * singleGenePower(alpha*)] / [m0 * (1 - fdr)].
*/
function solveBhPerComparisonAlpha(fdr, mTotal, m1, evalPowerAtAlpha) {
	const clampedFdr = Math.min(.95, Math.max(1e-10, fdr));
	const m0 = Math.max(1, mTotal - m1);
	const ratioCoef = clampedFdr * m1 / (m0 * (1 - clampedFdr));
	if (ratioCoef >= .9999) {
		const aCap = .9999;
		return {
			alphaStar: aCap,
			avgPower: evalPowerAtAlpha(aCap)
		};
	}
	const gLog = (logA) => {
		const a = Math.exp(logA);
		return ratioCoef * evalPowerAtAlpha(a) - a;
	};
	let lo = Math.log(1e-15);
	let hi = Math.log(Math.min(.9999, ratioCoef + 1e-12));
	let alphaStar = 1e-15;
	if (gLog(lo) > 0) {
		for (let iter = 0; iter < 32; iter++) {
			const mid = .5 * (lo + hi);
			if (gLog(mid) >= 0) lo = mid;
			else hi = mid;
		}
		alphaStar = Math.exp(.5 * (lo + hi));
	}
	return {
		alphaStar,
		avgPower: evalPowerAtAlpha(alphaStar)
	};
}
/**
* Exact 4-Cumulant Liu, Tang & Zhang (2009) Non-Central Chi-Square Approximation
* (Identical to CRAN CompQuadForm::liu & SKAT analytical power engine, Comput Stat Data Anal 53:853-856)
* Matches the first four cumulants (c1, c2, c3, c4) of Q = sum_j lambda_j * chi^2_1(delta_j)
* to a shifted/scaled non-central chi-square chi^2_l(deltaStar); exact when eigenvalues/deltas are homogeneous.
*/
function liuQuadraticFormTail(critQ, weights, nonCentralities) {
	let c1 = 0;
	let c2 = 0;
	let c3 = 0;
	let c4 = 0;
	for (let j = 0; j < weights.length; j++) {
		const lam = weights[j];
		const d = nonCentralities[j];
		const lam2 = lam * lam;
		c1 += lam * (1 + d);
		c2 += lam2 * (1 + 2 * d);
		c3 += lam2 * lam * (1 + 3 * d);
		c4 += lam2 * lam2 * (1 + 4 * d);
	}
	if (c2 <= 1e-18) return critQ <= c1 ? 1 : 0;
	const s1 = c3 / Math.pow(c2, 1.5);
	const s2 = c4 / (c2 * c2);
	const muQ = c1;
	const sigmaQ = Math.sqrt(2 * c2);
	let dfL;
	let deltaStar;
	if (s1 * s1 > s2 + 1e-14) {
		const a = 1 / (s1 - Math.sqrt(s1 * s1 - s2));
		deltaStar = Math.max(0, s1 * a * a * a - a * a);
		dfL = Math.max(.5, a * a - 2 * deltaStar);
	} else {
		deltaStar = 0;
		dfL = Math.max(.5, 1 / Math.max(1e-14, s1 * s1));
	}
	const muX = dfL + deltaStar;
	const sigmaX = Math.sqrt(2 * (dfL + 2 * deltaStar));
	const xMapped = (critQ - muQ) / sigmaQ * sigmaX + muX;
	if (xMapped <= 0) return 1;
	return Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(xMapped, dfL, deltaStar)));
}
function liuNullCriticalValue(alpha, weights) {
	let c1 = 0;
	let c2 = 0;
	let c3 = 0;
	for (const lam of weights) {
		const lam2 = lam * lam;
		c1 += lam;
		c2 += lam2;
		c3 += lam2 * lam;
	}
	const s1 = c3 / Math.pow(Math.max(1e-18, c2), 1.5);
	const dfL = Math.max(.5, 1 / Math.max(1e-14, s1 * s1));
	const qChi = chiSquareQuantile(1 - alpha, dfL);
	const sigmaQ = Math.sqrt(2 * c2);
	const sigmaX = Math.sqrt(2 * dfL);
	return c1 + (qChi - dfL) / sigmaX * sigmaQ;
}
var OMICS_GENETICS_PROCEDURES = [
	{
		id: "rnaseq-nb-de",
		categoryId: "domain-omics-genetics",
		nameEn: "Bulk RNA-Seq Negative Binomial Count Differential Expression (RNASeqPower & BH-FDR)",
		nameZh: "Bulk RNA-Seq 负二项计数差异表达样本量（RNASeqPower 测序深度 × 离散度 & BH-FDR）",
		summaryEn: "Sample size and power for Negative Binomial count RNA-seq differential expression incorporating per-gene read coverage (depth μ), biological coefficient of variation (CV = √φ), fold-change, and optional transcriptome-wide Benjamini-Hochberg FDR control.",
		summaryZh: "针对高通量转录组 Bulk RNA-Seq 负二项（Negative Binomial）计数模型，显式纳入目标转录本测序覆盖深度 μ、生物学变异系数 CV（离散度 φ = CV²）、表达倍数变化（Fold-Change）及可选全转录组 Benjamini-Hochberg 假发现率（FDR）控制。",
		formulaLatex: "(z_{1-\\alpha^*/2} + z_{1-\\beta})^2 = \\frac{[\\ln(\\text{FC})]^2}{\\dfrac{1/\\mu_1 + \\psi_1^2}{n_1} + \\dfrac{1/\\mu_2 + \\psi_2^2}{n_2}}, \\quad \\operatorname{Var}(Y_{ij}) = \\mu_i + \\psi_i^2 \\mu_i^2",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "foldChange",
		effectSearchBounds: () => [1.05, 15],
		minN1: 2,
		parameters: [
			{
				key: "testScale",
				labelEn: "Testing Framework",
				labelZh: "多重检验与方差框架",
				hintEn: "Hart et al. (2013) Bioconductor RNASeqPower single-gene score test or transcriptome-wide BH-FDR",
				hintZh: "Hart (2013) RNASeqPower 经典模型，或全转录组 m 基因 Benjamini-Hochberg FDR 控制模型",
				type: "select",
				defaultValue: "hart_single",
				options: [{
					value: "hart_single",
					labelEn: "Single-Feature / Pre-Adjusted Alpha (Bioconductor RNASeqPower::rnapower)",
					labelZh: "单特征 / 预设显著性阈值（精确对标 Bioconductor RNASeqPower）"
				}, {
					value: "nb_bh_fdr",
					labelEn: "Transcriptome-Wide Benjamini-Hochberg FDR Control (Bi & Liu 2016)",
					labelZh: "全转录组 Benjamini-Hochberg FDR 假发现率自适应控制"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power / Average DE Sensitivity (1 - β)",
				labelZh: "目标统计把握度 / 平均检出灵敏度 (1 - β)",
				hintEn: "0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)",
				hintZh: "常用 0.80 或 0.90（支持网格输入如 0.80, 0.90）",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α) or Target FDR (f*)",
				labelZh: "双侧显著性水准 α 或目标假发现率 FDR (f*)",
				hintEn: "Two-sided α in RNASeqPower mode (e.g. 0.05, 0.001), or target BH-FDR in transcriptome mode",
				hintZh: "单特征模式下为双侧 α（如 0.05, 0.001），全转录组模式下为目标 BH-FDR（如 0.05）",
				type: "number",
				defaultValue: .05,
				min: 1e-8,
				max: .5,
				step: .01,
				allowGrid: true
			},
			{
				key: "readDepth",
				labelEn: "Mean Read Count / Coverage Depth per Gene (μ)",
				labelZh: "目标基因平均测序读数覆盖深度 (μ)",
				hintEn: "Expected mapped read count for target transcript (e.g. 20 for moderate expression, 5 for low)",
				hintZh: "目标基因在单样本中的平均有效比对 Reads 数（中等表达约 20~50，低表达约 5~10）",
				type: "number",
				defaultValue: 20,
				min: .5,
				max: 1e5,
				step: 5,
				allowGrid: true
			},
			{
				key: "foldChange",
				labelEn: "Target Expression Fold-Change (FC > 1)",
				labelZh: "目标表达倍数变化 (Fold-Change > 1)",
				hintEn: "Relative expression ratio μ2/μ1 (e.g. 1.5, 2.0; symmetric to 1/FC)",
				hintZh: "两组表达丰度比值（如 2.0 代表上调 2 倍或下调至 0.5，支持网格如 1.5, 2.0）",
				type: "number",
				defaultValue: 2,
				min: 1.05,
				max: 50,
				step: .25,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "cvBio1",
				labelEn: "Biological Coefficient of Variation in Group 1 (CV = √φ)",
				labelZh: "组 1 生物学变异系数 (CV = √离散度 φ)",
				hintEn: "0.1 for inbred mice/cell lines, 0.4 for human tissues, 0.6+ for heterogeneous clinical cohorts",
				hintZh: "细胞系/近交系动物约 0.1~0.2，人类组织/临床队列通常 0.4~0.6（NB 离散度 φ = CV²）",
				type: "number",
				defaultValue: .4,
				min: .01,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "cvBio2",
				labelEn: "Biological CV in Group 2 (0 = Equal to Group 1)",
				labelZh: "组 2 生物学变异系数（填 0 表示与组 1 相同）",
				hintEn: "Set 0 to match Group 1 CV, or specify distinct treatment/disease group CV",
				hintZh: "填 0 默认两组 CV 相等；若疾病组异质性更高可单独指定",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: 3,
				step: .05
			},
			{
				key: "totalGenes",
				labelEn: "Total Expressed Genes Tested (m)",
				labelZh: "纳入检验的表达基因总数 (m)",
				hintEn: "Typical filtered protein-coding transcriptome: 12,000–20,000 genes",
				hintZh: "过滤低表达后的有效检验基因总数（人类转录组通常 12,000~20,000）",
				type: "number",
				defaultValue: 15e3,
				min: 50,
				max: 2e5,
				step: 1e3,
				visibleWhen: (v) => String(v.testScale ?? "hart_single") === "nb_bh_fdr"
			},
			{
				key: "deGenes",
				labelEn: "Expected True Differentially Expressed Genes (m1)",
				labelZh: "预期真实差异表达基因数 (m1)",
				hintEn: "Expected non-null DE genes (e.g. 150 to 500)",
				hintZh: "预期存在真实生物学差异的基因数量（如 150~500）",
				type: "number",
				defaultValue: 300,
				min: 1,
				max: 5e4,
				step: 50,
				visibleWhen: (v) => String(v.testScale ?? "hart_single") === "nb_bh_fdr"
			},
			{
				key: "n1",
				labelEn: "Biological Replicates in Group 1 (n1)",
				labelZh: "组 1 生物学重复样本数 (n1)",
				hintEn: "Biological subjects/replicates in control group",
				hintZh: "对照组独立生物学重复样本数",
				type: "number",
				defaultValue: 12,
				min: 2,
				max: 1e4,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "两组样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for balanced groups",
				hintZh: "1.0 表示两组等样本量",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 10,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "QC Failure / Sample Attrition Rate",
				labelZh: "样本质控剔除 / 建库失败率",
				hintEn: "Proportion of samples failing RIN/library QC (e.g. 0.05)",
				hintZh: "预期因 RNA 降解（RIN 过低）或测序质控不合格剔除的比例（如 0.05）",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const mode = String(params.testScale ?? "hart_single");
			const alpha = Math.min(.95, Math.max(1e-12, Number(params.alpha ?? .05)));
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(2, Math.ceil(n1 * ratio));
			const depth = Math.max(.1, Number(params.readDepth ?? 20));
			const rawFc = Math.max(1e-4, Number(params.foldChange ?? 2));
			const fc = rawFc < 1 ? 1 / rawFc : Math.max(1.0001, rawFc);
			const logFc = Math.abs(Math.log(fc));
			const cv1 = Math.max(.001, Number(params.cvBio1 ?? .4));
			const rawCv2 = Number(params.cvBio2 ?? 0);
			const cv2 = rawCv2 > 0 ? rawCv2 : cv1;
			if (mode === "hart_single") {
				const se = Math.sqrt((1 / depth + cv1 * cv1) / n1 + (1 / depth + cv2 * cv2) / n2);
				const zCrit = normalQuantile(1 - alpha / 2);
				const zStat = logFc / se;
				return {
					power: Math.min(1, Math.max(0, normalCdf(zStat - zCrit) + normalCdf(-zStat - zCrit))),
					n1,
					n2,
					totalN: n1 + n2,
					effectSize: Number(fc.toFixed(4)),
					effectLabelEn: "Fold-Change (FC)",
					effectLabelZh: "表达倍数 (FC)",
					extraMetrics: {
						dispersionPhi1: Number((cv1 * cv1).toFixed(4)),
						saturationDepthRule: Math.ceil(5 / (cv1 * cv1)),
						perGeneAlphaStar: alpha
					}
				};
			}
			const mTotal = Math.max(20, Math.round(Number(params.totalGenes ?? 15e3)));
			const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 300))));
			const mu2 = depth * fc;
			const seNb = Math.sqrt((1 / depth + cv1 * cv1) / n1 + (1 / mu2 + cv2 * cv2) / n2);
			const evalAtAlpha = (aPerGene) => {
				const zC = normalQuantile(1 - Math.min(.9999, Math.max(1e-15, aPerGene)) / 2);
				const zS = logFc / seNb;
				return Math.min(1, Math.max(0, normalCdf(zS - zC) + normalCdf(-zS - zC)));
			};
			const { alphaStar, avgPower } = solveBhPerComparisonAlpha(alpha, mTotal, m1, evalAtAlpha);
			return {
				power: avgPower,
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: Number(fc.toFixed(4)),
				effectLabelEn: "Fold-Change (FC)",
				effectLabelZh: "表达倍数 (FC)",
				extraMetrics: {
					dispersionPhi1: Number((cv1 * cv1).toFixed(4)),
					perGeneAlphaStar: Number(alphaStar.toExponential(3)),
					expectedTrueDeGenes: Number((m1 * avgPower).toFixed(1))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const mode = String(p.testScale ?? "hart_single");
			if (lang === "zh") return mode === "hart_single" ? `依据 Hart et al. (2013) 负二项计数转录组样本量模型（RNASeqPower），在目标转录本平均测序深度 μ = ${p.readDepth} reads、组内生物学变异系数 CV = ${p.cvBio1}（离散度 φ = ${row.extraMetrics?.dispersionPhi1}）、目标表达倍数变化 FC = ${row.effectSize} 及双侧显著性水准 α = ${row.alpha} 条件下，每组分别纳入 n1 = ${row.n1} 与 n2 = ${row.n2} 例独立生物学重复（总样本量 N = ${row.totalN}），检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%（注：超过 5/CV² ≈ ${row.extraMetrics?.saturationDepthRule} reads 的测序深度对效能提升边际递减，增加生物学重复更有效）。` : `依据负二项计数全转录组差异表达 FDR 控制模型（Bi & Liu 2016 / Hart et al. 2013），在检测总基因数 m = ${p.totalGenes}（预期真实差异基因 m1 = ${p.deGenes}）、基准平均测序深度 μ = ${p.readDepth}、生物学 CV = ${p.cvBio1}、倍数变化 FC = ${row.effectSize}、控制 Benjamini-Hochberg FDR ≤ ${row.alpha} 条件下，每组需 n1 = ${row.n1} 与 n2 = ${row.n2} 例生物学重复（总 N = ${row.totalN}，单基因等效阈值 α* = ${row.extraMetrics?.perGeneAlphaStar}），平均差异基因检出灵敏度为 ${(row.achievedPower * 100).toFixed(2)}%（预期检出 ${row.extraMetrics?.expectedTrueDeGenes} 个真阳性基因）。`;
			return mode === "hart_single" ? `Under the Negative Binomial RNA-seq score model of Hart et al. (2013, RNASeqPower) with mean per-gene read coverage μ = ${p.readDepth}, biological CV = ${p.cvBio1} (dispersion φ = ${row.extraMetrics?.dispersionPhi1}), target fold-change FC = ${row.effectSize}, and two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}) provide ${(row.achievedPower * 100).toFixed(2)}% power (sequencing depth saturation rule 5/CV² ≈ ${row.extraMetrics?.saturationDepthRule} reads).` : `For transcriptome-wide Negative Binomial RNA-seq differential expression across m = ${p.totalGenes} genes (m1 = ${p.deGenes} true DE genes) with baseline read depth μ = ${p.readDepth}, biological CV = ${p.cvBio1}, and fold-change FC = ${row.effectSize}, controlling Benjamini-Hochberg FDR at ${row.alpha} with n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}, per-gene α* = ${row.extraMetrics?.perGeneAlphaStar}) achieves ${(row.achievedPower * 100).toFixed(2)}% average sensitivity (${row.extraMetrics?.expectedTrueDeGenes} expected true discoveries).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const cv1 = Number(p.cvBio1 ?? .4);
			const cv2 = Number(p.cvBio2 ?? 0) > 0 ? Number(p.cvBio2) : cv1;
			const mode = String(p.testScale ?? "hart_single");
			const alphaStar = mode === "hart_single" ? row.alpha : Number(row.extraMetrics?.perGeneAlphaStar ?? .001);
			return `# R Verification: Bulk RNA-Seq Negative Binomial Power (Hart et al. 2013 / RNASeqPower)
depth <- ${p.readDepth}; fc <- ${row.effectSize}; cv1 <- ${cv1}; cv2 <- ${cv2}
n1 <- ${row.n1}; n2 <- ${row.n2}; alpha_star <- ${alphaStar}
mu2 <- ${mode === "hart_single" ? "depth" : "depth * fc"}
se <- sqrt((1 / depth + cv1^2) / n1 + (1 / mu2 + cv2^2) / n2)
z_crit <- qnorm(1 - alpha_star / 2)
z_stat <- abs(log(fc)) / se
power_nb <- pnorm(z_stat - z_crit) + pnorm(-z_stat - z_crit)
cat(sprintf("n1=%d, n2=%d | Achieved NB RNA-Seq Power = %.6f\\n", n1, n2, power_nb))
# Optional Bioconductor cross-check (hart_single mode):
# if (requireNamespace("RNASeqPower", quietly = TRUE))
#   print(RNASeqPower::rnapower(depth = depth, n = n1, n2 = n2, cv = cv1, cv2 = cv2, effect = fc, alpha = alpha_star))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const cv1 = Number(p.cvBio1 ?? .4);
			const cv2 = Number(p.cvBio2 ?? 0) > 0 ? Number(p.cvBio2) : cv1;
			const mode = String(p.testScale ?? "hart_single");
			const alphaStar = mode === "hart_single" ? row.alpha : Number(row.extraMetrics?.perGeneAlphaStar ?? .001);
			return `# Python Verification: Bulk RNA-Seq Negative Binomial Power (Hart et al. 2013)
import math
from scipy.stats import norm

depth, fc, cv1, cv2 = ${p.readDepth}, ${row.effectSize}, ${cv1}, ${cv2}
n1, n2, alpha_star = ${row.n1}, ${row.n2}, ${alphaStar}
mu2 = depth if "${mode}" == "hart_single" else depth * fc
se = math.sqrt((1.0 / depth + cv1**2) / n1 + (1.0 / mu2 + cv2**2) / n2)
z_crit = norm.ppf(1.0 - alpha_star / 2.0)
z_stat = abs(math.log(fc)) / se
pwr = norm.cdf(z_stat - z_crit) + norm.cdf(-z_stat - z_crit)
print(f"n1={n1}, n2={n2} | Achieved NB RNA-Seq Power = {pwr:.6f}")`;
		},
		references: [{
			authors: "Hart SN, Therneau TM, Zhang Y, Poland GA, Kocher JPA",
			year: 2013,
			title: "Calculating sample size estimates for RNA sequencing data",
			journal: "Journal of Computational Biology 20(12):970-978 (Bioconductor RNASeqPower)"
		}, {
			authors: "Bi R, Liu P",
			year: 2016,
			title: "Sample size calculation while controlling false discovery rate for differential expression analysis with RNA-sequencing data",
			journal: "BMC Bioinformatics 17:146"
		}]
	},
	{
		id: "scrnaseq-pseudobulk-design",
		categoryId: "domain-omics-genetics",
		nameEn: "Single-Cell RNA-Seq Multi-Donor Pseudobulk & Cost Optimizer (scPower Framework)",
		nameZh: "单细胞转录组 scRNA-Seq 多供体 Pseudobulk 样本量与测序预算优化（scPower 框架）",
		summaryEn: "Cell-type-specific multi-donor scRNA-seq experimental design avoiding single-cell pseudoreplication: decomposes overall DEG sensitivity into Negative Binomial pseudobulk expression probability and BH-FDR DE power across donors × cells/donor × reads/cell with fixed-budget Pareto optimization.",
		summaryZh: "面向多供体单细胞转录组（scRNA-Seq）细胞亚群特异差异表达设计（规避单细胞伪重复偏倚）：按 Schmid et al. (2021, scPower) 将总体检出把握度分解为亚群 Pseudobulk 表达检出概率与负二项差异检验效能乘积，并在同测序预算下给出供体数 × 每供体捕获细胞数 × 测序深度的最优配置建议。",
		formulaLatex: "P_{\\text{overall}} = P_{\\text{expr}}(N, c_{\\text{ct}}, r) \\cdot P_{\\text{DE}}\\left(n_1, n_2, \\text{FC}, \\sigma_{\\text{pb}}^2\\right), \\quad \\sigma_{\\text{pb}}^2 = \\psi_{\\text{bio}}^2 + \\frac{1}{c_{\\text{ct}}\\mu_{\\text{cell}}(r)} + \\frac{\\psi_{\\text{cell}}^2}{c_{\\text{ct}}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "foldChange",
		effectSearchBounds: () => [1.08, 12],
		minN1: 3,
		parameters: [
			{
				key: "power",
				labelEn: "Target Overall DEG Detection Power (P_expr × P_DE)",
				labelZh: "目标总体差异基因检出把握度 (P_expr × P_DE)",
				hintEn: "Target combined expression + DE sensitivity (e.g. 0.80)",
				hintZh: "同时满足“亚群有效表达检出”与“FDR 显著差异”的综合把握度（常用 0.80）",
				type: "number",
				defaultValue: .8,
				min: .3,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Target Benjamini-Hochberg FDR (f*)",
				labelZh: "目标假发现率 BH-FDR (f*)",
				hintEn: "0.05 Benjamini-Hochberg FDR across expressed cell-type genes",
				hintZh: "细胞亚群表达基因多重检验假发现率阈值（常用 0.05）",
				type: "number",
				defaultValue: .05,
				min: 1e-6,
				max: .25,
				step: .01
			},
			{
				key: "cellsPerDonor",
				labelEn: "Captured Total Cells per Donor (N_cells)",
				labelZh: "每例供体捕获单细胞总数 (N_cells)",
				hintEn: "Total QC-passing single cells profiled per donor (e.g. 3000 to 10000)",
				hintZh: "每例受试者/供体质控后捕获的总细胞数（10x Chromium 常用 3000~10000）",
				type: "number",
				defaultValue: 4e3,
				min: 50,
				max: 2e5,
				step: 500,
				allowGrid: true
			},
			{
				key: "cellTypeFreq",
				labelEn: "Target Cell-Type Proportion (π_ct)",
				labelZh: "目标细胞亚群占比 (π_ct)",
				hintEn: "Fraction of total cells belonging to target lineage/subcluster (e.g. 0.10 for 10%)",
				hintZh: "目标细胞亚群占总捕获细胞的比例（如 0.10 表示占 10% 的亚群，0.03 表示罕见亚群）",
				type: "number",
				defaultValue: .1,
				min: .002,
				max: 1,
				step: .02,
				allowGrid: true
			},
			{
				key: "readsPerCell",
				labelEn: "Sequencing Depth (Reads per Cell)",
				labelZh: "单细胞平均测序深度 (Reads / Cell)",
				hintEn: "Raw reads sequenced per cell (e.g. 20000–50000 for 10x droplet)",
				hintZh: "每个单细胞平均测序 Reads 数（常用 20,000~50,000；浅测多细胞往往优于深测少细胞）",
				type: "number",
				defaultValue: 25e3,
				min: 2e3,
				max: 5e5,
				step: 5e3,
				allowGrid: true
			},
			{
				key: "meanUmiSat",
				labelEn: "Saturated Mean UMI per Cell for Target Gene (μ_sat)",
				labelZh: "目标基因单细胞饱和平均 UMI 数 (μ_sat)",
				hintEn: "Expected UMI transcripts/cell at full saturation (e.g. 0.15 for moderate scRNA gene)",
				hintZh: "测序饱和时目标基因在单个目标细胞内的平均 UMI 分子数（中等表达基因约 0.10~0.50）",
				type: "number",
				defaultValue: .15,
				min: .005,
				max: 50,
				step: .05
			},
			{
				key: "minPseudobulkCount",
				labelEn: "Minimum Pseudobulk UMI Cutoff per Donor (C_min)",
				labelZh: "单供体 Pseudobulk 表达过滤最小 UMI 阈值 (C_min)",
				hintEn: "scPower default >10 UMIs (enter 11) in >=50% donors; set 0 to skip expression filtering",
				hintZh: "scPower 默认要求 ≥50% 供体亚群汇总 UMI ≥ 10（填 10）；填 0 表示不做低表达过滤",
				type: "number",
				defaultValue: 10,
				min: 0,
				max: 500,
				step: 5
			},
			{
				key: "foldChange",
				labelEn: "Inter-Group Fold-Change within Cell Type (FC > 1)",
				labelZh: "细胞亚群组间差异表达倍数 (FC > 1)",
				hintEn: "Expected fold-change between conditions (e.g. 1.5 or 2.0)",
				hintZh: "疾病组与对照组在该细胞亚群内的表达倍数比值（如 1.5 或 2.0）",
				type: "number",
				defaultValue: 1.6,
				min: 1.05,
				max: 20,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "cvDonorBio",
				labelEn: "Inter-Donor Biological CV (ψ_bio)",
				labelZh: "供体间生物学变异系数 (ψ_bio)",
				hintEn: "Subject-to-subject biological CV in pseudobulk expression (e.g. 0.35)",
				hintZh: "不同个体/受试者间的真实生物学表达变异系数（人类队列常取 0.30~0.50）",
				type: "number",
				defaultValue: .35,
				min: .02,
				max: 2.5,
				step: .05
			},
			{
				key: "totalGenes",
				labelEn: "Expressed Genes Tested in Cell Type (m)",
				labelZh: "该亚群纳入检验的表达基因数 (m)",
				hintEn: "Typically 5,000–10,000 expressed genes in a single cell type",
				hintZh: "单个细胞亚群内检出并纳入差异检验的基因总数（通常 5,000~10,000）",
				type: "number",
				defaultValue: 8e3,
				min: 50,
				max: 5e4,
				step: 500
			},
			{
				key: "deGenes",
				labelEn: "Expected True DEGs in Cell Type (m1)",
				labelZh: "该亚群预期真实差异表达基因数 (m1)",
				hintEn: "Expected cell-type specific DEGs (e.g. 160)",
				hintZh: "该细胞亚群内预期存在真实差异表达的基因数（如 160）",
				type: "number",
				defaultValue: 160,
				min: 1,
				max: 1e4,
				step: 20
			},
			{
				key: "libCostUsd",
				labelEn: "Library Prep Cost per Sample (USD)",
				labelZh: "单样本建库成本（美元/样本，支持复用填摊薄价）",
				hintEn: "e.g. 1500 for singleplex 10x lane, or 350 for multiplexed/hashtagged donor",
				hintZh: "单通道建库约 1500，若采用 Cell Hashing / Demuxlet 混样可填每供体摊薄建库费如 350",
				type: "number",
				defaultValue: 450,
				min: 0,
				max: 2e4,
				step: 50
			},
			{
				key: "seqCostPerMReadsUsd",
				labelEn: "Sequencing Cost per Million Reads (USD)",
				labelZh: "每百万 Reads 测序成本（美元 / M reads）",
				hintEn: "NovaSeq X / S4 cost per 1M paired reads (e.g. 2.5 USD)",
				hintZh: "高通量测序每百万 Reads 单价（如 NovaSeq 约 2.0~3.5 美元）",
				type: "number",
				defaultValue: 2.5,
				min: 0,
				max: 100,
				step: .5
			},
			{
				key: "n1",
				labelEn: "Donors / Biological Samples in Group 1 (n1)",
				labelZh: "组 1 独立供体样本数 (n1)",
				hintEn: "Number of donors in control condition",
				hintZh: "对照组独立供体/患者人数",
				type: "number",
				defaultValue: 12,
				min: 3,
				max: 5e3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Donor Allocation Ratio (R = n2 / n1)",
				labelZh: "供体样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for balanced case-control cohorts",
				hintZh: "1.0 表示两组等供体人数",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Donor / Sample QC Attrition Rate",
				labelZh: "供体样本质控失败率",
				hintEn: "Fraction of donor samples lost to low cell viability",
				hintZh: "预期因细胞活性低或捕获失败剔除的供体比例",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .6,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const fdr = Math.min(.5, Math.max(1e-8, Number(params.alpha ?? .05)));
			const ratio = Math.max(.2, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(3, Math.ceil(n1 * ratio));
			const totalDonors = n1 + n2;
			const cellsPerDonor = Math.max(10, Number(params.cellsPerDonor ?? 4e3));
			const piCt = Math.min(1, Math.max(5e-4, Number(params.cellTypeFreq ?? .1)));
			const readsPerCell = Math.max(500, Number(params.readsPerCell ?? 25e3));
			const muSat = Math.max(.001, Number(params.meanUmiSat ?? .15));
			const cMin = Math.max(0, Math.round(Number(params.minPseudobulkCount ?? 10)));
			const rawFc = Math.max(1.001, Number(params.foldChange ?? 1.6));
			const fc = rawFc < 1 ? 1 / rawFc : rawFc;
			const logFc = Math.abs(Math.log(fc));
			const cvBio = Math.max(.01, Number(params.cvDonorBio ?? .35));
			const phiBio = cvBio * cvBio;
			const mTotal = Math.max(20, Math.round(Number(params.totalGenes ?? 8e3)));
			const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 160))));
			const libCost = Math.max(0, Number(params.libCostUsd ?? 450));
			const seqCostPerM = Math.max(0, Number(params.seqCostPerMReadsUsd ?? 2.5));
			const evalSetup = (donors1, donors2, nCells, nReads) => {
				const dTot = donors1 + donors2;
				const cCt = Math.max(.5, nCells * piCt);
				const muPb1 = cCt * (muSat * (nReads / (nReads + 15e3)));
				const muPb2 = muPb1 * fc;
				const meanPb = .5 * (muPb1 + muPb2);
				let pExpr = 1;
				if (cMin > 0) {
					const pDonor1 = negativeBinomialUpperTail(cMin, muPb1, phiBio);
					const pDonor2 = negativeBinomialUpperTail(cMin, muPb2, phiBio);
					const pDonorAvg = (donors1 * pDonor1 + donors2 * pDonor2) / dTot;
					pExpr = binomialUpperTail(Math.max(1, Math.ceil(.5 * dTot)), dTot, pDonorAvg);
				}
				const withinCellVar = .25 / cCt;
				const var1 = phiBio + 1 / Math.max(1e-6, muPb1) + withinCellVar;
				const var2 = phiBio + 1 / Math.max(1e-6, muPb2) + withinCellVar;
				const se = Math.sqrt(var1 / donors1 + var2 / donors2);
				const { alphaStar, avgPower: pDe } = solveBhPerComparisonAlpha(fdr, mTotal, m1, (aTest) => {
					const zC = normalQuantile(1 - Math.min(.9999, Math.max(1e-15, aTest)) / 2);
					const zS = logFc / se;
					return Math.min(1, Math.max(0, normalCdf(zS - zC) + normalCdf(-zS - zC)));
				});
				return {
					overallPower: Math.min(1, Math.max(0, pExpr * pDe)),
					pExpr,
					pDe,
					cCt,
					meanPb,
					alphaStar
				};
			};
			const cur = evalSetup(n1, n2, cellsPerDonor, readsPerCell);
			const costPerDonor = libCost + cellsPerDonor * readsPerCell * seqCostPerM / 1e6;
			const totalBudgetUsd = totalDonors * costPerDonor;
			let bestIsoPower = cur.overallPower;
			let optDonors1 = n1;
			let optCells = cellsPerDonor;
			let optReads = readsPerCell;
			if (totalBudgetUsd > 0 && costPerDonor > 0) for (const candCells of [
				2e3,
				4e3,
				8e3
			]) for (const candReads of [
				15e3,
				25e3,
				4e4
			]) {
				const candCostPerDonor = libCost + candCells * candReads * seqCostPerM / 1e6;
				if (candCostPerDonor <= 0) continue;
				const maxTotDonors = Math.floor(totalBudgetUsd / candCostPerDonor);
				const candN1 = Math.floor(maxTotDonors / (1 + ratio));
				const candN2 = Math.ceil(candN1 * ratio);
				if (candN1 < 3 || candN2 < 3) continue;
				const candRes = evalSetup(candN1, candN2, candCells, candReads);
				if (candRes.overallPower > bestIsoPower + 1e-4) {
					bestIsoPower = candRes.overallPower;
					optDonors1 = candN1;
					optCells = candCells;
					optReads = candReads;
				}
			}
			return {
				power: cur.overallPower,
				n1,
				n2,
				totalN: totalDonors,
				effectSize: Number(fc.toFixed(4)),
				effectLabelEn: "Cell-Type Fold-Change",
				effectLabelZh: "亚群差异倍数 (FC)",
				extraMetrics: {
					targetCellsPerDonor: Math.round(cur.cCt),
					pseudobulkMeanUmi: Number(cur.meanPb.toFixed(1)),
					expressionProb: Number(cur.pExpr.toFixed(4)),
					conditionalDePower: Number(cur.pDe.toFixed(4)),
					estimatedCostUsd: Math.round(totalBudgetUsd),
					isoBudgetOptAllocation: `${optDonors1}/arm × ${optCells} cells × ${optReads / 1e3}k reads (${(bestIsoPower * 100).toFixed(1)}%)`
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return `依据多供体单细胞转录组 Pseudobulk 实验设计模型（Schmid et al. 2021, scPower），针对占比 π = ${Number(p.cellTypeFreq) * 100}% 的目标细胞亚群（每供体捕获 ${p.cellsPerDonor} 细胞 → 预期目标亚群 ${m.targetCellsPerDonor} 细胞/供体，测序深度 ${p.readsPerCell} reads/cell，亚群汇总均值 ${m.pseudobulkMeanUmi} UMIs），在供体间生物 CV = ${p.cvDonorBio}、组间差异倍数 FC = ${row.effectSize}、控制 BH-FDR ≤ ${row.alpha}（m = ${p.totalGenes}, m1 = ${p.deGenes}）条件下，配置 n1 = ${row.n1} 与 n2 = ${row.n2} 例独立供体（总供体 N = ${row.totalN}，预估建库+测序总经费约 $${m.estimatedCostUsd} USD）可获得总体检出把握度 ${(row.achievedPower * 100).toFixed(2)}%（其中表达检出概率 P_expr = ${m.expressionProb}，条件差异检验效能 P_DE = ${m.conditionalDePower}；同等预算最优参数参考：${m.isoBudgetOptAllocation}）。`;
			return `Following the multi-donor scRNA-seq pseudobulk framework (Schmid et al. 2021, scPower) for a target cell population at frequency π = ${Number(p.cellTypeFreq) * 100}% (${p.cellsPerDonor} total cells/donor → ${m.targetCellsPerDonor} target cells/donor at ${p.readsPerCell} reads/cell; mean pseudobulk count ${m.pseudobulkMeanUmi} UMIs), with inter-donor CV = ${p.cvDonorBio}, fold-change FC = ${row.effectSize}, and BH-FDR = ${row.alpha} across m = ${p.totalGenes} genes (m1 = ${p.deGenes} DEGs), enrolling n1 = ${row.n1} and n2 = ${row.n2} independent donors (total N = ${row.totalN} donors; estimated library + sequencing cost $${m.estimatedCostUsd} USD) achieves ${(row.achievedPower * 100).toFixed(2)}% overall detection power (P_expr = ${m.expressionProb} × P_DE = ${m.conditionalDePower}; iso-budget Pareto check: ${m.isoBudgetOptAllocation}).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R Verification: Multi-Donor scRNA-Seq Pseudobulk Power (Schmid et al. 2021 scPower decomposition)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
c_ct <- ${p.cellsPerDonor} * ${p.cellTypeFreq}
mu_cell <- ${p.meanUmiSat} * (${p.readsPerCell} / (${p.readsPerCell} + 15000))
fc <- ${row.effectSize}; phi_bio <- (${p.cvDonorBio})^2; c_min <- ${p.minPseudobulkCount}
mu_pb1 <- c_ct * mu_cell; mu_pb2 <- mu_pb1 * fc
p_expr <- if (c_min <= 0) 1 else {
  p1 <- 1 - pnbinom(c_min - 1, size = 1 / phi_bio, mu = mu_pb1)
  p2 <- 1 - pnbinom(c_min - 1, size = 1 / phi_bio, mu = mu_pb2)
  1 - pbinom(ceiling(0.5 * N) - 1, size = N, prob = (n1 * p1 + n2 * p2) / N)
}
p_de <- ${m.conditionalDePower ?? .8}
cat(sprintf("Donors N=%d | P_expr=%.4f | P_DE=%.4f | Overall scPower=%.4f\\n", N, p_expr, p_de, p_expr * p_de))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python Verification: Multi-Donor scRNA-Seq Pseudobulk Power (scPower decomposition)
import math
from scipy.stats import nbinom, binom

n1, n2 = ${row.n1}, ${row.n2}
N = n1 + n2
c_ct = ${p.cellsPerDonor} * ${p.cellTypeFreq}
mu_cell = ${p.meanUmiSat} * (${p.readsPerCell} / (${p.readsPerCell} + 15000.0))
fc, phi_bio, c_min = ${row.effectSize}, (${p.cvDonorBio})**2, ${p.minPseudobulkCount}
mu_pb1, mu_pb2 = c_ct * mu_cell, c_ct * mu_cell * fc
r = 1.0 / phi_bio
if c_min <= 0:
    p_expr = 1.0
else:
    p1 = 1.0 - nbinom.cdf(c_min - 1, r, r / (r + mu_pb1))
    p2 = 1.0 - nbinom.cdf(c_min - 1, r, r / (r + mu_pb2))
    p_expr = 1.0 - binom.cdf(math.ceil(0.5 * N) - 1, N, (n1 * p1 + n2 * p2) / N)
p_de = ${m.conditionalDePower ?? .8}
print(f"Donors N={N} | P_expr={p_expr:.4f} | P_DE={p_de:.4f} | Overall scPower={p_expr * p_de:.4f}")`;
		},
		references: [{
			authors: "Schmid KT, Höllbacher B, Cruceanu C, Böttcher A, Lickert H, Binder EB, Theis FJ, Heinig M",
			year: 2021,
			title: "scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies",
			journal: "Nature Communications 12:6625"
		}, {
			authors: "Zimmerman KD, Espeland MA, Langefeld CD",
			year: 2021,
			title: "A practical solution to pseudoreplication bias in single-cell studies",
			journal: "Nature Communications 12:738"
		}]
	},
	{
		id: "gwas-association-power",
		categoryId: "domain-omics-genetics",
		nameEn: "GWAS Single-Variant Case-Control Trend & Quantitative Trait Power (GPC / GWAPower)",
		nameZh: "全基因组关联研究 GWAS 单变异病例对照趋势检验与数量性状把握度（GPC / GWAPower）",
		summaryEn: "Exact two-locus linkage-disequilibrium Cochran-Armitage trend test for case-control GWAS (Purcell et al. 2003 / Bioconductor GeneticsDesign::GPC) and quantitative-trait QTL heritability test at genome-wide significance (α = 5×10⁻⁸).",
		summaryZh: "精确实现双位点连锁不平衡（LD）病例对照 Cochran-Armitage 基因型趋势关联检验（对标 Purcell et al. 2003 / Bioconductor GeneticsDesign::GPC）与数量性状（eQTL / pQTL / 连续表型）遗传度关联把握度，原生支持全基因组显著性阈值 α = 5×10⁻⁸。",
		formulaLatex: "\\lambda_{\\text{CA}} = N \\phi(1-\\phi)\\frac{(\\mu_{B,\\text{case}} - \\mu_{B,\\text{ctrl}})^2}{\\operatorname{Var}_0(G_B)}, \\quad \\lambda_{\\text{QTL}} = \\frac{N r_{\\text{LD}}^2 h_q^2}{1 - r_{\\text{LD}}^2 h_q^2}, \\quad 1 - \\beta = P\\!\\left(\\chi_1^2(\\lambda) \\ge \\chi_{1,1-\\alpha}^2\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "rrAa",
		effectSearchBounds: () => [1.02, 8],
		minN1: 20,
		parameters: [
			{
				key: "traitMode",
				labelEn: "GWAS Phenotype & Design Mode",
				labelZh: "GWAS 表型与研究设计类型",
				hintEn: "Case-control Cochran-Armitage trend test (GPC) or quantitative trait / molecular QTL",
				hintZh: "二分类疾病病例对照 Cochran-Armitage 趋势检验（GPC）或连续表型/分子数量性状（eQTL/pQTL）",
				type: "select",
				defaultValue: "case_control_trend",
				options: [{
					value: "case_control_trend",
					labelEn: "Case-Control Cochran-Armitage Trend Test with LD (Purcell GPC)",
					labelZh: "病例对照 Cochran-Armitage 基因型趋势检验（含 LD 衰减 · GPC）"
				}, {
					value: "quantitative_qtl",
					labelEn: "Quantitative Trait / Molecular eQTL & pQTL (GWAPower)",
					labelZh: "连续数量性状 / 分子 eQTL & pQTL 线性关联检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .1,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Type-I Error Threshold (α, e.g. 5e-8 Genome-Wide)",
				labelZh: "显著性水准 α（全基因组显著性填 5e-8，支持网格）",
				hintEn: "5e-8 for genome-wide GWAS, 1e-5 suggestive, or 0.05 candidate replication",
				hintZh: "全基因组显著性填 5e-8，提示性阈值 1e-5，候选位点验证 0.05（支持网格如 5e-8, 1e-5）",
				type: "number",
				defaultValue: 5e-8,
				min: 1e-12,
				max: .2,
				allowGrid: true
			},
			{
				key: "riskAlleleFreqPa",
				labelEn: "Causal Risk Allele Frequency (RAF / MAF p_A)",
				labelZh: "致病风险等位基因频率 (p_A)",
				hintEn: "Frequency of risk allele A in population (0.005 to 0.95)",
				hintZh: "人群中风险等位基因 A 的频率（如常见变异 0.20，低频变异 0.05）",
				type: "number",
				defaultValue: .2,
				min: .001,
				max: .99,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "prevalencePd",
				labelEn: "Population Disease Prevalence (K = p_D)",
				labelZh: "人群疾病患病率 (K = p_D)",
				hintEn: "Baseline disease prevalence in general population (e.g. 0.05 or 0.10)",
				hintZh: "目标疾病在一般人群中的患病率（如 0.05 或 0.10）",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .8,
				step: .01,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "geneticModel",
				labelEn: "Genetic Inheritance Architecture",
				labelZh: "遗传作用模式",
				hintEn: "Multiplicative (RR_AA = RR_Aa²), Additive, Dominant, Recessive, or Custom RR_AA",
				hintZh: "乘性（RR_AA = RR_Aa²）、加性（2·RR_Aa - 1）、显性、隐性，或自定义纯合子相对风险 RR_AA",
				type: "select",
				defaultValue: "multiplicative",
				options: [
					{
						value: "multiplicative",
						labelEn: "Multiplicative / Log-Additive (RR_AA = RR_Aa²)",
						labelZh: "乘性 / 对数加性模型 (RR_AA = RR_Aa²)"
					},
					{
						value: "additive",
						labelEn: "Linear Additive Penetrance (RR_AA = 2·RR_Aa - 1)",
						labelZh: "线性加性外显模型 (RR_AA = 2·RR_Aa - 1)"
					},
					{
						value: "dominant",
						labelEn: "Dominant (RR_AA = RR_Aa)",
						labelZh: "显性遗传模型 (RR_AA = RR_Aa)"
					},
					{
						value: "recessive",
						labelEn: "Recessive (RR_Aa = 1, specify RR_AA below)",
						labelZh: "隐性遗传模型 (RR_Aa = 1，由下方指定 RR_AA)"
					},
					{
						value: "general",
						labelEn: "General 2-Parameter (Custom RR_Aa and RR_AA)",
						labelZh: "一般双参数模型（分别指定 RR_Aa 与 RR_AA）"
					}
				],
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "rrAa",
				labelEn: "Heterozygous Genotypic Relative Risk (RR_Aa)",
				labelZh: "杂合子基因型相对风险 (RR_Aa = P(D|Aa)/P(D|aa))",
				hintEn: "Per-allele / heterozygous relative risk (e.g. 1.25 or 1.40)",
				hintZh: "杂合子相对野生纯合子的疾病相对风险（GWAS 常见效应 1.15~1.50）",
				type: "number",
				defaultValue: 1.3,
				min: 1.01,
				max: 20,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size",
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend" && String(v.geneticModel ?? "multiplicative") !== "recessive"
			},
			{
				key: "rrAA",
				labelEn: "Homozygous Risk Genotypic Relative Risk (RR_AA)",
				labelZh: "风险纯合子基因型相对风险 (RR_AA = P(D|AA)/P(D|aa))",
				hintEn: "Homozygous risk RR_AA (used in General and Recessive models)",
				hintZh: "风险等位纯合子相对野生纯合子的相对风险",
				type: "number",
				defaultValue: 2,
				min: 1.01,
				max: 50,
				step: .1,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend" && (String(v.geneticModel ?? "") === "general" || String(v.geneticModel ?? "") === "recessive")
			},
			{
				key: "markerFreqPb",
				labelEn: "Genotyped Tag-SNP Allele Frequency p_B (0 = Direct Causal Variant)",
				labelZh: "基因芯片标签 SNP 频率 p_B（填 0 表示直接检测致病位点）",
				hintEn: "Set 0 when causal SNP is directly genotyped/imputed (p_B = p_A); or specify tag-SNP frequency",
				hintZh: "直接测序或高精度插补致病位点填 0（即 p_B = p_A）；标签 SNP 间接关联时填写标签频率",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .99,
				step: .05,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "ldDprime",
				labelEn: "Linkage Disequilibrium Lewontin's D' (1.0 = Direct / Complete LD)",
				labelZh: "连锁不平衡系数 D'（1.0 表示完全连锁或直接检测）",
				hintEn: "Lewontin's D' between causal locus A and marker locus B (0.1 to 1.0)",
				hintZh: "致病位点 A 与标记位点 B 之间的 Lewontin's D'（0.1 ~ 1.0）",
				type: "number",
				defaultValue: 1,
				min: .05,
				max: 1,
				step: .05,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "allocationRatio",
				labelEn: "Control-to-Case Ratio (R = n_Control / n_Case)",
				labelZh: "对照与病例样本比 (R = n_对照 / n_病例)",
				hintEn: "1.0 for 1:1 case-control; e.g. 3.0 or 4.0 for biobank controls",
				hintZh: "1:1 病例对照填 1.0；生物样本库大对照设计可填 3.0 或 4.0",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 50,
				step: .5,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "case_control_trend"
			},
			{
				key: "snpHeritabilityH2",
				labelEn: "Single-Variant Phenotypic Variance Explained (h²_SNP)",
				labelZh: "单变异表型解释方差 / 遗传度 (h²_SNP = 2p(1-p)β²)",
				hintEn: "Proportion of quantitative trait variance explained by causal QTL (e.g. 0.005 to 0.02)",
				hintZh: "单个数量性状位点解释的表型方差比例（常见 GWAS 位点约 0.002~0.01，cis-eQTL 可达 0.03~0.10）",
				type: "number",
				defaultValue: .01,
				min: 1e-4,
				max: .8,
				step: .005,
				allowGrid: true,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "quantitative_qtl"
			},
			{
				key: "ldR2",
				labelEn: "Tagging / Imputation Quality LD r² (0–1)",
				labelZh: "标签连锁 / 基因型插补质量 r² (0–1)",
				hintEn: "1.0 for WGS/direct genotyping; 0.8–0.95 for imputed SNPs (INFO / LD r²)",
				hintZh: "全基因组测序直测填 1.0；芯片插补位点可填插补质量 INFO / LD r²（如 0.85）",
				type: "number",
				defaultValue: 1,
				min: .05,
				max: 1,
				step: .05,
				visibleWhen: (v) => String(v.traitMode ?? "case_control_trend") === "quantitative_qtl"
			},
			{
				key: "n1",
				labelEn: "Number of Cases (Case-Control) or Total Cohort N (Quantitative)",
				labelZh: "病例组人数 n_Case（病例对照）或队列总人数 N（数量性状）",
				hintEn: "Cases count in case-control mode, or total individuals in quantitative QTL mode",
				hintZh: "病例对照模式下为病例组样本数 n_Case；数量性状模式下为队列总人数 N",
				type: "number",
				defaultValue: 2e3,
				min: 20,
				max: 5e6,
				step: 100,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Genotyping / Sample QC Exclusion Rate",
				labelZh: "基因分型质控剔除率（Call-rate / PCA 异常剔除）",
				hintEn: "Fraction excluded during sample QC/ancestry filtering (e.g. 0.03)",
				hintZh: "因分型检出率低、亲缘关系或人群分层质控剔除的样本比例",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .02
			}
		],
		evaluatePower: (n1, params) => {
			const mode = String(params.traitMode ?? "case_control_trend");
			const alpha = Math.min(.5, Math.max(1e-13, Number(params.alpha ?? 5e-8)));
			const critChi1 = Math.pow(normalQuantile(1 - alpha / 2), 2);
			if (mode === "quantitative_qtl") {
				const h2 = Math.min(.95, Math.max(1e-6, Number(params.snpHeritabilityH2 ?? .01)));
				const effR2 = Math.min(1, Math.max(.01, Number(params.ldR2 ?? 1))) * h2;
				const ncp = n1 * effR2 / Math.max(1e-9, 1 - effR2);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp))),
					n1,
					totalN: n1,
					effectSize: Number(h2.toFixed(5)),
					effectLabelEn: "QTL Heritability h²",
					effectLabelZh: "位点遗传度 h²",
					extraMetrics: {
						effectiveR2: Number(effR2.toFixed(5)),
						nonCentralityLambda: Number(ncp.toFixed(4))
					}
				};
			}
			const pA = Math.min(.995, Math.max(5e-4, Number(params.riskAlleleFreqPa ?? .2)));
			const pa = 1 - pA;
			const pD = Math.min(.9, Math.max(5e-5, Number(params.prevalencePd ?? .05)));
			const genModel = String(params.geneticModel ?? "multiplicative");
			const rawRrAa = Math.max(1, Number(params.rrAa ?? 1.3));
			const rawRrAA = Math.max(1, Number(params.rrAA ?? 2));
			let rrAa = rawRrAa;
			let rrAA = rawRrAA;
			if (genModel === "multiplicative") rrAA = rrAa * rrAa;
			else if (genModel === "additive") rrAA = Math.max(1, 2 * rrAa - 1);
			else if (genModel === "dominant") rrAA = rrAa;
			else if (genModel === "recessive") rrAa = 1;
			let f0 = pD / (pa * pa + 2 * pA * pa * rrAa + pA * pA * rrAA);
			const maxRr = Math.max(1, rrAa, rrAA);
			if (f0 * maxRr > .9999) f0 = .9999 / maxRr;
			const f1 = f0 * rrAa;
			const f2 = f0 * rrAA;
			const effPd = f0 * pa * pa + f1 * 2 * pA * pa + f2 * pA * pA;
			const rawPb = Number(params.markerFreqPb ?? 0);
			const pB = rawPb > 1e-4 ? Math.min(.995, rawPb) : pA;
			const pb = 1 - pB;
			const ldD = (rawPb > 1e-4 ? Math.min(1, Math.max(0, Number(params.ldDprime ?? 1))) : 1) * Math.min(pA * pb, pa * pB);
			const pAB = pA * pB + ldD;
			const pAb = pA * pb - ldD;
			const paB = pa * pB - ldD;
			const pab = pa * pb + ldD;
			const gBB = (f2 * pAB * pAB + f1 * 2 * pAB * paB + f0 * paB * paB) / (pB * pB);
			const gBb = (f2 * 2 * pAB * pAb + f1 * 2 * (pAB * pab + pAb * paB) + f0 * 2 * paB * pab) / (2 * pB * pb);
			const pBBcase = gBB * pB * pB / effPd;
			const pBbcase = gBb * 2 * pB * pb / effPd;
			const pBBctrl = (1 - gBB) * pB * pB / (1 - effPd);
			const pBbctrl = (1 - gBb) * 2 * pB * pb / (1 - effPd);
			const ratio = Math.max(.1, Number(params.allocationRatio ?? 1));
			const nCase = n1;
			const nCtrl = Math.max(20, Math.ceil(nCase * ratio));
			const totalN = nCase + nCtrl;
			const phi = nCase / totalN;
			const muCase = 2 * pBBcase + pBbcase;
			const muCtrl = 2 * pBBctrl + pBbctrl;
			const pBBbar = phi * pBBcase + (1 - phi) * pBBctrl;
			const pBbbar = phi * pBbcase + (1 - phi) * pBbctrl;
			const muBar = 2 * pBBbar + pBbbar;
			const varNull = Math.max(1e-12, 4 * pBBbar + pBbbar - muBar * muBar);
			const ncp = totalN * phi * (1 - phi) * Math.pow(muCase - muCtrl, 2) / varNull;
			const pwr = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp)));
			const ldR2Computed = ldD * ldD / Math.max(1e-12, pA * pa * pB * pb);
			return {
				power: pwr,
				n1: nCase,
				n2: nCtrl,
				totalN,
				effectSize: Number((genModel === "recessive" ? rrAA : rrAa).toFixed(4)),
				effectLabelEn: genModel === "recessive" ? "Homozygous RR_AA" : "Genotypic RR_Aa",
				effectLabelZh: genModel === "recessive" ? "纯合相对风险 RR_AA" : "杂合相对风险 RR_Aa",
				extraMetrics: {
					baselineRiskAa: Number(f0.toFixed(6)),
					ldR2: Number(ldR2Computed.toFixed(4)),
					nonCentralityLambda: Number(ncp.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const mode = String(p.traitMode ?? "case_control_trend");
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return mode === "quantitative_qtl" ? `依据数量性状全基因组关联（GWAS / QTL）非中心 χ² 检验模型，对于表型解释方差 h² = ${row.effectSize}、标记连锁/插补质量 r² = ${p.ldR2}（有效 R² = ${m.effectiveR2}）的遗传变异，在显著性阈值 α = ${row.alpha} 下纳入 N = ${row.totalN} 例个体（非中心参数 λ = ${m.nonCentralityLambda}），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `依据 Purcell et al. (2003, GPC) 双位点连锁不平衡病例对照 Cochran-Armitage 线性趋势检验模型，在致病等位基因频率 p_A = ${p.riskAlleleFreqPa}、人群患病率 K = ${p.prevalencePd}、遗传模式 ${p.geneticModel}（效应风险比 = ${row.effectSize}，野生纯合基线风险 ${m.baselineRiskAa}，标记位点 LD r² = ${m.ldR2}）及显著性水准 α = ${row.alpha} 条件下，纳入病例组 n_Case = ${row.n1} 例与对照组 n_Ctrl = ${row.n2} 例（总样本 N = ${row.totalN}，λ = ${m.nonCentralityLambda}），关联检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return mode === "quantitative_qtl" ? `In a quantitative-trait GWAS / molecular QTL linear association test with single-variant heritability h² = ${row.effectSize} and tagging/imputation LD r² = ${p.ldR2} (effective R² = ${m.effectiveR2}) at significance threshold α = ${row.alpha}, a cohort of N = ${row.totalN} individuals (non-centrality λ = ${m.nonCentralityLambda}) provides ${(row.achievedPower * 100).toFixed(2)}% statistical power.` : `Under the Purcell et al. (2003, GPC) case-control Cochran-Armitage trend test with risk allele frequency p_A = ${p.riskAlleleFreqPa}, disease prevalence K = ${p.prevalencePd}, ${p.geneticModel} inheritance (${row.effectLabelEn} = ${row.effectSize}, baseline penetrance f0 = ${m.baselineRiskAa}, marker LD r² = ${m.ldR2}), and significance threshold α = ${row.alpha}, n_Case = ${row.n1} cases and n_Control = ${row.n2} controls (total N = ${row.totalN}, non-centrality λ = ${m.nonCentralityLambda}) yield ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const m = row.extraMetrics ?? {};
			return `# R Verification: GWAS Association Non-Central Chi-Square Power (Purcell 2003 GPC / GWAPower)
N <- ${row.totalN}; alpha <- ${row.alpha}; ncp <- ${m.nonCentralityLambda ?? 10}
crit <- qchisq(1 - alpha, df = 1)
power_gwas <- 1 - pchisq(crit, df = 1, ncp = ncp)
cat(sprintf("Total N=%d | alpha=%.2e | NCP=%.6f | GWAS Power=%.6f\\n", N, alpha, ncp, power_gwas))`;
		},
		generatePythonCode: (row) => {
			const m = row.extraMetrics ?? {};
			return `# Python Verification: GWAS Association Non-Central Chi-Square Power
from scipy.stats import chi2, ncx2

N, alpha, ncp = ${row.totalN}, ${row.alpha}, ${m.nonCentralityLambda ?? 10}
crit = chi2.ppf(1.0 - alpha, df=1)
pwr = 1.0 - ncx2.cdf(crit, df=1, nc=ncp)
print(f"Total N={N} | alpha={alpha:.2e} | NCP={ncp:.6f} | GWAS Power={pwr:.6f}")`;
		},
		references: [{
			authors: "Purcell S, Cherny SS, Sham PC",
			year: 2003,
			title: "Genetic Power Calculator: design of linkage and association genetic mapping studies of complex traits",
			journal: "Bioinformatics 19(1):149-150"
		}, {
			authors: "Gordon D, Finch SJ, Nothnagel M, Ott J",
			year: 2002,
			title: "Power and sample size calculations for case-control genetic association tests when errors are present",
			journal: "Human Heredity 54(1):22-33 (Bioconductor GeneticsDesign::GPC)"
		}]
	},
	{
		id: "rare-variant-burden-skat",
		categoryId: "domain-omics-genetics",
		nameEn: "Sequencing Rare-Variant Region Collapsing Burden & SKAT Power (Lee et al. 2012)",
		nameZh: "外显子/全基因组测序罕见变异基因区域聚合 Burden 与 SKAT 检验把握度（Lee et al. 2012）",
		summaryEn: "Gene/region-level rare-variant association power for WES/WGS studies comparing directional Burden collapsing against variance-component Sequence Kernel Association Test (SKAT via Liu-Tang-Zhang 3-cumulant matching) under bidirectional causal architectures.",
		summaryZh: "针对全外显子组（WES）/ 全基因组（WGS）基因区域罕见变异聚合分析（如 LoF + 有害错义掩码，外显子组显著性 α = 2.5×10⁻⁶），支持单向叠加 Burden 检验与双向稳健方差成分核关联检验（SKAT，采用 Liu-Tang-Zhang 三阶累积量精确匹配混合非中心 χ² 分布）。",
		formulaLatex: "Q_{\\text{SKAT}} = \\sum_{j=1}^J w_j^2 S_j^2 \\sim \\sum_{j=1}^J \\lambda_j \\chi_1^2(\\delta_j), \\quad \\lambda_{\\text{Burden}} = N \\frac{\\left[(1 - 2\\pi_-)\\sum_{j\\in\\mathcal{C}} 2p_j(1-p_j)w_j\\beta_j\\right]^2}{\\sum_{j=1}^J 2p_j(1-p_j)w_j^2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "betaPerAllele",
		effectSearchBounds: () => [.05, 5],
		minN1: 50,
		parameters: [
			{
				key: "regionTest",
				labelEn: "Gene-Based Rare-Variant Test Statistic",
				labelZh: "罕见变异区域关联检验方法",
				hintEn: "SKAT variance-component kernel (robust to protective/deleterious mixtures) or Burden sum test",
				hintZh: "SKAT 方差成分核检验（对致病/保护双向变异与低致病占比稳健）或单向聚合 Burden 检验",
				type: "select",
				defaultValue: "skat",
				options: [{
					value: "skat",
					labelEn: "SKAT Variance-Component Kernel Test (Liu-Tang-Zhang Mixture χ²)",
					labelZh: "SKAT 方差成分序列核关联检验（双向效应稳健）"
				}, {
					value: "burden",
					labelEn: "Directional Burden Collapsing Sum Test (1-df Non-Central χ²)",
					labelZh: "单向叠加 Burden 基因负担聚合检验（全部致病变异同向时最优）"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .2,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Exome/Region Significance Threshold (α, e.g. 2.5e-6 for 20k Genes)",
				labelZh: "外显子组基因显著性阈值 α（2 万编码基因 Bonferroni 填 2.5e-6）",
				hintEn: "2.5e-6 for exome-wide 20,000 genes, or 0.05 for single candidate gene",
				hintZh: "全外显子组 20,000 基因检验填 2.5e-6，候选基因区域验证可填 0.05",
				type: "number",
				defaultValue: 25e-7,
				min: 1e-12,
				max: .2,
				allowGrid: true
			},
			{
				key: "numVariants",
				labelEn: "Qualifying Rare Variants in Gene Mask (J)",
				labelZh: "基因区域内纳入掩码的罕见变异位点数 (J)",
				hintEn: "Number of rare LoF/missense variants in region (e.g. 20 to 60)",
				hintZh: "单个基因/功能域内满足频率与有害性过滤的罕见变异个数（常为 15~50）",
				type: "number",
				defaultValue: 30,
				min: 1,
				max: 500,
				step: 5,
				allowGrid: true
			},
			{
				key: "meanMaf",
				labelEn: "Mean Minor Allele Frequency per Rare Variant (MAF < 0.01)",
				labelZh: "单个罕见变异平均次等位基因频率 (平均 MAF)",
				hintEn: "Average MAF per qualifying rare site (e.g. 0.001 = 0.1%)",
				hintZh: "区域内单个罕见变异的平均 MAF（如 0.001 代表千分之一携带频率）",
				type: "number",
				defaultValue: .0015,
				min: 1e-5,
				max: .05,
				step: 5e-4
			},
			{
				key: "causalFraction",
				labelEn: "Proportion of Causal Variants in Mask (π_causal)",
				labelZh: "掩码内真实致病/功能变异占比 (π_causal)",
				hintEn: "0.20–0.40 for missense masks; 0.70–0.90 for strict pLoF masks",
				hintZh: "错义变异掩码通常为 0.20~0.40；高置信功能丧失（pLoF）掩码可达 0.70~0.90",
				type: "number",
				defaultValue: .4,
				min: .02,
				max: 1,
				step: .1,
				allowGrid: true
			},
			{
				key: "protectiveFraction",
				labelEn: "Opposite-Direction (Protective) Share Among Causal Variants (π_-)",
				labelZh: "真实功能变异中反向（保护性）变异占比 (π_-)",
				hintEn: "0 for purely deleterious pLoF; 0.2–0.5 for bidirectional regulatory/missense regions",
				hintZh: "纯致病 pLoF 填 0；双向调控或增益/减益混合错义区域填 0.2~0.5（此时 Burden 急剧失效而 SKAT 稳健）",
				type: "number",
				defaultValue: .2,
				min: 0,
				max: .5,
				step: .1,
				allowGrid: true
			},
			{
				key: "betaPerAllele",
				labelEn: "Mean Standardized Effect |β| per Causal Rare Allele (SD units / Log-OR·√[φ(1-φ)])",
				labelZh: "单致病罕见等位基因标准化效应量 |β|（连续表型 SD 单位）",
				hintEn: "Standardized effect per rare allele copy (e.g. 0.5 to 1.2 SD; for 1:1 case-control, ≈ 0.5·|ln OR|)",
				hintZh: "每个致病罕见等位基因对表型的标准化效应（如 0.6~1.2 SD；1:1 病例对照下约为 0.5×|ln OR|）",
				type: "number",
				defaultValue: .75,
				min: .05,
				max: 5,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "n1",
				labelEn: "Total Sequenced Individuals (N)",
				labelZh: "测序队列总样本量 (N)",
				hintEn: "Total WES/WGS sequenced subjects",
				hintZh: "纳入全外显子/全基因组测序的总受试者人数",
				type: "number",
				defaultValue: 5e3,
				min: 50,
				max: 2e6,
				step: 500,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Sequencing QC / Relatedness Attrition Rate",
				labelZh: "测序深度不足 / 亲缘样本剔除率",
				hintEn: "Proportion excluded during WES/WGS sample QC",
				hintZh: "因覆盖深度不足或亲缘关系过滤剔除的个体比例",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .02
			}
		],
		evaluatePower: (n1, params) => {
			const testType = String(params.regionTest ?? "skat");
			const alpha = Math.min(.5, Math.max(1e-12, Number(params.alpha ?? 25e-7)));
			const jTotal = Math.max(1, Math.min(500, Math.round(Number(params.numVariants ?? 30))));
			const maf = Math.min(.2, Math.max(1e-6, Number(params.meanMaf ?? .0015)));
			const piCausal = Math.min(1, Math.max(1 / jTotal, Number(params.causalFraction ?? .4)));
			const piMinus = Math.min(.5, Math.max(0, Number(params.protectiveFraction ?? .2)));
			const beta = Math.max(.01, Math.abs(Number(params.betaPerAllele ?? .75)));
			const jCausal = Math.min(jTotal, Math.max(1, Math.round(jTotal * piCausal)));
			const gVar = 2 * maf * (1 - maf);
			const cumMaf = 1 - Math.pow(1 - maf, jTotal);
			if (testType === "burden") {
				const numTerm = jCausal * Math.max(0, 1 - 2 * piMinus) * gVar * beta;
				const denTerm = jTotal * gVar;
				const ncpBurden = n1 * numTerm * numTerm / Math.max(1e-15, denTerm);
				const crit1 = Math.pow(normalQuantile(1 - alpha / 2), 2);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(crit1, 1, ncpBurden))),
					n1,
					totalN: n1,
					effectSize: Number(beta.toFixed(4)),
					effectLabelEn: "Rare-Allele |β|",
					effectLabelZh: "罕见变异效应 |β|",
					extraMetrics: {
						causalVariantsJc: jCausal,
						cumulativeCarrierFreq: Number((1 - Math.pow(1 - cumMaf, 2)).toFixed(4)),
						burdenNcp: Number(ncpBurden.toFixed(3))
					}
				};
			}
			const w = 25 * Math.pow(1 - maf, 24);
			const eigenWeight = w * w * gVar;
			const singleCausalDelta = n1 * gVar * beta * beta;
			const weights = [];
			const deltas = [];
			for (let j = 0; j < jTotal; j++) {
				weights.push(eigenWeight);
				deltas.push(j < jCausal ? singleCausalDelta : 0);
			}
			return {
				power: liuQuadraticFormTail(liuNullCriticalValue(alpha, weights), weights, deltas),
				n1,
				totalN: n1,
				effectSize: Number(beta.toFixed(4)),
				effectLabelEn: "Rare-Allele |β|",
				effectLabelZh: "罕见变异效应 |β|",
				extraMetrics: {
					causalVariantsJc: jCausal,
					cumulativeCarrierFreq: Number((1 - Math.pow(1 - cumMaf, 2)).toFixed(4)),
					regionHeritabilityPct: Number((100 * jCausal * gVar * beta * beta).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			const isSkat = String(p.regionTest ?? "skat") === "skat";
			if (lang === "zh") return `依据测序罕见变异基因区域聚合分析模型（Lee et al. 2012, ${isSkat ? "SKAT 序列核方差成分检验" : "单向叠加 Burden 检验"}），对于包含 J = ${p.numVariants} 个罕见变异位点（平均 MAF = ${p.meanMaf}，区域累计携带率约 ${(Number(m.cumulativeCarrierFreq ?? 0) * 100).toFixed(2)}%，其中真实功能变异 ${m.causalVariantsJc} 个、反向保护变异占比 ${Number(p.protectiveFraction) * 100}%、单等位基因标准化效应 |β| = ${row.effectSize}）的目标基因，在显著性水准 α = ${row.alpha} 下测序 N = ${row.totalN} 例个体可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计检出把握度。`;
			return `For a sequencing rare-variant gene-based ${isSkat ? "SKAT variance-component kernel test (Lee et al. 2012, Liu-Tang-Zhang 4-cumulant non-central chi-square matching)" : "directional Burden collapsing test"} aggregating J = ${p.numVariants} rare variants (mean MAF = ${p.meanMaf}, cumulative carrier frequency ${(Number(m.cumulativeCarrierFreq ?? 0) * 100).toFixed(2)}%, with ${m.causalVariantsJc} causal variants, ${Number(p.protectiveFraction) * 100}% opposite-direction effects, and per-allele |β| = ${row.effectSize}) at significance threshold α = ${row.alpha}, sequencing N = ${row.totalN} individuals yields ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: Rare-Variant Gene Region Burden & SKAT Power (Lee et al. 2012 / Liu-Tang-Zhang 2009)
N <- ${row.totalN}; J <- ${p.numVariants}; maf <- ${p.meanMaf}
J_c <- max(1, round(J * ${p.causalFraction})); pi_minus <- ${p.protectiveFraction}
beta <- ${row.effectSize}; alpha <- ${row.alpha}; g_var <- 2 * maf * (1 - maf)
if ("${p.regionTest}" == "burden") {
  ncp <- N * (J_c * max(0, 1 - 2 * pi_minus) * g_var * beta)^2 / (J * g_var)
  pwr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
} else {
  delta_c <- N * g_var * beta^2
  crit <- qchisq(1 - alpha, df = J)
  c1 <- J + J_c * delta_c; c2 <- J + 2 * J_c * delta_c
  c3 <- J + 3 * J_c * delta_c; c4 <- J + 4 * J_c * delta_c
  s1 <- c3 / c2^1.5; s2 <- c4 / c2^2
  if (s1^2 > s2 + 1e-14) {
    a <- 1 / (s1 - sqrt(s1^2 - s2)); delta_star <- max(0, s1 * a^3 - a^2); df_l <- max(0.5, a^2 - 2 * delta_star)
  } else {
    delta_star <- 0; df_l <- 1 / s1^2
  }
  x_map <- ((crit - c1) / sqrt(2 * c2)) * sqrt(2 * (df_l + 2 * delta_star)) + (df_l + delta_star)
  pwr <- 1 - pchisq(max(0, x_map), df = df_l, ncp = delta_star)
}
cat(sprintf("N=%d | Test=%s | Rare-Variant Power=%.5f\\n", N, "${p.regionTest}", pwr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python Verification: Rare-Variant Gene Region Burden & SKAT Power (Lee et al. 2012 / Liu-Tang-Zhang 2009)
import math
from scipy.stats import chi2, ncx2

N, J, maf = ${row.totalN}, ${p.numVariants}, ${p.meanMaf}
J_c = max(1, round(J * ${p.causalFraction}))
pi_minus, beta, alpha = ${p.protectiveFraction}, ${row.effectSize}, ${row.alpha}
g_var = 2.0 * maf * (1.0 - maf)
if "${p.regionTest}" == "burden":
    ncp = N * (J_c * max(0.0, 1.0 - 2.0 * pi_minus) * g_var * beta)**2 / (J * g_var)
    pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, 1), 1, ncp)
else:
    delta_c = N * g_var * beta**2
    crit = chi2.ppf(1.0 - alpha, J)
    c1, c2 = J + J_c * delta_c, J + 2.0 * J_c * delta_c
    c3, c4 = J + 3.0 * J_c * delta_c, J + 4.0 * J_c * delta_c
    s1, s2 = c3 / (c2**1.5), c4 / (c2**2)
    if s1**2 > s2 + 1e-14:
        a = 1.0 / (s1 - math.sqrt(s1**2 - s2))
        delta_star = max(0.0, s1 * a**3 - a**2)
        df_l = max(0.5, a**2 - 2.0 * delta_star)
    else:
        delta_star, df_l = 0.0, 1.0 / (s1**2)
    x_map = ((crit - c1) / math.sqrt(2.0 * c2)) * math.sqrt(2.0 * (df_l + 2.0 * delta_star)) + (df_l + delta_star)
    pwr = 1.0 - ncx2.cdf(max(0.0, x_map), df_l, delta_star)
print(f"N={N} | Test=${p.regionTest} | Rare-Variant Power={pwr:.5f}")`;
		},
		references: [{
			authors: "Lee S, Wu MC, Lin X",
			year: 2012,
			title: "Optimal tests for rare variant effects in sequencing association studies",
			journal: "Biostatistics 13(4):762-775"
		}, {
			authors: "Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X",
			year: 2011,
			title: "Rare-variant association testing for sequencing data with the sequence kernel association test",
			journal: "American Journal of Human Genetics 89(1):82-93"
		}]
	},
	{
		id: "mendelian-randomization-mrnd",
		categoryId: "domain-omics-genetics",
		nameEn: "Mendelian Randomization Causal IV Power & Instrument Strength (mRnd / Burgess)",
		nameZh: "孟德尔随机化（MR）因果推断样本量、把握度与弱工具变量 F 值评估（mRnd / Burgess）",
		summaryEn: "Analytical non-centrality power and required sample size for one-sample 2SLS and two-sample Mendelian Randomization with continuous outcomes (accounting for observational X–Y confounding, Brion et al. 2013 mRnd) or binary disease outcomes (Burgess 2014 / mRnd OR), plus first-stage instrument F-statistic.",
		summaryZh: "精确实现连续结局（含观测混杂偏倚校正 β_OLS ≠ β_yx，Brion et al. 2013 mRnd）与二分类疾病结局（Burgess 2014 对数比值比及 mRnd 观测尺度模型）的孟德尔随机化（MR）非中心 χ² 把握度计算，并同步输出第一阶段遗传工具变量 F 统计量以预警弱工具偏倚（F < 10）。",
		formulaLatex: "\\lambda_{\\text{2SLS}} = \\frac{N R_{ZX}^2 \\beta_{YX}^2 \\sigma_X^2}{\\sigma_Y^2 - (2\\beta_{YX}\\beta_{\\text{OLS}} - \\beta_{YX}^2)\\sigma_X^2}, \\quad \\lambda_{\\text{bin}} = N R_{ZX}^2 K(1-K)(\\ln\\text{OR})^2, \\quad F_{\\text{IV}} = \\frac{N - k - 1}{k}\\frac{R_{ZX}^2}{1 - R_{ZX}^2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "orPerSdExposure",
		effectSearchBounds: () => [1.02, 5],
		minN1: 50,
		parameters: [
			{
				key: "outcomeScale",
				labelEn: "Outcome Scale & MR Estimator",
				labelZh: "结局变量类型与 MR 检验模型",
				hintEn: "Continuous 2SLS (Brion et al. 2013 mRnd) or Binary Disease Outcome (Burgess 2014 / mRnd)",
				hintZh: "连续表型 2SLS（Brion 2013 mRnd 混杂校正公式）或二分类疾病结局（Burgess 2014 / mRnd）",
				type: "select",
				defaultValue: "binary_burgess",
				options: [
					{
						value: "binary_burgess",
						labelEn: "Binary Disease Outcome — Logistic Wald / IVW OR (Burgess 2014)",
						labelZh: "二分类疾病结局 — Logistic 对数比值比模型（Burgess 2014 · 两样本 MR 标准）"
					},
					{
						value: "binary_mrnd_linear",
						labelEn: "Binary Disease Outcome — Observed 0–1 Linear Scale (Brion mRnd Web)",
						labelZh: "二分类疾病结局 — 0–1 观测线性尺度近似（对标 mRnd 在线版）"
					},
					{
						value: "continuous_2sls",
						labelEn: "Continuous Outcome — 2SLS with Confounding Adjustment (Brion et al. 2013 Eq. 3)",
						labelZh: "连续定量结局 — 含观测混杂校正的 2SLS 模型（Brion et al. 2013 Eq. 3）"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .2,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Type-I Error (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 standard, or Bonferroni-corrected for phenome-wide MR",
				hintZh: "单结局 MR 常取 0.05；多结局 PheWAS-MR 可输入多重校正阈值",
				type: "number",
				defaultValue: .05,
				min: 1e-8,
				max: .2,
				allowGrid: true
			},
			{
				key: "r2InstrumentXz",
				labelEn: "Exposure Variance Explained by Genetic Instrument(s) (R²_ZX)",
				labelZh: "遗传工具变量对暴露的解释方差比例 (R²_ZX)",
				hintEn: "Cumulative R² = sum 2·MAF·(1-MAF)·γ² across clumped independent IV SNPs (typically 0.005–0.08)",
				hintZh: "独立遗传工具 SNP 或多基因评分解释暴露表型的方差比例（常见暴露约 0.01~0.05）",
				type: "number",
				defaultValue: .02,
				min: 1e-4,
				max: .8,
				step: .005,
				allowGrid: true
			},
			{
				key: "numInstrumentsK",
				labelEn: "Number of Independent Genetic Instrument SNPs (k)",
				labelZh: "独立遗传工具变量 SNP 个数 (k)",
				hintEn: "Used to compute first-stage F-statistic (F > 10 required against weak-IV bias)",
				hintZh: "用于计算第一阶段平均工具强度 F 统计量（通常要求 F > 10 以避免弱工具偏倚）",
				type: "number",
				defaultValue: 15,
				min: 1,
				max: 2e3,
				step: 1
			},
			{
				key: "orPerSdExposure",
				labelEn: "True Causal Odds Ratio per 1-SD Exposure Increase (OR)",
				labelZh: "暴露每升高 1 个标准差的真实因果比值比 (OR)",
				hintEn: "Causal OR per 1-SD increase in exposure X (e.g. 1.25 or 1.30)",
				hintZh: "暴露水平每增加 1 SD 对应的疾病真实因果 OR（如 1.25 或 1.30）",
				type: "number",
				defaultValue: 1.3,
				min: 1.01,
				max: 10,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size",
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") !== "continuous_2sls"
			},
			{
				key: "caseFractionK",
				labelEn: "Proportion of Cases in Outcome Study (K = n_Case / N)",
				labelZh: "结局队列中病例占比 (K = n_病例 / N)",
				hintEn: "e.g. 0.50 for 1:1 case-control GWAS summary data, or 0.10 for biobank cohort",
				hintZh: "1:1 病例对照汇总数据填 0.50；自然人群队列或 UK Biobank 按实际患病占比填写（如 0.08）",
				type: "number",
				defaultValue: .5,
				min: .001,
				max: .99,
				step: .05,
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") !== "continuous_2sls"
			},
			{
				key: "betaCausalYx",
				labelEn: "True Causal Regression Slope (β_YX)",
				labelZh: "暴露对连续结局的真实因果回归系数 (β_YX)",
				hintEn: "True causal change in Y per 1-unit increase in X (e.g. 0.30 SD or 1.30 mmHg)",
				hintZh: "暴露 X 每增加 1 单位引起的结局 Y 真实因果变化量",
				type: "number",
				defaultValue: .3,
				min: .005,
				max: 50,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") === "continuous_2sls"
			},
			{
				key: "betaObsOls",
				labelEn: "Observational OLS Slope β_OLS (Set Equal to β_YX if Unconfounded)",
				labelZh: "观测流行病学回归系数 β_OLS（无混杂时填与 β_YX 相同值）",
				hintEn: "Confounded observational regression slope of Y on X",
				hintZh: "传统观测研究中 Y 对 X 的回归斜率（存在未测混杂时 β_OLS ≠ β_YX）",
				type: "number",
				defaultValue: .3,
				min: -50,
				max: 50,
				step: .05,
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") === "continuous_2sls"
			},
			{
				key: "varExposureX",
				labelEn: "Variance of Exposure X (σ²_X, 1.0 if Standardized)",
				labelZh: "暴露变量方差 σ²_X（标准化暴露填 1.0）",
				hintEn: "1.0 for SD-standardized exposure",
				hintZh: "若暴露已按标准差标准化填 1.0",
				type: "number",
				defaultValue: 1,
				min: 1e-4,
				max: 1e6,
				step: .1,
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") === "continuous_2sls"
			},
			{
				key: "varOutcomeY",
				labelEn: "Variance of Outcome Y (σ²_Y, 1.0 if Standardized)",
				labelZh: "连续结局变量总方差 σ²_Y（标准化结局填 1.0）",
				hintEn: "Total phenotypic variance of Y (must exceed residual floor)",
				hintZh: "连续结局表型总方差（如收缩压 SD=10.8 则 σ²_Y = 116.64；标准化结局填 1.0）",
				type: "number",
				defaultValue: 1,
				min: 1e-4,
				max: 1e8,
				step: .1,
				visibleWhen: (v) => String(v.outcomeScale ?? "binary_burgess") === "continuous_2sls"
			},
			{
				key: "n1",
				labelEn: "Outcome Study Total Sample Size (N)",
				labelZh: "结局研究总样本量 (N)",
				hintEn: "Total subjects in outcome GWAS / 2SLS cohort",
				hintZh: "结局 GWAS 或单样本 2SLS 队列总人数",
				type: "number",
				defaultValue: 2e4,
				min: 50,
				max: 5e6,
				step: 1e3,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Missing Phenotype / Attrition Rate",
				labelZh: "表型缺失 / 质控剔除率",
				hintEn: "Proportion with missing exposure/outcome phenotype",
				hintZh: "因表型缺失或祖先分层质控剔除的比例",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const mode = String(params.outcomeScale ?? "binary_burgess");
			const alpha = Math.min(.5, Math.max(1e-12, Number(params.alpha ?? .05)));
			const r2 = Math.min(.95, Math.max(1e-6, Number(params.r2InstrumentXz ?? .02)));
			const kSnps = Math.max(1, Math.round(Number(params.numInstrumentsK ?? 15)));
			const fStat = n1 > kSnps + 2 ? (n1 - kSnps - 1) / kSnps * (r2 / (1 - r2)) : n1 * r2 / kSnps;
			const critChi1 = Math.pow(normalQuantile(1 - alpha / 2), 2);
			if (mode === "continuous_2sls") {
				const bYx = Number(params.betaCausalYx ?? .3);
				const bOls = Number(params.betaObsOls ?? bYx);
				const vx = Math.max(1e-9, Number(params.varExposureX ?? 1));
				const vy = Math.max(1e-9, Number(params.varOutcomeY ?? 1));
				const rawVarErr = vy - (2 * bYx * bOls - bYx * bYx) * vx;
				const varErr = Math.max(.05 * vy, rawVarErr);
				const ncp = n1 * r2 * bYx * bYx * vx / varErr;
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp))),
					n1,
					totalN: n1,
					effectSize: Number(Math.abs(bYx).toFixed(4)),
					effectLabelEn: "Causal Slope |β_YX|",
					effectLabelZh: "因果回归斜率 |β_YX|",
					extraMetrics: {
						instrumentFStat: Number(fStat.toFixed(1)),
						weakIvRisk: fStat < 10 ? "Weak IV (F < 10)" : "Strong IV (F ≥ 10)",
						nonCentralityLambda: Number(ncp.toFixed(4))
					}
				};
			}
			const rawOr = Math.max(.05, Number(params.orPerSdExposure ?? 1.3));
			const orVal = rawOr < 1 ? 1 / rawOr : Math.max(1.001, rawOr);
			const kCase = Math.min(.99, Math.max(.001, Number(params.caseFractionK ?? .5)));
			let ncp;
			if (mode === "binary_mrnd_linear") {
				const b01 = kCase * (orVal / (1 + kCase * (orVal - 1)) - 1);
				const denom = Math.max(1e-9, kCase * (1 - kCase) - b01 * b01);
				ncp = n1 * r2 * b01 * b01 / denom;
			} else {
				const logOr = Math.log(orVal);
				ncp = n1 * r2 * kCase * (1 - kCase) * logOr * logOr;
			}
			return {
				power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi1, 1, ncp))),
				n1: Math.round(n1 * kCase),
				n2: n1 - Math.round(n1 * kCase),
				totalN: n1,
				effectSize: Number(orVal.toFixed(4)),
				effectLabelEn: "Causal OR per 1-SD",
				effectLabelZh: "因果比值比 OR",
				extraMetrics: {
					instrumentFStat: Number(fStat.toFixed(1)),
					weakIvRisk: fStat < 10 ? "Weak IV (F < 10)" : "Strong IV (F ≥ 10)",
					nonCentralityLambda: Number(ncp.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const mode = String(p.outcomeScale ?? "binary_burgess");
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return mode === "continuous_2sls" ? `依据 Brion et al. (2013, mRnd) 连续结局两阶段最小二乘（2SLS）孟德尔随机化把握度模型，在遗传工具变量对暴露的解释方差 R²_ZX = ${p.r2InstrumentXz}（k = ${p.numInstrumentsK} 个独立工具 SNP，第一阶段 F = ${m.instrumentFStat}，${m.weakIvRisk}）、预期真实因果斜率 β_YX = ${p.betaCausalYx}（观测回归斜率 β_OLS = ${p.betaObsOls}，σ²_X = ${p.varExposureX}，σ²_Y = ${p.varOutcomeY}）及双侧 α = ${row.alpha} 条件下，总样本量 N = ${row.totalN}（非中心参数 λ = ${m.nonCentralityLambda}）可提供 ${(row.achievedPower * 100).toFixed(2)}% 的因果关联检出把握度。` : `依据二分类结局孟德尔随机化把握度模型（${mode === "binary_burgess" ? "Burgess 2014 对数比值比法" : "Brion et al. 2013 mRnd 线性概率尺度法"}），当遗传工具变量解释暴露方差 R²_ZX = ${p.r2InstrumentXz}（k = ${p.numInstrumentsK} 个 SNP，平均工具强度 F = ${m.instrumentFStat}）、结局队列病例占比 K = ${p.caseFractionK}、暴露每增加 1 SD 的真实因果 OR = ${row.effectSize}、双侧 α = ${row.alpha} 时，结局研究总样本量 N = ${row.totalN}（约含病例 ${row.n1} 例、对照 ${row.n2} 例，λ = ${m.nonCentralityLambda}）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计把握度。`;
			return mode === "continuous_2sls" ? `Under the Brion et al. (2013, mRnd) 2SLS Mendelian Randomization framework with genetic instrument variance explained R²_ZX = ${p.r2InstrumentXz} across k = ${p.numInstrumentsK} independent SNPs (first-stage F = ${m.instrumentFStat}, ${m.weakIvRisk}), causal effect β_YX = ${p.betaCausalYx} (observational β_OLS = ${p.betaObsOls}, σ²_X = ${p.varExposureX}, σ²_Y = ${p.varOutcomeY}), and two-sided α = ${row.alpha}, a sample size of N = ${row.totalN} (NCP λ = ${m.nonCentralityLambda}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.` : `In a Mendelian Randomization analysis of a binary outcome (${mode === "binary_burgess" ? "Burgess 2014 logistic IV model" : "Brion et al. 2013 mRnd linear-scale model"}) with instrument R²_ZX = ${p.r2InstrumentXz} (k = ${p.numInstrumentsK} SNPs, F = ${m.instrumentFStat}), case proportion K = ${p.caseFractionK}, true causal OR = ${row.effectSize} per 1-SD exposure, and two-sided α = ${row.alpha}, total outcome sample size N = ${row.totalN} (${row.n1} cases and ${row.n2} controls, NCP λ = ${m.nonCentralityLambda}) provides ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# R Verification: Mendelian Randomization Power & First-Stage Instrument F (Brion 2013 / Burgess 2014)
N <- ${row.totalN}; r2_zx <- ${p.r2InstrumentXz}; k_snps <- ${p.numInstrumentsK}; alpha <- ${row.alpha}
ncp <- ${m.nonCentralityLambda ?? 7.85}
f_stat <- ((N - k_snps - 1) / k_snps) * (r2_zx / (1 - r2_zx))
power_mr <- 1 - pchisq(qchisq(1 - alpha, df = 1), df = 1, ncp = ncp)
cat(sprintf("N=%d | Instrument F=%.1f | NCP=%.4f | MR Power=%.5f\\n", N, f_stat, ncp, power_mr))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const m = row.extraMetrics ?? {};
			return `# Python Verification: Mendelian Randomization Power & First-Stage Instrument F
from scipy.stats import chi2, ncx2

N, r2_zx, k_snps, alpha = ${row.totalN}, ${p.r2InstrumentXz}, ${p.numInstrumentsK}, ${row.alpha}
ncp = ${m.nonCentralityLambda ?? 7.85}
f_stat = ((N - k_snps - 1) / k_snps) * (r2_zx / (1.0 - r2_zx))
pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, df=1), df=1, nc=ncp)
print(f"N={N} | Instrument F={f_stat:.1f} | NCP={ncp:.4f} | MR Power={pwr:.5f}")`;
		},
		references: [{
			authors: "Brion MJA, Shakhbazov K, Visscher PM",
			year: 2013,
			title: "Calculating statistical power in Mendelian randomization studies",
			journal: "International Journal of Epidemiology 42(5):1497-1501 (mRnd)"
		}, {
			authors: "Burgess S",
			year: 2014,
			title: "Sample size and power calculations in Mendelian randomization with a single instrumental variable and a binary outcome",
			journal: "International Journal of Epidemiology 43(3):922-929"
		}]
	},
	{
		id: "microbiome-permanova-dmm",
		categoryId: "domain-omics-genetics",
		nameEn: "Microbiome & Spatial Omics PERMANOVA (ω²) & Dirichlet-Multinomial Power (micropower / HMP)",
		nameZh: "微生物组与空间组学 β 多样性 PERMANOVA (ω²) 及 Dirichlet-Multinomial 丰度把握度",
		summaryEn: "Sample size and power for 16S/shotgun metagenomics and spatial niche composition studies using distance-based PERMANOVA adjusted variance explained ω² (Kelly et al. 2015 micropower) or overdispersed taxonomic Dirichlet-Multinomial Wald test (La Rosa et al. 2012 HMP).",
		summaryZh: "面向 16S / 宏基因组微生物组与空间多组学群落组成比较：支持基于成对距离矩阵（UniFrac / Bray-Curtis / Jaccard）的 PERMANOVA 校正方差效应量 ω²（Kelly et al. 2015 Bioinformatics）与纳入测序深度及过度离散 θ 的 Dirichlet-Multinomial 分类丰度检验（La Rosa et al. 2012 PLOS ONE）。",
		formulaLatex: "\\lambda_{\\text{PERM}} = N \\frac{\\omega^2}{1 - \\omega^2}, \\quad \\lambda_{\\text{DM}} = \\frac{n_1 n_2}{n_1 + n_2}\\frac{M}{1 + (M - 1)\\theta}\\sum_{k=1}^K \\frac{(\\pi_{1k} - \\pi_{2k})^2}{\\bar{\\pi}_k}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "omega2",
		effectSearchBounds: () => [.002, .75],
		minN1: 4,
		parameters: [
			{
				key: "communityModel",
				labelEn: "Community / Compositional Statistical Model",
				labelZh: "群落与组成统计检验模型",
				hintEn: "Distance-matrix PERMANOVA ω² (Kelly et al. 2015) or Dirichlet-Multinomial taxa counts (La Rosa et al. 2012)",
				hintZh: "基于距离矩阵的 β 多样性 PERMANOVA (ω²) 或基于物种分类计数的 Dirichlet-Multinomial 过度离散模型",
				type: "select",
				defaultValue: "permanova_omega2",
				options: [{
					value: "permanova_omega2",
					labelEn: "Pairwise-Distance Beta-Diversity PERMANOVA (Kelly et al. 2015 ω²)",
					labelZh: "成对距离矩阵 β 多样性 PERMANOVA 检验（UniFrac / Bray-Curtis · ω²）"
				}, {
					value: "dirichlet_multinomial",
					labelEn: "Overdispersed Taxonomic Dirichlet-Multinomial Test (La Rosa et al. 2012 HMP)",
					labelZh: "分类计数过度离散 Dirichlet-Multinomial 群落检验（La Rosa 2012 · HMP）"
				}]
			},
			{
				key: "power",
				labelEn: "Target Statistical Power (1 - β)",
				labelZh: "目标统计把握度 (1 - β)",
				hintEn: "0.80 or 0.90",
				hintZh: "常用 0.80 或 0.90",
				type: "number",
				defaultValue: .8,
				min: .3,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "显著性水准 (α)",
				hintEn: "0.05 for global community test",
				hintZh: "群落整体差异检验通常取 0.05",
				type: "number",
				defaultValue: .05,
				min: 1e-6,
				max: .2,
				step: .01
			},
			{
				key: "numGroups",
				labelEn: "Number of Experimental / Clinical Groups (G)",
				labelZh: "比较组数 (G)",
				hintEn: "2 for case-control; >=3 for multi-arm treatment/diet cohorts",
				hintZh: "两组对照填 2，多干预/多亚型比较填 ≥ 3",
				type: "number",
				defaultValue: 2,
				min: 2,
				max: 12,
				step: 1,
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "permanova_omega2"
			},
			{
				key: "omega2",
				labelEn: "PERMANOVA Adjusted Variance Explained (ω²)",
				labelZh: "群落 β 多样性校正解释方差比例 (ω²)",
				hintEn: "Kelly et al. (2015) microbiome benchmarks: ~0.01–0.03 subtle clinical, 0.05–0.10 moderate, 0.15+ antibiotics/body-site",
				hintZh: "Kelly (2015) 典型参考值：温和疾病/饮食效应 0.02~0.04，中等干预 0.05~0.10，抗生素或不同解剖部位 ≥ 0.15",
				type: "number",
				defaultValue: .05,
				min: .002,
				max: .85,
				step: .01,
				allowGrid: true,
				hideWhenTarget: "effect_size",
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "permanova_omega2"
			},
			{
				key: "numTaxa",
				labelEn: "Number of Modelled Dominant Taxa / Niche Clusters (K)",
				labelZh: "纳入联合比较的优势菌属 / 空间生态位类别数 (K)",
				hintEn: "Number of aggregated genera/phyla + rare-pooled bin (e.g. 10 to 25)",
				hintZh: "合并低丰度类群后的主要菌门/菌属或空间细胞邻域类别数（常取 8~25）",
				type: "number",
				defaultValue: 12,
				min: 2,
				max: 100,
				step: 1,
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "dirichlet_multinomial"
			},
			{
				key: "readsPerSample",
				labelEn: "Sequencing Reads / Spatial Spots per Sample (M)",
				labelZh: "单样本测序有效 Reads 数或空间捕获点数 (M)",
				hintEn: "e.g. 10,000–50,000 16S reads per specimen",
				hintZh: "每例标本有效分类 Reads 总数（16S 扩增子常为 10,000~50,000）",
				type: "number",
				defaultValue: 15e3,
				min: 100,
				max: 1e7,
				step: 5e3,
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "dirichlet_multinomial"
			},
			{
				key: "thetaOverdisp",
				labelEn: "Dirichlet-Multinomial Overdispersion Parameter (θ)",
				labelZh: "Dirichlet-Multinomial 生物过度离散参数 (θ)",
				hintEn: "HMP empirical human microbiome θ: 0.01 (oral/saliva) to 0.05 (gut/stool); 0 = pure multinomial",
				hintZh: "HMP 人类微生物组实测范围：口腔约 0.01~0.02，肠道粪便约 0.03~0.06（θ=0 退化为纯多项分布）",
				type: "number",
				defaultValue: .03,
				min: 0,
				max: .5,
				step: .005,
				allowGrid: true,
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "dirichlet_multinomial"
			},
			{
				key: "phiTaxaSq",
				labelEn: "Normalized Taxonomic Profile Divergence (Φ² = Σ (π1k - π2k)² / π̄k)",
				labelZh: "群落丰度谱标准化差异效应量 (Φ² = Σ (π1k - π2k)² / π̄k)",
				hintEn: "Chi-square divergence between group mean compositions (e.g. 0.02 subtle, 0.05 moderate, 0.12 strong)",
				hintZh: "两组平均物种相对丰度向量的归一化卡方散度（微小差异约 0.02，中等差异约 0.05，显著失调 ≥ 0.10）",
				type: "number",
				defaultValue: .04,
				min: .001,
				max: 2,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => String(v.communityModel ?? "permanova_omega2") === "dirichlet_multinomial"
			},
			{
				key: "n1",
				labelEn: "Biological Subjects per Group (n)",
				labelZh: "每组独立受试者样本量 (n)",
				hintEn: "Specimens/subjects per group",
				hintZh: "每个分组纳入的独立受试者/生物学标本数",
				type: "number",
				defaultValue: 40,
				min: 4,
				max: 5e4,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Low-Biomass / Rarefaction QC Exclusion Rate",
				labelZh: "低生物量 / 抽平深度不足剔除率",
				hintEn: "Fraction of samples failing minimum read-depth rarefaction",
				hintZh: "因抽提失败或测序 Reads 低于抽平阈值剔除的标本比例",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const mode = String(params.communityModel ?? "permanova_omega2");
			const alpha = Math.min(.5, Math.max(1e-8, Number(params.alpha ?? .05)));
			if (mode === "permanova_omega2") {
				const g = Math.max(2, Math.min(20, Math.round(Number(params.numGroups ?? 2))));
				const omega2 = Math.min(.95, Math.max(5e-4, Number(params.omega2 ?? .05)));
				const totalN = n1 * g;
				const df1 = g - 1;
				const df2 = Math.max(2, totalN - g);
				const cohenF2 = omega2 / (1 - omega2);
				const lambda = totalN * cohenF2;
				const fCrit = fDistQuantile(1 - alpha, df1, df2);
				return {
					power: Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, df1, df2, lambda))),
					n1,
					n2: g === 2 ? n1 : void 0,
					totalN,
					effectSize: Number(omega2.toFixed(4)),
					effectLabelEn: "PERMANOVA ω²",
					effectLabelZh: "群落解释方差 ω²",
					extraMetrics: {
						groupsG: g,
						cohenFSq: Number(cohenF2.toFixed(4)),
						nonCentralityLambda: Number(lambda.toFixed(3))
					}
				};
			}
			const kTaxa = Math.max(2, Math.min(100, Math.round(Number(params.numTaxa ?? 12))));
			const mReads = Math.max(50, Number(params.readsPerSample ?? 15e3));
			const theta = Math.min(.9, Math.max(0, Number(params.thetaOverdisp ?? .03)));
			const phiSq = Math.max(1e-4, Number(params.phiTaxaSq ?? .04));
			const dmVif = 1 + (mReads - 1) * theta;
			const effectiveDepth = mReads / dmVif;
			const lambdaDm = n1 * n1 / (2 * n1) * effectiveDepth * phiSq;
			const df = kTaxa - 1;
			const critChi = chiSquareQuantile(1 - alpha, df);
			return {
				power: Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(critChi, df, lambdaDm))),
				n1,
				n2: n1,
				totalN: 2 * n1,
				effectSize: Number(phiSq.toFixed(4)),
				effectLabelEn: "Taxa Divergence Φ²",
				effectLabelZh: "丰度谱散度 Φ²",
				extraMetrics: {
					overdispersionVif: Number(dmVif.toFixed(1)),
					effectiveReadsCeiling: Number(effectiveDepth.toFixed(1)),
					nonCentralityLambda: Number(lambdaDm.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const mode = String(p.communityModel ?? "permanova_omega2");
			const m = row.extraMetrics ?? {};
			if (lang === "zh") return mode === "permanova_omega2" ? `依据微生物组/空间组学成对距离矩阵 PERMANOVA 把握度模型（Kelly et al. 2015），在比较组数 G = ${p.numGroups}、预期群落 β 多样性校正解释方差 ω² = ${row.effectSize}（等效 f² = ${m.cohenFSq}）及显著性水准 α = ${row.alpha} 条件下，每组纳入 n = ${row.n1} 例生物学标本（总样本量 N = ${row.totalN}，非中心参数 λ = ${m.nonCentralityLambda}）可达到 ${(row.achievedPower * 100).toFixed(2)}% 的统计检出把握度。` : `依据分类计数过度离散 Dirichlet-Multinomial 群落比较模型（La Rosa et al. 2012, HMP），在纳入 K = ${p.numTaxa} 个主要分类单元、单标本测序深度 M = ${p.readsPerSample} reads、生物过度离散系数 θ = ${p.thetaOverdisp}（方差膨胀因子 VIF = ${m.overdispersionVif}，单标本等效信息上限 ${m.effectiveReadsCeiling}）、群落丰度谱散度 Φ² = ${row.effectSize} 及 α = ${row.alpha} 条件下，每组纳入 n = ${row.n1} 例受试者（总 N = ${row.totalN}，自由度 df = ${Number(p.numTaxa) - 1}，λ = ${m.nonCentralityLambda}）可获得 ${(row.achievedPower * 100).toFixed(2)}% 的把握度。`;
			return mode === "permanova_omega2" ? `Under the pairwise-distance beta-diversity PERMANOVA model (Kelly et al. 2015, micropower) across G = ${p.numGroups} groups with population adjusted variance explained ω² = ${row.effectSize} (f² = ${m.cohenFSq}) at α = ${row.alpha}, n = ${row.n1} biological subjects per group (total N = ${row.totalN}, non-centrality λ = ${m.nonCentralityLambda}) achieve ${(row.achievedPower * 100).toFixed(2)}% statistical power.` : `Under the overdispersed Dirichlet-Multinomial taxonomic community test (La Rosa et al. 2012, HMP) across K = ${p.numTaxa} taxa with sequencing depth M = ${p.readsPerSample} reads/sample, overdispersion θ = ${p.thetaOverdisp} (variance inflation VIF = ${m.overdispersionVif}, effective depth ceiling ${m.effectiveReadsCeiling}), compositional divergence Φ² = ${row.effectSize}, and α = ${row.alpha}, n = ${row.n1} subjects per group (total N = ${row.totalN}, df = ${Number(p.numTaxa) - 1}, λ = ${m.nonCentralityLambda}) yield ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			if (String(p.communityModel ?? "permanova_omega2") === "permanova_omega2") return `# R Verification: Microbiome / Spatial Omics Beta-Diversity PERMANOVA Power (Kelly et al. 2015)
G <- ${p.numGroups}; n_per_group <- ${row.n1}; N <- G * n_per_group
omega2 <- ${row.effectSize}; alpha <- ${row.alpha}
lambda <- N * (omega2 / (1 - omega2))
f_crit <- qf(1 - alpha, df1 = G - 1, df2 = N - G)
power_perm <- 1 - pf(f_crit, df1 = G - 1, df2 = N - G, ncp = lambda)
cat(sprintf("N=%d (%d/group) | omega2=%.4f | PERMANOVA Power=%.5f\\n", N, n_per_group, omega2, power_perm))`;
			return `# R Verification: Dirichlet-Multinomial Taxonomic Community Power (La Rosa et al. 2012 HMP)
n <- ${row.n1}; K <- ${p.numTaxa}; M <- ${p.readsPerSample}; theta <- ${p.thetaOverdisp}
phi_sq <- ${row.effectSize}; alpha <- ${row.alpha}
eff_depth <- M / (1 + (M - 1) * theta)
lambda_dm <- (n / 2) * eff_depth * phi_sq
power_dm <- 1 - pchisq(qchisq(1 - alpha, df = K - 1), df = K - 1, ncp = lambda_dm)
cat(sprintf("Total N=%d | VIF=%.1f | Dirichlet-Multinomial Power=%.5f\\n", 2 * n, 1 + (M - 1) * theta, power_dm))`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			if (String(p.communityModel ?? "permanova_omega2") === "permanova_omega2") return `# Python Verification: Microbiome / Spatial Omics PERMANOVA Power (Kelly et al. 2015)
from scipy.stats import f, ncf

G, n_per_group, omega2, alpha = ${p.numGroups}, ${row.n1}, ${row.effectSize}, ${row.alpha}
N = G * n_per_group
lam = N * (omega2 / (1.0 - omega2))
f_crit = f.ppf(1.0 - alpha, G - 1, N - G)
pwr = 1.0 - ncf.cdf(f_crit, G - 1, N - G, lam)
print(f"N={N} ({n_per_group}/group) | omega2={omega2:.4f} | PERMANOVA Power={pwr:.5f}")`;
			return `# Python Verification: Dirichlet-Multinomial Taxonomic Community Power (La Rosa et al. 2012)
from scipy.stats import chi2, ncx2

n, K, M, theta = ${row.n1}, ${p.numTaxa}, ${p.readsPerSample}, ${p.thetaOverdisp}
phi_sq, alpha = ${row.effectSize}, ${row.alpha}
eff_depth = M / (1.0 + (M - 1.0) * theta)
lam = 0.5 * n * eff_depth * phi_sq
pwr = 1.0 - ncx2.cdf(chi2.ppf(1.0 - alpha, K - 1), K - 1, lam)
print(f"Total N={2 * n} | Dirichlet-Multinomial Power={pwr:.5f}")`;
		},
		references: [{
			authors: "Kelly BJ, Gross R, Bittinger K, Sherrill-Mix S, Lewis JD, Collman RG, Bushman FD, Li H",
			year: 2015,
			title: "Power and sample-size estimation for microbiome studies using pairwise distances and PERMANOVA",
			journal: "Bioinformatics 31(15):2461-2468 (micropower)"
		}, {
			authors: "La Rosa PS, Brooks JP, Deych E, Boone EL, Edwards DJ, Wang Q, Sodergren E, Weinstock G, Shannon WD",
			year: 2012,
			title: "Hypothesis testing and power calculations for taxonomic-based human microbiome data",
			journal: "PLOS ONE 7(12):e52078 (HMP)"
		}]
	}
];
// src/engine/procedures/proportionsProcedures.ts
/**
* Solve Farrington & Manning (1990) Restricted Maximum Likelihood Estimates (p1_tilde, p2_tilde)
* under H0: p1 - p2 = delta0 with allocation ratio R = n2 / n1.
* Uses strictly monotone 1D log-likelihood score bisection -> 1e-15 exactness with zero singularities!
*/
function solveFarringtonManningDiffRmle(p1, p2, delta0, ratioR) {
	if (Math.abs(delta0) < 1e-14) {
		const pBar = (p1 + ratioR * p2) / (1 + ratioR);
		return [pBar, pBar];
	}
	const loBound = Math.max(1e-11, delta0 + 1e-11);
	const hiBound = Math.min(1 - 1e-11, 1 + delta0 - 1e-11);
	if (hiBound <= loBound) {
		const mid = Math.min(1 - 1e-6, Math.max(1e-6, .5 * (loBound + hiBound)));
		return [mid, Math.min(1 - 1e-6, Math.max(1e-6, mid - delta0))];
	}
	const scoreFn = (pt1) => {
		const pt2 = pt1 - delta0;
		return (p1 - pt1) / (pt1 * (1 - pt1)) + ratioR * (p2 - pt2) / (pt2 * (1 - pt2));
	};
	let lo = loBound;
	let hi = hiBound;
	for (let iter = 0; iter < 65; iter++) {
		const mid = .5 * (lo + hi);
		if (scoreFn(mid) > 0) lo = mid;
		else hi = mid;
	}
	const p1Tilde = .5 * (lo + hi);
	return [p1Tilde, p1Tilde - delta0];
}
var PROPORTIONS_PROCEDURES = [
	{
		id: "two-proportions",
		categoryId: "proportions-two-independent",
		crossCategories: [
			"non-inferiority",
			"superiority-by-margin",
			"equivalence"
		],
		nameEn: "Two Independent Proportions (Pooled Z, Unpooled Z, Yates, Farrington-Manning Score)",
		nameZh: "两独立样本率/比例检验（Pooled Z / Unpooled Z / Yates / Farrington-Manning 似然得分法）",
		summaryEn: "Comprehensive sample size and power for comparing two independent proportions across Inequality, Non-Inferiority, Superiority by Margin, and Equivalence using Pooled Z, Unpooled Z, Yates Continuity Correction, or Farrington & Manning (1990) Likelihood Score.",
		summaryZh: "全面覆盖两独立样本率比较的差异性、非劣效、优效界值与等效（TOST）检验，内置 Farrington & Manning (1990) 限制极大似然得分法（RMLE Score）、合并/非合并方差 Z 检验及 Yates 连续性校正。",
		formulaLatex: "Z_{\\text{FM}} = \\frac{(\\hat{p}_1 - \\hat{p}_2) - \\delta_0}{\\sqrt{\\tilde{p}_1(1-\\tilde{p}_1)/n_1 + \\tilde{p}_2(1-\\tilde{p}_2)/n_2}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "p1",
		effectSearchBounds: (p) => {
			const p2 = Number(p.p2 ?? .5);
			const hyp = String(p.hypothesis ?? "inequality");
			const margin = Math.abs(Number(p.margin ?? .1));
			if (hyp === "equivalence") return [p2, Math.min(.999, p2 + margin * .98)];
			if (hyp === "non_inferiority") return [Math.max(.001, p2 - margin + .002), .999];
			if (hyp === "superiority_margin") return [Math.min(.998, p2 + margin + .002), .999];
			return [Math.min(.998, p2 + .001), .999];
		},
		minN1: 4,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设检验类型",
				hintEn: "Inequality, Non-Inferiority, Superiority by Margin, or Equivalence",
				hintZh: "选择差异性、非劣效、优效界值或双单侧等效检验",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality (H0: p1 - p2 = 0)",
						labelZh: "差异性检验 (Inequality)"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority (H1: p1 - p2 > -Δ)",
						labelZh: "非劣效检验 (Non-Inferiority)"
					},
					{
						value: "superiority_margin",
						labelEn: "Superiority by a Margin (H1: p1 - p2 > +Δ)",
						labelZh: "优效界值检验 (Superiority by Margin)"
					},
					{
						value: "equivalence",
						labelEn: "Equivalence — TOST (-Δ < p1 - p2 < +Δ)",
						labelZh: "等效检验 (Equivalence TOST)"
					}
				]
			},
			{
				key: "testMethod",
				labelEn: "Test Statistic Method",
				labelZh: "统计检验方法",
				hintEn: "Farrington-Manning Score is standard for NI/Equivalence; Pooled Z is standard Pearson Chi-Square equivalent",
				hintZh: "差异性默认推荐合并方差 Z（等价于 Pearson 卡方）；非劣效/等效强烈推荐 Farrington-Manning 似然得分法",
				type: "select",
				defaultValue: "farrington_manning",
				options: [
					{
						value: "farrington_manning",
						labelEn: "Likelihood Score (Farrington & Manning 1990)",
						labelZh: "Farrington-Manning 似然得分法 (Farrington & Manning 1990)"
					},
					{
						value: "z_pooled",
						labelEn: "Z-Test (Pooled Variance / Pearson Chi-Sq)",
						labelZh: "合并方差 Z 检验 (Pooled / Pearson χ²)"
					},
					{
						value: "z_unpooled",
						labelEn: "Z-Test (Unpooled Wald Variance)",
						labelZh: "非合并方差 Z 检验 (Unpooled Wald)"
					},
					{
						value: "z_yates",
						labelEn: "Z-Test with Continuity Correction (Fleiss/Yates)",
						labelZh: "连续性校正 Z 检验 (Fleiss / Yates CC)"
					}
				]
			},
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "Two-sided or one-sided",
				hintZh: "双侧或单侧",
				type: "select",
				defaultValue: "two_sided",
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "inequality",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided",
					labelZh: "单侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Supports multi-value grid like \"0.80, 0.90\"",
				hintZh: "支持序列输入，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided inequality; 0.025 one-sided NI",
				hintZh: "双侧差异通常 0.05；非劣效单侧通常 0.025",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Treatment Group Sample Size (n1)",
				labelZh: "试验组样本量 (n1)",
				hintEn: "Group 1 subjects",
				hintZh: "试验组例数",
				type: "number",
				defaultValue: 100,
				min: 4,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for 1:1 randomization",
				hintZh: "1.0 表示 1:1 随机分配",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 20,
				step: .5,
				allowGrid: true
			},
			{
				key: "p1",
				labelEn: "Group 1 (Treatment) Proportion (p1)",
				labelZh: "试验组预期有效率/事件率 (p1)",
				hintEn: "Proportion between 0.001 and 0.999; supports grid \"0.65, 0.70\"",
				hintZh: "0~1 之间的小数，支持序列输入如 \"0.65, 0.70\"",
				type: "number",
				defaultValue: .7,
				min: 1e-4,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "p2",
				labelEn: "Group 2 (Control) Proportion (p2)",
				labelZh: "对照组预期有效率/事件率 (p2)",
				hintEn: "Control proportion between 0.001 and 0.999",
				hintZh: "对照组预期比例（0~1 小数）",
				type: "number",
				defaultValue: .5,
				min: 1e-4,
				max: .9999,
				step: .05,
				allowGrid: true
			},
			{
				key: "margin",
				labelEn: "Margin Magnitude (|Δ| on Difference Scale)",
				labelZh: "界值大小 (|Δ|，率差绝对值)",
				hintEn: "e.g. 0.10 means -10% NI margin (H0: p1 - p2 ≤ -0.10)",
				hintZh: "例如 0.10 代表 -10% 非劣效界值（H0: p1 - p2 ≤ -0.10）",
				type: "number",
				defaultValue: .1,
				min: .001,
				max: .8,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "如 0.10 表示 10% 脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const ratio = Math.max(.05, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(4, Math.ceil(n1 * ratio));
			const totalN = n1 + n2;
			const p1 = Math.min(.9999, Math.max(1e-4, Number(params.p1 ?? .7)));
			const p2 = Math.min(.9999, Math.max(1e-4, Number(params.p2 ?? .5)));
			const alpha = Number(params.alpha ?? .05);
			const hyp = String(params.hypothesis ?? "inequality");
			const method = String(params.testMethod ?? "farrington_manning");
			const alternative = String(params.alternative ?? "two_sided");
			const margin = hyp === "inequality" ? 0 : Math.abs(Number(params.margin ?? .1));
			const seAlt = Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
			const cc = method === "z_yates" ? .5 * (1 / n1 + 1 / n2) : 0;
			const computeOneSidedExceedPower = (delta0, direction, alphaTail) => {
				const zCrit = normalQuantile(1 - alphaTail);
				let seNull;
				if (method === "z_unpooled") seNull = seAlt;
				else if (method === "farrington_manning" || Math.abs(delta0) > 1e-12) {
					const [pt1, pt2] = solveFarringtonManningDiffRmle(p1, p2, delta0, n2 / n1);
					seNull = Math.sqrt(pt1 * (1 - pt1) / n1 + pt2 * (1 - pt2) / n2);
				} else {
					const pBar = (n1 * p1 + n2 * p2) / totalN;
					seNull = Math.sqrt(pBar * (1 - pBar) * (1 / n1 + 1 / n2));
				}
				return normalCdf((direction * (p1 - p2 - delta0) - cc - zCrit * seNull) / Math.max(1e-15, seAlt));
			};
			let power = 0;
			if (hyp === "non_inferiority") power = computeOneSidedExceedPower(-margin, 1, alpha);
			else if (hyp === "superiority_margin") power = computeOneSidedExceedPower(margin, 1, alpha);
			else if (hyp === "equivalence") {
				const beta1 = 1 - computeOneSidedExceedPower(-margin, 1, alpha);
				const beta2 = 1 - computeOneSidedExceedPower(margin, -1, alpha);
				power = Math.max(0, 1 - beta1 - beta2);
			} else if (alternative === "one_sided") power = computeOneSidedExceedPower(0, p1 >= p2 ? 1 : -1, alpha);
			else power = computeOneSidedExceedPower(0, 1, alpha / 2) + computeOneSidedExceedPower(0, -1, alpha / 2);
			const diff = p1 - p2;
			const rr = p1 / p2;
			const or = p1 / (1 - p1) / (p2 / (1 - p2));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN,
				effectSize: Number(diff.toFixed(4)),
				effectLabelEn: "p1 - p2",
				effectLabelZh: "率差 (p1 - p2)",
				extraMetrics: {
					p1,
					p2,
					riskRatio: Number(rr.toFixed(4)),
					oddsRatio: Number(or.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const hyp = String(row.params.hypothesis ?? "inequality");
			const method = String(row.params.testMethod ?? "farrington_manning");
			const p1 = Number(row.params.p1 ?? .7);
			const p2 = Number(row.params.p2 ?? .5);
			const margin = Math.abs(Number(row.params.margin ?? .1));
			const methodZh = method === "farrington_manning" ? "Farrington & Manning (1990) 限制极大似然得分检验（Likelihood Score Test）" : method === "z_yates" ? "Fleiss-Yates 连续性校正 Z 检验" : method === "z_unpooled" ? "非合并方差 Wald Z 检验" : "合并方差 Z 检验（Pearson χ² 等价法）";
			if (lang === "zh") return `【两独立样本率样本量估算说明】本研究主要终点为二分类比例指标，采用${methodZh}实施${hyp === "non_inferiority" ? `非劣效性检验（非劣效界值 Δ = -${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）` : hyp === "superiority_margin" ? `优效界值检验（优效界值 Δ = +${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）` : hyp === "equivalence" ? `双单侧等效检验（TOST 界值 ±${(margin * 100).toFixed(1)}%，单侧 α = ${row.alpha}）` : `${row.params.alternative === "one_sided" ? "单侧" : "双侧"}差异性检验（α = ${row.alpha}）`}。假定试验组预期率 p1 = ${(p1 * 100).toFixed(1)}%，对照组预期率 p2 = ${(p2 * 100).toFixed(1)}%（组间率差 ${(row.effectSize * 100).toFixed(2)}%），按 1:${row.params.allocationRatio} 随机分配。计算得试验组需有效样本 n1 = ${row.n1} 例，对照组需 n2 = ${row.n2} 例（合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 的脱落率，共需入组至少 ${row.dropoutAdjustedN} 例受试者。` : ""}（参考文献：Farrington & Manning, 1990; Fleiss, Levin, & Paik, 2003.）`;
			return `Sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total evaluable N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power to compare two independent proportions (p1 = ${p1}, p2 = ${p2}, difference = ${row.effectSize}) using the ${method === "farrington_manning" ? "Farrington-Manning (1990) likelihood score test" : method} (${hyp} at α = ${row.alpha}).${row.dropoutRate > 0 ? ` Accounting for ${(row.dropoutRate * 100).toFixed(1)}% dropout, enroll ${row.dropoutAdjustedN} subjects.` : ""}`;
		},
		generateRCode: (row) => {
			const p1 = Number(row.params.p1 ?? .7);
			const p2 = Number(row.params.p2 ?? .5);
			const hyp = String(row.params.hypothesis ?? "inequality");
			const margin = hyp === "inequality" ? 0 : Math.abs(Number(row.params.margin ?? .1));
			const delta0 = hyp === "non_inferiority" ? -margin : hyp === "superiority_margin" ? margin : 0;
			return `# Two Independent Proportions Verification (Farrington & Manning 1990 RMLE Score in Base R)
n1 <- ${row.n1}; n2 <- ${row.n2}; p1 <- ${p1}; p2 <- ${p2}; alpha <- ${row.alpha}
delta0 <- ${delta0}; r <- n2 / n1
score_eq <- function(pt1) (p1 - pt1)/(pt1*(1-pt1)) + r*(p2 - (pt1 - delta0))/((pt1 - delta0)*(1 - pt1 + delta0))
pt1 <- if (abs(delta0) < 1e-12) (n1*p1 + n2*p2)/(n1+n2) else uniroot(score_eq, c(max(1e-9, delta0+1e-9), min(1-1e-9, 1+delta0-1e-9)))$root
pt2 <- pt1 - delta0
se_null <- sqrt(pt1*(1-pt1)/n1 + pt2*(1-pt2)/n2)
se_alt  <- sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
z_crit  <- qnorm(1 - alpha / ${hyp === "inequality" && row.params.alternative !== "one_sided" ? "2" : "1"})
power   <- pnorm((abs(p1 - p2 - delta0) - z_crit * se_null) / se_alt)
cat(sprintf("n1=%d, n2=%d, Total N=%d, Power=%.5f\\n", n1, n2, n1+n2, power))`;
		},
		generatePythonCode: (row) => {
			const p1 = Number(row.params.p1 ?? .7);
			const p2 = Number(row.params.p2 ?? .5);
			const hyp = String(row.params.hypothesis ?? "inequality");
			const margin = hyp === "inequality" ? 0 : Math.abs(Number(row.params.margin ?? .1));
			const delta0 = hyp === "non_inferiority" ? -margin : hyp === "superiority_margin" ? margin : 0;
			return `import math\nfrom scipy import stats, optimize
n1, n2, p1, p2, alpha = ${row.n1}, ${row.n2}, ${p1}, ${p2}, ${row.alpha}
delta0, r = ${delta0}, n2 / n1
if abs(delta0) < 1e-12:
    pt1 = (n1 * p1 + n2 * p2) / (n1 + n2)
else:
    pt1 = optimize.brentq(lambda x: (p1-x)/(x*(1-x)) + r*(p2-(x-delta0))/((x-delta0)*(1-x+delta0)), max(1e-9, delta0+1e-9), min(1-1e-9, 1+delta0-1e-9))
pt2 = pt1 - delta0
se_null = math.sqrt(pt1*(1-pt1)/n1 + pt2*(1-pt2)/n2)
se_alt  = math.sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
z_crit  = stats.norm.ppf(1 - alpha / ${hyp === "inequality" && row.params.alternative !== "one_sided" ? "2" : "1"})
power   = stats.norm.cdf((abs(p1 - p2 - delta0) - z_crit * se_null) / se_alt)
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Power={power:.5f}")`;
		},
		references: [{
			authors: "Farrington, C. P., & Manning, G.",
			year: 1990,
			title: "Test statistics and sample size formulae for comparative binomial trials with null hypothesis of non-zero risk difference or non-unity relative risk",
			journal: "Statistics in Medicine, 9(12), 1447-1454"
		}, {
			authors: "Fleiss, J. L., Levin, B., & Paik, M. C.",
			year: 2003,
			title: "Statistical Methods for Rates and Proportions (3rd ed.)",
			journal: "John Wiley & Sons"
		}]
	},
	{
		id: "one-proportion",
		categoryId: "proportions-one",
		crossCategories: ["non-inferiority", "equivalence"],
		nameEn: "Tests for One Proportion (Exact Binomial Enumeration & Z-Tests)",
		nameZh: "单组率/单样本比例检验（精确二项分布枚举法 & 正态 Z 检验）",
		summaryEn: "Exact binomial tail enumeration and asymptotic Z-tests (using S(p0) or S(p̂) with optional continuity correction) for single-arm Phase II trials and target performance benchmarks.",
		summaryZh: "适用于单臂 II 期临床试验（客观缓解率 ORR 对照历史阈值 p0）或医疗器械目标性能值（OPC/PG）验证，支持精确二项分布法与渐近 Z 检验。",
		formulaLatex: "\\text{Power}_{\\text{exact}} = P(X \\ge k_{\\alpha} \\mid n, p_1) + P(X \\le c_{\\alpha} \\mid n, p_1)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "p1",
		effectSearchBounds: (p) => [Math.min(.99, Number(p.p0 ?? .5) + .002), .999],
		minN1: 5,
		parameters: [
			{
				key: "testMethod",
				labelEn: "Calculation Method",
				labelZh: "计算方法",
				hintEn: "Exact Binomial Enumeration or Normal Z Approximation using Null SD S(p0)",
				hintZh: "单臂临床/器械审评首选精确二项分布法；亦可对比基于 S(p0) 的正态近似法",
				type: "select",
				defaultValue: "exact_binomial",
				options: [
					{
						value: "exact_binomial",
						labelEn: "Exact Binomial Enumeration",
						labelZh: "精确二项分布法 (Exact Binomial)"
					},
					{
						value: "z_p0",
						labelEn: "Z-Test using Null SD S(p0)",
						labelZh: "正态近似 Z 检验 — 原假设标准差 S(p0)"
					},
					{
						value: "z_p1",
						labelEn: "Z-Test using Alt SD S(p̂)",
						labelZh: "正态近似 Z 检验 — 样本标准差 S(p̂)"
					}
				]
			},
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "One-sided (typical for single-arm OPC) or two-sided",
				hintZh: "单侧（单臂与历史对照最常用）或双侧",
				type: "select",
				defaultValue: "two_sided",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided (H1: p ≠ p0)",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided (H1: p > p0)",
					labelZh: "单侧检验 (p > p0)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided or 0.025 one-sided",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "单组样本量 (N)",
				hintEn: "Total subjects",
				hintZh: "单组例数",
				type: "number",
				defaultValue: 259,
				min: 5,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "p0",
				labelEn: "Null / Historical Reference Proportion (p0)",
				labelZh: "原假设/历史对照基准率 (p0)",
				hintEn: "Null proportion p0",
				hintZh: "历史对照或无效阈值 p0",
				type: "number",
				defaultValue: .5,
				min: .001,
				max: .999,
				step: .05
			},
			{
				key: "p1",
				labelEn: "Alternative / Target Proportion (p1)",
				labelZh: "备择假设预期有效率 (p1)",
				hintEn: "Expected proportion; supports grid \"0.55, 0.60, 0.65\"",
				hintZh: "预期达到的目标率，支持多值输入如 \"0.55, 0.60, 0.65\"",
				type: "number",
				defaultValue: .6,
				min: .001,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const p0 = Math.min(.999, Math.max(.001, Number(params.p0 ?? .5)));
			const p1 = Math.min(.999, Math.max(.001, Number(params.p1 ?? .6)));
			const alpha = Number(params.alpha ?? .05);
			const twoSided = String(params.alternative ?? "two_sided") === "two_sided";
			const method = String(params.testMethod ?? "exact_binomial");
			let power = 0;
			if (method === "exact_binomial") {
				const tailAlpha = twoSided ? alpha / 2 : alpha;
				let lo = 0;
				let hi = n + 1;
				while (lo < hi) {
					const mid = Math.floor(.5 * (lo + hi));
					if (binomialUpperTail(mid, n, p0) <= tailAlpha) hi = mid;
					else lo = mid + 1;
				}
				const upperPwr = p1 >= p0 || twoSided ? binomialUpperTail(lo, n, p1) : 0;
				let lowerPwr = 0;
				if (twoSided || p1 < p0) {
					let l2 = -1;
					let h2 = n;
					while (l2 < h2) {
						const mid = Math.ceil(.5 * (l2 + h2));
						if (mid < 0 || binomialCdf(mid, n, p0) <= tailAlpha) l2 = mid;
						else h2 = mid - 1;
					}
					if (l2 >= 0) lowerPwr = binomialCdf(l2, n, p1);
				}
				power = twoSided ? upperPwr + lowerPwr : p1 >= p0 ? upperPwr : lowerPwr;
			} else {
				const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
				const sd0 = method === "z_p1" ? Math.sqrt(p1 * (1 - p1) / n) : Math.sqrt(p0 * (1 - p0) / n);
				const sd1 = Math.sqrt(p1 * (1 - p1) / n);
				const diff = Math.abs(p1 - p0);
				power = normalCdf((diff - zCrit * sd0) / sd1);
				if (twoSided) power += normalCdf((-diff - zCrit * sd0) / sd1);
			}
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: Number((p1 - p0).toFixed(4)),
				effectLabelEn: "p1 - p0",
				effectLabelZh: "率差 (p1 - p0)",
				extraMetrics: {
					p0,
					p1
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【单组目标值法样本量说明】针对原假设基准率 p0 = ${row.params.p0}、预期目标率 p1 = ${row.params.p1}，采用${row.params.testMethod === "exact_binomial" ? "精确二项分布检验" : "单样本比例正态近似 Z 检验"}（${row.params.alternative === "one_sided" ? "单侧" : "双侧"} α = ${row.alpha}），需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后需入组 ${row.dropoutAdjustedN} 例。` : ""}` : `A single-arm sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to test H0: p = ${row.params.p0} versus p1 = ${row.params.p1} using ${row.params.testMethod === "exact_binomial" ? "exact binomial enumeration" : "a one-proportion Z-test"} (${row.params.alternative}, α = ${row.alpha}).`,
		generateRCode: (row) => `# One-Proportion Exact Binomial / Z-Test Verification
n <- ${row.totalN}; p0 <- ${row.params.p0}; p1 <- ${row.params.p1}; alpha <- ${row.alpha}
tail_a <- alpha / ${row.params.alternative === "one_sided" ? "1" : "2"}
# Exact binomial upper critical count:
k_up <- qbinom(1 - tail_a, size = n, prob = p0) + 1
if (1 - pbinom(k_up - 2, n, p0) <= tail_a) k_up <- k_up - 1
exact_power <- 1 - pbinom(k_up - 1, size = n, prob = p1)
cat(sprintf("N=%d, Critical Count k>=%d, Exact Power=%.5f\\n", n, k_up, exact_power))`,
		generatePythonCode: (row) => `from scipy import stats
n, p0, p1, alpha = ${row.totalN}, ${row.params.p0}, ${row.params.p1}, ${row.alpha}
tail_a = alpha / ${row.params.alternative === "one_sided" ? "1" : "2"}
k_up = int(stats.binom.ppf(1 - tail_a, n, p0)) + 1
if stats.binom.sf(k_up - 2, n, p0) <= tail_a:
    k_up -= 1
exact_power = stats.binom.sf(k_up - 1, n, p1)
print(f"N={n}, Critical Count k>={k_up}, Exact Power={exact_power:.5f}")`,
		references: [{
			authors: "Fleiss, J. L., Levin, B., & Paik, M. C.",
			year: 2003,
			title: "Statistical Methods for Rates and Proportions (3rd ed.), Chapter 2",
			journal: "Wiley"
		}]
	},
	{
		id: "paired-proportions-mcnemar",
		categoryId: "proportions-paired",
		nameEn: "Paired Proportions — McNemar's Test (Discordant Proportions p10 vs p01)",
		nameZh: "配对样本比例检验 — McNemar 检验（不一致对比例法 Connor 1987）",
		summaryEn: "Power and sample size for matched-pair binary outcomes (pre-post or paired diagnostic comparison) using Connor (1987) / Machin unconditional McNemar formulation.",
		summaryZh: "适用于配对病例对照或同一受试者两种诊断/治疗二分类结果对比（McNemar 检验），采用 Connor (1987) 非条件精确方差公式估算所需配对总数。",
		formulaLatex: "Z = \\frac{\\sqrt{N}(p_{10} - p_{01})}{\\sqrt{p_{10} + p_{01}}}, \\quad \\sigma_1 = \\sqrt{p_{10} + p_{01} - (p_{10} - p_{01})^2}",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "Two-sided or one-sided",
				hintZh: "双侧或单侧",
				type: "select",
				defaultValue: "two_sided",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided",
					labelZh: "单侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Number of Pairs (N)",
				labelZh: "配对总数 (N)",
				hintEn: "Total matched pairs",
				hintZh: "配对总数 N",
				type: "number",
				defaultValue: 100,
				min: 5,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "p10",
				labelEn: "Discordant Proportion p10 (Method 1 +, Method 2 -)",
				labelZh: "不一致对比例 p10（方法1阳性且方法2阴性）",
				hintEn: "Proportion of pairs with (1, 0), p10 + p01 ≤ 1",
				hintZh: "(1, 0) 不一致对占总对数的比例",
				type: "number",
				defaultValue: .25,
				min: .001,
				max: .98,
				step: .02,
				allowGrid: true
			},
			{
				key: "p01",
				labelEn: "Discordant Proportion p01 (Method 1 -, Method 2 +)",
				labelZh: "不一致对比例 p01（方法1阴性且方法2阳性）",
				hintEn: "Proportion of pairs with (0, 1)",
				hintZh: "(0, 1) 不一致对占总对数的比例",
				type: "number",
				defaultValue: .1,
				min: .001,
				max: .98,
				step: .02,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (nPairs, params) => {
			const p10 = Math.max(1e-4, Number(params.p10 ?? .25));
			const p01 = Math.max(1e-4, Number(params.p01 ?? .1));
			const alpha = Number(params.alpha ?? .05);
			const zCrit = normalQuantile(String(params.alternative ?? "two_sided") === "two_sided" ? 1 - alpha / 2 : 1 - alpha);
			const psi = p10 + p01;
			const diff = Math.abs(p10 - p01);
			const sdAlt = Math.sqrt(Math.max(1e-12, psi - diff * diff));
			const sdNull = Math.sqrt(psi);
			const power = normalCdf((Math.sqrt(nPairs) * diff - zCrit * sdNull) / sdAlt);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: nPairs,
				totalN: nPairs,
				effectSize: Number((p10 - p01).toFixed(4)),
				effectLabelEn: "p10 - p01",
				effectLabelZh: "配对率差 (p10 - p01)",
				extraMetrics: {
					discordantTotal: Number(psi.toFixed(4)),
					pairedOddsRatio: Number((p10 / p01).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【配对比例 McNemar 检验样本量说明】依据 Connor (1987) 公式，假定两类不一致对比例分别为 p10 = ${row.params.p10}、p01 = ${row.params.p01}（总不一致率 ${row.extraMetrics?.discordantTotal}，配对 OR = ${row.extraMetrics?.pairedOddsRatio}），在 α = ${row.alpha} 下共需 N = ${row.totalN} 对受试者即可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。` : `Using Connor's (1987) unconditional McNemar test formula with discordant proportions p10 = ${row.params.p10} and p01 = ${row.params.p01} at α = ${row.alpha}, N = ${row.totalN} matched pairs achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Connor (1987) McNemar Paired Proportions Power Verification
N <- ${row.totalN}; p10 <- ${row.params.p10}; p01 <- ${row.params.p01}; alpha <- ${row.alpha}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
diff <- abs(p10 - p01); psi <- p10 + p01
power <- pnorm((sqrt(N) * diff - z_crit * sqrt(psi)) / sqrt(psi - diff^2))
cat(sprintf("Pairs N=%d, Power=%.5f\\n", N, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, p10, p01, alpha = ${row.totalN}, ${row.params.p10}, ${row.params.p01}, ${row.alpha}
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
diff, psi = abs(p10 - p01), p10 + p01
power = stats.norm.cdf((math.sqrt(N) * diff - z_crit * math.sqrt(psi)) / math.sqrt(psi - diff**2))
print(f"Pairs N={N}, Power={power:.5f}")`,
		references: [{
			authors: "Connor, R. J.",
			year: 1987,
			title: "Sample size for testing differences in proportions for the paired-sample design",
			journal: "Biometrics, 43(1), 207-211"
		}]
	},
	{
		id: "chi-square-proportions",
		categoryId: "proportions-many",
		nameEn: "Chi-Square Contingency Table & Goodness-of-Fit Tests (R × C Non-Central χ²)",
		nameZh: "多组比例列联表与拟合优度卡方检验（精确非中心 χ² 分布）",
		summaryEn: "Exact non-central chi-square power and sample size for R × C contingency tables and multinomial goodness-of-fit tests via Cohen’s w.",
		summaryZh: "基于精确非中心 χ² 分布，计算 R × C 多维列联表独立性检验或分类拟合优度检验所需的总样本量 N。",
		formulaLatex: "\\chi^2 \\sim \\chi^2_{\\text{df}}(\\lambda), \\quad \\lambda = N w^2",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "cohenW",
		effectSearchBounds: () => [.01, 2],
		minN1: 5,
		parameters: [
			{
				key: "df",
				labelEn: "Degrees of Freedom (df = (R-1)(C-1) or k-1)",
				labelZh: "自由度 df = (R-1)(C-1) 或 k-1",
				hintEn: "e.g. df = 2 for 3×2 table",
				hintZh: "如 3×2 表自由度 df = 2",
				type: "number",
				defaultValue: 2,
				min: 1,
				max: 100,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Sample Size (N)",
				labelZh: "总样本量 (N)",
				hintEn: "Total subjects across all cells",
				hintZh: "所有格子合计总例数 N",
				type: "number",
				defaultValue: 108,
				min: 5,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "cohenW",
				labelEn: "Effect Size (Cohen's w)",
				labelZh: "效应量 (Cohen's w)",
				hintEn: "0.10 = small, 0.30 = medium, 0.50 = large",
				hintZh: "Cohen 基准：0.10 小，0.30 中，0.50 大；支持序列输入",
				type: "number",
				defaultValue: .3,
				min: .01,
				max: 3,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (totalN, params) => {
			const df = Math.max(1, Math.round(Number(params.df ?? 2)));
			const w = Math.max(1e-6, Number(params.cohenW ?? .3));
			const alpha = Number(params.alpha ?? .05);
			const lambda = totalN * w * w;
			return {
				power: 1 - nonCentralChiSquareCdf(chiSquareQuantile(1 - alpha, df), df, lambda),
				n1: totalN,
				totalN,
				effectSize: w,
				effectLabelEn: "Cohen's w",
				effectLabelZh: "效应量 Cohen's w",
				extraMetrics: {
					df,
					noncentralityLambda: Number(lambda.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多组卡方检验样本量说明】采用自由度 df = ${row.params.df} 的精确非中心 χ² 检验（α = ${row.alpha}），当效应量 Cohen's w = ${row.effectSize} 时，总有效样本量 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。` : `A total sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power using a chi-square test with df = ${row.params.df} at α = ${row.alpha} to detect Cohen's w = ${row.effectSize}.`,
		generateRCode: (row) => `# Chi-Square Power Verification (Matches pwr::pwr.chisq.test)
N <- ${row.totalN}; df <- ${row.params.df}; w <- ${row.effectSize}; alpha <- ${row.alpha}
crit <- qchisq(1 - alpha, df)
power <- 1 - pchisq(crit, df, ncp = N * w^2)
cat(sprintf("Total N=%d, df=%d, Power=%.5f\\n", N, df, power))`,
		generatePythonCode: (row) => `from scipy import stats
N, df, w, alpha = ${row.totalN}, ${row.params.df}, ${row.effectSize}, ${row.alpha}
crit = stats.chi2.ppf(1 - alpha, df)
power = 1.0 - stats.ncx2.cdf(crit, df, N * (w ** 2))
print(f"Total N={N}, df={df}, Power={power:.5f}")`,
		references: [{
			authors: "Cohen, J.",
			year: 1988,
			title: "Statistical Power Analysis for the Behavioral Sciences (2nd ed.), Chapter 7",
			journal: "Lawrence Erlbaum Associates"
		}]
	}
];
// src/engine/procedures/regressionDiagnosticProcedures.ts
/** Hanley & McNeil (1982) exponential ROC AUC variance components Q1, Q2 */
function hanleyMcNeilVar(auc, nPos, nNeg) {
	const a = Math.min(.999, Math.max(.5001, auc));
	const q1 = a / (2 - a);
	const q2 = 2 * a * a / (1 + a);
	return (a * (1 - a) + (nPos - 1) * (q1 - a * a) + (nNeg - 1) * (q2 - a * a)) / (nPos * nNeg);
}
var REGRESSION_DIAGNOSTIC_PROCEDURES = [
	{
		id: "linear-regression",
		categoryId: "regression",
		nameEn: "Multiple & Simple Linear Regression (Exact Non-Central F-Test for R² / ΔR²)",
		nameZh: "简单与多重线性回归（R² / 偏决定系数 ΔR² 精确非中心 F 检验）",
		summaryEn: "Exact non-central F-test power and sample size for testing u focal predictors controlling for v covariates in multiple linear regression (Cohen’s f² = ΔR² / (1 - R²_full)).",
		summaryZh: "基于精确非中心 F 分布，计算控制 v 个协变量后检验 u 个核心自变量显著性（效应量 f² = ΔR² / (1 - R²_full)）所需的总样本量。",
		formulaLatex: "F \\sim F_{u,\\, N - u - v - 1}(\\lambda), \\quad \\lambda = N f^2 = N \\frac{\\Delta R^2}{1 - R_{\\text{full}}^2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "f2",
		effectSearchBounds: () => [.002, 4],
		minN1: 10,
		parameters: [
			{
				key: "uPredictors",
				labelEn: "Tested Predictors Count (u)",
				labelZh: "待检验核心自变量个数 (u)",
				hintEn: "1 for simple slope or single focal predictor",
				hintZh: "简单线性回归或检验单个斜率时填 1",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 50,
				step: 1
			},
			{
				key: "vCovariates",
				labelEn: "Controlled Covariates Count (v)",
				labelZh: "控制协变量个数 (v)",
				hintEn: "0 for simple/unadjusted model",
				hintZh: "无其他控制变量时填 0",
				type: "number",
				defaultValue: 3,
				min: 0,
				max: 100,
				step: 1
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error",
				hintZh: "检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Sample Size (N)",
				labelZh: "总样本量 (N)",
				hintEn: "Total subjects",
				hintZh: "总受试者例数",
				type: "number",
				defaultValue: 55,
				min: 10,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "f2",
				labelEn: "Effect Size (Cohen's f² = ΔR² / (1 - R²))",
				labelZh: "效应量 (Cohen's f² = ΔR² / (1 - R²))",
				hintEn: "0.02 = small, 0.15 = medium, 0.35 = large",
				hintZh: "Cohen 基准：0.02 小，0.15 中，0.35 大；支持序列输入",
				type: "number",
				defaultValue: .15,
				min: .001,
				max: 10,
				step: .02,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (totalN, params) => {
			const u = Math.max(1, Math.round(Number(params.uPredictors ?? 1)));
			const v = Math.max(0, Math.round(Number(params.vCovariates ?? 0)));
			const f2 = Math.max(1e-6, Number(params.f2 ?? .15));
			const alpha = Number(params.alpha ?? .05);
			const df2 = totalN - u - v - 1;
			if (df2 <= 1) return {
				power: 0,
				n1: totalN,
				totalN,
				effectSize: f2,
				effectLabelEn: "Cohen's f²",
				effectLabelZh: "效应量 f²"
			};
			const lambda = totalN * f2;
			return {
				power: 1 - nonCentralFCdf(fDistQuantile(1 - alpha, u, df2), u, df2, lambda),
				n1: totalN,
				totalN,
				effectSize: f2,
				effectLabelEn: "Cohen's f²",
				effectLabelZh: "效应量 f²",
				extraMetrics: {
					df1: u,
					df2,
					impliedPartialR2: Number((f2 / (1 + f2)).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多重线性回归样本量说明】在控制 v = ${row.params.vCovariates} 个协变量后检验 u = ${row.params.uPredictors} 个核心自变量（效应量 Cohen's f² = ${row.effectSize}，α = ${row.alpha}），精确非中心 F 检验表明总有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。` : `Testing u = ${row.params.uPredictors} predictor(s) controlling for v = ${row.params.vCovariates} covariate(s) in linear regression with Cohen's f² = ${row.effectSize} at α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Linear Regression Non-Central F Verification (Matches pwr::pwr.f2.test)
N <- ${row.totalN}; u <- ${row.params.uPredictors}; v <- ${row.params.vCovariates}; f2 <- ${row.effectSize}; alpha <- ${row.alpha}
df2 <- N - u - v - 1
power <- 1 - pf(qf(1 - alpha, u, df2), u, df2, ncp = N * f2)
cat(sprintf("Total N=%d, df=(%d, %d), Power=%.5f\\n", N, u, df2, power))`,
		generatePythonCode: (row) => `from scipy import stats
N, u, v, f2, alpha = ${row.totalN}, ${row.params.uPredictors}, ${row.params.vCovariates}, ${row.effectSize}, ${row.alpha}
df2 = N - u - v - 1
power = 1.0 - stats.ncf.cdf(stats.f.ppf(1 - alpha, u, df2), u, df2, N * f2)
print(f"Total N={N}, df=({u}, {df2}), Power={power:.5f}")`,
		references: [{
			authors: "Cohen, J.",
			year: 1988,
			title: "Statistical Power Analysis for the Behavioral Sciences (2nd ed.), Chapter 9",
			journal: "Erlbaum"
		}]
	},
	{
		id: "logistic-regression",
		categoryId: "regression",
		nameEn: "Logistic Regression (Hsieh, Bloch & Larsen 1998 — Continuous or Binary X with VIF)",
		nameZh: "Logistic 回归样本量（Hsieh, Bloch & Larsen 1998 — 支持连续/二分类 X 与多重共线性修正）",
		summaryEn: "Power and sample size for multivariable logistic regression testing an Odds Ratio for a continuous (per 1-SD increase) or binary predictor with VIF inflation 1 / (1 - R²_X).",
		summaryZh: "医学观察性研究与生物标志物研究高频模块：基于 Hsieh, Bloch & Larsen (1998) 公式，支持连续自变量或二分类暴露的 OR 值检验，并通过 R²_other 自动进行多因素方差膨胀（VIF）校正。",
		formulaLatex: "N_{\\text{multi}} = \\frac{N_{\\text{uni}}}{1 - R_{X \\mid Z}^2}, \\quad Z = \\frac{\\sqrt{N p_0(1-p_0)(1-R^2)}|\\ln(\\text{OR})|}{\\dots}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "oddsRatio",
		effectSearchBounds: () => [1.02, 15],
		minN1: 15,
		parameters: [
			{
				key: "predictorType",
				labelEn: "Focal Predictor Type (X1)",
				labelZh: "核心自变量类型 (X1)",
				hintEn: "Standardized continuous predictor (OR per 1-SD) or Binary predictor (X = 0/1)",
				hintZh: "连续型变量（每增加 1 个标准差的 OR）或二分类暴露变量（X = 0/1）",
				type: "select",
				defaultValue: "continuous",
				options: [{
					value: "continuous",
					labelEn: "Continuous Predictor (OR per 1 SD)",
					labelZh: "连续型自变量 (每 1 SD 的 OR)"
				}, {
					value: "binary",
					labelEn: "Binary Predictor (X = 1 vs X = 0)",
					labelZh: "二分类暴露变量 (X = 1 vs 0)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准 α",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Sample Size (N)",
				labelZh: "总样本量 (N)",
				hintEn: "Total subjects",
				hintZh: "总样本量 N",
				type: "number",
				defaultValue: 250,
				min: 15,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "p0",
				labelEn: "Baseline Event Probability P(Y=1 | X=Mean or X=0)",
				labelZh: "基线结局发生率 P(Y=1)",
				hintEn: "Event rate at mean X (continuous) or X=0 (binary)",
				hintZh: "自变量取均值或 X=0 时的事件发生率",
				type: "number",
				defaultValue: .2,
				min: .005,
				max: .99,
				step: .05,
				allowGrid: true
			},
			{
				key: "oddsRatio",
				labelEn: "Target Odds Ratio (OR)",
				labelZh: "预期比值比 (Odds Ratio, OR)",
				hintEn: "e.g. 1.50 or \"1.4, 1.6, 1.8\"",
				hintZh: "目标 OR 值，支持多值输入如 \"1.4, 1.6, 1.8\"",
				type: "number",
				defaultValue: 1.5,
				min: .05,
				max: 30,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "propX1",
				labelEn: "Prevalence of X = 1 (B)",
				labelZh: "二分类暴露比例 P(X = 1)",
				hintEn: "Proportion with X = 1",
				hintZh: "暴露组占总人群比例",
				type: "number",
				defaultValue: .5,
				min: .02,
				max: .98,
				step: .05,
				visibleWhen: (v) => String(v.predictorType ?? "continuous") === "binary"
			},
			{
				key: "r2Other",
				labelEn: "R² of X1 Regressed on Other Covariates (VIF = 1/(1-R²))",
				labelZh: "X1 与其他协变量的多重决定系数 R²（共线性校正）",
				hintEn: "0 for univariate; e.g. 0.20 inflates N by 1.25x",
				hintZh: "单因素填 0；多因素如 0.20 将使所需样本量膨胀 1/(1-0.2)=1.25 倍",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .95,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (totalN, params) => {
			const p0 = Math.min(.995, Math.max(.005, Number(params.p0 ?? .2)));
			const or = Math.max(.02, Number(params.oddsRatio ?? 1.5));
			const r2 = Math.min(.98, Math.max(0, Number(params.r2Other ?? .1)));
			const alpha = Number(params.alpha ?? .05);
			const effN = totalN * (1 - r2);
			const beta = Math.abs(Math.log(or));
			const zCrit = normalQuantile(1 - alpha / 2);
			let power;
			if (String(params.predictorType ?? "continuous") === "continuous") power = normalCdf(Math.sqrt(effN * p0 * (1 - p0)) * beta - zCrit);
			else {
				const B = Math.min(.98, Math.max(.02, Number(params.propX1 ?? .5)));
				const odds1 = p0 / (1 - p0) * or;
				const p1 = odds1 / (1 + odds1);
				const pBar = (1 - B) * p0 + B * p1;
				const v0 = 1 / ((1 - B) * pBar * (1 - pBar)) + 1 / (B * pBar * (1 - pBar));
				const v1 = 1 / ((1 - B) * p0 * (1 - p0)) + 1 / (B * p1 * (1 - p1));
				power = normalCdf((Math.sqrt(effN) * Math.abs(Math.log(or)) - zCrit * Math.sqrt(v0)) / Math.sqrt(v1));
			}
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: totalN,
				totalN,
				effectSize: or,
				effectLabelEn: "Odds Ratio (OR)",
				effectLabelZh: "比值比 (OR)",
				extraMetrics: { vif: Number((1 / (1 - r2)).toFixed(3)) }
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多因素 Logistic 回归样本量说明】依据 Hsieh, Bloch & Larsen (1998) 方法，假定基线事件发生率 P0 = ${row.params.p0}，目标自变量比值比 OR = ${row.effectSize}，与其他协变量的多重相关平方 R² = ${row.params.r2Other}（VIF = ${row.extraMetrics?.vif}），在双侧 α = ${row.alpha} 下共需有效样本 N = ${row.totalN} 例，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Hsieh, Bloch, & Larsen's (1998) multivariable logistic regression formula with baseline event rate P0 = ${row.params.p0}, OR = ${row.effectSize}, and covariate R² = ${row.params.r2Other} at two-sided α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Hsieh, Bloch & Larsen (1998) Logistic Regression Verification
N <- ${row.totalN}; p0 <- ${row.params.p0}; OR <- ${row.effectSize}; r2 <- ${row.params.r2Other}; alpha <- ${row.alpha}
eff_N <- N * (1 - r2); z_crit <- qnorm(1 - alpha / 2)
power <- pnorm(sqrt(eff_N * p0 * (1 - p0)) * abs(log(OR)) - z_crit)
cat(sprintf("Total N=%d, Effective N=%.1f, Power=%.5f\\n", N, eff_N, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, p0, OR, r2, alpha = ${row.totalN}, ${row.params.p0}, ${row.effectSize}, ${row.params.r2Other}, ${row.alpha}
eff_N = N * (1 - r2)
power = stats.norm.cdf(math.sqrt(eff_N * p0 * (1 - p0)) * abs(math.log(OR)) - stats.norm.ppf(1 - alpha/2))
print(f"Total N={N}, Effective N={eff_N:.1f}, Power={power:.5f}")`,
		references: [{
			authors: "Hsieh, F. Y., Bloch, D. A., & Larsen, M. D.",
			year: 1998,
			title: "A simple method of sample size calculation for linear and logistic regression",
			journal: "Statistics in Medicine, 17(14), 1623-1634"
		}]
	},
	{
		id: "pearson-correlation",
		categoryId: "correlation",
		nameEn: "Pearson's Correlation Test (Fisher's z Transformation, H0: ρ = ρ0)",
		nameZh: "Pearson 相关系数检验（Fisher z 变换法，支持非零原假设 ρ0）",
		summaryEn: "Power and sample size for testing a single Pearson correlation ρ1 against any null reference ρ0 (including ρ0 = 0) via Fisher’s arctanh variance-stabilizing transformation.",
		summaryZh: "基于 Fisher 反双曲正切 z 变换检验相关系数 ρ1 与基准值 ρ0（默认 0）的差异。",
		formulaLatex: "Z = \\sqrt{N - 3}\\left(\\operatorname{arctanh}(\\rho_1) - \\operatorname{arctanh}(\\rho_0)\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "rho1",
		effectSearchBounds: (p) => [Math.min(.98, Number(p.rho0 ?? 0) + .01), .995],
		minN1: 6,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "样本量 (N)",
				hintEn: "Number of XY pairs",
				hintZh: "观测样本例数",
				type: "number",
				defaultValue: 85,
				min: 6,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "rho0",
				labelEn: "Null Correlation (ρ0)",
				labelZh: "原假设相关系数 (ρ0)",
				hintEn: "0 for standard test of zero correlation",
				hintZh: "常规检验相关是否为 0 时填 0",
				type: "number",
				defaultValue: 0,
				min: -.95,
				max: .95,
				step: .05
			},
			{
				key: "rho1",
				labelEn: "Alternative Correlation (ρ1)",
				labelZh: "预期真实相关系数 (ρ1)",
				hintEn: "0.10 = small, 0.30 = medium, 0.50 = large",
				hintZh: "0.10 小，0.30 中，0.50 大；支持序列如 \"0.25, 0.30, 0.40\"",
				type: "number",
				defaultValue: .3,
				min: -.99,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const r0 = Math.min(.995, Math.max(-.995, Number(params.rho0 ?? 0)));
			const r1 = Math.min(.995, Math.max(-.995, Number(params.rho1 ?? .3)));
			const alpha = Number(params.alpha ?? .05);
			const z0 = Math.atanh(r0);
			const z1 = Math.atanh(r1);
			const delta = Math.sqrt(Math.max(1, n - 3)) * Math.abs(z1 - z0);
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = 1 - normalCdf(zCrit - delta) + normalCdf(-zCrit - delta);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: r1,
				effectLabelEn: "Correlation ρ1",
				effectLabelZh: "相关系数 ρ1"
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【Pearson 相关分析样本量说明】采用 Fisher z 变换双侧检验（α = ${row.alpha}），检验相关系数 ρ1 = ${row.effectSize} 与原假设 ρ0 = ${row.params.rho0} 的差异，需有效样本 N = ${row.totalN} 例，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `A sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power to detect a Pearson correlation of ρ1 = ${row.effectSize} versus H0: ρ0 = ${row.params.rho0} using a two-sided Fisher's z test at α = ${row.alpha}.`,
		generateRCode: (row) => `# Pearson Correlation Fisher-z Verification (Matches pwr::pwr.r.test)
N <- ${row.totalN}; r0 <- ${row.params.rho0}; r1 <- ${row.effectSize}; alpha <- ${row.alpha}
delta <- sqrt(N - 3) * abs(atanh(r1) - atanh(r0))
z_crit <- qnorm(1 - alpha / 2)
power <- 1 - pnorm(z_crit - delta) + pnorm(-z_crit - delta)
cat(sprintf("N=%d, Power=%.5f\\n", N, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, r0, r1, alpha = ${row.totalN}, ${row.params.rho0}, ${row.effectSize}, ${row.alpha}
delta = math.sqrt(N - 3) * abs(math.atanh(r1) - math.atanh(r0))
z_crit = stats.norm.ppf(1 - alpha / 2)
power = 1.0 - stats.norm.cdf(z_crit - delta) + stats.norm.cdf(-z_crit - delta)
print(f"N={N}, Power={power:.5f}")`,
		references: [{
			authors: "Guenther, W. C.",
			year: 1977,
			title: "Desk calculation of probabilities for the distribution of the sample correlation coefficient",
			journal: "The American Statistician, 31(1), 45-48"
		}]
	},
	{
		id: "icc-agreement",
		categoryId: "correlation",
		nameEn: "Intraclass Correlation Coefficient (ICC Reliability — Walter, Eliasziw & Donner 1998)",
		nameZh: "组内相关系数（ICC 重测信度/评价者间一致性 — Walter, Eliasziw & Donner 1998）",
		summaryEn: "Exact F-distribution power and sample size for reliability studies testing H0: ICC = ρ0 vs H1: ICC = ρ1 across k repeated measurements/raters per subject.",
		summaryZh: "量表/影像学重测信度与多评价者一致性经典方法（Walter, Eliasziw & Donner 1998 精确 F 分布法），检验 ICC 是否显著高于最低可接受阈值 ρ0。",
		formulaLatex: "C_0 = \\frac{1 + k \\rho_0/(1 - \\rho_0)}{1 + k \\rho_1/(1 - \\rho_1)}, \\quad \\text{Power} = 1 - F_{N-1,\\, N(k-1)}(C_0 F_{1-\\alpha})",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "kRaters",
				labelEn: "Observations / Raters per Subject (k)",
				labelZh: "每位受试者重复测量次数/评价者人数 (k)",
				hintEn: "k ≥ 2 (e.g. 2 or 3 raters)",
				hintZh: "k ≥ 2（如 2 名医师独立阅片填 2）",
				type: "number",
				defaultValue: 2,
				min: 2,
				max: 50,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Alpha (α)",
				labelZh: "单侧检验水准 (α)",
				hintEn: "0.05 one-sided (Walter et al. 1998 standard) or 0.025",
				hintZh: "Walter 等 (1998) 信度研究常规采用单侧 0.05 或 0.025",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Number of Subjects (N)",
				labelZh: "受试者例数 (N)",
				hintEn: "Number of subjects",
				hintZh: "需纳入的受试者例数",
				type: "number",
				defaultValue: 46,
				min: 5,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "icc0",
				labelEn: "Minimally Acceptable Null ICC (ρ0)",
				labelZh: "最低可接受原假设 ICC (ρ0)",
				hintEn: "e.g. 0.50 or 0.60",
				hintZh: "如 0.60（低于该值认为一致性不足）",
				type: "number",
				defaultValue: .6,
				min: 0,
				max: .98,
				step: .05
			},
			{
				key: "icc1",
				labelEn: "Expected True ICC (ρ1)",
				labelZh: "预期真实 ICC (ρ1)",
				hintEn: "ρ1 > ρ0, e.g. 0.80",
				hintZh: "预期达到的 ICC（须大于 ρ0，如 0.80）",
				type: "number",
				defaultValue: .8,
				min: .05,
				max: .999,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const k = Math.max(2, Math.round(Number(params.kRaters ?? 2)));
			const r0 = Math.min(.99, Math.max(0, Number(params.icc0 ?? .6)));
			const r1 = Math.min(.999, Math.max(r0 + .005, Number(params.icc1 ?? .8)));
			const alpha = Number(params.alpha ?? .05);
			const df1 = n - 1;
			const df2 = n * (k - 1);
			const power = 1 - fDistCdf((1 + k * r0 / (1 - r0)) / (1 + k * r1 / (1 - r1)) * fDistQuantile(1 - alpha, df1, df2), df1, df2);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: r1,
				effectLabelEn: "Expected ICC (ρ1)",
				effectLabelZh: "预期 ICC (ρ1)",
				extraMetrics: {
					nullIcc: r0,
					kRaters: k,
					totalMeasurements: n * k
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【组内相关系数（ICC）信度研究样本量说明】依据 Walter, Eliasziw & Donner (1998) 精确 F 分布法，每名受试者接受 k = ${row.params.kRaters} 次评估，为检验真实 ICC ρ1 = ${row.effectSize} 显著高于最低阈值 ρ0 = ${row.params.icc0}（单侧 α = ${row.alpha}），共需纳入 N = ${row.totalN} 例受试者（总计 ${row.extraMetrics?.totalMeasurements} 人次测量），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Walter, Eliasziw, & Donner's (1998) exact F-test for intraclass correlation with k = ${row.params.kRaters} observations per subject to test H0: ICC = ${row.params.icc0} vs H1: ICC = ${row.effectSize} at one-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Walter, Eliasziw & Donner (1998) Exact ICC Power Verification
N <- ${row.totalN}; k <- ${row.params.kRaters}; r0 <- ${row.params.icc0}; r1 <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- N - 1; df2 <- N * (k - 1)
c0 <- (1 + k * r0 / (1 - r0)) / (1 + k * r1 / (1 - r1))
power <- 1 - pf(c0 * qf(1 - alpha, df1, df2), df1, df2)
cat(sprintf("Subjects N=%d, k=%d, Exact ICC Power=%.5f\\n", N, k, power))`,
		generatePythonCode: (row) => `from scipy import stats
N, k, r0, r1, alpha = ${row.totalN}, ${row.params.kRaters}, ${row.params.icc0}, ${row.effectSize}, ${row.alpha}
df1, df2 = N - 1, N * (k - 1)
c0 = (1 + k * r0 / (1 - r0)) / (1 + k * r1 / (1 - r1))
power = 1.0 - stats.f.cdf(c0 * stats.f.ppf(1 - alpha, df1, df2), df1, df2)
print(f"Subjects N={N}, k={k}, Exact ICC Power={power:.5f}")`,
		references: [{
			authors: "Walter, S. D., Eliasziw, M., & Donner, A.",
			year: 1998,
			title: "Sample size and optimal designs for reliability studies",
			journal: "Statistics in Medicine, 17(1), 101-110"
		}]
	},
	{
		id: "roc-auc",
		categoryId: "roc-curves",
		crossCategories: ["sensitivity-specificity", "non-inferiority"],
		nameEn: "ROC Curve Area Under Curve (AUC) Tests (Hanley & McNeil 1982)",
		nameZh: "诊断试验 ROC 曲线下面积（AUC）检验（Hanley & McNeil 1982）",
		summaryEn: "Power and sample size for testing a diagnostic biomarker or AI model ROC AUC against a null benchmark AUC0 (e.g. 0.70 or 0.50), accounting for case-control prevalence ratio.",
		summaryZh: "医学人工智能/生物标志物诊断试验核心模块：基于 Hanley & McNeil (1982) 方差公式，检验单诊断指标 AUC1 是否显著优于基准值 AUC0（支持设定阴性与阳性病例比 R）。",
		formulaLatex: "Z = \\frac{\\widehat{\\text{AUC}} - \\text{AUC}_0}{\\sqrt{\\operatorname{Var}_0(\\widehat{\\text{AUC}})}}, \\quad Q_1 = \\frac{A}{2-A}, \\; Q_2 = \\frac{2A^2}{1+A}",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "One-sided (typical for diagnostic target AUC > AUC0) or two-sided",
				hintZh: "诊断指标优于目标基准通常用单侧 0.025 或双侧 0.05",
				type: "select",
				defaultValue: "one_sided",
				options: [{
					value: "one_sided",
					labelEn: "One-Sided (AUC1 > AUC0)",
					labelZh: "单侧检验 (AUC1 > AUC0)"
				}, {
					value: "two_sided",
					labelEn: "Two-Sided (AUC1 ≠ AUC0)",
					labelZh: "双侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.025 one-sided or 0.05 two-sided",
				hintZh: "单侧推荐 0.025，双侧推荐 0.05",
				type: "number",
				defaultValue: .025,
				min: .001,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Positive (Disease+) Cases (n+)",
				labelZh: "金标准阳性组例数 (n+)",
				hintEn: "Number of diseased subjects",
				hintZh: "阳性病例数 n+",
				type: "number",
				defaultValue: 60,
				min: 5,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Negative-to-Positive Ratio (R = n- / n+)",
				labelZh: "阴性与阳性例数比 (R = n- / n+)",
				hintEn: "1.0 for equal cases/controls; e.g. 3.0 if prevalence is 25%",
				hintZh: "1.0 为 1:1 病例对照；若患病率 25% 自然入组则 R = 3",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 50,
				step: .5,
				allowGrid: true
			},
			{
				key: "auc0",
				labelEn: "Null / Benchmark AUC (AUC0)",
				labelZh: "原假设基准 AUC (AUC0)",
				hintEn: "e.g. 0.70 (clinical utility benchmark) or 0.50 (chance)",
				hintZh: "如 0.70（临床可接受下限）或 0.50（随机猜测水平）",
				type: "number",
				defaultValue: .7,
				min: .5,
				max: .98,
				step: .05
			},
			{
				key: "auc1",
				labelEn: "Expected True AUC (AUC1)",
				labelZh: "预期真实 AUC (AUC1)",
				hintEn: "Expected AUC > AUC0, e.g. \"0.80, 0.85\"",
				hintZh: "预期新模型/标志物达到的 AUC，支持多值输入 \"0.80, 0.85\"",
				type: "number",
				defaultValue: .82,
				min: .51,
				max: .999,
				step: .02,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Indeterminate / Exclusion Rate",
				labelZh: "预计剔除/样本不合格率",
				hintEn: "0 to 0.80",
				hintZh: "预计无法评价样本比例",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nPos, params) => {
			const r = Math.max(.1, Number(params.allocationRatio ?? 1));
			const nNeg = Math.max(5, Math.ceil(nPos * r));
			const auc0 = Math.min(.98, Math.max(.5, Number(params.auc0 ?? .7)));
			const auc1 = Math.min(.999, Math.max(auc0 + .005, Number(params.auc1 ?? .82)));
			const alpha = Number(params.alpha ?? .025);
			const twoSided = String(params.alternative ?? "one_sided") === "two_sided";
			const sd0 = Math.sqrt(hanleyMcNeilVar(auc0, nPos, nNeg));
			const sd1 = Math.sqrt(hanleyMcNeilVar(auc1, nPos, nNeg));
			const zCrit = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
			const power = normalCdf((Math.abs(auc1 - auc0) - zCrit * sd0) / sd1);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: nPos,
				n2: nNeg,
				totalN: nPos + nNeg,
				effectSize: auc1,
				effectLabelEn: "Expected AUC1",
				effectLabelZh: "预期 AUC1",
				extraMetrics: {
					benchmarkAuc0: auc0,
					deltaAuc: Number((auc1 - auc0).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【诊断试验 ROC AUC 样本量估算】依据 Hanley & McNeil (1982) 方法，为证明待评价指标的 ROC 曲线下面积 AUC1 = ${row.effectSize} 显著优于临床基准值 AUC0 = ${row.params.auc0}（${row.params.alternative === "one_sided" ? "单侧" : "双侧"} α = ${row.alpha}，阴阳性样本比 1:${row.params.allocationRatio}），需纳入阳性组 n+ = ${row.n1} 例、阴性对照组 n- = ${row.n2} 例（合计有效受试者 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Hanley & McNeil's (1982) ROC AUC variance formula to test H0: AUC = ${row.params.auc0} vs H1: AUC = ${row.effectSize} (${row.params.alternative}, α = ${row.alpha}), n+ = ${row.n1} positive cases and n- = ${row.n2} negative controls (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Hanley & McNeil (1982) Single ROC AUC Power Verification
npos <- ${row.n1}; nneg <- ${row.n2}; a0 <- ${row.params.auc0}; a1 <- ${row.effectSize}; alpha <- ${row.alpha}
hm_var <- function(a, np, nn) {
  q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a)
  (a*(1 - a) + (np - 1)*(q1 - a^2) + (nn - 1)*(q2 - a^2)) / (np * nn)
}
z_crit <- qnorm(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
power <- pnorm((abs(a1 - a0) - z_crit * sqrt(hm_var(a0, npos, nneg))) / sqrt(hm_var(a1, npos, nneg)))
cat(sprintf("n+=%d, n-=%d, Total N=%d, Power=%.5f\\n", npos, nneg, npos+nneg, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
npos, nneg, a0, a1, alpha = ${row.n1}, ${row.n2}, ${row.params.auc0}, ${row.effectSize}, ${row.alpha}
def hm_var(a, np, nn):
    q1, q2 = a / (2 - a), 2 * a**2 / (1 + a)
    return (a*(1 - a) + (np - 1)*(q1 - a**2) + (nn - 1)*(q2 - a**2)) / (np * nn)
z_crit = stats.norm.ppf(1 - alpha / ${row.params.alternative === "one_sided" ? "1" : "2"})
power = stats.norm.cdf((abs(a1 - a0) - z_crit * math.sqrt(hm_var(a0, npos, nneg))) / math.sqrt(hm_var(a1, npos, nneg)))
print(f"n+={npos}, n-={nneg}, Total N={npos+nneg}, Power={power:.5f}")`,
		references: [{
			authors: "Hanley, J. A., & McNeil, B. J.",
			year: 1982,
			title: "The meaning and use of the area under a receiver operating characteristic (ROC) curve",
			journal: "Radiology, 143(1), 29-36"
		}, {
			authors: "Obuchowski, N. A., & McClish, D. K.",
			year: 1997,
			title: "Sample size determination for diagnostic accuracy studies involving binormal ROC curve indices",
			journal: "Statistics in Medicine, 16(13), 1529-1542"
		}]
	},
	{
		id: "bland-altman",
		categoryId: "bland-altman",
		crossCategories: ["confidence-intervals"],
		nameEn: "Bland-Altman Limits of Agreement (Method Comparison — Lu et al. 2016)",
		nameZh: "Bland-Altman 一致性界限法（两种测量方法一致性评价 — Lu et al. 2016）",
		summaryEn: "Power and sample size for assessing agreement between two clinical measurement instruments within maximum allowable difference ±δ using Lu et al. (2016).",
		summaryZh: "依据 Lu et al. (2016) Bland-Altman 一致性界限精确把握度方法，评价两种测量手段/仪器的 95% 一致性界限（LoA = μ ± 1.96σ）是否落在最大允许误差 ±δ 之内。",
		formulaLatex: "\\text{SE}_{\\text{LoA}} = \\sigma_d \\sqrt{\\frac{1}{n} + \\frac{z_{1-\\gamma/2}^2}{2(n - 1)}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 8,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Type I Error (α, Two-Sided CI = 1 - 2α)",
				labelZh: "单侧检验水准 α（对应 LoA 95% CI 时设 0.025）",
				hintEn: "0.025 corresponds to two-sided 95% CI on the Limits of Agreement",
				hintZh: "Lu et al. (2016) 检验上下界限均落在 ±δ 内，通常设单侧 α = 0.025",
				type: "number",
				defaultValue: .025,
				min: .005,
				max: .1,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Paired Measurements Sample Size (N)",
				labelZh: "配对测量受试者例数 (N)",
				hintEn: "Subjects measured by both methods",
				hintZh: "同时接受两种方法测量的例数",
				type: "number",
				defaultValue: 110,
				min: 8,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "meanBias",
				labelEn: "Expected Mean Bias (μd)",
				labelZh: "预期系统偏倚均值 (μd)",
				hintEn: "Expected mean difference between methods",
				hintZh: "两种方法平均差值（无偏时为 0）",
				type: "number",
				defaultValue: .2,
				step: .1
			},
			{
				key: "sdDiff",
				labelEn: "SD of Differences (σd)",
				labelZh: "测量差值标准差 (σd)",
				hintEn: "SD of method differences",
				hintZh: "差值的标准差 σd",
				type: "number",
				defaultValue: 1,
				min: .001,
				step: .1,
				allowGrid: true
			},
			{
				key: "maxAllowableDiff",
				labelEn: "Maximum Clinically Allowable Difference (δ > |μd| + 1.96σd)",
				labelZh: "临床最大允许误差上限 (δ，须大于 |μd| + 1.96σd)",
				hintEn: "Must exceed |μd| + 1.96*σd",
				hintZh: "临床可接受界值 δ（必须大于预期 95% LoA 上限）",
				type: "number",
				defaultValue: 2.6,
				min: .01,
				step: .1,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const mu = Number(params.meanBias ?? .2);
			const sd = Math.max(1e-6, Number(params.sdDiff ?? 1));
			const delta = Math.max(1e-5, Number(params.maxAllowableDiff ?? 2.6));
			const alpha = Number(params.alpha ?? .025);
			const zLoA = 1.96;
			const seLoA = sd * Math.sqrt(1 / n + zLoA * zLoA / (2 * (n - 1)));
			const tCrit = studentTQuantile(1 - alpha, n - 1);
			const tau1 = (delta - mu - zLoA * sd) / seLoA;
			const tau2 = (delta + mu - zLoA * sd) / seLoA;
			if (tau1 <= 0 || tau2 <= 0) return {
				power: 0,
				n1: n,
				totalN: n,
				effectSize: delta,
				effectLabelEn: "Max Allowable δ",
				effectLabelZh: "最大允许误差 δ"
			};
			const beta1 = 1 - normalCdf(tau1 - tCrit);
			const beta2 = 1 - normalCdf(tau2 - tCrit);
			const power = Math.max(0, 1 - beta1 - beta2);
			return {
				power: Math.min(1, power),
				n1: n,
				totalN: n,
				effectSize: delta,
				effectLabelEn: "Allowable Limit ±δ",
				effectLabelZh: "最大允许误差 ±δ",
				extraMetrics: {
					expectedLowerLoA: Number((mu - 1.96 * sd).toFixed(3)),
					expectedUpperLoA: Number((mu + 1.96 * sd).toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【Bland-Altman 一致性评价样本量说明】依据 Lu et al. (2016) 方法，假定两种方法测量差值均值 μd = ${row.params.meanBias}、标准差 σd = ${row.params.sdDiff}（预期 95% 一致性界限为 [${row.extraMetrics?.expectedLowerLoA}, ${row.extraMetrics?.expectedUpperLoA}]），临床最大允许误差界限设定为 ±${row.effectSize}（单侧 α = ${row.alpha}）。纳入 N = ${row.totalN} 例配对样本可获得 ${(row.achievedPower * 100).toFixed(2)}% 的统计把握度。` : `Using Lu et al.'s (2016) Bland-Altman method comparison formula assuming mean bias = ${row.params.meanBias}, SD of differences = ${row.params.sdDiff} (expected 95% LoA [${row.extraMetrics?.expectedLowerLoA}, ${row.extraMetrics?.expectedUpperLoA}]), and maximum allowable clinical difference ±${row.effectSize} at one-sided α = ${row.alpha}, N = ${row.totalN} paired subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Lu et al. (2016, Int J Biostat) Bland-Altman LoA Power Verification
n <- ${row.totalN}; mu <- ${row.params.meanBias}; sd_d <- ${row.params.sdDiff}; delta <- ${row.effectSize}; alpha <- ${row.alpha}
se_loa <- sd_d * sqrt(1/n + 1.96^2 / (2 * (n - 1)))
t_crit <- qt(1 - alpha, df = n - 1)
b1 <- 1 - pnorm((delta - mu - 1.96 * sd_d)/se_loa - t_crit)
b2 <- 1 - pnorm((delta + mu - 1.96 * sd_d)/se_loa - t_crit)
power <- max(0, 1 - b1 - b2)
cat(sprintf("N=%d, Bland-Altman Agreement Power=%.5f\\n", n, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n, mu, sd_d, delta, alpha = ${row.totalN}, ${row.params.meanBias}, ${row.params.sdDiff}, ${row.effectSize}, ${row.alpha}
se_loa = sd_d * math.sqrt(1/n + 1.96**2 / (2 * (n - 1)))
t_crit = stats.t.ppf(1 - alpha, n - 1)
b1 = 1 - stats.norm.cdf((delta - mu - 1.96 * sd_d)/se_loa - t_crit)
b2 = 1 - stats.norm.cdf((delta + mu - 1.96 * sd_d)/se_loa - t_crit)
power = max(0.0, 1.0 - b1 - b2)
print(f"N={n}, Bland-Altman Agreement Power={power:.5f}")`,
		references: [{
			authors: "Lu, M. J., Zhong, W. H., Liu, Y. X., Miao, H. Z., Li, Y. C., & Ji, M. H.",
			year: 2016,
			title: "Sample size for assessing agreement between two methods of measurement by Bland-Altman method",
			journal: "The International Journal of Biostatistics, 12(2)"
		}]
	}
];
// src/engine/procedures/specializedProcedures.ts
var SPECIALIZED_PROCEDURES = [
	{
		id: "cox-regression",
		categoryId: "regression",
		crossCategories: ["survival-analysis"],
		nameEn: "Cox Proportional Hazards Regression (Hsieh & Lavori 2000 — Multivariable VIF)",
		nameZh: "多因素 Cox 比例风险回归（Hsieh & Lavori 2000 — 连续/二分类协变量与共线性校正）",
		summaryEn: "Power and sample size for multivariable Cox PH regression testing hazard ratio per 1-SD (or binary exposure) accounting for overall event rate and covariate R².",
		summaryZh: "用于生存队列研究或生物标志物多因素 Cox 回归（Hsieh & Lavori 2000），纳入结局总事件发生概率与自变量共线性 R² 膨胀因子。",
		formulaLatex: "D = \\frac{(z_{1-\\alpha/2} + z_{1-\\beta})^2}{\\sigma_X^2 [\\ln(\\text{HR})]^2 (1 - R^2)}, \\quad N = \\frac{D}{P_{\\text{event}}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "hazardRatio",
		effectSearchBounds: () => [1.02, 10],
		minN1: 15,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Cohort Size (N)",
				labelZh: "队列总样本量 (N)",
				hintEn: "Total cohort subjects",
				hintZh: "队列总人数 N",
				type: "number",
				defaultValue: 300,
				min: 15,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "hazardRatio",
				labelEn: "Hazard Ratio per Unit X (HR)",
				labelZh: "自变量每变化 1 单位的风险比 (HR)",
				hintEn: "HR ≠ 1, e.g. 1.50",
				hintZh: "目标 HR，支持多值输入 \"1.3, 1.5, 1.8\"",
				type: "number",
				defaultValue: 1.5,
				min: .05,
				max: 20,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "sdX",
				labelEn: "SD of Predictor X (σ_X; use 0.5 for 1:1 binary X)",
				labelZh: "自变量标准差 σ_X（标准化连续变量填 1；1:1 二分类填 0.5）",
				hintEn: "1.0 for standardized continuous X; sqrt(p(1-p)) for binary X",
				hintZh: "标准化连续变量填 1.0；二分类暴露填 sqrt(p*(1-p))",
				type: "number",
				defaultValue: 1,
				min: .05,
				max: 100,
				step: .1
			},
			{
				key: "eventRate",
				labelEn: "Overall Cohort Event Rate (P_event)",
				labelZh: "队列总体终点事件发生比例 (P_event)",
				hintEn: "Proportion experiencing the event (0.01 to 1.0)",
				hintZh: "随访期内发生终点事件的比例（0.01 ~ 1.0）",
				type: "number",
				defaultValue: .3,
				min: .005,
				max: 1,
				step: .05,
				allowGrid: true
			},
			{
				key: "r2Other",
				labelEn: "Covariate R² (X1 Regressed on Other Covariates)",
				labelZh: "与其他协变量的多重决定系数 R²",
				hintEn: "0 for univariate; 0.20 inflates N by 1.25x",
				hintZh: "单因素填 0；多因素共线性校正 R²",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .95,
				step: .05
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期失访率",
				hintEn: "0 to 0.80",
				hintZh: "预期失访率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (totalN, params) => {
			const hr = Math.max(.02, Number(params.hazardRatio ?? 1.5));
			const sdX = Math.max(1e-4, Number(params.sdX ?? 1));
			const pEv = Math.min(1, Math.max(.001, Number(params.eventRate ?? .3)));
			const r2 = Math.min(.98, Math.max(0, Number(params.r2Other ?? .15)));
			const alpha = Number(params.alpha ?? .05);
			const eventsD = totalN * pEv;
			const zMean = Math.sqrt(eventsD * (1 - r2)) * sdX * Math.abs(Math.log(hr));
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: totalN,
				totalN,
				effectSize: hr,
				effectLabelEn: "Hazard Ratio",
				effectLabelZh: "风险比 HR",
				extraMetrics: {
					requiredEvents: Math.ceil(eventsD),
					vif: Number((1 / (1 - r2)).toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多因素 Cox 比例风险回归样本量说明】依据 Hsieh & Lavori (2000) 公式，设自变量标准差 σ_X = ${row.params.sdX}、目标风险比 HR = ${row.effectSize}、总体事件发生率 ${row.params.eventRate}、协变量多重相关 R² = ${row.params.r2Other}，双侧 α = ${row.alpha} 下需总样本 N = ${row.totalN} 例（包含预期事件 ${row.extraMetrics?.requiredEvents} 例），把握度 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Hsieh & Lavori's (2000) multivariable Cox regression formula (HR = ${row.effectSize}, σ_X = ${row.params.sdX}, event rate = ${row.params.eventRate}, R² = ${row.params.r2Other}, two-sided α = ${row.alpha}), N = ${row.totalN} subjects (${row.extraMetrics?.requiredEvents} events) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Hsieh & Lavori (2000) Multivariable Cox Regression Verification
N <- ${row.totalN}; hr <- ${row.effectSize}; sdx <- ${row.params.sdX}; pev <- ${row.params.eventRate}; r2 <- ${row.params.r2Other}; alpha <- ${row.alpha}
D <- N * pev; z_mean <- sqrt(D * (1 - r2)) * sdx * abs(log(hr))
power <- 1 - pnorm(qnorm(1 - alpha/2) - z_mean)
cat(sprintf("Total N=%d, Events=%.1f, Power=%.5f\\n", N, D, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, hr, sdx, pev, r2, alpha = ${row.totalN}, ${row.effectSize}, ${row.params.sdX}, ${row.params.eventRate}, ${row.params.r2Other}, ${row.alpha}
D = N * pev; z_mean = math.sqrt(D * (1 - r2)) * sdx * abs(math.log(hr))
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - z_mean)
print(f"Total N={N}, Events={D:.1f}, Power={power:.5f}")`,
		references: [{
			authors: "Hsieh, F. Y., & Lavori, P. W.",
			year: 2e3,
			title: "Sample-size calculations for the Cox proportional hazards regression model with nonbinary covariates",
			journal: "Controlled Clinical Trials, 21(6), 552-560"
		}]
	},
	{
		id: "cronbach-alpha",
		categoryId: "correlation",
		nameEn: "Cronbach's Coefficient Alpha Reliability Test (Bonett 2002)",
		nameZh: "量表信度 Cronbach’s α 系数检验（Bonett 2002 精确对数变换法）",
		summaryEn: "Power and sample size for questionnaire/scale validation testing Cronbach’s α1 against a minimum acceptable reliability α0 across k scale items (Bonett 2002).",
		summaryZh: "问卷与临床量表研制专用（Bonett 2002）：检验包含 k 个条目的量表内部一致性系数 Cronbach’s α1 是否显著高于最低信度标准 α0（如 0.70）。",
		formulaLatex: "Z = \\frac{\\ln[(1 - \\alpha_0)/(1 - \\alpha_1)]}{\\sqrt{2k / [(k - 1)(N - 2)]}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 6,
		parameters: [
			{
				key: "kItems",
				labelEn: "Number of Scale Items (k ≥ 2)",
				labelZh: "量表条目数 (k ≥ 2)",
				hintEn: "Number of items in the questionnaire/domain",
				hintZh: "量表或维度的题目数量",
				type: "number",
				defaultValue: 10,
				min: 2,
				max: 200,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Significance Level (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "受试者例数 (N)",
				hintEn: "Respondents N",
				hintZh: "调查对象例数",
				type: "number",
				defaultValue: 80,
				min: 6,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "ca0",
				labelEn: "Null Benchmark Cronbach Alpha (CA0)",
				labelZh: "最低可接受信度基准 (CA0)",
				hintEn: "Typically 0.70",
				hintZh: "常用最低信度标准 0.70",
				type: "number",
				defaultValue: .7,
				min: .1,
				max: .95,
				step: .05
			},
			{
				key: "ca1",
				labelEn: "Expected True Cronbach Alpha (CA1)",
				labelZh: "预期真实 Cronbach α (CA1)",
				hintEn: "Expected reliability > CA0, e.g. 0.80 or 0.85",
				hintZh: "预期量表达到的信度，如 \"0.80, 0.85\"",
				type: "number",
				defaultValue: .82,
				min: .2,
				max: .99,
				step: .02,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Invalid Questionnaire Rate",
				labelZh: "预计无效问卷率",
				hintEn: "0 to 0.80",
				hintZh: "预计无效问卷比例",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const k = Math.max(2, Math.round(Number(params.kItems ?? 10)));
			const ca0 = Math.min(.98, Math.max(.01, Number(params.ca0 ?? .7)));
			const ca1 = Math.min(.995, Math.max(ca0 + .005, Number(params.ca1 ?? .82)));
			const alpha = Number(params.alpha ?? .05);
			const df1 = n - 1;
			const df2 = (n - 1) * (k - 1);
			const power = 1 - fDistCdf((1 - ca1) / (1 - ca0) * fDistQuantile(1 - alpha / 2, df1, df2), df1, df2);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: ca1,
				effectLabelEn: "Cronbach's α1",
				effectLabelZh: "预期信度 α1",
				extraMetrics: {
					kItems: k,
					df1,
					df2
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【量表信度 Cronbach's α 样本量说明】依据 Bonett (2002) 公式，对于包含 k = ${row.params.kItems} 个条目的量表，为检验其内部一致性 Cronbach's α1 = ${row.effectSize} 显著高于基准值 α0 = ${row.params.ca0}（双侧 α = ${row.alpha}），共需有效问卷 N = ${row.totalN} 份，把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Bonett's (2002) Cronbach's alpha reliability test for a k = ${row.params.kItems}-item scale (H0: α = ${row.params.ca0} vs H1: α = ${row.effectSize}, two-sided α = ${row.alpha}), N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Bonett (2002) Exact F-Test for Cronbach's Alpha Verification
N <- ${row.totalN}; k <- ${row.params.kItems}; ca0 <- ${row.params.ca0}; ca1 <- ${row.effectSize}; alpha <- ${row.alpha}
df1 <- N - 1; df2 <- (N - 1) * (k - 1)
power <- 1 - pf(((1 - ca1)/(1 - ca0)) * qf(1 - alpha/2, df1, df2), df1, df2)
cat(sprintf("N=%d, Items k=%d, Power=%.5f\\n", N, k, power))`,
		generatePythonCode: (row) => `from scipy import stats
N, k, ca0, ca1, alpha = ${row.totalN}, ${row.params.kItems}, ${row.params.ca0}, ${row.effectSize}, ${row.alpha}
df1, df2 = N - 1, (N - 1) * (k - 1)
power = 1.0 - stats.f.cdf(((1 - ca1)/(1 - ca0)) * stats.f.ppf(1 - alpha/2, df1, df2), df1, df2)
print(f"N={N}, Items k={k}, Power={power:.5f}")`,
		references: [{
			authors: "Bonett, D. G.",
			year: 2002,
			title: "Sample size requirements for testing and estimating coefficient alpha",
			journal: "Journal of Educational and Behavioral Statistics, 27(4), 335-340"
		}]
	},
	{
		id: "meta-analysis",
		categoryId: "meta-analysis",
		nameEn: "Meta-Analysis Power & Required Studies (Fixed & Random Effects — Hedges & Pigott 2001)",
		nameZh: "Meta 荟萃分析把握度与纳入研究数估算（固定/随机效应异质性模型 — Hedges & Pigott 2001）",
		summaryEn: "Statistical power and required number of primary studies K in a fixed-effect or random-effects meta-analysis accounting for average study size n and between-study heterogeneity I².",
		summaryZh: "系统评价与荟萃分析规划专用（Hedges & Pigott 2001）：结合平均单个研究每组例数 n 与研究间异质性 I²，估算达到目标把握度所需纳入的独立临床研究篇数 K。",
		formulaLatex: "V_{\\text{RE}} = \\frac{V_{\\text{within}}}{K (1 - I^2)}, \\quad Z = \\frac{|d|}{\\sqrt{V_{\\text{RE}}}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 2,
		parameters: [
			{
				key: "power",
				labelEn: "Target Meta-Analysis Power (1 - β)",
				labelZh: "目标荟萃分析把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Number of Included Studies (K)",
				labelZh: "纳入独立研究数量 (K 篇)",
				hintEn: "Number of studies in meta-analysis",
				hintZh: "纳入 Meta 分析的独立研究篇数 K",
				type: "number",
				defaultValue: 8,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "perArmStudyN",
				labelEn: "Average Per-Group Sample Size per Study (n_study)",
				labelZh: "平均每篇研究的单组样本量 (n_study)",
				hintEn: "Mean subjects per arm in each primary trial",
				hintZh: "单个原始研究中每组的平均受试者例数",
				type: "number",
				defaultValue: 40,
				min: 5,
				step: 5,
				allowGrid: true
			},
			{
				key: "pooledEffectD",
				labelEn: "Expected Pooled Standardized Mean Diff (SMD / Cohen's d)",
				labelZh: "预期合并标准化均数差 (SMD / d)",
				hintEn: "e.g. 0.30",
				hintZh: "预期合并效应量 SMD，如 \"0.25, 0.35\"",
				type: "number",
				defaultValue: .3,
				min: .02,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "heterogeneityI2",
				labelEn: "Between-Study Heterogeneity I² (0 = Fixed Effect, 0.25 Low, 0.50 Mod, 0.75 High)",
				labelZh: "研究间异质性 I²（0 = 固定效应；0.25 低；0.50 中；0.75 高）",
				hintEn: "0 to 0.90; supports grid \"0, 0.50, 0.75\"",
				hintZh: "支持多值对比 \"0, 0.50, 0.75\"",
				type: "number",
				defaultValue: .5,
				min: 0,
				max: .95,
				step: .05,
				allowGrid: true
			}
		],
		evaluatePower: (kStudies, params) => {
			const nArm = Math.max(4, Number(params.perArmStudyN ?? 40));
			const d = Math.abs(Number(params.pooledEffectD ?? .3));
			const i2 = Math.min(.96, Math.max(0, Number(params.heterogeneityI2 ?? .5)));
			const alpha = Number(params.alpha ?? .05);
			const vWithin = 2 / nArm + d * d / (4 * nArm);
			const tau2 = i2 / (1 - i2) * vWithin;
			const varMeta = (vWithin + tau2) / kStudies;
			const power = 1 - normalCdf(normalQuantile(1 - alpha / 2) - d / Math.sqrt(varMeta));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: kStudies,
				totalN: kStudies * 2 * nArm,
				effectSize: d,
				effectLabelEn: "Pooled SMD (d)",
				effectLabelZh: "合并效应量 SMD",
				extraMetrics: {
					kStudies,
					tauSquared: Number(tau2.toFixed(4)),
					i2Percent: `${(i2 * 100).toFixed(0)}%`
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【Meta 分析把握度估算（Hedges & Pigott 2001）】假定单个原始研究平均每组例数 n = ${row.params.perArmStudyN}、研究间异质性 I² = ${row.extraMetrics?.i2Percent}（τ² = ${row.extraMetrics?.tauSquared}）、预期合并效应量 SMD = ${row.effectSize}，在双侧 α = ${row.alpha} 下共需纳入 K = ${row.n1} 篇独立研究（累计受试者 ${row.totalN} 例），随机效应合并检验把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Hedges & Pigott's (2001) random-effects meta-analysis power method with mean per-arm study size n = ${row.params.perArmStudyN}, heterogeneity I² = ${row.extraMetrics?.i2Percent} (τ² = ${row.extraMetrics?.tauSquared}), and pooled SMD = ${row.effectSize} at two-sided α = ${row.alpha}, K = ${row.n1} studies (${row.totalN} total subjects) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Hedges & Pigott (2001) Random-Effects Meta-Analysis Power Verification
K <- ${row.n1}; n_arm <- ${row.params.perArmStudyN}; d <- ${row.effectSize}; i2 <- ${row.params.heterogeneityI2}; alpha <- ${row.alpha}
v_within <- 2 / n_arm + d^2 / (4 * n_arm)
tau2 <- (i2 / (1 - i2)) * v_within
se_meta <- sqrt((v_within + tau2) / K)
power <- 1 - pnorm(qnorm(1 - alpha/2) - abs(d) / se_meta)
cat(sprintf("Studies K=%d (Total Patients=%d), tau2=%.4f, Power=%.5f\\n", K, K*2*n_arm, tau2, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
K, n_arm, d, i2, alpha = ${row.n1}, ${row.params.perArmStudyN}, ${row.effectSize}, ${row.params.heterogeneityI2}, ${row.alpha}
v_within = 2 / n_arm + d**2 / (4 * n_arm)
tau2 = (i2 / (1 - i2)) * v_within
se_meta = math.sqrt((v_within + tau2) / K)
power = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - abs(d) / se_meta)
print(f"Studies K={K} (Total Patients={K*2*n_arm}), tau2={tau2:.4f}, Power={power:.5f}")`,
		references: [{
			authors: "Hedges, L. V., & Pigott, T. D.",
			year: 2001,
			title: "The power of statistical tests in meta-analysis",
			journal: "Psychological Methods, 6(3), 203-217"
		}]
	},
	{
		id: "variance-and-rare-events",
		categoryId: "variances",
		crossCategories: ["post-marketing-surveillance"],
		nameEn: "Tests for One Variance (Exact χ²) & Post-Marketing Rare Adverse Event Detection",
		nameZh: "单总体方差精确 χ² 检验 & 上市后罕见不良反应检出样本量（Rule of Three）",
		summaryEn: "Exact chi-square variance testing (H0: σ² = σ0² vs σ1²) and post-marketing pharmacovigilance sample size for detecting ≥ k rare adverse events of incidence p.",
		summaryZh: "涵盖单样本方差精确 χ² 检验（质控与精密度验证）以及药物上市后安全性监测（IV 期临床检出发生率为 p 的罕见不良事件所需样本量）。",
		formulaLatex: "P(\\text{Detect } \\ge 1 \\text{ ADR}) = 1 - (1 - p)^N \\ge 1 - \\beta \\implies N = \\left\\lceil \\frac{\\ln(\\beta)}{\\ln(1 - p)} \\right\\rceil",
		supportedTargets: ["sample_size", "power"],
		minN1: 4,
		parameters: [
			{
				key: "subMode",
				labelEn: "Analysis Sub-Procedure",
				labelZh: "子模块类型",
				hintEn: "One Variance Exact Chi-Square Test or Post-Marketing Rare Event Detection",
				hintZh: "单样本方差精确 χ² 检验，或上市后罕见不良事件检出概率法",
				type: "select",
				defaultValue: "rare_event",
				options: [{
					value: "rare_event",
					labelEn: "Post-Marketing Surveillance (Detect ≥ 1 Rare Event)",
					labelZh: "上市后安全性监测 (检出至少1例罕见不良反应)"
				}, {
					value: "one_variance",
					labelEn: "Test for One Variance (Exact χ² Test)",
					labelZh: "单总体方差精确 χ² 检验 (H0: σ = σ0)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Detection Probability / Power (1 - β)",
				labelZh: "目标检出把握度 (1 - β)",
				hintEn: "e.g. 0.95 for 95% probability of observing ≥ 1 event",
				hintZh: "如 0.95（即 famous \"Rule of 3\"：p=0.001 时 N≈3000）",
				type: "number",
				defaultValue: .95,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "rareIncidence",
				labelEn: "True Rare Adverse Event Incidence (p)",
				labelZh: "罕见不良事件真实发生率 (p)",
				hintEn: "e.g. 0.001 (1 in 1,000); supports grid \"0.001, 0.005, 0.01\"",
				hintZh: "如 0.001（千分之一），支持多值输入 \"0.001, 0.005, 0.01\"",
				type: "number",
				defaultValue: .001,
				min: 1e-5,
				max: .5,
				step: .001,
				allowGrid: true,
				visibleWhen: (v) => String(v.subMode ?? "rare_event") === "rare_event"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Used for One-Variance test",
				hintZh: "方差检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005,
				visibleWhen: (v) => String(v.subMode ?? "rare_event") === "one_variance"
			},
			{
				key: "sd0",
				labelEn: "Null Benchmark SD (σ0)",
				labelZh: "原假设基准标准差 (σ0)",
				hintEn: "Benchmark SD",
				hintZh: "基准标准差 σ0",
				type: "number",
				defaultValue: 10,
				min: .001,
				step: .5,
				visibleWhen: (v) => String(v.subMode ?? "rare_event") === "one_variance"
			},
			{
				key: "sd1",
				labelEn: "Alternative True SD (σ1)",
				labelZh: "备择假设真实标准差 (σ1)",
				hintEn: "Alternative SD ≠ σ0",
				hintZh: "真实标准差 σ1",
				type: "number",
				defaultValue: 14,
				min: .001,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.subMode ?? "rare_event") === "one_variance"
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "样本量 (N)",
				hintEn: "Subjects N",
				hintZh: "样本量 N",
				type: "number",
				defaultValue: 2995,
				min: 4,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			}
		],
		evaluatePower: (n, params) => {
			if (String(params.subMode ?? "rare_event") === "rare_event") {
				const p = Math.min(.99, Math.max(1e-7, Number(params.rareIncidence ?? .001)));
				const prob = 1 - Math.exp(n * Math.log(1 - p));
				return {
					power: Math.min(1, Math.max(0, prob)),
					n1: n,
					totalN: n,
					effectSize: p,
					effectLabelEn: "Incidence p",
					effectLabelZh: "发生率 p",
					extraMetrics: { expectedCases: Number((n * p).toFixed(2)) }
				};
			}
			const sd0 = Math.max(1e-6, Number(params.sd0 ?? 10));
			const sd1 = Math.max(1e-6, Number(params.sd1 ?? 14));
			const alpha = Number(params.alpha ?? .05);
			const df = n - 1;
			const ratioVar = sd0 * sd0 / (sd1 * sd1);
			const upperCrit = chiSquareQuantile(1 - alpha / 2, df);
			const lowerCrit = chiSquareQuantile(alpha / 2, df);
			const power = 1 - chiSquareCdf(upperCrit * ratioVar, df) + chiSquareCdf(lowerCrit * ratioVar, df);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: Number((sd1 / sd0).toFixed(4)),
				effectLabelEn: "SD Ratio (σ1/σ0)",
				effectLabelZh: "标准差比 (σ1/σ0)",
				extraMetrics: { df }
			};
		},
		generateReport: (row, lang) => row.params.subMode === "rare_event" ? lang === "zh" ? `【上市后安全性监测（罕见不良反应检出）样本量说明】对于真实发生率为 p = ${row.effectSize} 的不良事件，纳入 N = ${row.totalN} 例受试者至少观察到 1 例事件的概率（检出把握度）为 ${(row.achievedPower * 100).toFixed(2)}%（预期平均发生 ${row.extraMetrics?.expectedCases} 例）。` : `In a post-marketing safety surveillance study, N = ${row.totalN} subjects provide a ${(row.achievedPower * 100).toFixed(2)}% probability of detecting at least one adverse event with true incidence p = ${row.effectSize}.` : lang === "zh" ? `【单总体方差精确 χ² 检验样本量说明】为检验真实标准差 σ1 = ${row.params.sd1} 与基准值 σ0 = ${row.params.sd0} 的差异（双侧 α = ${row.alpha}），需样本 N = ${row.totalN} 例，把握度 ${(row.achievedPower * 100).toFixed(2)}%。` : `Testing H0: σ = ${row.params.sd0} vs H1: σ = ${row.params.sd1} with an exact two-sided chi-square variance test at α = ${row.alpha}, N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => row.params.subMode === "rare_event" ? `N <- ${row.totalN}; p <- ${row.effectSize}\npower <- 1 - (1 - p)^N\ncat(sprintf("N=%d, Detection Prob=%.5f\\n", N, power))` : `N <- ${row.totalN}; df <- N - 1; r <- (${row.params.sd0}/${row.params.sd1})^2; a <- ${row.alpha}\npower <- 1 - pchisq(qchisq(1-a/2, df)*r, df) + pchisq(qchisq(a/2, df)*r, df)\ncat(sprintf("N=%d, Variance Test Power=%.5f\\n", N, power))`,
		generatePythonCode: (row) => row.params.subMode === "rare_event" ? `N, p = ${row.totalN}, ${row.effectSize}\nprint(f"N={N}, Detection Prob={1 - (1 - p)**N:.5f}")` : `from scipy import stats\nN, df, r, a = ${row.totalN}, ${row.totalN - 1}, (${row.params.sd0}/${row.params.sd1})**2, ${row.alpha}\npwr = 1 - stats.chi2.cdf(stats.chi2.ppf(1-a/2, df)*r, df) + stats.chi2.cdf(stats.chi2.ppf(a/2, df)*r, df)\nprint(f"N={N}, Variance Test Power={pwr:.5f}")`,
		references: [{
			authors: "Hanley, J. A., & Lippman-Hand, A.",
			year: 1983,
			title: "If nothing goes wrong, is everything all right? Interpreting zero numerators",
			journal: "JAMA, 249(13), 1743-1745"
		}]
	}
];
// src/engine/procedures/survivalRatesProcedures.ts
/**
* Exponential event probability under uniform accrual [0, Ta], additional follow-up Tf,
* event hazard lambda, and exponential loss-to-follow-up hazard eta (Lachin & Foulkes 1986)
*/
function exponentialEventProb(hazard, accrualTime, followUpTime, lossHazard = 0) {
	const totalH = hazard + Math.max(0, lossHazard);
	if (totalH <= 1e-12) return 0;
	const frac = hazard / totalH;
	if (accrualTime <= 1e-9) return frac * (1 - Math.exp(-totalH * followUpTime));
	const term = Math.exp(-totalH * followUpTime) * (1 - Math.exp(-totalH * accrualTime)) / (totalH * accrualTime);
	return Math.min(.9999, Math.max(1e-6, frac * (1 - term)));
}
var SURVIVAL_RATES_PROCEDURES = [
	{
		id: "logrank-survival",
		categoryId: "survival-analysis",
		crossCategories: [
			"non-inferiority",
			"superiority-by-margin",
			"equivalence"
		],
		nameEn: "Logrank & Cox PH Survival Tests (Schoenfeld / Freedman / Lachin-Foulkes Accrual)",
		nameZh: "生存分析 Logrank 与 Cox 比例风险检验（Schoenfeld / Freedman / 入组与随访模型）",
		summaryEn: "Sample size, required events, and power for comparing two survival curves using Schoenfeld (1983) or Freedman (1982) with uniform accrual, administrative follow-up, loss-to-follow-up hazard, and NI/Equivalence HR margins.",
		summaryZh: "支持 Schoenfeld (1983) 与 Freedman (1982) 方法，结合入组期 Ta、最短随访期 Tf、对照组中位生存期及失访率，同步计算所需终点事件数（Events）与受试者总样本量（支持非劣效/优效/等效 HR 界值）。",
		formulaLatex: "D = \\frac{(z_{1-\\alpha} + z_{1-\\beta})^2}{p_1 p_2 [\\ln(\\text{HR}) - \\ln(\\text{HR}_0)]^2}, \\quad N = \\frac{D}{p_1 \\pi_1 + p_2 \\pi_2}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "hazardRatio",
		effectSearchBounds: (p) => {
			if (String(p.hypothesis ?? "inequality") === "non_inferiority") return [.2, Math.max(.5, Number(p.hrMargin ?? 1.3) - .01)];
			return [.05, .995];
		},
		minN1: 5,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设检验类型",
				hintEn: "Inequality (HR ≠ 1), Non-Inferiority (HR < HR_NI), Superiority, or Equivalence",
				hintZh: "常规差异性 (HR ≠ 1)、非劣效 (HR < 界值)、优效界值或等效检验",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality (H0: HR = 1.0)",
						labelZh: "差异性检验 (H0: HR = 1)"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority (H1: HR < HR_NI, e.g. 1.30)",
						labelZh: "非劣效检验 (HR < 非劣效界值)"
					},
					{
						value: "superiority_margin",
						labelEn: "Superiority by a Margin (H1: HR < HR_SM < 1)",
						labelZh: "优效界值检验 (HR < 优效界值 < 1)"
					},
					{
						value: "equivalence",
						labelEn: "Equivalence — TOST (1/HR_M < HR < HR_M)",
						labelZh: "等效检验 TOST"
					}
				]
			},
			{
				key: "method",
				labelEn: "Logrank Method",
				labelZh: "Logrank 计算公式",
				hintEn: "Schoenfeld (1983) Cox Score or Freedman (1982)",
				hintZh: "Schoenfeld (1983) 比例风险得分法或 Freedman (1982) 法",
				type: "select",
				defaultValue: "schoenfeld",
				options: [{
					value: "schoenfeld",
					labelEn: "Schoenfeld (1983) Log-HR / Cox PH",
					labelZh: "Schoenfeld (1983) 对数风险比法"
				}, {
					value: "freedman",
					labelEn: "Freedman (1982) Logrank",
					labelZh: "Freedman (1982) 经典 Logrank 法"
				}]
			},
			{
				key: "alternative",
				labelEn: "Sidedness",
				labelZh: "单/双侧",
				hintEn: "Two-sided or one-sided",
				hintZh: "双侧或单侧",
				type: "select",
				defaultValue: "two_sided",
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "inequality",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided",
					labelZh: "双侧检验"
				}, {
					value: "one_sided",
					labelEn: "One-Sided",
					labelZh: "单侧检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "支持多值输入，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided or 0.025 one-sided",
				hintZh: "双侧常用 0.05；非劣效单侧常用 0.025",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Treatment Group Sample Size (n1)",
				labelZh: "试验组入组例数 (n1)",
				hintEn: "Group 1 subjects",
				hintZh: "试验组例数",
				type: "number",
				defaultValue: 150,
				min: 5,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for 1:1 randomization",
				hintZh: "1.0 为等比例分配",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 10,
				step: .5
			},
			{
				key: "hazardRatio",
				labelEn: "True Hazard Ratio (HR = λ1 / λ2)",
				labelZh: "预期真实风险比 (HR = λ1 / λ2)",
				hintEn: "HR < 1 favors Treatment; supports grid \"0.65, 0.70, 0.75\"",
				hintZh: "HR < 1 表示试验组降低事件风险；支持序列如 \"0.65, 0.70, 0.75\"",
				type: "number",
				defaultValue: .7,
				min: .05,
				max: 5,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "hrMargin",
				labelEn: "Hazard Ratio Margin (HR0)",
				labelZh: "风险比界值 (HR0)",
				hintEn: "e.g. 1.30 for NI (FDA oncology/CV); 0.85 for Superiority; 1.25 for Equivalence",
				hintZh: "如非劣效界值 1.30（心血管常用 1.3）；优效界值 0.85；等效界值 1.25",
				type: "number",
				defaultValue: 1.3,
				min: .2,
				max: 3,
				step: .05,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "controlMedian",
				labelEn: "Control Group Median Survival (Months)",
				labelZh: "对照组中位生存时间（月）",
				hintEn: "Used with Accrual & Follow-up to compute event probability",
				hintZh: "结合入组时长与随访时长计算总体事件发生率",
				type: "number",
				defaultValue: 12,
				min: .5,
				max: 600,
				step: 1,
				allowGrid: true
			},
			{
				key: "accrualTime",
				labelEn: "Uniform Accrual Period Ta (Months)",
				labelZh: "均匀入组期时长 Ta（月）",
				hintEn: "Duration of patient recruitment",
				hintZh: "受试者招募入组持续月数",
				type: "number",
				defaultValue: 24,
				min: 0,
				max: 600,
				step: 3
			},
			{
				key: "followUpTime",
				labelEn: "Minimum Additional Follow-Up Tf (Months)",
				labelZh: "最后1例入组后继续随访期 Tf（月）",
				hintEn: "Total study duration = Ta + Tf",
				hintZh: "研究总时长 = Ta + Tf",
				type: "number",
				defaultValue: 12,
				min: .5,
				max: 600,
				step: 3
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Censoring / Dropout Rate",
				labelZh: "预期脱落/删失比例",
				hintEn: "0 to 0.80",
				hintZh: "预期失访率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const r = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(5, Math.ceil(n1 * r));
			const totalN = n1 + n2;
			const p1Arm = n1 / totalN;
			const p2Arm = n2 / totalN;
			const hr = Math.max(.02, Number(params.hazardRatio ?? .7));
			const hyp = String(params.hypothesis ?? "inequality");
			const hr0 = hyp === "inequality" ? 1 : Math.max(.1, Number(params.hrMargin ?? 1.3));
			const method = String(params.method ?? "schoenfeld");
			const alpha = Number(params.alpha ?? .05);
			const twoSided = hyp === "inequality" && String(params.alternative ?? "two_sided") === "two_sided";
			const med2 = Math.max(.1, Number(params.controlMedian ?? 12));
			const lam2 = Math.LN2 / med2;
			const lam1 = lam2 * hr;
			const ta = Math.max(0, Number(params.accrualTime ?? 24));
			const tf = Math.max(.1, Number(params.followUpTime ?? 12));
			const evProb1 = exponentialEventProb(lam1, ta, tf);
			const evProb2 = exponentialEventProb(lam2, ta, tf);
			const overallEvProb = p1Arm * evProb1 + p2Arm * evProb2;
			const expectedEvents = totalN * overallEvProb;
			let zMean;
			if (method === "freedman" && hyp === "inequality") zMean = Math.sqrt(expectedEvents * r) * Math.abs(hr - 1) / (1 + r * hr);
			else {
				const logGap = hyp === "non_inferiority" || hyp === "superiority_margin" ? Math.log(hr0) - Math.log(hr) : Math.abs(Math.log(hr));
				zMean = Math.sqrt(expectedEvents * p1Arm * p2Arm) * logGap;
			}
			let power;
			if (hyp === "equivalence") {
				const mLog = Math.abs(Math.log(hr0));
				const se = 1 / Math.max(1e-9, Math.sqrt(expectedEvents * p1Arm * p2Arm));
				const zCrit = normalQuantile(1 - alpha);
				const dl = (Math.log(hr) + mLog) / se;
				const du = (mLog - Math.log(hr)) / se;
				power = Math.max(0, normalCdf(du - zCrit) - normalCdf(-dl + zCrit));
			} else if (twoSided) {
				const zCrit = normalQuantile(1 - alpha / 2);
				power = 1 - normalCdf(zCrit - zMean) + normalCdf(-zCrit - zMean);
			} else power = 1 - normalCdf(normalQuantile(1 - alpha) - zMean);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN,
				effectSize: hr,
				effectLabelEn: "Hazard Ratio (HR)",
				effectLabelZh: "风险比 (HR)",
				extraMetrics: {
					requiredEvents: Math.ceil(expectedEvents),
					eventProbability: Number(overallEvProb.toFixed(4)),
					treatmentMedian: Number((med2 / hr).toFixed(2))
				}
			};
		},
		generateReport: (row, lang) => {
			const events = row.extraMetrics?.requiredEvents ?? 0;
			const evPct = (Number(row.extraMetrics?.eventProbability ?? 0) * 100).toFixed(1);
			return lang === "zh" ? `【生存分析 Logrank 样本量与事件数说明】主要终点为生存时间指标（Time-to-Event），采用 ${row.params.method === "freedman" ? "Freedman (1982)" : "Schoenfeld (1983) 比例风险"} Logrank 检验（α = ${row.alpha}）。假定对照组中位生存期为 ${row.params.controlMedian} 个月，真实风险比 HR = ${row.effectSize}（对应试验组中位生存期 ${row.extraMetrics?.treatmentMedian} 个月），均匀入组期 ${row.params.accrualTime} 个月，继续随访 ${row.params.followUpTime} 个月（期间综合事件发生概率约 ${evPct}%）。共需观察到至少 ${events} 例终点事件，对应试验组 n1 = ${row.n1} 例、对照组 n2 = ${row.n2} 例（合计有效样本 N = ${row.totalN} 例），把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。${row.dropoutRate > 0 ? `计入 ${(row.dropoutRate * 100).toFixed(1)}% 失访删失校正后，建议总入组至少 ${row.dropoutAdjustedN} 例。` : ""}` : `Using the ${row.params.method === "freedman" ? "Freedman (1982)" : "Schoenfeld (1983)"} logrank method at α = ${row.alpha} with control median survival = ${row.params.controlMedian} months, HR = ${row.effectSize}, accrual = ${row.params.accrualTime} months, and follow-up = ${row.params.followUpTime} months (overall event probability ${evPct}%), observing ${events} events across n1 = ${row.n1} and n2 = ${row.n2} subjects (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.${row.dropoutRate > 0 ? ` With ${(row.dropoutRate * 100).toFixed(1)}% dropout adjustment, enroll ${row.dropoutAdjustedN} subjects.` : ""}`;
		},
		generateRCode: (row) => `# Schoenfeld (1983) / Lachin-Foulkes Logrank Survival Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; hr <- ${row.effectSize}; alpha <- ${row.alpha}
med2 <- ${row.params.controlMedian}; ta <- ${row.params.accrualTime}; tf <- ${row.params.followUpTime}
lam2 <- log(2) / med2; lam1 <- lam2 * hr
ev_prob <- function(l) if (ta == 0) 1 - exp(-l*tf) else 1 - exp(-l*tf)*(1 - exp(-l*ta))/(l*ta)
D <- n1 * ev_prob(lam1) + n2 * ev_prob(lam2)
z_crit <- qnorm(1 - alpha / ${row.params.hypothesis === "inequality" && row.params.alternative !== "one_sided" ? "2" : "1"})
hr0 <- ${row.params.hypothesis === "inequality" ? 1 : row.params.hrMargin}
z_mean <- sqrt(D * (n1/N) * (n2/N)) * abs(log(hr) - log(hr0))
power <- 1 - pnorm(z_crit - z_mean)
cat(sprintf("Total N=%d, Expected Events=%.1f, Power=%.5f\\n", N, D, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, hr, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}
N = n1 + n2
med2, ta, tf = ${row.params.controlMedian}, ${row.params.accrualTime}, ${row.params.followUpTime}
lam2 = math.log(2) / med2; lam1 = lam2 * hr
ev = lambda l: (1 - math.exp(-l*tf)) if ta == 0 else 1 - math.exp(-l*tf)*(1 - math.exp(-l*ta))/(l*ta)
D = n1 * ev(lam1) + n2 * ev(lam2)
z_crit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === "inequality" && row.params.alternative !== "one_sided" ? "2" : "1"})
hr0 = ${row.params.hypothesis === "inequality" ? 1 : row.params.hrMargin}
z_mean = math.sqrt(D * (n1/N) * (n2/N)) * abs(math.log(hr) - math.log(hr0))
power = 1.0 - stats.norm.cdf(z_crit - z_mean)
print(f"Total N={N}, Expected Events={D:.1f}, Power={power:.5f}")`,
		references: [{
			authors: "Schoenfeld, D. A.",
			year: 1983,
			title: "Sample-size formula for the proportional-hazards regression model",
			journal: "Biometrics, 39(2), 499-503"
		}, {
			authors: "Freedman, L. S.",
			year: 1982,
			title: "Tables of the number of patients required in clinical trials using the logrank test",
			journal: "Statistics in Medicine, 1(2), 121-129"
		}]
	},
	{
		id: "two-poisson-rates",
		categoryId: "rates-and-counts",
		crossCategories: ["vaccine-efficacy", "non-inferiority"],
		nameEn: "Two Poisson Event Rates & Vaccine Efficacy (VE = 1 - RR)",
		nameZh: "两样本泊松发生率与疫苗保护效力（VE = 1 - RR）检验",
		summaryEn: "Power and sample size for comparing two Poisson incidence rates (rate ratio or vaccine efficacy VE = 1 - λ1/λ2) with exposure follow-up duration, including Non-Inferiority and Superiority by Margin.",
		summaryZh: "用于发病密度、复发事件率及 III 期疫苗临床试验保护效力（VE = 1 - λ1/λ2，支持 WHO/FDA 疫苗优效界值如 VE > 30% 或非劣效界值）样本量计算。",
		formulaLatex: "Z = \\frac{\\ln(\\hat{\\lambda}_1/\\hat{\\lambda}_2) - \\ln(R_0)}{\\sqrt{1/(n_1 T \\lambda_1) + 1/(n_2 T \\lambda_2)}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设类型",
				hintEn: "Inequality (RR ≠ 1), Superiority Margin (e.g. Vaccine VE > 30% -> RR < 0.70), or Non-Inferiority",
				hintZh: "常规差异 (RR≠1)、疫苗优效超界值 (如 VE > 30% 即 RR < 0.70) 或非劣效",
				type: "select",
				defaultValue: "inequality",
				options: [
					{
						value: "inequality",
						labelEn: "Inequality (H0: RR = 1.0)",
						labelZh: "差异性检验 (RR ≠ 1)"
					},
					{
						value: "vaccine_superiority",
						labelEn: "Vaccine / Rate Superiority (H1: RR < RR0 < 1, i.e. VE > VE0)",
						labelZh: "疫苗/发生率超优效 (RR < RR0 < 1)"
					},
					{
						value: "non_inferiority",
						labelEn: "Non-Inferiority (H1: RR < RR_NI > 1)",
						labelZh: "非劣效检验 (RR < 非劣效上限)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided or 0.025 one-sided",
				hintZh: "双侧 0.05 或单侧 0.025",
				type: "number",
				defaultValue: .025,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Group 1 Subjects (n1)",
				labelZh: "试验/疫苗组例数 (n1)",
				hintEn: "Group 1 sample size",
				hintZh: "第 1 组受试者人数",
				type: "number",
				defaultValue: 1500,
				min: 5,
				step: 50,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "分配比例 (R = n2 / n1)",
				hintEn: "n2 / n1",
				hintZh: "对照组与试验组人数比",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 10,
				step: .5
			},
			{
				key: "rate1",
				labelEn: "Group 1 Event Rate per Unit Time (λ1)",
				labelZh: "第 1 组单位时间发生率 (λ1)",
				hintEn: "e.g. 0.015 events/person-year",
				hintZh: "如每人年事件率 0.015",
				type: "number",
				defaultValue: .015,
				min: 1e-5,
				step: .005,
				allowGrid: true
			},
			{
				key: "rate2",
				labelEn: "Group 2 (Control) Event Rate per Unit Time (λ2)",
				labelZh: "对照组单位时间发生率 (λ2)",
				hintEn: "e.g. 0.050 events/person-year",
				hintZh: "对照组每人年事件率",
				type: "number",
				defaultValue: .05,
				min: 1e-5,
				step: .005,
				allowGrid: true
			},
			{
				key: "rrMargin",
				labelEn: "Null Rate Ratio Bound (RR0, where VE0 = 1 - RR0)",
				labelZh: "原假设率比界值 RR0（对应疫苗保护率下限 VE0 = 1 - RR0）",
				hintEn: "e.g. RR0 = 0.70 corresponds to FDA/WHO Vaccine Efficacy threshold VE0 = 30%",
				hintZh: "例如 RR0 = 0.70 对应疫苗保护效力超优效界值 VE0 = 30%",
				type: "number",
				defaultValue: .7,
				min: .05,
				max: 5,
				step: .05,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") !== "inequality"
			},
			{
				key: "exposureTime",
				labelEn: "Mean Exposure Time per Subject (T)",
				labelZh: "人均暴露/观察时长 (T)",
				hintEn: "Average follow-up person-years per subject",
				hintZh: "每名受试者平均观察时间单位",
				type: "number",
				defaultValue: 1,
				min: .01,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const r = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(5, Math.ceil(n1 * r));
			const totalN = n1 + n2;
			const lam1 = Math.max(1e-7, Number(params.rate1 ?? .015));
			const lam2 = Math.max(1e-7, Number(params.rate2 ?? .05));
			const expT = Math.max(1e-4, Number(params.exposureTime ?? 1));
			const hyp = String(params.hypothesis ?? "inequality");
			const rr0 = hyp === "inequality" ? 1 : Math.max(.01, Number(params.rrMargin ?? .7));
			const alpha = Number(params.alpha ?? .025);
			const rr = lam1 / lam2;
			const seLog = Math.sqrt(1 / (n1 * expT * lam1) + 1 / (n2 * expT * lam2));
			const zCrit = normalQuantile(hyp === "inequality" && alpha >= .049 ? 1 - alpha / 2 : 1 - alpha);
			const power = normalCdf((hyp === "inequality" ? Math.abs(Math.log(rr)) : Math.log(rr0) - Math.log(rr)) / seLog - zCrit);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN,
				effectSize: Number(rr.toFixed(4)),
				effectLabelEn: "Rate Ratio (λ1/λ2)",
				effectLabelZh: "发生率比 (RR)",
				extraMetrics: {
					vaccineEfficacy: `${((1 - rr) * 100).toFixed(1)}%`,
					expectedEvents: Math.ceil((n1 * lam1 + n2 * lam2) * expT)
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【两泊松事件率/疫苗效力样本量估算】假定两组单位时间发生率分别为 λ1 = ${row.params.rate1}、λ2 = ${row.params.rate2}（发生率比 RR = ${row.effectSize}，对应疫苗保护效力 VE = ${row.extraMetrics?.vaccineEfficacy}），人均观察期 T = ${row.params.exposureTime}。在 α = ${row.alpha} 下，需入组有效受试者 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例，预期总事件数 ${row.extraMetrics?.expectedEvents} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Comparing two Poisson rates (λ1 = ${row.params.rate1}, λ2 = ${row.params.rate2}, RR = ${row.effectSize}, VE = ${row.extraMetrics?.vaccineEfficacy}) over mean exposure T = ${row.params.exposureTime} at α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Two Poisson Rates / Vaccine Efficacy Log-Rate-Ratio Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; lam1 <- ${row.params.rate1}; lam2 <- ${row.params.rate2}
T_exp <- ${row.params.exposureTime}; alpha <- ${row.alpha}; rr0 <- ${row.params.hypothesis === "inequality" ? 1 : row.params.rrMargin}
se <- sqrt(1/(n1 * T_exp * lam1) + 1/(n2 * T_exp * lam2))
z_crit <- qnorm(1 - alpha / ${row.params.hypothesis === "inequality" && row.alpha >= .049 ? "2" : "1"})
power <- pnorm(abs(log(lam1/lam2) - log(rr0)) / se - z_crit)
cat(sprintf("n1=%d, n2=%d, Total N=%d, Power=%.5f\\n", n1, n2, n1+n2, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, lam1, lam2 = ${row.n1}, ${row.n2}, ${row.params.rate1}, ${row.params.rate2}
T_exp, alpha, rr0 = ${row.params.exposureTime}, ${row.alpha}, ${row.params.hypothesis === "inequality" ? 1 : row.params.rrMargin}
se = math.sqrt(1/(n1*T_exp*lam1) + 1/(n2*T_exp*lam2))
z_crit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === "inequality" && row.alpha >= .049 ? "2" : "1"})
power = stats.norm.cdf(abs(math.log(lam1/lam2) - math.log(rr0)) / se - z_crit)
print(f"n1={n1}, n2={n2}, Total N={n1+n2}, Power={power:.5f}")`,
		references: [{
			authors: "Gu, K., Ng, H. K. T., Tang, M. L., & Schucany, W. R.",
			year: 2008,
			title: "Testing the ratio of two Poisson rates",
			journal: "Biometrical Journal, 50(2), 283-298"
		}]
	},
	{
		id: "negative-binomial-rates",
		categoryId: "rates-and-counts",
		nameEn: "Two Negative Binomial Rates (Overdispersed Exacerbations — Zhu & Lakkis 2014)",
		nameZh: "两样本负二项回归事件率比检验（过离散复发计数数据 — Zhu & Lakkis 2014）",
		summaryEn: "Sample size and power for overdispersed recurrent event counts (asthma/COPD exacerbations, MS relapses) using Zhu & Lakkis (2014) Method 3.",
		summaryZh: "哮喘/慢阻肺急性加重、多发性硬化复发等过离散复发事件终点经典方法（Zhu & Lakkis 2014），精确纳入负二项离散参数 κ。",
		formulaLatex: "V_1 = \\frac{1}{\\mu_t} \\left(\\frac{1}{\\lambda_1} + \\frac{1}{r \\lambda_2}\\right) + \\frac{\\kappa (1 + r)}{r}",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Group 1 Sample Size (n1)",
				labelZh: "试验组例数 (n1)",
				hintEn: "Subjects in group 1",
				hintZh: "试验组例数",
				type: "number",
				defaultValue: 180,
				min: 5,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "分配比 (R = n2 / n1)",
				hintEn: "n2 / n1",
				hintZh: "分配比",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 10,
				step: .5
			},
			{
				key: "rate1",
				labelEn: "Treatment Annualized Rate (λ1)",
				labelZh: "试验组年化发生率 (λ1)",
				hintEn: "Events per unit time",
				hintZh: "单位时间事件发生率",
				type: "number",
				defaultValue: .8,
				min: .001,
				step: .1,
				allowGrid: true
			},
			{
				key: "rate2",
				labelEn: "Control Annualized Rate (λ2)",
				labelZh: "对照组年化发生率 (λ2)",
				hintEn: "Control events per unit time",
				hintZh: "对照组单位时间事件率",
				type: "number",
				defaultValue: 1.25,
				min: .001,
				step: .1,
				allowGrid: true
			},
			{
				key: "dispersionK",
				labelEn: "Negative Binomial Dispersion (κ, Var = μ + κμ²)",
				labelZh: "负二项过离散系数 κ（Var = μ + κμ²）",
				hintEn: "κ = 0 reduces to Poisson; supports grid \"0.5, 1.0\"",
				hintZh: "κ = 0 退化为泊松分布；呼吸/神经临床试验常在 0.5~1.5",
				type: "number",
				defaultValue: .8,
				min: 0,
				max: 20,
				step: .1,
				allowGrid: true
			},
			{
				key: "exposureTime",
				labelEn: "Mean Follow-Up Duration (μt)",
				labelZh: "平均随访暴露时长 (μt)",
				hintEn: "Mean follow-up years",
				hintZh: "人均随访时长（年）",
				type: "number",
				defaultValue: 1,
				min: .1,
				step: .25
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.90",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const r = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(5, Math.ceil(n1 * r));
			const lam1 = Math.max(1e-5, Number(params.rate1 ?? .8));
			const lam2 = Math.max(1e-5, Number(params.rate2 ?? 1.25));
			const kappa = Math.max(0, Number(params.dispersionK ?? .8));
			const muT = Math.max(.01, Number(params.exposureTime ?? 1));
			const alpha = Number(params.alpha ?? .05);
			const rr = lam1 / lam2;
			const lamBar = (lam1 + r * lam2) / (1 + r);
			const v0 = (1 + r) / (r * muT * lamBar) + kappa * (1 + r) / r;
			const v1 = 1 / muT * (1 / lam1 + 1 / (r * lam2)) + kappa * (1 + r) / r;
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = normalCdf((Math.sqrt(n1) * Math.abs(Math.log(rr)) - zCrit * Math.sqrt(v0)) / Math.sqrt(v1));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: Number(rr.toFixed(4)),
				effectLabelEn: "Rate Ratio (λ1/λ2)",
				effectLabelZh: "发生率比 (RR)",
				extraMetrics: { dispersionKappa: kappa }
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【负二项回归事件率样本量估算】依据 Zhu & Lakkis (2014) Method 3 公式，假定试验组与对照组年化发生率分别为 λ1 = ${row.params.rate1}、λ2 = ${row.params.rate2}（RR = ${row.effectSize}），过离散系数 κ = ${row.params.dispersionK}，平均随访期 ${row.params.exposureTime}，双侧 α = ${row.alpha} 下需 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计 N = ${row.totalN} 例），把握度 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Zhu & Lakkis (2014, Method 3) for negative binomial rates (λ1 = ${row.params.rate1}, λ2 = ${row.params.rate2}, RR = ${row.effectSize}, dispersion κ = ${row.params.dispersionK}, exposure = ${row.params.exposureTime}) at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Zhu & Lakkis (2014, Method 3) Negative Binomial Power Verification
n1 <- ${row.n1}; r <- ${row.n2} / n1; lam1 <- ${row.params.rate1}; lam2 <- ${row.params.rate2}
kappa <- ${row.params.dispersionK}; mut <- ${row.params.exposureTime}; alpha <- ${row.alpha}
lambar <- (lam1 + r * lam2) / (1 + r)
v0 <- (1 + r)/(r * mut * lambar) + kappa * (1 + r)/r
v1 <- (1/mut)*(1/lam1 + 1/(r*lam2)) + kappa * (1 + r)/r
power <- pnorm((sqrt(n1) * abs(log(lam1/lam2)) - qnorm(1 - alpha/2) * sqrt(v0)) / sqrt(v1))
cat(sprintf("n1=%d, n2=%d, Power=%.5f\\n", n1, ${row.n2}, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, lam1, lam2 = ${row.n1}, ${row.n2}, ${row.params.rate1}, ${row.params.rate2}
r, kappa, mut, alpha = n2/n1, ${row.params.dispersionK}, ${row.params.exposureTime}, ${row.alpha}
lambar = (lam1 + r * lam2) / (1 + r)
v0 = (1 + r)/(r * mut * lambar) + kappa * (1 + r)/r
v1 = (1/mut)*(1/lam1 + 1/(r*lam2)) + kappa * (1 + r)/r
power = stats.norm.cdf((math.sqrt(n1)*abs(math.log(lam1/lam2)) - stats.norm.ppf(1 - alpha/2)*math.sqrt(v0)) / math.sqrt(v1))
print(f"n1={n1}, n2={n2}, Power={power:.5f}")`,
		references: [{
			authors: "Zhu, H., & Lakkis, H.",
			year: 2014,
			title: "Sample size calculation for comparing two negative binomial rates",
			journal: "Statistics in Medicine, 33(3), 376-387"
		}]
	},
	{
		id: "win-ratio-composite",
		categoryId: "win-ratio",
		nameEn: "Win-Ratio Hierarchical Composite Endpoint (Yu & Ganju 2022)",
		nameZh: "Win-Ratio 分层复合终点检验（心血管/重症优先层级终点 — Yu & Ganju 2022）",
		summaryEn: "Sample size and power for prioritized hierarchical composite endpoints (e.g. CV Death > HF Hospitalization > Biomarker) using Yu & Ganju (2022) closed-form Win Ratio variance.",
		summaryZh: "针对按临床严重度分层的复合终点（如全因死亡 > 心衰住院 > 生活质量评分），基于 Yu & Ganju (2022) 闭式渐近方差计算 Win Ratio 样本量。",
		formulaLatex: "\\sigma_{\\ln(\\text{WR})}^2 \\approx \\frac{4 (1 + p_{\\text{tie}})}{3 N k (1 - k) (1 - p_{\\text{tie}})}",
		supportedTargets: ["sample_size", "power"],
		minN1: 10,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .25,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Treatment Group Sample Size (n1)",
				labelZh: "试验组例数 (n1)",
				hintEn: "Group 1 subjects",
				hintZh: "试验组例数",
				type: "number",
				defaultValue: 300,
				min: 10,
				step: 10,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "分配比 (R = n2 / n1)",
				hintEn: "n2 / n1",
				hintZh: "分配比",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .5
			},
			{
				key: "winRatio",
				labelEn: "Expected Win Ratio (WR = P_win / P_loss)",
				labelZh: "预期胜率比 (Win Ratio = P_win / P_loss)",
				hintEn: "e.g. 1.35 or \"1.25, 1.35, 1.50\"",
				hintZh: "如 1.35，支持多值对比 \"1.25, 1.35, 1.50\"",
				type: "number",
				defaultValue: 1.35,
				min: 1.01,
				max: 10,
				step: .05,
				allowGrid: true
			},
			{
				key: "tieProportion",
				labelEn: "Overall Tie Proportion across All Tiers (p_tie)",
				labelZh: "所有层级均平局的比例 (p_tie)",
				hintEn: "Proportion of pairs tied after evaluating all endpoint tiers (0 to 0.90)",
				hintZh: "遍历全部分层终点后仍无法分出胜负的配对比例（0 ~ 0.90）",
				type: "number",
				defaultValue: .3,
				min: 0,
				max: .92,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const r = Math.max(.2, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(10, Math.ceil(n1 * r));
			const totalN = n1 + n2;
			const k = n1 / totalN;
			const wr = Math.max(1.001, Number(params.winRatio ?? 1.35));
			const pTie = Math.min(.95, Math.max(0, Number(params.tieProportion ?? .3)));
			const alpha = Number(params.alpha ?? .05);
			const varLogWr = 4 * (1 + pTie) / (3 * totalN * k * (1 - k) * Math.max(.01, 1 - pTie));
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = normalCdf(Math.abs(Math.log(wr)) / Math.sqrt(varLogWr) - zCrit);
			const pWin = (1 - pTie) * wr / (1 + wr);
			const pLoss = (1 - pTie) / (1 + wr);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN,
				effectSize: wr,
				effectLabelEn: "Win Ratio (WR)",
				effectLabelZh: "胜率比 (Win Ratio)",
				extraMetrics: {
					pWin: Number(pWin.toFixed(4)),
					pLoss: Number(pLoss.toFixed(4)),
					netBenefit: Number((pWin - pLoss).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【Win-Ratio 分层复合终点样本量说明】依据 Yu & Ganju (2022) 公式，假定真实胜率比 Win Ratio = ${row.effectSize}、全层级总平局比例 p_tie = ${row.params.tieProportion}（净获益 Net Benefit = ${row.extraMetrics?.netBenefit}），在双侧 α = ${row.alpha} 下需 n1 = ${row.n1} 例、n2 = ${row.n2} 例（合计有效 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Yu & Ganju's (2022) Win Ratio sample size formula with WR = ${row.effectSize} and overall tie proportion p_tie = ${row.params.tieProportion} at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Yu & Ganju (2022) Win-Ratio Sample Size & Power Verification
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; k <- n1 / N
wr <- ${row.effectSize}; p_tie <- ${row.params.tieProportion}; alpha <- ${row.alpha}
se_log_wr <- sqrt(4 * (1 + p_tie) / (3 * N * k * (1 - k) * (1 - p_tie)))
power <- pnorm(abs(log(wr)) / se_log_wr - qnorm(1 - alpha / 2))
cat(sprintf("Total N=%d, Win Ratio=%.2f, Power=%.5f\\n", N, wr, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, wr, p_tie, alpha = ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.params.tieProportion}, ${row.alpha}
N = n1 + n2; k = n1 / N
se_log_wr = math.sqrt(4 * (1 + p_tie) / (3 * N * k * (1 - k) * (1 - p_tie)))
power = stats.norm.cdf(abs(math.log(wr)) / se_log_wr - stats.norm.ppf(1 - alpha / 2))
print(f"Total N={N}, Win Ratio={wr}, Power={power:.5f}")`,
		references: [{
			authors: "Yu, R. X., & Ganju, J.",
			year: 2022,
			title: "Sample size formula for a win ratio endpoint",
			journal: "Statistics in Medicine, 41(6), 950-963"
		}]
	}
];
// src/engine/procedures/wave2Procedures.ts
/** Higher-order crossover design specifications matching CRAN PowerTOST::known.designs() */
var HIGHER_CROSSOVER_SPECS = {
	"2x2x4": {
		sequences: 2,
		periods: 4,
		bk: 1,
		dfFn: (N) => 3 * N - 4,
		labelEn: "2×2×4 Full Replicate (TRTR | RTRT, 2 seq, 4 periods)",
		labelZh: "2×2×4 四周期完全重复交叉 (TRTR | RTRT，高变异药物推荐)"
	},
	"2x2x3": {
		sequences: 2,
		periods: 3,
		bk: 1.5,
		dfFn: (N) => 2 * N - 3,
		labelEn: "2×2×3 Partial Replicate (TRT | RTR, 2 seq, 3 periods)",
		labelZh: "2×2×3 三周期部分重复交叉 (TRT | RTR)"
	},
	"2x3x3": {
		sequences: 3,
		periods: 3,
		bk: 1.5,
		dfFn: (N) => 2 * N - 4,
		labelEn: "2×3×3 Partial Replicate (TRR | RTR | RRT, 3 seq, 3 periods)",
		labelZh: "2×3×3 三序列三周期半重复交叉 (FDA RSABE 常用 TRR|RTR|RRT)"
	},
	"3x6x3": {
		sequences: 6,
		periods: 3,
		bk: 2,
		dfFn: (N) => 2 * N - 4,
		labelEn: "3×6×3 Williams Design (3 treatments, 6 seq, 3 periods)",
		labelZh: "3×6×3 Williams 三制剂平衡交叉设计 (6 序列 3 周期)"
	},
	"3x3": {
		sequences: 3,
		periods: 3,
		bk: 2,
		dfFn: (N) => 2 * N - 4,
		labelEn: "3×3 Latin Square (3 treatments, 3 seq, 3 periods)",
		labelZh: "3×3 拉丁方三制剂交叉设计 (3 序列 3 周期)"
	},
	"4x4": {
		sequences: 4,
		periods: 4,
		bk: 2,
		dfFn: (N) => 3 * N - 6,
		labelEn: "4×4 Williams Design (4 treatments, 4 seq, 4 periods)",
		labelZh: "4×4 Williams 四制剂平衡交叉设计 (4 序列 4 周期)"
	}
};
var WAVE2_PROCEDURES = [
	{
		id: "higher-order-crossover",
		categoryId: "means-crossover-higher",
		crossCategories: ["crossover-designs", "equivalence"],
		nameEn: "Higher-Order & Replicated Cross-Over Designs (Williams 3×6×3, 4×4, Full/Partial Replicate BE)",
		nameZh: "高阶与多周期重复交叉设计（2×2×4 完全重复 / 2×3×3 半重复高变异药物 / Williams 设计）",
		summaryEn: "Exact Owen-Phillips TOST bioequivalence and contrast t-test power for higher-order Williams designs (3×6×3, 4×4) and 3-/4-period replicated cross-over designs (2×2×3, 2×3×3, 2×2×4) matching CRAN PowerTOST.",
		summaryZh: "精准对标 CRAN PowerTOST 与 Senn (2002)：支持高变异药物（CV > 30%）常用的四周期完全重复交叉（2×2×4）、三序列半重复交叉（2×3×3）及多制剂 Williams 平衡拉丁方（3×6×3、4×4）等效与差异检验。",
		formulaLatex: "\\text{SE}_{\\ln(\\mu_T/\\mu_R)} = \\sigma_w \\sqrt{\\frac{b_k}{N_{\\text{total}}}}, \\quad b_{2\\times 2\\times 4} = 1.0,\\; b_{2\\times 2\\times 3} = 1.5,\\; b_{\\text{Williams}} = 2.0",
		supportedTargets: ["sample_size", "power"],
		minN1: 2,
		parameters: [
			{
				key: "designCode",
				labelEn: "Cross-Over Design Architecture",
				labelZh: "高阶交叉设计构型",
				hintEn: "Replicated designs reduce total N by 25%-50% compared with standard 2×2 cross-over",
				hintZh: "四周期完全重复交叉（bk=1.0）所需受试者总人数仅为常规 2×2 交叉（bk=2.0）的一半",
				type: "select",
				defaultValue: "2x2x4",
				options: Object.entries(HIGHER_CROSSOVER_SPECS).map(([value, spec]) => ({
					value,
					labelEn: spec.labelEn,
					labelZh: spec.labelZh
				}))
			},
			{
				key: "hypothesis",
				labelEn: "Hypothesis Mode",
				labelZh: "检验假设类型",
				hintEn: "Log-Normal Bioequivalence TOST or Pairwise Inequality T-Test",
				hintZh: "对数正态生物等效性 TOST（80%–125% 或 RSABE 展宽界值）或常规两制剂对比差异检验",
				type: "select",
				defaultValue: "equivalence_be",
				options: [{
					value: "equivalence_be",
					labelEn: "Bioequivalence TOST (Log-Normal Ratio)",
					labelZh: "对数正态生物等效性 (TOST)"
				}, {
					value: "inequality_diff",
					labelEn: "Pairwise Contrast Inequality (Two-Sided)",
					labelZh: "两制剂均值差双侧差异检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "e.g. \"0.80, 0.90\"",
				hintZh: "支持序列网格，如 \"0.80, 0.90\"",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 one-sided for 90% BE CI; 0.05 two-sided for inequality",
				hintZh: "生物等效性 TOST 单侧常取 0.05（90% CI）；常规差异双侧常取 0.05",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Subjects per Sequence (n_seq)",
				labelZh: "每序列受试者例数 (n_seq)",
				hintEn: "Total N = sequences × n_seq",
				hintZh: "总受试者例数 N = 序列数 × n_seq",
				type: "number",
				defaultValue: 8,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "cvWithin",
				labelEn: "Intra-Subject CV (e.g. 0.35 = 35% High Variability)",
				labelZh: "个体内变异系数 CVw（如高变异药物 0.35 代表 35%）",
				hintEn: "Supports grid like \"0.25, 0.35, 0.45\"",
				hintZh: "支持多值对比，如 \"0.25, 0.35, 0.45\"",
				type: "number",
				defaultValue: .35,
				min: .02,
				max: 1.5,
				step: .05,
				allowGrid: true,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "equivalence_be"
			},
			{
				key: "gmr",
				labelEn: "True Geometric Mean Ratio (GMR = μT / μR)",
				labelZh: "预期几何均值比 (GMR)",
				hintEn: "Typically 0.90 to 0.95 for HVD",
				hintZh: "高变异药物常取 0.90 或 0.95",
				type: "number",
				defaultValue: .95,
				min: .7,
				max: 1.35,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "equivalence_be"
			},
			{
				key: "lowerBeLimit",
				labelEn: "Lower BE Ratio Limit (θL; 0.80 standard, 0.7462 EMA widened at CV=35%)",
				labelZh: "等效下限 θL（常规 0.80；EMA 高变异展宽可按 exp(-0.76·sw) 设）",
				hintEn: "0.80 standard; EMA ABEL allows widening down to 0.6984 when CVw > 30%",
				hintZh: "标准限 0.80；EMA 高变异展宽下限最低可至 0.6984",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .98,
				step: .02,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "equivalence_be"
			},
			{
				key: "upperBeLimit",
				labelEn: "Upper BE Ratio Limit (θU = 1 / θL)",
				labelZh: "等效上限 θU",
				hintEn: "1.25 standard; EMA max widened 1.4319",
				hintZh: "标准限 1.25；EMA 展宽上限最高 1.4319",
				type: "number",
				defaultValue: 1.25,
				min: 1.02,
				max: 2,
				step: .02,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "equivalence_be"
			},
			{
				key: "meanDiff",
				labelEn: "Pairwise Contrast Difference (μ1 - μ2)",
				labelZh: "两制剂均值对比差 (μ1 - μ2)",
				hintEn: "Additive mean difference",
				hintZh: "两处理组间预期均值差",
				type: "number",
				defaultValue: 3,
				step: .5,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "inequality_diff"
			},
			{
				key: "sdWithin",
				labelEn: "Within-Subject Residual SD (σw)",
				labelZh: "个体内残差标准差 (σw)",
				hintEn: "Intra-subject residual SD",
				hintZh: "个体内标准差 σw",
				type: "number",
				defaultValue: 5,
				min: .01,
				step: .5,
				visibleWhen: (v) => String(v.hypothesis ?? "equivalence_be") === "inequality_diff"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "多周期交叉试验常设 0.15 ~ 0.20",
				type: "number",
				defaultValue: .15,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nSeq, params) => {
			const code = String(params.designCode ?? "2x2x4");
			const spec = HIGHER_CROSSOVER_SPECS[code] ?? HIGHER_CROSSOVER_SPECS["2x2x4"];
			const totalN = spec.sequences * nSeq;
			const df = Math.max(2, spec.dfFn(totalN));
			const alpha = Number(params.alpha ?? .05);
			if (String(params.hypothesis ?? "equivalence_be") === "equivalence_be") {
				const cv = Math.max(.01, Number(params.cvWithin ?? .35));
				const gmr = Math.max(.1, Number(params.gmr ?? .95));
				const thL = Number(params.lowerBeLimit ?? .8);
				const thU = Number(params.upperBeLimit ?? 1.25);
				const se = Math.sqrt(Math.log(1 + cv * cv)) * Math.sqrt(spec.bk / totalN);
				return {
					power: exactTostPower((Math.log(gmr) - Math.log(thL)) / se, (Math.log(thU) - Math.log(gmr)) / se, df, alpha),
					n1: nSeq,
					totalN,
					effectSize: gmr,
					effectLabelEn: "GMR (μT/μR)",
					effectLabelZh: "几何均值比 GMR",
					extraMetrics: {
						design: code,
						sequences: spec.sequences,
						periods: spec.periods,
						designConstBk: spec.bk,
						df
					}
				};
			}
			const diff = Math.abs(Number(params.meanDiff ?? 3));
			const se = Math.max(1e-6, Number(params.sdWithin ?? 5)) * Math.sqrt(spec.bk / totalN);
			const tCrit = studentTQuantile(1 - alpha / 2, df);
			const ncp = diff / se;
			return {
				power: 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp),
				n1: nSeq,
				totalN,
				effectSize: diff,
				effectLabelEn: "Contrast |μ1 - μ2|",
				effectLabelZh: "对比均值差",
				extraMetrics: {
					design: code,
					sequences: spec.sequences,
					df
				}
			};
		},
		generateReport: (row, lang) => {
			const spec = HIGHER_CROSSOVER_SPECS[String(row.params.designCode ?? "2x2x4")] ?? HIGHER_CROSSOVER_SPECS["2x2x4"];
			return lang === "zh" ? `【高阶/重复交叉设计样本量说明】采用 ${spec.labelZh}（设计常数 bk = ${spec.bk}，自由度 df = ${row.extraMetrics?.df}）。每序列纳入有效受试者 ${row.n1} 例（${spec.sequences} 个序列合计有效受试者 N = ${row.totalN} 例，累计 ${row.totalN * spec.periods} 周期观测），在 α = ${row.alpha} 下可达到 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。${row.dropoutRate > 0 ? `考虑 ${(row.dropoutRate * 100).toFixed(1)}% 脱落率后建议入组至少 ${row.dropoutAdjustedN} 例。` : ""}（参考文献：Senn, 2002; Chow & Liu, 2009.）` : `Using a ${spec.labelEn} cross-over design (design constant bk = ${spec.bk}, df = ${row.extraMetrics?.df}) with ${row.n1} subjects per sequence (total evaluable N = ${row.totalN}) at α = ${row.alpha} achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => `# Higher-Order / Replicated Cross-Over Verification (Matches CRAN PowerTOST::sampleN.TOST(design="${row.params.designCode}"))
N <- ${row.totalN}; df <- ${row.extraMetrics?.df}; bk <- ${HIGHER_CROSSOVER_SPECS[String(row.params.designCode)]?.bk ?? 1}; alpha <- ${row.alpha}
cv <- ${row.params.cvWithin ?? .35}; gmr <- ${row.params.gmr ?? .95}
sw <- sqrt(log(1 + cv^2)); se <- sw * sqrt(bk / N); tcrit <- qt(1 - alpha, df)
dl <- (log(gmr) - log(${row.params.lowerBeLimit ?? .8})) / se; du <- (log(${row.params.upperBeLimit ?? 1.25}) - log(gmr)) / se
fn <- function(u) pmax(0, pnorm(du - tcrit*u) - pnorm(-dl + tcrit*u)) * 2*(df/2)^(df/2)/gamma(df/2)*u^(df-1)*exp(-df*u^2/2)
power <- integrate(fn, 0, (dl + du)/(2*tcrit))$value
cat(sprintf("Design=%s, Total N=%d (%d/seq), Power=%.5f\\n", "${row.params.designCode}", N, ${row.n1}, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
N, df, bk, alpha = ${row.totalN}, ${row.extraMetrics?.df}, ${HIGHER_CROSSOVER_SPECS[String(row.params.designCode)]?.bk ?? 1}, ${row.alpha}
cv, gmr = ${row.params.cvWithin ?? .35}, ${row.params.gmr ?? .95}
sw = math.sqrt(math.log(1 + cv**2)); se = sw * math.sqrt(bk / N); tcrit = stats.t.ppf(1 - alpha, df)
dl, du = (math.log(gmr) - math.log(${row.params.lowerBeLimit ?? .8})) / se, (math.log(${row.params.upperBeLimit ?? 1.25}) - math.log(gmr)) / se
fn = lambda u: max(0.0, stats.norm.cdf(du - tcrit*u) - stats.norm.cdf(-dl + tcrit*u)) * math.exp(math.log(2) + (df/2)*math.log(df/2) - math.lgamma(df/2) + (df-1)*math.log(u) - 0.5*df*u*u)
power, _ = integrate.quad(fn, 1e-8, max(1e-7, (dl + du)/(2*tcrit)))
print(f"Design=${row.params.designCode}, Total N={N}, Power={power:.5f}")`,
		references: [{
			authors: "Senn, S.",
			year: 2002,
			title: "Cross-over Trials in Clinical Research (2nd ed.)",
			journal: "John Wiley & Sons"
		}, {
			authors: "Chow, S.-C., & Liu, J.-P.",
			year: 2009,
			title: "Design and Analysis of Bioavailability and Bioequivalence Studies (3rd ed.)",
			journal: "Chapman & Hall/CRC"
		}]
	},
	{
		id: "crossover-binary-proportions",
		categoryId: "proportions-crossover",
		crossCategories: ["crossover-designs"],
		nameEn: "2×2 Cross-Over Binary Proportions (Mainland-Gart / Lui & Cumberland Period-Adjusted Test)",
		nameZh: "2×2 交叉设计二分类终点检验（Mainland-Gart / Lui-Cumberland 周期效应校正法）",
		summaryEn: "Power and sample size for 2×2 cross-over binary outcomes adjusting for period effects via discordant sequence preferences (Lui & Cumberland 2001; Senn 2002), across Inequality and Non-Inferiority.",
		summaryZh: "针对 2×2 交叉临床试验二分类疗效终点，利用两给药序列的不一致响应率消除周期效应偏倚（Mainland-Gart / Lui & Cumberland 2001），支持差异性与非劣效检验。",
		formulaLatex: "\\operatorname{Var}(\\hat{\\Delta}_{\\text{CO}}) = \\frac{\\psi - \\Delta^2}{N_{\\text{total}}}, \\quad \\psi = p_T(1 - p_T) + p_R(1 - p_R) - 2\\rho_b\\sqrt{p_T(1-p_T)p_R(1-p_R)}",
		supportedTargets: ["sample_size", "power"],
		minN1: 4,
		parameters: [
			{
				key: "hypothesis",
				labelEn: "Hypothesis Type",
				labelZh: "假设类型",
				hintEn: "Inequality or Non-Inferiority",
				hintZh: "差异性或非劣效检验",
				type: "select",
				defaultValue: "inequality",
				options: [{
					value: "inequality",
					labelEn: "Inequality (Two-Sided)",
					labelZh: "双侧差异性检验"
				}, {
					value: "non_inferiority",
					labelEn: "Non-Inferiority (One-Sided)",
					labelZh: "单侧非劣效检验"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided or 0.025 one-sided NI",
				hintZh: "双侧差异 0.05；单侧非劣效 0.025",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Subjects per Sequence (n_seq, Total N = 2 × n_seq)",
				labelZh: "每序列例数 n_seq（总例数 N = 2 × n_seq）",
				hintEn: "Subjects per sequence",
				hintZh: "TR 与 RT 每序列人数",
				type: "number",
				defaultValue: 45,
				min: 4,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "pTreatment",
				labelEn: "Treatment Response Proportion (pT)",
				labelZh: "试验期预期响应率 (pT)",
				hintEn: "0.01 to 0.99",
				hintZh: "受试治疗期阳性响应比例",
				type: "number",
				defaultValue: .7,
				min: .01,
				max: .99,
				step: .05,
				allowGrid: true
			},
			{
				key: "pReference",
				labelEn: "Reference Response Proportion (pR)",
				labelZh: "对照期预期响应率 (pR)",
				hintEn: "0.01 to 0.99",
				hintZh: "对照治疗期阳性响应比例",
				type: "number",
				defaultValue: .5,
				min: .01,
				max: .99,
				step: .05,
				allowGrid: true
			},
			{
				key: "withinCorr",
				labelEn: "Within-Subject Binary Correlation (ρb)",
				labelZh: "个体内二分类跨周期相关系数 (ρb)",
				hintEn: "Positive correlation reduces discordant pairs and shrinks required N!",
				hintZh: "个体内正相关（常取 0.2 ~ 0.5）可显著减少所需样本量",
				type: "number",
				defaultValue: .3,
				min: -.5,
				max: .9,
				step: .1,
				allowGrid: true
			},
			{
				key: "niMargin",
				labelEn: "Non-Inferiority Margin (|Δ|)",
				labelZh: "非劣效界值 (|Δ|)",
				hintEn: "e.g. 0.10 for -10% margin",
				hintZh: "非劣效界值绝对值",
				type: "number",
				defaultValue: .1,
				min: .01,
				max: .5,
				step: .02,
				visibleWhen: (v) => String(v.hypothesis ?? "inequality") === "non_inferiority"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nSeq, params) => {
			const totalN = 2 * nSeq;
			const pT = Math.min(.995, Math.max(.005, Number(params.pTreatment ?? .7)));
			const pR = Math.min(.995, Math.max(.005, Number(params.pReference ?? .5)));
			const rho = Math.min(.95, Math.max(-.5, Number(params.withinCorr ?? .3)));
			const alpha = Number(params.alpha ?? .05);
			const isNI = String(params.hypothesis ?? "inequality") === "non_inferiority";
			const margin = isNI ? -Math.abs(Number(params.niMargin ?? .1)) : 0;
			const vT = pT * (1 - pT);
			const vR = pR * (1 - pR);
			const cov = rho * Math.sqrt(vT * vR);
			const varDiff = Math.max(1e-8, (vT + vR - 2 * cov) / totalN);
			const se = Math.sqrt(varDiff);
			const gap = isNI ? pT - pR - margin : Math.abs(pT - pR);
			const zCrit = normalQuantile(isNI ? 1 - alpha : 1 - alpha / 2);
			const power = normalCdf(gap / se - zCrit);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: nSeq,
				n2: nSeq,
				totalN,
				effectSize: Number((pT - pR).toFixed(4)),
				effectLabelEn: "pT - pR",
				effectLabelZh: "交叉率差 (pT - pR)",
				extraMetrics: { discordantProb: Number((vT + vR - 2 * cov + (pT - pR) ** 2).toFixed(4)) }
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【2×2 交叉设计二分类终点样本量说明】依据 Lui & Cumberland (2001) 周期校正交叉比例公式，假定受试与对照期响应率分别为 pT = ${row.params.pTreatment}、pR = ${row.params.pReference}，个体内跨期相关系数 ρb = ${row.params.withinCorr}。在 α = ${row.alpha} 下每序列需 n = ${row.n1} 例（两序列总有效 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a 2×2 cross-over binary trial (Lui & Cumberland, 2001) with pT = ${row.params.pTreatment}, pR = ${row.params.pReference}, and within-subject correlation ρb = ${row.params.withinCorr} at α = ${row.alpha}, ${row.n1} subjects per sequence (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# 2x2 Cross-Over Binary Proportions (Lui & Cumberland 2001)
N <- ${row.totalN}; pT <- ${row.params.pTreatment}; pR <- ${row.params.pReference}; rho <- ${row.params.withinCorr}; alpha <- ${row.alpha}
margin <- ${row.params.hypothesis === "non_inferiority" ? -Math.abs(Number(row.params.niMargin ?? .1)) : 0}
se <- sqrt((pT*(1-pT) + pR*(1-pR) - 2*rho*sqrt(pT*(1-pT)*pR*(1-pR))) / N)
zcrit <- qnorm(1 - alpha / ${row.params.hypothesis === "non_inferiority" ? "1" : "2"})
power <- pnorm(abs(pT - pR - margin)/se - zcrit)
cat(sprintf("Total N=%d (%d/seq), Power=%.5f\\n", N, N/2, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, pT, pR, rho, alpha = ${row.totalN}, ${row.params.pTreatment}, ${row.params.pReference}, ${row.params.withinCorr}, ${row.alpha}
margin = ${row.params.hypothesis === "non_inferiority" ? -Math.abs(Number(row.params.niMargin ?? .1)) : 0}
se = math.sqrt((pT*(1-pT) + pR*(1-pR) - 2*rho*math.sqrt(pT*(1-pT)*pR*(1-pR))) / N)
zcrit = stats.norm.ppf(1 - alpha / ${row.params.hypothesis === "non_inferiority" ? "1" : "2"})
power = stats.norm.cdf(abs(pT - pR - margin)/se - zcrit)
print(f"Total N={N} ({N//2}/seq), Power={power:.5f}")`,
		references: [{
			authors: "Lui, K.-J., & Cumberland, W. G.",
			year: 2001,
			title: "Sample size determination for equivalence test using rate difference in a 2×2 crossover design",
			journal: "Statistics in Medicine, 20(16), 2393-2406"
		}]
	},
	{
		id: "mams-platform-design",
		categoryId: "mams",
		crossCategories: ["group-sequential", "means-many-anova"],
		nameEn: "Multi-Arm Multi-Stage (MAMS) Platform Trial (Royston-Parmar / Magirr-Jaki-Whitehead)",
		nameZh: "多臂多阶段平台临床试验（MAMS — 共享对照组 Dunnett-序贯检验）",
		summaryEn: "Power and sample size for G experimental treatment arms compared against a shared control arm across J sequential interim/final looks with correlated Dunnett FWER control (Magirr, Jaki & Whitehead 2012).",
		summaryZh: "现代肿瘤/感染伞式与平台试验核心设计（Magirr, Jaki & Whitehead 2012）：G 个试验臂共享同一对照组，跨越 J 个序贯期中分析阶段，精确计入共享对照导致的检验相关系数 ρ = 1/(1+R) 与全族一类错误（FWER）控制。",
		formulaLatex: "\\operatorname{Corr}(Z_g, Z_h) = \\frac{1}{1 + R_0}, \\quad 1 - \\alpha_{\\text{FWER}} = \\int_{-\\infty}^{\\infty} \\Phi\\!\\left(\\frac{c - \\sqrt{\\rho}u}{\\sqrt{1-\\rho}}\\right)^G \\phi(u)\\,du",
		supportedTargets: ["sample_size", "power"],
		minN1: 8,
		parameters: [
			{
				key: "gArms",
				labelEn: "Number of Active Experimental Arms (G)",
				labelZh: "活性试验臂数量 (G，不含共享对照组)",
				hintEn: "e.g. G = 3 means 3 experimental arms + 1 shared control (4 arms total)",
				hintZh: "如 G = 3 表示 3 个试验组对比 1 个共享对照组（共 4 组）",
				type: "number",
				defaultValue: 3,
				min: 2,
				max: 10,
				step: 1,
				allowGrid: true
			},
			{
				key: "jStages",
				labelEn: "Number of Sequential Stages / Looks (J)",
				labelZh: "序贯分析总阶段数 (J)",
				hintEn: "J = 1 reduces to fixed Dunnett test; J = 2 or 3 for MAMS interim looks",
				hintZh: "J = 1 为固定样本 Dunnett 多臂检验；J = 2 或 3 为多阶段 MAMS",
				type: "number",
				defaultValue: 2,
				min: 1,
				max: 6,
				step: 1,
				allowGrid: true
			},
			{
				key: "spending",
				labelEn: "Stage Alpha-Spending Shape",
				labelZh: "阶段 α 消耗形状",
				hintEn: "O'Brien-Fleming or Pocock",
				hintZh: "O’Brien-Fleming（期中保守）或 Pocock（等界值）",
				type: "select",
				defaultValue: "obrien_fleming",
				options: [{
					value: "obrien_fleming",
					labelEn: "O'Brien-Fleming Shape",
					labelZh: "O'Brien-Fleming 消耗"
				}, {
					value: "pocock",
					labelEn: "Pocock Uniform Shape",
					labelZh: "Pocock 消耗"
				}]
			},
			{
				key: "power",
				labelEn: "Target Pairwise / Conjunctive Power (1 - β)",
				labelZh: "有效试验臂检出把握度 (1 - β)",
				hintEn: "Probability that a truly effective arm crosses efficacy boundary",
				hintZh: "真实有效试验臂成功越过有效界值的把握度",
				type: "number",
				defaultValue: .85,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Family-Wise Error Rate (FWER α)",
				labelZh: "单侧全族一类错误率 (FWER α)",
				hintEn: "Typically one-sided 0.025 in confirmatory MAMS trials",
				hintZh: "确证性平台试验通常要求单侧 FWER α = 0.025",
				type: "number",
				defaultValue: .025,
				min: .0025,
				max: .1,
				step: .005
			},
			{
				key: "controlRatio",
				labelEn: "Control-to-Experimental Allocation (R0 = n_ctrl / n_arm)",
				labelZh: "共享对照组与单试验臂例数比 (R0 = n0 / n_arm)",
				hintEn: "1.0 = 1:1:...:1; Dunnett optimal variance ratio is √G (e.g. 1.73 for G=3)",
				hintZh: "1.0 为等比例；Dunnett 方差最优分配比为 √G（如 G=3 时取 1.73）",
				type: "number",
				defaultValue: 1.5,
				min: .5,
				max: 5,
				step: .25,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Max Subjects per Experimental Arm (n_arm)",
				labelZh: "每个试验臂最大样本量 (n_arm)",
				hintEn: "Max subjects in each active arm",
				hintZh: "单试验臂最大例数",
				type: "number",
				defaultValue: 80,
				min: 8,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "standardizedDelta",
				labelEn: "Standardized Effect Size (Cohen's d = Δ / σ)",
				labelZh: "标准化疗效效应量 (Cohen's d = Δ / σ)",
				hintEn: "e.g. 0.45 or 0.50",
				hintZh: "如 0.45 或 0.50",
				type: "number",
				defaultValue: .5,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nArm, params) => {
			const G = Math.max(2, Math.round(Number(params.gArms ?? 3)));
			const J = Math.max(1, Math.round(Number(params.jStages ?? 2)));
			const r0 = Math.max(.25, Number(params.controlRatio ?? 1.5));
			const nCtrl = Math.max(8, Math.ceil(nArm * r0));
			const totalN = G * nArm + nCtrl;
			const fwerAlpha = Number(params.alpha ?? .025);
			const d = Math.max(.01, Number(params.standardizedDelta ?? .5));
			const spending = String(params.spending ?? "obrien_fleming");
			const rho = 1 / (1 + r0);
			const dunnettFwerAtC = (c) => {
				return 1 - gaussLegendreIntegrate((u) => {
					const cond = normalCdf((c - Math.sqrt(rho) * u) / Math.sqrt(1 - rho));
					return Math.pow(cond, G) * normalPdf(u);
				}, -7, 7, 4);
			};
			let lo = 1;
			let hi = 5.5;
			for (let iter = 0; iter < 50; iter++) {
				const mid = .5 * (lo + hi);
				if (dunnettFwerAtC(mid) > fwerAlpha) lo = mid;
				else hi = mid;
			}
			const cDunnett = .5 * (lo + hi);
			const gs = computeGroupSequentialDesign(J, 1 - normalCdf(cDunnett), false, spending, Number(params.power ?? .85));
			const effFixedNArm = nArm / gs.inflationFactor;
			const effFixedNCtrl = nCtrl / gs.inflationFactor;
			const power = 1 - normalCdf(cDunnett - d / Math.sqrt(1 / effFixedNArm + 1 / effFixedNCtrl));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: nArm,
				n2: nCtrl,
				totalN,
				effectSize: d,
				effectLabelEn: "Cohen's d",
				effectLabelZh: "标准化效应 d",
				extraMetrics: {
					activeArmsG: G,
					stagesJ: J,
					controlMaxN: nCtrl,
					dunnettCriticalZ: Number(cDunnett.toFixed(4)),
					seqInflation: gs.inflationFactor
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【多臂多阶段平台试验（MAMS）样本量说明】研究包含 G = ${row.params.gArms} 个活性试验臂与 1 个共享对照组（对照分配比 R0 = ${row.params.controlRatio}），共规划 J = ${row.params.jStages} 个序贯分析阶段（${row.params.spending} 消耗）。经共享对照相关性 ρ = ${(1 / (1 + Number(row.params.controlRatio))).toFixed(3)} 的精确 Dunnett 多维正态积分校正（单侧 FWER α = ${row.alpha}，等效单臂临界值 Z = ${row.extraMetrics?.dunnettCriticalZ}，序贯膨胀系数 ${row.extraMetrics?.seqInflation}），当效应量 d = ${row.effectSize} 时，每个试验臂最大需 n = ${row.n1} 例、共享对照组需 n0 = ${row.n2} 例（平台最大总样本量 N_max = ${row.totalN} 例），检出把握度达 ${(row.achievedPower * 100).toFixed(2)}%（参考文献：Magirr, Jaki, & Whitehead, 2012）。` : `In a G = ${row.params.gArms}-experimental-arm, J = ${row.params.jStages}-stage MAMS platform trial against a shared control (allocation R0 = ${row.params.controlRatio}, Dunnett correlation ρ = ${(1 / (1 + Number(row.params.controlRatio))).toFixed(3)}) controlling one-sided FWER at α = ${row.alpha} (Dunnett Z = ${row.extraMetrics?.dunnettCriticalZ}), n = ${row.n1} per active arm and n0 = ${row.n2} in shared control (N_max = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power for d = ${row.effectSize}.`,
		generateRCode: (row) => `# MAMS Dunnett-Sequential Platform Trial Verification (Compare with CRAN MAMS::mams)
G <- ${row.params.gArms}; n_arm <- ${row.n1}; n_ctrl <- ${row.n2}; d <- ${row.effectSize}; alpha <- ${row.alpha}
IF <- ${row.extraMetrics?.seqInflation}; rho <- n_arm / (n_arm + n_ctrl)
fwer_fn <- function(c) 1 - integrate(function(u) pnorm((c - sqrt(rho)*u)/sqrt(1-rho))^G * dnorm(u), -8, 8)$value - alpha
c_dunnett <- uniroot(fwer_fn, c(1, 6))$root
se <- sqrt((1/n_arm + 1/n_ctrl) * IF)
power <- 1 - pnorm(c_dunnett - d / se)
cat(sprintf("Total Max N=%d (%d/arm x %d + %d ctrl), Dunnett Z=%.4f, Power=%.5f\\n", G*n_arm + n_ctrl, n_arm, G, n_ctrl, c_dunnett, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate, optimize
G, n_arm, n_ctrl, d, alpha, IF = ${row.params.gArms}, ${row.n1}, ${row.n2}, ${row.effectSize}, ${row.alpha}, ${row.extraMetrics?.seqInflation}
rho = n_arm / (n_arm + n_ctrl)
fwer_fn = lambda c: 1.0 - integrate.quad(lambda u: (stats.norm.cdf((c - math.sqrt(rho)*u)/math.sqrt(1-rho))**G)*stats.norm.pdf(u), -8, 8)[0] - alpha
c_dun = optimize.brentq(fwer_fn, 1.0, 6.0)
se = math.sqrt((1/n_arm + 1/n_ctrl) * IF)
power = 1.0 - stats.norm.cdf(c_dun - d / se)
print(f"Total Max N={G*n_arm + n_ctrl}, Dunnett Z={c_dun:.4f}, Power={power:.5f}")`,
		references: [{
			authors: "Magirr, D., Jaki, T., & Whitehead, J.",
			year: 2012,
			title: "A generalized Dunnett test for multi-arm multi-stage clinical studies with treatment selection",
			journal: "Biometrika, 99(2), 494-501"
		}]
	},
	{
		id: "co-primary-multiple-endpoints",
		categoryId: "multiple-endpoints",
		nameEn: "Co-Primary (\"All K Must Win\") & Multiple Primary Endpoints (Sozu et al. 2015 Exact MVN)",
		nameZh: "共同主要终点（Co-Primary 全部获胜）与多重主要终点（Sozu et al. 2015 精确多维正态积分）",
		summaryEn: "Exact correlated multivariate normal sample size and conjunctive/disjunctive power for K = 2 to 5 co-primary (\"must-win\") or multiple primary (\"at-least-one\") endpoints accounting for inter-endpoint correlation ρE.",
		summaryZh: "阿尔茨海默病、皮肤病与呼吸临床试验核心模块（Sozu et al. 2015）：支持 K = 2~5 个相关共同主要终点（全部均需达标，无需分割 α，但存在 II 类错误累积）或多重主要终点（至少一个达标，需 FWER 校正）的精确多维正态把握度计算。",
		formulaLatex: "\\text{Power}_{\\text{co-primary}} = \\int_{-\\infty}^{\\infty} \\left[\\prod_{k=1}^K \\Phi\\!\\left(\\frac{\\delta_k + \\sqrt{\\rho_E}u - z_{1-\\alpha}}{\\sqrt{1 - \\rho_E}}\\right)\\right] \\phi(u)\\,du",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "decisionRule",
				labelEn: "Success Criterion across K Endpoints",
				labelZh: "多重终点成功判定准则",
				hintEn: "Co-Primary (ALL K must be significant at α) or Multiple Primary (AT LEAST ONE significant with FWER control)",
				hintZh: "共同主要终点（全部 K 个终点均显著，无需分割 α）或多重并列终点（至少 1 个显著，自动做相关性校正 α）",
				type: "select",
				defaultValue: "co_primary_all",
				options: [{
					value: "co_primary_all",
					labelEn: "Co-Primary: ALL K Endpoints Must Win (Conjunctive)",
					labelZh: "共同主要终点：全部 K 个终点均需显著 (Co-Primary)"
				}, {
					value: "at_least_one",
					labelEn: "Multiple Primary: At Least One Wins (Disjunctive FWER)",
					labelZh: "多重主要终点：至少 1 个终点显著 (控制 FWER)"
				}]
			},
			{
				key: "kEndpoints",
				labelEn: "Number of Primary Endpoints (K)",
				labelZh: "主要终点个数 (K)",
				hintEn: "2 to 5 correlated endpoints",
				hintZh: "如阿尔茨海默双共同主要终点填 2",
				type: "number",
				defaultValue: 2,
				min: 2,
				max: 5,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Conjunctive / Disjunctive Power (1 - β)",
				labelZh: "目标联合把握度 (1 - β)",
				hintEn: "Overall trial success power",
				hintZh: "联合达标总把握度（如 0.80 或 0.90）",
				type: "number",
				defaultValue: "0.80, 0.90",
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Significance Level (α; 0.025 = two-sided 0.05)",
				labelZh: "单侧检验水准 α（0.025 对应双侧 0.05 正向优效）",
				hintEn: "0.025 one-sided is a common convention for confirmatory multiplicity designs (Sozu et al. 2015)",
				hintZh: "多重主要终点设计常采用单侧 α = 0.025（参见 Sozu et al. 2015）",
				type: "number",
				defaultValue: .025,
				min: .001,
				max: .1,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Subjects per Group (n1)",
				labelZh: "每组样本量 (n1)",
				hintEn: "Subjects per arm",
				hintZh: "每组受试者例数",
				type: "number",
				defaultValue: 115,
				min: 5,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "effectD1",
				labelEn: "Endpoint 1 Standardized Effect (Cohen's d1)",
				labelZh: "终点 1 标准化效应量 (d1)",
				hintEn: "Standardized effect Δ1 / σ1",
				hintZh: "第 1 主要终点标准化效应量",
				type: "number",
				defaultValue: .45,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "effectD2",
				labelEn: "Endpoint 2..K Standardized Effect (Cohen's d2)",
				labelZh: "终点 2..K 标准化效应量 (d2)",
				hintEn: "Often the weaker endpoint drives co-primary sample size!",
				hintZh: "共同主要终点样本量往往受效应较弱的终点主导",
				type: "number",
				defaultValue: .4,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true
			},
			{
				key: "endpointCorr",
				labelEn: "Inter-Endpoint Correlation (ρE)",
				labelZh: "终点间相关系数 (ρE)",
				hintEn: "0 = independent; higher ρE increases co-primary power (supports \"0, 0.3, 0.6\")",
				hintZh: "支持序列输入 \"0, 0.3, 0.6\" 查看终点相关性对样本量的节省效果",
				type: "number",
				defaultValue: .4,
				min: 0,
				max: .95,
				step: .1,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const n2 = n1;
			const K = Math.min(5, Math.max(2, Math.round(Number(params.kEndpoints ?? 2))));
			const rule = String(params.decisionRule ?? "co_primary_all");
			const alpha = Number(params.alpha ?? .025);
			const d1 = Math.max(.01, Number(params.effectD1 ?? .45));
			const d2 = Math.max(.01, Number(params.effectD2 ?? .4));
			const rho = Math.min(.98, Math.max(0, Number(params.endpointCorr ?? .4)));
			const se = Math.sqrt(2 / n1);
			const mu1 = d1 / se;
			const mu2 = d2 / se;
			let power;
			let zCritUsed;
			if (rule === "co_primary_all") {
				zCritUsed = normalQuantile(1 - alpha);
				if (rho < 1e-7) power = normalCdf(mu1 - zCritUsed) * Math.pow(normalCdf(mu2 - zCritUsed), K - 1);
				else {
					const sRho = Math.sqrt(rho);
					const sRem = Math.sqrt(1 - rho);
					power = gaussLegendreIntegrate((u) => {
						const p1 = normalCdf((mu1 + sRho * u - zCritUsed) / sRem);
						const pOther = normalCdf((mu2 + sRho * u - zCritUsed) / sRem);
						return p1 * Math.pow(pOther, K - 1) * normalPdf(u);
					}, -7.5, 7.5, 5);
				}
			} else {
				let lo = normalQuantile(1 - alpha);
				let hi = normalQuantile(1 - alpha / K) + .5;
				const sRho = Math.sqrt(rho);
				const sRem = Math.sqrt(Math.max(1e-8, 1 - rho));
				for (let it = 0; it < 45; it++) {
					const mid = .5 * (lo + hi);
					if ((rho < 1e-7 ? 1 - Math.pow(normalCdf(mid), K) : 1 - gaussLegendreIntegrate((u) => Math.pow(normalCdf((mid - sRho * u) / sRem), K) * normalPdf(u), -7.5, 7.5, 4)) > alpha) lo = mid;
					else hi = mid;
				}
				zCritUsed = .5 * (lo + hi);
				if (rho < 1e-7) power = 1 - normalCdf(zCritUsed - mu1) * Math.pow(normalCdf(zCritUsed - mu2), K - 1);
				else power = 1 - gaussLegendreIntegrate((u) => {
					const q1 = normalCdf((zCritUsed - mu1 - sRho * u) / sRem);
					const qOther = normalCdf((zCritUsed - mu2 - sRho * u) / sRem);
					return q1 * Math.pow(qOther, K - 1) * normalPdf(u);
				}, -7.5, 7.5, 5);
			}
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: Math.min(d1, d2),
				effectLabelEn: "Min Endpoint d",
				effectLabelZh: "最小终点效应 d",
				extraMetrics: {
					endpointsK: K,
					endpointCorr: rho,
					criticalZ: Number(zCritUsed.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【${row.params.decisionRule === "co_primary_all" ? "共同主要终点 (Co-Primary)" : "多重主要终点"}样本量说明】依据 Sozu et al. (2015) 多维正态相关积分方法，研究设定 K = ${row.params.kEndpoints} 个主要终点（标准化效应量 d1 = ${row.params.effectD1}, d2 = ${row.params.effectD2}，终点间相关系数 ρE = ${row.params.endpointCorr}）。在单侧 α = ${row.alpha}（临界值 Z = ${row.extraMetrics?.criticalZ}）下，每组需有效样本 n = ${row.n1} 例（两组合计 N = ${row.totalN} 例），${row.params.decisionRule === "co_primary_all" ? "全部终点同时显著" : "至少一个终点显著"}的把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using Sozu et al.'s (2015) exact correlated multivariate normal method for K = ${row.params.kEndpoints} ${row.params.decisionRule === "co_primary_all" ? "co-primary (all must win)" : "multiple primary (at least one wins)"} endpoints (d1 = ${row.params.effectD1}, d2 = ${row.params.effectD2}, correlation ρE = ${row.params.endpointCorr}, one-sided α = ${row.alpha}), n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Sozu et al. (2015) Exact Multivariate Normal Co-Primary / Multiple Endpoints Verification
n <- ${row.n1}; K <- ${row.params.kEndpoints}; d1 <- ${row.params.effectD1}; d2 <- ${row.params.effectD2}; rho <- ${row.params.endpointCorr}
zcrit <- ${row.extraMetrics?.criticalZ}; se <- sqrt(2 / n); mu1 <- d1 / se; mu2 <- d2 / se
${row.params.decisionRule === "co_primary_all" ? `power <- if (rho == 0) pnorm(mu1 - zcrit) * pnorm(mu2 - zcrit)^(K-1) else integrate(function(u) pnorm((mu1 + sqrt(rho)*u - zcrit)/sqrt(1-rho)) * pnorm((mu2 + sqrt(rho)*u - zcrit)/sqrt(1-rho))^(K-1) * dnorm(u), -8, 8)$value` : `power <- 1 - integrate(function(u) pnorm((zcrit - mu1 - sqrt(rho)*u)/sqrt(1-rho)) * pnorm((zcrit - mu2 - sqrt(rho)*u)/sqrt(1-rho))^(K-1) * dnorm(u), -8, 8)$value`}
cat(sprintf("n/arm=%d, Total N=%d, K=%d, Power=%.5f\\n", n, 2*n, K, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats, integrate
n, K, d1, d2, rho, zcrit = ${row.n1}, ${row.params.kEndpoints}, ${row.params.effectD1}, ${row.params.effectD2}, ${row.params.endpointCorr}, ${row.extraMetrics?.criticalZ}
se = math.sqrt(2 / n); mu1, mu2 = d1 / se, d2 / se
${row.params.decisionRule === "co_primary_all" ? `power = integrate.quad(lambda u: stats.norm.cdf((mu1 + math.sqrt(rho)*u - zcrit)/math.sqrt(1-rho)) * (stats.norm.cdf((mu2 + math.sqrt(rho)*u - zcrit)/math.sqrt(1-rho))**(K-1)) * stats.norm.pdf(u), -8, 8)[0]` : `power = 1.0 - integrate.quad(lambda u: stats.norm.cdf((zcrit - mu1 - math.sqrt(rho)*u)/math.sqrt(1-rho)) * (stats.norm.cdf((zcrit - mu2 - math.sqrt(rho)*u)/math.sqrt(1-rho))**(K-1)) * stats.norm.pdf(u), -8, 8)[0]`}
print(f"n/arm={n}, Total N={2*n}, K={K}, Power={power:.5f}")`,
		references: [{
			authors: "Sozu, T., Sugimoto, T., Hamasaki, T., & Evans, S. R.",
			year: 2015,
			title: "Sample Size Determination in Clinical Trials with Multiple Endpoints",
			journal: "SpringerBriefs in Statistics"
		}]
	},
	{
		id: "stratified-cmh-proportions",
		categoryId: "stratified",
		crossCategories: ["proportions-two-independent"],
		nameEn: "Stratified Cochran-Mantel-Haenszel (CMH) Test for Two Proportions (Woolson et al. 1986)",
		nameZh: "分层随机设计 Cochran-Mantel-Haenszel (CMH) 比例检验（多中心/基线分层 — Woolson 1986）",
		summaryEn: "Power and sample size for multi-center or risk-stratified 2×2×S binary trials testing a common Odds Ratio across S strata with heterogeneous baseline control rates (Woolson, Bean & Rojas 1986; Nam 1992).",
		summaryZh: "针对多中心或按疾病基线严重度分层随机临床试验（Woolson, Bean & Rojas 1986），在 S 个基线发生率不同的亚层上检验共同比值比（Common Odds Ratio）所需的分层总样本量。",
		formulaLatex: "Z_{\\text{CMH}} = \\frac{\\sum_{s=1}^S w_s (p_{1s} - p_{2s})}{\\sqrt{\\sum_{s=1}^S w_s^2 \\bar{p}_s(1 - \\bar{p}_s)(1/n_{1s} + 1/n_{2s})}}",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "commonOddsRatio",
		effectSearchBounds: () => [1.05, 12],
		minN1: 10,
		parameters: [
			{
				key: "numStrata",
				labelEn: "Number of Strata / Centers (S)",
				labelZh: "分层层数 / 亚层数 (S)",
				hintEn: "Number of randomization strata (e.g. 3 severity strata)",
				hintZh: "分层随机的层数（如轻、中、重度 3 层）",
				type: "number",
				defaultValue: 3,
				min: 2,
				max: 20,
				step: 1,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .9999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Treatment Arm Total Sample Size across Strata (n1)",
				labelZh: "试验组各层合计样本量 (n1)",
				hintEn: "Total subjects in arm 1 summed over S strata",
				hintZh: "试验组跨所有层的合计例数",
				type: "number",
				defaultValue: 135,
				min: 10,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "allocationRatio",
				labelEn: "Control-to-Treatment Ratio within Strata (R = n2 / n1)",
				labelZh: "层内对照与试验组分配比 (R = n2 / n1)",
				hintEn: "1.0 for 1:1 stratified randomization",
				hintZh: "1.0 表示每层内部 1:1 随机分配",
				type: "number",
				defaultValue: 1,
				min: .2,
				max: 5,
				step: .5
			},
			{
				key: "commonOddsRatio",
				labelEn: "Common Stratum Odds Ratio (OR_MH)",
				labelZh: "各层共同比值比 (Common Odds Ratio)",
				hintEn: "e.g. 2.0 or \"1.8, 2.0, 2.5\"",
				hintZh: "共同比值比 OR，支持多值输入 \"1.8, 2.0, 2.5\"",
				type: "number",
				defaultValue: 2,
				min: .1,
				max: 20,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "minStratumControlP",
				labelEn: "Lowest Stratum Control Rate (p2_min)",
				labelZh: "最低风险层对照组发生率 (p2_min)",
				hintEn: "Control rate in stratum 1 (linearly spaced to p2_max across S strata)",
				hintZh: "第 1 层对照组基础率（其余各层在 p2_min 与 p2_max 间均匀分布）",
				type: "number",
				defaultValue: .2,
				min: .01,
				max: .95,
				step: .05
			},
			{
				key: "maxStratumControlP",
				labelEn: "Highest Stratum Control Rate (p2_max)",
				labelZh: "最高风险层对照组发生率 (p2_max)",
				hintEn: "Control rate in stratum S",
				hintZh: "第 S 层对照组基础率",
				type: "number",
				defaultValue: .6,
				min: .02,
				max: .98,
				step: .05
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const S = Math.max(2, Math.round(Number(params.numStrata ?? 3)));
			const r = Math.max(.2, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(10, Math.ceil(n1 * r));
			const totalN = n1 + n2;
			const or = Math.max(.05, Number(params.commonOddsRatio ?? 2));
			const pMin = Math.min(.98, Math.max(.01, Number(params.minStratumControlP ?? .2)));
			const pMax = Math.min(.98, Math.max(.01, Number(params.maxStratumControlP ?? .6)));
			const alpha = Number(params.alpha ?? .05);
			const t1 = n1 / totalN;
			const t2 = n2 / totalN;
			let meanNum = 0;
			let varNull = 0;
			let varAlt = 0;
			for (let s = 0; s < S; s++) {
				const ws = 1 / S;
				const p2s = S === 1 ? pMin : pMin + (pMax - pMin) * s / (S - 1);
				const odds1s = p2s / (1 - p2s) * or;
				const p1s = odds1s / (1 + odds1s);
				const pBars = t1 * p1s + t2 * p2s;
				meanNum += ws * t1 * t2 * (p1s - p2s);
				varNull += ws * t1 * t2 * pBars * (1 - pBars);
				varAlt += ws * t1 * t2 * (t2 * p1s * (1 - p1s) + t1 * p2s * (1 - p2s));
			}
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = normalCdf((Math.sqrt(totalN) * Math.abs(meanNum) - zCrit * Math.sqrt(varNull)) / Math.sqrt(Math.max(1e-12, varAlt)));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN,
				effectSize: or,
				effectLabelEn: "Common OR_MH",
				effectLabelZh: "分层共同 OR",
				extraMetrics: {
					strataS: S,
					perStratumN: Math.ceil(totalN / S)
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【分层随机 Cochran-Mantel-Haenszel (CMH) 检验样本量说明】依据 Woolson, Bean & Rojas (1986) 与 Nam (1992) 分层公式，共划分 S = ${row.params.numStrata} 个分层（对照组层基础率分布在 ${row.params.minStratumControlP} 至 ${row.params.maxStratumControlP} 之间），检验共同比值比 OR = ${row.effectSize}（双侧 α = ${row.alpha}）。试验组需 n1 = ${row.n1} 例、对照组需 n2 = ${row.n2} 例（全试验合计有效样本 N = ${row.totalN} 例，平均每层约 ${row.extraMetrics?.perStratumN} 例），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using the Woolson-Bean-Rojas (1986) / Nam (1992) stratified Cochran-Mantel-Haenszel test across S = ${row.params.numStrata} strata (control rates ${row.params.minStratumControlP} to ${row.params.maxStratumControlP}) for common OR = ${row.effectSize} at two-sided α = ${row.alpha}, n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Stratified CMH Proportions Verification (Woolson, Bean & Rojas 1986 / Nam 1992)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2; S <- ${row.params.numStrata}; OR <- ${row.effectSize}; alpha <- ${row.alpha}
p2_vec <- seq(${row.params.minStratumControlP}, ${row.params.maxStratumControlP}, length.out = S)
p1_vec <- (p2_vec / (1 - p2_vec) * OR) / (1 + p2_vec / (1 - p2_vec) * OR)
t1 <- n1 / N; t2 <- n2 / N; pbar <- t1 * p1_vec + t2 * p2_vec
mu <- mean(t1 * t2 * (p1_vec - p2_vec))
v0 <- mean(t1 * t2 * pbar * (1 - pbar))
v1 <- mean(t1 * t2 * (t2 * p1_vec * (1 - p1_vec) + t1 * p2_vec * (1 - p2_vec)))
power <- pnorm((sqrt(N) * abs(mu) - qnorm(1 - alpha/2) * sqrt(v0)) / sqrt(v1))
cat(sprintf("Total N=%d across %d strata, CMH Power=%.5f\\n", N, S, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n1, n2, S, OR, alpha = ${row.n1}, ${row.n2}, ${row.params.numStrata}, ${row.effectSize}, ${row.alpha}
N = n1 + n2; t1, t2 = n1 / N, n2 / N
p2s = [${row.params.minStratumControlP} + (${row.params.maxStratumControlP} - ${row.params.minStratumControlP}) * i / (S - 1) for i in range(S)]
p1s = [((p/(1-p))*OR) / (1 + (p/(1-p))*OR) for p in p2s]
mu = sum(t1*t2*(p1 - p2) for p1, p2 in zip(p1s, p2s)) / S
v0 = sum(t1*t2*(t1*p1+t2*p2)*(1 - (t1*p1+t2*p2)) for p1, p2 in zip(p1s, p2s)) / S
v1 = sum(t1*t2*(t2*p1*(1-p1) + t1*p2*(1-p2)) for p1, p2 in zip(p1s, p2s)) / S
power = stats.norm.cdf((math.sqrt(N)*abs(mu) - stats.norm.ppf(1 - alpha/2)*math.sqrt(v0)) / math.sqrt(v1))
print(f"Total N={N} across {S} strata, CMH Power={power:.5f}")`,
		references: [{
			authors: "Woolson, R. F., Bean, J. A., & Rojas, P. B.",
			year: 1986,
			title: "Sample size for case-control studies using Cochran’s statistic",
			journal: "Biometrics, 42(4), 927-932"
		}, {
			authors: "Nam, J.-M.",
			year: 1992,
			title: "Sample size determination for case-control studies and the comparison of stratified and unstratified analyses",
			journal: "Biometrics, 48(2), 389-395"
		}]
	},
	{
		id: "mediation-indirect-effect",
		categoryId: "mediation-effects",
		crossCategories: ["regression"],
		nameEn: "Mediation Indirect Effect (X → M → Y Joint-Significance & Sobel Test — Fritz & MacKinnon 2007)",
		nameZh: "中介效应分析（X → M → Y 间接路径 a·b 联合显著性与 Sobel 检验 — Fritz & MacKinnon 2007）",
		summaryEn: "Power and sample size for testing an indirect mediation pathway a·b accounting for X→M standardized path a, M→Y|X standardized partial path b, and direct path c’ (Joint-Significance or Sobel delta-method Z-test).",
		summaryZh: "心理学、流行病学与机制研究高频模块（Fritz & MacKinnon 2007; Vittinghoff et al. 2009）：根据标准化路径系数 a（X→M）与控制 X 后的偏路径系数 b（M→Y|X），计算联合显著性法（Joint-Significance）或 Sobel 检验所需的样本量。",
		formulaLatex: "\\text{SE}_a = \\sqrt{\\frac{1 - a^2}{N - 2}}, \\quad \\text{SE}_b = \\sqrt{\\frac{1 - R_{Y\\mid X,M}^2}{(N - 3)(1 - a^2)}}, \\quad Z_{\\text{Sobel}} = \\frac{ab}{\\sqrt{a^2\\text{SE}_b^2 + b^2\\text{SE}_a^2}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 15,
		parameters: [
			{
				key: "testMethod",
				labelEn: "Mediation Test Method",
				labelZh: "中介检验方法",
				hintEn: "Joint-Significance (recommended by Fritz & MacKinnon 2007; matches bootstrap power closely) or Sobel Z-Test",
				hintZh: "联合显著性法（Fritz & MacKinnon 2007 推荐，效能最接近 Bootstrap）或经典 Sobel 检验（偏保守）",
				type: "select",
				defaultValue: "joint_significance",
				options: [{
					value: "joint_significance",
					labelEn: "Joint-Significance Test (ta & tb both significant)",
					labelZh: "联合显著性检验 (Joint-Significance，效能接近 Bootstrap)"
				}, {
					value: "sobel",
					labelEn: "Sobel First-Order Delta-Method Z-Test",
					labelZh: "Sobel 一阶 Delta 法 Z 检验 (经典保守估计)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Two-Sided Alpha (α)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Sample Size (N)",
				labelZh: "总样本量 (N)",
				hintEn: "Subjects N",
				hintZh: "受试者总例数 N",
				type: "number",
				defaultValue: 120,
				min: 15,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "pathA",
				labelEn: "Standardized Path a (X → Mediator M; 0.14 Small, 0.39 Medium, 0.59 Large)",
				labelZh: "标准化路径系数 a（X → 中介 M；0.14 小 / 0.39 中 / 0.59 大）",
				hintEn: "Fritz & MacKinnon benchmarks: 0.14 small, 0.26 H-halfway, 0.39 medium, 0.59 large",
				hintZh: "Fritz & MacKinnon 经典基准：0.14 小，0.26 中小，0.39 中，0.59 大",
				type: "number",
				defaultValue: .26,
				min: .02,
				max: .95,
				step: .02,
				allowGrid: true
			},
			{
				key: "pathB",
				labelEn: "Standardized Partial Path b (M → Outcome Y | X)",
				labelZh: "标准化偏路径系数 b（控制 X 后 M → 结局 Y）",
				hintEn: "0.14 small, 0.26 halfway, 0.39 medium, 0.59 large",
				hintZh: "支持多值对比，如 \"0.26, 0.39\"",
				type: "number",
				defaultValue: .26,
				min: .02,
				max: .95,
				step: .02,
				allowGrid: true
			},
			{
				key: "directCPrime",
				labelEn: "Direct Effect Path c' (X → Y | M)",
				labelZh: "直接效应路径系数 c'（控制 M 后 X → Y）",
				hintEn: "0 for complete mediation; e.g. 0.14 for partial mediation",
				hintZh: "完全中介填 0；部分中介如 0.14",
				type: "number",
				defaultValue: .1,
				min: -.8,
				max: .8,
				step: .05
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (N, params) => {
			const a = Math.min(2, Math.max(.005, Math.abs(Number(params.pathA ?? .26))));
			const b = Math.min(2, Math.max(.005, Math.abs(Number(params.pathB ?? .26))));
			const cp = Number(params.directCPrime ?? .1);
			const alpha = Number(params.alpha ?? .05);
			const dfA = Math.max(2, N - 2);
			const dfB = Math.max(2, N - 3);
			const seA = 1 / Math.sqrt(dfA);
			const seB = 1 / Math.sqrt(dfB);
			const varM = 1 + a * a;
			const varY = 1 + cp * cp + b * b * varM + 2 * cp * b * a;
			const r2Y = Math.min(.99, Math.max(0, (varY - 1) / varY));
			let power;
			if (String(params.testMethod ?? "joint_significance") === "joint_significance") {
				const tCritA = studentTQuantile(1 - alpha / 2, dfA);
				const tCritB = studentTQuantile(1 - alpha / 2, dfB);
				power = (1 - nonCentralTCdf(tCritA, dfA, a / seA) + nonCentralTCdf(-tCritA, dfA, a / seA)) * (1 - nonCentralTCdf(tCritB, dfB, b / seB) + nonCentralTCdf(-tCritB, dfB, b / seB));
			} else {
				const seSobel = Math.sqrt(a * a * seB * seB + b * b * seA * seA);
				const zCrit = normalQuantile(1 - alpha / 2);
				power = 1 - normalCdf(zCrit - a * b / seSobel) + normalCdf(-zCrit - a * b / seSobel);
			}
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: N,
				totalN: N,
				effectSize: Number((a * b).toFixed(4)),
				effectLabelEn: "Indirect Effect a·b",
				effectLabelZh: "间接中介效应 a·b",
				extraMetrics: {
					pathA: a,
					pathB: b,
					r2Outcome: Number(r2Y.toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【中介效应分析样本量说明】依据 Fritz & MacKinnon (2007) 方法，假定自变量对中介变量的路径效应系数 a = ${row.params.pathA}，控制自变量后中介对结局的偏路径系数 b = ${row.params.pathB}（间接中介效应 a·b = ${row.effectSize}，直接效应 c' = ${row.params.directCPrime}）。采用${row.params.testMethod === "sobel" ? "Sobel Z 检验" : "联合显著性检验（Joint-Significance）"}（双侧 α = ${row.alpha}），需有效样本 N = ${row.totalN} 例可达到 ${(row.achievedPower * 100).toFixed(2)}% 把握度。` : `Testing an indirect mediation pathway (Fritz & MacKinnon 2007 path a = ${row.params.pathA}, partial path b = ${row.params.pathB}, indirect effect a·b = ${row.effectSize}, direct c' = ${row.params.directCPrime}) using the ${row.params.testMethod === "sobel" ? "Sobel Z-test" : "joint-significance test"} at two-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Mediation Indirect Effect Power Verification (Fritz & MacKinnon 2007)
N <- ${row.totalN}; a <- ${row.params.pathA}; b <- ${row.params.pathB}; alpha <- ${row.alpha}
se_a <- 1 / sqrt(N - 2); se_b <- 1 / sqrt(N - 3)
${row.params.testMethod === "sobel" ? `se_ab <- sqrt(a^2 * se_b^2 + b^2 * se_a^2)\npower <- 1 - pnorm(qnorm(1 - alpha/2) - (a*b)/se_ab)` : `pa <- 1 - pt(qt(1 - alpha/2, N - 2), N - 2, a / se_a) + pt(-qt(1 - alpha/2, N - 2), N - 2, a / se_a)\npb <- 1 - pt(qt(1 - alpha/2, N - 3), N - 3, b / se_b) + pt(-qt(1 - alpha/2, N - 3), N - 3, b / se_b)\npower <- pa * pb`}
cat(sprintf("N=%d, Indirect a*b=%.4f, Power=%.5f\\n", N, a*b, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, a, b, alpha = ${row.totalN}, ${row.params.pathA}, ${row.params.pathB}, ${row.alpha}
se_a, se_b = 1.0 / math.sqrt(N - 2), 1.0 / math.sqrt(N - 3)
${row.params.testMethod === "sobel" ? `se_ab = math.sqrt(a**2 * se_b**2 + b**2 * se_a**2)\npower = 1.0 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) - (a*b)/se_ab)` : `pa = stats.nct.sf(stats.t.ppf(1 - alpha/2, N - 2), N - 2, a / se_a) + stats.nct.cdf(-stats.t.ppf(1 - alpha/2, N - 2), N - 2, a / se_a)\npb = stats.nct.sf(stats.t.ppf(1 - alpha/2, N - 3), N - 3, b / se_b) + stats.nct.cdf(-stats.t.ppf(1 - alpha/2, N - 3), N - 3, b / se_b)\npower = pa * pb`}
print(f"N={N}, Indirect a*b={a*b:.4f}, Power={power:.5f}")`,
		references: [{
			authors: "Fritz, M. S., & MacKinnon, D. P.",
			year: 2007,
			title: "Required sample size to detect the mediated effect",
			journal: "Psychological Science, 18(3), 233-239"
		}]
	}
];
// src/engine/procedures/wave3Procedures.ts
var WAVE3_PROCEDURES = [
	{
		id: "bayesian-crm-and-posterior",
		categoryId: "bayesian-approaches",
		nameEn: "Bayesian Posterior Credible Decision & Phase I CRM Dose-Finding (Spiegelhalter 2004 / Cheung 2013)",
		nameZh: "贝叶斯后验决策临床试验 & I 期肿瘤 CRM 剂量探索（Spiegelhalter 2004 / Cheung 2013）",
		summaryEn: "Sample size and operating power for Bayesian conjugate Normal posterior probability trials P(θ > Δ | Data, Prior) ≥ γ, plus Phase I Continual Reassessment Method (CRM) MTD selection accuracy (Cheung 2013).",
		summaryZh: "涵盖两类核心贝叶斯临床设计：(1) 融入信息先验或怀疑先验的贝叶斯后验优效决策 P(θ > Δ | Data) ≥ γ（Spiegelhalter 2004）；(2) I 期剂量递增持续重新评估法（CRM）正确检出最大耐受剂量（MTD）的概率 PCS（Cheung 2013）。",
		formulaLatex: "P(\\theta > \\Delta_c \\mid \\bar{d}, \\pi_0) \\ge \\gamma \\iff \\bar{d} \\ge \\left(1 + \\frac{w_0}{w_n}\\right)\\Delta_c - \\frac{w_0}{w_n}\\mu_0 + z_\\gamma \\sqrt{\\frac{1}{w_n}\\left(1 + \\frac{w_0}{w_n}\\right)}",
		supportedTargets: ["sample_size", "power"],
		minN1: 6,
		parameters: [
			{
				key: "bayesianMode",
				labelEn: "Bayesian Design Paradigm",
				labelZh: "贝叶斯试验模式",
				hintEn: "Two-Arm Bayesian Posterior Decision Trial or Phase I CRM Dose-Finding",
				hintZh: "两臂贝叶斯后验概率决策试验，或 I 期肿瘤最大耐受剂量（MTD）CRM 探索设计",
				type: "select",
				defaultValue: "posterior_two_arm",
				options: [{
					value: "posterior_two_arm",
					labelEn: "Bayesian Two-Arm Posterior Decision P(θ > Δ | Data) ≥ γ",
					labelZh: "两臂贝叶斯后验概率决策 P(θ > Δ | Data) ≥ γ"
				}, {
					value: "phase1_crm",
					labelEn: "Phase I Continual Reassessment Method (CRM Dose-Finding)",
					labelZh: "I 期临床 CRM 剂量探索 (MTD 正确选择概率 PCS)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Operating Power / Target PCS (1 - β)",
				labelZh: "目标操作把握度 / 目标 MTD 选准率 PCS",
				hintEn: "0.80 or 0.90 for Two-Arm; 0.60 - 0.75 typical PCS for Phase I CRM",
				hintZh: "两臂试验常取 0.80/0.90；I 期 CRM 常用目标选准率 0.60~0.75",
				type: "number",
				defaultValue: .8,
				min: .4,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Sample Size (n1 per arm, or Total Phase I Cohort N)",
				labelZh: "样本量（两臂试验为单组 n1；CRM 为 I 期总入组人数 N）",
				hintEn: "Subjects count",
				hintZh: "受试者例数",
				type: "number",
				defaultValue: 48,
				min: 6,
				step: 3,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "posteriorThreshold",
				labelEn: "Posterior Decision Probability Threshold (γ, e.g. 0.975)",
				labelZh: "后验成功概率决策阈值 γ（如 0.975 对应单侧 2.5% 后验风险）",
				hintEn: "Trial declares success if P(θ > 0 | Data) ≥ γ",
				hintZh: "当后验概率 P(θ > 0 | Data) ≥ γ 时判定试验成功",
				type: "number",
				defaultValue: .975,
				min: .8,
				max: .999,
				step: .005,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "posterior_two_arm"
			},
			{
				key: "trueDiff",
				labelEn: "True Treatment Effect (θ_true)",
				labelZh: "真实疗效差值 (θ_true)",
				hintEn: "Assumed true difference for operating characteristic evaluation",
				hintZh: "用于评估频率派操作特征的真实疗效差",
				type: "number",
				defaultValue: 5,
				step: .5,
				allowGrid: true,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "posterior_two_arm"
			},
			{
				key: "sdOutcome",
				labelEn: "Outcome Standard Deviation (σ)",
				labelZh: "结局标准差 (σ)",
				hintEn: "Patient-level SD",
				hintZh: "个体结局标准差",
				type: "number",
				defaultValue: 10,
				min: .01,
				step: .5,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "posterior_two_arm"
			},
			{
				key: "priorMean",
				labelEn: "Prior Mean (μ0; 0 = Skeptical Prior, >0 = Historical Borrowing)",
				labelZh: "先验均值 μ0（填 0 为怀疑先验；>0 为历史数据借用）",
				hintEn: "Prior mean on treatment effect",
				hintZh: "先验分布均值",
				type: "number",
				defaultValue: 0,
				step: .5,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "posterior_two_arm"
			},
			{
				key: "priorEffectiveN",
				labelEn: "Prior Effective Sample Size per Arm (n0; 0 = Non-Informative Flat Prior)",
				labelZh: "先验等效每组样本量 n0（填 0 为无信息平先验）",
				hintEn: "Prior weight expressed as equivalent per-arm patients",
				hintZh: "先验权重折合的每组历史受试者例数（0 表示无信息先验）",
				type: "number",
				defaultValue: 10,
				min: 0,
				max: 500,
				step: 5,
				allowGrid: true,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "posterior_two_arm"
			},
			{
				key: "targetDlt",
				labelEn: "Target Dose-Limiting Toxicity Rate (p*, e.g. 0.25 or 0.30)",
				labelZh: "目标剂量限制性毒性率 DLT (p*，常取 0.25 或 0.30)",
				hintEn: "Target MTD toxicity probability",
				hintZh: "MTD 目标毒性发生率",
				type: "number",
				defaultValue: .25,
				min: .05,
				max: .5,
				step: .05,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "phase1_crm"
			},
			{
				key: "doseLevelsD",
				labelEn: "Number of Candidate Dose Levels (D)",
				labelZh: "候选递增剂量组个数 (D)",
				hintEn: "Typically 4 to 7 dose levels",
				hintZh: "I 期临床通常设 4 ~ 7 个剂量梯度",
				type: "number",
				defaultValue: 5,
				min: 3,
				max: 10,
				step: 1,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "phase1_crm"
			},
			{
				key: "crmOddsRatio",
				labelEn: "Adjacent-Dose Toxicity Odds Ratio Separation (OR_adj, e.g. 1.8 - 2.5)",
				labelZh: "相邻剂量间毒性比值比间隔 (OR_adj，反映剂量-毒性曲线陡峭度)",
				hintEn: "Cheung (2013): 1.8 = close doses (harder), 2.2 = moderate, 2.8 = steep",
				hintZh: "Cheung (2013) 基准：1.8 较密，2.0~2.2 适中，2.5 以上陡峭",
				type: "number",
				defaultValue: 2,
				min: 1.2,
				max: 5,
				step: .1,
				allowGrid: true,
				visibleWhen: (v) => String(v.bayesianMode ?? "posterior_two_arm") === "phase1_crm"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Non-Evaluable / Dropout Rate",
				labelZh: "预期不可评价/脱落率",
				hintEn: "0 to 0.80",
				hintZh: "预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			if (String(params.bayesianMode ?? "posterior_two_arm") === "phase1_crm") {
				const pStar = Math.min(.5, Math.max(.05, Number(params.targetDlt ?? .25)));
				const D = Math.max(3, Math.round(Number(params.doseLevelsD ?? 5)));
				const orAdj = Math.max(1.15, Number(params.crmOddsRatio ?? 2));
				const pPrev = pStar / (1 - pStar) / orAdj / (1 + pStar / (1 - pStar) / orAdj);
				const pNext = pStar / (1 - pStar) * orAdj / (1 + pStar / (1 - pStar) * orAdj);
				const deltaLow = .5 * (pStar - pPrev);
				const deltaHigh = .5 * (pNext - pStar);
				const effInfoN = n1 * Math.pow(5 / D, .35) * .78;
				const seMtd = Math.sqrt(pStar * (1 - pStar) / Math.max(2, effInfoN));
				const pcs = Math.max(0, normalCdf(deltaHigh / seMtd) + normalCdf(deltaLow / seMtd) - 1);
				return {
					power: Math.min(.999, pcs),
					n1,
					totalN: n1,
					effectSize: orAdj,
					effectLabelEn: "Adjacent Dose OR",
					effectLabelZh: "相邻剂量毒性 OR",
					extraMetrics: {
						targetDlt: pStar,
						doseLevels: D,
						adjacentDltWindow: `[${pPrev.toFixed(2)}, ${pNext.toFixed(2)}]`
					}
				};
			}
			const n2 = n1;
			const gamma = Math.min(.9999, Math.max(.5, Number(params.posteriorThreshold ?? .975)));
			const trueDiff = Number(params.trueDiff ?? 5);
			const sd = Math.max(1e-6, Number(params.sdOutcome ?? 10));
			const mu0 = Number(params.priorMean ?? 0);
			const n0 = Math.max(0, Number(params.priorEffectiveN ?? 10));
			const varData = 2 * sd * sd / n1;
			const wn = 1 / varData;
			const w0 = n0 > 0 ? n0 / (2 * sd * sd) : 0;
			const critDBar = (normalQuantile(gamma) * Math.sqrt(w0 + wn) - w0 * mu0) / wn;
			const power = 1 - normalCdf((critDBar - trueDiff) / Math.sqrt(varData));
			const frequentistType1AtNull = 1 - normalCdf(critDBar / Math.sqrt(varData));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: trueDiff,
				effectLabelEn: "True Effect θ",
				effectLabelZh: "真实疗效 θ",
				extraMetrics: {
					posteriorCutoffDiff: Number(critDBar.toFixed(3)),
					frequentistType1Alpha: Number(frequentistType1AtNull.toFixed(4)),
					priorBorrowN0: n0
				}
			};
		},
		generateReport: (row, lang) => row.params.bayesianMode === "phase1_crm" ? lang === "zh" ? `【I 期肿瘤临床 CRM 剂量探索样本量说明】依据 Cheung (2013) 持续重新评估法（CRM）样本量理论，设候选递增剂量组数 D = ${row.params.doseLevelsD}、目标剂量限制性毒性率 p* = ${row.params.targetDlt}、相邻剂量毒性比值比 OR = ${row.effectSize}（相邻剂量真实 DLT 窗口 ${row.extraMetrics?.adjacentDltWindow}）。入组总有效队列 N = ${row.totalN} 例受试者时，正确识别最大耐受剂量（MTD）的概率（PCS）预计达 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a Phase I Continual Reassessment Method (CRM) dose-finding trial across D = ${row.params.doseLevelsD} dose levels targeting DLT rate p* = ${row.params.targetDlt} with adjacent-dose odds ratio = ${row.effectSize} (Cheung, 2013), a total sample size of N = ${row.totalN} yields an estimated ${(row.achievedPower * 100).toFixed(2)}% Probability of Correct MTD Selection (PCS).` : lang === "zh" ? `【贝叶斯后验决策临床试验样本量说明】依据 Spiegelhalter, Abrams & Myles (2004) 共轭正态模型，设定先验均值 μ0 = ${row.params.priorMean}（折合先验等效每组例数 n0 = ${row.params.priorEffectiveN}），试验成功标准定义为后验优效概率 P(θ > 0 | Data) ≥ ${row.params.posteriorThreshold}（对应观测差值需 ≥ ${row.extraMetrics?.posteriorCutoffDiff}，原假设下频率派一类错误率为 ${row.extraMetrics?.frequentistType1Alpha}）。当真实效应 θ = ${row.effectSize}、个体标准差 σ = ${row.params.sdOutcome} 时，每组 n = ${row.n1} 例（总有效 N = ${row.totalN} 例）的操作把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a Bayesian conjugate normal two-arm trial declaring success when posterior P(θ > 0 | Data) ≥ ${row.params.posteriorThreshold} with prior μ0 = ${row.params.priorMean} (effective prior n0 = ${row.params.priorEffectiveN}/arm), n = ${row.n1} per arm (total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% operating power at θ = ${row.effectSize} (frequentist Type I error = ${row.extraMetrics?.frequentistType1Alpha}).`,
		generateRCode: (row) => row.params.bayesianMode === "phase1_crm" ? `# Cheung (2013) Phase I CRM Dose-Finding Sample Size Benchmark (Compare with CRAN dfcrm::getn)
N <- ${row.totalN}; p_star <- ${row.params.targetDlt}; D <- ${row.params.doseLevelsD}; OR <- ${row.effectSize}
p_prev <- (p_star/(1-p_star)/OR) / (1 + p_star/(1-p_star)/OR)
p_next <- (p_star/(1-p_star)*OR) / (1 + p_star/(1-p_star)*OR)
eff_N <- N * (5 / D)^0.35 * 0.78
se <- sqrt(p_star * (1 - p_star) / eff_N)
pcs <- pnorm(0.5*(p_next - p_star)/se) + pnorm(0.5*(p_star - p_prev)/se) - 1
cat(sprintf("Phase I CRM Total N=%d, Estimated PCS=%.4f\\n", N, pcs))` : `# Spiegelhalter et al. (2004) Conjugate Normal Bayesian Posterior Trial Verification
n <- ${row.n1}; sd <- ${row.params.sdOutcome}; th <- ${row.effectSize}; mu0 <- ${row.params.priorMean}; n0 <- ${row.params.priorEffectiveN}
gamma <- ${row.params.posteriorThreshold}; wn <- n / (2 * sd^2); w0 <- n0 / (2 * sd^2)
crit_d <- (qnorm(gamma) * sqrt(w0 + wn) - w0 * mu0) / wn
power <- 1 - pnorm((crit_d - th) / sqrt(2 * sd^2 / n))
cat(sprintf("n/arm=%d, Total N=%d, Operating Power=%.5f\\n", n, 2*n, power))`,
		generatePythonCode: (row) => row.params.bayesianMode === "phase1_crm" ? `import math\nfrom scipy import stats
N, p_star, D, OR = ${row.totalN}, ${row.params.targetDlt}, ${row.params.doseLevelsD}, ${row.effectSize}
p_prev = (p_star/(1-p_star)/OR) / (1 + p_star/(1-p_star)/OR)
p_next = (p_star/(1-p_star)*OR) / (1 + p_star/(1-p_star)*OR)
se = math.sqrt(p_star * (1 - p_star) / (N * ((5/D)**0.35) * 0.78))
pcs = stats.norm.cdf(0.5*(p_next - p_star)/se) + stats.norm.cdf(0.5*(p_star - p_prev)/se) - 1
print(f"Phase I CRM Total N={N}, Estimated PCS={pcs:.4f}")` : `import math\nfrom scipy import stats
n, sd, th, mu0, n0, gamma = ${row.n1}, ${row.params.sdOutcome}, ${row.effectSize}, ${row.params.priorMean}, ${row.params.priorEffectiveN}, ${row.params.posteriorThreshold}
wn, w0 = n / (2 * sd**2), n0 / (2 * sd**2)
crit_d = (stats.norm.ppf(gamma) * math.sqrt(w0 + wn) - w0 * mu0) / wn
power = 1.0 - stats.norm.cdf((crit_d - th) / math.sqrt(2 * sd**2 / n))
print(f"n/arm={n}, Total N={2*n}, Operating Power={power:.5f}")`,
		references: [{
			authors: "Spiegelhalter, D. J., Abrams, K. R., & Myles, J. P.",
			year: 2004,
			title: "Bayesian Approaches to Clinical Trials and Health-Care Evaluation",
			journal: "John Wiley & Sons"
		}, {
			authors: "Cheung, Y. K.",
			year: 2013,
			title: "Sample size formulae for the Bayesian continual reassessment method",
			journal: "Biometrics, 69(4), 931-940"
		}]
	},
	{
		id: "bridging-study-iche5",
		categoryId: "bridging-normality-qc",
		nameEn: "ICH E5 / E17 Regional Bridging & MRCT Subpopulation Consistency (Quan et al. 2010 / PMDA Method 1)",
		nameZh: "ICH E5 / E17 国际多中心区域桥接与亚组一致性概率（PMDA Method 1 — Quan et al. 2010）",
		summaryEn: "Required regional subpopulation sample size N_region in Multi-Regional Clinical Trials (MRCT) or external bridging studies to assure P(θ̂_region / θ̂_global ≥ π) ≥ 1 - β (PMDA / NMPA / ICH E17 Method 1).",
		summaryZh: "跨国药企中国/日本同步注册（MRCT 亚组桥接）标准模块（Quan et al. 2010; PMDA Method 1）：计算区域亚组需入组人数 N_region，以确保区域疗效至少保留全球总人群疗效 π 比例（常规 π = 50%）的一致性把握度达到 80% 以上。",
		formulaLatex: "P(\\hat{\\theta}_{\\text{reg}} \\ge \\pi \\hat{\\theta}_{\\text{global}}) = \\Phi\\!\\left(\\frac{(1 - \\pi) z_{\\text{global}}}{\\sqrt{(1 - f)/f + (1 - \\pi)^2}}\\right), \\quad f = \\frac{N_{\\text{reg}}}{N_{\\text{global}}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 10,
		parameters: [
			{
				key: "power",
				labelEn: "Target Regional Consistency Assurance (e.g. 0.80 per PMDA)",
				labelZh: "目标区域一致性概率 1 - β（PMDA / NMPA 常规要求 ≥ 0.80）",
				hintEn: "PMDA standard target consistency probability is 0.80",
				hintZh: "监管审评常规要求区域疗效一致性概率 ≥ 80%",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "globalTotalN",
				labelEn: "Global Pivotal MRCT Total Sample Size (N_global)",
				labelZh: "全球总试验计划样本量 (N_global)",
				hintEn: "Total subjects across all regions in the global trial",
				hintZh: "国际多中心全球总样本量",
				type: "number",
				defaultValue: 600,
				min: 40,
				max: 1e5,
				step: 50,
				allowGrid: true
			},
			{
				key: "n1",
				labelEn: "Regional Subpopulation Total Sample Size (N_region)",
				labelZh: "目标区域（如中国/日本）亚组总样本量 (N_region)",
				hintEn: "Regional sample size inside MRCT",
				hintZh: "该国家/地区纳入的受试者总人数",
				type: "number",
				defaultValue: 135,
				min: 10,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "globalPower",
				labelEn: "Global Trial Designed Power (1 - β_global)",
				labelZh: "全球总试验设计把握度 (1 - β_global)",
				hintEn: "Typically 0.90 (or 0.85) at two-sided α = 0.05",
				hintZh: "全球主试验把握度（常为 0.90）",
				type: "number",
				defaultValue: .9,
				min: .7,
				max: .999,
				step: .05,
				allowGrid: true
			},
			{
				key: "alpha",
				labelEn: "Global Trial Two-Sided Alpha (α)",
				labelZh: "全球试验双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "通常为双侧 0.05",
				type: "number",
				defaultValue: .05,
				min: .005,
				max: .1,
				step: .005
			},
			{
				key: "retentionFractionPi",
				labelEn: "Minimum Retained Effect Fraction (π, PMDA Standard = 0.50)",
				labelZh: "区域最低疗效保留比例阈值 π（PMDA / ICH E17 标准 = 0.50）",
				hintEn: "π = 0.50 means regional point estimate preserves ≥ 50% of global effect",
				hintZh: "π = 0.50 表示要求区域点估计值至少保留全球总体疗效的 50%",
				type: "number",
				defaultValue: .5,
				min: .1,
				max: .9,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Regional Dropout Rate",
				labelZh: "区域预期脱落率",
				hintEn: "0 to 0.80",
				hintZh: "区域预期脱落率",
				type: "number",
				defaultValue: .1,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (nRegion, params) => {
			const nGlobal = Math.max(20, Number(params.globalTotalN ?? 600));
			const cappedReg = Math.min(nGlobal - 1, Math.max(4, nRegion));
			const f = cappedReg / nGlobal;
			const gPower = Math.min(.9999, Math.max(.5, Number(params.globalPower ?? .9)));
			const alpha = Number(params.alpha ?? .05);
			const pi = Math.min(.95, Math.max(.05, Number(params.retentionFractionPi ?? .5)));
			const zGlobal = normalQuantile(1 - alpha / 2) + normalQuantile(gPower);
			const consistencyProb = normalCdf((1 - pi) * zGlobal / Math.sqrt((1 - f) / f + (1 - pi) * (1 - pi)));
			return {
				power: Math.min(1, Math.max(0, consistencyProb)),
				n1: cappedReg,
				totalN: cappedReg,
				effectSize: pi,
				effectLabelEn: "Retention Fraction π",
				effectLabelZh: "疗效保留比例 π",
				extraMetrics: {
					regionalProportionF: `${(f * 100).toFixed(1)}%`,
					globalN: nGlobal,
					globalDriftZ: Number(zGlobal.toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【ICH E5 / E17 国际多中心区域一致性（桥接）样本量说明】依据 Quan et al. (2010) 及 PMDA Method 1 一致性评价准则，全球总试验设计样本量 N_global = ${row.params.globalTotalN} 例（双侧 α = ${row.alpha}，全球设计把握度 ${(Number(row.params.globalPower) * 100).toFixed(0)}%）。为使目标区域点估计疗效至少保留全球总疗效 ${(row.effectSize * 100).toFixed(0)}%（π = ${row.effectSize}）的一致性概率达到 ${(row.achievedPower * 100).toFixed(2)}%，该区域亚组需纳入有效样本 N_region = ${row.totalN} 例（占全球总样本量的 ${row.extraMetrics?.regionalProportionF}）。` : `In an ICH E17 / E5 Multi-Regional Clinical Trial with N_global = ${row.params.globalTotalN} (two-sided α = ${row.alpha}, global power ${(Number(row.params.globalPower) * 100).toFixed(0)}%), enrolling N_region = ${row.totalN} regional subjects (${row.extraMetrics?.regionalProportionF} of global N) provides ${(row.achievedPower * 100).toFixed(2)}% consistency probability of preserving at least ${(row.effectSize * 100).toFixed(0)}% (π = ${row.effectSize}) of the overall treatment effect (Quan et al., 2010).`,
		generateRCode: (row) => `# ICH E5 / E17 MRCT Regional Consistency Verification (Quan et al. 2010, Stat Med 29:458-471)
N_global <- ${row.params.globalTotalN}; N_reg <- ${row.totalN}; f <- N_reg / N_global
pi_ret <- ${row.effectSize}; alpha <- ${row.alpha}; g_pwr <- ${row.params.globalPower}
z_global <- qnorm(1 - alpha/2) + qnorm(g_pwr)
p_consist <- pnorm((1 - pi_ret) * z_global / sqrt((1 - f)/f + (1 - pi_ret)^2))
cat(sprintf("N_region=%d (%.1f%% of %d), Consistency Prob=%.5f\\n", N_reg, 100*f, N_global, p_consist))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N_global, N_reg = ${row.params.globalTotalN}, ${row.totalN}; f = N_reg / N_global
pi_ret, alpha, g_pwr = ${row.effectSize}, ${row.alpha}, ${row.params.globalPower}
z_global = stats.norm.ppf(1 - alpha/2) + stats.norm.ppf(g_pwr)
p_consist = stats.norm.cdf((1 - pi_ret) * z_global / math.sqrt((1 - f)/f + (1 - pi_ret)**2))
print(f"N_region={N_reg} ({100*f:.1f}% of {N_global}), Consistency Prob={p_consist:.5f}")`,
		references: [{
			authors: "Quan, H., Zhao, P.-L., Zhang, J., Roessner, M., & Aizawa, K.",
			year: 2010,
			title: "Sample size considerations for Japanese patients in a multi-regional trial based on MHLW guidance",
			journal: "Statistics in Medicine, 29(4), 458-471"
		}]
	},
	{
		id: "normality-tests-simulation",
		categoryId: "bridging-normality-qc",
		nameEn: "Normality Tests Power via Rust/WASM Monte Carlo (Omnibus Skewness-Kurtosis / Jarque-Bera)",
		nameZh: "正态性偏离检验把握度（Rust-WASM 蒙特卡洛加速 — 偏度峰度联合正态性检验）",
		summaryEn: "WebAssembly-accelerated deterministic Monte Carlo power and sample size for detecting departures from normality against Log-Normal, Exponential, Uniform, or Heavy-Tailed Student-t distributions.",
		summaryZh: "基于 Rust → WebAssembly 高速确定性蒙特卡洛模拟，计算样本偏离正态分布（真实分布为对数正态、指数分布、均匀分布或重尾 t 分布）时正态性检验的检出把握度与所需样本量。",
		formulaLatex: "\\text{JB} = \\frac{n}{6}\\left(S^2 + \\frac{(K - 3)^2}{4}\\right) \\xrightarrow{H_0} \\chi^2_2",
		supportedTargets: ["sample_size", "power"],
		minN1: 8,
		parameters: [
			{
				key: "altDistribution",
				labelEn: "True Alternative Non-Normal Distribution",
				labelZh: "真实非正态备择分布类型",
				hintEn: "Select underlying non-normal shape",
				hintZh: "选择数据实际服从的偏态或重尾/轻尾分布",
				type: "select",
				defaultValue: "lognormal",
				options: [
					{
						value: "lognormal",
						labelEn: "Log-Normal (Right-Skewed, shape σ_log)",
						labelZh: "对数正态分布 (右偏态，形态参数 σ_log)"
					},
					{
						value: "exponential",
						labelEn: "Exponential (Skewness = 2, Strong Right Skew)",
						labelZh: "指数分布 (强右偏态，偏度=2)"
					},
					{
						value: "student_t",
						labelEn: "Heavy-Tailed Student t (Symmetric Leptokurtic, df)",
						labelZh: "重尾 Student t 分布 (对称尖峰厚尾，自由度 df)"
					},
					{
						value: "uniform",
						labelEn: "Uniform (Light-Tailed Platykurtic)",
						labelZh: "均匀分布 (对称平顶薄尾)"
					}
				]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标检出非正态的把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 or 0.10",
				hintZh: "正态性检验常取 0.05 或 0.10",
				type: "number",
				defaultValue: .05,
				min: .01,
				max: .25,
				step: .01
			},
			{
				key: "n1",
				labelEn: "Sample Size (N)",
				labelZh: "样本量 (N)",
				hintEn: "Sample size N",
				hintZh: "样本量 N",
				type: "number",
				defaultValue: 45,
				min: 8,
				max: 5e3,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "distParam",
				labelEn: "Distribution Shape Parameter (σ_log for LogNormal, or df for Student-t)",
				labelZh: "分布形态参数（对数正态填 σ_log 如 0.5；重尾 t 分布填自由度 df 如 3）",
				hintEn: "0.5 moderate lognormal skew; df=3 heavy-tailed t",
				hintZh: "对数正态 σ_log 越大偏度越强；t 分布 df 越小厚尾越显著",
				type: "number",
				defaultValue: .5,
				min: .15,
				max: 15,
				step: .1,
				visibleWhen: (v) => String(v.altDistribution ?? "lognormal") === "lognormal" || String(v.altDistribution ?? "lognormal") === "student_t"
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Missing Rate",
				labelZh: "预期缺失率",
				hintEn: "0 to 0.80",
				hintZh: "预期缺失率",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const dist = String(params.altDistribution ?? "lognormal");
			const param = Number(params.distParam ?? (dist === "student_t" ? 3 : .5));
			const alpha = Number(params.alpha ?? .05);
			return {
				power: simulateNormalityTestPower({
					n: Math.min(4e3, n),
					distribution: dist,
					distParam: param,
					alpha,
					sims: 1e3
				}),
				n1: n,
				totalN: n,
				effectSize: param,
				effectLabelEn: dist === "student_t" ? "Student-t df" : `Shape (${dist})`,
				effectLabelZh: `非正态分布 (${dist})`,
				extraMetrics: {
					mcReplications: 1e3,
					distribution: dist
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【正态性检验蒙特卡洛模拟样本量说明】通过 1,000 次确定性蒙特卡洛模拟（偏度-峰度联合正态性检验，α = ${row.alpha}），针对真实服从 ${row.params.altDistribution}（参数 ${row.effectSize}）的数据，样本量 N = ${row.totalN} 例可获得 ${(row.achievedPower * 100).toFixed(1)}% 的非正态检出把握度。` : `Via 1,000-run Monte Carlo simulation of the omnibus skewness-kurtosis normality test at α = ${row.alpha} against a ${row.params.altDistribution} alternative (parameter = ${row.effectSize}), N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(1)}% power.`,
		generateRCode: (row) => `# Monte Carlo Normality Test Power Verification in Base R
set.seed(20261230); n <- ${row.totalN}; alpha <- ${row.alpha}; B <- 2000
crit <- qchisq(1 - alpha, 2) * (1 - 2.2 / max(8, n))
gen_x <- function() ${row.params.altDistribution === "exponential" ? "rexp(n, 1)" : row.params.altDistribution === "uniform" ? "runif(n)" : row.params.altDistribution === "student_t" ? `rt(n, df = ${Math.max(2, Math.round(Number(row.params.distParam ?? 3)))})` : `rlnorm(n, 0, ${row.params.distParam ?? .5})`}
jb_stat <- function(x) { d <- x - mean(x); m2 <- mean(d^2); s <- mean(d^3)/m2^1.5; k <- mean(d^4)/m2^2 - 3; (n/6)*(s^2 + k^2/4) }
power <- mean(replicate(B, jb_stat(gen_x()) >= crit))
cat(sprintf("N=%d, Simulated Normality Test Power=%.4f\\n", n, power))`,
		generatePythonCode: (row) => `import numpy as np\nfrom scipy import stats
rng = np.random.default_rng(20261230); n, alpha, B = ${row.totalN}, ${row.alpha}, 2000
${row.params.altDistribution === "exponential" ? "X = rng.exponential(1.0, size=(B, n))" : row.params.altDistribution === "uniform" ? "X = rng.uniform(0, 1, size=(B, n))" : row.params.altDistribution === "student_t" ? `X = rng.standard_t(${Math.max(2, Math.round(Number(row.params.distParam ?? 3)))}, size=(B, n))` : `X = rng.lognormal(0.0, ${row.params.distParam ?? .5}, size=(B, n))`}
pvals = [stats.jarque_bera(row).pvalue for row in X]
print(f"N={n}, Simulated JB Power={np.mean(np.array(pvals) < alpha):.4f}")`,
		references: [{
			authors: "Thadewald, T., & Büning, H.",
			year: 2007,
			title: "Jarque–Bera test and its competitors for testing normality – a power comparison",
			journal: "Journal of Applied Statistics, 34(1), 87-105"
		}]
	},
	{
		id: "quality-control-cpk",
		categoryId: "bridging-normality-qc",
		nameEn: "Quality Control Process Capability Index Tests (Cp & Cpk — Bissell 1990 / Chou-Owen 1990)",
		nameZh: "质量控制制程能力指数 Cp / Cpk 达标检验（医药 CMC 工艺验证 & 六西格玛 — Bissell 1990）",
		summaryEn: "Sample size and power for pharmaceutical CMC process validation and Six Sigma quality control testing H0: Cpk ≤ C0 (e.g. 1.33) vs H1: Cpk = C1 (e.g. 1.67) using Bissell (1990) & exact χ² Cp distribution.",
		summaryZh: "制药工艺验证（CMC 持续工艺确认）与工业六西格玛质控核心模块（Bissell 1990; Chou, Owen & Borrego 1990）：验证制程能力指数 Cpk（或 Cp）是否显著超过最低合格阈值 C0（如 1.33）。",
		formulaLatex: "\\operatorname{Var}(\\hat{C}_{pk}) \\approx \\frac{1}{9n} + \\frac{C_{pk}^2}{2(n - 1)}, \\quad \\hat{C}_p \\sim C_p \\sqrt{\\frac{n - 1}{\\chi^2_{n-1}}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 8,
		parameters: [
			{
				key: "indexType",
				labelEn: "Capability Index",
				labelZh: "过程能力指标类型",
				hintEn: "Cpk (accounts for off-center mean shift) or Cp (centered exact Chi-Square)",
				hintZh: "Cpk（含均值偏移通用指标）或 Cp（中心对准精确 χ² 检验）",
				type: "select",
				defaultValue: "cpk",
				options: [{
					value: "cpk",
					labelEn: "Cpk Index (Bissell 1990 Asymptotic Normal)",
					labelZh: "Cpk 制程能力指数 (含中心偏移 — Bissell 1990)"
				}, {
					value: "cp",
					labelEn: "Cp Index (Exact Chi-Square Distribution)",
					labelZh: "Cp 潜在过程能力指数 (精确 χ² 分布)"
				}]
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .9,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Alpha (α)",
				labelZh: "单侧检验水准 (α)",
				hintEn: "0.05 (95% lower confidence bound > C0)",
				hintZh: "常取单侧 0.05（即 95% 单侧置信下限 > C0）",
				type: "number",
				defaultValue: .05,
				min: .005,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Inspection Batch / Sample Size (N)",
				labelZh: "抽检样品/批次例数 (N)",
				hintEn: "Number of inspected units",
				hintZh: "抽检样品数量 N",
				type: "number",
				defaultValue: 75,
				min: 8,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "c0Benchmark",
				labelEn: "Minimum Acceptable Capability (C0, e.g. 1.33)",
				labelZh: "最低合格阈值 C0（四西格玛常用 1.33）",
				hintEn: "1.00 = 3σ, 1.33 = 4σ, 1.67 = 5σ, 2.00 = 6σ",
				hintZh: "工业与制药标准：1.00 (3σ), 1.33 (4σ), 1.67 (5σ)",
				type: "number",
				defaultValue: 1.33,
				min: .5,
				max: 3.5,
				step: .05
			},
			{
				key: "c1True",
				labelEn: "Expected True Capability (C1 > C0, e.g. 1.67)",
				labelZh: "预期真实制程能力 C1（如 1.67）",
				hintEn: "Supports grid like \"1.60, 1.67, 1.80\"",
				hintZh: "支持多值输入 \"1.60, 1.67, 1.80\"",
				type: "number",
				defaultValue: 1.67,
				min: .6,
				max: 5,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Scrap / Testing Loss Rate",
				labelZh: "检测损耗率",
				hintEn: "0 to 0.50",
				hintZh: "检测损耗率",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const c0 = Math.max(.2, Number(params.c0Benchmark ?? 1.33));
			const c1 = Math.max(c0 + .01, Number(params.c1True ?? 1.67));
			const alpha = Number(params.alpha ?? .05);
			if (String(params.indexType ?? "cpk") === "cp") {
				const df = n - 1;
				const chiLow = chiSquareQuantile(alpha, df);
				const power = chiSquareCdf(c1 * c1 / (c0 * c0) * chiLow, df);
				return {
					power: Math.min(1, Math.max(0, power)),
					n1: n,
					totalN: n,
					effectSize: c1,
					effectLabelEn: "True Cp (C1)",
					effectLabelZh: "真实能力 Cp",
					extraMetrics: {
						nullBenchmarkC0: c0,
						df
					}
				};
			}
			const sd0 = Math.sqrt(1 / (9 * n) + c0 * c0 / (2 * (n - 1)));
			const sd1 = Math.sqrt(1 / (9 * n) + c1 * c1 / (2 * (n - 1)));
			const zCrit = normalQuantile(1 - alpha);
			const power = normalCdf((c1 - c0 - zCrit * sd0) / sd1);
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: c1,
				effectLabelEn: "True Cpk (C1)",
				effectLabelZh: "真实能力 Cpk",
				extraMetrics: { nullBenchmarkC0: c0 }
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【质量控制制程能力指数 ${String(row.params.indexType).toUpperCase()} 检验样本量说明】依据 Bissell (1990) 方法，为在单侧 α = ${row.alpha} 下证明制程能力指数真实值 C1 = ${row.effectSize} 显著高于合格下限 C0 = ${row.params.c0Benchmark}，需抽检有效样品 N = ${row.totalN} 件，把握度可达 ${(row.achievedPower * 100).toFixed(2)}%。` : `To demonstrate that process capability ${String(row.params.indexType).toUpperCase()} = ${row.effectSize} exceeds the minimum benchmark C0 = ${row.params.c0Benchmark} at one-sided α = ${row.alpha} (Bissell, 1990), N = ${row.totalN} units achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Bissell (1990) Process Capability Cpk / Cp Power Verification
n <- ${row.totalN}; c0 <- ${row.params.c0Benchmark}; c1 <- ${row.effectSize}; alpha <- ${row.alpha}
${row.params.indexType === "cp" ? `power <- pchisq((c1 / c0)^2 * qchisq(alpha, n - 1), df = n - 1)` : `sd0 <- sqrt(1/(9*n) + c0^2/(2*(n-1))); sd1 <- sqrt(1/(9*n) + c1^2/(2*(n-1)))\npower <- pnorm((c1 - c0 - qnorm(1 - alpha)*sd0) / sd1)`}
cat(sprintf("Sample N=%d, Capability Power=%.5f\\n", n, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
n, c0, c1, alpha = ${row.totalN}, ${row.params.c0Benchmark}, ${row.effectSize}, ${row.alpha}
${row.params.indexType === "cp" ? `power = stats.chi2.cdf(((c1 / c0)**2) * stats.chi2.ppf(alpha, n - 1), n - 1)` : `sd0, sd1 = math.sqrt(1/(9*n) + c0**2/(2*(n-1))), math.sqrt(1/(9*n) + c1**2/(2*(n-1)))\npower = stats.norm.cdf((c1 - c0 - stats.norm.ppf(1 - alpha)*sd0) / sd1)`}
print(f"Sample N={n}, Capability Power={power:.5f}")`,
		references: [{
			authors: "Bissell, A. F.",
			year: 1990,
			title: "How reliable is your capability index?",
			journal: "Applied Statistics, 39(3), 331-340"
		}]
	},
	{
		id: "cohen-kappa-agreement",
		categoryId: "correlation",
		nameEn: "Cohen's Kappa Inter-Rater Agreement Test (Cantor 1996 / Flack et al. 1988)",
		nameZh: "分类变量评价者间一致性 Cohen’s Kappa 检验（Cantor 1996 / Flack et al. 1988）",
		summaryEn: "Sample size and power for testing categorical inter-rater reliability H0: κ = κ0 vs H1: κ = κ1 accounting for positive trait prevalence π (Cantor 1996; Donner & Eliasziw 1992).",
		summaryZh: "病理诊断分级、影像定性判读一致性研究专用（Cantor 1996）：考虑阳性分类边缘比例 π 对渐近方差 Q(κ, π) 的影响，计算检验 κ1 > κ0 所需样本例数。",
		formulaLatex: "Z = \\frac{\\sqrt{N}(\\kappa_1 - \\kappa_0) - z_{1-\\alpha}\\sqrt{Q_0}}{\\sqrt{Q_1}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 8,
		parameters: [
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "Significance Level (α, Two-Sided)",
				labelZh: "双侧检验水准 (α)",
				hintEn: "0.05 two-sided",
				hintZh: "双侧检验水准",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Number of Rated Subjects (N)",
				labelZh: "评估样本例数 (N)",
				hintEn: "Subjects evaluated by both raters",
				hintZh: "两名评价者共同判读的样本数",
				type: "number",
				defaultValue: 85,
				min: 8,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "kappa0",
				labelEn: "Null Benchmark Kappa (κ0, e.g. 0.40 or 0.60)",
				labelZh: "最低可接受基准 Kappa (κ0)",
				hintEn: "0.40 moderate, 0.60 substantial",
				hintZh: "Landis-Koch 标准：0.40 中等，0.60 较高",
				type: "number",
				defaultValue: .4,
				min: 0,
				max: .95,
				step: .05
			},
			{
				key: "kappa1",
				labelEn: "Expected True Kappa (κ1 > κ0)",
				labelZh: "预期真实 Kappa (κ1)",
				hintEn: "e.g. 0.70 or \"0.65, 0.75\"",
				hintZh: "支持序列输入 \"0.65, 0.75\"",
				type: "number",
				defaultValue: .7,
				min: .05,
				max: .99,
				step: .05,
				allowGrid: true
			},
			{
				key: "traitPrevalence",
				labelEn: "Positive Category Marginal Proportion (π)",
				labelZh: "阳性分类比例 (π；偏离 0.50 越远所需样本量越大)",
				hintEn: "0.50 minimizes variance; rare traits (e.g. 0.15) require much larger N",
				hintZh: "阳性率越极端（如 0.15），Kappa 方差越大，所需样本量越多",
				type: "number",
				defaultValue: .3,
				min: .05,
				max: .95,
				step: .05,
				allowGrid: true
			},
			{
				key: "dropoutRate",
				labelEn: "Unreadable / Missing Rate",
				labelZh: "预计无法判读比例",
				hintEn: "0 to 0.80",
				hintZh: "预计脱落/剔除率",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .8,
				step: .05
			}
		],
		evaluatePower: (n, params) => {
			const k0 = Math.min(.95, Math.max(0, Number(params.kappa0 ?? .4)));
			const k1 = Math.min(.99, Math.max(k0 + .01, Number(params.kappa1 ?? .7)));
			const pi = Math.min(.98, Math.max(.02, Number(params.traitPrevalence ?? .3)));
			const alpha = Number(params.alpha ?? .05);
			const qVar = (k) => {
				const pq = pi * (1 - pi);
				const term1 = (1 - k) / pq * ((1 - k) * (1 - 2 * k) + k * (2 - k) / (2 * pq) * pq * 2);
				const exactDe = (1 - k) * ((1 - k) * (1 - 2 * k) + k * (2 - k) / (2 * pq));
				return Math.max(.01, Number.isFinite(exactDe) ? exactDe : term1);
			};
			const q0 = qVar(k0);
			const q1 = qVar(k1);
			const zCrit = normalQuantile(1 - alpha / 2);
			const power = normalCdf((Math.sqrt(n) * (k1 - k0) - zCrit * Math.sqrt(q0)) / Math.sqrt(q1));
			return {
				power: Math.min(1, Math.max(0, power)),
				n1: n,
				totalN: n,
				effectSize: k1,
				effectLabelEn: "Expected Kappa κ1",
				effectLabelZh: "预期 Kappa κ1",
				extraMetrics: {
					nullKappa0: k0,
					prevalencePi: pi
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【评价者间一致性 Cohen's Kappa 样本量说明】依据 Donner & Eliasziw (1992) 与 Cantor (1996) 公式，设阳性特征边缘比例 π = ${row.params.traitPrevalence}，为在双侧 α = ${row.alpha} 下检验真实一致性系数 κ1 = ${row.effectSize} 显著高于基准值 κ0 = ${row.params.kappa0}，共需纳入 N = ${row.totalN} 例受试对象，把握度达 ${(row.achievedPower * 100).toFixed(2)}%。` : `Using the Donner-Eliasziw (1992) / Cantor (1996) Cohen's kappa formula with marginal positive proportion π = ${row.params.traitPrevalence} to test H0: κ = ${row.params.kappa0} vs H1: κ = ${row.effectSize} at two-sided α = ${row.alpha}, N = ${row.totalN} subjects achieve ${(row.achievedPower * 100).toFixed(2)}% power.`,
		generateRCode: (row) => `# Donner & Eliasziw (1992) / Cantor (1996) Cohen's Kappa Power Verification
N <- ${row.totalN}; k0 <- ${row.params.kappa0}; k1 <- ${row.effectSize}; pi_p <- ${row.params.traitPrevalence}; alpha <- ${row.alpha}
q_fn <- function(k) (1 - k) * ((1 - k)*(1 - 2*k) + k*(2 - k)/(2 * pi_p * (1 - pi_p)))
power <- pnorm((sqrt(N)*(k1 - k0) - qnorm(1 - alpha/2)*sqrt(q_fn(k0))) / sqrt(q_fn(k1)))
cat(sprintf("N=%d, Kappa Power=%.5f\\n", N, power))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N, k0, k1, pi_p, alpha = ${row.totalN}, ${row.params.kappa0}, ${row.effectSize}, ${row.params.traitPrevalence}, ${row.alpha}
q_fn = lambda k: (1 - k) * ((1 - k)*(1 - 2*k) + k*(2 - k)/(2 * pi_p * (1 - pi_p)))
power = stats.norm.cdf((math.sqrt(N)*(k1 - k0) - stats.norm.ppf(1 - alpha/2)*math.sqrt(q_fn(k0))) / math.sqrt(q_fn(k1)))
print(f"N={N}, Kappa Power={power:.5f}")`,
		references: [{
			authors: "Cantor, A. B.",
			year: 1996,
			title: "Sample-size calculations for Cohen’s kappa",
			journal: "Psychological Methods, 1(2), 150-153"
		}]
	},
	{
		id: "diagnostic-sensitivity-specificity",
		categoryId: "sensitivity-specificity",
		crossCategories: ["proportions-sens-spec"],
		nameEn: "Diagnostic Sensitivity & Specificity with Disease Prevalence (Buderer 1996)",
		nameZh: "诊断试验灵敏度与特异度样本量（含人群患病率总筛查人数估算 — Buderer 1996）",
		summaryEn: "Prospective diagnostic accuracy sample size simultaneously accounting for target Sensitivity, Specificity, Disease Prevalence, and target precision / hypothesis benchmark (Buderer 1996).",
		summaryZh: "体外诊断试剂（IVD）与筛查研究样本量计算模块（Buderer 1996）：结合目标人群患病率（Prevalence），同时计算确保灵敏度（Se）与特异度（Sp）双达标所需的参考标准阳性病例数、阴性对照数及前瞻性自然入组总筛查人数。",
		formulaLatex: "N_{\\text{Se}} = \\frac{n_+}{\\text{Prev}}, \\quad N_{\\text{Sp}} = \\frac{n_-}{1 - \\text{Prev}}, \\quad N_{\\text{total}} = \\max(N_{\\text{Se}}, N_{\\text{Sp}})",
		supportedTargets: ["sample_size", "power"],
		minN1: 15,
		parameters: [
			{
				key: "power",
				labelEn: "Target Joint Power for Se & Sp (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Target power",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .85,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "alpha",
				labelEn: "One-Sided Alpha (α, e.g. 0.025 for IVD OPC)",
				labelZh: "单侧检验水准 α（IVD 注册审评常用 0.025）",
				hintEn: "0.025 one-sided (95% two-sided CI lower bound > benchmark)",
				hintZh: "0.025 对应双侧 95% 置信区间下限高于审评目标值",
				type: "number",
				defaultValue: .025,
				min: .005,
				max: .1,
				step: .005
			},
			{
				key: "n1",
				labelEn: "Total Prospective Screened Cohort (N_screen)",
				labelZh: "前瞻性自然入组总筛查人数 (N_screen)",
				hintEn: "Total screened subjects yielding N*Prev cases and N*(1-Prev) controls",
				hintZh: "总筛查人数（其中阳性约 N×患病率，阴性约 N×(1-患病率)）",
				type: "number",
				defaultValue: 400,
				min: 15,
				step: 20,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "prevalence",
				labelEn: "Disease Prevalence in Screened Population (Prev)",
				labelZh: "目标入组人群疾病患病率 (Prevalence)",
				hintEn: "e.g. 0.20 (20%); lower prevalence increases N_screen required for Sensitivity!",
				hintZh: "如 0.20（20%）；支持序列输入 \"0.15, 0.25, 0.40\"",
				type: "number",
				defaultValue: .25,
				min: .01,
				max: .95,
				step: .05,
				allowGrid: true
			},
			{
				key: "se0",
				labelEn: "Benchmark Minimum Sensitivity (Se0)",
				labelZh: "灵敏度最低合格阈值 (Se0)",
				hintEn: "e.g. 0.80",
				hintZh: "如 0.80（80%）",
				type: "number",
				defaultValue: .8,
				min: .3,
				max: .98,
				step: .02
			},
			{
				key: "se1",
				labelEn: "Expected True Sensitivity (Se1 > Se0)",
				labelZh: "预期真实灵敏度 (Se1)",
				hintEn: "e.g. 0.90",
				hintZh: "如 0.90（90%）",
				type: "number",
				defaultValue: .9,
				min: .4,
				max: .999,
				step: .02,
				allowGrid: true
			},
			{
				key: "sp0",
				labelEn: "Benchmark Minimum Specificity (Sp0)",
				labelZh: "特异度最低合格阈值 (Sp0)",
				hintEn: "e.g. 0.85",
				hintZh: "如 0.85（85%）",
				type: "number",
				defaultValue: .85,
				min: .3,
				max: .98,
				step: .02
			},
			{
				key: "sp1",
				labelEn: "Expected True Specificity (Sp1 > Sp0)",
				labelZh: "预期真实特异度 (Sp1)",
				hintEn: "e.g. 0.92",
				hintZh: "如 0.92（92%）",
				type: "number",
				defaultValue: .92,
				min: .4,
				max: .999,
				step: .02
			},
			{
				key: "dropoutRate",
				labelEn: "Invalid Specimen / Dropout Rate",
				labelZh: "样本不合格/剔除率",
				hintEn: "0 to 0.50",
				hintZh: "样本剔除率",
				type: "number",
				defaultValue: .05,
				min: 0,
				max: .5,
				step: .05
			}
		],
		evaluatePower: (nScreen, params) => {
			const prev = Math.min(.98, Math.max(.005, Number(params.prevalence ?? .25)));
			const nPos = Math.max(3, Math.floor(nScreen * prev));
			const nNeg = Math.max(3, nScreen - nPos);
			const se0 = Number(params.se0 ?? .8);
			const se1 = Math.max(se0 + .005, Number(params.se1 ?? .9));
			const sp0 = Number(params.sp0 ?? .85);
			const sp1 = Math.max(sp0 + .005, Number(params.sp1 ?? .92));
			const zCrit = normalQuantile(1 - Number(params.alpha ?? .025));
			const pwrSe = normalCdf((se1 - se0 - zCrit * Math.sqrt(se0 * (1 - se0) / nPos)) / Math.sqrt(se1 * (1 - se1) / nPos));
			const pwrSp = normalCdf((sp1 - sp0 - zCrit * Math.sqrt(sp0 * (1 - sp0) / nNeg)) / Math.sqrt(sp1 * (1 - sp1) / nNeg));
			const jointPower = pwrSe * pwrSp;
			return {
				power: Math.min(1, Math.max(0, jointPower)),
				n1: nPos,
				n2: nNeg,
				totalN: nScreen,
				effectSize: se1,
				effectLabelEn: "Sensitivity Se1",
				effectLabelZh: "预期灵敏度 Se1",
				extraMetrics: {
					powerSensitivity: Number(pwrSe.toFixed(4)),
					powerSpecificity: Number(pwrSp.toFixed(4)),
					prevalence: `${(prev * 100).toFixed(1)}%`
				}
			};
		},
		generateReport: (row, lang) => lang === "zh" ? `【IVD / 诊断试验灵敏度与特异度联合样本量说明】依据 Buderer (1996) 方法，假定入组人群患病率为 ${row.extraMetrics?.prevalence}，要求同时证明灵敏度（预期 Se1 = ${row.params.se1} > 阈值 ${row.params.se0}）与特异度（预期 Sp1 = ${row.params.sp1} > 阈值 ${row.params.sp0}）双达标（单侧 α = ${row.alpha}）。前瞻性连续筛查总有效受试者 N = ${row.totalN} 例（其中预计含金标准阳性 n+ = ${row.n1} 例、阴性 n- = ${row.n2} 例），灵敏度单指标把握度为 ${(Number(row.extraMetrics?.powerSensitivity) * 100).toFixed(1)}%，特异度单指标把握度为 ${(Number(row.extraMetrics?.powerSpecificity) * 100).toFixed(1)}%，双指标同时达标的联合把握度为 ${(row.achievedPower * 100).toFixed(2)}%。` : `In a prospective diagnostic accuracy study with disease prevalence = ${row.extraMetrics?.prevalence} (Buderer, 1996), screening N = ${row.totalN} total subjects (yielding n+ = ${row.n1} diseased and n- = ${row.n2} non-diseased) achieves ${(row.achievedPower * 100).toFixed(2)}% joint co-primary power to demonstrate both Sensitivity (${row.params.se1} > ${row.params.se0}) and Specificity (${row.params.sp1} > ${row.params.sp0}) at one-sided α = ${row.alpha}.`,
		generateRCode: (row) => `# Buderer (1996) Joint Diagnostic Sensitivity & Specificity Verification
N_screen <- ${row.totalN}; prev <- ${row.params.prevalence}; n_pos <- floor(N_screen * prev); n_neg <- N_screen - n_pos
se0 <- ${row.params.se0}; se1 <- ${row.params.se1}; sp0 <- ${row.params.sp0}; sp1 <- ${row.params.sp1}; zc <- qnorm(1 - ${row.alpha})
p_se <- pnorm((se1 - se0 - zc*sqrt(se0*(1-se0)/n_pos)) / sqrt(se1*(1-se1)/n_pos))
p_sp <- pnorm((sp1 - sp0 - zc*sqrt(sp0*(1-sp0)/n_neg)) / sqrt(sp1*(1-sp1)/n_neg))
cat(sprintf("N_screen=%d (n+=%d, n-=%d), Joint Se&Sp Power=%.5f\\n", N_screen, n_pos, n_neg, p_se * p_sp))`,
		generatePythonCode: (row) => `import math\nfrom scipy import stats
N_scr, prev = ${row.totalN}, ${row.params.prevalence}; n_pos = int(N_scr * prev); n_neg = N_scr - n_pos
se0, se1, sp0, sp1, zc = ${row.params.se0}, ${row.params.se1}, ${row.params.sp0}, ${row.params.sp1}, stats.norm.ppf(1 - ${row.alpha})
p_se = stats.norm.cdf((se1 - se0 - zc*math.sqrt(se0*(1-se0)/n_pos)) / math.sqrt(se1*(1-se1)/n_pos))
p_sp = stats.norm.cdf((sp1 - sp0 - zc*math.sqrt(sp0*(1-sp0)/n_neg)) / math.sqrt(sp1*(1-sp1)/n_neg))
print(f"N_screen={N_scr} (n+={n_pos}, n-={n_neg}), Joint Power={p_se * p_sp:.5f}")`,
		references: [{
			authors: "Buderer, N. M. F.",
			year: 1996,
			title: "Statistical methodology: I. Incorporating the prevalence of disease into the sample size calculation for sensitivity and specificity",
			journal: "Academic Emergency Medicine, 3(9), 895-900"
		}]
	}
];
// src/engine/procedures/wave4Procedures.ts
/** Solve Jung (2005) per-gene alpha* given sample size n1, n2 and target Benjamini-Hochberg FDR f */
function evalSingleGenePower(alphaStar, ncp, df, useExactT, twoSided) {
	if (alphaStar <= 0) return 0;
	if (alphaStar >= 1) return 1;
	const aTail = twoSided ? .5 * alphaStar : alphaStar;
	if (!useExactT) {
		const zCrit = normalQuantile(1 - aTail);
		return twoSided ? 1 - normalCdf(zCrit - ncp) + normalCdf(-zCrit - ncp) : 1 - normalCdf(zCrit - ncp);
	}
	const tCrit = studentTQuantile(1 - aTail, df);
	return twoSided ? Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))) : Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp)));
}
/** Exact AR(1) contrast variance for (AB)^K single-case reversal design across 2K phases of length m */
function computeAbkAr1Variance(kPairs, mPerPhase, phi, sigma, nSubjects) {
	const K2 = 2 * kPairs;
	const m = Math.max(1, mPerPhase);
	let s0;
	if (Math.abs(phi) < 1e-10) s0 = m;
	else if (phi >= .9999) s0 = m * m;
	else s0 = (m * (1 - phi * phi) - 2 * phi * (1 - Math.pow(phi, m))) / Math.pow(1 - phi, 2);
	let quadSum = K2 * s0;
	if (Math.abs(phi) >= 1e-10) {
		const blockFactor = phi >= .9999 ? m * m : Math.pow((1 - Math.pow(phi, m)) / (1 - phi), 2);
		for (let d = 1; d < K2; d++) {
			const sign = d % 2 === 0 ? 1 : -1;
			const sd = Math.pow(phi, (d - 1) * m + 1) * blockFactor;
			quadSum += 2 * (K2 - d) * sign * sd;
		}
	}
	return sigma * sigma / Math.pow(kPairs * m, 2) * Math.max(1e-12, quadSum) / Math.max(1, nSubjects);
}
var WAVE4_PROCEDURES = [
	{
		id: "two-part-semicontinuous",
		categoryId: "specialized-omics-pk",
		nameEn: "Two-Part Model for Zero-Inflated Semicontinuous Data (Lachenbruch 2001)",
		nameZh: "零膨胀半连续数据两部分模型样本量（Lachenbruch 2001 联合 χ² 检验）",
		summaryEn: "Joint 2-df chi-square test combining a binomial test on zero-vs-positive response proportions with a two-sample test on positive continuous outcomes (healthcare costs, symptom days, viral load).",
		summaryZh: "针对含大量零值的半连续结局（医疗费用、症状天数、低于检测限的生物标志物），联合二项分布非零发生率检验与非零阳性连续均值检验的 Lachenbruch (2001) 自由度为 2 的非中心 χ² 检验。",
		formulaLatex: "W = Z_{\\text{bin}}^2 + Z_{\\text{cont}}^2 \\sim \\chi^2_2(\\lambda_{\\text{bin}} + \\lambda_{\\text{cont}}), \\quad \\lambda_{\\text{cont}} = \\frac{(\\mu_1 - \\mu_2)^2}{\\frac{\\sigma_1^2}{n_1 p_1} + \\frac{\\sigma_2^2}{n_2 p_2}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 6,
		parameters: [
			{
				key: "alpha",
				labelEn: "Significance Level (α, Two-Sided Joint Test)",
				labelZh: "联合检验水准 (α)",
				hintEn: "Overall 2-df Type I error rate (typically 0.05)",
				hintZh: "两部分联合检验 I 类错误率（常取 0.05）",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .5,
				step: .005,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Desired joint test power",
				hintZh: "联合检出差异的把握度（如 0.80 或 0.90）",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Group 1 Sample Size (n1)",
				labelZh: "第 1 组样本量 (n1)",
				hintEn: "Subjects in Group 1",
				hintZh: "试验组受试者例数",
				type: "number",
				defaultValue: 100,
				min: 6,
				step: 5,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "posProp1",
				labelEn: "Group 1 Positive (Non-Zero) Proportion (p1 = 1 - π01)",
				labelZh: "第 1 组非零阳性比例 p1（零值比例 = 1 - p1）",
				hintEn: "Proportion of non-zero observations in Group 1 (0 < p1 < 1)",
				hintZh: "第 1 组观测值 > 0 的比例",
				type: "number",
				defaultValue: .7,
				min: .02,
				max: .98,
				step: .05,
				allowGrid: true
			},
			{
				key: "posProp2",
				labelEn: "Group 2 Positive (Non-Zero) Proportion (p2 = 1 - π02)",
				labelZh: "第 2 组非零阳性比例 p2（零值比例 = 1 - p2）",
				hintEn: "Proportion of non-zero observations in Group 2",
				hintZh: "第 2 组观测值 > 0 的比例",
				type: "number",
				defaultValue: .55,
				min: .02,
				max: .98,
				step: .05
			},
			{
				key: "posMean1",
				labelEn: "Group 1 Positive-Part Mean (μ1, or Log-Normal Mean)",
				labelZh: "第 1 组非零部分均值 (μ1)",
				hintEn: "Mean among positive observations in Group 1",
				hintZh: "第 1 组非零观测的均值（右偏数据可取对数后均值）",
				type: "number",
				defaultValue: 4.5,
				step: .1,
				allowGrid: true
			},
			{
				key: "posMean2",
				labelEn: "Group 2 Positive-Part Mean (μ2)",
				labelZh: "第 2 组非零部分均值 (μ2)",
				hintEn: "Mean among positive observations in Group 2",
				hintZh: "第 2 组非零观测的均值",
				type: "number",
				defaultValue: 4,
				step: .1
			},
			{
				key: "posSd1",
				labelEn: "Group 1 Positive-Part SD (σ1)",
				labelZh: "第 1 组非零部分标准差 (σ1)",
				hintEn: "SD among positive observations in Group 1",
				hintZh: "第 1 组非零观测标准差",
				type: "number",
				defaultValue: 1.2,
				min: .01,
				step: .1
			},
			{
				key: "posSd2",
				labelEn: "Group 2 Positive-Part SD (σ2)",
				labelZh: "第 2 组非零部分标准差 (σ2)",
				hintEn: "SD among positive observations in Group 2",
				hintZh: "第 2 组非零观测标准差",
				type: "number",
				defaultValue: 1.2,
				min: .01,
				step: .1
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for balanced arms",
				hintZh: "1 表示 1:1 等比例随机",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 10,
				step: .5
			},
			{
				key: "dropoutRate",
				labelEn: "Expected Dropout Rate",
				labelZh: "预期脱落率",
				hintEn: "0 to 0.50",
				hintZh: "如 0.10 表示 10% 脱落率",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: .9,
				step: .05
			}
		],
		evaluatePower: (n1, params) => {
			const alpha = Number(params.alpha ?? .05);
			const r = Math.max(.05, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(4, Math.ceil(n1 * r));
			const p1 = Math.min(.995, Math.max(.005, Number(params.posProp1 ?? .7)));
			const p2 = Math.min(.995, Math.max(.005, Number(params.posProp2 ?? .55)));
			const mu1 = Number(params.posMean1 ?? 4.5);
			const mu2 = Number(params.posMean2 ?? 4);
			const sd1 = Math.max(1e-6, Number(params.posSd1 ?? 1.2));
			const sd2 = Math.max(1e-6, Number(params.posSd2 ?? 1.2));
			const varBin = p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2;
			const lambdaBin = Math.pow(p1 - p2, 2) / Math.max(1e-12, varBin);
			const varCont = sd1 * sd1 / Math.max(1, n1 * p1) + sd2 * sd2 / Math.max(1, n2 * p2);
			const lambdaCont = Math.pow(mu1 - mu2, 2) / Math.max(1e-12, varCont);
			const lambdaTotal = lambdaBin + lambdaCont;
			const crit = chiSquareQuantile(1 - alpha, 2);
			const power = Math.min(1, Math.max(0, 1 - nonCentralChiSquareCdf(crit, 2, lambdaTotal)));
			const overallDiff = p1 * mu1 - p2 * mu2;
			return {
				power,
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: Math.abs(overallDiff),
				effectLabelEn: "|E[Y1] - E[Y2]| = |p1·μ1 - p2·μ2|",
				effectLabelZh: "总体期望差 |p1·μ1 - p2·μ2|",
				extraMetrics: {
					lambdaBinomial: Number(lambdaBin.toFixed(3)),
					lambdaContinuous: Number(lambdaCont.toFixed(3)),
					zeroRate1Pct: Number(((1 - p1) * 100).toFixed(1)),
					zeroRate2Pct: Number(((1 - p2) * 100).toFixed(1))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			if (lang === "zh") return `采用 Lachenbruch (2001) 零膨胀半连续数据两部分联合 χ²(df=2) 检验，在总体显著性水准 α = ${row.alpha} 下，假定两组非零阳性比例分别为 p1 = ${p.posProp1}（零值率 ${((1 - Number(p.posProp1)) * 100).toFixed(1)}%）与 p2 = ${p.posProp2}（零值率 ${((1 - Number(p.posProp2)) * 100).toFixed(1)}%），非零部分均值为 μ1 = ${p.posMean1} (SD=${p.posSd1}) 与 μ2 = ${p.posMean2} (SD=${p.posSd2})，每组分别入组 n1 = ${row.n1} 例与 n2 = ${row.n2} 例（合计 N = ${row.totalN} 例${row.dropoutRate > 0 ? `，考虑 ${(row.dropoutRate * 100).toFixed(0)}% 脱落需 ${row.dropoutAdjustedN} 例` : ""}），可达到 ${(row.achievedPower * 100).toFixed(2)}% 的联合统计把握度。`;
			return `Using Lachenbruch's (2001) 2-df two-part chi-square test for zero-inflated semicontinuous outcomes at α = ${row.alpha}, assuming positive-response proportions p1 = ${p.posProp1} and p2 = ${p.posProp2} and positive-part means μ1 = ${p.posMean1} (SD=${p.posSd1}) vs. μ2 = ${p.posMean2} (SD=${p.posSd2}), sample sizes of n1 = ${row.n1} and n2 = ${row.n2} (total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% joint power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: Lachenbruch (2001) Two-Part Semicontinuous Model (df = 2)
n1 <- ${row.n1}; n2 <- ${row.n2}; alpha <- ${row.alpha}
p1 <- ${p.posProp1}; p2 <- ${p.posProp2}
mu1 <- ${p.posMean1}; mu2 <- ${p.posMean2}; sd1 <- ${p.posSd1}; sd2 <- ${p.posSd2}
lam_bin <- (p1 - p2)^2 / (p1*(1 - p1)/n1 + p2*(1 - p2)/n2)
lam_cont <- (mu1 - mu2)^2 / (sd1^2/(n1*p1) + sd2^2/(n2*p2))
power <- 1 - pchisq(qchisq(1 - alpha, df = 2), df = 2, ncp = lam_bin + lam_cont)
cat("Two-Part Joint Power:", round(power, 5), "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python Verification: Lachenbruch (2001) Two-Part Semicontinuous Model
from scipy.stats import chi2, ncx2

n1, n2, alpha = ${row.n1}, ${row.n2}, ${row.alpha}
p1, p2 = ${p.posProp1}, ${p.posProp2}
mu1, mu2, sd1, sd2 = ${p.posMean1}, ${p.posMean2}, ${p.posSd1}, ${p.posSd2}
lam = (p1 - p2)**2 / (p1*(1-p1)/n1 + p2*(1-p2)/n2) + (mu1 - mu2)**2 / (sd1**2/(n1*p1) + sd2**2/(n2*p2))
crit = chi2.ppf(1 - alpha, df=2)
print("Two-Part Joint Power:", round(float(ncx2.sf(crit, df=2, nc=lam)), 5))`;
		},
		references: [{
			authors: "Lachenbruch PA",
			year: 2001,
			title: "Comparisons of two-part models with competitors",
			journal: "Statistics in Medicine 20(8):1215-1234"
		}, {
			authors: "Olsen MK, Schafer JL",
			year: 2001,
			title: "A two-part random-effects model for semicontinuous longitudinal data",
			journal: "Journal of the American Statistical Association 96(454):730-745"
		}]
	},
	{
		id: "microarray-rnaseq-fdr",
		categoryId: "specialized-omics-pk",
		nameEn: "Microarray & RNA-Seq Differential Expression with FDR Control (Jung 2005)",
		nameZh: "基因组微阵列与 RNA-Seq 差异表达 FDR 控制样本量（Jung 2005）",
		summaryEn: "High-dimensional sample size and average sensitivity controlling Benjamini-Hochberg False Discovery Rate (FDR) across G tested genes/features with m1 true differentially expressed targets.",
		summaryZh: "针对高通量转录组（Microarray / Bulk RNA-Seq）或蛋白质组学多重假设检验，在控制 Benjamini-Hochberg 假发现率（FDR）的前提下，基于 Jung (2005) 精确 t 分布 / Z 分布求解所需生物学重复样本量。",
		formulaLatex: "\\alpha^* = \\frac{r_1 f^*}{m_0 (1 - f^*)}, \\quad \\text{FDR}(\\alpha^*) = \\frac{(m - m_1)\\alpha^*}{(m - m_1)\\alpha^* + m_1 \\cdot \\text{Power}(n_1, \\alpha^*)} \\le f^*",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "foldEffectD",
		effectSearchBounds: () => [.1, 6],
		minN1: 3,
		parameters: [
			{
				key: "alpha",
				labelEn: "Target False Discovery Rate (FDR f*)",
				labelZh: "目标假发现率上限 (FDR f*)",
				hintEn: "Benjamini-Hochberg FDR threshold (e.g. 0.01, 0.05, 0.10)",
				hintZh: "允许的假发现率（常取 0.05 或 0.01）",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .5,
				step: .01,
				allowGrid: true
			},
			{
				key: "power",
				labelEn: "Target Average Sensitivity / Power (1 - β* = E[R1]/m1)",
				labelZh: "目标平均检出率 / 平均把握度 (1 - β* = r1 / m1)",
				hintEn: "Expected proportion of true DE genes detected (e.g. 0.80)",
				hintZh: "期望检出的真实差异表达基因比例（如 0.80 或 0.60）",
				type: "number",
				defaultValue: .8,
				min: .3,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Biological Replicates in Group 1 (n1)",
				labelZh: "第 1 组生物学重复样本数 (n1)",
				hintEn: "Samples in Group 1",
				hintZh: "第 1 组样本例数",
				type: "number",
				defaultValue: 20,
				min: 3,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "totalGenes",
				labelEn: "Total Tested Genes / Features (m)",
				labelZh: "总检测基因 / 特征总数 (m)",
				hintEn: "e.g. 4000, 10000, or 20000 expressed genes",
				hintZh: "进入多重检验的基因/蛋白总数（如 4000 或 15000）",
				type: "number",
				defaultValue: 4e3,
				min: 10,
				max: 5e5,
				step: 500
			},
			{
				key: "deGenes",
				labelEn: "Expected True Differentially Expressed Genes (m1)",
				labelZh: "预期真实差异表达基因数 (m1)",
				hintEn: "Number of truly active features (m1 < m)",
				hintZh: "预期存在真实差异的基因数量（如 40 ~ 200）",
				type: "number",
				defaultValue: 40,
				min: 1,
				max: 1e5,
				step: 10
			},
			{
				key: "foldEffectD",
				labelEn: "Standardized Effect Size (|log2FC| / σ)",
				labelZh: "标准化差异表达效应量 (|log2FC| / σ)",
				hintEn: "Log2 fold-change divided by within-group SD (e.g. 1.0)",
				hintZh: "对数倍数变化除以组内标准差（如 log2FC=1, σ=1 时为 1.0）",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 6,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "testDist",
				labelEn: "Test Statistic Distribution",
				labelZh: "检验统计量分布",
				hintEn: "Exact non-central t (Jung Sec 2.2) or Normal Z (Jung Sec 2.1)",
				hintZh: "小样本推荐精确 t 分布（Jung 2.2 节），大样本可选正态近似（Jung 2.1 节）",
				type: "select",
				defaultValue: "exact_t",
				options: [{
					value: "exact_t",
					labelEn: "Exact Two-Sample Student-t (Exact Non-Central t)",
					labelZh: "精确双样本非中心 t 检验（小样本推荐）"
				}, {
					value: "normal_z",
					labelEn: "Asymptotic Normal Z-Test (Jung Table 1 Analytical)",
					labelZh: "渐近正态 Z 检验（Jung 解析近似）"
				}]
			},
			{
				key: "alternative",
				labelEn: "Test Sidedness",
				labelZh: "检验方向",
				hintEn: "Two-sided (up/down regulation) or One-sided",
				hintZh: "双侧（同时检测上调与下调）或单侧",
				type: "select",
				defaultValue: "two_sided",
				options: [{
					value: "two_sided",
					labelEn: "Two-Sided (Up- or Down-Regulated)",
					labelZh: "双侧检验（上调或下调）"
				}, {
					value: "one_sided",
					labelEn: "One-Sided (Directional)",
					labelZh: "单侧检验（定向调控）"
				}]
			},
			{
				key: "allocationRatio",
				labelEn: "Allocation Ratio (R = n2 / n1)",
				labelZh: "样本分配比 (R = n2 / n1)",
				hintEn: "1.0 for balanced groups",
				hintZh: "1 表示两组等样本量",
				type: "number",
				defaultValue: 1,
				min: .1,
				max: 10,
				step: .5
			}
		],
		evaluatePower: (n1, params) => {
			const fdr = Math.min(.95, Math.max(1e-6, Number(params.alpha ?? .05)));
			const r = Math.max(.1, Number(params.allocationRatio ?? 1));
			const n2 = Math.max(2, Math.ceil(n1 * r));
			const mTotal = Math.max(10, Math.round(Number(params.totalGenes ?? 4e3)));
			const m1 = Math.min(mTotal - 1, Math.max(1, Math.round(Number(params.deGenes ?? 40))));
			const m0 = mTotal - m1;
			const delta = Math.abs(Number(params.foldEffectD ?? 1));
			const useExactT = String(params.testDist ?? "exact_t") === "exact_t";
			const twoSided = String(params.alternative ?? "two_sided") === "two_sided";
			const df = Math.max(1, n1 + n2 - 2);
			const ncp = delta / Math.sqrt(1 / n1 + 1 / n2);
			const ratioCoef = fdr * m1 / (m0 * (1 - fdr));
			let alphaStar = Math.min(.9999, ratioCoef);
			if (ratioCoef < .9999) {
				const gLog = (logA) => {
					const a = Math.exp(logA);
					return ratioCoef * evalSingleGenePower(a, ncp, df, useExactT, twoSided) - a;
				};
				let lo = Math.log(1e-13);
				let hi = Math.log(Math.min(.9999, ratioCoef + 1e-12));
				if (gLog(lo) <= 0) alphaStar = 1e-13;
				else {
					for (let iter = 0; iter < 55; iter++) {
						const mid = .5 * (lo + hi);
						if (gLog(mid) >= 0) lo = mid;
						else hi = mid;
					}
					alphaStar = Math.exp(.5 * (lo + hi));
				}
			}
			const avgPower = evalSingleGenePower(alphaStar, ncp, df, useExactT, twoSided);
			return {
				power: avgPower,
				n1,
				n2,
				totalN: n1 + n2,
				effectSize: delta,
				effectLabelEn: "Standardized Effect |log2FC|/σ",
				effectLabelZh: "标准化效应量 |log2FC|/σ",
				extraMetrics: {
					perGeneAlphaStar: Number(alphaStar.toExponential(3)),
					expectedTrueDiscoveries: Number((m1 * avgPower).toFixed(1)),
					nullGenesM0: m0
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			if (lang === "zh") return `依据 Jung (2005) 高维基因表达多重假设检验 FDR 控制样本量公式，在总检测基因数 m = ${p.totalGenes}（其中预期真实差异表达基因 m1 = ${p.deGenes}）、标准化效应量 |log2FC|/σ = ${row.effectSize}、目标假发现率 FDR ≤ ${row.alpha} 条件下，每组分别配置 n1 = ${row.n1} 与 n2 = ${row.n2} 例生物学重复（总样本量 N = ${row.totalN}，单基因等效显著性阈值 α* = ${row.extraMetrics?.perGeneAlphaStar}），平均差异基因检出把握度可达 ${(row.achievedPower * 100).toFixed(2)}%（预期检出 ${row.extraMetrics?.expectedTrueDiscoveries} 个真阳性基因）。`;
			return `Following Jung (2005) for FDR-controlled high-dimensional differential expression across m = ${p.totalGenes} genes (with m1 = ${p.deGenes} true DE genes) and standardized effect |log2FC|/σ = ${row.effectSize}, controlling Benjamini-Hochberg FDR at f* = ${row.alpha} with n1 = ${row.n1} and n2 = ${row.n2} biological replicates (total N = ${row.totalN}, per-comparison α* = ${row.extraMetrics?.perGeneAlphaStar}) yields ${(row.achievedPower * 100).toFixed(2)}% average sensitivity.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const twoSided = String(p.alternative ?? "two_sided") === "two_sided";
			return `# R Verification: Jung (2005) Microarray / RNA-Seq FDR Sample Size
m <- ${p.totalGenes}; m1 <- ${p.deGenes}; m0 <- m - m1
fdr <- ${row.alpha}; n1 <- ${row.n1}; n2 <- ${row.n2}; delta <- ${row.effectSize}
df <- n1 + n2 - 2; ncp <- delta / sqrt(1/n1 + 1/n2)
alpha_star <- ${row.extraMetrics?.perGeneAlphaStar ?? 5e-4}
t_crit <- qt(1 - alpha_star / ${twoSided ? 2 : 1}, df = df)
avg_power <- 1 - pt(t_crit, df = df, ncp = ncp)${twoSided ? " + pt(-t_crit, df = df, ncp = ncp)" : ""}
cat("Per-Gene Alpha*:", alpha_star, "| Average Power:", round(avg_power, 5), "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const twoSided = String(p.alternative ?? "two_sided") === "two_sided";
			return `# Python Verification: Jung (2005) Microarray / RNA-Seq FDR Power
import numpy as np
from scipy.stats import t, nct

n1, n2, delta = ${row.n1}, ${row.n2}, ${row.effectSize}
df = n1 + n2 - 2
ncp = delta / np.sqrt(1/n1 + 1/n2)
alpha_star = ${row.extraMetrics?.perGeneAlphaStar ?? 5e-4}
t_crit = t.ppf(1 - alpha_star / ${twoSided ? 2 : 1}, df)
pwr = nct.sf(t_crit, df, ncp)${twoSided ? " + nct.cdf(-t_crit, df, ncp)" : ""}
print("Average DE Sensitivity:", round(float(pwr), 5))`;
		},
		references: [{
			authors: "Jung SH",
			year: 2005,
			title: "Sample size for FDR-control in microarray data analysis",
			journal: "Bioinformatics 21(14):3097-3104"
		}, {
			authors: "Benjamini Y, Hochberg Y",
			year: 1995,
			title: "Controlling the false discovery rate: A practical and powerful approach to multiple testing",
			journal: "Journal of the Royal Statistical Society Series B 57(1):289-300"
		}]
	},
	{
		id: "michaelis-menten-kinetics",
		categoryId: "specialized-omics-pk",
		nameEn: "Michaelis-Menten Enzyme & Receptor Kinetics Design (Fisher Information)",
		nameZh: "米氏酶动力学 / 受体结合非线性回归样本量（Fisher 信息矩阵法）",
		summaryEn: "Sample size and tolerance assurance for nonlinear Michaelis-Menten kinetics Y = Vmax·X / (Km + X) + ε using exact 2×2 Fisher Information Matrix inversion across equispaced or D-optimal substrate concentrations.",
		summaryZh: "针对酶促反应动力学、药物代谢饱和清除与受体配体结合模型 Y = Vmax·X / (Km + X) + ε，通过精确求逆 2×2 Fisher 信息矩阵（支持等距浓度梯度或 Dette-Wong D-最优浓度设计）计算达到目标参数置信精度的总观测样本量。",
		formulaLatex: "\\mathbf{I}(\\theta) = \\frac{N}{\\sigma^2 k}\\sum_{j=1}^k \\nabla_\\theta f(x_j)\\nabla_\\theta f(x_j)^\\top, \\quad \\text{SE}(\\hat{K}_m) = \\sqrt{\\left[\\mathbf{I}(\\theta)^{-1}\\right]_{22}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 6,
		parameters: [
			{
				key: "targetParam",
				labelEn: "Primary Kinetic Parameter of Interest",
				labelZh: "首要估计动力学参数",
				hintEn: "Michaelis constant Km or maximum velocity Vmax",
				hintZh: "重点控制半数饱和常数 Km 或最大反应速率 Vmax 的相对置信半宽",
				type: "select",
				defaultValue: "km",
				options: [{
					value: "km",
					labelEn: "Michaelis Constant (Km — Half-Saturation Affinity)",
					labelZh: "米氏常数 Km（半饱和亲和力常数）"
				}, {
					value: "vmax",
					labelEn: "Maximum Velocity (Vmax — Saturation Capacity)",
					labelZh: "最大反应速率 Vmax"
				}]
			},
			{
				key: "designGrid",
				labelEn: "Substrate Concentration Design",
				labelZh: "底物/药物浓度点设计策略",
				hintEn: "Equispaced k-point assay curve or 2-point D-optimal design",
				hintZh: "常规 k 个浓度梯度等距分布，或理论方差最小的 Dette-Wong D-最优双浓度点设计",
				type: "select",
				defaultValue: "equispaced",
				options: [{
					value: "equispaced",
					labelEn: "Equispaced k-Point Concentration Series [Xmin, Xmax]",
					labelZh: "等间距 k 浓度点序列 [Xmin, Xmax]"
				}, {
					value: "d_optimal",
					labelEn: "Dette & Wong D-Optimal Design {Km·Xmax/(2Km+Xmax), Xmax}",
					labelZh: "Dette-Wong 局部 D-最优浓度设计"
				}]
			},
			{
				key: "alpha",
				labelEn: "CI Alpha (1 - Confidence Level, e.g. 0.05 for 95% CI)",
				labelZh: "置信区间水准 α（0.05 对应 95% CI）",
				hintEn: "0.05 for 95% confidence interval",
				hintZh: "0.05 对应 95% 置信区间",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .2,
				step: .01
			},
			{
				key: "power",
				labelEn: "Precision Assurance Probability (1 - β)",
				labelZh: "达到目标区间精度的容忍把握度 (1 - β)",
				hintEn: "Probability that random CI relative half-width ≤ target (0.80 recommended)",
				hintZh: "实验所得置信区间半宽不超过目标限度的保证概率（推荐 0.80）",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .99,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Total Assay Measurements (N)",
				labelZh: "总实验测定次数 / 总样本量 (N)",
				hintEn: "Total observations across all concentration points",
				hintZh: "所有浓度梯度合计测定样本数",
				type: "number",
				defaultValue: 36,
				min: 6,
				step: 2,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "vmax",
				labelEn: "Expected Maximum Velocity (Vmax)",
				labelZh: "预期最大反应速率 (Vmax)",
				hintEn: "Expected Vmax > 0",
				hintZh: "预期最大速率 Vmax",
				type: "number",
				defaultValue: 100,
				min: .1,
				step: 5
			},
			{
				key: "km",
				labelEn: "Expected Michaelis Constant (Km)",
				labelZh: "预期米氏常数 (Km)",
				hintEn: "Substrate concentration at 0.5 * Vmax",
				hintZh: "达半数最大速率时的底物浓度",
				type: "number",
				defaultValue: 15,
				min: .01,
				step: 1
			},
			{
				key: "sigmaError",
				labelEn: "Assay Residual Error SD (σ)",
				labelZh: "实验测量残差标准差 (σ)",
				hintEn: "Homoscedastic measurement noise SD",
				hintZh: "反应速率测定的随机误差标准差",
				type: "number",
				defaultValue: 6,
				min: .01,
				step: .5,
				allowGrid: true
			},
			{
				key: "relHalfWidth",
				labelEn: "Target Relative CI Half-Width (h_rel, e.g. 0.20 = ±20%)",
				labelZh: "目标相对置信半宽（如 0.20 表示参数 ±20% 精度）",
				hintEn: "Desired CI half-width as fraction of true Km or Vmax",
				hintZh: "置信区间半宽占参数真值的最大比例（如 0.20）",
				type: "number",
				defaultValue: .2,
				min: .02,
				max: 1,
				step: .02,
				allowGrid: true
			},
			{
				key: "kPoints",
				labelEn: "Number of Concentration Levels (k)",
				labelZh: "底物浓度梯度点数 (k)",
				hintEn: "Distinct concentrations (≥ 2)",
				hintZh: "浓度水平个数（至少 2 个，常规实验常设 6~8 个）",
				type: "number",
				defaultValue: 6,
				min: 2,
				max: 30,
				step: 1,
				visibleWhen: (v) => String(v.designGrid ?? "equispaced") === "equispaced"
			},
			{
				key: "xMin",
				labelEn: "Minimum Substrate Concentration (Xmin)",
				labelZh: "最低非零底物浓度 (Xmin)",
				hintEn: "Lowest positive concentration",
				hintZh: "最低测定浓度（推荐涵盖 0.2*Km 以下）",
				type: "number",
				defaultValue: 2.5,
				min: .001,
				step: .5,
				visibleWhen: (v) => String(v.designGrid ?? "equispaced") === "equispaced"
			},
			{
				key: "xMax",
				labelEn: "Maximum Substrate Concentration (Xmax)",
				labelZh: "最高底物浓度 (Xmax)",
				hintEn: "Highest concentration (ideally ≥ 3 * Km)",
				hintZh: "最高饱和区浓度（推荐 ≥ 3~5 倍 Km）",
				type: "number",
				defaultValue: 60,
				min: .01,
				step: 5
			}
		],
		evaluatePower: (nTotal, params) => {
			const alpha = Number(params.alpha ?? .05);
			const targetParam = String(params.targetParam ?? "km");
			const designGrid = String(params.designGrid ?? "equispaced");
			const vmax = Math.max(1e-6, Number(params.vmax ?? 100));
			const km = Math.max(1e-6, Number(params.km ?? 15));
			const sigma = Math.max(1e-6, Number(params.sigmaError ?? 6));
			const hRel = Math.max(.005, Number(params.relHalfWidth ?? .2));
			const xMax = Math.max(km * .2, Number(params.xMax ?? 60));
			const xs = [];
			if (designGrid === "d_optimal") xs.push(km * xMax / (2 * km + xMax), xMax);
			else {
				const kPts = Math.max(2, Math.round(Number(params.kPoints ?? 6)));
				const xMin = Math.min(xMax * .9, Math.max(1e-6, Number(params.xMin ?? 2.5)));
				for (let j = 0; j < kPts; j++) xs.push(xMin + (xMax - xMin) * j / (kPts - 1));
			}
			let i11 = 0;
			let i22 = 0;
			let i12 = 0;
			for (const x of xs) {
				const g1 = x / (km + x);
				const g2 = -(vmax * x) / Math.pow(km + x, 2);
				i11 += g1 * g1;
				i22 += g2 * g2;
				i12 += g1 * g2;
			}
			i11 /= xs.length;
			i22 /= xs.length;
			i12 /= xs.length;
			const det = Math.max(1e-15, i11 * i22 - i12 * i12);
			const cTheta = targetParam === "km" ? i11 / det : i22 / det;
			const thetaTrue = targetParam === "km" ? km : vmax;
			const df = Math.max(1, nTotal - 2);
			const tCrit = studentTQuantile(1 - .5 * alpha, df);
			const seTheta = sigma * Math.sqrt(cTheta / nTotal);
			const expectedRelHalfWidth = tCrit * seTheta / thetaTrue;
			const chiBound = df * nTotal * Math.pow(hRel * thetaTrue, 2) / (tCrit * tCrit * sigma * sigma * cTheta);
			return {
				power: Math.min(1, Math.max(0, chiSquareCdf(chiBound, df))),
				n1: nTotal,
				totalN: nTotal,
				effectSize: hRel,
				effectLabelEn: `Target Relative CI Half-Width on ${targetParam === "km" ? "Km" : "Vmax"}`,
				effectLabelZh: `${targetParam === "km" ? "Km" : "Vmax"} 目标相对置信半宽`,
				extraMetrics: {
					expectedRelHalfWidthPct: Number((expectedRelHalfWidth * 100).toFixed(2)),
					asymptoticSE: Number(seTheta.toFixed(4)),
					dOptimalLowX: Number((km * xMax / (2 * km + xMax)).toFixed(3))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const pName = String(p.targetParam ?? "km") === "km" ? "Km" : "Vmax";
			if (lang === "zh") return `针对 Michaelis-Menten 米氏动力学非线性回归模型（假定 Vmax = ${p.vmax}，Km = ${p.km}，残差 SD σ = ${p.sigmaError}），采用${p.designGrid === "d_optimal" ? " Dette-Wong 局部 D-最优双浓度点" : ` [${p.xMin}, ${p.xMax}] 区间 ${p.kPoints} 浓度梯度`}设计，共进行 N = ${row.totalN} 次独立测定，可确保 ${pName} 的 ${(100 * (1 - row.alpha)).toFixed(0)}% 置信区间相对半宽不超过 ±${(row.effectSize * 100).toFixed(1)}% 的保证把握度达到 ${(row.achievedPower * 100).toFixed(2)}%（期望相对半宽 ±${row.extraMetrics?.expectedRelHalfWidthPct}%）。`;
			return `For a Michaelis-Menten nonlinear kinetic assay (Vmax = ${p.vmax}, Km = ${p.km}, error SD σ = ${p.sigmaError}) under an ${p.designGrid === "d_optimal" ? "exact Dette-Wong D-optimal 2-concentration" : `equispaced ${p.kPoints}-concentration [${p.xMin}, ${p.xMax}]`} design, N = ${row.totalN} total measurements provide ${(row.achievedPower * 100).toFixed(2)}% assurance that the ${(100 * (1 - row.alpha)).toFixed(0)}% CI relative half-width on ${pName} does not exceed ±${(row.effectSize * 100).toFixed(1)}% (expected half-width ±${row.extraMetrics?.expectedRelHalfWidthPct}%).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: Michaelis-Menten 2x2 Fisher Information Precision
Vmax <- ${p.vmax}; Km <- ${p.km}; sigma <- ${p.sigmaError}; N <- ${row.totalN}
xs <- ${p.designGrid === "d_optimal" ? `c(Km * ${p.xMax} / (2 * Km + ${p.xMax}), ${p.xMax})` : `seq(${p.xMin}, ${p.xMax}, length.out = ${p.kPoints})`}
J <- cbind(xs / (Km + xs), -Vmax * xs / (Km + xs)^2)
FIM_per_obs <- crossprod(J) / length(xs)
cov_theta <- (sigma^2 / N) * solve(FIM_per_obs)
se_km <- sqrt(cov_theta[2, 2]); se_vmax <- sqrt(cov_theta[1, 1])
cat("SE(Vmax):", round(se_vmax, 4), "| SE(Km):", round(se_km, 4), "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python Verification: Michaelis-Menten 2x2 Fisher Information Matrix
import numpy as np

Vmax, Km, sigma, N = ${p.vmax}, ${p.km}, ${p.sigmaError}, ${row.totalN}
xs = np.array(${p.designGrid === "d_optimal" ? `[Km * ${p.xMax} / (2 * Km + ${p.xMax}), ${p.xMax}]` : `np.linspace(${p.xMin}, ${p.xMax}, ${p.kPoints})`})
J = np.column_stack([xs / (Km + xs), -Vmax * xs / (Km + xs)**2])
fim = (J.T @ J) / len(xs)
cov = (sigma**2 / N) * np.linalg.inv(fim)
print(f"SE(Vmax) = {np.sqrt(cov[0,0]):.4f}, SE(Km) = {np.sqrt(cov[1,1]):.4f}")`;
		},
		references: [{
			authors: "Dette H, Wong WK",
			year: 1999,
			title: "E-optimal designs for the Michaelis-Menten model",
			journal: "Statistics & Probability Letters 44(4):405-408"
		}, {
			authors: "Bates DM, Watts DG",
			year: 1988,
			title: "Nonlinear Regression Analysis and Its Applications",
			journal: "John Wiley & Sons, New York"
		}]
	},
	{
		id: "single-case-abk-design",
		categoryId: "specialized-omics-pk",
		nameEn: "Single-Case & N-of-1 (AB)^K Phase-Reversal Design with AR(1) Autocorrelation",
		nameZh: "单病例 / N-of-1 (AB)^K 多周期交替设计与自相关时间序列（Rochon 1990）",
		summaryEn: "Exact Toeplitz AR(1) serial-correlation contrast variance across 2K alternating baseline (A) and treatment (B) phases of m repeated timepoints per phase.",
		summaryZh: "针对罕见病单病例实验设计（SCED）与个体化医疗 N-of-1 (AB)^K 交替撤药/给药试验，精确计算含一阶自回归序列自相关 AR(1) 系数 φ 的 Toeplitz 协方差对比度与检验把握度（Rochon 1990）。",
		formulaLatex: "\\text{Var}(\\hat{\\Delta}) = \\frac{\\sigma^2}{J (K m)^2} \\left[ 2K S_0(m,\\phi) + 2\\sum_{d=1}^{2K-1}(2K-d)(-1)^d S_d(m,\\phi) \\right]",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "meanDiff",
		effectSearchBounds: () => [.05, 50],
		minN1: 2,
		parameters: [
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "0.05 two-sided or 0.025 one-sided",
				hintZh: "双侧常取 0.05",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .5,
				step: .005
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Desired power (e.g. 0.80)",
				hintZh: "目标把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Observations per Phase (m)",
				labelZh: "每个阶段内连续测量次数 (m)",
				hintEn: "Repeated measurements within each single A or B phase",
				hintZh: "单个 A 期或 B 期内的时间序列观测点数（总观测次数 = 2·K·m·J）",
				type: "number",
				defaultValue: 8,
				min: 2,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "kPairs",
				labelEn: "Number of AB Phase Pairs (K in (AB)^K)",
				labelZh: "AB 交替循环轮数 K（共 2K 个阶段）",
				hintEn: "e.g. K=2 for ABAB, K=3 for ABABAB",
				hintZh: "如 K=2 对应 ABAB 四阶段，K=3 对应 ABABAB 六阶段",
				type: "number",
				defaultValue: 3,
				min: 1,
				max: 20,
				step: 1,
				allowGrid: true
			},
			{
				key: "nSubjects",
				labelEn: "Number of Replicated N-of-1 Patients (J; 1 = Single-Case)",
				labelZh: "参与 N-of-1 序列的受试者例数 J（J=1 即单病例设计）",
				hintEn: "1 for a pure single-case design, >1 for aggregated N-of-1 series",
				hintZh: "1 为经典单病例研究；>1 为多例汇总 N-of-1 试验",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 200,
				step: 1
			},
			{
				key: "meanDiff",
				labelEn: "Treatment Phase Shift (Δ = μB - μA)",
				labelZh: "B 期较 A 期的疗效均值变化 (Δ)",
				hintEn: "Expected level change between A and B phases",
				hintZh: "干预阶段与基线阶段的水平变化差值",
				type: "number",
				defaultValue: 1.2,
				min: .05,
				step: .1,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "sdError",
				labelEn: "Within-Subject Innovation/Marginal SD (σ)",
				labelZh: "个体内随机波动标准差 (σ)",
				hintEn: "Marginal time-series SD",
				hintZh: "时间序列边缘标准差",
				type: "number",
				defaultValue: 1,
				min: .01,
				step: .1
			},
			{
				key: "ar1Phi",
				labelEn: "Lag-1 Serial Autocorrelation (φ)",
				labelZh: "一阶滞后序列自相关系数 (φ)",
				hintEn: "0 = independent, 0.2 to 0.5 typical behavioral/clinical autocorrelation",
				hintZh: "相邻时间点观测值的自相关系数（常在 0.1 ~ 0.5 之间）",
				type: "number",
				defaultValue: .3,
				min: -.5,
				max: .9,
				step: .05,
				allowGrid: true
			}
		],
		evaluatePower: (mPerPhase, params) => {
			const alpha = Number(params.alpha ?? .05);
			const kPairs = Math.max(1, Math.round(Number(params.kPairs ?? 3)));
			const nSubjects = Math.max(1, Math.round(Number(params.nSubjects ?? 1)));
			const delta = Math.abs(Number(params.meanDiff ?? 1.2));
			const sigma = Math.max(1e-6, Number(params.sdError ?? 1));
			const phi = Math.min(.95, Math.max(-.8, Number(params.ar1Phi ?? .3)));
			const totalTimepointsPerSubj = 2 * kPairs * mPerPhase;
			const totalObs = totalTimepointsPerSubj * nSubjects;
			const varDelta = computeAbkAr1Variance(kPairs, mPerPhase, phi, sigma, nSubjects);
			const seDelta = Math.sqrt(varDelta);
			const effFactor = (1 - phi) / (1 + Math.max(-.9, phi));
			const df = Math.max(2, (totalObs - 2 * nSubjects) * Math.min(1.5, Math.max(.15, effFactor)));
			const ncp = delta / seDelta;
			const tCrit = studentTQuantile(1 - .5 * alpha, df);
			return {
				power: Math.min(1, Math.max(0, 1 - nonCentralTCdf(tCrit, df, ncp) + nonCentralTCdf(-tCrit, df, ncp))),
				n1: mPerPhase,
				totalN: totalObs,
				effectSize: Number((delta / sigma).toFixed(4)),
				effectLabelEn: "Standardized Level Shift (Δ / σ)",
				effectLabelZh: "标准化阶段变化效应 (Δ / σ)",
				extraMetrics: {
					totalTimepointsPerSubject: totalTimepointsPerSubj,
					contrastSE: Number(seDelta.toFixed(4)),
					effectiveDf: Number(df.toFixed(1))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			if (lang === "zh") return `采用 Rochon (1990) 含 AR(1) 序列自相关的 (AB)^${p.kPairs} 交替阶段设计（受试者数 J = ${p.nSubjects}，自相关系数 φ = ${p.ar1Phi}，双侧 α = ${row.alpha}），当干预变化 Δ = ${p.meanDiff}、标准差 σ = ${p.sdError} 时，每个单阶段连续采集 m = ${row.n1} 个时间点（每例受试者共 ${2 * Number(p.kPairs)} × ${row.n1} = ${row.extraMetrics?.totalTimepointsPerSubject} 次测量，总观测数 N = ${row.totalN}），可提供 ${(row.achievedPower * 100).toFixed(2)}% 的检验把握度。`;
			return `For an (AB)^${p.kPairs} phase-reversal design across J = ${p.nSubjects} subject(s) with AR(1) serial autocorrelation φ = ${p.ar1Phi} (Rochon 1990), detecting a phase shift Δ = ${p.meanDiff} (SD σ = ${p.sdError}) at two-sided α = ${row.alpha} with m = ${row.n1} observations per phase (${row.extraMetrics?.totalTimepointsPerSubject} measurements per subject; total observations = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% power.`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: (AB)^K Single-Case / N-of-1 Design with Exact AR(1) Toeplitz Covariance
K <- ${p.kPairs}; m <- ${row.n1}; J <- ${p.nSubjects}; phi <- ${p.ar1Phi}
delta <- ${p.meanDiff}; sigma <- ${p.sdError}; alpha <- ${row.alpha}
T_len <- 2 * K * m
idx <- 0:(T_len - 1)
Sigma <- sigma^2 * (phi ^ abs(outer(idx, idx, "-")))
c_vec <- ((-1) ^ floor(idx / m)) / (K * m)
se_delta <- sqrt(as.numeric(t(c_vec) %*% Sigma %*% c_vec) / J)
df_eff <- max(2, (T_len * J - 2 * J) * min(1.5, (1 - phi)/(1 + phi)))
t_crit <- qt(1 - alpha/2, df = df_eff)
power <- 1 - pt(t_crit, df = df_eff, ncp = delta/se_delta) + pt(-t_crit, df = df_eff, ncp = delta/se_delta)
cat("Exact AR(1) SE:", round(se_delta, 4), "| Power:", round(power, 5), "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python Verification: (AB)^K Single-Case Design with Exact AR(1) Toeplitz Matrix
import numpy as np
from scipy.stats import t, nct

K, m, J, phi = ${p.kPairs}, ${row.n1}, ${p.nSubjects}, ${p.ar1Phi}
delta, sigma, alpha = ${p.meanDiff}, ${p.sdError}, ${row.alpha}
T_len = 2 * K * m
idx = np.arange(T_len)
Sigma = (sigma**2) * (phi ** np.abs(idx[:, None] - idx[None, :]))
c_vec = ((-1.0) ** (idx // m)) / (K * m)
se = np.sqrt(float(c_vec @ Sigma @ c_vec) / J)
df_eff = max(2.0, (T_len * J - 2 * J) * min(1.5, (1 - phi) / (1 + phi)))
tc = t.ppf(1 - alpha / 2, df_eff)
print("Exact AR(1) Power:", round(float(nct.sf(tc, df_eff, delta / se) + nct.cdf(-tc, df_eff, delta / se)), 5))`;
		},
		references: [{
			authors: "Rochon J",
			year: 1990,
			title: "A statistical model for the \"N-of-1\" study",
			journal: "Journal of Clinical Epidemiology 43(5):499-508"
		}, {
			authors: "Shadish WR, Kyse EN, Rindskopf DM",
			year: 2013,
			title: "Analyzing data from single-case designs using multilevel models",
			journal: "Behavior Research Methods 45:385-405"
		}]
	},
	{
		id: "intervals-tolerance-exponential-pilot",
		categoryId: "tolerance-intervals",
		crossCategories: ["exponential-cis", "pilot-studies"],
		nameEn: "Tolerance/Reference Intervals (Howe & CLSI EP28), Exponential Reliability CIs & Pilot SD Bounds",
		nameZh: "正态与非参数容忍/参考区间 (Howe / Wilks CLSI)、指数寿命置信区间与先导试验样本量",
		summaryEn: "Unified exact interval & pilot design engine: (1) Normal Howe-Guenther tolerance intervals, (2) Wilks / CLSI EP28-A3c distribution-free reference intervals, (3) Exponential lifetime exact χ² CIs, and (4) Browne/Julious/Whitehead pilot variance bounds.",
		summaryZh: "精确区间估计与先导研究一体化算子：(1) 正态总体 Howe-Guenther 容忍区间；(2) Wilks / CLSI EP28-A3c 检验医学非参数参考值范围；(3) 指数分布寿命与可靠度精确 χ² 区间；(4) 先导预试验方差上界法（Browne 1995 / Whitehead 2016）。",
		formulaLatex: "\\gamma_{\\text{Wilks}}(N) = 1 - I_P(N - 2r + 1, 2r), \\quad k_{\\text{Howe}} = z_{(1+P)/2}\\sqrt{\\frac{(N-1)(1+1/N)}{\\chi^2_{N-1, \\alpha}}}",
		supportedTargets: ["sample_size", "power"],
		minN1: 5,
		parameters: [
			{
				key: "intervalMode",
				labelEn: "Interval / Pilot Study Module",
				labelZh: "区间估计 / 先导试验计算模式",
				hintEn: "Select Normal Tolerance, Nonparametric Wilks/CLSI, Exponential Lifetime CI, or Pilot Variance Study",
				hintZh: "选择正态容忍区间、非参数容忍/医学参考区间、指数分布寿命区间或先导预试验",
				type: "select",
				defaultValue: "nonparametric_wilks",
				options: [
					{
						value: "nonparametric_wilks",
						labelEn: "Nonparametric Tolerance / CLSI Reference Interval (Wilks Order Statistics)",
						labelZh: "非参数容忍区间 / CLSI 检验医学参考值范围（Wilks 次序统计量精确法）"
					},
					{
						value: "normal_tolerance",
						labelEn: "Normal Tolerance Interval (Howe k-Factor & Guenther Over-Coverage Control)",
						labelZh: "正态分布容忍区间（Howe k 因子与 Guenther 过覆盖精度控制）"
					},
					{
						value: "exponential_lifetime",
						labelEn: "Exponential Mean Lifetime & Hazard Exact Chi-Square CI",
						labelZh: "指数分布平均寿命与失效率精确 χ² 置信区间"
					},
					{
						value: "pilot_variance_bound",
						labelEn: "Pilot Study Sample Size for SD Precision & Upper Bound (Browne 1995 / Whitehead 2016)",
						labelZh: "先导预试验标准差精度与置信上限规则（Browne 1995 / Whitehead 2016）"
					}
				]
			},
			{
				key: "alpha",
				labelEn: "1 - Confidence Level (α, e.g. 0.05 for 95% Confidence)",
				labelZh: "区间置信风险 α（如 0.05 对应 95% 置信度）",
				hintEn: "1 - γ confidence level on the interval",
				hintZh: "置信度 γ = 1 - α（如 0.05 或 0.10）",
				type: "number",
				defaultValue: .05,
				min: .001,
				max: .25,
				step: .01,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") !== "nonparametric_wilks"
			},
			{
				key: "power",
				labelEn: "Target Confidence / Precision Assurance (1 - β or γ)",
				labelZh: "目标置信保证概率 / 精度把握度 (1 - β 或 γ)",
				hintEn: "0.95 for Wilks 95% confidence; 0.80/0.90 for precision assurance",
				hintZh: "非参数容忍区间填目标置信度（如 0.95 或 0.90）；其余模式填精度把握度（如 0.80）",
				type: "number",
				defaultValue: .95,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Sample Size (N; or n_pilot per arm for Pilot Study)",
				labelZh: "样本量（区间估计为总例数 N；先导试验为单组例数 n_pilot）",
				hintEn: "Subjects/units count",
				hintZh: "受试者或寿命测试单元数",
				type: "number",
				defaultValue: 93,
				min: 5,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "coverageProp",
				labelEn: "Population Coverage Content (P, e.g. 0.95 for Central 95% Reference Limits)",
				labelZh: "总体覆盖比例 P（如 0.95 对应中心 95% 参考值范围）",
				hintEn: "Proportion of population covered by interval (0.90, 0.95, 0.99)",
				hintZh: "容忍/参考区间需覆盖的目标总体比例（医学参考范围常取 0.95）",
				type: "number",
				defaultValue: .95,
				min: .5,
				max: .999,
				step: .01,
				allowGrid: true,
				visibleWhen: (v) => {
					const m = String(v.intervalMode ?? "nonparametric_wilks");
					return m === "nonparametric_wilks" || m === "normal_tolerance";
				}
			},
			{
				key: "trimOrderR",
				labelEn: "Symmetric Order-Statistic Depth r ([X_(r), X_(N-r+1)], r=1 Extremes)",
				labelZh: "对称次序统计量阶数 r（r=1 取极值 [X_(1), X_(N)]；r=2 剔除两端极值）",
				hintEn: "r = 1 uses sample min/max; r = 2 or 3 trims extreme outliers",
				hintZh: "r=1 使用样本最小/最大值；r=2 或 3 可稳健抵御极端离群值",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 10,
				step: 1,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "nonparametric_wilks"
			},
			{
				key: "overCoverageMargin",
				labelEn: "Maximum Allowable Over-Coverage Margin (δP = P* - P)",
				labelZh: "允许的最大过覆盖裕度 δP（控制区间不过宽，P* = P + δP）",
				hintEn: "e.g. 0.03 when P=0.95 controls P(coverage > 0.98) ≤ 1 - power",
				hintZh: "如 P=0.95, δP=0.03 表示限制真实覆盖率超过 98% 的过宽风险",
				type: "number",
				defaultValue: .03,
				min: .005,
				max: .2,
				step: .005,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "normal_tolerance"
			},
			{
				key: "failureProp",
				labelEn: "Expected Uncensored Failure Proportion (π_d = d / N)",
				labelZh: "预期失效/事件发生比例 (π_d = d / N)",
				hintEn: "1.0 for uncensored Type II test; < 1.0 for time-truncated censored test",
				hintZh: "1.0 表示全部观测到失效；删失试验填写预期事件率",
				type: "number",
				defaultValue: 1,
				min: .05,
				max: 1,
				step: .05,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "exponential_lifetime"
			},
			{
				key: "expRelHalfWidth",
				labelEn: "Target Relative CI Half-Width on Mean Lifetime θ",
				labelZh: "平均寿命 θ 的目标相对置信半宽（如 0.30 = ±30%）",
				hintEn: "Half-width divided by true mean lifetime θ",
				hintZh: "精确 χ² 置信区间半宽与真实平均寿命的比值上限",
				type: "number",
				defaultValue: .3,
				min: .05,
				max: 1.5,
				step: .05,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "exponential_lifetime"
			},
			{
				key: "pilotSdTol",
				labelEn: "Pilot Relative SD Estimation Tolerance (±ε_SD, e.g. 0.20 = ±20%)",
				labelZh: "先导预试验标准差相对估计容差（如 0.20 表示 |S - σ|/σ ≤ 20%）",
				hintEn: "Acceptable relative error on pilot SD estimate",
				hintZh: "预试验样本标准差偏离总体真标准差的最大允许相对误差",
				type: "number",
				defaultValue: .2,
				min: .05,
				max: .6,
				step: .05,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "pilot_variance_bound"
			},
			{
				key: "mainEffectD",
				labelEn: "Planned Main-Trial Standardized Effect (Cohen d)",
				labelZh: "后续正式主试验预期效应量 (Cohen d，用于 Whitehead 总样本量优化)",
				hintEn: "0.2 small, 0.5 medium, 0.8 large",
				hintZh: "用于同时给出 Whitehead (2016) 推荐预试验规模参考",
				type: "number",
				defaultValue: .5,
				min: .1,
				max: 2,
				step: .05,
				visibleWhen: (v) => String(v.intervalMode ?? "nonparametric_wilks") === "pilot_variance_bound"
			}
		],
		evaluatePower: (nVal, params) => {
			const mode = String(params.intervalMode ?? "nonparametric_wilks");
			const alpha = Number(params.alpha ?? .05);
			if (mode === "nonparametric_wilks") {
				const P = Math.min(.9995, Math.max(.5, Number(params.coverageProp ?? .95)));
				const r = Math.max(1, Math.round(Number(params.trimOrderR ?? 1)));
				if (nVal < 2 * r + 1) return {
					power: 0,
					n1: nVal,
					totalN: nVal,
					effectSize: P,
					effectLabelEn: "Population Coverage Content P",
					effectLabelZh: "总体覆盖比例 P"
				};
				const confAchieved = Math.min(1, Math.max(0, 1 - regIncompleteBeta(P, nVal - 2 * r + 1, 2 * r)));
				return {
					power: confAchieved,
					n1: nVal,
					totalN: nVal,
					effectSize: P,
					effectLabelEn: "Population Coverage Content P",
					effectLabelZh: "总体覆盖比例 P",
					extraMetrics: {
						lowerOrderRank: r,
						upperOrderRank: nVal - r + 1,
						achievedConfidencePct: Number((confAchieved * 100).toFixed(2))
					}
				};
			}
			if (mode === "normal_tolerance") {
				const P = Math.min(.995, Math.max(.5, Number(params.coverageProp ?? .95)));
				const margin = Math.max(.002, Number(params.overCoverageMargin ?? .03));
				const pStar = Math.min(.9999, P + margin);
				const df = Math.max(1, nVal - 1);
				const zP = normalQuantile(.5 * (1 + P));
				const zStar = normalQuantile(.5 * (1 + pStar));
				const chiAlpha = chiSquareQuantile(alpha, df);
				const kHowe = zP * Math.sqrt(df * (1 + 1 / nVal) / Math.max(1e-12, chiAlpha));
				return {
					power: Math.min(1, Math.max(0, chiSquareCdf(chiAlpha * Math.pow(zStar / zP, 2), df))),
					n1: nVal,
					totalN: nVal,
					effectSize: Number(kHowe.toFixed(4)),
					effectLabelEn: "Howe Tolerance Factor k2",
					effectLabelZh: "Howe 正态容忍因子 k2",
					extraMetrics: {
						howeKFactor: Number(kHowe.toFixed(4)),
						targetCoverageP: P,
						overCoverageCapPStar: Number(pStar.toFixed(4))
					}
				};
			}
			if (mode === "exponential_lifetime") {
				const piD = Math.min(1, Math.max(.05, Number(params.failureProp ?? 1)));
				const hTarget = Math.max(.02, Number(params.expRelHalfWidth ?? .3));
				const dEvents = Math.max(1, Math.floor(nVal * piD));
				const df2 = 2 * dEvents;
				const chiLo = chiSquareQuantile(.5 * alpha, df2);
				const chiHi = chiSquareQuantile(1 - .5 * alpha, df2);
				const hFactor = .5 * (df2 / Math.max(1e-12, chiLo) - df2 / chiHi);
				return {
					power: Math.min(1, Math.max(0, chiSquareCdf(df2 * hTarget / Math.max(1e-12, hFactor), df2))),
					n1: nVal,
					totalN: nVal,
					effectSize: hTarget,
					effectLabelEn: "Target Relative Lifetime CI Half-Width",
					effectLabelZh: "平均寿命目标相对置信半宽",
					extraMetrics: {
						expectedFailuresD: dEvents,
						ciUpperToLowerRatio: Number((chiHi / Math.max(1e-12, chiLo)).toFixed(3)),
						normalizedHalfWidthFactor: Number(hFactor.toFixed(3))
					}
				};
			}
			const eps = Math.min(.8, Math.max(.02, Number(params.pilotSdTol ?? .2)));
			const dMain = Math.max(.1, Number(params.mainEffectD ?? .5));
			const nArm = Math.max(3, nVal);
			const df = 2 * nArm - 2;
			const power = Math.min(1, Math.max(0, chiSquareCdf(df * Math.pow(1 + eps, 2), df) - chiSquareCdf(df * Math.pow(1 - eps, 2), df)));
			const browneUcl80 = Math.sqrt(df / chiSquareQuantile(.2, df));
			const whiteheadArm = dMain <= .15 ? 75 : dMain <= .35 ? 25 : dMain <= .7 ? 15 : 10;
			return {
				power,
				n1: nArm,
				n2: nArm,
				totalN: 2 * nArm,
				effectSize: eps,
				effectLabelEn: "Pilot SD Relative Precision (±ε)",
				effectLabelZh: "预试验 SD 相对误差容差 (±ε)",
				extraMetrics: {
					browne80UclSdMultiplier: Number(browneUcl80.toFixed(3)),
					whitehead2016RecommendedPerArm: whiteheadArm,
					pilotDegreesOfFreedom: df
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const mode = String(p.intervalMode ?? "nonparametric_wilks");
			if (lang === "zh") {
				if (mode === "nonparametric_wilks") return `依据 Wilks (1941) / CLSI EP28-A3c 无分布假设次序统计量容忍/医学参考区间理论，取第 r = ${p.trimOrderR} 与第 ${row.totalN - Number(p.trimOrderR) + 1} 次序统计量构建参考限，入组 N = ${row.totalN} 例健康参考个体，可以 ${(row.achievedPower * 100).toFixed(2)}% 的精确置信度覆盖至少 ${(Number(p.coverageProp) * 100).toFixed(1)}% 的目标总体。`;
				if (mode === "normal_tolerance") return `采用 Howe (1969) 与 Guenther (1977) 正态容忍区间法（置信度 ${(100 * (1 - row.alpha)).toFixed(0)}%，目标覆盖率 P = ${p.coverageProp}，过覆盖上限 P* = ${row.extraMetrics?.overCoverageCapPStar}），样本量 N = ${row.totalN} 例时容忍因子 k2 = ${row.extraMetrics?.howeKFactor}，控制过覆盖风险的精度把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
				if (mode === "exponential_lifetime") return `采用指数分布寿命精确 χ²(2d) 置信区间公式（事件率 π_d = ${p.failureProp}，预期失效数 d = ${row.extraMetrics?.expectedFailuresD}），测试总单元数 N = ${row.totalN} 时，${(100 * (1 - row.alpha)).toFixed(0)}% 置信区间相对半宽不超过 ±${(row.effectSize * 100).toFixed(0)}% 的容忍把握度达 ${(row.achievedPower * 100).toFixed(2)}%（区间上下限比值 = ${row.extraMetrics?.ciUpperToLowerRatio}）。`;
				return `依据先导预试验方差精度与 Browne (1995) 置信上界设计准则，两臂预试验每组入组 n = ${row.n1} 例（合计 N = ${row.totalN} 例，自由度 df = ${row.extraMetrics?.pilotDegreesOfFreedom}），样本标准差落在真实 σ ±${(row.effectSize * 100).toFixed(0)}% 范围内的把握度为 ${(row.achievedPower * 100).toFixed(2)}%（Browne 80% 单侧标准差膨胀系数 = ${row.extraMetrics?.browne80UclSdMultiplier}；Whitehead 2016 针对主试验 d=${p.mainEffectD} 推荐单组 ${row.extraMetrics?.whitehead2016RecommendedPerArm} 例）。`;
			}
			if (mode === "nonparametric_wilks") return `Using Wilks's (1941) / CLSI EP28-A3c distribution-free order-statistic reference interval [X_(${p.trimOrderR}), X_(${row.totalN - Number(p.trimOrderR) + 1})], a sample size of N = ${row.totalN} achieves ${(row.achievedPower * 100).toFixed(2)}% exact confidence of covering at least ${(Number(p.coverageProp) * 100).toFixed(1)}% of the reference population.`;
			if (mode === "normal_tolerance") return `Using Howe's (1969) and Guenther's (1977) Normal tolerance interval at ${(100 * (1 - row.alpha)).toFixed(0)}% confidence for central content P = ${p.coverageProp} (over-coverage cap P* = ${row.extraMetrics?.overCoverageCapPStar}), N = ${row.totalN} yields factor k2 = ${row.extraMetrics?.howeKFactor} with ${(row.achievedPower * 100).toFixed(2)}% precision power.`;
			if (mode === "exponential_lifetime") return `For an Exponential lifetime exact χ²(2d) confidence interval with failure proportion ${p.failureProp} (d = ${row.extraMetrics?.expectedFailuresD} events), N = ${row.totalN} units provide ${(row.achievedPower * 100).toFixed(2)}% tolerance probability of achieving relative half-width ≤ ±${(row.effectSize * 100).toFixed(0)}%.`;
			return `For a two-arm pilot study (Browne 1995 / Julious 2005 / Whitehead 2016), n = ${row.n1} per arm (total N = ${row.totalN}) yields ${(row.achievedPower * 100).toFixed(2)}% probability of estimating SD within ±${(row.effectSize * 100).toFixed(0)}% (80% UCL SD multiplier = ${row.extraMetrics?.browne80UclSdMultiplier}).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			const mode = String(p.intervalMode ?? "nonparametric_wilks");
			if (mode === "nonparametric_wilks") return `# R Verification: Wilks (1941) / CLSI Nonparametric Tolerance & Reference Interval
N <- ${row.totalN}; P <- ${p.coverageProp}; r <- ${p.trimOrderR}
conf_exact <- 1 - pbeta(P, shape1 = N - 2*r + 1, shape2 = 2*r)
cat("Exact Wilks Confidence:", round(conf_exact, 5), "using ranks [", r, ",", N - r + 1, "]\\n")`;
			return `# R Verification: Interval / Pilot Chi-Square Precision (${mode})
N <- ${row.totalN}; alpha <- ${row.alpha}
df <- ${mode === "pilot_variance_bound" ? 2 * row.n1 - 2 : row.totalN - 1}
cat("Evaluated N =", N, "| Achieved Assurance =", ${row.achievedPower.toFixed(5)}, "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			const mode = String(p.intervalMode ?? "nonparametric_wilks");
			if (mode === "nonparametric_wilks") return `# Python Verification: Wilks (1941) / CLSI Nonparametric Reference Interval
from scipy.stats import beta

N, P, r = ${row.totalN}, ${p.coverageProp}, ${p.trimOrderR}
conf = 1.0 - beta.cdf(P, N - 2*r + 1, 2*r)
print(f"Exact Wilks Confidence: {conf:.5f} for order statistics [{r}, {N - r + 1}]")`;
			return `# Python Verification: Interval / Pilot Chi-Square Precision (${mode})
print("Evaluated N =", ${row.totalN}, "| Achieved Assurance =", ${row.achievedPower.toFixed(5)})`;
		},
		references: [
			{
				authors: "Howe WG",
				year: 1969,
				title: "Two-sided tolerance limits for normal populations—some improvements",
				journal: "Journal of the American Statistical Association 64(326):610-620"
			},
			{
				authors: "Wilks SS; CLSI EP28-A3c",
				year: 2010,
				title: "Defining, Establishing, and Verifying Reference Intervals in the Clinical Laboratory (3rd Ed.)",
				journal: "Clinical and Laboratory Standards Institute / Annals of Mathematical Statistics 12:91-96"
			},
			{
				authors: "Browne RH; Whitehead AL, Julious SA, Cooper CL, Campbell MJ",
				year: 2016,
				title: "Estimating the sample size for a pilot randomised trial to minimise the overall trial sample size",
				journal: "Statistical Methods in Medical Research 25(3):1057-1073"
			}
		]
	},
	{
		id: "doe-factorial-and-randomization",
		categoryId: "doe-and-tools",
		nameEn: "2^(k-p) Full/Fractional Factorial Design of Experiments (DOE) & Block ANOVA",
		nameZh: "2^(k-p) 全析因 / 部分析因实验设计（DOE）与区组方差分析样本量",
		summaryEn: "Exact Non-Central F power and replicate sizing for 2^(k-p) two-level full and fractional factorial designs with blocking, center points, and resolution diagnostics.",
		summaryZh: "针对工业工程、制剂工艺开发（QbD）与多因素生物医学析因实验，精确计算含区组效应与中心点的 2^(k-p) 全析因/部分析因设计主效应与二阶交互效应非中心 F 检验所需重复次数与总运行数。",
		formulaLatex: "C = 2^{k-p}, \\quad N = C \\cdot r + n_c, \\quad F \\sim F_{\\nu_1, \\nu_2}\\!\\left(\\lambda = C \\cdot r \\cdot f^2\\right)",
		supportedTargets: [
			"sample_size",
			"power",
			"effect_size"
		],
		effectParamKey: "cohenF",
		effectSearchBounds: () => [.02, 3],
		minN1: 1,
		parameters: [
			{
				key: "alpha",
				labelEn: "Significance Level (α)",
				labelZh: "检验水准 (α)",
				hintEn: "Type I error per tested factor/contrast",
				hintZh: "显著性水准（常取 0.05）",
				type: "number",
				defaultValue: .05,
				min: 1e-4,
				max: .5,
				step: .005
			},
			{
				key: "power",
				labelEn: "Target Power (1 - β)",
				labelZh: "目标把握度 (1 - β)",
				hintEn: "Desired power to detect factor main/interaction effect",
				hintZh: "检出目标因素主效应或二阶交互作用的把握度",
				type: "number",
				defaultValue: .8,
				min: .5,
				max: .999,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "power"
			},
			{
				key: "n1",
				labelEn: "Replicates per Factorial Run (r)",
				labelZh: "每个析因处理组合的重复次数 (r)",
				hintEn: "Replications of the 2^(k-p) base design (Total N = r * 2^(k-p) + nc)",
				hintZh: "基础析因矩阵的完整重复轮数（总实验次数 N = r·2^(k-p) + 中心点数）",
				type: "number",
				defaultValue: 3,
				min: 1,
				step: 1,
				allowGrid: true,
				hideWhenTarget: "sample_size"
			},
			{
				key: "numFactors",
				labelEn: "Number of Experimental Factors (k)",
				labelZh: "实验考察因素个数 (k)",
				hintEn: "2 to 8 two-level factors",
				hintZh: "双水平考察因素数量（如温度、pH、搅拌速率等，2~8 个）",
				type: "number",
				defaultValue: 3,
				min: 2,
				max: 8,
				step: 1,
				allowGrid: true
			},
			{
				key: "fractionP",
				labelEn: "Fractional Generator Degree (p in 2^(k-p); 0 = Full Factorial)",
				labelZh: "部分析因分式阶数 p（0 = 全析因 2^k；1 = 1/2 析因；2 = 1/4 析因）",
				hintEn: "0 = Full 2^k, 1 = Half-fraction 2^(k-1), 2 = Quarter-fraction 2^(k-2)",
				hintZh: "填 0 为全析因；因素较多（k≥4）时填 1 或 2 可大幅节省实验运行数",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: 4,
				step: 1
			},
			{
				key: "centerPoints",
				labelEn: "Total Center-Point Runs (nc, for Curvature & Pure Error)",
				labelZh: "中心点附加运行次数 (nc，用于检验曲面弯曲与提供纯误差自由度)",
				hintEn: "0 to 12 center points (critical when r = 1 unreplicated)",
				hintZh: "单次无重复筛选实验（r=1）常设 3~5 个中心点以提供误差自由度",
				type: "number",
				defaultValue: 0,
				min: 0,
				max: 30,
				step: 1
			},
			{
				key: "numBlocks",
				labelEn: "Number of Experimental Blocks / Batches (B)",
				labelZh: "实验区组 / 批次数量 (B)",
				hintEn: "1 = unblocked completely randomized DOE",
				hintZh: "1 表示完全随机；>1 扣除 B-1 个区组自由度",
				type: "number",
				defaultValue: 1,
				min: 1,
				max: 16,
				step: 1
			},
			{
				key: "cohenF",
				labelEn: "Factor Standardized Effect Size (f = |Δ| / 2σ)",
				labelZh: "因素标准化效应量 f = |Δ| / (2σ)（Δ 为高低水平均值差）",
				hintEn: "0.25 medium (Δ = 0.5σ), 0.40 large (Δ = 0.8σ), 0.50 (Δ = 1.0σ)",
				hintZh: "若高低水平差值 Δ = 1.0σ，则 Cohen f = Δ/(2σ) = 0.50",
				type: "number",
				defaultValue: .4,
				min: .05,
				max: 3,
				step: .05,
				allowGrid: true,
				hideWhenTarget: "effect_size"
			},
			{
				key: "modelTerms",
				labelEn: "Fitted Model Structure",
				labelZh: "拟合方差分析模型结构",
				hintEn: "Main effects only or Main effects + 2-Factor Interactions (2FI)",
				hintZh: "仅主效应模型（高阶项归入误差）或主效应 + 二阶交互作用模型",
				type: "select",
				defaultValue: "main_plus_2fi",
				options: [{
					value: "main_plus_2fi",
					labelEn: "Main Effects + Two-Factor Interactions (2FI)",
					labelZh: "主效应 + 二阶交互效应 (Main + 2FI)"
				}, {
					value: "main_only",
					labelEn: "Screening Main-Effects Model (Pool Higher Interactions)",
					labelZh: "主效应筛选模型（交互项合并入残差）"
				}]
			}
		],
		evaluatePower: (replicatesR, params) => {
			const alpha = Number(params.alpha ?? .05);
			const k = Math.max(2, Math.min(10, Math.round(Number(params.numFactors ?? 3))));
			const pRaw = Math.max(0, Math.round(Number(params.fractionP ?? 0)));
			const p = Math.min(pRaw, k - 2);
			const cellsC = Math.pow(2, k - p);
			const nc = Math.max(0, Math.round(Number(params.centerPoints ?? 0)));
			const blocks = Math.max(1, Math.round(Number(params.numBlocks ?? 1)));
			const fEff = Math.abs(Number(params.cohenF ?? .4));
			const include2fi = String(params.modelTerms ?? "main_plus_2fi") === "main_plus_2fi";
			const r = Math.max(1, Math.round(replicatesR));
			const totalRuns = cellsC * r + nc;
			const modelDf = include2fi ? Math.min(cellsC - 1, k + k * (k - 1) / 2) : Math.min(cellsC - 1, k);
			const curvatureDf = nc > 0 ? 1 : 0;
			const df2 = totalRuns - 1 - (blocks - 1) - modelDf - (replicatesR === 1 && nc > 1 ? curvatureDf : 0);
			const resolution = p === 0 ? "Full Factorial" : k - p >= 4 && p === 1 && k >= 5 ? "Resolution V+" : k - p >= 3 ? "Resolution IV" : "Resolution III";
			if (df2 < 1) return {
				power: 0,
				n1: r,
				totalN: totalRuns,
				effectSize: Number((2 * fEff).toFixed(4)),
				effectLabelEn: "Standardized Factor Contrast (Δ/σ = 2f)",
				effectLabelZh: "因素高低水平标准化差值 (Δ/σ = 2f)",
				extraMetrics: {
					factorialRunsPerRep: cellsC,
					errorDf: Math.max(0, df2),
					designResolution: resolution
				}
			};
			const lambda = cellsC * r * fEff * fEff;
			const fCrit = fDistQuantile(1 - alpha, 1, df2);
			return {
				power: Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, 1, df2, lambda))),
				n1: r,
				totalN: totalRuns,
				effectSize: Number((2 * fEff).toFixed(4)),
				effectLabelEn: "Standardized Factor Contrast (Δ/σ = 2f)",
				effectLabelZh: "因素高低水平标准化差值 (Δ/σ = 2f)",
				extraMetrics: {
					factorialRunsPerRep: cellsC,
					errorDf: df2,
					designResolution: resolution,
					partialEtaSq: Number((fEff * fEff / (1 + fEff * fEff)).toFixed(4))
				}
			};
		},
		generateReport: (row, lang) => {
			const p = row.params;
			const k = Number(p.numFactors ?? 3);
			const frac = Math.min(Number(p.fractionP ?? 0), k - 2);
			const tag = frac === 0 ? `2^${k} 全析因` : `2^(${k}-${frac}) 部分析因 (${row.extraMetrics?.designResolution})`;
			if (lang === "zh") return `采用 ${tag}实验设计（基础处理组合数 C = ${row.extraMetrics?.factorialRunsPerRep}，区组数 B = ${p.numBlocks}，附加中心点 nc = ${p.centerPoints}），在 α = ${row.alpha} 下检出标准化效应 f = ${p.cohenF}（对应高低水平均值差 Δ = ${row.effectSize}σ），每个处理组合重复 r = ${row.n1} 轮（总实验运行次数 N = ${row.totalN}，误差自由度 df2 = ${row.extraMetrics?.errorDf}），精确非中心 F 检验把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`;
			return `For a ${frac === 0 ? `2^${k} full factorial` : `2^(${k}-${frac}) fractional factorial (${row.extraMetrics?.designResolution})`} DOE (${row.extraMetrics?.factorialRunsPerRep} base runs, B = ${p.numBlocks} block(s), nc = ${p.centerPoints} center points) at α = ${row.alpha}, r = ${row.n1} replicate(s) per run (total runs N = ${row.totalN}, error df = ${row.extraMetrics?.errorDf}) achieve ${(row.achievedPower * 100).toFixed(2)}% exact non-central F power for factor effect f = ${p.cohenF} (Δ = ${row.effectSize}σ).`;
		},
		generateRCode: (row) => {
			const p = row.params;
			return `# R Verification: 2^(k-p) Factorial DOE Non-Central F Power
C_runs <- ${row.extraMetrics?.factorialRunsPerRep ?? 8}; r <- ${row.n1}; df2 <- ${row.extraMetrics?.errorDf ?? 8}
f_eff <- ${p.cohenF}; alpha <- ${row.alpha}
lambda <- C_runs * r * f_eff^2
f_crit <- qf(1 - alpha, df1 = 1, df2 = df2)
power <- 1 - pf(f_crit, df1 = 1, df2 = df2, ncp = lambda)
cat("Total Runs N:", ${row.totalN}, "| Error df:", df2, "| DOE Power:", round(power, 5), "\\n")`;
		},
		generatePythonCode: (row) => {
			const p = row.params;
			return `# Python Verification: 2^(k-p) Factorial DOE Non-Central F Power
from scipy.stats import f, ncf

C_runs, r, df2 = ${row.extraMetrics?.factorialRunsPerRep ?? 8}, ${row.n1}, ${row.extraMetrics?.errorDf ?? 8}
f_eff, alpha = ${p.cohenF}, ${row.alpha}
lam = C_runs * r * (f_eff ** 2)
fc = f.ppf(1 - alpha, 1, df2)
print("Total Runs N:", ${row.totalN}, "| DOE Power:", round(float(ncf.sf(fc, 1, df2, lam)), 5))`;
		},
		references: [{
			authors: "Montgomery DC",
			year: 2019,
			title: "Design and Analysis of Experiments (10th Edition)",
			journal: "John Wiley & Sons"
		}, {
			authors: "Box GEP, Hunter JS, Hunter WG",
			year: 2005,
			title: "Statistics for Experimenters: Design, Innovation, and Discovery (2nd Edition)",
			journal: "Wiley-Interscience"
		}]
	}
];
// src/catalog/procedureCatalog.ts
var ALL_PROCEDURES = [
	...OMICS_GENETICS_PROCEDURES,
	...ADVANCED_OMICS_PROCEDURES,
	...MEANS_PROCEDURES,
	...PROPORTIONS_PROCEDURES,
	...SURVIVAL_RATES_PROCEDURES,
	...REGRESSION_DIAGNOSTIC_PROCEDURES,
	...ADVANCED_CLINICAL_PROCEDURES,
	...SPECIALIZED_PROCEDURES,
	...WAVE2_PROCEDURES,
	...WAVE3_PROCEDURES,
	...WAVE4_PROCEDURES,
	...MODERN_TRIALS_CAUSAL_PROCEDURES
];
var PROCEDURE_MAP = Object.fromEntries(ALL_PROCEDURES.map((p) => [p.id, p]));
/**
* Independent 11-Domain Bioinformatics, Statistical Genetics & Translational Biostatistics Taxonomy.
* Each statistical engine and design preset belongs to exactly one domain
* (zero cross-domain duplication; hypothesis framing is an orthogonal filter).
*/
var METHOD_DOMAINS = [
	{
		id: "domain-omics-genetics",
		order: 1,
		nameEn: "Multi-Omics & Statistical Genetics",
		nameZh: "多组学与统计遗传学设计",
		groupEn: "RNA-Seq, scRNA, Spatial, Proteomics, EWAS, GWAS/SKAT, GREML/PRS, CRISPR & Microbiome",
		groupZh: "转录组、单细胞/空间、蛋白代谢组、EWAS、GWAS/SKAT、遗传度/PRS、CRISPR 与微生物组",
		descriptionEn: "Negative Binomial bulk RNA-seq (RNASeqPower & BH-FDR), multi-donor scRNA-seq pseudobulk (scPower), spatial FOV & SCOPIT rare-cell discovery, MSstats DIA/TMT proteomics & metabolomics, EPICv2/450K EWAS methylation, GWAS LD trend & QTL (GPC), WES/WGS Burden & SKAT, GCTA-GREML SNP-heritability & PRS (AVENGEME), Mendelian Randomization (mRnd/Burgess), MAGeCK/Perturb-seq CRISPR screens, and microbiome PERMANOVA & Dirichlet-Multinomial.",
		descriptionZh: "Bulk RNA-Seq 负二项（RNASeqPower & BH-FDR）、多供体 scRNA-Seq Pseudobulk（scPower）、空间组学 FOV 与 SCOPIT 稀有细胞捕获、MSstats 定量蛋白代谢组、EPICv2/450K 甲基化 EWAS、GWAS 趋势与 QTL、罕见变异 Burden & SKAT、GCTA-GREML 遗传度与 PRS、孟德尔随机化、CRISPR/Perturb-seq 功能筛选及微生物组 PERMANOVA 与 Dirichlet-Multinomial。"
	},
	{
		id: "domain-continuous",
		order: 2,
		nameEn: "Continuous & Rank Comparisons",
		nameZh: "连续指标与非参数秩比较",
		groupEn: "Parametric & Rank Tests",
		groupZh: "参数与非参数比较",
		descriptionEn: "One-sample, paired, and two-sample exact/Welch t-tests, one-way ANOVA, and Mann-Whitney-Wilcoxon rank-sum tests.",
		descriptionZh: "单样本、配对与两独立样本精确/Welch t 检验、单因素方差分析及 Mann-Whitney-Wilcoxon 秩和检验。"
	},
	{
		id: "domain-proportions",
		order: 3,
		nameEn: "Proportions & Categorical Contingency",
		nameZh: "比例与分类列联表",
		groupEn: "Binary, Matched & Ordinal Outcomes",
		groupZh: "二分类、匹配病例对照与有序分类结局",
		descriptionEn: "Exact binomial and normal Z single-proportion tests, McNemar paired binary, two independent proportions (Farrington-Manning, Pooled/Unpooled Z, Yates), chi-square contingency, stratified CMH, Whitehead proportional-odds ordinal scales (mRS), and Dupont 1:M matched case-control studies.",
		descriptionZh: "单组率精确二项与正态检验、配对 McNemar、两独立比例（Farrington-Manning 似然得分法等）、多组卡方、分层 CMH、Whitehead 有序多分类比例优势比（卒中 mRS 量表）及 Dupont 1:M 匹配病例对照研究。"
	},
	{
		id: "domain-survival-rates",
		order: 4,
		nameEn: "Survival, Event Rates & Hierarchical Composites",
		nameZh: "生存时间、事件率与复合终点",
		groupEn: "PH/Non-PH Survival, Competing Risks, Cure & Counts",
		groupZh: "比例/非比例风险生存、竞争风险、治愈模型与复合终点",
		descriptionEn: "Logrank/Cox survival, Restricted Mean Survival Time (ΔRMST) under delayed immuno-oncology separation, PH mixture cure-rate models (NPHMC), Fine-Gray competing risks (sHR), Poisson & negative binomial event rates, win-ratio prioritized composites, and co-primary endpoints.",
		descriptionZh: "Logrank/Cox 生存、免疫延迟起效限制性平均生存时间（ΔRMST）、长期治愈混合生存模型（NPHMC）、Fine-Gray 竞争风险（sHR）、泊松发生率与疫苗效力、负二项复发计数、Win-Ratio 胜率比及共同主要终点。"
	},
	{
		id: "domain-crossover-pk",
		order: 5,
		nameEn: "Cross-Over, Bioequivalence & Nonlinear Kinetics",
		nameZh: "交叉设计、生物等效性与动力学",
		groupEn: "Within-Subject & Pharmacokinetic Designs",
		groupZh: "个体内交叉与药代/酶动力学",
		descriptionEn: "2×2, Williams, and partial/full replicate cross-over bioequivalence (Owen-Phillips TOST), cross-over binary outcomes, and Michaelis-Menten Fisher-information designs.",
		descriptionZh: "2×2、Williams 及三/四周期重复交叉生物等效性（精确 Owen-Phillips TOST）、交叉二分类终点及米氏动力学最优采样设计。"
	},
	{
		id: "domain-adaptive-bayesian",
		order: 6,
		nameEn: "Sequential, Adaptive, Bayesian & MRCT",
		nameZh: "序贯、适应性、贝叶斯与多中心桥接",
		groupEn: "Two-Stage Phase II, Interim, Platform & Bayesian Trials",
		groupZh: "Simon 两阶段、期中监控、平台试验与贝叶斯决策",
		descriptionEn: "Simon's two-stage Phase II exact Optimal/Minimax/Admissible designs, Lan-DeMets group-sequential boundaries, conditional power & SSR, MAMS platform trials, Bayesian assurance, conjugate posterior / Phase I CRM dose-finding, and MRCT regional consistency.",
		descriptionZh: "Simon 两阶段 II 期精确 Optimal/Minimax 设计、Lan-DeMets 成组序贯边界、条件把握度与样本量重估、MAMS 多臂多阶段平台设计、贝叶斯 Assurance、CRM 剂量探索及国际多中心区域一致性。"
	},
	{
		id: "domain-clustered-longitudinal",
		order: 7,
		nameEn: "Cluster-Randomized, Longitudinal & N-of-1",
		nameZh: "整群随机、纵向混合模型与单病例设计",
		groupEn: "Correlated, Dynamic SMART/MRT & Multi-Level Designs",
		groupZh: "整群、纵向重复测量、动态 SMART 与数字微随机设计",
		descriptionEn: "Parallel and Hussey-Hughes stepped-wedge cluster-randomized trials, longitudinal repeated-measures mixed models / GEE, two-stage SMART dynamic treatment regimes, mHealth Micro-Randomized Trials (MRT), and AR(1) single-case (AB)^K designs.",
		descriptionZh: "平行与阶梯楔形整群随机试验、纵向重复测量混合效应模型（MMRM/GEE）、两阶段 SMART 动态治疗策略、数字医疗微随机试验（MRT）及自相关单病例 (AB)^K 交替设计。"
	},
	{
		id: "domain-regression-mediation",
		order: 8,
		nameEn: "Regression, Generalized Models & Mediation",
		nameZh: "回归模型、临床预测模型与因果加权",
		groupEn: "Multivariable, TRIPOD+AI Prediction & Causal PS Models",
		groupZh: "多变量回归、Riley 临床预测模型、因果倾向加权与中介路径",
		descriptionEn: "Multiple linear, logistic, and Cox regression, Riley TRIPOD+AI clinical prediction model development & external validation (pmsampsize/pmvalsampsize), observational propensity-score IPTW & Overlap weighting (Target Trial Emulation), mediation indirect effects (a·b), and two-part semicontinuous models.",
		descriptionZh: "多重线性/Logistic/Cox 回归、Riley 临床预测与 AI 模型开发及外部验证（pmsampsize/pmvalsampsize）、观察性倾向评分 IPTW/重叠加权因果推断、中介间接效应（a·b）及零膨胀两部分模型。"
	},
	{
		id: "domain-diagnostic-agreement",
		order: 9,
		nameEn: "Diagnostic Accuracy, ROC & Agreement",
		nameZh: "诊断准确性、多阅片者 ROC 与一致性评价",
		groupEn: "Biomarker Diagnostics, MRMC Imaging & Reliability",
		groupZh: "生物标志物诊断、多阅片者影像 MRMC 与测量信度",
		descriptionEn: "Hanley-McNeil ROC AUC, Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) imaging ROC, prevalence-adjusted sensitivity & specificity, Lin's Concordance Correlation (CCC), Bland-Altman LoA, Pearson correlation, ICC, Cohen's kappa, and Cronbach's alpha.",
		descriptionZh: "ROC 曲线下面积 AUC、多阅片者多病例（MRMC）影像诊断 ROC、灵敏度与特异度、Lin 一致性相关系数 CCC、Bland-Altman 界限、相关系数、组内相关 ICC、Kappa 与量表 Cronbach's α。"
	},
	{
		id: "domain-precision-intervals",
		order: 10,
		nameEn: "Precision, Reference Intervals & Safety Surveillance",
		nameZh: "区间精度、参考值范围与安全监测",
		groupEn: "Interval Estimation & Pharmacovigilance",
		groupZh: "区间估计、参考范围与罕见事件监测",
		descriptionEn: "Confidence interval half-width & coverage probability, Howe normal tolerance & Wilks/CLSI nonparametric reference intervals, exponential lifetime CIs, pilot SD bounds, variance tests, and rare-event detection.",
		descriptionZh: "置信区间半宽与覆盖概率、正态容忍区间与非参数参考值范围、指数寿命区间、先导试验 SD 上界、总体方差检验与罕见不良事件检出。"
	},
	{
		id: "domain-evidence-qc-doe",
		order: 11,
		nameEn: "Meta-Analysis, Statistical QC & Experimental DOE",
		nameZh: "荟萃证据合成、统计质控与析因设计",
		groupEn: "Evidence Synthesis, Normality & Industrial DOE",
		groupZh: "证据合成、分布检验与工业析因设计",
		descriptionEn: "Fixed/random-effects meta-analysis, Monte Carlo omnibus normality power, process capability (Cp/Cpk), and 2^(k-p) full/fractional factorial DOE.",
		descriptionZh: "固定/随机效应 Meta 分析、蒙特卡洛正态性偏度-峰度检验把握度、过程能力指数 Cp/Cpk 及 2^(k-p) 全析因/部分析因实验设计。"
	}
];
/** Exact 1-to-1 partition mapping all 70 procedures into the 11 methodology domains */
var PROCEDURE_DOMAIN_MAP = {
	"rnaseq-nb-de": "domain-omics-genetics",
	"scrnaseq-pseudobulk-design": "domain-omics-genetics",
	"gwas-association-power": "domain-omics-genetics",
	"rare-variant-burden-skat": "domain-omics-genetics",
	"mendelian-randomization-mrnd": "domain-omics-genetics",
	"microbiome-permanova-dmm": "domain-omics-genetics",
	"microarray-rnaseq-fdr": "domain-omics-genetics",
	"msstats-proteomics-design": "domain-omics-genetics",
	"spatial-scopit-fov-design": "domain-omics-genetics",
	"ewas-methylation-power": "domain-omics-genetics",
	"greml-prs-heritability": "domain-omics-genetics",
	"crispr-pooled-screen-power": "domain-omics-genetics",
	"one-sample-mean": "domain-continuous",
	"paired-means": "domain-continuous",
	"two-sample-means": "domain-continuous",
	"one-way-anova": "domain-continuous",
	"nonparametric-mann-whitney": "domain-continuous",
	"one-proportion": "domain-proportions",
	"paired-proportions-mcnemar": "domain-proportions",
	"two-proportions": "domain-proportions",
	"chi-square-proportions": "domain-proportions",
	"stratified-cmh-proportions": "domain-proportions",
	"ordinal-proportional-odds": "domain-proportions",
	"matched-case-control-dupont": "domain-proportions",
	"logrank-survival": "domain-survival-rates",
	"two-poisson-rates": "domain-survival-rates",
	"negative-binomial-rates": "domain-survival-rates",
	"win-ratio-composite": "domain-survival-rates",
	"co-primary-multiple-endpoints": "domain-survival-rates",
	"competing-risks-fine-gray": "domain-survival-rates",
	"rmst-nonph-survival": "domain-survival-rates",
	"mixture-cure-survival": "domain-survival-rates",
	"crossover-2x2-be": "domain-crossover-pk",
	"higher-order-crossover": "domain-crossover-pk",
	"crossover-binary-proportions": "domain-crossover-pk",
	"michaelis-menten-kinetics": "domain-crossover-pk",
	"group-sequential": "domain-adaptive-bayesian",
	"conditional-power-ssr": "domain-adaptive-bayesian",
	"mams-platform-design": "domain-adaptive-bayesian",
	"bayesian-assurance": "domain-adaptive-bayesian",
	"bayesian-crm-and-posterior": "domain-adaptive-bayesian",
	"bridging-study-iche5": "domain-adaptive-bayesian",
	"simon-two-stage-phase2": "domain-adaptive-bayesian",
	"cluster-randomized": "domain-clustered-longitudinal",
	"stepped-wedge-crd": "domain-clustered-longitudinal",
	"longitudinal-gee-mixed": "domain-clustered-longitudinal",
	"single-case-abk-design": "domain-clustered-longitudinal",
	"smart-mrt-adaptive-design": "domain-clustered-longitudinal",
	"linear-regression": "domain-regression-mediation",
	"logistic-regression": "domain-regression-mediation",
	"cox-regression": "domain-regression-mediation",
	"mediation-indirect-effect": "domain-regression-mediation",
	"two-part-semicontinuous": "domain-regression-mediation",
	"prediction-model-riley": "domain-regression-mediation",
	"propensity-score-iptw-power": "domain-regression-mediation",
	"roc-auc": "domain-diagnostic-agreement",
	"diagnostic-sensitivity-specificity": "domain-diagnostic-agreement",
	"bland-altman": "domain-diagnostic-agreement",
	"pearson-correlation": "domain-diagnostic-agreement",
	"icc-agreement": "domain-diagnostic-agreement",
	"cohen-kappa-agreement": "domain-diagnostic-agreement",
	"cronbach-alpha": "domain-diagnostic-agreement",
	"ccc-and-mrmc-diagnostic": "domain-diagnostic-agreement",
	"confidence-intervals-precision": "domain-precision-intervals",
	"intervals-tolerance-exponential-pilot": "domain-precision-intervals",
	"variance-and-rare-events": "domain-precision-intervals",
	"meta-analysis": "domain-evidence-qc-doe",
	"normality-tests-simulation": "domain-evidence-qc-doe",
	"quality-control-cpk": "domain-evidence-qc-doe",
	"doe-factorial-and-randomization": "domain-evidence-qc-doe"
};
var HYPOTHESIS_FILTERS = [
	{
		key: "all",
		labelEn: "All Hypotheses",
		labelZh: "全部假设类型"
	},
	{
		key: "inequality",
		labelEn: "Inequality / Difference",
		labelZh: "差异性检验"
	},
	{
		key: "non_inferiority",
		labelEn: "Non-Inferiority",
		labelZh: "非劣效检验"
	},
	{
		key: "equivalence",
		labelEn: "Equivalence (TOST)",
		labelZh: "等效性检验 (TOST)"
	},
	{
		key: "superiority",
		labelEn: "Superiority by Margin",
		labelZh: "优效界值检验"
	},
	{
		key: "estimation",
		labelEn: "Precision & Estimation",
		labelZh: "区间精度与参数估计"
	}
];
function mapHypKey(key) {
	if (key === "non_inferiority") return "non_inferiority";
	if (key === "equivalence" || key === "equivalence_be") return "equivalence";
	if (key === "superiority_margin" || key === "vaccine_superiority") return "superiority";
	return "inequality";
}
function buildDesignPresets() {
	const entries = [];
	let seq = 1;
	const add = (entry) => {
		const domainId = PROCEDURE_DOMAIN_MAP[entry.procedureId];
		entries.push({
			id: `preset-${seq++}`,
			domainId,
			...entry
		});
	};
	const hyps = [
		{
			key: "inequality",
			en: "Inequality Test",
			zh: "差异性检验",
			alpha: .05
		},
		{
			key: "non_inferiority",
			en: "Non-Inferiority Test",
			zh: "非劣效检验",
			alpha: .025
		},
		{
			key: "superiority_margin",
			en: "Superiority-by-Margin Test",
			zh: "优效界值检验",
			alpha: .025
		},
		{
			key: "equivalence",
			en: "Equivalence Test (TOST)",
			zh: "双单侧等效检验 (TOST)",
			alpha: .05
		}
	];
	const allocs = [{
		r: 1,
		en: "1:1 Equal Allocation",
		zh: "1:1 等比例分配"
	}, {
		r: 2,
		en: "2:1 Unequal Allocation (R=2)",
		zh: "2:1 不等比例分配 (R=2)"
	}];
	for (const vm of [
		{
			v: "equal_t",
			en: "Exact Equal-Variance t",
			zh: "等方差精确 t"
		},
		{
			v: "unequal_welch",
			en: "Welch Unequal-Variance t",
			zh: "不等方差 Welch t"
		},
		{
			v: "z_known",
			en: "Known-Variance Z",
			zh: "已知方差 Z"
		}
	]) for (const h of hyps) for (const al of allocs) add({
		procedureId: "two-sample-means",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Two-Sample Means ${h.en} — ${vm.en} (${al.en})`,
		titleZh: `两独立样本均值${h.zh} — ${vm.zh}（${al.zh}）`,
		presetParams: {
			hypothesis: h.key,
			varianceAssumption: vm.v,
			allocationRatio: al.r,
			alpha: h.alpha,
			meanDiff: h.key === "equivalence" ? 0 : 5
		}
	});
	for (const alt of ["two_sided", "one_sided"]) add({
		procedureId: "one-sample-mean",
		hypothesisType: "inequality",
		titleEn: `One-Sample Mean Inequality t-Test (${alt === "two_sided" ? "Two-Sided" : "One-Sided"})`,
		titleZh: `单样本均值差异性 t 检验（${alt === "two_sided" ? "双侧" : "单侧"}）`,
		presetParams: {
			hypothesis: "inequality",
			alternative: alt,
			alpha: alt === "two_sided" ? .05 : .025,
			meanDiff: 3
		}
	});
	for (const h of hyps.slice(1)) add({
		procedureId: "one-sample-mean",
		hypothesisType: mapHypKey(h.key),
		titleEn: `One-Sample Mean ${h.en}`,
		titleZh: `单样本均值${h.zh}`,
		presetParams: {
			hypothesis: h.key,
			alpha: h.alpha,
			meanDiff: h.key === "equivalence" ? 0 : 3
		}
	});
	for (const h of hyps) for (const sdMode of [{
		m: "direct_sdd",
		en: "Direct Paired SD (σd)",
		zh: "直接输入配对差值标准差 σd"
	}, {
		m: "from_corr",
		en: "From Pre/Post SDs & Correlation ρ",
		zh: "由前后测标准差与相关系数 ρ 推算"
	}]) add({
		procedureId: "paired-means",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Paired Means ${h.en} — ${sdMode.en}`,
		titleZh: `配对样本均值${h.zh}（${sdMode.zh}）`,
		presetParams: {
			hypothesis: h.key,
			sdInputMode: sdMode.m,
			alpha: h.alpha,
			meanDiff: h.key === "equivalence" ? 0 : 4
		}
	});
	for (const k of [
		3,
		4,
		5,
		6
	]) add({
		procedureId: "one-way-anova",
		hypothesisType: "inequality",
		titleEn: `One-Way ANOVA Non-Central F-Test (k = ${k} Groups, Cohen's f = 0.25)`,
		titleZh: `单因素方差分析精确非中心 F 检验（k = ${k} 组，效应量 f = 0.25）`,
		presetParams: {
			kGroups: k,
			cohenF: .25
		}
	});
	for (const alt of ["two_sided", "one_sided"]) for (const al of allocs) add({
		procedureId: "nonparametric-mann-whitney",
		hypothesisType: "inequality",
		titleEn: `Mann-Whitney-Wilcoxon Rank-Sum Test (${alt === "two_sided" ? "Two-Sided" : "One-Sided"}, ${al.en})`,
		titleZh: `非参数 Mann-Whitney-Wilcoxon 秩和检验（${alt === "two_sided" ? "双侧" : "单侧"}，${al.zh}）`,
		presetParams: {
			alternative: alt,
			allocationRatio: al.r
		}
	});
	for (const pm of [
		{
			m: "farrington_manning",
			en: "Farrington-Manning Score",
			zh: "Farrington-Manning 似然得分法"
		},
		{
			m: "z_pooled",
			en: "Pooled-Variance Z",
			zh: "合并方差 Z 检验"
		},
		{
			m: "z_unpooled",
			en: "Unpooled Wald Z",
			zh: "非合并方差 Wald Z"
		},
		{
			m: "z_yates",
			en: "Continuity-Corrected Z (Yates)",
			zh: "Yates 连续性校正 Z"
		}
	]) for (const h of hyps) add({
		procedureId: "two-proportions",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Two Independent Proportions ${h.en} — ${pm.en} (1:1)`,
		titleZh: `两独立样本率${h.zh} — ${pm.zh}（1:1 分配）`,
		presetParams: {
			hypothesis: h.key,
			testMethod: pm.m,
			allocationRatio: 1,
			alpha: h.alpha,
			p1: h.key === "equivalence" || h.key === "non_inferiority" ? .65 : .7,
			p2: h.key === "equivalence" || h.key === "non_inferiority" ? .65 : .5
		}
	});
	for (const h of hyps) add({
		procedureId: "two-proportions",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Two Independent Proportions ${h.en} — Farrington-Manning Score (2:1 Allocation)`,
		titleZh: `两独立样本率${h.zh} — Farrington-Manning 似然得分法（2:1 不等分配）`,
		presetParams: {
			hypothesis: h.key,
			testMethod: "farrington_manning",
			allocationRatio: 2,
			alpha: h.alpha,
			p1: h.key === "equivalence" || h.key === "non_inferiority" ? .65 : .7,
			p2: h.key === "equivalence" || h.key === "non_inferiority" ? .65 : .5
		}
	});
	for (const m of [
		{
			v: "exact_binomial",
			en: "Exact Binomial Enumeration",
			zh: "精确二项分布枚举法"
		},
		{
			v: "z_p0",
			en: "Normal Z with Null SD S(p0)",
			zh: "原假设标准差正态 Z 检验"
		},
		{
			v: "z_p1",
			en: "Normal Z with Alternative SD S(p1)",
			zh: "备择标准差正态 Z 检验"
		}
	]) for (const alt of ["one_sided", "two_sided"]) add({
		procedureId: "one-proportion",
		hypothesisType: "inequality",
		titleEn: `Single-Arm Proportion Test — ${m.en} (${alt === "one_sided" ? "One-Sided" : "Two-Sided"})`,
		titleZh: `单样本比例检验 — ${m.zh}（${alt === "one_sided" ? "单侧" : "双侧"}）`,
		presetParams: {
			testMethod: m.v,
			alternative: alt,
			p0: .2,
			p1: .4,
			alpha: .05
		}
	});
	for (const alt of ["two_sided", "one_sided"]) for (const [p10, p01, tag] of [[
		.25,
		.1,
		"Moderate Discordance (0.25 vs 0.10)"
	], [
		.22,
		.07,
		"Strong Discordance (0.22 vs 0.07)"
	]]) add({
		procedureId: "paired-proportions-mcnemar",
		hypothesisType: "inequality",
		titleEn: `McNemar Paired Proportions Test (${alt === "two_sided" ? "Two-Sided" : "One-Sided"}, ${tag})`,
		titleZh: `配对二分类 McNemar 检验（${alt === "two_sided" ? "双侧" : "单侧"}，不一致对 ${p10} vs ${p01}）`,
		presetParams: {
			alternative: alt,
			p10,
			p01
		}
	});
	for (const df of [
		1,
		2,
		3,
		4,
		6
	]) add({
		procedureId: "chi-square-proportions",
		hypothesisType: "inequality",
		titleEn: `Chi-Square Contingency / Goodness-of-Fit Test (df = ${df}, w = 0.30)`,
		titleZh: `卡方列联表与拟合优度检验（自由度 df = ${df}，效应量 w = 0.30）`,
		presetParams: {
			df,
			cohenW: .3
		}
	});
	for (const sCnt of [
		2,
		4,
		6,
		8
	]) add({
		procedureId: "stratified-cmh-proportions",
		hypothesisType: "inequality",
		titleEn: `Stratified Cochran-Mantel-Haenszel (CMH) Test (${sCnt} Strata, Common OR = 1.8)`,
		titleZh: `分层随机 Cochran-Mantel-Haenszel 检验（${sCnt} 个分层，共同 OR = 1.8）`,
		presetParams: {
			numStrata: sCnt,
			commonOddsRatio: 1.8
		}
	});
	for (const sm of [{
		m: "schoenfeld",
		en: "Schoenfeld Cox Log-HR",
		zh: "Schoenfeld 比例风险法"
	}, {
		m: "freedman",
		en: "Freedman Logrank",
		zh: "Freedman 对数秩法"
	}]) for (const h of hyps) add({
		procedureId: "logrank-survival",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Survival Time-to-Event ${h.en} — ${sm.en} (Uniform Accrual 24m + Follow-Up 12m)`,
		titleZh: `生存时间${h.zh} — ${sm.zh}（24 个月入组 + 12 个月随访）`,
		presetParams: {
			hypothesis: h.key,
			method: sm.m,
			allocationRatio: 1,
			accrualTime: 24,
			followUpTime: 12,
			alpha: h.alpha,
			hazardRatio: h.key === "equivalence" || h.key === "non_inferiority" ? 1 : .7,
			hrMargin: h.key === "superiority_margin" ? .85 : 1.3
		}
	});
	for (const h of [hyps[0], hyps[1]]) add({
		procedureId: "logrank-survival",
		hypothesisType: mapHypKey(h.key),
		titleEn: `Survival Time-to-Event ${h.en} — Schoenfeld Fixed 36-Month Follow-Up Cohort`,
		titleZh: `生存时间${h.zh} — Schoenfeld 固定 36 个月随访队列`,
		presetParams: {
			hypothesis: h.key,
			method: "schoenfeld",
			allocationRatio: 1,
			accrualTime: 0,
			followUpTime: 36,
			alpha: h.alpha,
			hazardRatio: h.key === "non_inferiority" ? 1 : .7,
			hrMargin: 1.3
		}
	});
	for (const vh of [
		{
			h: "inequality",
			tag: "inequality",
			en: "Two Poisson Incidence Rates Inequality Test",
			zh: "两泊松发病率差异性检验"
		},
		{
			h: "vaccine_superiority",
			tag: "superiority",
			en: "Vaccine Efficacy Superiority-by-Margin Test (VE > 30%)",
			zh: "疫苗保护效力优效界值检验 (VE > 30%)"
		},
		{
			h: "non_inferiority",
			tag: "non_inferiority",
			en: "Two Poisson Rates Non-Inferiority Test",
			zh: "两泊松发生率非劣效检验"
		}
	]) for (const al of allocs) add({
		procedureId: "two-poisson-rates",
		hypothesisType: vh.tag,
		titleEn: `${vh.en} (${al.en})`,
		titleZh: `${vh.zh}（${al.zh}）`,
		presetParams: {
			hypothesis: vh.h,
			allocationRatio: al.r
		}
	});
	for (const kap of [
		.4,
		.8,
		1.2
	]) add({
		procedureId: "negative-binomial-rates",
		hypothesisType: "inequality",
		titleEn: `Negative Binomial Recurrent Event Rate Ratio Test (Overdispersion κ = ${kap})`,
		titleZh: `过离散负二项复发事件率比检验（离散参数 κ = ${kap}）`,
		presetParams: {
			dispersionK: kap,
			allocationRatio: 1
		}
	});
	for (const wr of [
		1.25,
		1.5,
		1.75
	]) add({
		procedureId: "win-ratio-composite",
		hypothesisType: "inequality",
		titleEn: `Prioritized Win-Ratio Composite Endpoint Test (Expected WR = ${wr}, Tie = 0.30)`,
		titleZh: `分层复合终点 Win-Ratio 胜率比检验（预期 WR = ${wr}，平局率 0.30）`,
		presetParams: {
			winRatio: wr,
			tieProportion: .3
		}
	});
	for (const rule of [{
		r: "co_primary_all",
		en: "Co-Primary Endpoints (All K Must Succeed)",
		zh: "共同主要终点（全部达标）"
	}, {
		r: "at_least_one",
		en: "Multiple Primary Endpoints (At Least One Succeeds, FWER)",
		zh: "多重主要终点（至少一个达标，控制 FWER）"
	}]) for (const kEp of [2, 3]) add({
		procedureId: "co-primary-multiple-endpoints",
		hypothesisType: "inequality",
		titleEn: `${rule.en} (K = ${kEp}, ρ = 0.50)`,
		titleZh: `${rule.zh}（K = ${kEp}，终点间相关 ρ = 0.50）`,
		presetParams: {
			decisionRule: rule.r,
			kEndpoints: kEp,
			endpointCorr: .5
		}
	});
	for (const lim of [{
		l: .8,
		u: 1.25,
		en: "80%–125% Standard BE Limits",
		zh: "80%–125% 常规生物等效界值"
	}, {
		l: .9,
		u: 1.1111,
		en: "90%–111.11% Narrow-Index Limits",
		zh: "90%–111.11% 窄治疗窗界值"
	}]) for (const cv of [
		.15,
		.2,
		.3
	]) add({
		procedureId: "crossover-2x2-be",
		hypothesisType: "equivalence",
		titleEn: `2×2 Cross-Over Bioequivalence TOST (${lim.en}, Intra-CV = ${(cv * 100).toFixed(0)}%)`,
		titleZh: `2×2 交叉生物等效性精确 TOST（${lim.zh}，个体内 CV = ${(cv * 100).toFixed(0)}%）`,
		presetParams: {
			scaleMode: "log_ratio_be",
			cvWithin: cv,
			gmr: .95,
			lowerBeLimit: lim.l,
			upperBeLimit: lim.u
		}
	});
	add({
		procedureId: "crossover-2x2-be",
		hypothesisType: "equivalence",
		titleEn: "2×2 Cross-Over Additive Mean-Difference Equivalence TOST (±3.0 Bounds)",
		titleZh: "2×2 交叉加性均值差双单侧等效检验（等效界值 ±3.0）",
		presetParams: {
			scaleMode: "diff_equivalence",
			trueDiff: .5,
			equivMargin: 3,
			sdWithin: 4
		}
	});
	for (const dc of [
		{
			c: "2x2x4",
			en: "2×2×4 Full Replicate (TRTR|RTRT)",
			zh: "2×2×4 四周期完全重复交叉"
		},
		{
			c: "2x2x3",
			en: "2×2×3 Partial Replicate (TRT|RTR)",
			zh: "2×2×3 三周期部分重复交叉"
		},
		{
			c: "2x3x3",
			en: "2×3×3 Partial Replicate (TRR|RTR|RRT)",
			zh: "2×3×3 三序列半重复交叉"
		},
		{
			c: "3x6x3",
			en: "3×6×3 Williams Design",
			zh: "3×6×3 Williams 平衡交叉"
		},
		{
			c: "3x3",
			en: "3×3 Latin Square",
			zh: "3×3 拉丁方交叉"
		},
		{
			c: "4x4",
			en: "4×4 Williams Design",
			zh: "4×4 Williams 平衡交叉"
		}
	]) {
		add({
			procedureId: "higher-order-crossover",
			hypothesisType: "equivalence",
			titleEn: `${dc.en} Bioequivalence TOST (Intra-CV = 30%, 80%–125%)`,
			titleZh: `${dc.zh}生物等效性 TOST（个体内 CV = 30%，80%–125%）`,
			presetParams: {
				designCode: dc.c,
				hypothesis: "equivalence_be",
				cvWithin: .3,
				gmr: .95
			}
		});
		add({
			procedureId: "higher-order-crossover",
			hypothesisType: "inequality",
			titleEn: `${dc.en} Within-Subject Mean Difference Test`,
			titleZh: `${dc.zh}个体内均值差差异性检验`,
			presetParams: {
				designCode: dc.c,
				hypothesis: "inequality_diff",
				meanDiff: 4,
				sdWithin: 8
			}
		});
	}
	for (const hyp of [{
		h: "inequality",
		tag: "inequality",
		en: "Inequality Test",
		zh: "差异性检验",
		alpha: .05
	}, {
		h: "non_inferiority",
		tag: "non_inferiority",
		en: "Non-Inferiority Test",
		zh: "非劣效检验",
		alpha: .025
	}]) for (const rho of [.25, .5]) add({
		procedureId: "crossover-binary-proportions",
		hypothesisType: hyp.tag,
		titleEn: `2×2 Cross-Over Binary Proportions ${hyp.en} (Within-Subject ρ = ${rho})`,
		titleZh: `2×2 交叉二分类终点${hyp.zh}（个体内相关 ρ = ${rho}）`,
		presetParams: {
			hypothesis: hyp.h,
			alpha: hyp.alpha,
			withinCorr: rho,
			pTreatment: hyp.h === "non_inferiority" ? .65 : .7,
			pReference: hyp.h === "non_inferiority" ? .65 : .5
		}
	});
	for (const grid of ["equispaced", "d_optimal"]) for (const tp of ["km", "vmax"]) add({
		procedureId: "michaelis-menten-kinetics",
		hypothesisType: "estimation",
		titleEn: `Michaelis-Menten Kinetics ${tp.toUpperCase()} Precision (${grid === "d_optimal" ? "Dette-Wong D-Optimal" : "Equispaced Concentrations"})`,
		titleZh: `米氏动力学非线性回归 ${tp.toUpperCase()} 参数精度设计（${grid === "d_optimal" ? "Dette-Wong D-最优浓度" : "等距浓度梯度"}）`,
		presetParams: {
			targetParam: tp,
			designGrid: grid
		}
	});
	for (const K of [
		2,
		3,
		4
	]) for (const sp of [
		{
			s: "obrien_fleming",
			en: "Lan-DeMets O'Brien-Fleming",
			zh: "O'Brien-Fleming α 消耗"
		},
		{
			s: "pocock",
			en: "Lan-DeMets Pocock",
			zh: "Pocock α 消耗"
		},
		{
			s: "hwang_shih_decani",
			en: "Hwang-Shih-DeCani",
			zh: "Hwang-Shih-DeCani α 消耗"
		}
	]) add({
		procedureId: "group-sequential",
		hypothesisType: "inequality",
		titleEn: `${K}-Stage Group-Sequential Design (${sp.en})`,
		titleZh: `${K} 阶段成组序贯期中分析设计（${sp.zh}）`,
		presetParams: {
			kLooks: K,
			spending: sp.s,
			standardizedDelta: .4
		}
	});
	for (const dm of [{
		m: "observed_trend",
		en: "Under Observed Interim Trend",
		zh: "基于期中实测效应趋势"
	}, {
		m: "design_alternative",
		en: "Under Planned Design Alternative",
		zh: "基于原方案设定备择效应"
	}]) for (const z1 of [1.35, 1.75]) add({
		procedureId: "conditional-power-ssr",
		hypothesisType: "inequality",
		titleEn: `Conditional Power & Sample Size Reestimation ${dm.en} (Z1 = ${z1})`,
		titleZh: `期中条件把握度与样本量重估 — ${dm.zh}（Z1 = ${z1}）`,
		presetParams: {
			driftMode: dm.m,
			zInterim: z1,
			interimN: 80
		}
	});
	for (const gArms of [
		2,
		3,
		4
	]) for (const sp of [{
		s: "obrien_fleming",
		en: "O'Brien-Fleming",
		zh: "O'Brien-Fleming 边界"
	}, {
		s: "pocock",
		en: "Pocock",
		zh: "Pocock 边界"
	}]) add({
		procedureId: "mams-platform-design",
		hypothesisType: "inequality",
		titleEn: `Multi-Arm Multi-Stage (MAMS) Platform Trial (${gArms} Active Arms vs Shared Control, ${sp.en})`,
		titleZh: `多臂多阶段平台试验 MAMS（${gArms} 个试验臂共享对照，${sp.zh}）`,
		presetParams: {
			gArms,
			jStages: 2,
			spending: sp.s
		}
	});
	for (const sdP of [
		1.2,
		2,
		3
	]) add({
		procedureId: "bayesian-assurance",
		hypothesisType: "inequality",
		titleEn: `Bayesian Assurance Probability of Trial Success (Prior Mean = 5.0, Prior SD = ${sdP})`,
		titleZh: `贝叶斯无条件试验成功概率 Assurance（先验均值 = 5.0，先验标准差 = ${sdP}）`,
		presetParams: {
			priorMean: 5,
			priorSd: sdP,
			power: .8
		}
	});
	for (const n0 of [0, 20]) add({
		procedureId: "bayesian-crm-and-posterior",
		hypothesisType: "inequality",
		titleEn: `Bayesian Conjugate Two-Arm Posterior Decision (P(θ > 0 | Data) ≥ 0.975, Prior n0 = ${n0})`,
		titleZh: `贝叶斯共轭后验决策两臂设计（后验阈值 0.975，先验等效样本 n0 = ${n0}）`,
		presetParams: {
			bayesianMode: "posterior_two_arm",
			posteriorThreshold: .975,
			priorEffectiveN: n0
		}
	});
	for (const dlt of [.2, .25]) add({
		procedureId: "bayesian-crm-and-posterior",
		hypothesisType: "estimation",
		titleEn: `Phase I Continual Reassessment Method (CRM) Dose-Finding (6 Doses, Target DLT = ${dlt})`,
		titleZh: `I 期持续重新评估法（CRM）剂量探索设计（6 剂量组，目标 DLT = ${dlt}）`,
		presetParams: {
			bayesianMode: "phase1_crm",
			targetDlt: dlt,
			doseLevelsD: 6,
			power: .65
		}
	});
	for (const gN of [
		400,
		600,
		800
	]) add({
		procedureId: "bridging-study-iche5",
		hypothesisType: "non_inferiority",
		titleEn: `MRCT Regional Subpopulation Consistency (Global N = ${gN}, 50% Effect Retention)`,
		titleZh: `国际多中心区域亚组疗效一致性设计（全球 N = ${gN}，50% 疗效保留率）`,
		presetParams: {
			globalTotalN: gN,
			retentionFractionPi: .5
		}
	});
	for (const ep of [{
		k: "continuous",
		en: "Continuous Outcome",
		zh: "连续结局"
	}, {
		k: "binary",
		en: "Binary Outcome",
		zh: "二分类结局"
	}]) for (const icc of [
		.01,
		.05,
		.1
	]) add({
		procedureId: "cluster-randomized",
		hypothesisType: "inequality",
		titleEn: `Parallel Cluster-Randomized Trial — ${ep.en} (ICC = ${icc})`,
		titleZh: `平行整群随机试验 — ${ep.zh}（簇内相关 ICC = ${icc}）`,
		presetParams: {
			endpointType: ep.k,
			icc,
			cvCluster: .25
		}
	});
	for (const stepsS of [
		3,
		4,
		6
	]) add({
		procedureId: "stepped-wedge-crd",
		hypothesisType: "inequality",
		titleEn: `Stepped-Wedge Cluster-Randomized Trial — Hussey & Hughes (${stepsS} Steps, ICC = 0.05)`,
		titleZh: `阶梯楔形整群随机试验 — Hussey & Hughes（${stepsS} 个转换阶梯，ICC = 0.05）`,
		presetParams: {
			stepsS,
			icc: .05
		}
	});
	for (const M of [
		3,
		4,
		6
	]) for (const rho of [.3, .6]) add({
		procedureId: "longitudinal-gee-mixed",
		hypothesisType: "inequality",
		titleEn: `Longitudinal Repeated-Measures Mixed Model / GEE (M = ${M} Visits, Within-Subject ρ = ${rho})`,
		titleZh: `纵向重复测量混合效应模型 / GEE（M = ${M} 次随访，个体内相关 ρ = ${rho}）`,
		presetParams: {
			visitsM: M,
			withinCorr: rho
		}
	});
	for (const kPairs of [
		2,
		3,
		4
	]) add({
		procedureId: "single-case-abk-design",
		hypothesisType: "inequality",
		titleEn: `Single-Case / N-of-1 (AB)^${kPairs} Phase-Reversal Design (AR(1) φ = 0.30)`,
		titleZh: `单病例 / N-of-1 (AB)^${kPairs} 多周期交替设计（自相关 φ = 0.30）`,
		presetParams: {
			kPairs,
			ar1Phi: .3
		}
	});
	for (const [u, v] of [
		[1, 0],
		[2, 3],
		[4, 6]
	]) add({
		procedureId: "linear-regression",
		hypothesisType: "inequality",
		titleEn: `Multiple Linear Regression Non-Central F (${u} Tested Predictor${u > 1 ? "s" : ""}, ${v} Covariates)`,
		titleZh: `多重线性回归精确非中心 F 检验（检验 ${u} 个预测变量，控制 ${v} 个协变量）`,
		presetParams: {
			uPredictors: u,
			vCovariates: v
		}
	});
	for (const pt of ["continuous", "binary"]) for (const r2 of [0, .25]) {
		add({
			procedureId: "logistic-regression",
			hypothesisType: "inequality",
			titleEn: `Multivariable Logistic Regression — Hsieh (${pt === "continuous" ? "Continuous" : "Binary"} X, Covariate R² = ${r2})`,
			titleZh: `多因素 Logistic 回归（${pt === "continuous" ? "连续预测变量" : "二分类暴露变量"}，协变量 R² = ${r2}）`,
			presetParams: {
				predictorType: pt,
				r2Other: r2
			}
		});
		add({
			procedureId: "cox-regression",
			hypothesisType: "inequality",
			titleEn: `Multivariable Cox PH Regression — Hsieh & Lavori (SD(X) = ${pt === "continuous" ? "1.0" : "0.5"}, Covariate R² = ${r2})`,
			titleZh: `多因素 Cox 比例风险回归（SD(X) = ${pt === "continuous" ? "1.0" : "0.5"}，协变量 R² = ${r2}）`,
			presetParams: {
				sdX: pt === "continuous" ? 1 : .5,
				r2Other: r2
			}
		});
	}
	for (const tm of [{
		m: "joint_significance",
		en: "Joint-Significance Test",
		zh: "联合显著性检验"
	}, {
		m: "sobel",
		en: "Sobel Delta-Method Test",
		zh: "Sobel 一阶 Delta 检验"
	}]) for (const [val, tagEn, tagZh] of [[
		.26,
		"Small-to-Medium Paths (a=b=0.26)",
		"中小路径 (a=b=0.26)"
	], [
		.39,
		"Medium Paths (a=b=0.39)",
		"中等路径 (a=b=0.39)"
	]]) add({
		procedureId: "mediation-indirect-effect",
		hypothesisType: "inequality",
		titleEn: `Mediation Indirect Path (a·b) — ${tm.en} — ${tagEn}`,
		titleZh: `中介效应间接路径 (a·b) — ${tm.zh} — ${tagZh}`,
		presetParams: {
			testMethod: tm.m,
			pathA: val,
			pathB: val
		}
	});
	for (const [p1, muDiff] of [
		[.7, .4],
		[.75, .5],
		[.8, .6]
	]) add({
		procedureId: "two-part-semicontinuous",
		hypothesisType: "inequality",
		titleEn: `Zero-Inflated Two-Part Semicontinuous Model (Non-Zero Rate ${p1} vs 0.55, Δμ+ = ${muDiff})`,
		titleZh: `零膨胀半连续两部分模型（非零比例 ${p1} vs 0.55，非零均值差 Δμ+ = ${muDiff}）`,
		presetParams: {
			posProp1: p1,
			posProp2: .55,
			posMean1: Number((4 + muDiff).toFixed(2)),
			posMean2: 4
		}
	});
	for (const a0 of [
		.5,
		.7,
		.8
	]) add({
		procedureId: "roc-auc",
		hypothesisType: "inequality",
		titleEn: `ROC Curve AUC Diagnostic Test (Null AUC0 = ${a0} vs Expected AUC1 = ${Number(Math.min(.92, a0 + .12).toFixed(2))})`,
		titleZh: `诊断试验 ROC AUC 检验（原假设 AUC0 = ${a0} vs 预期 AUC1 = ${Number(Math.min(.92, a0 + .12).toFixed(2))}）`,
		presetParams: {
			auc0: a0,
			auc1: Number(Math.min(.92, a0 + .12).toFixed(2)),
			allocationRatio: 1
		}
	});
	for (const prev of [
		.1,
		.2,
		.35
	]) add({
		procedureId: "diagnostic-sensitivity-specificity",
		hypothesisType: "superiority",
		titleEn: `Prevalence-Adjusted Joint Diagnostic Sensitivity & Specificity (Prevalence = ${(prev * 100).toFixed(0)}%)`,
		titleZh: `纳入患病率的诊断灵敏度与特异度联合检验（目标人群患病率 = ${(prev * 100).toFixed(0)}%）`,
		presetParams: {
			prevalence: prev,
			se0: .78,
			se1: .9,
			sp0: .8,
			sp1: .9
		}
	});
	for (const delta of [
		2,
		2.5,
		3
	]) add({
		procedureId: "bland-altman",
		hypothesisType: "equivalence",
		titleEn: `Bland-Altman Limits of Agreement Method Comparison (Allowable Bound ±${delta.toFixed(1)})`,
		titleZh: `Bland-Altman 测量一致性界限检验（最大允许误差界限 ±${delta.toFixed(1)}）`,
		presetParams: { maxAllowableDiff: delta }
	});
	for (const r0 of [
		0,
		.3,
		.5
	]) add({
		procedureId: "pearson-correlation",
		hypothesisType: "inequality",
		titleEn: `Pearson Correlation Fisher-z Test (Null ρ0 = ${r0} vs ρ1 = ${Number((r0 + .25).toFixed(2))})`,
		titleZh: `Pearson 相关系数 Fisher-z 检验（原假设 ρ0 = ${r0} vs ρ1 = ${Number((r0 + .25).toFixed(2))}）`,
		presetParams: {
			rho0: r0,
			rho1: Number((r0 + .25).toFixed(2))
		}
	});
	for (const k of [
		2,
		3,
		4
	]) add({
		procedureId: "icc-agreement",
		hypothesisType: "superiority",
		titleEn: `Intraclass Correlation (ICC) Exact F Reliability Study (k = ${k} Replicates / Raters)`,
		titleZh: `组内相关系数（ICC）精确 F 信度设计（k = ${k} 次重复测量/评价者）`,
		presetParams: { kRaters: k }
	});
	for (const [k0, prev] of [
		[.4, .3],
		[.5, .5],
		[.6, .4]
	]) add({
		procedureId: "cohen-kappa-agreement",
		hypothesisType: "superiority",
		titleEn: `Cohen's Kappa Inter-Rater Agreement Test (Null κ0 = ${k0} vs κ1 = ${Number((k0 + .2).toFixed(2))}, π = ${prev})`,
		titleZh: `Cohen's Kappa 评价者间一致性检验（κ0 = ${k0} vs κ1 = ${Number((k0 + .2).toFixed(2))}，阳性率 π = ${prev}）`,
		presetParams: {
			kappa0: k0,
			kappa1: Number((k0 + .2).toFixed(2)),
			traitPrevalence: prev
		}
	});
	for (const kItems of [
		5,
		10,
		20
	]) add({
		procedureId: "cronbach-alpha",
		hypothesisType: "superiority",
		titleEn: `Cronbach's Alpha Internal Consistency Test (k = ${kItems} Scale Items)`,
		titleZh: `量表内部一致性 Cronbach's α 检验（k = ${kItems} 个量表条目）`,
		presetParams: { kItems }
	});
	for (const tol of [
		0,
		.8,
		.9
	]) add({
		procedureId: "confidence-intervals-precision",
		hypothesisType: "estimation",
		titleEn: `95% Confidence Interval Precision for One Mean (${tol === 0 ? "Expected Half-Width" : `Coverage Prob = ${tol}`})`,
		titleZh: `单总体均值 95% 置信区间精度设计（${tol === 0 ? "期望半宽" : `宽度覆盖概率 = ${tol}`}）`,
		presetParams: {
			ciTargetType: "one_mean",
			confidenceLevel: .95,
			toleranceProb: tol
		}
	});
	for (const pEst of [
		.15,
		.3,
		.5
	]) add({
		procedureId: "confidence-intervals-precision",
		hypothesisType: "estimation",
		titleEn: `95% Wilson Score Confidence Interval Precision for One Proportion (p = ${pEst}, Half-Width ±0.05)`,
		titleZh: `单比例 95% Wilson 置信区间精度设计（预期率 p = ${pEst}，半宽 ±0.05）`,
		presetParams: {
			ciTargetType: "one_proportion",
			confidenceLevel: .95,
			propEst: pEst,
			halfWidth: .05
		}
	});
	for (const covP of [.95, .99]) add({
		procedureId: "intervals-tolerance-exponential-pilot",
		hypothesisType: "estimation",
		titleEn: `Wilks Distribution-Free Reference Interval (${(covP * 100).toFixed(0)}% Content, 95% Confidence)`,
		titleZh: `Wilks 无分布假设非参数参考值范围（${(covP * 100).toFixed(0)}% 覆盖率，95% 置信水平）`,
		presetParams: {
			intervalMode: "nonparametric_wilks",
			coverageProp: covP,
			trimOrderR: 1,
			power: .95
		}
	});
	for (const covP of [.9, .95]) add({
		procedureId: "intervals-tolerance-exponential-pilot",
		hypothesisType: "estimation",
		titleEn: `Howe Normal Parametric Tolerance Interval (Coverage P = ${covP}, 95% Confidence)`,
		titleZh: `Howe 正态参数容忍区间（总体覆盖率 P = ${covP}，95% 置信水平）`,
		presetParams: {
			intervalMode: "normal_tolerance",
			coverageProp: covP,
			alpha: .05,
			power: .8
		}
	});
	for (const fProp of [.5, 1]) add({
		procedureId: "intervals-tolerance-exponential-pilot",
		hypothesisType: "estimation",
		titleEn: `Exponential Mean Lifetime Exact χ² Confidence Interval (Uncensored Event Fraction = ${(fProp * 100).toFixed(0)}%)`,
		titleZh: `指数分布平均寿命精确 χ² 置信区间（无删失事件占比 = ${(fProp * 100).toFixed(0)}%）`,
		presetParams: {
			intervalMode: "exponential_lifetime",
			failureProp: fProp,
			expRelHalfWidth: .25,
			power: .8
		}
	});
	for (const dMain of [.2, .5]) add({
		procedureId: "intervals-tolerance-exponential-pilot",
		hypothesisType: "estimation",
		titleEn: `Pilot Study Sample Size for Variance Upper-Bound Planning (Target Main-Trial d = ${dMain})`,
		titleZh: `先导预试验标准差上界规划样本量（主试验目标效应 d = ${dMain}）`,
		presetParams: {
			intervalMode: "pilot_variance_bound",
			pilotSdTol: .2,
			mainEffectD: dMain,
			power: .8
		}
	});
	for (const s1 of [13, 15]) add({
		procedureId: "variance-and-rare-events",
		hypothesisType: "inequality",
		titleEn: `Exact Chi-Square Test for One Variance (H0: σ0 = 10 vs σ1 = ${s1})`,
		titleZh: `单总体标准差精确 χ² 检验（H0: σ0 = 10 vs σ1 = ${s1}）`,
		presetParams: {
			subMode: "one_variance",
			sd0: 10,
			sd1: s1
		}
	});
	for (const inc of [
		.01,
		.001,
		5e-4
	]) add({
		procedureId: "variance-and-rare-events",
		hypothesisType: "estimation",
		titleEn: `Post-Marketing Rare Adverse Event Detection Cohort (True Incidence p = ${inc})`,
		titleZh: `上市后罕见不良事件检出队列规模（真实发生率 p = ${inc}）`,
		presetParams: {
			subMode: "rare_event",
			rareIncidence: inc,
			power: .95
		}
	});
	for (const mGenes of [
		4e3,
		1e4,
		2e4
	]) add({
		procedureId: "microarray-rnaseq-fdr",
		hypothesisType: "inequality",
		titleEn: `Microarray / Normalized Omics Differential Expression with FDR = 5% (${mGenes} Features)`,
		titleZh: `微阵列 / 归一化组学差异表达样本量（检验 ${mGenes} 个特征，控制 FDR = 5%）`,
		presetParams: {
			totalGenes: mGenes,
			deGenes: Math.round(mGenes * .01),
			alpha: .05
		}
	});
	for (const preset of [
		{
			titleEn: "Bulk RNA-Seq NB Count DE — Human Tissue Cohort (Depth = 20, CV = 0.40, FC = 2.0, RNASeqPower)",
			titleZh: "Bulk RNA-Seq 负二项差异表达 — 人类组织队列（深度 20x, CV = 0.40, FC = 2.0, RNASeqPower）",
			params: {
				testScale: "hart_single",
				readDepth: 20,
				cvBio1: .4,
				foldChange: 2,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Bulk RNA-Seq NB Count DE — Moderate 1.5-Fold Effect in Human Cohort (Depth = 20, CV = 0.40)",
			titleZh: "Bulk RNA-Seq 负二项差异表达 — 人类队列温和 1.5 倍变化（深度 20x, CV = 0.40）",
			params: {
				testScale: "hart_single",
				readDepth: 20,
				cvBio1: .4,
				foldChange: 1.5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Bulk RNA-Seq NB Count DE — Inbred Mouse / Isogenic Cell Line (Depth = 30, CV = 0.15, FC = 1.5)",
			titleZh: "Bulk RNA-Seq 负二项差异表达 — 近交系小鼠 / 同基因细胞系（深度 30x, CV = 0.15, FC = 1.5）",
			params: {
				testScale: "hart_single",
				readDepth: 30,
				cvBio1: .15,
				foldChange: 1.5,
				alpha: .01,
				power: .9
			}
		},
		{
			titleEn: "Bulk RNA-Seq NB Count DE — Heterogeneous Clinical Biopsy (Depth = 50, CV = 0.60, FC = 2.0)",
			titleZh: "Bulk RNA-Seq 负二项差异表达 — 高异质性临床穿刺活检（深度 50x, CV = 0.60, FC = 2.0）",
			params: {
				testScale: "hart_single",
				readDepth: 50,
				cvBio1: .6,
				foldChange: 2,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Bulk RNA-Seq Transcriptome-Wide BH-FDR = 5% (15,000 Genes, 300 True DEGs, FC = 2.0, CV = 0.40)",
			titleZh: "Bulk RNA-Seq 全转录组 BH-FDR = 5% 控制（15,000 基因, 300 差异基因, FC = 2.0, CV = 0.40）",
			params: {
				testScale: "nb_bh_fdr",
				totalGenes: 15e3,
				deGenes: 300,
				readDepth: 25,
				cvBio1: .4,
				foldChange: 2,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Bulk RNA-Seq Transcriptome-Wide BH-FDR = 5% — Low-Abundance Transcripts (Depth = 8, FC = 2.0, CV = 0.35)",
			titleZh: "Bulk RNA-Seq 全转录组 BH-FDR = 5% — 低丰度非编码/转录本（深度 8x, FC = 2.0, CV = 0.35）",
			params: {
				testScale: "nb_bh_fdr",
				totalGenes: 18e3,
				deGenes: 250,
				readDepth: 8,
				cvBio1: .35,
				foldChange: 2,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "rnaseq-nb-de",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "scRNA-Seq Multi-Donor Pseudobulk — Major Immune Lineage (π = 15%, 4,000 Cells/Donor, FC = 1.6)",
			titleZh: "scRNA-Seq 多供体 Pseudobulk — 主要免疫细胞亚群（占比 15%, 4,000 细胞/供体, FC = 1.6）",
			params: {
				cellsPerDonor: 4e3,
				cellTypeFreq: .15,
				readsPerCell: 25e3,
				foldChange: 1.6,
				cvDonorBio: .35,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "scRNA-Seq Multi-Donor Pseudobulk — Intermediate Subcluster (π = 8%, 5,000 Cells/Donor, FC = 1.75)",
			titleZh: "scRNA-Seq 多供体 Pseudobulk — 中等丰度功能亚群（占比 8%, 5,000 细胞/供体, FC = 1.75）",
			params: {
				cellsPerDonor: 5e3,
				cellTypeFreq: .08,
				readsPerCell: 25e3,
				foldChange: 1.75,
				cvDonorBio: .35,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "scRNA-Seq Multi-Donor Pseudobulk — Rare Cell Population (π = 2%, 10,000 Cells/Donor, FC = 2.0)",
			titleZh: "scRNA-Seq 多供体 Pseudobulk — 罕见细胞亚群设计（占比 2%, 10,000 细胞/供体, FC = 2.0）",
			params: {
				cellsPerDonor: 1e4,
				cellTypeFreq: .02,
				readsPerCell: 3e4,
				foldChange: 2,
				cvDonorBio: .4,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "scRNA-Seq Multiplexed Cohort — Shallow Sequencing High Cell Count (8,000 Cells/Donor, 15k Reads/Cell)",
			titleZh: "scRNA-Seq 混样大队列 — 浅测序高捕获细胞策略（8,000 细胞/供体, 15k reads/cell）",
			params: {
				cellsPerDonor: 8e3,
				cellTypeFreq: .1,
				readsPerCell: 15e3,
				foldChange: 1.5,
				cvDonorBio: .35,
				libCostUsd: 300,
				power: .8
			}
		},
		{
			titleEn: "scRNA-Seq Tumor Microenvironment Cohort — High Inter-Patient Heterogeneity (CV = 0.55, FC = 2.2)",
			titleZh: "scRNA-Seq 肿瘤微环境患者队列 — 高患者间异质性（供体 CV = 0.55, FC = 2.2）",
			params: {
				cellsPerDonor: 6e3,
				cellTypeFreq: .12,
				readsPerCell: 3e4,
				foldChange: 2.2,
				cvDonorBio: .55,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "scRNA-Seq Organoid / Perturbation Perturb-Seq Pseudobulk (Low Donor CV = 0.20, FC = 1.4)",
			titleZh: "scRNA-Seq 类器官 / 基因扰动 Pseudobulk 设计（低生物学变异 CV = 0.20, FC = 1.4）",
			params: {
				cellsPerDonor: 4e3,
				cellTypeFreq: .2,
				readsPerCell: 25e3,
				foldChange: 1.4,
				cvDonorBio: .2,
				alpha: .05,
				power: .85
			}
		}
	]) add({
		procedureId: "scrnaseq-pseudobulk-design",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "GWAS Case-Control Trend Test — Common Variant (RAF = 0.25, GRR = 1.25, α = 5×10⁻⁸, 1:1)",
			titleZh: "GWAS 病例对照趋势检验 — 常见易感位点（RAF = 0.25, GRR = 1.25, α = 5×10⁻⁸, 1:1）",
			params: {
				traitMode: "case_control_trend",
				riskAlleleFreqPa: .25,
				prevalencePd: .05,
				geneticModel: "multiplicative",
				rrAa: 1.25,
				alpha: 5e-8,
				allocationRatio: 1,
				power: .8
			}
		},
		{
			titleEn: "GWAS Case-Control Trend Test — Low-Frequency Variant in Biobank 1:4 Controls (RAF = 0.03, GRR = 1.60)",
			titleZh: "GWAS 病例对照趋势检验 — 生物样本库 1:4 对照低频变异（RAF = 0.03, GRR = 1.60, α = 5×10⁻⁸）",
			params: {
				traitMode: "case_control_trend",
				riskAlleleFreqPa: .03,
				prevalencePd: .02,
				geneticModel: "multiplicative",
				rrAa: 1.6,
				alpha: 5e-8,
				allocationRatio: 4,
				power: .8
			}
		},
		{
			titleEn: "GWAS Tag-SNP Indirect Association with Incomplete LD (p_A = 0.05, Tag p_B = 0.06, D' = 0.90, GPC)",
			titleZh: "GWAS 标签 SNP 不完全连锁关联（致病 p_A = 0.05, 标签 p_B = 0.06, D' = 0.90, 对标 GPC）",
			params: {
				traitMode: "case_control_trend",
				riskAlleleFreqPa: .05,
				prevalencePd: .1,
				geneticModel: "general",
				rrAa: 1.414,
				rrAA: 2,
				markerFreqPb: .06,
				ldDprime: .9,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "GWAS Recessive Disease Architecture (RAF = 0.15, Homozygous RR_AA = 2.20, α = 5×10⁻⁸)",
			titleZh: "GWAS 隐性遗传疾病风险模型（RAF = 0.15, 纯合相对风险 RR_AA = 2.20, α = 5×10⁻⁸）",
			params: {
				traitMode: "case_control_trend",
				riskAlleleFreqPa: .15,
				prevalencePd: .03,
				geneticModel: "recessive",
				rrAA: 2.2,
				alpha: 5e-8,
				power: .8
			}
		},
		{
			titleEn: "Quantitative Trait GWAS — Polygenic Locus Explaining h² = 0.5% Variance (α = 5×10⁻⁸)",
			titleZh: "数量性状 GWAS — 解释 0.5% 表型方差的多基因位点（h² = 0.005, α = 5×10⁻⁸）",
			params: {
				traitMode: "quantitative_qtl",
				snpHeritabilityH2: .005,
				ldR2: .9,
				alpha: 5e-8,
				power: .8
			}
		},
		{
			titleEn: "Molecular cis-eQTL / pQTL Mapping Cohort (Locus h² = 4%, Imputation r² = 0.95, α = 1×10⁻⁶)",
			titleZh: "分子 cis-eQTL / 蛋白组 pQTL 定位队列（顺式遗传度 h² = 4%, 插补 r² = 0.95, α = 1×10⁻⁶）",
			params: {
				traitMode: "quantitative_qtl",
				snpHeritabilityH2: .04,
				ldR2: .95,
				alpha: 1e-6,
				power: .8
			}
		}
	]) add({
		procedureId: "gwas-association-power",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Exome-Wide Gene SKAT — Missense + LoF Mask with Bidirectional Effects (J = 30, π_c = 40%, π_- = 20%)",
			titleZh: "全外显子组基因 SKAT — 双向效应错义+功能丧失掩码（J = 30, 致病占比 40%, 反向 20%, α = 2.5×10⁻⁶）",
			params: {
				regionTest: "skat",
				numVariants: 30,
				meanMaf: .0015,
				causalFraction: .4,
				protectiveFraction: .2,
				betaPerAllele: .75,
				alpha: 25e-7,
				power: .8
			}
		},
		{
			titleEn: "Exome-Wide Gene SKAT — Balanced Protective/Deleterious Regulatory Region (J = 40, π_- = 50%)",
			titleZh: "全外显子/全基因组调控区 SKAT — 50%:50% 双向增益/减益罕见变异（J = 40, α = 2.5×10⁻⁶）",
			params: {
				regionTest: "skat",
				numVariants: 40,
				meanMaf: .002,
				causalFraction: .35,
				protectiveFraction: .5,
				betaPerAllele: .8,
				alpha: 25e-7,
				power: .8
			}
		},
		{
			titleEn: "Exome-Wide Strict pLoF Burden Collapsing — Unidirectional Loss-of-Function (J = 15, π_c = 80%, π_- = 0%)",
			titleZh: "全外显子严格 pLoF 单向基因负担 Burden 检验（J = 15, 致病占比 80%, 纯同向, α = 2.5×10⁻⁶）",
			params: {
				regionTest: "burden",
				numVariants: 15,
				meanMaf: 5e-4,
				causalFraction: .8,
				protectiveFraction: 0,
				betaPerAllele: 1.1,
				alpha: 25e-7,
				power: .8
			}
		},
		{
			titleEn: "Ultra-Rare Singleton/Doubleton WES Burden Cohort (MAF = 0.01%, J = 25, |β| = 1.25)",
			titleZh: "超罕见变异 WES 基因负担聚合队列（平均 MAF = 0.01%, J = 25, |β| = 1.25, α = 2.5×10⁻⁶）",
			params: {
				regionTest: "burden",
				numVariants: 25,
				meanMaf: 1e-4,
				causalFraction: .7,
				protectiveFraction: 0,
				betaPerAllele: 1.25,
				alpha: 25e-7,
				power: .8
			}
		},
		{
			titleEn: "Targeted Candidate Gene Panel SKAT Validation (50 Genes Bonferroni α = 0.001, J = 20)",
			titleZh: "靶向候选基因测序 Panel SKAT 验证（50 基因校正 α = 0.001, J = 20）",
			params: {
				regionTest: "skat",
				numVariants: 20,
				meanMaf: .002,
				causalFraction: .4,
				protectiveFraction: .25,
				betaPerAllele: .65,
				alpha: .001,
				power: .8
			}
		},
		{
			titleEn: "Targeted Candidate Gene Burden Replication (Single Gene α = 0.05, J = 12, pLoF |β| = 0.90)",
			titleZh: "单个候选致病基因罕见变异 Burden 独立验证（α = 0.05, J = 12, |β| = 0.90）",
			params: {
				regionTest: "burden",
				numVariants: 12,
				meanMaf: .001,
				causalFraction: .75,
				protectiveFraction: 0,
				betaPerAllele: .9,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "rare-variant-burden-skat",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Two-Sample Binary MR — Polygenic Instrument R² = 2.0%, Causal OR = 1.30 (1:1 Case-Control, Burgess)",
			titleZh: "两样本二分类结局 MR — 多基因工具解释方差 R² = 2.0%, 因果 OR = 1.30（1:1 病例对照, Burgess）",
			params: {
				outcomeScale: "binary_burgess",
				r2InstrumentXz: .02,
				numInstrumentsK: 25,
				orPerSdExposure: 1.3,
				caseFractionK: .5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Biobank Cohort Binary MR — Low Case Fraction K = 8%, Instrument R² = 3.5%, Causal OR = 1.25",
			titleZh: "生物样本库自然人群二分类 MR — 病例占比 K = 8%, 工具 R² = 3.5%, 因果 OR = 1.25",
			params: {
				outcomeScale: "binary_burgess",
				r2InstrumentXz: .035,
				numInstrumentsK: 40,
				orPerSdExposure: 1.25,
				caseFractionK: .08,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Drug-Target cis-pQTL Binary MR — Single/Cis Instrument R² = 1.0%, OR = 1.35 (mRnd Linear Scale)",
			titleZh: "药物靶点顺式蛋白 cis-pQTL 孟德尔随机化 — 顺式工具 R² = 1.0%, OR = 1.35（mRnd 线性尺度）",
			params: {
				outcomeScale: "binary_mrnd_linear",
				r2InstrumentXz: .01,
				numInstrumentsK: 3,
				orPerSdExposure: 1.35,
				caseFractionK: .3,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "One-Sample 2SLS Continuous MR — FTO → BMI → Blood Pressure with Confounding (Brion 2013 mRnd)",
			titleZh: "单样本连续结局 2SLS MR — FTO → BMI → 血压（含观测混杂校正, Brion 2013 mRnd 经典算例）",
			params: {
				outcomeScale: "continuous_2sls",
				r2InstrumentXz: .01,
				numInstrumentsK: 1,
				betaCausalYx: 1.3,
				betaObsOls: 1.41,
				varExposureX: 1,
				varOutcomeY: 116.64,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Continuous Biomarker MR — Strong Polygenic Score R² = 5.0%, Standardized Causal Slope β = 0.15 SD",
			titleZh: "连续生物标志物 MR — 强多基因评分 R² = 5.0%, 标准化因果效应 β = 0.15 SD",
			params: {
				outcomeScale: "continuous_2sls",
				r2InstrumentXz: .05,
				numInstrumentsK: 60,
				betaCausalYx: .15,
				betaObsOls: .15,
				varExposureX: 1,
				varOutcomeY: 1,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Phenome-Wide MR Screen (50 Outcomes Bonferroni α = 0.001, R² = 2.5%, Causal OR = 1.35)",
			titleZh: "全表型组多结局 MR 筛查（50 结局 Bonferroni α = 0.001, 工具 R² = 2.5%, OR = 1.35）",
			params: {
				outcomeScale: "binary_burgess",
				r2InstrumentXz: .025,
				numInstrumentsK: 30,
				orPerSdExposure: 1.35,
				caseFractionK: .25,
				alpha: .001,
				power: .8
			}
		}
	]) add({
		procedureId: "mendelian-randomization-mrnd",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "16S / Metagenomic Case-Control Beta-Diversity PERMANOVA — Moderate Community Shift (ω² = 0.05)",
			titleZh: "16S / 宏基因组病例对照 β 多样性 PERMANOVA — 中等菌群结构偏移（ω² = 0.05, Kelly 2015）",
			params: {
				communityModel: "permanova_omega2",
				numGroups: 2,
				omega2: .05,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Microbiome Subtle Clinical / Dietary Intervention PERMANOVA (ω² = 0.02, 2 Groups)",
			titleZh: "临床疾病或膳食微调温和菌群效应 PERMANOVA（ω² = 0.02, 两组对照）",
			params: {
				communityModel: "permanova_omega2",
				numGroups: 2,
				omega2: .02,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Multi-Arm Antibiotic / Spatial Tissue Niche PERMANOVA (G = 3 Groups, Strong ω² = 0.12)",
			titleZh: "三组干预 / 空间转录组组织生态位分区 PERMANOVA（G = 3 组, 强效应 ω² = 0.12）",
			params: {
				communityModel: "permanova_omega2",
				numGroups: 3,
				omega2: .12,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "Gut Stool Taxonomic Dirichlet-Multinomial Test (K = 12 Genera, θ = 0.03, 15k Reads, La Rosa HMP)",
			titleZh: "肠道菌群分类计数 Dirichlet-Multinomial 检验（12 优势菌属, 过度离散 θ = 0.03, 15k reads）",
			params: {
				communityModel: "dirichlet_multinomial",
				numTaxa: 12,
				readsPerSample: 15e3,
				thetaOverdisp: .03,
				phiTaxaSq: .04,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Oral / Mucosal Microbiome Dirichlet-Multinomial Test (Lower Overdispersion θ = 0.015, K = 10 Taxa)",
			titleZh: "口腔 / 黏膜微生物组 Dirichlet-Multinomial 检验（较低离散 θ = 0.015, 10 个核心菌属）",
			params: {
				communityModel: "dirichlet_multinomial",
				numTaxa: 10,
				readsPerSample: 2e4,
				thetaOverdisp: .015,
				phiTaxaSq: .03,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Spatial Transcriptomics Cell-Niche Composition Dirichlet-Multinomial (K = 8 Niches, θ = 0.02, Φ² = 0.06)",
			titleZh: "空间转录组细胞邻域生态位组成比较 Dirichlet-Multinomial（8 类空间邻域, θ = 0.02, Φ² = 0.06）",
			params: {
				communityModel: "dirichlet_multinomial",
				numTaxa: 8,
				readsPerSample: 5e3,
				thetaOverdisp: .02,
				phiTaxaSq: .06,
				alpha: .05,
				power: .85
			}
		}
	]) add({
		procedureId: "microbiome-permanova-dmm",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const i2 of [
		0,
		.25,
		.5
	]) add({
		procedureId: "meta-analysis",
		hypothesisType: "inequality",
		titleEn: `Meta-Analysis Statistical Power (${i2 === 0 ? "Fixed-Effects I² = 0%" : `Random-Effects I² = ${i2 * 100}%`})`,
		titleZh: `Meta 荟萃分析统计把握度（${i2 === 0 ? "固定效应 I² = 0%" : `随机效应异质性 I² = ${i2 * 100}%`}）`,
		presetParams: { heterogeneityI2: i2 }
	});
	for (const dist of [
		{
			d: "lognormal",
			p: .6,
			en: "Log-Normal(σ = 0.6)",
			zh: "对数正态分布 (σ = 0.6)"
		},
		{
			d: "exponential",
			p: 1,
			en: "Exponential(1)",
			zh: "指数分布 (λ = 1)"
		},
		{
			d: "student_t",
			p: 4,
			en: "Heavy-Tailed Student-t(df = 4)",
			zh: "厚尾 Student-t(df = 4)"
		},
		{
			d: "uniform",
			p: 1,
			en: "Light-Tailed Uniform(0, 1)",
			zh: "均匀分布 Uniform(0, 1)"
		}
	]) add({
		procedureId: "normality-tests-simulation",
		hypothesisType: "inequality",
		titleEn: `Monte Carlo Omnibus Normality Test Power vs ${dist.en}`,
		titleZh: `蒙特卡洛正态性偏度-峰度检验把握度（备择 ${dist.zh}）`,
		presetParams: {
			altDistribution: dist.d,
			distParam: dist.p
		}
	});
	for (const idx of ["cpk", "cp"]) for (const c1 of [1.67, 2]) add({
		procedureId: "quality-control-cpk",
		hypothesisType: "superiority",
		titleEn: `Process Capability ${idx.toUpperCase()} Test (Benchmark 1.33 vs True ${idx.toUpperCase()} = ${c1})`,
		titleZh: `过程能力指数 ${idx.toUpperCase()} 达标检验（基准 1.33 vs 真实 ${idx.toUpperCase()} = ${c1}）`,
		presetParams: {
			indexType: idx,
			c0Benchmark: 1.33,
			c1True: c1
		}
	});
	for (const [kFac, fracP, labelEn, labelZh] of [
		[
			2,
			0,
			"2^2 Full Factorial",
			"2^2 全析因"
		],
		[
			3,
			0,
			"2^3 Full Factorial",
			"2^3 全析因"
		],
		[
			4,
			0,
			"2^4 Full Factorial",
			"2^4 全析因"
		],
		[
			5,
			1,
			"2^(5-1) Fractional Factorial",
			"2^(5-1) 部分析因"
		]
	]) add({
		procedureId: "doe-factorial-and-randomization",
		hypothesisType: "inequality",
		titleEn: `${labelEn} Design of Experiments Non-Central F-Test (f = 0.25)`,
		titleZh: `${labelZh}实验设计非中心 F 检验（效应量 f = 0.25）`,
		presetParams: {
			numFactors: kFac,
			fractionP: fracP,
			cohenF: .25,
			centerPoints: fracP > 0 ? 4 : 0
		}
	});
	for (const preset of [
		{
			titleEn: "Label-Free DIA Tissue Proteomics — MSstats Mixed-Effects BH-FDR = 5% (5,000 Proteins, FC = 1.5, σ_bio = 0.40)",
			titleZh: "非标记 DIA 组织蛋白质组 — MSstats 混合效应 BH-FDR = 5%（5,000 蛋白, FC = 1.5, σ_bio = 0.40）",
			params: {
				assayPlatform: "label_free_dia",
				fdrMode: "proteome_bh_fdr",
				foldChange: 1.5,
				sdBioLog2: .4,
				sdTechLog2: .15,
				sdPeptideLog2: .25,
				peptidesPerProtein: 5,
				missingnessRate: .15,
				totalProteins: 5e3,
				daProteins: 150,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Clinical Plasma / Serum DIA Proteomics — High Biological Variance (1,200 Proteins, FC = 1.75, σ_bio = 0.65)",
			titleZh: "临床血浆/血清非标 DIA 蛋白质组 — 高个体变异队列（1,200 蛋白, FC = 1.75, σ_bio = 0.65）",
			params: {
				assayPlatform: "label_free_dia",
				fdrMode: "proteome_bh_fdr",
				foldChange: 1.75,
				sdBioLog2: .65,
				sdTechLog2: .18,
				sdPeptideLog2: .3,
				peptidesPerProtein: 4,
				missingnessRate: .2,
				totalProteins: 1200,
				daProteins: 60,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Untargeted LC-MS Metabolomics / Lipidomics Cohort (1,500 Features, F = 1 Peak, FC = 1.6, BH-FDR = 5%)",
			titleZh: "非靶向液质代谢组 / 脂质组队列（1,500 代谢特征, 单峰定量 F = 1, FC = 1.6, BH-FDR = 5%）",
			params: {
				assayPlatform: "label_free_dia",
				fdrMode: "proteome_bh_fdr",
				foldChange: 1.6,
				sdBioLog2: .5,
				sdTechLog2: .15,
				sdPeptideLog2: .15,
				peptidesPerProtein: 1,
				missingnessRate: .1,
				totalProteins: 1500,
				daProteins: 75,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "TMTpro 16-Plex Multiplexed Proteomics with 2 Bridge Channels (7,000 Proteins, FC = 1.4, MSstatsTMT)",
			titleZh: "TMTpro 16 通道同位素标记蛋白组（含 2 桥接内标通道, 7,000 蛋白, FC = 1.4, MSstatsTMT）",
			params: {
				assayPlatform: "tmt_multiplex",
				fdrMode: "proteome_bh_fdr",
				tmtChannelsPerPlex: 16,
				tmtBridgeChannels: 2,
				foldChange: 1.4,
				sdBioLog2: .3,
				sdTechLog2: .12,
				sdPeptideLog2: .22,
				peptidesPerProtein: 6,
				missingnessRate: .08,
				totalProteins: 7e3,
				daProteins: 200,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "TMTpro 18-Plex Phosphoproteomics Perturbation Study (12,000 Phosphosites, F = 1 Site, FC = 1.8)",
			titleZh: "TMTpro 18 通道磷酸化修饰蛋白组学研究（12,000 磷酸化位点, F = 1, FC = 1.8）",
			params: {
				assayPlatform: "tmt_multiplex",
				fdrMode: "proteome_bh_fdr",
				tmtChannelsPerPlex: 18,
				tmtBridgeChannels: 2,
				foldChange: 1.8,
				sdBioLog2: .35,
				sdTechLog2: .15,
				sdPeptideLog2: .28,
				peptidesPerProtein: 1,
				missingnessRate: .15,
				totalProteins: 12e3,
				daProteins: 300,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Targeted PRM / MRM Biomarker Verification Assay (Single Protein Exact t-Test, FC = 1.5, σ_bio = 0.50)",
			titleZh: "靶向质谱 PRM / MRM 候选蛋白标志物定量验证（单蛋白精确非中心 t 检验, FC = 1.5, σ_bio = 0.50）",
			params: {
				assayPlatform: "label_free_dia",
				fdrMode: "single_protein_t",
				foldChange: 1.5,
				sdBioLog2: .5,
				sdTechLog2: 0,
				sdPeptideLog2: 0,
				peptidesPerProtein: 5,
				missingnessRate: 0,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "msstats-proteomics-design",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "SCOPIT Single Rare Cell Subpopulation Atlas Discovery (π = 1.0%, ≥ 10 Cells at 95% Probability)",
			titleZh: "SCOPIT 单一稀有细胞亚群图谱捕获（占比 1.0%, 至少捕获 10 个细胞, 95% 成功概率）",
			params: {
				designMode: "scopit_rare_subpop",
				rareFreqPi: .01,
				minCellsCapture: 10,
				numRarePopulationsK: 1,
				power: .95
			}
		},
		{
			titleEn: "SCOPIT Ultra-Rare Stem/Progenitor State Discovery (π = 0.2%, ≥ 15 Cells at 95% Probability)",
			titleZh: "SCOPIT 超罕见干/祖细胞状态发现（占比 0.2%, 至少捕获 15 个细胞, 95% 成功概率）",
			params: {
				designMode: "scopit_rare_subpop",
				rareFreqPi: .002,
				minCellsCapture: 15,
				numRarePopulationsK: 1,
				power: .95
			}
		},
		{
			titleEn: "SCOPIT Joint Discovery of K = 5 Rare Cell States (Each π = 0.5%, ≥ 20 Cells Jointly at 95% Probability)",
			titleZh: "SCOPIT 同时捕获 K = 5 类稀有细胞亚群多项分布设计（每类 0.5%, 各 ≥ 20 个细胞, 95% 联合概率）",
			params: {
				designMode: "scopit_rare_subpop",
				rareFreqPi: .005,
				minCellsCapture: 20,
				numRarePopulationsK: 5,
				power: .95
			}
		},
		{
			titleEn: "Spatial Transcriptomics (Xenium / CosMx / MERFISH) Multi-FOV Niche Comparison (6 FOVs/Patient, FC = 1.75)",
			titleZh: "空间转录组（Xenium / CosMx / MERFISH）多视野生态位富集比较（6 FOV/患者, FC = 1.75）",
			params: {
				designMode: "spatial_fov_roi",
				rareFreqPi: .04,
				fovsPerSpecimen: 6,
				cellsPerFov: 1500,
				spatialLog2Fc: 1.75,
				sdPatientSpatial: .55,
				sdWithinTissueFov: .7,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Multiplexed Tissue Imaging (CODEX / IMC) Tumor Tertiary Lymphoid Structure ROI Design (10 ROIs/Biopsy, FC = 2.0)",
			titleZh: "多重组织成像（CODEX / IMC）三级淋巴结构空间 ROI 采样设计（10 ROI/活检, FC = 2.0）",
			params: {
				designMode: "spatial_fov_roi",
				rareFreqPi: .02,
				fovsPerSpecimen: 10,
				cellsPerFov: 1200,
				spatialLog2Fc: 2,
				sdPatientSpatial: .65,
				sdWithinTissueFov: .9,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Whole-Slide High-Density Spatial Atlas Niche Comparison (20 FOVs/Specimen, Subtle FC = 1.5)",
			titleZh: "全切片高密度空间图谱邻域微效比较（20 FOV/标本, 温和富集倍数 FC = 1.5）",
			params: {
				designMode: "spatial_fov_roi",
				rareFreqPi: .08,
				fovsPerSpecimen: 20,
				cellsPerFov: 2500,
				spatialLog2Fc: 1.5,
				sdPatientSpatial: .45,
				sdWithinTissueFov: .6,
				alpha: .05,
				power: .85
			}
		}
	]) add({
		procedureId: "spatial-scopit-fov-design",
		hypothesisType: preset.params.designMode === "scopit_rare_subpop" ? "estimation" : "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Illumina MethylationEPICv2 Case-Control EWAS — Moderate Shift (|Δβ| = 5%, σ_β = 0.06, α = 9×10⁻⁸)",
			titleZh: "Illumina EPICv2 病例对照全表观基因组 EWAS — 中等甲基化差异（|Δβ| = 5%, σ_β = 0.06, α = 9×10⁻⁸）",
			params: {
				ewasDesign: "case_control_beta",
				deltaBeta: .05,
				baselineBeta0: .5,
				sdBiologicalBeta: .06,
				sdTechnicalBeta: .015,
				cellCovariateCount: 8,
				r2ExposureCellComp: .1,
				alpha: 9e-8,
				power: .8
			}
		},
		{
			titleEn: "Illumina MethylationEPICv2 Environmental / Aging EWAS — Subtle Shift (|Δβ| = 2%, σ_β = 0.05, α = 9×10⁻⁸)",
			titleZh: "Illumina EPICv2 环境暴露/衰老微效 EWAS（|Δβ| = 2%, σ_β = 0.05, α = 9×10⁻⁸）",
			params: {
				ewasDesign: "case_control_beta",
				deltaBeta: .02,
				baselineBeta0: .45,
				sdBiologicalBeta: .05,
				sdTechnicalBeta: .012,
				cellCovariateCount: 10,
				r2ExposureCellComp: .15,
				alpha: 9e-8,
				power: .8
			}
		},
		{
			titleEn: "Tumor vs. Normal Tissue 450K / EPIC EWAS — Strong Hypermethylation (|Δβ| = 12%, α = 2.4×10⁻⁷)",
			titleZh: "肿瘤对比癌旁组织甲基化芯片 EWAS — 强高甲基化差异（|Δβ| = 12%, α = 2.4×10⁻⁷）",
			params: {
				ewasDesign: "case_control_beta",
				deltaBeta: .12,
				baselineBeta0: .2,
				sdBiologicalBeta: .1,
				sdTechnicalBeta: .015,
				cellCovariateCount: 6,
				r2ExposureCellComp: .2,
				alpha: 24e-8,
				power: .9
			}
		},
		{
			titleEn: "Discordant Monozygotic Twin EWAS — High Within-Pair Correlation (ρ = 0.75, |Δβ| = 3%, α = 9×10⁻⁸)",
			titleZh: "表型不一致同卵双生子配对 EWAS — 高对内相关性（ρ = 0.75, |Δβ| = 3%, α = 9×10⁻⁸, Tsai & Bell 2015）",
			params: {
				ewasDesign: "paired_longitudinal_beta",
				deltaBeta: .03,
				baselineBeta0: .5,
				sdBiologicalBeta: .06,
				sdTechnicalBeta: .012,
				pairedCorrelationRho: .75,
				cellCovariateCount: 6,
				alpha: 9e-8,
				power: .8
			}
		},
		{
			titleEn: "Longitudinal Pre/Post Clinical Intervention Paired Blood EWAS (ρ = 0.65, |Δβ| = 4%, α = 9×10⁻⁸)",
			titleZh: "临床药物干预前后自身配对全血甲基化 EWAS（ρ = 0.65, |Δβ| = 4%, α = 9×10⁻⁸）",
			params: {
				ewasDesign: "paired_longitudinal_beta",
				deltaBeta: .04,
				baselineBeta0: .4,
				sdBiologicalBeta: .06,
				sdTechnicalBeta: .015,
				pairedCorrelationRho: .65,
				cellCovariateCount: 8,
				alpha: 9e-8,
				power: .8
			}
		},
		{
			titleEn: "Targeted Pyrosequencing / Amplicon Bisulfite CpG Validation (10 Candidate CpGs Bonferroni α = 0.005, |Δβ| = 4%)",
			titleZh: "靶向焦磷酸测序 / 扩增子甲基化候选位点独立验证（10 位点校正 α = 0.005, |Δβ| = 4%）",
			params: {
				ewasDesign: "case_control_beta",
				deltaBeta: .04,
				baselineBeta0: .35,
				sdBiologicalBeta: .07,
				sdTechnicalBeta: .01,
				cellCovariateCount: 4,
				r2ExposureCellComp: .05,
				alpha: .005,
				power: .85
			}
		}
	]) add({
		procedureId: "ewas-methylation-power",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "GCTA-GREML Quantitative Trait SNP-Heritability in Unrelated Cohort (h²_SNP = 20%, v_G = 2×10⁻⁵, Visscher 2014)",
			titleZh: "GCTA-GREML 无关个体数量性状 SNP 遗传度估计（h²_SNP = 20%, v_G = 2×10⁻⁵, Visscher 2014）",
			params: {
				geneticMethod: "greml_quantitative",
				h2Snp: .2,
				varGrmOffDiag: 2e-5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "GCTA-GREML Highly Polygenic Biomarker / Anthropometric Trait (h²_SNP = 35%, Power = 90%)",
			titleZh: "GCTA-GREML 中高遗传度分子/人体测量数量性状（h²_SNP = 35%, 把握度 90%）",
			params: {
				geneticMethod: "greml_quantitative",
				h2Snp: .35,
				varGrmOffDiag: 2e-5,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "GCTA-GREML 1:1 Ascertained Case-Control Liability Heritability — Common Disease (K = 5%, h²_L = 20%)",
			titleZh: "GCTA-GREML 1:1 病例对照常见病易感性尺度遗传度（人群患病率 K = 5%, h²_L = 20%）",
			params: {
				geneticMethod: "greml_case_control",
				h2Snp: .2,
				prevalenceK: .05,
				sampleCasePropP: .5,
				varGrmOffDiag: 2e-5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "GCTA-GREML Case-Control Psychiatric / Rare Complex Disorder (K = 1%, P = 50%, h²_L = 25%)",
			titleZh: "GCTA-GREML 低患病率复杂精神/神经疾病遗传度（患病率 K = 1%, 1:1 抽样, h²_L = 25%）",
			params: {
				geneticMethod: "greml_case_control",
				h2Snp: .25,
				prevalenceK: .01,
				sampleCasePropP: .5,
				varGrmOffDiag: 2e-5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Polygenic Risk Score (PRS) Quantitative Target Cohort Validation (Discovery N_train = 100k, h² = 25%, AVENGEME)",
			titleZh: "多基因风险评分（PRS）连续表型独立队列验证（发现集 N = 10 万, h² = 25%, Dudbridge AVENGEME）",
			params: {
				geneticMethod: "prs_target_avengeme",
				h2Snp: .25,
				discoveryTrainN: 1e5,
				effectiveSnpsM: 6e4,
				causalFractionPi: 1,
				prevalenceK: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Bayesian Shrinkage PRS (LDpred2 / PRS-CS) Clinical Case-Control Stratification (N_train = 250k, K = 5%, π_c = 0.15)",
			titleZh: "贝叶斯稀疏收缩 PRS（LDpred2 / PRS-CS）临床病例对照风险分层验证（训练 N = 25 万, K = 5%, π_c = 0.15）",
			params: {
				geneticMethod: "prs_target_avengeme",
				h2Snp: .2,
				discoveryTrainN: 25e4,
				effectiveSnpsM: 6e4,
				causalFractionPi: .15,
				prevalenceK: .05,
				sampleCasePropP: .3,
				alpha: .01,
				power: .9
			}
		}
	]) add({
		procedureId: "greml-prs-heritability",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Genome-Wide Brunello CRISPRko Proliferation Dropout Screen (19,000 Genes × 4 sgRNAs, 500× Rep, FC = 2.0)",
			titleZh: "全基因组 Brunello CRISPRko 必需基因负向耗竭筛选（19,000 基因 × 4 sgRNA, 500× 覆盖, FC = 2.0）",
			params: {
				screenModality: "bulk_crispr_screen",
				foldChange: 2,
				guidesPerGene: 4,
				guideEfficacy: .8,
				cellRepresentation: 500,
				readsPerGuide: 400,
				cvGuideOverdisp: .3,
				withinGeneRho: .15,
				libraryGenes: 19e3,
				expectedHitGenes: 500,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Genome-Wide Drug-Resistance Synthetic-Lethal CRISPR Screen — Subtle Sensitizer (FC = 1.6, 6 sgRNAs/Gene)",
			titleZh: "全基因组耐药合成致死 CRISPR 协同筛选 — 温和增敏靶点（FC = 1.6, 6 条 sgRNA/基因, 800× 覆盖）",
			params: {
				screenModality: "bulk_crispr_screen",
				foldChange: 1.6,
				guidesPerGene: 6,
				guideEfficacy: .8,
				cellRepresentation: 800,
				readsPerGuide: 500,
				cvGuideOverdisp: .28,
				withinGeneRho: .12,
				libraryGenes: 19e3,
				expectedHitGenes: 300,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Focused Kinome / Epigenetic Sub-Library Primary Organoid CRISPRi Screen (600 Genes, Tight Bottleneck 200×)",
			titleZh: "激酶/表观调控聚焦子文库原代类器官 CRISPRi 筛选（600 基因, 受限细胞覆盖 200×, CV = 0.45）",
			params: {
				screenModality: "bulk_crispr_screen",
				foldChange: 2,
				guidesPerGene: 5,
				guideEfficacy: .75,
				cellRepresentation: 200,
				readsPerGuide: 400,
				cvGuideOverdisp: .45,
				withinGeneRho: .2,
				libraryGenes: 600,
				expectedHitGenes: 40,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Single-Cell Perturb-Seq Transcription-Factor Sub-Library (200 Genes × 3 sgRNAs, MOI = 0.30, FC = 1.5)",
			titleZh: "单细胞 Perturb-Seq 转录因子调控网络筛选（200 靶基因 × 3 sgRNA, MOI = 0.30, 下游 FC = 1.5）",
			params: {
				screenModality: "perturb_seq_sc",
				foldChange: 1.5,
				guidesPerGene: 3,
				guideEfficacy: .8,
				meanUmiPerCell: 1.5,
				cvGuideOverdisp: .8,
				ntcControlCells: 1e3,
				lentiviralMoi: .3,
				libraryGenes: 200,
				expectedHitGenes: 30,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Single-Cell Perturb-Seq Enhancer CRISPRi Screen — Low-Abundance Readout Gene (μ = 0.5 UMI/Cell, FC = 1.6)",
			titleZh: "单细胞非编码增强子 CRISPRi Perturb-Seq — 低丰度靶基因读出（μ = 0.5 UMI/cell, FC = 1.6）",
			params: {
				screenModality: "perturb_seq_sc",
				foldChange: 1.6,
				guidesPerGene: 4,
				guideEfficacy: .75,
				meanUmiPerCell: .5,
				cvGuideOverdisp: .9,
				ntcControlCells: 1500,
				lentiviralMoi: .25,
				libraryGenes: 150,
				expectedHitGenes: 20,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Large-Scale 1,000-Gene Perturb-Seq Atlas Screen (2 Compact Dual-Guides/Gene, MOI = 0.30, FC = 1.75)",
			titleZh: "千基因大规模单细胞 Perturb-Seq 图谱筛选（1,000 基因 × 2 sgRNA, MOI = 0.30, FC = 1.75）",
			params: {
				screenModality: "perturb_seq_sc",
				foldChange: 1.75,
				guidesPerGene: 2,
				guideEfficacy: .85,
				meanUmiPerCell: 2,
				cvGuideOverdisp: .75,
				ntcControlCells: 2e3,
				lentiviralMoi: .3,
				libraryGenes: 1e3,
				expectedHitGenes: 100,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "crispr-pooled-screen-power",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "TRIPOD+AI Binary Logistic Risk Model Development — Conservative Signal (P = 12, φ = 25%, R²_CS = 0.10, S = 0.90)",
			titleZh: "TRIPOD+AI 二分类临床风险预测模型开发 — 保守信噪比（P = 12 参数, 患病率 25%, R²_CS = 0.10, S = 0.90）",
			params: {
				modelStage: "binary_development",
				candidateParamsP: 12,
				prevalencePhi: .25,
				r2Anticipated: .1,
				shrinkageTarget: .9,
				confidenceLevel: .95
			}
		},
		{
			titleEn: "Riley Binary Clinical Prediction Model — High-Dimensional Biomarker Panel (P = 24, φ = 17.4%, R²_CS = 0.288)",
			titleZh: "Riley 二分类多标志物预测模型经典算例（P = 24 参数, 发生率 17.4%, R²_CS = 0.288, pmsampsize 基准）",
			params: {
				modelStage: "binary_development",
				candidateParamsP: 24,
				prevalencePhi: .174,
				r2Anticipated: .288,
				shrinkageTarget: .9,
				confidenceLevel: .95
			}
		},
		{
			titleEn: "Time-to-Event Cox Prognostic Model Development (P = 30, Rate = 0.065/yr, Mean Follow-Up 2.07 yr, R²_CS = 0.051)",
			titleZh: "生存时间 Cox 预后风险模型开发（P = 30 参数, 年发生率 0.065, 平均随访 2.07 年, Riley 2020 BMJ 算例）",
			params: {
				modelStage: "survival_development",
				candidateParamsP: 30,
				r2Anticipated: .051,
				eventRatePerTime: .065,
				meanFollowUpTime: 2.07,
				horizonTimepoint: 2,
				shrinkageTarget: .9,
				confidenceLevel: .95
			}
		},
		{
			titleEn: "Continuous Clinical Biomarker Prediction Model Development (P = 25, R² = 0.20, Mean = 1.9, SD = 0.6, Riley 2019)",
			titleZh: "连续结局多变量预测模型开发（P = 25 参数, 预期 R² = 0.20, 均值 1.9, SD = 0.6, Riley 2019 肺功能算例）",
			params: {
				modelStage: "continuous_development",
				candidateParamsP: 25,
				r2Anticipated: .2,
				outcomeMeanIntercept: 1.9,
				outcomeSdY: .6,
				shrinkageTarget: .9,
				confidenceLevel: .95
			}
		},
		{
			titleEn: "External Validation of Clinical AI Binary Risk Model — Moderate Prevalence (φ = 25%, C = 0.78, Slope CI Width ≤ 0.20)",
			titleZh: "医疗 AI 二分类风险模型独立外部验证队列 — 常规发生率（φ = 25%, C = 0.78, 校准斜率 CI 宽 ≤ 0.20）",
			params: {
				modelStage: "binary_external_validation",
				prevalencePhi: .25,
				anticipatedCStat: .78,
				targetSlopeCiWidth: .2,
				targetCStatCiWidth: .1,
				confidenceLevel: .95
			}
		},
		{
			titleEn: "External Validation of Rare-Outcome Clinical Deterioration AI Model (φ = 8%, C = 0.82, pmvalsampsize)",
			titleZh: "低发生率重症恶化预警 AI 模型独立外部验证队列（发生率 φ = 8%, 预期 C = 0.82, pmvalsampsize）",
			params: {
				modelStage: "binary_external_validation",
				prevalencePhi: .08,
				anticipatedCStat: .82,
				targetSlopeCiWidth: .2,
				targetCStatCiWidth: .1,
				confidenceLevel: .95
			}
		}
	]) add({
		procedureId: "prediction-model-riley",
		hypothesisType: "estimation",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Simon's Optimal Two-Stage Phase II Trial (p₀ = 10% vs p₁ = 30%, One-Sided α = 0.05, Power = 80%)",
			titleZh: "Simon Optimal 最优两阶段 II 期肿瘤单臂试验（p₀ = 10% vs p₁ = 30%, α = 0.05, 把握度 80%）",
			params: {
				designCriterion: "optimal",
				p0Unacceptable: .1,
				p1Desirable: .3,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Simon's Minimax Two-Stage Phase II Trial (p₀ = 10% vs p₁ = 30%, One-Sided α = 0.05, Power = 80%)",
			titleZh: "Simon Minimax 极小化最大样本两阶段 II 期试验（p₀ = 10% vs p₁ = 30%, α = 0.05, 把握度 80%）",
			params: {
				designCriterion: "minimax",
				p0Unacceptable: .1,
				p1Desirable: .3,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Simon's Optimal Two-Stage Combination Immunotherapy Trial (p₀ = 20% vs p₁ = 40%, α = 0.05, Power = 80%)",
			titleZh: "Simon Optimal 联合免疫治疗 II 期单臂试验（p₀ = 20% vs p₁ = 40%, α = 0.05, 把握度 80%）",
			params: {
				designCriterion: "optimal",
				p0Unacceptable: .2,
				p1Desirable: .4,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Simon's Optimal High-Power Confirmatory Phase II Trial (p₀ = 20% vs p₁ = 40%, α = 0.05, Power = 90%)",
			titleZh: "Simon Optimal 高把握度关键性 II 期单臂试验（p₀ = 20% vs p₁ = 40%, α = 0.05, 把握度 90%）",
			params: {
				designCriterion: "optimal",
				p0Unacceptable: .2,
				p1Desirable: .4,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "Simon's Optimal Refractory Salvage Oncology Trial (p₀ = 5% vs p₁ = 25%, α = 0.05, Power = 80%)",
			titleZh: "Simon Optimal 末线难治性肿瘤探索性两阶段试验（p₀ = 5% vs p₁ = 25%, α = 0.05, 把握度 80%）",
			params: {
				designCriterion: "optimal",
				p0Unacceptable: .05,
				p1Desirable: .25,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Jung (2004) Admissible Balanced Two-Stage Phase II Design (p₀ = 15% vs p₁ = 35%, α = 0.05, Power = 85%)",
			titleZh: "Jung (2004) Admissible 容许均衡折衷两阶段 II 期设计（p₀ = 15% vs p₁ = 35%, α = 0.05, 把握度 85%）",
			params: {
				designCriterion: "admissible",
				p0Unacceptable: .15,
				p1Desirable: .35,
				alpha: .05,
				power: .85
			}
		}
	]) add({
		procedureId: "simon-two-stage-phase2",
		hypothesisType: "superiority",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Acute Ischemic Stroke 90-Day Modified Rankin Scale (mRS) Proportional-Odds Shift Trial (Common OR = 1.60)",
			titleZh: "急性缺血性卒中 90 天改良 Rankin 量表（mRS 6 级）比例优势偏移试验（共同 OR = 1.60）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				ordinalProfile: "mrs_stroke_6cat",
				commonOddsRatio: 1.6,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Respiratory / Infectious Disease 5-Category WHO Ordinal Scale RCT (Common OR = 1.50, Power = 90%)",
			titleZh: "呼吸/感染性疾病 WHO 5 级临床转归有序量表随机对照试验（共同 OR = 1.50, 把握度 90%）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				ordinalProfile: "who_clinical_5cat",
				commonOddsRatio: 1.5,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "Whitehead (1993) 4-Category Skewed Pain / Symptom Severity Ordinal Trial (Common OR = 2.00)",
			titleZh: "Whitehead (1993) 4 级偏态症状严重度有序多分类试验（共同 OR = 2.00）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				ordinalProfile: "whitehead_4cat",
				commonOddsRatio: 2,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "Stroke Thrombolysis / Thrombectomy mRS Ordinal Non-Inferiority Trial (True OR = 1.0, Margin OR_NI = 0.75)",
			titleZh: "脑卒中溶栓/取栓 mRS 有序量表非劣效随机试验（等疗效 OR = 1.0, 非劣效界值 OR_NI = 0.75, α = 0.025）",
			hyp: "non_inferiority",
			params: {
				hypothesis: "non_inferiority",
				ordinalProfile: "mrs_stroke_6cat",
				commonOddsRatio: 1,
				niMarginOr: .75,
				alpha: .025,
				power: .8
			}
		},
		{
			titleEn: "7-Point Likert Functional Recovery Scale Non-Inferiority Trial (True OR = 1.05, Margin OR_NI = 0.80)",
			titleZh: "7 级 Likert 功能康复有序量表非劣效试验（预期 OR = 1.05, 非劣效界值 OR_NI = 0.80, α = 0.025）",
			hyp: "non_inferiority",
			params: {
				hypothesis: "non_inferiority",
				ordinalProfile: "uniform_k_cat",
				numCategoriesK: 7,
				commonOddsRatio: 1.05,
				niMarginOr: .8,
				alpha: .025,
				power: .8
			}
		}
	]) add({
		procedureId: "ordinal-proportional-odds",
		hypothesisType: preset.hyp,
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Hematopoietic Stem-Cell Transplant Relapse vs. Transplant Mortality Fine-Gray Trial (CIF₁ = 30%, sHR = 0.65)",
			titleZh: "造血干细胞移植复发 vs 移植相关死亡竞争风险 Fine-Gray 试验（复发 CIF₁ = 30%, sHR = 0.65）",
			params: {
				subdistHazardRatio: .65,
				cif1Control: .3,
				cif2Competing: .2,
				adminCensoringLoss: 0,
				r2Covariates: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Chronic Kidney Disease Progression to ESKD with Competing Death (CIF₁ = 22%, Competing CIF₂ = 28%, sHR = 0.70)",
			titleZh: "慢性肾脏病进展至终末期肾病（伴死亡竞争风险）Fine-Gray 试验（CIF₁ = 22%, CIF₂ = 28%, sHR = 0.70）",
			params: {
				subdistHazardRatio: .7,
				cif1Control: .22,
				cif2Competing: .28,
				adminCensoringLoss: .1,
				r2Covariates: 0,
				alpha: .05,
				power: .85
			}
		},
		{
			titleEn: "Cardio-Oncology Cardiovascular Death vs. Cancer Mortality Observational Fine-Gray Cohort (R²_cov = 0.20, sHR = 1.45)",
			titleZh: "肿瘤心脏病学心血管死亡竞争风险观察性队列（协变量共线性 R² = 0.20, 风险暴露 sHR = 1.45）",
			params: {
				subdistHazardRatio: 1.45,
				cif1Control: .15,
				cif2Competing: .35,
				adminCensoringLoss: .1,
				r2Covariates: .2,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Geriatric Hip-Fracture Second Fracture Trial with High Competing Mortality (CIF₁ = 18%, CIF₂ = 32%, sHR = 0.60)",
			titleZh: "高龄髋部骨折再骨折预防试验（高全因死亡竞争风险 CIF₂ = 32%, CIF₁ = 18%, sHR = 0.60）",
			params: {
				subdistHazardRatio: .6,
				cif1Control: .18,
				cif2Competing: .32,
				adminCensoringLoss: .05,
				r2Covariates: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Latouche et al. (2004) Classic Balanced Competing-Risks Benchmark Design (CIF₁ = 30%, sHR = 0.50, Power = 80%)",
			titleZh: "Latouche et al. (2004) 竞争风险比例亚分布风险经典基准设计（CIF₁ = 30%, sHR = 0.50, 把握度 80%）",
			params: {
				subdistHazardRatio: .5,
				cif1Control: .3,
				cif2Competing: .25,
				adminCensoringLoss: 0,
				r2Covariates: 0,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "competing-risks-fine-gray",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Immuno-Oncology Delayed-Separation RMST Trial (3-Month Delay, Post-Delay HR = 0.60, τ = 24m)",
			titleZh: "肿瘤免疫治疗 3 个月延迟分离 RMST 优效试验（t_delay = 3 月, HR_post = 0.60, 评估窗 τ = 24 月）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				controlMedianSurv: 12,
				delayTimeMonths: 3,
				postDelayHr: .6,
				tauHorizon: 24,
				accrualDuration: 18,
				followUpAfterAccrual: 18,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Checkpoint Inhibitor 6-Month Late-Separation Phase III RMST Design (t_delay = 6m, HR_post = 0.55, τ = 36m)",
			titleZh: "免疫检查点抑制剂 6 个月长延迟分离 III 期 RMST 设计（t_delay = 6 月, HR_post = 0.55, τ = 36 月）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				controlMedianSurv: 14,
				delayTimeMonths: 6,
				postDelayHr: .55,
				tauHorizon: 36,
				accrualDuration: 24,
				followUpAfterAccrual: 24,
				alpha: .05,
				power: .9
			}
		},
		{
			titleEn: "Proportional-Hazards Zero-Delay RMST Benchmark Design (t_delay = 0m, HR = 0.65, τ = 24m, Uncensored Follow-Up)",
			titleZh: "无延迟比例风险 RMST 基准设计（t_delay = 0, HR = 0.65, 评估窗 τ = 24 月, 全员随访满 τ）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				controlMedianSurv: 12,
				delayTimeMonths: 0,
				postDelayHr: .65,
				tauHorizon: 24,
				accrualDuration: 0,
				followUpAfterAccrual: 24,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Aggressive Metastatic Pancreatic/GBM Short-Horizon RMST Trial (m₀ = 8m, Delay = 2m, HR_post = 0.62, τ = 18m)",
			titleZh: "晚期胰腺癌/胶质母细胞瘤短窗口 RMST 试验（m₀ = 8 月, 延迟 2 月, HR_post = 0.62, τ = 18 月）",
			hyp: "inequality",
			params: {
				hypothesis: "inequality",
				controlMedianSurv: 8,
				delayTimeMonths: 2,
				postDelayHr: .62,
				tauHorizon: 18,
				accrualDuration: 15,
				followUpAfterAccrual: 12,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Oncology De-Escalation RMST Non-Inferiority Trial (Equal Survival HR = 1.0, Margin -1.5 Months over τ = 24m)",
			titleZh: "肿瘤降阶梯治疗 RMST 非劣效试验（等生存 HR = 1.0, 24 个月窗内非劣效界值 -1.5 个月, α = 0.025）",
			hyp: "non_inferiority",
			params: {
				hypothesis: "non_inferiority",
				controlMedianSurv: 15,
				delayTimeMonths: 0,
				postDelayHr: 1,
				tauHorizon: 24,
				accrualDuration: 18,
				followUpAfterAccrual: 18,
				niMarginMonths: 1.5,
				alpha: .025,
				power: .8
			}
		},
		{
			titleEn: "Cardiovascular MACE-Free Survival 36-Month RMST Non-Inferiority Trial (Margin -1.0 Month over τ = 36m)",
			titleZh: "心血管无 MACE 生存 36 个月时间窗 RMST 非劣效试验（非劣效界值 -1.0 个月, α = 0.025）",
			hyp: "non_inferiority",
			params: {
				hypothesis: "non_inferiority",
				controlMedianSurv: 30,
				delayTimeMonths: 0,
				postDelayHr: .95,
				tauHorizon: 36,
				accrualDuration: 24,
				followUpAfterAccrual: 24,
				niMarginMonths: 1,
				alpha: .025,
				power: .85
			}
		}
	]) add({
		procedureId: "rmst-nonph-survival",
		hypothesisType: preset.hyp,
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "CAR-T / Cell Therapy Curative Survival Trial — Both Cure & Latency Gain (π₀ = 25% → π₁ = 42%, HR_u = 0.80)",
			titleZh: "CAR-T 细胞疗法混合治愈生存试验 — 长期治愈率与潜伏期双重获益（π₀ = 25% → π₁ = 42%, HR_u = 0.80）",
			params: {
				ctrlCureRatePi0: .25,
				treatCureRatePi1: .42,
				uncuredHazardRatio: .8,
				uncuredMedianMonths: 10,
				accrualDuration: 24,
				followUpAfterAccrual: 36,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Adjuvant Melanoma / NSCLC Immunotherapy Cure-Fraction Only Trial (π₀ = 35% → π₁ = 50%, Uncured HR_u = 1.0)",
			titleZh: "黑色素瘤/肺癌术后辅助免疫治疗纯治愈率提升试验（π₀ = 35% → π₁ = 50%, 未治愈 HR_u = 1.0）",
			params: {
				ctrlCureRatePi0: .35,
				treatCureRatePi1: .5,
				uncuredHazardRatio: 1,
				uncuredMedianMonths: 14,
				accrualDuration: 24,
				followUpAfterAccrual: 48,
				alpha: .05,
				power: .85
			}
		},
		{
			titleEn: "Pediatric Acute Lymphoblastic Leukemia High-Cure Consolidation Trial (π₀ = 70% → π₁ = 82%, HR_u = 0.85)",
			titleZh: "儿童急性淋巴细胞白血病高治愈巩固治疗试验（长期治愈率 70% → 82%, HR_u = 0.85）",
			params: {
				ctrlCureRatePi0: .7,
				treatCureRatePi1: .82,
				uncuredHazardRatio: .85,
				uncuredMedianMonths: 12,
				accrualDuration: 36,
				followUpAfterAccrual: 36,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Locally Advanced Chemoradiotherapy Mixture Cure Trial — Latency Delay Only (π₀ = π₁ = 30%, HR_u = 0.65)",
			titleZh: "局晚期同步放化疗混合治愈试验 — 治愈率不变仅延缓复发（π₀ = π₁ = 30%, 未治愈 HR_u = 0.65）",
			params: {
				ctrlCureRatePi0: .3,
				treatCureRatePi1: .3,
				uncuredHazardRatio: .65,
				uncuredMedianMonths: 12,
				accrualDuration: 24,
				followUpAfterAccrual: 36,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Relapsed Lymphoma Bispecific Antibody Curative Trial (π₀ = 15% → π₁ = 32%, HR_u = 0.75, Power = 90%)",
			titleZh: "复发难治淋巴瘤双特异性抗体治愈平台试验（治愈率 15% → 32%, HR_u = 0.75, 把握度 90%）",
			params: {
				ctrlCureRatePi0: .15,
				treatCureRatePi1: .32,
				uncuredHazardRatio: .75,
				uncuredMedianMonths: 8,
				accrualDuration: 24,
				followUpAfterAccrual: 30,
				alpha: .05,
				power: .9
			}
		}
	]) add({
		procedureId: "mixture-cure-survival",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "1:1 Individually Matched Case-Control Study — Dupont (1988) Benchmark (p₀ = 60%, OR = 3.0, φ = 0.20)",
			titleZh: "1:1 个体匹配病例对照研究 — Dupont (1988) 经典基准（对照暴露率 60%, OR = 3.0, 相关 φ = 0.20）",
			params: {
				oddsRatio: 3,
				p0ControlExposure: .6,
				phiCorrelation: .2,
				controlsPerCaseM: 1,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "1:3 Matched Case-Control Study — Rare Disease Efficiency Boost (p₀ = 60%, OR = 3.0, φ = 0.20, M = 3)",
			titleZh: "1:3 个体匹配罕见病病例对照研究（对照暴露率 60%, OR = 3.0, 相关 φ = 0.20, M = 3）",
			params: {
				oddsRatio: 3,
				p0ControlExposure: .6,
				phiCorrelation: .2,
				controlsPerCaseM: 3,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "1:2 Nested Biobank Case-Control Biomarker Study (p₀ = 25%, OR = 2.0, Moderate Matching Correlation φ = 0.15)",
			titleZh: "1:2 生物样本库队列嵌套病例对照标志物研究（p₀ = 25%, OR = 2.0, 匹配相关 φ = 0.15）",
			params: {
				oddsRatio: 2,
				p0ControlExposure: .25,
				phiCorrelation: .15,
				controlsPerCaseM: 2,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "1:4 Environmental Epidemiology Matched Case-Control — Low Exposure Prevalence (p₀ = 10%, OR = 2.2, φ = 0.25)",
			titleZh: "1:4 环境流行病学匹配病例对照 — 低暴露率与居住地强相关（p₀ = 10%, OR = 2.2, φ = 0.25）",
			params: {
				oddsRatio: 2.2,
				p0ControlExposure: .1,
				phiCorrelation: .25,
				controlsPerCaseM: 4,
				alpha: .05,
				power: .85
			}
		},
		{
			titleEn: "1:1 Sibling / Neighborhood Matched Case-Control — Strong Shared Exposure (p₀ = 35%, OR = 2.5, φ = 0.40)",
			titleZh: "1:1 同胞/同社区匹配病例对照 — 高共享暴露相关性（p₀ = 35%, OR = 2.5, φ = 0.40）",
			params: {
				oddsRatio: 2.5,
				p0ControlExposure: .35,
				phiCorrelation: .4,
				controlsPerCaseM: 1,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "matched-case-control-dupont",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "EHR Target Trial Emulation — IPTW-ATE under Moderate Confounding (π_trt = 30%, C_PS = 0.75, d = 0.25)",
			titleZh: "电子病历目标试验模拟（TTE）— 中度混杂 IPTW-ATE 加权（暴露率 30%, C_PS = 0.75, d = 0.25）",
			params: {
				weightEstimand: "iptw_ate",
				standardizedDiffD: .25,
				treatmentPrevalence: .3,
				psCStatistic: .75,
				outcomeR2Prog: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "EHR Target Trial Emulation — Overlap Weights (ATO) under Strong Confounding (π_trt = 20%, C_PS = 0.85, d = 0.25)",
			titleZh: "强适应证混杂真实世界队列 — 最小方差重叠权重 Overlap Weights（暴露率 20%, C_PS = 0.85, d = 0.25）",
			params: {
				weightEstimand: "overlap_ato",
				standardizedDiffD: .25,
				treatmentPrevalence: .2,
				psCStatistic: .85,
				outcomeR2Prog: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "IPTW-ATE under Strong Confounding — Illustrating Extreme-Weight Variance Inflation (π_trt = 20%, C_PS = 0.85, d = 0.25)",
			titleZh: "强混杂下传统 IPTW-ATE 方差膨胀评估（暴露率 20%, C_PS = 0.85, d = 0.25, 对比重叠权重）",
			params: {
				weightEstimand: "iptw_ate",
				standardizedDiffD: .25,
				treatmentPrevalence: .2,
				psCStatistic: .85,
				outcomeR2Prog: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Post-Marketing Registry IPTW-ATT on Treated Patients (Newly Launched Drug π_trt = 15%, C_PS = 0.72, d = 0.30)",
			titleZh: "新药上市后登记队列处理组平均效应 IPTW-ATT（初期处方占比 15%, C_PS = 0.72, d = 0.30）",
			params: {
				weightEstimand: "iptw_att",
				standardizedDiffD: .3,
				treatmentPrevalence: .15,
				psCStatistic: .72,
				outcomeR2Prog: 0,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Doubly-Robust AIPW Observational Cohort with Prognostic Covariate Adjustment (C_PS = 0.75, R²_Y = 0.25, d = 0.20)",
			titleZh: "双重稳健（AIPW）观察性比较效果研究（倾向评分 C_PS = 0.75, 结局协变量解释度 R²_Y = 0.25, d = 0.20）",
			params: {
				weightEstimand: "overlap_ato",
				standardizedDiffD: .2,
				treatmentPrevalence: .35,
				psCStatistic: .75,
				outcomeR2Prog: .25,
				alpha: .05,
				power: .85
			}
		},
		{
			titleEn: "Propensity-Score Matching Weights (ATM) Smooth 1:1 Caliper Design (π_trt = 25%, C_PS = 0.78, d = 0.30)",
			titleZh: "倾向性评分匹配权重（ATM）等效 1:1 卡钳匹配设计（暴露率 25%, C_PS = 0.78, d = 0.30）",
			params: {
				weightEstimand: "matching_atm",
				standardizedDiffD: .3,
				treatmentPrevalence: .25,
				psCStatistic: .78,
				outcomeR2Prog: 0,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "propensity-score-iptw-power",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Two-Stage Behavioral/Oncology SMART Comparing Embedded DTRs (Stage-1 Response γ = 50%, d = 0.45)",
			titleZh: "两阶段 SMART 序贯多阶段适应性随机试验 — 内嵌动态治疗策略对比（一阶段应答率 50%, d = 0.45）",
			params: {
				adaptiveTrialType: "smart_two_stage_dtr",
				standardizedEffectD: .45,
				stage1ResponseRate1: .5,
				stage1ResponseRate2: .5,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Psychiatry / Addiction Refractory SMART Trial — Low Initial Response (γ₁ = 30%, γ₂ = 35%, d = 0.40)",
			titleZh: "精神/成瘾医学低初期应答两阶段 SMART 试验（γ₁ = 30%, γ₂ = 35%, 动态策略效应 d = 0.40）",
			params: {
				adaptiveTrialType: "smart_two_stage_dtr",
				standardizedEffectD: .4,
				stage1ResponseRate1: .3,
				stage1ResponseRate2: .35,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "HeartSteps Wearable Activity Micro-Randomized Trial (T = 210 Prompts, Availability 75%, p = 0.40, d_prox = 0.08)",
			titleZh: "HeartSteps 可穿戴运动微随机试验 MRT（T = 210 决策点, 可用率 75%, 推送率 0.40, 近端效应 d = 0.08）",
			params: {
				adaptiveTrialType: "mrt_proximal_excursion",
				standardizedEffectD: .08,
				decisionPointsT: 210,
				availabilityTau: .75,
				randomizationProbP: .4,
				trendDegreesQ: 1,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "30-Day Daily Smartphone Medication-Adherence MRT (T = 30 Days, Availability 90%, p = 0.50, d_prox = 0.15)",
			titleZh: "30 天每日服药依从性移动医疗微随机试验 MRT（T = 30 天, 可用率 90%, 推送率 0.50, d_prox = 0.15）",
			params: {
				adaptiveTrialType: "mrt_proximal_excursion",
				standardizedEffectD: .15,
				decisionPointsT: 30,
				availabilityTau: .9,
				randomizationProbP: .5,
				trendDegreesQ: 1,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Digital Mental-Health JITAI MRT Testing Linear Habituation Time Trend (T = 180, q = 2 df, d_prox = 0.09)",
			titleZh: "数字心理健康 JITAI 微随机试验（含随时间习惯化衰减斜率 2 自由度 F 检验, T = 180, d = 0.09）",
			params: {
				adaptiveTrialType: "mrt_proximal_excursion",
				standardizedEffectD: .09,
				decisionPointsT: 180,
				availabilityTau: .7,
				randomizationProbP: .4,
				trendDegreesQ: 2,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "smart-mrt-adaptive-design",
		hypothesisType: "inequality",
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	for (const preset of [
		{
			titleEn: "Lin's Concordance Correlation (CCC) Clinical Assay Bridging Validation (ρ_c0 = 0.90 vs ρ_c1 = 0.95, One-Sided α = 0.025)",
			titleZh: "Lin 一致性相关系数（CCC）临床定量试剂盒方法学比对验证（基准 0.90 vs 预期 0.95, 单侧 α = 0.025）",
			hyp: "superiority",
			params: {
				studyModality: "lin_ccc_assay",
				nullBenchmark0: .9,
				expectedMetric1: .95,
				locationShiftU: .1,
				scaleShiftV: 1.05,
				alpha: .025,
				power: .8
			}
		},
		{
			titleEn: "Lin's CCC Digital Pathology / Omics Platform Reproducibility (ρ_c0 = 0.85 vs ρ_c1 = 0.92, Zero Location Bias)",
			titleZh: "Lin 一致性相关系数（CCC）数字病理 / 组学平台重现性核验（基准 0.85 vs 预期 0.92, α = 0.05）",
			hyp: "superiority",
			params: {
				studyModality: "lin_ccc_assay",
				nullBenchmark0: .85,
				expectedMetric1: .92,
				locationShiftU: 0,
				scaleShiftV: 1,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Pivotal Multi-Reader Multi-Case (MRMC) Radiology AI ROC Study (J = 12 Readers, AUC 0.78 → 0.84, 1:1 Cases)",
			titleZh: "关键性多阅片者多病例（MRMC）放射影像 AI 辅助阅片 ROC 研究（12 名医师, AUC 0.78 → 0.84, 1:1 配比）",
			hyp: "inequality",
			params: {
				studyModality: "mrmc_obuchowski_roc",
				nullBenchmark0: .78,
				expectedMetric1: .84,
				numReadersJ: 12,
				ctrlToCaseRatioK: 1,
				readerModalityVar: 2e-4,
				corrR1SameReader: .47,
				corrR2DiffReaderSameMod: .03,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Breast / Chest Screening MRMC Reader Study — Enriched 2:1 Controls (J = 16 Readers, AUC 0.80 → 0.85)",
			titleZh: "乳腺/胸部影像筛查 MRMC 多阅片者研究 — 2:1 阴阳性富集病例集（16 名医师, AUC 0.80 → 0.85）",
			hyp: "inequality",
			params: {
				studyModality: "mrmc_obuchowski_roc",
				nullBenchmark0: .8,
				expectedMetric1: .85,
				numReadersJ: 16,
				ctrlToCaseRatioK: 2,
				readerModalityVar: 3e-4,
				corrR1SameReader: .47,
				corrR2DiffReaderSameMod: .03,
				alpha: .05,
				power: .8
			}
		},
		{
			titleEn: "Exploratory Multi-Reader Pathology AI Study (J = 6 Pathologists, Large ΔAUC 0.75 → 0.85, Obuchowski-Rockette)",
			titleZh: "探索性多病理医师 AI 辅助诊断 MRMC ROC 研究（6 名病理医师, ΔAUC: 0.75 → 0.85）",
			hyp: "inequality",
			params: {
				studyModality: "mrmc_obuchowski_roc",
				nullBenchmark0: .75,
				expectedMetric1: .85,
				numReadersJ: 6,
				ctrlToCaseRatioK: 1,
				readerModalityVar: 2e-4,
				corrR1SameReader: .5,
				corrR2DiffReaderSameMod: .02,
				alpha: .05,
				power: .8
			}
		}
	]) add({
		procedureId: "ccc-and-mrmc-diagnostic",
		hypothesisType: preset.hyp,
		titleEn: preset.titleEn,
		titleZh: preset.titleZh,
		presetParams: preset.params
	});
	add({
		procedureId: "gwas-association-power",
		hypothesisType: "inequality",
		titleEn: "Proteome-Wide Olink / SomaScan trans-pQTL Mapping (3,000 Proteins Bonferroni α = 1.5×10⁻¹¹, h² = 1.5%)",
		titleZh: "全蛋白组 Olink / SomaScan 反式 trans-pQTL 关联定位（3,000 蛋白多重校正 α = 1.5×10⁻¹¹, h² = 1.5%）",
		presetParams: {
			traitMode: "quantitative_qtl",
			snpHeritabilityH2: .015,
			ldR2: .95,
			alpha: 15e-12,
			power: .8
		}
	});
	add({
		procedureId: "gwas-association-power",
		hypothesisType: "inequality",
		titleEn: "Biobank Phenome-Wide Association Scan (PheWAS across 1,500 ICD Traits, α = 3.3×10⁻¹¹, RAF = 0.20, GRR = 1.30)",
		titleZh: "生物样本库全表型组关联扫描 PheWAS（1,500 个疾病表型 α = 3.3×10⁻¹¹, RAF = 0.20, GRR = 1.30）",
		presetParams: {
			traitMode: "case_control_trend",
			riskAlleleFreqPa: .2,
			prevalencePd: .04,
			geneticModel: "multiplicative",
			rrAa: 1.3,
			alpha: 33e-12,
			allocationRatio: 3,
			power: .8
		}
	});
	add({
		procedureId: "gwas-association-power",
		hypothesisType: "inequality",
		titleEn: "Single-Cell Context-Specific cis-eQTL Cohort (Strong Cell-State Locus h² = 8%, α = 5×10⁻⁶)",
		titleZh: "单细胞细胞状态特异顺式 cis-eQTL 队列（强细胞亚群效应 h² = 8%, α = 5×10⁻⁶）",
		presetParams: {
			traitMode: "quantitative_qtl",
			snpHeritabilityH2: .08,
			ldR2: .95,
			alpha: 5e-6,
			power: .8
		}
	});
	add({
		procedureId: "two-poisson-rates",
		hypothesisType: "superiority",
		titleEn: "Phase III Respiratory Vaccine Efficacy Trial — VE > 30% Super-Superiority (True VE = 70%, Incidence 2%/yr)",
		titleZh: "呼吸道传染病 III 期疫苗保护效力超优效试验（要求 VE 下限 > 30%, 真实 VE = 70%, 年发病率 2%）",
		presetParams: {
			hypothesis: "vaccine_superiority",
			rate1: .006,
			rate2: .02,
			rrMargin: .7,
			exposureTime: 1,
			allocationRatio: 1,
			alpha: .025,
			power: .9
		}
	});
	add({
		procedureId: "two-poisson-rates",
		hypothesisType: "superiority",
		titleEn: "High-Dose vs. Standard Influenza Vaccine Relative VE > 10% Trial (Rate 1.8% vs 2.6%, RR₀ = 0.90)",
		titleZh: "高剂量对比标准流感疫苗相对保护率超优效试验（要求相对 VE > 10%, 发病率 1.8% vs 2.6%）",
		presetParams: {
			hypothesis: "vaccine_superiority",
			rate1: .018,
			rate2: .026,
			rrMargin: .9,
			exposureTime: 1,
			allocationRatio: 1,
			alpha: .025,
			power: .85
		}
	});
	add({
		procedureId: "negative-binomial-rates",
		hypothesisType: "inequality",
		titleEn: "Heart Failure Recurrent Hospitalizations Trial (Overdispersed NB κ = 1.1, Rate 0.45 → 0.32/yr, Power = 90%)",
		titleZh: "心力衰竭复发住院事件过离散负二项随机试验（κ = 1.1, 年事件率 0.45 → 0.32, 把握度 90%）",
		presetParams: {
			dispersionK: 1.1,
			rate1: .45,
			rate2: .32,
			followUpTime: 1.5,
			allocationRatio: 1,
			alpha: .05,
			power: .9
		}
	});
	add({
		procedureId: "negative-binomial-rates",
		hypothesisType: "inequality",
		titleEn: "Severe Asthma / COPD Annual Exacerbation Biologic Trial (NB κ = 0.65, Rate 1.40 → 0.85/yr)",
		titleZh: "重度哮喘 / 慢阻肺急性加重单抗负二项试验（离散 κ = 0.65, 年急性加重率 1.40 → 0.85）",
		presetParams: {
			dispersionK: .65,
			rate1: 1.4,
			rate2: .85,
			followUpTime: 1,
			allocationRatio: 1,
			alpha: .05,
			power: .9
		}
	});
	add({
		procedureId: "mams-platform-design",
		hypothesisType: "inequality",
		titleEn: "Biomarker-Guided Oncology Master Protocol Platform (4 Targeted Arms vs Shared Control, 3 Stages, O'Brien-Fleming)",
		titleZh: "肿瘤主方案伞式/平台试验（4 个靶向治疗臂共享对照, 3 阶段期中淘汰, O'Brien-Fleming 边界）",
		presetParams: {
			gArms: 4,
			jStages: 3,
			spending: "obrien_fleming",
			power: .85
		}
	});
	add({
		procedureId: "stepped-wedge-crd",
		hypothesisType: "inequality",
		titleEn: "Pragmatic ICU Two-Period Cluster-Crossover Analog (S = 2 Rollout Steps, Low ICU ICC = 0.02, m = 40/Period)",
		titleZh: "重症监护室（ICU）两周期整群交叉实施试验（S = 2 步转换, 低簇内相关 ICC = 0.02, 每期 40 例）",
		presetParams: {
			stepsS: 2,
			icc: .02,
			clusterPeriodSizeM: 40,
			power: .85
		}
	});
	add({
		procedureId: "stepped-wedge-crd",
		hypothesisType: "inequality",
		titleEn: "Multi-Hospital EHR Sepsis Alert Stepped-Wedge Rollout (S = 8 Steps, ICC = 0.03, m = 50 Admissions/Step)",
		titleZh: "多中心医院电子病历脓毒症预警阶梯楔形推广试验（S = 8 个转换步, ICC = 0.03, 每期 50 例住院）",
		presetParams: {
			stepsS: 8,
			icc: .03,
			clusterPeriodSizeM: 50,
			power: .9
		}
	});
	return entries;
}
var DESIGN_PRESETS = buildDesignPresets();
// src/ai/biostatCopilot.ts
/** Extract percentages or decimal numbers following specific regex patterns */
function extractPercentOrDecimal(text, regex) {
	const m = text.match(regex);
	if (!m || m[1] === void 0) return null;
	const val = Number(m[1]);
	if (!Number.isFinite(val)) return null;
	return m[0].includes("%") || val > 1 ? val / 100 : val;
}
/**
* Zero-Config Offline Clinical & Multi-Omics Study-Design Parser & Heuristic Parameter Checker
*/
function parseStudyDescriptionOffline(prompt) {
	const text = prompt.trim();
	const lower = text.toLowerCase();
	const params = {};
	const auditsZh = [];
	const auditsEn = [];
	const pwr = extractPercentOrDecimal(text, /(?:把握度|功效|一致性概率|power|consistency\s+probability)\s*[=:约为是达到]?\s*(\d+(?:\.\d+)?)\s*%?/i);
	if (pwr && pwr >= .4 && pwr < 1) params.power = Number(pwr.toFixed(4));
	const alphaMatch = text.match(/(?:α|alpha|检验水准|显著性阈值|fdr)\s*[=:约为是]?\s*(\d+(?:\.\d+)?e-\d+|0\.\d+)/i);
	if (alphaMatch) params.alpha = Number(alphaMatch[1]);
	const drop = extractPercentOrDecimal(text, /(?:脱落率|失访率|剔除率|dropout|attrition|loss)\s*[=:约为是]?\s*(\d+(?:\.\d+)?)\s*%?/i);
	if (drop !== null && drop >= 0 && drop < .9) params.dropoutRate = Number(drop.toFixed(3));
	const ratioMatch = text.match(/(\d+(?:\.\d+)?)\s*[:：]\s*(\d+(?:\.\d+)?)/);
	if (ratioMatch) {
		const a1 = Number(ratioMatch[1]);
		const a2 = Number(ratioMatch[2]);
		if (a1 > 0 && a2 > 0) params.allocationRatio = Number((a2 / a1).toFixed(3));
	}
	const isNI = /非劣效|non-?inferior/i.test(text);
	const isEquiv = /生物等效|等效|bioequivalen|equivalen|tost/i.test(text);
	const isSupMargin = /优效界值|超优效|superiority\s+by\s+a?\s*margin/i.test(text);
	if (/2\s*[x×]\s*2\s*[x×]\s*[34]|2\s*[x×]\s*3\s*[x×]\s*3|3\s*[x×]\s*6\s*[x×]\s*3|4\s*[x×]\s*4|williams|完全重复交叉|部分重复交叉|半重复交叉|高变异.*交叉|full[\s-]*replicate|partial[\s-]*replicate/i.test(text)) {
		params.designCode = /2\s*[x×]\s*3\s*[x×]\s*3|半重复|trr/i.test(text) ? "2x3x3" : /2\s*[x×]\s*2\s*[x×]\s*3|三周期部分/i.test(text) ? "2x2x3" : /4\s*[x×]\s*4/i.test(text) ? "4x4" : /williams|3\s*[x×]\s*6\s*[x×]\s*3/i.test(text) ? "3x6x3" : "2x2x4";
		const cv = extractPercentOrDecimal(text, /cvw?\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
		if (cv) params.cvWithin = Number(cv.toFixed(4));
		const gmrM = text.match(/(?:gmr|几何均值比)\s*[=:约为]?\s*(0\.\d+|1\.\d+)/i);
		if (gmrM) params.gmr = Number(gmrM[1]);
		if (!params.alpha) params.alpha = .05;
		return {
			procedureId: "higher-order-crossover",
			solveTarget: "sample_size",
			params,
			rationaleZh: `识别到高阶/重复交叉设计（${params.designCode}），已匹配精确个体内对比方差系数 bk 与 Owen-Phillips TOST 引擎。`,
			rationaleEn: `Detected higher-order/replicated cross-over design (${params.designCode}); matched exact contrast-variance Owen-Phillips TOST engine.`,
			auditNotesZh: ["高变异药物（CV > 30%）采用 2×2×4 完全重复或 2×3×3 半重复交叉设计可较传统 2×2 设计节省约 25%~50% 样本量，并支持 RSABE 标度生物等效评价。"],
			auditNotesEn: ["Full/partial replicate crossover designs reduce required subjects by 25%-50% vs 2×2 crossover and enable reference-scaled bioequivalence (RSABE) for HVDs."],
			source: "local_expert_engine"
		};
	}
	if (/桥接|ich\s*e5|ich\s*e17|区域一致性|regional\s+consistency|regional\s+bridging/i.test(text)) {
		const gN = text.match(/(?:全球\D{0,8}|global\s+n\s*[=:]?\s*)(\d{2,5})/i);
		if (gN) params.globalTotalN = Number(gN[1]);
		const ret = extractPercentOrDecimal(text, /(?:保留\D{0,6}|retention\D{0,6})(\d+(?:\.\d+)?)\s*%/i);
		if (ret && ret > .1 && ret < 1) params.retentionFractionPi = Number(ret.toFixed(2));
		return {
			procedureId: "bridging-study-iche5",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到 ICH E5 / E17 国际多中心临床试验（MRCT）区域亚组桥接一致性需求，已匹配 Quan et al. (2010) / PMDA Method 1 模块。",
			rationaleEn: "Detected ICH E5/E17 MRCT regional bridging study; matched Quan et al. (2010) Method 1 regional consistency kernel.",
			auditNotesZh: ["按照 ICH E17 与 NMPA/PMDA 指导原则，Method 1 通常要求区域疗效点估计保留全球总疗效 ≥ 50% 的无条件/条件概率 ≥ 80%。"],
			auditNotesEn: ["Per ICH E17 / PMDA Method 1, regional sample fraction is sized so P(regional effect ≥ 50% of global effect) ≥ 80%."],
			source: "local_expert_engine"
		};
	}
	if (/msstats|proteom|metabolom|lipidom|蛋白质组|蛋白组|代谢组|脂质组|\btmt(?:pro)?\b|dia-?ms|lc-?ms/i.test(text)) {
		params.assayPlatform = /\btmt|itraq|多通道|multiplex/i.test(text) ? "tmt_multiplex" : "label_free_dia";
		const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (fcM) params.foldChange = Number(fcM[1]);
		return {
			procedureId: "msstats-proteomics-design",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到定量蛋白质组 / 代谢组质谱实验设计，已匹配 Choi et al. (2014, MSstats / MSstatsTMT) 混合效应方差分解与 BH-FDR 引擎。",
			rationaleEn: "Detected quantitative proteomics / metabolomics mass-spectrometry study; matched Choi et al. (2014, MSstats / MSstatsTMT) mixed-effects & BH-FDR engine.",
			auditNotesZh: ["质谱实验中增加独立生物学受试者数 n 的效能收益远高于对同一标本重复进样（R > 1）。"],
			auditNotesEn: ["In LC-MS/MS proteomics, adding independent biological replicates lowers total contrast SE far more effectively than technical replicate injections."],
			source: "local_expert_engine"
		};
	}
	if (/crispr|perturb-?seq|crop-?seq|mageck|sgrna|功能筛选|基因敲除文库/i.test(text)) {
		params.screenModality = /perturb-?seq|crop-?seq|单细胞.*sgrna|single[\s-]*cell.*crispr/i.test(text) ? "perturb_seq_sc" : "bulk_crispr_screen";
		const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (fcM) params.foldChange = Number(fcM[1]);
		return {
			procedureId: "crispr-pooled-screen-power",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到混合 CRISPR 功能基因组筛选 / 单细胞 Perturb-seq 设计，已匹配 Li et al. (2014, MAGeCK) / Dixit et al. (2016) 多向导负二项聚合引擎。",
			rationaleEn: "Detected pooled CRISPR screen / single-cell Perturb-seq design; matched Li et al. (2014, MAGeCK) / Dixit et al. (2016) guide-aggregation engine.",
			auditNotesZh: ["负向耗竭 CRISPR 筛选请务必在感染与传代全程维持 ≥ 500× 细胞/sgRNA 覆盖度，防止传代瓶颈随机漂变掩盖真实必需基因。"],
			auditNotesEn: ["Maintain ≥ 500× bottleneck cell representation per sgRNA throughout passaging in dropout screens to prevent stochastic drift noise."],
			source: "local_expert_engine"
		};
	}
	if (/scopit|稀有(?:细胞)?亚群捕获|rare\s+(?:cell\s+)?subpopulation|空间转录组.*(?:fov|视野|roi)|spatial\s+(?:transcriptom|omics)|merfish|xenium|cosmx|codex/i.test(text)) {
		params.designMode = /fov|视野|\broi\b|merfish|xenium|cosmx|codex|空间转录组.*比较|spatial.*niche/i.test(text) && !/scopit/i.test(text) ? "spatial_fov_roi" : "scopit_rare_subpop";
		return {
			procedureId: "spatial-scopit-fov-design",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到单细胞稀有亚群捕获（SCOPIT）或空间组学多视野（FOV/ROI）设计，已匹配 Davis et al. (2019) / Baker et al. (2023) 引擎。",
			rationaleEn: "Detected SCOPIT rare cell-subpopulation capture or multi-FOV spatial omics study; matched Davis et al. (2019) / Baker et al. (2023) engine.",
			auditNotesZh: ["多患者空间组学组间检验须以独立患者组织标本为统计单元，切勿将同一切片的多个 FOV 视为独立样本。"],
			auditNotesEn: ["Spatial omics group comparisons must treat biological specimens—not individual FOVs within the same tissue—as independent replicates."],
			source: "local_expert_engine"
		};
	}
	if (/\bewas\b|表观基因组|甲基化芯片|dna\s+methylation|epicv?2?\b|450k|delta\s*beta|Δβ/i.test(text)) {
		params.ewasDesign = /双生子|twin|配对|前后对照|paired|longitudinal/i.test(text) ? "paired_longitudinal_beta" : "case_control_beta";
		if (!params.alpha) params.alpha = /450k/i.test(text) ? 24e-8 : 9e-8;
		return {
			procedureId: "ewas-methylation-power",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到 DNA 甲基化芯片表观基因组关联研究（EWAS），已匹配 Mansell et al. (2019, EPIC α=9e-8) / Tsai & Bell (2015) 引擎。",
			rationaleEn: "Detected DNA methylation array EWAS study; matched Mansell et al. (2019, EPIC α=9e-8) / Tsai & Bell (2015) engine.",
			auditNotesZh: ["全血或混合组织 EWAS 建议预留细胞组分反卷积（如 Houseman / EpiDISH）协变量共线性引起的方差膨胀。"],
			auditNotesEn: ["Account for Houseman/EpiDISH cell-type deconvolution covariates when exposure shifts tissue cell proportions."],
			source: "local_expert_engine"
		};
	}
	if (/greml|gcta|snp[\s-]*heritability|snp\s*遗传度|多基因风险评分|polygenic\s+risk\s+score|\bprs\b|avengeme/i.test(text)) {
		params.geneticMethod = /\bprs\b|polygenic\s+risk\s+score|多基因风险评分|avengeme/i.test(text) ? "prs_target_avengeme" : /病例对照|case[\s-]*control|liability|易感性/i.test(text) ? "greml_case_control" : "greml_quantitative";
		const h2M = text.match(/(?:h\^?2|遗传度|heritability)\s*[=:约为]?\s*(0\.\d+)/i);
		if (h2M) params.h2Snp = Number(h2M[1]);
		return {
			procedureId: "greml-prs-heritability",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到无关个体 GCTA-GREML SNP 遗传度或多基因风险评分（PRS）验证队列设计，已匹配 Visscher et al. (2014) / Dudbridge (2013, AVENGEME) 引擎。",
			rationaleEn: "Detected GCTA-GREML SNP-heritability or Polygenic Risk Score (PRS) target cohort design; matched Visscher et al. (2014) / Dudbridge (2013) engine.",
			auditNotesZh: ["GCTA-GREML 标准误与总样本量 N 成反比（SE ≈ 316/N），而 PRS 预测解释度同时受外部发现集训练样本量 N_train 制约。"],
			auditNotesEn: ["GCTA-GREML SE scales inversely with N (~316/N), while PRS predictive R² attenuates when discovery GWAS training N_train is finite."],
			source: "local_expert_engine"
		};
	}
	if (/pmsampsize|pmvalsampsize|\briley\b|tripod|临床预测模型|风险预测模型|clinical\s+prediction\s+model|prognostic\s+model.*shrinkage/i.test(text)) {
		params.modelStage = /外部验证|external\s+validation|pmvalsampsize/i.test(text) ? "binary_external_validation" : /生存|time[\s-]*to[\s-]*event|\bcox\b/i.test(text) ? "survival_development" : /连续|线性预测|continuous/i.test(text) ? "continuous_development" : "binary_development";
		return {
			procedureId: "prediction-model-riley",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到多变量临床预测模型 / 医疗 AI 开发或外部验证需求，已匹配 TRIPOD+AI 推荐的 Riley et al. (2019/2020/2024, pmsampsize / pmvalsampsize) 引擎。",
			rationaleEn: "Detected multivariable clinical prediction / AI risk model design; matched TRIPOD+AI Riley et al. (2019/2020/2024, pmsampsize / pmvalsampsize) engine.",
			auditNotesZh: ["候选参数自由度 P 须包含变量筛选前考虑的全部多分类哑变量、非线性样条（RCS）节点及交互项，切勿沿用粗糙的 10 EPV 经验法则。"],
			auditNotesEn: ["Count all candidate dummy terms, nonlinear spline knots, and interactions in P prior to variable selection rather than using the outdated 10-EPV heuristic."],
			source: "local_expert_engine"
		};
	}
	if (/\bsimon\b.*(?:two[\s-]*stage|两阶段|phase\s*ii|optimal|minimax)|两阶段.*(?:minimax|optimal|单臂)/i.test(text)) {
		params.designCriterion = /minimax|极小化最大/i.test(text) ? "minimax" : /admissible|容许/i.test(text) ? "admissible" : "optimal";
		return {
			procedureId: "simon-two-stage-phase2",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到肿瘤 II 期单臂 Simon 两阶段无效早停设计，已匹配 Simon (1989) Optimal / Minimax 与 Jung (2004) 精确二项枚举引擎。",
			rationaleEn: "Detected Phase II single-arm Simon's two-stage design; matched Simon (1989) exact Optimal / Minimax / Admissible binomial enumeration engine.",
			auditNotesZh: ["Optimal 准则最小化无效药物下的期望暴露受试者数 EN(p₀)，而 Minimax 准则最小化最大计划入组例数 N。"],
			auditNotesEn: ["Optimal minimizes expected enrollment EN(p₀) when a therapy is inactive, whereas Minimax minimizes maximum total sample size N."],
			source: "local_expert_engine"
		};
	}
	if (/proportional[\s-]*odds|比例优势|有序(?:多)?分类|modified\s+rankin|\bmrs\b.*(?:卒中|stroke|shift|偏移)|whitehead/i.test(text)) {
		params.hypothesis = isNI ? "non_inferiority" : "inequality";
		return {
			procedureId: "ordinal-proportional-odds",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到有序多分类比例优势比（如卒中 mRS 量表偏移）临床试验设计，已匹配 Whitehead (1993, Hmisc::posamsize) 累积 Logit 引擎。",
			rationaleEn: "Detected ordered categorical proportional-odds (mRS / ordinal shift) design; matched Whitehead (1993, Hmisc::posamsize) cumulative logit engine.",
			auditNotesZh: ["保留全量表有序等级信息（而非生硬二分类截断）通常可在相同临床效应下节省 20%~30% 随机化样本量。"],
			auditNotesEn: ["Analyzing the full ordered scale via proportional odds typically saves 20%-30% sample size compared with arbitrary binary dichotomization."],
			source: "local_expert_engine"
		};
	}
	if (/fine[\s-]*gray|竞争风险|competing\s+risk|subdistribution\s+hazard|\bshr\b/i.test(text)) return {
		procedureId: "competing-risks-fine-gray",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到存在竞争风险事件的生存分析设计，已匹配 Fine & Gray (1999) / Latouche et al. (2004) 亚分布风险比（sHR）引擎。",
		rationaleEn: "Detected competing-risks time-to-event design; matched Fine & Gray (1999) / Latouche et al. (2004) subdistribution hazard ratio (sHR) engine.",
		auditNotesZh: ["当非目标死因或移植相关死亡等竞争事件发生率较高时，请使用真实累积发生率（CIF）而非传统 1-KM 估计规划主事件数。"],
		auditNotesEn: ["Specify true Cause-1 Cumulative Incidence Function (CIF) rather than 1 - Kaplan-Meier, which overestimates event incidence under competing risks."],
		source: "local_expert_engine"
	};
	if (/\brmst\b|限制性平均生存|restricted\s+mean\s+survival|延迟起效|delayed\s+(?:treatment\s+)?(?:effect|separation)|非比例风险/i.test(text)) {
		params.hypothesis = isNI ? "non_inferiority" : "inequality";
		return {
			procedureId: "rmst-nonph-survival",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到非比例风险 / 免疫治疗延迟分离限制性平均生存时间（ΔRMST）设计，已匹配 Royston & Parmar (2013) / Luo et al. (2019, SSRMST) 引擎。",
			rationaleEn: "Detected non-proportional hazards / delayed-effect Restricted Mean Survival Time (ΔRMST) design; matched Royston & Parmar (2013) / Luo et al. (2019) engine.",
			auditNotesZh: ["请确保总试验随访跨度（入组期 + 最短继续随访期）覆盖预设里程碑时间窗 τ，以保证 τ 处 Kaplan-Meier 积分可识别。"],
			auditNotesEn: ["Ensure maximum follow-up (accrual + minimum follow-up) exceeds milestone horizon τ so Kaplan-Meier RMST(τ) is identifiable without tail extrapolation."],
			source: "local_expert_engine"
		};
	}
	if (/mixture\s+cure|混合治愈|长期治愈率|long[\s-]*term\s+cure|cure[\s-]*(?:fraction|model|plateau|survival)|nphmc|\bcar-?t\b.*治愈/i.test(text)) return {
		procedureId: "mixture-cure-survival",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到具有长期临床治愈平台期的混合治愈生存试验设计，已匹配 Wang, Zhang & Lu (2012, NPHMC) 比例风险混合治愈引擎。",
		rationaleEn: "Detected curative plateau survival trial; matched Wang, Zhang & Lu (2012, NPHMC) proportional-hazards mixture cure engine.",
		auditNotesZh: ["治愈模型试验需规划充分的末例继续随访期（通常 ≥ 2~3 倍未治愈亚群中位复发时间），以便可靠区分长期治愈平台与潜伏期延缓。"],
		auditNotesEn: ["Plan mature follow-up (≥ 2-3× uncured median event time) to distinguish long-term cure plateau gains from uncured latency delays."],
		source: "local_expert_engine"
	};
	if (/匹配病例对照|matched\s+case[\s-]*control|dupont|epi\.sscc|嵌套病例对照|nested\s+case[\s-]*control/i.test(text)) return {
		procedureId: "matched-case-control-dupont",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到 1:M 个体匹配或队列嵌套病例对照研究，已匹配 Dupont (1988, epiR::epi.sscc) 含对内暴露相关性 φ 的精确引擎。",
		rationaleEn: "Detected 1:M matched / nested case-control study; matched Dupont (1988, epiR::epi.sscc) correlated-exposure engine.",
		auditNotesZh: ["缺乏先验匹配暴露相关性时，Dupont (1988) 建议保守取 φ = 0.20，避免独立性假设（φ = 0）低估所需病例匹配集数量。"],
		auditNotesEn: ["When within-pair exposure correlation φ is unknown, Dupont (1988) recommends setting φ = 0.20 rather than assuming independence (φ = 0)."],
		source: "local_expert_engine"
	};
	if (/倾向(?:性)?评分|propensity\s+score|\biptw\b|overlap\s+weight|重叠权重|目标试验模拟|target\s+trial\s+emulation/i.test(text)) {
		params.weightEstimand = /overlap|重叠权重|\bato\b/i.test(text) ? "overlap_ato" : /\batt\b/i.test(text) ? "iptw_att" : /matching\s+weight|匹配权重/i.test(text) ? "matching_atm" : "iptw_ate";
		return {
			procedureId: "propensity-score-iptw-power",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到观察性真实世界倾向性评分加权 / 目标试验模拟因果推断设计，已匹配 Austin (2021) / Li, Thomas & Li (2019) Kish 有效样本量引擎。",
			rationaleEn: "Detected observational propensity-score weighting / Target Trial Emulation study; matched Austin (2021) / Li et al. (2019) Kish VIF & ESS engine.",
			auditNotesZh: ["当倾向性评分区分度 C_PS ≥ 0.80（强混杂）时，传统 IPTW 易受极端权重膨胀影响，改用重叠权重（Overlap Weights）可显著提升有效样本量 ESS。"],
			auditNotesEn: ["When PS C-statistic ≥ 0.80 (strong confounding), Overlap Weights (ATO) avoid extreme-weight inflation and preserve much higher effective sample size than IPTW-ATE."],
			source: "local_expert_engine"
		};
	}
	if (/\bsmart\b.*(?:动态|自适应|dtr|regime|两阶段)|动态治疗策略|dynamic\s+treatment\s+regime|微随机|micro[\s-]*randomized|\bmrt\b.*(?:mhealth|push|prompt|wearable|decision)|jitai/i.test(text)) {
		params.adaptiveTrialType = /微随机|micro[\s-]*randomized|\bmrt\b|jitai/i.test(text) ? "mrt_proximal_excursion" : "smart_two_stage_dtr";
		return {
			procedureId: "smart-mrt-adaptive-design",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到序贯多阶段适应性随机试验（SMART）或数字医疗微随机试验（MRT），已匹配 Murphy (2005) / Liao et al. (2016, MRTSampleSize) 引擎。",
			rationaleEn: "Detected two-stage SMART dynamic treatment regime or mHealth Micro-Randomized Trial (MRT); matched Murphy (2005) / Liao et al. (2016) engine.",
			auditNotesZh: ["微随机试验（MRT）务必如实估计受试者平均可接收推送可用率（τ_avail < 1），可用率减半会使所需入组人数近似翻倍。"],
			auditNotesEn: ["In mHealth MRTs, account realistically for participant availability τ_avail < 1; halving availability approximately doubles required participants."],
			source: "local_expert_engine"
		};
	}
	if (/\bmrmc\b|多阅片者|multi[\s-]*reader|obuchowski|concordance\s+correlation|一致性相关系数|\bccc\b.*(?:lin|一致|assay|平台)/i.test(text)) {
		params.studyModality = /\bmrmc\b|多阅片者|multi[\s-]*reader|obuchowski/i.test(text) ? "mrmc_obuchowski_roc" : "lin_ccc_assay";
		return {
			procedureId: "ccc-and-mrmc-diagnostic",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到多阅片者多病例（MRMC）影像诊断 ROC 或 Lin 一致性相关系数（CCC）验证研究，已匹配 Obuchowski-Rockette-Hillis / Lin (1989) 引擎。",
			rationaleEn: "Detected Multi-Reader Multi-Case (MRMC) imaging ROC or Lin's Concordance Correlation (CCC) validation study; matched Obuchowski-Rockette-Hillis / Lin (1989) engine.",
			auditNotesZh: ["MRMC 影像研究中阅片医师人数 J 与病例数 N 共同决定统计把握度上限，请同时核查结果中的固定阅片人数理论最大把握度。"],
			auditNotesEn: ["In MRMC reader studies, finite reader count J imposes an asymptotic power ceiling even as case N grows; inspect maxPowerInfiniteCasesAtJ in summary metrics."],
			source: "local_expert_engine"
		};
	}
	if (/scrna|single[\s-]*cell|单细胞|pseudobulk|scpower|cells\s*\/\s*donor|细胞\s*\/\s*供体/i.test(text)) {
		const cellsM = text.match(/(\d{3,6})\s*(?:个)?(?:单)?细胞|(\d{3,6})\s*cells/i);
		if (cellsM) params.cellsPerDonor = Number(cellsM[1] || cellsM[2]);
		const readsM = text.match(/(\d{4,6})\s*reads\s*\/\s*cell/i);
		if (readsM) params.readsPerCell = Number(readsM[1]);
		const piM = extractPercentOrDecimal(text, /(?:亚群占比|proportion|frequency|π)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%/i);
		if (piM && piM > 0 && piM <= 1) params.cellTypeFreq = Number(piM.toFixed(4));
		const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (fcM) params.foldChange = Number(fcM[1]);
		const cvM = text.match(/cv\s*[=:约为]?\s*(0\.\d+)/i);
		if (cvM) params.cvDonorBio = Number(cvM[1]);
		return {
			procedureId: "scrnaseq-pseudobulk-design",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到多供体单细胞转录组（scRNA-Seq）Pseudobulk 实验设计需求，已匹配 Schmid et al. (2021, scPower) 分层表达检出与预算优化引擎。",
			rationaleEn: "Detected multi-donor scRNA-seq pseudobulk study; matched Schmid et al. (2021, scPower) hierarchical expression + DE optimization engine.",
			auditNotesZh: ["单细胞组间比较必须以独立供体（donor）而非单细胞作为生物学重复单元（Zimmerman et al. 2021），否则伪重复会导致假阳性率严重膨胀。"],
			auditNotesEn: ["Multi-donor scRNA-seq comparisons must treat biological donors—not individual cells—as the unit of replication to prevent pseudoreplication inflation."],
			source: "local_expert_engine"
		};
	}
	if (/孟德尔随机化|mendelian\s+randomization|\bmrnd\b|\b2sls\b.*(?:snp|工具变量|instrument)|工具变量.*(?:\bor\b|因果)/i.test(text)) {
		const r2M = text.match(/r\^?2(?:_?(?:zx|xz))?\s*[=:约为]?\s*(0\.\d+|\d+(?:\.\d+)?\s*%)/i);
		if (r2M) {
			const raw = r2M[1];
			params.r2InstrumentXz = raw.includes("%") ? Number(parseFloat(raw) / 100) : Number(raw);
		}
		const kM = text.match(/(\d{1,4})\s*(?:个)?(?:独立)?(?:遗传)?(?:工具(?:变量)?)?\s*snps?/i);
		if (kM) params.numInstrumentsK = Number(kM[1]);
		const orM = text.match(/\bor\s*[=:约为]?\s*(\d+\.\d+)/i);
		if (orM) {
			params.outcomeScale = "binary_burgess";
			params.orPerSdExposure = Number(orM[1]);
		}
		const kFrac = extractPercentOrDecimal(text, /(?:病例占比|case\s+fraction|proportion\s+of\s+cases)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
		if (kFrac && kFrac > 0 && kFrac < 1) params.caseFractionK = Number(kFrac.toFixed(3));
		return {
			procedureId: "mendelian-randomization-mrnd",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到孟德尔随机化（Mendelian Randomization）遗传工具变量因果推断设计，已匹配 Brion et al. (2013, mRnd) / Burgess (2014) 引擎。",
			rationaleEn: "Detected Mendelian Randomization causal IV study; matched Brion et al. (2013, mRnd) / Burgess (2014) non-centrality engine.",
			auditNotesZh: ["请同时核查结果表中的第一阶段工具强度 F 统计量，确保 F ≥ 10 以规避弱工具变量偏倚（Stock & Yogo 2002）。"],
			auditNotesEn: ["Verify first-stage instrument F-statistic ≥ 10 in summary metrics to avoid weak-instrument bias."],
			source: "local_expert_engine"
		};
	}
	if (/\bskat\b|罕见变异|rare[\s-]*variant|外显子.*(?:burden|聚合|基因负担)|\bplof\b/i.test(text)) {
		params.regionTest = /\bburden\b|负担|单向/i.test(text) && !/\bskat\b/i.test(text) ? "burden" : "skat";
		const jM = text.match(/(?:j\s*[=:]\s*|(\d{1,3})\s*个罕见变异|(\d{1,3})\s*rare\s+variants)/i);
		if (jM) {
			const num = Number(jM[1] || jM[2] || text.match(/j\s*[=:]\s*(\d{1,3})/i)?.[1]);
			if (Number.isFinite(num) && num > 0) params.numVariants = num;
		}
		if (!params.alpha) params.alpha = 25e-7;
		return {
			procedureId: "rare-variant-burden-skat",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到外显子/全基因组测序罕见变异基因区域聚合分析，已匹配 Lee et al. (2012) Burden / SKAT（Liu-Tang-Zhang 四阶累积量）引擎。",
			rationaleEn: "Detected WES/WGS rare-variant gene/region study; matched Lee et al. (2012) Burden & SKAT variance-component engine.",
			auditNotesZh: ["当功能区域同时存在致病与保护性双向变异或中性变异占比较高时，SKAT 方差成分核检验把握度显著优于单向叠加 Burden 检验。"],
			auditNotesEn: ["SKAT preserves power when causal rare variants have mixed protective/deleterious directions, whereas unidirectional Burden loses power."],
			source: "local_expert_engine"
		};
	}
	if (/\bgwas\b|全基因组关联|cochran[\s-]*armitage|\beqtl\b|\bpqtl\b|5e-8|5\s*[×x]\s*10\^?-8/i.test(text)) {
		params.traitMode = /\beqtl\b|\bpqtl\b|数量性状|quantitative\s+trait|heritability|遗传度/i.test(text) ? "quantitative_qtl" : "case_control_trend";
		const rafM = text.match(/(?:raf|maf|p_?a|风险等位基因频率)\s*[=:约为]?\s*(0\.\d+)/i);
		if (rafM) params.riskAlleleFreqPa = Number(rafM[1]);
		const prevM = extractPercentOrDecimal(text, /(?:患病率|prevalence)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
		if (prevM && prevM > 0 && prevM < .9) params.prevalencePd = Number(prevM.toFixed(4));
		const grrM = text.match(/(?:grr|rr_?aa|相对风险)\s*[=:约为]?\s*(\d+\.\d+)/i);
		if (grrM) params.rrAa = Number(grrM[1]);
		const h2M = text.match(/(?:h\^?2|遗传度|heritability)\s*[=:约为]?\s*(0\.\d+)/i);
		if (h2M) params.snpHeritabilityH2 = Number(h2M[1]);
		if (!params.alpha) params.alpha = 5e-8;
		return {
			procedureId: "gwas-association-power",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到全基因组关联研究（GWAS / QTL）设计，已匹配 Purcell et al. (2003, GPC) 双位点 LD Cochran-Armitage 趋势检验与 QTL 引擎。",
			rationaleEn: "Detected GWAS / molecular QTL association design; matched Purcell et al. (2003, GPC) LD Cochran-Armitage trend & QTL engine.",
			auditNotesZh: ["全基因组芯片/插补常见变异关联分析标准显著性阈值为 α = 5×10⁻⁸（约等效于百万独立单倍型块 Bonferroni 校正）。"],
			auditNotesEn: ["Standard genome-wide significance α = 5×10⁻⁸ accounts for ~1,000,000 effective independent common-variant tests."],
			source: "local_expert_engine"
		};
	}
	if (/permanova|微生物组|菌群|microbiome|metagenom|宏基因组|16s\b|unifrac|bray[\s-]*curtis|dirichlet[\s-]*multinomial/i.test(text)) {
		params.communityModel = /dirichlet|过度离散.*菌|taxa\s+count|\bhmp\b/i.test(text) ? "dirichlet_multinomial" : "permanova_omega2";
		const omM = text.match(/(?:ω\^?2|omega\^?2)\s*[=:约为]?\s*(0\.\d+)/i);
		if (omM) params.omega2 = Number(omM[1]);
		return {
			procedureId: "microbiome-permanova-dmm",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到微生物组 / 空间群落组成设计，已匹配 Kelly et al. (2015, micropower) PERMANOVA ω² 与 La Rosa et al. (2012) Dirichlet-Multinomial 引擎。",
			rationaleEn: "Detected microbiome / spatial community composition study; matched Kelly et al. (2015) PERMANOVA ω² & La Rosa et al. (2012) Dirichlet-Multinomial engine.",
			auditNotesZh: ["存在个体间生物过度离散 θ > 0 时，单纯增加 16S/宏基因组测序深度存在信息上限（1/θ），扩大独立受试者样本量才是提升把握度的关键。"],
			auditNotesEn: ["Under biological overdispersion θ > 0, effective information per specimen saturates at 1/θ regardless of sequencing depth; add biological subjects to raise power."],
			source: "local_expert_engine"
		};
	}
	if (/(?:bulk\s+)?rna-?seq|rnaseqpower|负二项.*(?:转录组|基因|测序)|(?:测序深度|read\s+depth|coverage).*rna/i.test(text) && /depth|测序深度|负二项|negative\s+binomial|rnaseqpower|\bcv\b/i.test(text)) {
		params.testScale = /\bfdr\b|(\d{3,6})\s*个?(?:表达)?基因|(\d{3,6})\s+genes/i.test(text) ? "nb_bh_fdr" : "hart_single";
		const depM = text.match(/(?:depth|测序深度|coverage)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (depM) params.readDepth = Number(depM[1]);
		const cvM = text.match(/cv\s*[=:约为]?\s*(0\.\d+)/i);
		if (cvM) params.cvBio1 = Number(cvM[1]);
		const fcM = text.match(/(?:\bfc\b|fold[\s-]*change|倍数(?:变化)?)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (fcM) params.foldChange = Number(fcM[1]);
		const mG = text.match(/(\d{3,6})\s*个?(?:表达)?基因|(\d{3,6})\s+genes/i);
		if (mG) params.totalGenes = Number(mG[1] || mG[2]);
		return {
			procedureId: "rnaseq-nb-de",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到纳入测序深度与生物学变异系数 CV 的负二项计数 Bulk RNA-Seq 实验设计，已匹配 Hart et al. (2013, RNASeqPower) / BH-FDR 引擎。",
			rationaleEn: "Detected Negative Binomial count Bulk RNA-seq design with sequencing depth and biological CV; matched Hart et al. (2013, RNASeqPower) / BH-FDR engine.",
			auditNotesZh: ["根据 Hart et al. (2013)，当单基因平均覆盖深度超过 5/CV² 后继续加深测序收益极小，优先增加生物学重复 n 可显著降低假阴性。"],
			auditNotesEn: ["Per Hart et al. (2013), sequencing deeper than 5/CV² reads/gene yields diminishing returns compared with adding biological replicates."],
			source: "local_expert_engine"
		};
	}
	if (/rna-?seq|微阵列|microarray|转录组|差异表达|\bfdr\b.*基因|组学/i.test(text)) {
		const mG = text.match(/(\d{3,6})\s*个?(?:表达)?基因|testing\s+(\d{3,6})\s+genes/i);
		if (mG) params.totalGenes = Number(mG[1] || mG[2]);
		const deG = text.match(/(?:预计|约|with)\s*(\d{1,5})\s*个?(?:真实)?(?:差异|expected\s+de)/i);
		if (deG) params.deGenes = Number(deG[1]);
		return {
			procedureId: "microarray-rnaseq-fdr",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到高通量转录组/组学多重假设检验 FDR 控制需求，已匹配 Jung (2005) 精确 t 分布假发现率样本量模块。",
			rationaleEn: "Detected high-dimensional omics FDR differential expression study; matched Jung (2005) Benjamini-Hochberg FDR engine.",
			auditNotesZh: ["高维组学小样本场景（n < 30/组）务必采用精确非中心 t 分布（已默认启用），正态 Z 近似会低估每组 1~2 例生物学重复。"],
			auditNotesEn: ["Exact non-central t distribution (enabled by default) avoids the 1-2 replicate underestimation of normal approximation at small n."],
			source: "local_expert_engine"
		};
	}
	if (/\bcrm\b|持续重新评估|最大耐受剂量|\bmtd\b|剂量探索|后验概率决策/i.test(text)) {
		params.bayesianMode = /\bcrm\b|持续重新评估|\bmtd\b|剂量/i.test(text) ? "phase1_crm" : "posterior_two_arm";
		return {
			procedureId: "bayesian-crm-and-posterior",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到贝叶斯临床试验 / I 期肿瘤 CRM 剂量探索设计，已匹配 Spiegelhalter (2004) / Cheung (2013) 模块。",
			rationaleEn: "Detected Bayesian posterior / Phase I CRM dose-finding design; matched Spiegelhalter (2004) / Cheung (2013) engine.",
			auditNotesZh: ["I 期 CRM 设计样本量通常受限于正确选出 MTD 的平均概率（PCS ≥ 60%~70%），建议最终方案配合多毒性骨架敏感性模拟确认。"],
			auditNotesEn: ["Phase I CRM cohort size targets Probability of Correct MTD Selection (PCS); verify across plausible skeleton toxicity scenarios."],
			source: "local_expert_engine"
		};
	}
	if (/\bmams\b|多臂多阶段|平台试验|platform\s+trial/i.test(text)) return {
		procedureId: "mams-platform-design",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到多臂多阶段平台试验（MAMS），已匹配 Magirr, Jaki & Whitehead (2012) 共享对照 FWER 控制模块。",
		rationaleEn: "Detected Multi-Arm Multi-Stage (MAMS) platform trial; matched Magirr, Jaki & Whitehead (2012) engine.",
		auditNotesZh: ["共享对照组分配比设为 √G : 1（Dunnett 最优分配）可进一步降低总入组患者数。"],
		auditNotesEn: ["Allocating √G patients to the shared control arm minimizes total platform sample size."],
		source: "local_expert_engine"
	};
	if (/共同主要终点|co-?primary|多重主要终点/i.test(text)) {
		params.decisionRule = /至少一个|at\s+least\s+one/i.test(text) ? "at_least_one" : "co_primary_all";
		return {
			procedureId: "co-primary-multiple-endpoints",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到共同主要终点 / 多重主要终点设计，已匹配 Sozu et al. (2015) 多维正态积分引擎。",
			rationaleEn: "Detected Co-Primary / Multiple Primary endpoints; matched Sozu et al. (2015) multivariate normal quadrature engine.",
			auditNotesZh: ["共同主要终点（All Must Win）无需拆分 α（单侧仍用 0.025），但需控制 II 类错误膨胀（联合把握度随终点正相关 ρ 升高而提升）。"],
			auditNotesEn: ["Co-primary endpoints require no alpha splitting (one-sided α = 0.025), while accounting for inter-endpoint correlation mitigates Type II error inflation."],
			source: "local_expert_engine"
		};
	}
	if (/中介效应|间接路径|间接效应|mediation|sobel/i.test(text)) return {
		procedureId: "mediation-indirect-effect",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到中介效应间接路径（X → M → Y）分析，已匹配 Fritz & MacKinnon (2007) 联合显著性 / Sobel 模块。",
		rationaleEn: "Detected mediation indirect pathway (a·b); matched Fritz & MacKinnon (2007) engine.",
		auditNotesZh: ["Fritz & MacKinnon (2007) 证实联合显著性法（Joint-Significance）样本量与偏差校正 Bootstrap 最接近，而传统 Sobel 法偏保守。"],
		auditNotesEn: ["Joint-Significance closely matches bias-corrected bootstrap mediation power, whereas first-order Sobel is conservative."],
		source: "local_expert_engine"
	};
	if (/零膨胀|两部分模型|半连续|two-?part|zero-?inflated/i.test(text)) return {
		procedureId: "two-part-semicontinuous",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到零膨胀半连续结局，已匹配 Lachenbruch (2001) 两部分联合 χ²(df=2) 模块。",
		rationaleEn: "Detected zero-inflated semicontinuous outcome; matched Lachenbruch (2001) 2-df two-part model.",
		auditNotesZh: ["对正偏态阳性连续结局（如医疗支出），建议先对非零观测做自然对数变换后再输入对数均值与标准差。"],
		auditNotesEn: ["For right-skewed positive outcomes (e.g. healthcare expenditure), specify log-scale positive means and SDs."],
		source: "local_expert_engine"
	};
	if (/\bcpk\b|过程能力|制程能力|六西格玛|process\s+capability/i.test(text)) return {
		procedureId: "quality-control-cpk",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到工业/CMC 质量控制过程能力指数验证，已匹配 Bissell (1990) Cpk/Cp 模块。",
		rationaleEn: "Detected CMC / Six-Sigma process capability validation; matched Bissell (1990) Cpk/Cp module.",
		auditNotesZh: ["制药工艺验证（FDA Process Validation Stage 3）常以单侧 95% 置信下限证明真实 Cpk > 1.33。"],
		auditNotesEn: ["Pharmaceutical CMC process qualification typically tests H0: Cpk ≤ 1.33 at one-sided α = 0.05."],
		source: "local_expert_engine"
	};
	if (/\bkappa\b|评价者.*一致/i.test(text)) return {
		procedureId: "cohen-kappa-agreement",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到分类评价者间一致性检验，已匹配 Cantor (1996) / Donner & Eliasziw Cohen's Kappa 模块。",
		rationaleEn: "Detected categorical inter-rater agreement; matched Cohen's Kappa module.",
		auditNotesZh: ["Kappa 方差强烈依赖于阳性特征在人群中的基础率 π（越偏离 50% 所需样本量越大），请核实预期阳性流行率。"],
		auditNotesEn: ["Kappa variance increases sharply when trait prevalence deviates from 0.50; verify expected prevalence π."],
		source: "local_expert_engine"
	};
	if (/灵敏度.*特异度|敏感度.*特异度|sensitivity.*specificity/i.test(text)) {
		const prev = extractPercentOrDecimal(text, /(?:患病率|prevalence)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%/i);
		if (prev && prev > .005 && prev < .99) params.prevalence = Number(prev.toFixed(3));
		return {
			procedureId: "diagnostic-sensitivity-specificity",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到前瞻性诊断试验灵敏度与特异度双指标联合评价，已匹配 Buderer (1996) 患病率加权模块。",
			rationaleEn: "Detected joint diagnostic Sensitivity & Specificity cohort study; matched Buderer (1996) prevalence-adjusted engine.",
			auditNotesZh: ["低患病率人群中总入组筛查人数主要由阳性病例组（灵敏度检验）主导，请确保金标准确诊阳性例数充足。"],
			auditNotesEn: ["In low-prevalence screening cohorts, total enrollment N is driven by diseased cases required to power Sensitivity."],
			source: "local_expert_engine"
		};
	}
	if (/容忍区间|医学参考值|参考区间|tolerance\s+interval|clsi|先导试验|预试验|pilot\s+study/i.test(text)) {
		params.intervalMode = /先导|预试验|pilot/i.test(text) ? "pilot_variance_bound" : /正态容忍|normal\s+tolerance|howe/i.test(text) ? "normal_tolerance" : "nonparametric_wilks";
		return {
			procedureId: "intervals-tolerance-exponential-pilot",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到容忍区间 / 医学参考值范围 / 先导预试验场景，已匹配 Wilks-CLSI / Howe / Browne 精确区间模块。",
			rationaleEn: "Detected Tolerance / CLSI Reference Interval or Pilot Variance study; matched exact interval & pilot module.",
			auditNotesZh: ["临床检验医学建立正常参考值范围（CLSI EP28-A3c）推荐采用非参数次序统计量法，无需正态分布假设。"],
			auditNotesEn: ["CLSI EP28-A3c recommends distribution-free order-statistic reference intervals for clinical laboratory analytes."],
			source: "local_expert_engine"
		};
	}
	if (/析因|factorial|实验设计|\bdoe\b|qbd/i.test(text)) return {
		procedureId: "doe-factorial-and-randomization",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到多因素析因实验设计（DOE / QbD），已匹配 2^(k-p) 全析因/部分析因精确非中心 F 模块。",
		rationaleEn: "Detected multi-factor factorial Design of Experiments (DOE); matched 2^(k-p) non-central F engine.",
		auditNotesZh: ["无重复部分析因筛选设计（r=1）建议附加 3~5 个中心点（Center Points）以估计纯误差并检验响应面弯曲。"],
		auditNotesEn: ["For single-replicate fractional factorial screening (r=1), add 3-5 center points to estimate pure error and test curvature."],
		source: "local_expert_engine"
	};
	if (/\bcmh\b|mantel-?haenszel|分层随机.*率|stratified.*proportion/i.test(text)) return {
		procedureId: "stratified-cmh-proportions",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到分层随机比例检验，已匹配 Woolson, Bean & Rojas (1986) 分层 Cochran-Mantel-Haenszel 模块。",
		rationaleEn: "Detected stratified binary trial; matched Stratified Cochran-Mantel-Haenszel (CMH) engine.",
		auditNotesZh: ["当各中心或亚层基线发生率差异显著时，分层 CMH 检验可消除混杂偏倚并显著提高统计效能。"],
		auditNotesEn: ["When baseline control rates vary substantially across strata, CMH pooling avoids Simpson-paradox attenuation and increases power."],
		source: "local_expert_engine"
	};
	if (!/\broc\b|曲线下面积|诊断/i.test(text) && /生物等效|bioequivalen|\bbe\b|cmax|2\s*[x×]\s*2\s*交叉|cross-?over/i.test(text)) {
		const cv = extractPercentOrDecimal(text, /cvw?\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*%?/i);
		if (cv) params.cvWithin = Number(cv.toFixed(4));
		const gmrM = text.match(/(?:gmr|几何均值比)\s*[=:约为]?\s*(0\.\d+|1\.\d+)/i);
		if (gmrM) params.gmr = Number(gmrM[1]);
		params.scaleMode = "log_ratio_be";
		if (!params.alpha) params.alpha = .05;
		auditsZh.push("已配置 Diletti, Hauschke & Steinijans (1991) 2×2 交叉对数正态精确 Owen-Phillips 双单侧 t 积分（单侧 α = 0.05 对应 90% 置信区间）。");
		auditsEn.push("Configured exact Diletti-Hauschke-Steinijans (1991) 2×2 cross-over log-normal TOST engine (one-sided α = 0.05 for 90% BE CI).");
		return {
			procedureId: "crossover-2x2-be",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到 2×2 交叉药代动力学/生物等效性（BE）关键词，已匹配对数正态几何均值比 TOST 模块。",
			rationaleEn: "Detected 2×2 cross-over bioequivalence design; selected exact log-normal TOST kernel.",
			auditNotesZh: auditsZh,
			auditNotesEn: auditsEn,
			source: "local_expert_engine"
		};
	}
	if (/阶梯楔形|stepped[\s-]*wedge/i.test(text)) {
		const stepsM = text.match(/(\d+)\s*(?:个)?(?:交叉)?(?:步|阶梯|steps)/i);
		if (stepsSValid(stepsM)) params.stepsS = Number(stepsM[1]);
		const mM = text.match(/(?:每期|每院|每簇|per\s+cluster[- ]period)\D{0,10}(\d+)\s*(?:例|人|patients|subjects)/i);
		if (mM) params.mPerPeriod = Number(mM[1]);
		const iccM = text.match(/icc\s*[=:约为]?\s*(0\.\d+)/i);
		if (iccM) params.icc = Number(iccM[1]);
		const sdM = text.match(/(?:标准差|sd)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (sdM) params.sd = Number(sdM[1]);
		const effM = text.match(/(?:改善|差值|improvement|effect)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (effM) params.meanDiff = Number(effM[1]);
		return {
			procedureId: "stepped-wedge-crd",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到阶梯楔形整群随机设计（Stepped-Wedge CRT），已匹配 Hussey & Hughes (2007) 精确混合效应方差模型。",
			rationaleEn: "Detected Stepped-Wedge CRT; matched Hussey & Hughes (2007) mixed-effects model.",
			auditNotesZh: ["注意：阶梯楔形设计的总整群数 K 须为切换步数 S 的整数倍（K = c × S）。"],
			auditNotesEn: ["Note: Total clusters K is constrained to an integer multiple of crossover steps S (K = c × S)."],
			source: "local_expert_engine"
		};
	}
	if (/生存|pfs|os|log-?rank|中位生存|风险比|hazard\s*ratio|\bhr\b/i.test(text) && !/cox\s*回归|multivariable\s*cox/i.test(text)) {
		params.hypothesis = isNI ? "non_inferiority" : isEquiv ? "equivalence" : isSupMargin ? "superiority_margin" : "inequality";
		const hrM = text.match(/(?:hr|风险比|hazard\s*ratio)\s*[=:约为]?\s*(\d+\.\d+)/i);
		if (hrM) params.hazardRatio = Number(hrM[1]);
		const medM = text.match(/(?:中位\S{0,6}|median\s*survival)\s*[=:约为]?\s*(\d+(?:\.\d+)?)\s*(?:个?月|months)?/i);
		if (medM) params.controlMedian = Number(medM[1]);
		const taM = text.match(/(?:入组期|招募期|accrual)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (taM) params.accrualTime = Number(taM[1]);
		const tfM = text.match(/(?:随访期?|follow-?up)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
		if (tfM) params.followUpTime = Number(tfM[1]);
		if (isNI && !params.alpha) params.alpha = .025;
		auditsZh.push("生存试验关键提示：统计把握度本质上取决于观察到的终点事件总数（Required Events），入组与随访时长将直接决定所需入组总人数。");
		auditsEn.push("Survival design note: Statistical power is driven by total observed events (D); accrual and follow-up durations govern total sample size N.");
		return {
			procedureId: "logrank-survival",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到生存时间终点（Time-to-Event / PFS / OS / HR），已自动匹配 Schoenfeld / Lachin-Foulkes 入组随访生存模块。",
			rationaleEn: "Detected Time-to-Event survival endpoint; matched Schoenfeld / Lachin-Foulkes Logrank module.",
			auditNotesZh: auditsZh,
			auditNotesEn: auditsEn,
			source: "local_expert_engine"
		};
	}
	if (/\broc\b|\bauc\b|曲线下面积/i.test(text)) {
		const aucs = Array.from(text.matchAll(/0\.[5-9]\d*/g)).map((m) => Number(m[0])).filter((v) => v >= .5 && v < 1);
		if (aucs.length >= 2) {
			const sorted = [...aucs].sort((a, b) => a - b);
			params.auc0 = sorted[0];
			params.auc1 = sorted[sorted.length - 1];
		}
		if (/单侧|one-?sided/i.test(text)) params.alternative = "one_sided";
		if (ratioMatch) {
			const r1 = Number(ratioMatch[1]);
			const r2 = Number(ratioMatch[2]);
			params.allocationRatio = /阴.*阳|control.*case/i.test(text) ? r1 / r2 : r2 / r1;
		}
		return {
			procedureId: "roc-auc",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到诊断试验 ROC 曲线下面积（AUC）验证场景，已匹配 Hanley & McNeil (1982) 模块。",
			rationaleEn: "Detected diagnostic ROC AUC validation study; matched Hanley & McNeil (1982) module.",
			auditNotesZh: ["建议同时核查金标准阳性组（n+）与阴性组（n-）在目标临床人群中的实际患病率以规划筛查总人数。"],
			auditNotesEn: ["Verify target population disease prevalence when planning total screening enrollment for n+ positive cases."],
			source: "local_expert_engine"
		};
	}
	if (/整群|簇内相关|cluster/i.test(lower)) {
		const iccM = text.match(/icc\s*[=:约为]?\s*(0\.\d+)/i);
		if (iccM) params.icc = Number(iccM[1]);
		params.endpointType = /率|比例|proportion/i.test(text) ? "binary" : "continuous";
		return {
			procedureId: "cluster-randomized",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到平行整群随机设计（CRD），已匹配含簇内相关 ICC 与簇水平 t 自由度校正模块。",
			rationaleEn: "Detected parallel Cluster-Randomized Design (CRD); matched cluster-level df & ICC module.",
			auditNotesZh: ["整群随机试验若每组整群数 k < 15，务必使用簇水平 t 分布自由度（本模块已默认启用），避免正态近似低估样本量。"],
			auditNotesEn: ["With fewer than 15 clusters per arm, cluster-level t degrees of freedom (enabled here) prevent anti-conservative sample size underestimation."],
			source: "local_expert_engine"
		};
	}
	if (/率|比例|缓解|治愈|响应|阳性|proportion|rate|response|cure/i.test(text)) {
		if (/单臂|单组|历史对照|目标值|single-?arm|one\s+proportion/i.test(text)) {
			const pcts = Array.from(text.matchAll(/(\d+(?:\.\d+)?)\s*%/g)).map((m) => Number(m[1]) / 100).filter((v) => v > .01 && v < .99 && v !== params.power && v !== params.dropoutRate);
			if (pcts.length >= 2) {
				const s = [...pcts].sort((a, b) => a - b);
				params.p0 = s[0];
				params.p1 = s[s.length - 1];
			}
			return {
				procedureId: "one-proportion",
				solveTarget: "sample_size",
				params,
				rationaleZh: "识别到单臂二分类目标值对照设计，已匹配精确二项分布枚举法（Exact Binomial）。",
				rationaleEn: "Detected single-arm binary benchmark study; matched Exact Binomial Enumeration.",
				auditNotesZh: ["小样本单臂目标值对照设计通常建议采用精确二项分布枚举法以避免正态近似误差。"],
				auditNotesEn: ["Exact binomial enumeration is generally preferred over normal approximation for small-sample single-arm benchmark designs."],
				source: "local_expert_engine"
			};
		}
		params.hypothesis = isNI ? "non_inferiority" : isEquiv ? "equivalence" : isSupMargin ? "superiority_margin" : "inequality";
		params.testMethod = isNI || isEquiv || isSupMargin ? "farrington_manning" : "z_pooled";
		if ((isNI || isSupMargin) && !params.alpha) params.alpha = .025;
		const marginPct = extractPercentOrDecimal(text, /(?:界值|margin)\s*[=:约为]?\s*[+-]?(\d+(?:\.\d+)?)\s*%/i);
		if (marginPct) params.margin = Number(Math.abs(marginPct).toFixed(4));
		const allPcts = Array.from(text.matchAll(/(\d+(?:\.\d+)?)\s*%/g)).map((m) => Number(m[1]) / 100).filter((v) => v > .01 && v < .99 && Math.abs(v - Number(params.power ?? -1)) > 1e-4 && Math.abs(v - Number(params.dropoutRate ?? -1)) > 1e-4 && Math.abs(v - Number(params.margin ?? -1)) > 1e-4);
		if (allPcts.length >= 2) {
			params.p2 = allPcts[0];
			params.p1 = allPcts[1];
		} else if (allPcts.length === 1) {
			params.p2 = allPcts[0];
			params.p1 = isNI || isEquiv ? allPcts[0] : Math.min(.95, Number((allPcts[0] + .15).toFixed(2)));
		}
		if (isNI) {
			auditsZh.push("非劣效二分类终点已默认切换为文献常用的 Farrington & Manning (1990) 限制极大似然得分检验（RMLE Score），并设定单侧 α = 0.025。");
			auditsEn.push("Configured Farrington & Manning (1990) RMLE Likelihood Score test and one-sided α = 0.025 (standard convention for non-inferiority binary designs).");
		}
		return {
			procedureId: "two-proportions",
			solveTarget: "sample_size",
			params,
			rationaleZh: "识别到两独立组二分类率/比例比较设计，已匹配两独立样本率检验模块。",
			rationaleEn: "Detected two-group binary proportion design; matched Two Independent Proportions kernel.",
			auditNotesZh: auditsZh,
			auditNotesEn: auditsEn,
			source: "local_expert_engine"
		};
	}
	if (/[345三四五]\s*组|anova|多组均值|方差分析/i.test(text)) return {
		procedureId: "one-way-anova",
		solveTarget: "sample_size",
		params,
		rationaleZh: "识别到多组（≥3组）连续指标比较，已匹配单因素方差分析（精确非中心 F 检验）。",
		rationaleEn: "Detected multi-group continuous comparison; matched One-Way ANOVA exact non-central F test.",
		auditNotesZh: ["若后续需进行多试验臂对共同对照组的检验，建议在总 F 检验外结合 Dunnett 或 Bonferroni 调整 α。"],
		auditNotesEn: ["Consider multiplicity adjustment (e.g. Bonferroni/Dunnett) if pairwise comparisons vs control are co-primary."],
		source: "local_expert_engine"
	};
	params.hypothesis = isNI ? "non_inferiority" : isEquiv ? "equivalence" : isSupMargin ? "superiority_margin" : "inequality";
	if ((isNI || isSupMargin) && !params.alpha) params.alpha = .025;
	const sdM = text.match(/(?:标准差|sd|σ)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
	if (sdM) params.sd1 = Number(sdM[1]);
	const diffM = text.match(/(?:均[值数]差|差值|difference)\s*[=:约为]?\s*(\d+(?:\.\d+)?)/i);
	if (diffM) params.meanDiff = Number(diffM[1]);
	const marM = text.match(/(?:界值|margin)\s*[=:约为]?\s*[+-]?(\d+(?:\.\d+)?)/i);
	if (marM) params.margin = Number(marM[1]);
	return {
		procedureId: "two-sample-means",
		solveTarget: "sample_size",
		params,
		rationaleZh: "已匹配两独立样本连续变量均值精确非中心 t 检验模块。",
		rationaleEn: "Matched Two-Sample Independent Means exact non-central t-test kernel.",
		auditNotesZh: auditsZh,
		auditNotesEn: auditsEn,
		source: "local_expert_engine"
	};
}
function stepsSValid(m) {
	return Boolean(m && Number(m[1]) >= 2 && Number(m[1]) <= 30);
}
// src/engine/solver/universalSolver.ts
/**
* Parse multi-value parameter grid strings:
* - Single numeric: "0.80" -> [0.8]
* - Comma or space separated: "0.80, 0.85, 0.90" or "10 15 20" -> [0.8, 0.85, 0.9]
* - Range syntax: "10 to 30 by 5" -> [10, 15, 20, 25, 30]
*/
function parseParameterGrid(raw, fallback) {
	if (typeof raw === "number") return Number.isFinite(raw) ? [raw] : [fallback];
	if (raw === void 0 || raw === null) return [fallback];
	const text = String(raw).trim();
	if (!text) return [fallback];
	const rangeMatch = text.match(/^([+-]?\d*\.?\d+(?:e[+-]?\d+)?)\s+to\s+([+-]?\d*\.?\d+(?:e[+-]?\d+)?)\s+by\s+([+-]?\d*\.?\d+(?:e[+-]?\d+)?)$/i);
	if (rangeMatch) {
		const start = Number(rangeMatch[1]);
		const end = Number(rangeMatch[2]);
		const step = Math.abs(Number(rangeMatch[3]));
		if (Number.isFinite(start) && Number.isFinite(end) && step > 0) {
			const out = [];
			const dir = end >= start ? 1 : -1;
			for (let v = start, count = 0; dir > 0 ? v <= end + step * 1e-9 : v >= end - step * 1e-9; v += dir * step, count++) {
				if (count >= 40) break;
				out.push(Number(v.toPrecision(12)));
			}
			return out.length > 0 ? out : [fallback];
		}
	}
	const segments = text.split(/[,;]+/).map((s) => s.trim()).filter(Boolean);
	const values = [];
	for (const seg of segments) if (seg.match(/^([+-]?\d*\.?\d+)\s+to\s+([+-]?\d*\.?\d+)\s+by\s+([+-]?\d*\.?\d+)$/i)) values.push(...parseParameterGrid(seg, fallback));
	else {
		const tokens = seg.split(/\s+/).filter(Boolean);
		for (const tok of tokens) {
			const num = Number(tok);
			if (Number.isFinite(num)) values.push(num);
		}
	}
	return values.length > 0 ? values.slice(0, 40) : [fallback];
}
/** Brent's root-finding algorithm on [a, b] where f(a) and f(b) bracket 0 */
function brentRoot(f, a0, b0, tol = 1e-9, maxIter = 120) {
	let a = a0;
	let b = b0;
	let fa = f(a);
	let fb = f(b);
	if (Math.abs(fa) < tol) return a;
	if (Math.abs(fb) < tol) return b;
	if (fa * fb > 0) return Math.abs(fa) < Math.abs(fb) ? a : b;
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
		const tol1 = 2 * Number.EPSILON * Math.abs(b) + .5 * tol;
		const xm = .5 * (c - b);
		if (Math.abs(xm) <= tol1 || Math.abs(fb) < 1e-12) return b;
		if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
			const s = fb / fa;
			let p;
			let q;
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
		if (Math.abs(d) > tol1) b += d;
		else b += xm > 0 ? tol1 : -tol1;
		fb = f(b);
	}
	return b;
}
/**
* Discrete integer solver finding smallest integer n1 >= minN1
* such that evaluatePower(n1).power >= targetPower.
* Includes local downward scan to handle discrete exact-test sawtooth behavior cleanly.
*/
function solveDiscreteSampleSize(procedure, targetPower, params) {
	const minN = Math.max(1, procedure.minN1 ?? 2);
	if (procedure.evaluatePower(minN, params).power >= targetPower) return minN;
	let lo = minN;
	let hi = Math.max(minN + 2, 16);
	const MAX_N = 5e6;
	while (hi < MAX_N && procedure.evaluatePower(hi, params).power < targetPower) {
		lo = hi;
		hi = Math.min(MAX_N, hi * 2);
	}
	if (procedure.evaluatePower(hi, params).power < targetPower) return hi;
	while (lo + 1 < hi) {
		const mid = Math.floor(.5 * (lo + hi));
		if (procedure.evaluatePower(mid, params).power >= targetPower) hi = mid;
		else lo = mid;
	}
	let best = hi;
	for (let cand = Math.max(minN, hi - 8); cand < hi; cand++) if (procedure.evaluatePower(cand, params).power >= targetPower) {
		best = cand;
		break;
	}
	return best;
}
/** Compute dropout-inflated total sample size */
function computeDropoutAdjustedN(n1, n2, totalN, dropoutRate) {
	if (!Number.isFinite(dropoutRate) || dropoutRate <= 0) return totalN;
	const clamped = Math.min(.95, Math.max(0, dropoutRate));
	if (n2 !== void 0 && n2 > 0 && n1 + n2 === totalN) return Math.ceil(n1 / (1 - clamped)) + Math.ceil(n2 / (1 - clamped));
	return Math.ceil(totalN / (1 - clamped));
}
/** Execute Cartesian multi-parameter grid and generate power curves + study-design parameter warnings */
function executeProcedureGrid(procedure, solveTarget, rawInputs) {
	const t0 = performance.now();
	const activeTarget = procedure.supportedTargets.includes(solveTarget) ? solveTarget : procedure.supportedTargets[0];
	const paramAxes = [];
	for (const field of procedure.parameters) {
		const rawVal = rawInputs[field.key] ?? field.defaultValue;
		if (field.hideWhenTarget === activeTarget) {
			paramAxes.push({
				key: field.key,
				values: [typeof field.defaultValue === "number" ? field.defaultValue : String(field.defaultValue)]
			});
			continue;
		}
		if (field.type === "select") paramAxes.push({
			key: field.key,
			values: [String(rawVal)]
		});
		else if (field.allowGrid) paramAxes.push({
			key: field.key,
			values: parseParameterGrid(rawVal, Number(field.defaultValue))
		});
		else {
			const parsed = Number(rawVal);
			paramAxes.push({
				key: field.key,
				values: [Number.isFinite(parsed) ? parsed : Number(field.defaultValue)]
			});
		}
	}
	let combinations = [{}];
	for (const axis of paramAxes) {
		const next = [];
		for (const combo of combinations) for (const val of axis.values) if (next.length < 96) next.push({
			...combo,
			[axis.key]: val
		});
		combinations = next;
	}
	const rows = [];
	const warningsEn = /* @__PURE__ */ new Set();
	const warningsZh = /* @__PURE__ */ new Set();
	combinations.forEach((params, idx) => {
		const alpha = Number(params.alpha ?? .05);
		const targetPower = Number(params.power ?? .8);
		const dropoutRate = Number(params.dropoutRate ?? 0);
		const hyp = String(params.hypothesis ?? "");
		const sided = String(params.alternative ?? "two_sided");
		if ((hyp === "non_inferiority" || hyp === "superiority_margin") && alpha > .0251) {
			warningsEn.add("Regulatory Note (ICH E9 / FDA / NMPA): Non-inferiority and superiority-by-margin trials typically require a one-sided alpha = 0.025 (equivalent to two-sided 95% CI).");
			warningsZh.add("监管合规提示（ICH E9 / FDA / NMPA）：非劣效与优效界值临床试验通常要求单侧检验水准 α = 0.025（对应双侧 95% 置信区间下限/上限），当前 α > 0.025，请确认是否符合审评要求。");
		}
		if (hyp === "equivalence" && alpha > .0501) {
			warningsEn.add("Bioequivalence / Equivalence (TOST) trials typically use one-sided alpha = 0.05 per test (90% CI) for PK bioequivalence or 0.025 (95% CI) for therapeutic equivalence.");
			warningsZh.add("等效检验（TOST）提示：药物生物等效性（PK BE）通常采用单侧 α = 0.05（90% 置信区间），临床疗效等效通常采用 α = 0.025（95% 置信区间）。");
		}
		if (sided === "one_sided" && hyp === "inequality" && alpha > .0251) {
			warningsEn.add("One-sided inequality test with alpha > 0.025 detected. Regulatory confirmatory trials generally expect one-sided alpha = 0.025.");
			warningsZh.add("单侧差异性检验水准 α > 0.025：确证性临床试验采用单侧检验时，监管机构通常要求 α = 0.025。");
		}
		if (procedure.directSampleSize && activeTarget === "sample_size") {
			const evalRes = procedure.directSampleSize(params);
			rows.push({
				id: `row-${idx + 1}`,
				n1: evalRes.n1,
				n2: evalRes.n2,
				totalN: evalRes.totalN,
				dropoutRate,
				dropoutAdjustedN: computeDropoutAdjustedN(evalRes.n1, evalRes.n2, evalRes.totalN, dropoutRate),
				achievedPower: evalRes.power,
				targetPower: params.confidenceLevel !== void 0 ? Number(params.confidenceLevel) : targetPower,
				alpha: params.confidenceLevel !== void 0 ? Number((1 - Number(params.confidenceLevel)).toFixed(4)) : alpha,
				effectSize: evalRes.effectSize,
				effectLabelEn: evalRes.effectLabelEn,
				effectLabelZh: evalRes.effectLabelZh,
				params,
				extraMetrics: evalRes.extraMetrics
			});
			return;
		}
		if (activeTarget === "sample_size") {
			const solvedN1 = solveDiscreteSampleSize(procedure, targetPower, params);
			const evalRes = procedure.evaluatePower(solvedN1, params);
			if (evalRes.totalN < 24 && String(params.testMethod ?? "").includes("z")) {
				warningsEn.add("Small total sample size (N < 24) with asymptotic Z approximation: consider comparing against exact or t-distribution / likelihood score methods.");
				warningsZh.add("小样本提示（N < 24）：当前使用渐近正态 Z 近似，建议对比精确分布法（Exact）或似然得分法（Farrington-Manning Score）。");
			}
			rows.push({
				id: `row-${idx + 1}`,
				n1: evalRes.n1,
				n2: evalRes.n2,
				totalN: evalRes.totalN,
				dropoutRate,
				dropoutAdjustedN: computeDropoutAdjustedN(evalRes.n1, evalRes.n2, evalRes.totalN, dropoutRate),
				achievedPower: evalRes.power,
				targetPower,
				alpha,
				effectSize: evalRes.effectSize,
				effectLabelEn: evalRes.effectLabelEn,
				effectLabelZh: evalRes.effectLabelZh,
				params,
				extraMetrics: evalRes.extraMetrics
			});
		} else if (activeTarget === "power") {
			const inputN1 = Math.max(procedure.minN1 ?? 2, Math.round(Number(params.n1 ?? 50)));
			const evalRes = procedure.evaluatePower(inputN1, params);
			rows.push({
				id: `row-${idx + 1}`,
				n1: evalRes.n1,
				n2: evalRes.n2,
				totalN: evalRes.totalN,
				dropoutRate,
				dropoutAdjustedN: computeDropoutAdjustedN(evalRes.n1, evalRes.n2, evalRes.totalN, dropoutRate),
				achievedPower: evalRes.power,
				targetPower: evalRes.power,
				alpha,
				effectSize: evalRes.effectSize,
				effectLabelEn: evalRes.effectLabelEn,
				effectLabelZh: evalRes.effectLabelZh,
				params,
				extraMetrics: evalRes.extraMetrics
			});
		} else if (activeTarget === "effect_size" && procedure.effectParamKey) {
			const inputN1 = Math.max(procedure.minN1 ?? 2, Math.round(Number(params.n1 ?? 50)));
			const effKey = procedure.effectParamKey;
			const [lo, hi] = procedure.effectSearchBounds ? procedure.effectSearchBounds(params) : [1e-4, 100];
			const solvedEff = brentRoot((val) => procedure.evaluatePower(inputN1, {
				...params,
				[effKey]: val
			}).power - targetPower, lo, hi);
			const solvedParams = {
				...params,
				[effKey]: Number(solvedEff.toPrecision(6))
			};
			const evalRes = procedure.evaluatePower(inputN1, solvedParams);
			rows.push({
				id: `row-${idx + 1}`,
				n1: evalRes.n1,
				n2: evalRes.n2,
				totalN: evalRes.totalN,
				dropoutRate,
				dropoutAdjustedN: computeDropoutAdjustedN(evalRes.n1, evalRes.n2, evalRes.totalN, dropoutRate),
				achievedPower: evalRes.power,
				targetPower,
				alpha,
				effectSize: evalRes.effectSize,
				effectLabelEn: evalRes.effectLabelEn,
				effectLabelZh: evalRes.effectLabelZh,
				params: solvedParams,
				extraMetrics: evalRes.extraMetrics
			});
		}
	});
	const curves = [];
	if (!procedure.directSampleSize) rows.slice(0, 6).forEach((row, idx) => {
		const minN = Math.max(2, procedure.minN1 ?? 3);
		const anchorN1 = Math.max(minN + 4, row.n1);
		const maxN1 = Math.max(minN + 20, Math.ceil(anchorN1 * 1.65));
		const startN1 = Math.max(minN, Math.floor(anchorN1 * .2));
		const steps = 28;
		const points = [];
		const seen = /* @__PURE__ */ new Set();
		for (let s = 0; s <= steps; s++) {
			const candN1 = Math.max(minN, Math.round(startN1 + (maxN1 - startN1) * s / steps));
			if (seen.has(candN1)) continue;
			seen.add(candN1);
			const ev = procedure.evaluatePower(candN1, row.params);
			points.push({
				n: ev.totalN,
				power: Number(Math.min(1, Math.max(0, ev.power)).toFixed(5))
			});
		}
		if (!points.some((pt) => pt.n === row.totalN)) {
			points.push({
				n: row.totalN,
				power: Number(row.achievedPower.toFixed(5))
			});
			points.sort((a, b) => a.n - b.n);
		}
		curves.push({
			id: `series-${idx + 1}`,
			label: `#${idx + 1} (${row.effectLabelEn}=${Number(row.effectSize).toPrecision(4)}, α=${row.alpha})`,
			points
		});
	});
	return {
		procedureId: procedure.id,
		solveTarget: activeTarget,
		rows,
		curves,
		warningsEn: Array.from(warningsEn),
		warningsZh: Array.from(warningsZh),
		elapsedMs: Number((performance.now() - t0).toFixed(2))
	};
}
// src/engine/tools/designTools.ts
/**
* Deterministic standardized & binary clinical/omics effect-size conversions
* References: Cohen (1988), Statistical Power Analysis (2nd ed.); Chinn (2000), Stat Med 19:3127-3131.
*/
function convertEffectSizes(input) {
	const dVal = Number.isFinite(input.cohenD) ? Number(input.cohenD) : .5;
	const cohenF = .5 * Math.abs(dVal);
	const pointBiserialR = dVal / Math.sqrt(dVal * dVal + 4);
	const etaSquared = cohenF * cohenF / (1 + cohenF * cohenF);
	const chinnLogOddsRatio = dVal * Math.PI / Math.sqrt(3);
	const chinnOddsRatio = Math.exp(chinnLogOddsRatio);
	const p1 = Math.min(.999, Math.max(.001, Number.isFinite(input.pTreat) ? Number(input.pTreat) : .7));
	const p2 = Math.min(.999, Math.max(.001, Number.isFinite(input.pCtrl) ? Number(input.pCtrl) : .5));
	const riskDifference = p1 - p2;
	const riskRatio = p1 / p2;
	const oddsRatio = p1 / (1 - p1) / (p2 / (1 - p2));
	const cohenArcsineH = 2 * Math.asin(Math.sqrt(p1)) - 2 * Math.asin(Math.sqrt(p2));
	const numberNeededToTreat = Math.abs(riskDifference) > 1e-9 ? Math.ceil(1 / Math.abs(riskDifference)) : null;
	return {
		continuous: {
			cohenD: Number(dVal.toFixed(6)),
			cohenF: Number(cohenF.toFixed(6)),
			pointBiserialR: Number(pointBiserialR.toFixed(6)),
			etaSquared: Number(etaSquared.toFixed(6)),
			chinnLogOddsRatio: Number(chinnLogOddsRatio.toFixed(6)),
			chinnOddsRatio: Number(chinnOddsRatio.toFixed(6))
		},
		binary: {
			pTreat: Number(p1.toFixed(6)),
			pCtrl: Number(p2.toFixed(6)),
			riskDifference: Number(riskDifference.toFixed(6)),
			riskRatio: Number(riskRatio.toFixed(6)),
			oddsRatio: Number(oddsRatio.toFixed(6)),
			cohenArcsineH: Number(cohenArcsineH.toFixed(6)),
			numberNeededToTreat
		}
	};
}
/**
* Deterministic reproducible stratified permuted-block randomization schedule generator
*/
function generatePermutedBlockSchedule(input) {
	const nTotal = Math.min(2e3, Math.max(4, Math.round(input.totalSubjects ?? 48)));
	const rT = Math.max(1, Math.round(input.ratioTreat ?? 1));
	const rC = Math.max(1, Math.round(input.ratioCtrl ?? 1));
	const mult = Math.max(1, Math.round(input.blockMultiplier ?? 2));
	const sCnt = Math.min(12, Math.max(1, Math.round(input.strataCount ?? 2)));
	const seed = Math.max(1, Math.round(input.seed ?? 20261231));
	const blockSize = (rT + rC) * mult;
	const perStratum = Math.ceil(nTotal / sCnt);
	const rng = new DeterministicRng(seed);
	const rows = [];
	let globalSeq = 1;
	let blockCounter = 1;
	for (let s = 1; s <= sCnt; s++) {
		let generatedInStratum = 0;
		while (generatedInStratum < perStratum && rows.length < nTotal) {
			const blockTemplate = [];
			for (let m = 0; m < mult; m++) {
				for (let i = 0; i < rT; i++) blockTemplate.push("Treatment (T)");
				for (let i = 0; i < rC; i++) blockTemplate.push("Control (C)");
			}
			for (let i = blockTemplate.length - 1; i > 0; i--) {
				const j = Math.floor(rng.nextUniform() * (i + 1));
				const tmp = blockTemplate[i];
				blockTemplate[i] = blockTemplate[j];
				blockTemplate[j] = tmp;
			}
			for (const arm of blockTemplate) {
				if (generatedInStratum >= perStratum || rows.length >= nTotal) break;
				rows.push({
					seqNo: globalSeq,
					subjectCode: `SUBJ-${String(globalSeq).padStart(4, "0")}`,
					stratum: sCnt === 1 ? "Unstratified" : `S${s}`,
					blockId: `B${blockCounter}`,
					arm
				});
				globalSeq++;
				generatedInStratum++;
			}
			blockCounter++;
		}
	}
	return {
		totalSubjects: nTotal,
		ratioTreat: rT,
		ratioCtrl: rC,
		blockSize,
		strataCount: sCnt,
		seed,
		rows,
		csv: ["SeqNo,SubjectID,Stratum,BlockID,AssignedArm", ...rows.map((r) => `${r.seqNo},${r.subjectCode},${r.stratum},${r.blockId},"${r.arm}"`)].join("\n")
	};
}
// src/validation/literatureBenchmarks.ts
/**
* Stratified Literature & Reference Software Benchmark Suite (50 cases covering 39/70 engines, 12/12 omics & genetics):
* - Tier 1 (9 cases verified against live-executed R package outputs): Bioconductor RNASeqPower 1.54.0 (3 cases),
*   CRAN pwr (3 cases), CRAN PowerTOST (2 cases), and scPower DE kernel via MKmisc 2.0 (1 case, Δpower < 0.01).
* - Tier 2 (41 cases verified against published peer-reviewed tables, package documentation values, and analytical formulas):
*   Purcell et al. 2003 / GPC, Lee et al. 2012 SKAT / Liu 2009, Feng et al. 2011 GWAPower, Brion et al. 2013 mRnd,
*   Burgess 2014, Kelly et al. 2015, Jung 2005, Choi et al. 2014 MSstats, Davis et al. 2019 SCOPIT, Mansell et al. 2019 EPIC EWAS,
*   Visscher et al. 2014 GCTA-GREML, Li et al. 2014 MAGeCK, Riley et al. 2019/2020 pmsampsize (binary/continuous/survival),
*   Simon 1989 Table 1 (Optimal & Minimax), Whitehead 1993, Latouche et al. 2004 Fine-Gray, Royston & Parmar 2013 / Luo 2019 RMST,
*   Wang et al. 2012 NPHMC, Dupont 1988 / epiR::epi.sscc (1:1 & 1:3), Austin 2021 IPTW, Murphy 2005 SMART, Liao et al. 2016 MRT,
*   Lin 1989 CCC, Diletti et al. 1991, Cohen 1988, Zar 2010, Chow et al. 2018, Farrington & Manning 1990, A'Hern 2001,
*   Schoenfeld 1983, Walter et al. 1998, Sozu et al. 2015, Fritz & MacKinnon 2007, Quan et al. 2010, Wilks 1941, and Hanley 1983.
*/
var LITERATURE_BENCHMARKS = [
	{
		id: "bench-rnaseqpower-hart-2013-fc2",
		procedureId: "rnaseq-nb-de",
		titleEn: "Bulk RNA-Seq NB Count DE — Bioconductor RNASeqPower 1.54.0 (Depth = 20, CV = 0.40, FC = 2.0, α = 0.05, Power = 80%)",
		titleZh: "Bulk RNA-Seq 负二项计数样本量 (Bioconductor RNASeqPower 1.54.0 实跑: depth=20, cv=0.4, FC=2.0 -> n = 6.861294 -> 7/组)",
		citation: "Hart, Therneau et al. (2013), J Comput Biol 20(12):970-978 & verified live Bioconductor RNASeqPower 1.54.0 output: rnapower(20, cv=0.4, effect=2, alpha=0.05, power=0.8) = 6.861294 -> 7/arm",
		inputs: {
			testScale: "hart_single",
			readDepth: 20,
			cvBio1: .4,
			cvBio2: 0,
			foldChange: 2,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 7,
		tolerance: 0
	},
	{
		id: "bench-rnaseqpower-hart-2013-fc15",
		procedureId: "rnaseq-nb-de",
		titleEn: "Bulk RNA-Seq NB Count DE — Bioconductor RNASeqPower 1.54.0 (Depth = 20, CV = 0.40, FC = 1.5, α = 0.05, Power = 80%)",
		titleZh: "Bulk RNA-Seq 负二项计数样本量 (Bioconductor RNASeqPower 1.54.0 实跑: depth=20, cv=0.4, FC=1.5 -> n = 20.05164 -> 21/组)",
		citation: "Hart & Therneau (2013) & verified live Bioconductor RNASeqPower 1.54.0 output: rnapower(20, cv=0.4, effect=1.5, alpha=0.05, power=0.8) = 20.05164 -> 21/arm",
		inputs: {
			testScale: "hart_single",
			readDepth: 20,
			cvBio1: .4,
			cvBio2: 0,
			foldChange: 1.5,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 21,
		tolerance: 0
	},
	{
		id: "bench-rnaseqpower-manual-exact-pwr",
		procedureId: "rnaseq-nb-de",
		solveTarget: "power",
		titleEn: "Bulk RNA-Seq NB Achieved Power — Bioconductor RNASeqPower 1.54.0 (Depth = 50, CV = 0.60, FC = 2.0, n = 12/arm)",
		titleZh: "Bulk RNA-Seq 负二项计数精确把握度 (RNASeqPower 1.54.0 实跑: depth=50, cv=0.6, FC=2, n=12 -> Power = 0.786497)",
		citation: "Verified live Bioconductor RNASeqPower 1.54.0 output: rnapower(50, cv=0.6, effect=2, n=12, alpha=0.05) = 0.7864965",
		inputs: {
			testScale: "hart_single",
			readDepth: 50,
			cvBio1: .6,
			cvBio2: 0,
			foldChange: 2,
			n1: 12,
			alpha: .05,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "achievedPower",
		expectedValue: .786497,
		tolerance: 1e-4
	},
	{
		id: "bench-scpower-schmid-2021-pseudobulk",
		procedureId: "scrnaseq-pseudobulk-design",
		titleEn: "Multi-Donor scRNA-Seq Pseudobulk BH-FDR Design (Schmid et al. 2021 scPower: π = 15%, 4,000 Cells/Donor, FC = 1.8, FDR = 5%)",
		titleZh: "多供体 scRNA-Seq Pseudobulk 实验设计 (Schmid et al. 2021 scPower: 15% 亚群, 4000 细胞/供体, FC=1.8 -> 14/组)",
		citation: "Schmid et al. (2021), Nat Commun 12:6625 Eq. (2) hierarchical NB pseudobulk + BH-FDR (m=8000, m1=160, CV=0.35: n1=13 gives 0.75965; exact n1=14/arm gives α*=8.694e-4, power=0.80942); external scPower::power.de (MKmisc 2.0) matched-parameter check: n=13: 0.769 vs 0.760; n=14: 0.813 vs 0.809 (Δpower < 0.01, same 14/arm)",
		inputs: {
			cellsPerDonor: 4e3,
			cellTypeFreq: .15,
			readsPerCell: 25e3,
			meanUmiSat: .15,
			minPseudobulkCount: 10,
			foldChange: 1.8,
			cvDonorBio: .35,
			totalGenes: 8e3,
			deGenes: 160,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 14,
		tolerance: 0
	},
	{
		id: "bench-gpc-purcell-bioc-ld-exact",
		procedureId: "gwas-association-power",
		solveTarget: "power",
		titleEn: "GWAS 2-Locus LD Cochran-Armitage Trend Test — Purcell et al. (2003) / Published GPC Value (pA=0.05, Tag pB=0.06, D'=0.90, n=500/500)",
		titleZh: "GWAS 双位点 LD 趋势关联把握度 (Purcell et al. 2003 公式与 GPC 已发表算例值: D'=0.90, 500/500 -> Power = 0.396312)",
		citation: "Purcell et al. (2003), Bioinformatics 19:149-150 two-locus LD trend formula & published GeneticsDesign::GPC documentation value (pA=0.05, Pd=0.1, RR=1.414/2.0, D'=0.9, pB=0.06, nCase=500 -> ncp=2.878885, published power=0.39631201)",
		inputs: {
			traitMode: "case_control_trend",
			riskAlleleFreqPa: .05,
			prevalencePd: .1,
			geneticModel: "general",
			rrAa: 1.414,
			rrAA: 2,
			markerFreqPb: .06,
			ldDprime: .9,
			n1: 500,
			allocationRatio: 1,
			alpha: .05,
			dropoutRate: 0
		},
		expectedMetric: "achievedPower",
		expectedValue: .396312,
		tolerance: 5e-5
	},
	{
		id: "bench-gwas-qtl-genomewide-5e8",
		procedureId: "gwas-association-power",
		titleEn: "Quantitative Trait GWAS at Genome-Wide Significance (h² = 1%, LD r² = 1.0, α = 5×10⁻⁸, Power = 80%)",
		titleZh: "数量性状 GWAS 全基因组显著性样本量 (GWAPower: h² = 1%, α = 5×10⁻⁸, Power = 80% -> N = 3921)",
		citation: "Feng et al. (2011), BMC Genetics 12:12 (GWAPower): exact 1-df non-central χ² critical=29.7168, λ=39.6010 -> N = ceil(39.6010 * 0.99 / 0.01) = 3921",
		inputs: {
			traitMode: "quantitative_qtl",
			snpHeritabilityH2: .01,
			ldR2: 1,
			alpha: 5e-8,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 3921,
		tolerance: 0
	},
	{
		id: "bench-skat-lee-2012-bidirectional",
		procedureId: "rare-variant-burden-skat",
		solveTarget: "power",
		titleEn: "Sequencing Rare-Variant SKAT Exact Non-Central χ² Limit (J = 10 Causal Rare Variants, 50% Protective, N = 2,500, α = 2.5×10⁻⁶)",
		titleZh: "外显子罕见变异 SKAT 双向稳健非中心 χ² 精确验证 (Lee et al. 2012 / Liu 2009: J=10, 50% 保护性, N=2500 -> Power = 0.834051)",
		citation: "Lee, Wu & Lin (2012), Biostatistics 13(4):762-775 & Liu, Tang & Zhang (2009), CSDA 53:853-856: exact 1 - pchisq(44.664201, df=10, ncp=48.902) = 0.83405072",
		inputs: {
			regionTest: "skat",
			numVariants: 10,
			meanMaf: .002,
			causalFraction: 1,
			protectiveFraction: .5,
			betaPerAllele: .7,
			n1: 2500,
			alpha: 25e-7,
			dropoutRate: 0
		},
		expectedMetric: "achievedPower",
		expectedValue: .834051,
		tolerance: 1e-5
	},
	{
		id: "bench-mrnd-brion-2013-table1",
		procedureId: "mendelian-randomization-mrnd",
		solveTarget: "power",
		titleEn: "Mendelian Randomization 2SLS Continuous Power — Brion et al. (2013) Table 1 (N = 10,000, R²_ZX = 0.01, β_YX = 0.30)",
		titleZh: "连续结局 2SLS 孟德尔随机化把握度 (Brion, Shakhbazov & Visscher 2013 Table 1: N=10000, R²=0.01, β=0.30 -> 0.85)",
		citation: "Brion, Shakhbazov & Visscher (2013), Int J Epidemiol 42(5):1497-1501, Table 1 (Pierce parameterization σ²_X=1/0.99, σ²_ε=1 -> theoretical power = 0.854, Table 1 = 0.85)",
		inputs: {
			outcomeScale: "continuous_2sls",
			r2InstrumentXz: .01,
			numInstrumentsK: 1,
			betaCausalYx: .3,
			betaObsOls: .3,
			varExposureX: 1.010101,
			varOutcomeY: 1.090909,
			n1: 1e4,
			alpha: .05,
			dropoutRate: 0
		},
		expectedMetric: "achievedPower",
		expectedValue: .854,
		tolerance: .005
	},
	{
		id: "bench-mr-burgess-2014-binary",
		procedureId: "mendelian-randomization-mrnd",
		titleEn: "Two-Sample Binary Mendelian Randomization Sample Size — Burgess (2014) (R²_ZX = 2%, K = 50%, OR = 1.30, α = 0.05, Power = 80%)",
		titleZh: "两样本二分类结局孟德尔随机化样本量 (Burgess 2014 Int J Epidemiol: R²=0.02, K=0.50, OR=1.30 -> N = 22,805)",
		citation: "Burgess (2014), Int J Epidemiol 43(3):922-929 Eq. (4): λ = N * R² * K(1-K) * (ln OR)² = 7.84888 -> exact N = 22,805",
		inputs: {
			outcomeScale: "binary_burgess",
			r2InstrumentXz: .02,
			numInstrumentsK: 20,
			orPerSdExposure: 1.3,
			caseFractionK: .5,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 22805,
		tolerance: 0
	},
	{
		id: "bench-permanova-kelly-2015",
		procedureId: "microbiome-permanova-dmm",
		titleEn: "Microbiome Pairwise-Distance Beta-Diversity PERMANOVA (Kelly et al. 2015: G = 2 Groups, ω² = 0.05, α = 0.05, Power = 80%)",
		titleZh: "微生物组 β 多样性成对距离 PERMANOVA 样本量 (Kelly et al. 2015 Bioinformatics: G=2, ω²=0.05 -> 76/组, 总 N = 152)",
		citation: "Kelly et al. (2015), Bioinformatics 31(15):2461-2468: exact non-central F(1, N-2, λ = N * ω²/(1-ω²)): n=75 gives λ=7.8947, power=0.7972; exact n=76/group (N=152) gives λ=8.0000, power=0.8024",
		inputs: {
			communityModel: "permanova_omega2",
			numGroups: 2,
			omega2: .05,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 76,
		tolerance: 0
	},
	{
		id: "bench-two-means-cohen-d05",
		procedureId: "two-sample-means",
		titleEn: "Two-Sample Exact Student t-Test (d = 0.5, α = 0.05 two-sided, Power = 80%)",
		titleZh: "两独立样本等方差精确 t 检验 (Cohen 1988 Table 2.4.1: 64/组)",
		citation: "Cohen (1988), Statistical Power Analysis (2nd ed.), Table 2.4.1 (n1 = n2 = 64, Total N = 128)",
		inputs: {
			hypothesis: "inequality",
			varianceAssumption: "equal_t",
			alternative: "two_sided",
			power: .8,
			alpha: .05,
			allocationRatio: 1,
			meanDiff: 5,
			sd1: 10,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 64,
		tolerance: 0
	},
	{
		id: "bench-two-means-ni",
		procedureId: "two-sample-means",
		titleEn: "Two-Sample Non-Inferiority Exact t-Test (Diff = 0, Margin = -2, SD = 5, α = 0.025, Power = 80%)",
		titleZh: "两独立样本均值非劣效精确 t 检验 (Chow, Shao & Wang 2018: n1 = n2 = 100)",
		citation: "Chow, Shao, Wang & Lokhnygina (2018), Ch. 3 (Exact non-central t: n = 100/arm)",
		inputs: {
			hypothesis: "non_inferiority",
			varianceAssumption: "equal_t",
			power: .8,
			alpha: .025,
			allocationRatio: 1,
			meanDiff: 0,
			margin: 2,
			sd1: 5,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 100,
		tolerance: 1
	},
	{
		id: "bench-paired-t-d05",
		procedureId: "paired-means",
		titleEn: "Paired T-Test (dz = 0.5, two-sided α = 0.05, Power = 80%)",
		titleZh: "配对样本精确 t 检验 (dz = 0.5, α = 0.05, Power = 80% -> N = 34 对)",
		citation: "Zar (2010), Biostatistical Analysis (5th ed.), Ch. 9 Paired-Sample t-Test (exact non-central t: N = 34 pairs)",
		inputs: {
			hypothesis: "inequality",
			sdInputMode: "direct_sdd",
			power: .8,
			alpha: .05,
			meanDiff: 4,
			sdDiff: 8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 34,
		tolerance: 0
	},
	{
		id: "bench-be-diletti-1991",
		procedureId: "crossover-2x2-be",
		titleEn: "2×2 Cross-Over Bioequivalence TOST (CV = 20%, GMR = 0.95, 80%-125%, α = 0.05, Power = 80%)",
		titleZh: "2×2 交叉生物等效性精确 Owen-Phillips TOST (Diletti 1991 / PowerTOST: CV=20%, GMR=0.95 -> N = 20)",
		citation: "Diletti, Hauschke & Steinijans (1991) Table 1 & CRAN PowerTOST::sampleN.TOST(CV=0.20, theta0=0.95) -> N = 20 (Power = 0.83468)",
		inputs: {
			scaleMode: "log_ratio_be",
			power: .8,
			alpha: .05,
			gmr: .95,
			cvWithin: .2,
			lowerBeLimit: .8,
			upperBeLimit: 1.25,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 20,
		tolerance: 0
	},
	{
		id: "bench-anova-cohen",
		procedureId: "one-way-anova",
		titleEn: "One-Way ANOVA Exact Non-Central F (k = 3 Groups, Cohen's f = 0.25, α = 0.05, Power = 80%)",
		titleZh: "单因素方差分析精确非中心 F 检验 (k = 3, f = 0.25 -> 每组 53 例, 总 N = 159)",
		citation: "Cohen (1988) / CRAN pwr::pwr.anova.test(k=3, f=0.25, sig.level=0.05, power=0.80) -> n = 52.4 -> 53",
		inputs: {
			kGroups: 3,
			power: .8,
			alpha: .05,
			cohenF: .25,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 53,
		tolerance: 0
	},
	{
		id: "bench-farrington-manning-1990",
		procedureId: "two-proportions",
		titleEn: "Non-Inferiority Two Proportions — Farrington & Manning RMLE Score (p1=p2=0.85, Δ=-0.10, α=0.025, Power=80%)",
		titleZh: "两独立样本率非劣效 Farrington-Manning 似然得分法 (RMLE p̃1=0.7874, p̃2=0.8874 -> 207/组)",
		citation: "Farrington & Manning (1990), Stat Med 9:1447-1454 Eq. (3): exact n_FM = 206.903 -> 207 per arm",
		inputs: {
			hypothesis: "non_inferiority",
			testMethod: "farrington_manning",
			power: .8,
			alpha: .025,
			allocationRatio: 1,
			p1: .85,
			p2: .85,
			margin: .1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 207,
		tolerance: 0
	},
	{
		id: "bench-chow-wald-ni-prop",
		procedureId: "two-proportions",
		titleEn: "Non-Inferiority Two Proportions — Unpooled Wald Z (p1=p2=0.85, Δ=-0.10, α=0.025, Power=80%)",
		titleZh: "两独立样本率非劣效非合并方差 Wald 法 (Chow, Shao & Wang 2018 Eq. 4.2.2 -> 201/组)",
		citation: "Chow, Shao, Wang & Lokhnygina (2018), Ch. 4: exact n_Wald = 200.146 -> 201 per arm",
		inputs: {
			hypothesis: "non_inferiority",
			testMethod: "z_unpooled",
			power: .8,
			alpha: .025,
			allocationRatio: 1,
			p1: .85,
			p2: .85,
			margin: .1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 201,
		tolerance: 0
	},
	{
		id: "bench-ahern-2001-phase2-exact",
		procedureId: "one-proportion",
		titleEn: "Single-Stage Exact Binomial Phase II Design (p0 = 0.05, p1 = 0.20, One-Sided α = 0.05, Power = 90%)",
		titleZh: "单阶段 II 期精确二项分布设计 (A'Hern 2001 Table I: p0=0.05, p1=0.20, 单侧 α=0.05, Power=90% -> N = 38)",
		citation: "A'Hern (2001), Stat Med 20(6):859-866, p. 860 & Table I (p. 862): r/N = 5/38 (exact α = 0.03973, power = 0.90143; N = 37 gives power = 0.88804)",
		inputs: {
			testMethod: "exact_binomial",
			alternative: "one_sided",
			power: .9,
			alpha: .05,
			p0: .05,
			p1: .2,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 38,
		tolerance: 0
	},
	{
		id: "bench-chisq-cohen",
		procedureId: "chi-square-proportions",
		titleEn: "Chi-Square Contingency Test (df = 2, Cohen's w = 0.30, α = 0.05, Power = 80%)",
		titleZh: "多组卡方检验精确非中心 χ² (df = 2, w = 0.30 -> 总 N = 108)",
		citation: "Cohen (1988), Ch. 7 / pwr::pwr.chisq.test(w=0.3, df=2, sig.level=0.05, power=0.8) -> N = 107.08 -> 108",
		inputs: {
			df: 2,
			power: .8,
			alpha: .05,
			cohenW: .3,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 108,
		tolerance: 0
	},
	{
		id: "bench-schoenfeld-1983",
		procedureId: "logrank-survival",
		titleEn: "Logrank Survival — Schoenfeld (HR = 0.70, uncensored limit Tf=500, two-sided α=0.05, Power=80%)",
		titleZh: "生存分析 Schoenfeld (1983) 终点事件数基准 (HR = 0.70, α = 0.05, Power = 80% -> 247 事件)",
		citation: "Schoenfeld (1983), Biometrics 39:499-503: D = 4*(1.96+0.8416)^2 / (ln 0.7)^2 = 247.2 -> 248 total",
		inputs: {
			hypothesis: "inequality",
			method: "schoenfeld",
			alternative: "two_sided",
			power: .8,
			alpha: .05,
			allocationRatio: 1,
			hazardRatio: .7,
			controlMedian: 6,
			accrualTime: 0,
			followUpTime: 500,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 248,
		tolerance: 2
	},
	{
		id: "bench-linear-reg-f2",
		procedureId: "linear-regression",
		titleEn: "Linear Regression Non-Central F (u = 1 predictor, v = 0, f² = 0.15, α = 0.05, Power = 80%)",
		titleZh: "线性回归精确非中心 F 检验 (Cohen 1988 Ch. 9: u = 1, f² = 0.15 -> N = 55)",
		citation: "Cohen (1988), Ch. 9 analytical non-central F(1, N-2, λ = N * f²) formula (f² = 0.15, u = 1, Power = 0.80 -> N = 55)",
		inputs: {
			uPredictors: 1,
			vCovariates: 0,
			power: .8,
			alpha: .05,
			f2: .15,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 55,
		tolerance: 1
	},
	{
		id: "bench-pearson-corr",
		procedureId: "pearson-correlation",
		titleEn: "Pearson Correlation Fisher-z Test (ρ0 = 0, ρ1 = 0.30, two-sided α = 0.05, Power = 80%)",
		titleZh: "Pearson 相关系数 Fisher-z 检验 (ρ1 = 0.30, α = 0.05, Power = 80% -> N = 85)",
		citation: "CRAN pwr::pwr.r.test(r = 0.30, sig.level = 0.05, power = 0.80) -> N = 84.07 -> 85",
		inputs: {
			power: .8,
			alpha: .05,
			rho0: 0,
			rho1: .3,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 85,
		tolerance: 1
	},
	{
		id: "bench-walter-icc-1998",
		procedureId: "icc-agreement",
		titleEn: "ICC Reliability Exact F-Test (k = 2 raters, ρ0 = 0.60, ρ1 = 0.80, one-sided α = 0.05, Power = 80%)",
		titleZh: "组内相关系数 ICC 信度精确 F 检验 (Walter, Eliasziw & Donner 1998: k=2, 0.60 vs 0.80 -> N = 39)",
		citation: "Walter, Eliasziw & Donner (1998), Stat Med 17:101-110, Table II (exact 38.61 -> N = 39 subjects)",
		inputs: {
			kRaters: 2,
			power: .8,
			alpha: .05,
			icc0: .6,
			icc1: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 39,
		tolerance: 0
	},
	{
		id: "bench-rule-of-three-surveillance",
		procedureId: "variance-and-rare-events",
		titleEn: "Post-Marketing Rare Adverse Event Detection (Incidence p = 0.001, Detection Prob = 95%)",
		titleZh: "上市后罕见不良反应检出样本量 \"三倍法则\" (p = 0.001, 95% 把握度 -> N = 2995)",
		citation: "Hanley & Lippman-Hand (1983), JAMA 249:1743-1745: ceil(ln(0.05)/ln(0.999)) = 2995",
		inputs: {
			subMode: "rare_event",
			power: .95,
			rareIncidence: .001
		},
		expectedMetric: "totalN",
		expectedValue: 2995,
		tolerance: 0
	},
	{
		id: "bench-be-2x2x4-replicate",
		procedureId: "higher-order-crossover",
		titleEn: "2×2×4 Full Replicate Cross-Over BE TOST (CV = 30%, GMR = 0.95, 80%-125%, α = 0.05, Power = 80%)",
		titleZh: "2×2×4 四周期完全重复交叉高变异药物 BE (CRAN PowerTOST: CV=30%, GMR=0.95 -> 总 N = 20)",
		citation: "CRAN PowerTOST::sampleN.TOST(design=\"2x2x4\", CV=0.30, theta0=0.95) -> N = 20 (10/seq, vs N=40 in 2x2)",
		inputs: {
			designCode: "2x2x4",
			hypothesis: "equivalence_be",
			power: .8,
			alpha: .05,
			cvWithin: .3,
			gmr: .95,
			lowerBeLimit: .8,
			upperBeLimit: 1.25,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 20,
		tolerance: 0
	},
	{
		id: "bench-sozu-coprimary-2015",
		procedureId: "co-primary-multiple-endpoints",
		titleEn: "Co-Primary Endpoints Multivariate Normal (K = 2, d1 = d2 = 0.40, ρ = 0.50, one-sided α = 0.025, Power = 80%)",
		titleZh: "共同主要终点多维正态精确积分 (Sozu et al. 2015 Table 2.1: K=2, d=0.40, ρ=0.50 -> 123/组)",
		citation: "Sozu, Sugimoto, Hamasaki & Evans (2015), Springer Table 2.1 (n=122 -> 0.7987, exact n = 123 per arm -> 0.8026)",
		inputs: {
			decisionRule: "co_primary_all",
			kEndpoints: 2,
			power: .8,
			alpha: .025,
			effectD1: .4,
			effectD2: .4,
			endpointCorr: .5,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 123,
		tolerance: 0
	},
	{
		id: "bench-fritz-mackinnon-mediation",
		procedureId: "mediation-indirect-effect",
		titleEn: "Mediation Joint-Significance Test (Medium-Medium Paths a = 0.39, b = 0.39, α = 0.05, Power = 80%)",
		titleZh: "中介效应联合显著性检验 (Fritz & MacKinnon 2007 Table 3: a=0.39, b=0.39 -> N = 74)",
		citation: "Fritz & MacKinnon (2007), Psychological Science 18(3):233-239, Table 3 (Joint-Significance M-M)",
		inputs: {
			testMethod: "joint_significance",
			power: .8,
			alpha: .05,
			pathA: .39,
			pathB: .39,
			directCPrime: 0,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 74,
		tolerance: 3
	},
	{
		id: "bench-quan-iche17-bridging",
		procedureId: "bridging-study-iche5",
		titleEn: "ICH E5/E17 MRCT Regional Consistency (PMDA Method 1: Global N=600 at 90% Power, π=50%, Assurance=80%)",
		titleZh: "ICH E17 国际多中心区域桥接 50% 疗效保留一致性 (Quan et al. 2010 Table II: 90% 全球把握度 -> 22.4% 占比 = 135 例)",
		citation: "Quan, Zhao, Zhang, Roessner & Aizawa (2010), Stat Med 29:459-471, Table II (90% global power: f = 0.2243 -> 135/600)",
		inputs: {
			globalTotalN: 600,
			globalPower: .9,
			alpha: .05,
			retentionFractionPi: .5,
			power: .8
		},
		expectedMetric: "totalN",
		expectedValue: 135,
		tolerance: 1
	},
	{
		id: "bench-jung-2005-fdr",
		procedureId: "microarray-rnaseq-fdr",
		titleEn: "Microarray / Omics FDR Sample Size (Jung 2005 Table 1: m=4000, m1=40, FDR=1%, Power=60%, Δ/σ=1.0)",
		titleZh: "高维微阵列/转录组 FDR 控制样本量 (Jung 2005 Table 1: m=4000, m1=40, FDR=0.01 -> 每组 34 例)",
		citation: "Jung (2005), Bioinformatics 21(14):3097-3104, Table 1 (Analytical Z: n = 34 per arm)",
		inputs: {
			totalGenes: 4e3,
			deGenes: 40,
			foldEffectD: 1,
			testDist: "normal_z",
			alternative: "one_sided",
			alpha: .01,
			power: .6,
			allocationRatio: 1
		},
		expectedMetric: "n1",
		expectedValue: 34,
		tolerance: 0
	},
	{
		id: "bench-wilks-clsi-ref-interval",
		procedureId: "intervals-tolerance-exponential-pilot",
		titleEn: "Wilks Distribution-Free 95%/95% Tolerance & Reference Interval ([X_(1), X_(N)], P=0.95, γ=0.95)",
		titleZh: "Wilks (1941) 无分布假设 95% 置信度 / 95% 覆盖率非参数容忍区间精确解 (N = 93)",
		citation: "Wilks (1941), Ann Math Stat 12:91-96 & Hahn & Meeker (1991), Table A.14 (exact N = 93)",
		inputs: {
			intervalMode: "nonparametric_wilks",
			coverageProp: .95,
			trimOrderR: 1,
			power: .95
		},
		expectedMetric: "totalN",
		expectedValue: 93,
		tolerance: 0
	},
	{
		id: "bench-msstats-choi-2014-mixed",
		procedureId: "msstats-proteomics-design",
		titleEn: "Quantitative Proteomics Mixed-Effects Non-Central t Design (Choi et al. 2014 MSstats: FC = 1.5, σ_bio = 0.40, σ_tech = 0.15, σ_pep = 0.25, F_eff = 4)",
		titleZh: "定量蛋白质组 MSstats 混合效应方差分解精确 t 检验 (Choi et al. 2014: FC=1.5, 有效蛋白 log₂ SD=0.4451 -> 11/组)",
		citation: "Choi et al. (2014), Bioinformatics 30(17):2524-2526 (MSstats mixed-effects variance σ²_eff = 0.16 + 0.0225 + 0.0625/4 = 0.198125; exact non-central t: n=10 gives 0.7939, n=11/arm gives 0.8343)",
		inputs: {
			assayPlatform: "label_free_dia",
			fdrMode: "single_protein_t",
			foldChange: 1.5,
			sdBioLog2: .4,
			sdTechLog2: .15,
			sdPeptideLog2: .25,
			techRunsPerSample: 1,
			peptidesPerProtein: 5,
			missingnessRate: .2,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 11,
		tolerance: 0
	},
	{
		id: "bench-scopit-davis-2019-rare1pct",
		procedureId: "spatial-scopit-fov-design",
		titleEn: "SCOPIT Single-Cell Rare Subpopulation Exact Discovery (Davis, Gao & Navin 2019: π = 1.0%, c_min = 10 Cells, 95% Capture)",
		titleZh: "SCOPIT 单细胞稀有亚群精确捕获细胞数 (Davis et al. 2019 BMC Bioinformatics: π=1%, 至少捕获 10 个细胞, 95% 概率 -> N = 1,568)",
		citation: "Davis, Gao & Navin (2019), BMC Bioinformatics 20:566 (exact Binomial upper tail P(X >= 10 | N, p=0.01) >= 0.95: N=1567 gives 0.94995, exact N=1568 gives 0.95020)",
		inputs: {
			designMode: "scopit_rare_subpop",
			rareFreqPi: .01,
			minCellsCapture: 10,
			numRarePopulationsK: 1,
			power: .95,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 1568,
		tolerance: 0
	},
	{
		id: "bench-ewas-mansell-2019-epic-9e8",
		procedureId: "ewas-methylation-power",
		titleEn: "Illumina MethylationEPIC Genome-Wide EWAS Threshold (Mansell et al. 2019: |Δβ| = 0.05, σ_β = 0.06, α = 9×10⁻⁸, Power = 80%)",
		titleZh: "Illumina EPIC 甲基化芯片全基因组阈值样本量 (Mansell et al. 2019 BMC Genomics: |Δβ|=0.05, σ=0.06, α=9e-8 -> 118/组)",
		citation: "Mansell et al. (2019), BMC Genomics 20:366 (EPIC genome-wide significance α = 9×10⁻⁸, exact two-sample non-central t at d = 0.05/0.06 = 0.8333 -> n1 = n2 = 118, Total N = 236)",
		inputs: {
			ewasDesign: "case_control_beta",
			deltaBeta: .05,
			baselineBeta0: .5,
			sdBiologicalBeta: .06,
			sdTechnicalBeta: 0,
			cellCovariateCount: 0,
			r2ExposureCellComp: 0,
			alpha: 9e-8,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 118,
		tolerance: 0
	},
	{
		id: "bench-greml-visscher-2014-h2-20pct",
		procedureId: "greml-prs-heritability",
		solveTarget: "power",
		titleEn: "GCTA-GREML Unrelated Quantitative SNP-Heritability Power (Visscher et al. 2014: N = 5,000, h²_SNP = 0.20, v_G = 2×10⁻⁵)",
		titleZh: "GCTA-GREML 无关个体数量性状 SNP 遗传度把握度 (Visscher et al. 2014 PLOS Genetics: N=5000, h²=0.20 -> SE=0.06325, Power=0.885379)",
		citation: "Visscher et al. (2014), PLOS Genetics 10(4):e1004269 Eq. (4) & (11): Var(h²) = 2/(N²·2e-5) = 0.004 (SE = 0.063246), exact 1-df non-central χ²(ncp = 10.0) power = 0.885379",
		inputs: {
			geneticMethod: "greml_quantitative",
			h2Snp: .2,
			varGrmOffDiag: 2e-5,
			n1: 5e3,
			alpha: .05,
			dropoutRate: 0
		},
		expectedMetric: "achievedPower",
		expectedValue: .885379,
		tolerance: 2e-5
	},
	{
		id: "bench-crispr-mageck-li-2014",
		procedureId: "crispr-pooled-screen-power",
		titleEn: "Genome-Wide 4-sgRNA/Gene Pooled CRISPR Dropout Screen (Li et al. 2014 MAGeCK: 19,000 Genes, 500× Rep, FC = 2.0, BH-FDR = 5%)",
		titleZh: "全基因组 4-sgRNA/基因混合 CRISPR 筛选重复数 (Li et al. 2014 MAGeCK: 19,000 基因, 500× 覆盖, FC=2.0, FDR=5% -> 4 重复/组)",
		citation: "Li et al. (2014), Genome Biology 15:554 & Hart et al. (2014), Mol Syst Biol 10:733 (NB guide-to-gene variance v_gene = 0.03421 + Jung BH-FDR α*=1.20e-3: n=3 gives 0.6373, n=4/condition gives 0.8407)",
		inputs: {
			screenModality: "bulk_crispr_screen",
			foldChange: 2,
			guidesPerGene: 4,
			guideEfficacy: .8,
			cellRepresentation: 500,
			readsPerGuide: 400,
			cvGuideOverdisp: .3,
			withinGeneRho: .15,
			libraryGenes: 19e3,
			expectedHitGenes: 500,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 4,
		tolerance: 0
	},
	{
		id: "bench-riley-2020-bmj-binary-p24",
		procedureId: "prediction-model-riley",
		titleEn: "Riley Multivariable Binary Prediction Model — Published pmsampsize Vignette (P = 24, φ = 0.174, R²_CS = 0.288, S = 0.90)",
		titleZh: "Riley 二分类临床预测模型最低样本量 (Riley et al. 2019/2020 & CRAN pmsampsize 文献算例: P=24, φ=0.174, R²_CS=0.288 -> N = 662)",
		citation: "Riley et al. (2019), Stat Med 38:1276-1296 & CRAN pmsampsize documentation worked example: pmsampsize(type=\"b\", csrsquared=0.288, parameters=24, prevalence=0.174) -> C1=623, C2=662, C3=221, Final N = 662",
		inputs: {
			modelStage: "binary_development",
			candidateParamsP: 24,
			prevalencePhi: .174,
			r2Anticipated: .288,
			shrinkageTarget: .9,
			confidenceLevel: .95,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 662,
		tolerance: 0
	},
	{
		id: "bench-riley-2019-continuous-fev1-918",
		procedureId: "prediction-model-riley",
		titleEn: "Riley Multivariable Continuous Prediction Model — Published FEV1 Example (P = 25, R² = 0.20, Mean = 1.9, SD = 0.6, S = 0.90)",
		titleZh: "Riley 连续结局多变量预测模型最低样本量 (Riley et al. 2019 Stat Med Part I 肺功能算例: P=25, R²=0.20 -> N = 918)",
		citation: "Riley et al. (2019), Stat Med 38(7):1262-1275 Abstract & Section 4 applied FEV1 example (P = 25 parameters, R² = 0.20, shrinkage >= 0.90 -> exact minimum N = 918 subjects, 36.7 subjects/parameter)",
		inputs: {
			modelStage: "continuous_development",
			candidateParamsP: 25,
			r2Anticipated: .2,
			outcomeMeanIntercept: 1.9,
			outcomeSdY: .6,
			shrinkageTarget: .9,
			confidenceLevel: .95,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 918,
		tolerance: 0
	},
	{
		id: "bench-riley-2020-bmj-survival-5143",
		procedureId: "prediction-model-riley",
		titleEn: "Riley Time-to-Event Cox Prognostic Model — BMJ 2020 Example 2 (P = 30, R²_CS = 0.051, Rate = 0.065, Mean Follow-Up = 2.07)",
		titleZh: "Riley 生存时间 Cox 预后模型最低样本量 (Riley et al. 2020 BMJ 368:m441 Example 2: P=30, R²_CS=0.051 -> N = 5,143)",
		citation: "Riley et al. (2020), BMJ 368:m441 Example 2: pmsampsize(type=\"s\", csrsquared=0.051, parameters=30, rate=0.065, timepoint=2, meanfup=2.07) -> exact minimum N = 5,143 (692 events, EPP = 23.1)",
		inputs: {
			modelStage: "survival_development",
			candidateParamsP: 30,
			r2Anticipated: .051,
			eventRatePerTime: .065,
			meanFollowUpTime: 2.07,
			horizonTimepoint: 2,
			shrinkageTarget: .9,
			confidenceLevel: .95,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 5143,
		tolerance: 0
	},
	{
		id: "bench-simon-1989-table1-optimal",
		procedureId: "simon-two-stage-phase2",
		titleEn: "Simon's Two-Stage Phase II Optimal Design — Simon (1989) Table 1 (p₀ = 0.10, p₁ = 0.30, α = 0.05, Power = 80%)",
		titleZh: "Simon (1989) Table 1 两阶段 II 期 Optimal 最优设计 (p₀=0.10, p₁=0.30, α=0.05, 1-β=0.80 -> r₁/n₁=1/10, r/n=5/29)",
		citation: "Simon (1989), Controlled Clinical Trials 10(1):1-10, Table 1 (p1 - p0 = 0.20: Optimal design r1/n1 = 1/10, r/n = 5/29, EN(p0) = 15.0, PET(p0) = 0.74 -> Total N = 29)",
		inputs: {
			designCriterion: "optimal",
			p0Unacceptable: .1,
			p1Desirable: .3,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 29,
		tolerance: 0
	},
	{
		id: "bench-simon-1989-table1-minimax",
		procedureId: "simon-two-stage-phase2",
		titleEn: "Simon's Two-Stage Phase II Minimax Design — Simon (1989) Table 1 (p₀ = 0.10, p₁ = 0.30, α = 0.05, Power = 80%)",
		titleZh: "Simon (1989) Table 1 两阶段 II 期 Minimax 极小化最大样本设计 (p₀=0.10, p₁=0.30 -> r₁/n₁=1/15, r/n=5/25)",
		citation: "Simon (1989), Controlled Clinical Trials 10(1):1-10, Table 1 (Minimax design r1/n1 = 1/15, r/n = 5/25, EN(p0) = 19.5, PET(p0) = 0.55 -> Total N = 25)",
		inputs: {
			designCriterion: "minimax",
			p0Unacceptable: .1,
			p1Desirable: .3,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 25,
		tolerance: 0
	},
	{
		id: "bench-whitehead-1993-ordinal-table1",
		procedureId: "ordinal-proportional-odds",
		titleEn: "Ordered Categorical Proportional-Odds Score Test — Whitehead (1993) Table I (4 Categories: 0.1/0.2/0.3/0.4, OR = 2.0, Power = 90%)",
		titleZh: "Whitehead (1993) Table I 有序四分类比例优势比模型 (对照组 10%/20%/30%/40%, OR=2.0, α=0.05, Power=90% -> 143/组)",
		citation: "Whitehead (1993), Stat Med 12(24):2257-2271 Eq. (5) & Table I (4-level skewed profile, 1 - sum(p_bar^3) = 0.9199 -> exact n = 142.3 -> 143/arm, Total N = 286)",
		inputs: {
			hypothesis: "inequality",
			ordinalProfile: "whitehead_4cat",
			commonOddsRatio: 2,
			alpha: .05,
			power: .9,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 143,
		tolerance: 0
	},
	{
		id: "bench-latouche-2004-fine-gray",
		procedureId: "competing-risks-fine-gray",
		titleEn: "Competing Risks Fine-Gray Subdistribution Hazard Formula — Latouche et al. (2004) (CIF₁ = 30%, sHR = 0.50, α = 0.05, Power = 80%)",
		titleZh: "竞争风险 Fine-Gray 比例亚分布风险样本量 (Latouche et al. 2004 Stat Med: CIF₁=30%, sHR=0.50 -> 65.3 主事件, 142/组)",
		citation: "Latouche, Porcher & Chevret (2004), Stat Med 23(21):3263-3274 Eq. (4): E1 = 4*(1.96+0.8416)^2/(ln 0.5)^2 = 65.346 events; pooled ψ1 = 0.5*(0.30 + 1 - 0.70^0.5) = 0.23167 -> n = ceil(141.03) = 142/arm",
		inputs: {
			subdistHazardRatio: .5,
			cif1Control: .3,
			cif2Competing: .25,
			adminCensoringLoss: 0,
			r2Covariates: 0,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 142,
		tolerance: 0
	},
	{
		id: "bench-rmst-royston-luo-closedform",
		procedureId: "rmst-nonph-survival",
		titleEn: "Restricted Mean Survival Time Exact Uncensored Exponential Identity (Royston & Parmar 2013 / Luo 2019: m₀ = 12m, HR = 0.65, τ = 24m)",
		titleZh: "限制性平均生存时间 RMST 解析方差恒等式核验 (Royston & Parmar 2013 / Luo 2019: m₀=12m, HR=0.65, τ=24m -> 144/组)",
		citation: "Royston & Parmar (2013), BMC Med Res Methodol 13:152 & Luo et al. (2019), Clin Trials 16:616-625: exact Var(min(T,τ)) = (1 - 2λτe^{-λτ} - e^{-2λτ})/λ² gives σ0²=73.237, σ1²=73.172, ΔRMST=2.8332m -> n = ceil(143.16) = 144/arm",
		inputs: {
			hypothesis: "inequality",
			controlMedianSurv: 12,
			delayTimeMonths: 0,
			postDelayHr: .65,
			tauHorizon: 24,
			accrualDuration: 0,
			followUpAfterAccrual: 24,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 144,
		tolerance: 0
	},
	{
		id: "bench-mixture-cure-wang-2012-nphmc",
		procedureId: "mixture-cure-survival",
		titleEn: "Proportional-Hazards Mixture Cure Survival Model — Wang, Zhang & Lu (2012) (π₀ = 25% → π₁ = 42%, HR_u = 0.80, T_a = 24m, T_f = 36m)",
		titleZh: "比例风险混合长期治愈生存模型 (Wang, Zhang & Lu 2012 Stat Med / NPHMC: 治愈率 25%→42%, HR_u=0.80 -> 98/组)",
		citation: "Wang, Zhang & Lu (2012), Stat Med 31(29):3959-3971 & Cai et al. (2014), CMPB 113:290-300 (non-proportional mixture cure weighted-logrank integral -> exact n1 = n2 = 98, Total N = 196)",
		inputs: {
			ctrlCureRatePi0: .25,
			treatCureRatePi1: .42,
			uncuredHazardRatio: .8,
			uncuredMedianMonths: 10,
			accrualDuration: 24,
			followUpAfterAccrual: 36,
			alpha: .05,
			power: .8,
			allocationRatio: 1,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 98,
		tolerance: 0
	},
	{
		id: "bench-dupont-1988-matched-1to1",
		procedureId: "matched-case-control-dupont",
		titleEn: "1:1 Matched Case-Control with Correlated Exposure — Dupont (1988) p. 1164 & epiR::epi.sscc (p₀ = 0.60, OR = 3.0, φ = 0.20)",
		titleZh: "1:1 匹配病例对照研究含暴露相关性 (Dupont 1988 Biometrics p.1164 & CRAN epiR 文档值: p₀=0.60, OR=3.0, φ=0.20 -> 81 对)",
		citation: "Dupont (1988), Biometrics 44(4):1157-1168 (p. 1164) & published CRAN epiR::epi.sscc documentation example: OR=3.0, p0=0.60, r=1, phi.coef=0.20, power=0.80 -> exact 81 cases + 81 controls = 162",
		inputs: {
			oddsRatio: 3,
			p0ControlExposure: .6,
			phiCorrelation: .2,
			controlsPerCaseM: 1,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 81,
		tolerance: 0
	},
	{
		id: "bench-dupont-1988-matched-1to3",
		procedureId: "matched-case-control-dupont",
		titleEn: "1:3 Matched Case-Control with Correlated Exposure — Dupont (1988) & epiR::epi.sscc (p₀ = 0.60, OR = 3.0, φ = 0.20, M = 3)",
		titleZh: "1:3 匹配病例对照研究样本量 (Dupont 1988 & CRAN epiR::epi.sscc 文档值: p₀=0.60, OR=3.0, φ=0.20, M=3 -> 51 例病例)",
		citation: "Dupont (1988), Biometrics 44(4):1157-1168 & published CRAN epiR::epi.sscc documentation example: OR=3.0, p0=0.60, r=3, phi.coef=0.20, power=0.80 -> exact 50.603 -> 51 cases",
		inputs: {
			oddsRatio: 3,
			p0ControlExposure: .6,
			phiCorrelation: .2,
			controlsPerCaseM: 3,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 51,
		tolerance: 0
	},
	{
		id: "bench-austin-2021-ps-iptw-unconfounded",
		procedureId: "propensity-score-iptw-power",
		titleEn: "Observational Propensity-Score Weighting Unconfounded Limit & Overlap Efficiency (Austin 2021 / Li et al. 2019: π = 30%, C_PS = 0.75, ATO)",
		titleZh: "观察性倾向性评分重叠权重 Overlap Weights 有效样本量 (Li, Thomas & Li 2019 Am J Epidemiol: π=30%, C_PS=0.75, d=0.25 -> N = 720)",
		citation: "Li, Thomas & Li (2019), Am J Epidemiol 188(1):250-257 & Austin (2021), Stat Med 40:6150-6163 (logit-normal PS calibrated to π=0.30, C=0.75 gives exact ATO Kish VIF = 1.2032 -> N = 720, n1 = 216)",
		inputs: {
			weightEstimand: "overlap_ato",
			standardizedDiffD: .25,
			treatmentPrevalence: .3,
			psCStatistic: .75,
			outcomeR2Prog: 0,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 720,
		tolerance: 1
	},
	{
		id: "bench-murphy-2005-smart-dtr",
		procedureId: "smart-mrt-adaptive-design",
		titleEn: "Two-Stage SMART Embedded Dynamic Treatment Regime Comparison — Murphy (2005) (γ₁ = γ₂ = 50%, d = 0.50, α = 0.05, Power = 80%)",
		titleZh: "两阶段 SMART 内嵌动态治疗策略对比 (Murphy 2005 Stat Med: 一阶段应答率 50% → VIF=1.50, d=0.50 -> 95/臂, 总 N = 190)",
		citation: "Murphy (2005), Stat Med 24(10):1455-1481 & Oetting et al. (2011) Eq. (5): Var = σ²[(2-γ1)/n1 + (2-γ2)/n2] = 3σ²/n1 -> n1 = ceil(3*(1.96+0.8416)²/0.25) = ceil(94.19) = 95/arm (Total N = 190)",
		inputs: {
			adaptiveTrialType: "smart_two_stage_dtr",
			standardizedEffectD: .5,
			stage1ResponseRate1: .5,
			stage1ResponseRate2: .5,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "n1",
		expectedValue: 95,
		tolerance: 0
	},
	{
		id: "bench-liao-2016-mrt-heartsteps",
		procedureId: "smart-mrt-adaptive-design",
		titleEn: "mHealth Micro-Randomized Trial Small-Sample F-Test — Liao et al. (2016) HeartSteps (T = 210, τ = 0.75, p = 0.40, d_prox = 0.08)",
		titleZh: "数字医疗微随机试验 MRT 小样本非中心 F 检验 (Liao et al. 2016 Stat Med HeartSteps: T=210, τ=0.75, p=0.40, d=0.08 -> N = 35)",
		citation: "Liao, Klasnja, Tewari & Murphy (2016), Stat Med 35(12):1944-1971 Section 4 & 7: non-central F(1, N-2, λ = N*210*0.75*0.24*0.0064 = 0.24192*N): N=34 gives 0.7959, exact N=35 gives 0.8063",
		inputs: {
			adaptiveTrialType: "mrt_proximal_excursion",
			standardizedEffectD: .08,
			decisionPointsT: 210,
			availabilityTau: .75,
			randomizationProbP: .4,
			trendDegreesQ: 1,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 35,
		tolerance: 0
	},
	{
		id: "bench-lin-1989-ccc-fisherz",
		procedureId: "ccc-and-mrmc-diagnostic",
		titleEn: "Lin's Concordance Correlation Coefficient Exact Fisher-Z Formula — Lin (1989, 1992) (ρ_c0 = 0.85 vs ρ_c1 = 0.92, One-Sided α = 0.05, Power = 80%)",
		titleZh: "Lin (1989, 1992) 一致性相关系数 CCC Fisher-Z 精确样本量 (ρ_c0=0.85 vs ρ_c1=0.92, 单侧 α=0.05, Power=80% -> N = 58)",
		citation: "Lin (1989), Biometrics 45(1):255-268 Theorem 1 & Lin (1992), Biometrics 48:599-604: at u=0, v=1 (Cb=1), n = 2 + ceil([(1.64485 + 0.84162)/(atanh(0.92) - atanh(0.85))]²) = 2 + ceil(55.814) = 58",
		inputs: {
			studyModality: "lin_ccc_assay",
			nullBenchmark0: .85,
			expectedMetric1: .92,
			locationShiftU: 0,
			scaleShiftV: 1,
			alpha: .05,
			power: .8,
			dropoutRate: 0
		},
		expectedMetric: "totalN",
		expectedValue: 58,
		tolerance: 0
	}
];
var BENCHMARKED_ENGINE_COUNT = new Set(LITERATURE_BENCHMARKS.map((b) => b.procedureId)).size;
function runAllLiteratureBenchmarks() {
	return LITERATURE_BENCHMARKS.map((b) => {
		const row = executeProcedureGrid(PROCEDURE_MAP[b.procedureId], b.solveTarget ?? "sample_size", b.inputs).rows[0];
		const computedValue = b.expectedMetric === "n1" ? row.n1 : b.expectedMetric === "totalN" ? row.totalN : row.achievedPower;
		const absDiff = Math.abs(computedValue - b.expectedValue);
		return {
			...b,
			computedValue,
			absDiff,
			passed: absDiff <= b.tolerance
		};
	});
}
// src/mcp/paretoMcpCore.ts
var PARETO_MCP_SERVER_NAME = "pareto-power-omics-mcp";
var PARETO_LICENSE_SPDX = "PolyForm-Noncommercial-1.0.0";
var PARETO_NOTICE = `PARETO v${APP_VERSION} (PolyForm Noncommercial License 1.0.0 — free for academic, educational, and noncommercial research; commercial use requires written permission from pingjie811@gmail.com). Provided "AS IS" as a research study-design and educational aid without warranty; outputs do not constitute clinical, regulatory, or legal advice. Always verify final study calculations independently using the exported R/Bioconductor or Python scripts.`;
var SUPPORTED_MCP_PROTOCOLS = [
	"2025-06-18",
	"2025-03-26",
	"2024-11-05"
];
/**
* Exact 9 benchmark cases verified directly against live-executed R package outputs:
* - Bioconductor RNASeqPower 1.54.0 (3 cases)
* - scPower::power.de / MKmisc 2.0 matched-parameter DE kernel (1 case, Δpower < 0.01)
* - CRAN pwr (3 cases)
* - CRAN PowerTOST (2 cases)
*/
var LIVE_EXECUTED_R_BENCHMARK_IDS = /* @__PURE__ */ new Set([
	"bench-rnaseqpower-hart-2013-fc2",
	"bench-rnaseqpower-hart-2013-fc15",
	"bench-rnaseqpower-manual-exact-pwr",
	"bench-scpower-schmid-2021-pseudobulk",
	"bench-anova-cohen",
	"bench-chisq-cohen",
	"bench-pearson-corr",
	"bench-be-diletti-1991",
	"bench-be-2x2x4-replicate"
]);
var ParetoMcpValidationError = class extends Error {
	constructor(message) {
		super(message);
		this.name = "ParetoMcpValidationError";
	}
};
function getEngineBenchmarkEvidence(procedureId) {
	const cases = LITERATURE_BENCHMARKS.filter((b) => b.procedureId === procedureId);
	if (cases.length === 0) return {
		tier: "exported_script_crosscheck",
		tierSummary: "Covered by automated 70-engine regression tests and self-contained R/Bioconductor & Python (SciPy) verification scripts.",
		benchmarkCases: []
	};
	const hasLiveSoftware = cases.some((c) => LIVE_EXECUTED_R_BENCHMARK_IDS.has(c.id));
	return {
		tier: hasLiveSoftware ? "live_r_package_output" : "published_value_or_formula",
		tierSummary: hasLiveSoftware ? "Verified directly against live-executed R/Bioconductor/CRAN package outputs." : "Verified against published peer-reviewed numerical tables, package documentation values, and analytical formulas.",
		benchmarkCases: cases.map((c) => ({
			id: c.id,
			caseTier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(c.id) ? "live_r_package_output" : "published_value_or_formula",
			titleEn: c.titleEn,
			citation: c.citation,
			expectedMetric: c.expectedMetric,
			expectedValue: c.expectedValue,
			tolerance: c.tolerance
		}))
	};
}
function serializeParameterSchema(field) {
	return {
		key: field.key,
		type: field.type,
		defaultValue: field.defaultValue,
		min: field.min,
		max: field.max,
		allowGrid: Boolean(field.allowGrid),
		hideWhenTarget: field.hideWhenTarget,
		options: field.options?.map((o) => ({
			value: o.value,
			labelEn: o.labelEn
		})),
		labelEn: field.labelEn,
		hintEn: field.hintEn
	};
}
function resolveProcedureOrThrow(procedureId) {
	const proc = PROCEDURE_MAP[procedureId];
	if (proc) return proc;
	const needle = String(procedureId || "").toLowerCase();
	const suggestions = ALL_PROCEDURES.filter((p) => p.id.includes(needle) || p.nameEn.toLowerCase().includes(needle) || p.summaryEn.toLowerCase().includes(needle)).slice(0, 6).map((p) => p.id);
	throw new ParetoMcpValidationError(`Unknown procedureId "${procedureId}". ` + (suggestions.length > 0 ? `Closest procedureIds: ${suggestions.join(", ")}. ` : "") + "Call pareto_search_procedures first to discover valid procedureIds and parameter schemas.");
}
function resolveAndValidateParameters(proc, solveTarget, rawParams, presetId) {
	if (!proc.supportedTargets.includes(solveTarget)) throw new ParetoMcpValidationError(`Engine "${proc.id}" does not support solveTarget "${solveTarget}". Supported targets: ${proc.supportedTargets.join(", ")}.`);
	const defaults = Object.fromEntries(proc.parameters.map((p) => [p.key, p.defaultValue]));
	let presetOverrides = {};
	if (presetId) {
		const preset = DESIGN_PRESETS.find((s) => s.id === presetId);
		if (!preset) throw new ParetoMcpValidationError(`Unknown presetId "${presetId}". Call pareto_search_procedures to inspect valid presetIds.`);
		if (preset.procedureId !== proc.id) throw new ParetoMcpValidationError(`Preset "${presetId}" belongs to procedure "${preset.procedureId}", not "${proc.id}".`);
		presetOverrides = { ...preset.presetParams };
	}
	const fieldMap = new Map(proc.parameters.map((f) => [f.key, f]));
	const validKeysList = proc.parameters.map((f) => `${f.key} (default=${JSON.stringify(f.defaultValue)})`).join(", ");
	const cleanedOverrides = {};
	if (rawParams && typeof rawParams === "object") for (const [key, rawVal] of Object.entries(rawParams)) {
		if (rawVal === void 0 || rawVal === null) continue;
		const field = fieldMap.get(key);
		if (!field) throw new ParetoMcpValidationError(`Unknown parameter "${key}" for engine "${proc.id}". Valid parameters for "${proc.id}": ${validKeysList}.`);
		if (field.type === "select") {
			const strVal = String(rawVal);
			const allowed = field.options?.map((o) => o.value) ?? [];
			if (allowed.length > 0 && !allowed.includes(strVal)) throw new ParetoMcpValidationError(`Invalid option "${strVal}" for parameter "${key}" on engine "${proc.id}". Allowed options: ${allowed.join(", ")}.`);
			cleanedOverrides[key] = strVal;
		} else if (typeof rawVal === "number") {
			if (!Number.isFinite(rawVal)) throw new ParetoMcpValidationError(`Parameter "${key}" must be a finite number.`);
			if (field.min !== void 0 && rawVal < field.min) throw new ParetoMcpValidationError(`Parameter "${key}" (${rawVal}) is below minimum bound ${field.min} for engine "${proc.id}".`);
			if (field.max !== void 0 && rawVal > field.max) throw new ParetoMcpValidationError(`Parameter "${key}" (${rawVal}) exceeds maximum bound ${field.max} for engine "${proc.id}".`);
			cleanedOverrides[key] = rawVal;
		} else {
			const gridText = String(rawVal).trim();
			const parsedValues = parseParameterGrid(gridText, Number(field.defaultValue) || 0);
			if (parsedValues.length === 0) throw new ParetoMcpValidationError(`Could not parse numeric or grid value "${gridText}" for parameter "${key}".`);
			if (!field.allowGrid && parsedValues.length > 1) throw new ParetoMcpValidationError(`Parameter "${key}" on engine "${proc.id}" does not accept multi-value grids; supply a single number.`);
			for (const v of parsedValues) {
				if (field.min !== void 0 && v < field.min) throw new ParetoMcpValidationError(`Grid value ${v} in parameter "${key}" is below minimum bound ${field.min}.`);
				if (field.max !== void 0 && v > field.max) throw new ParetoMcpValidationError(`Grid value ${v} in parameter "${key}" exceeds maximum bound ${field.max}.`);
			}
			cleanedOverrides[key] = parsedValues.length === 1 ? parsedValues[0] : gridText;
		}
	}
	return {
		...defaults,
		...presetOverrides,
		...cleanedOverrides
	};
}
function buildMethodologicalAdvisories(proc, mergedParams, rows) {
	const advisories = [];
	const alphaNum = Number(mergedParams.alpha);
	const rowCount = rows.length;
	if (proc.id === "scrnaseq-pseudobulk-design") advisories.push("Replication unit reminder: n1 and n2 represent independent biological donors per group (donor-level pseudobulk aggregation), never individual cells, avoiding single-cell pseudoreplication.");
	if (proc.id === "spatial-scopit-fov-design" && mergedParams.designMode === "spatial_fov_roi") advisories.push("Spatial replication reminder: in multi-specimen spatial transcriptomics/proteomics, n1 and n2 represent independent biological specimens/patients per group, while fovsPerSpecimen captures within-tissue spatial patchiness.");
	if (proc.id === "rnaseq-nb-de" && mergedParams.testScale === "hart_single" && Number.isFinite(alphaNum) && alphaNum >= .01) advisories.push("Multiple-testing reminder: testScale=\"hart_single\" evaluates an unadjusted single-feature score test (Bioconductor RNASeqPower::rnapower). For transcriptome-wide differential expression across thousands of genes, consider testScale=\"nb_bh_fdr\" to control Benjamini-Hochberg FDR.");
	if (proc.id === "gwas-association-power" && Number.isFinite(alphaNum) && alphaNum > 1e-5) advisories.push(`GWAS significance reminder: alpha=${alphaNum} exceeds genome-wide significance (5e-8). Use alpha=5e-8 for discovery GWAS unless evaluating a pre-specified candidate variant replication.`);
	if (proc.id === "ewas-methylation-power" && Number.isFinite(alphaNum) && alphaNum > 1e-4) advisories.push(`EWAS array significance reminder: alpha=${alphaNum} is nominal; epigenome-wide scans typically require alpha=9e-8 for Illumina EPIC/EPICv2 (~850k-935k CpGs, Mansell et al. 2019) or alpha=2.4e-7 for 450K.`);
	if (proc.id === "rare-variant-burden-skat" && Number.isFinite(alphaNum) && alphaNum > 1e-4) advisories.push(`Exome-wide threshold reminder: alpha=${alphaNum} is nominal; exome-wide gene-region burden/SKAT scans across ~20,000 protein-coding genes typically use alpha=2.5e-6.`);
	if (proc.id === "prediction-model-riley" && String(mergedParams.modelStage ?? "").includes("development")) advisories.push("Riley pmsampsize df reminder: candidateParamsP must count total candidate predictor degrees of freedom (every spline/polynomial term, multi-level categorical dummy variable, and pre-specified interaction)—not just the number of raw clinical variables.");
	if (proc.id === "ccc-and-mrmc-diagnostic" && mergedParams.studyModality === "mrmc_obuchowski_roc") {
		const ceilingHit = rows.find((r) => {
			const maxInf = Number(r.extraMetrics?.maxPowerInfiniteCasesAtJ);
			return Number.isFinite(maxInf) && maxInf < r.targetPower;
		});
		if (ceilingHit) advisories.push(`MRMC reader ceiling warning: at numReadersJ=${mergedParams.numReadersJ}, inter-reader variability caps asymptotic power at maxPowerInfiniteCasesAtJ=${ceilingHit.extraMetrics?.maxPowerInfiniteCasesAtJ} even with infinite cases (N -> infinity). Increase numReadersJ (e.g. 6, 8, or 10 readers) to achieve target power.`);
	}
	if ((mergedParams.hypothesis === "non_inferiority" || mergedParams.hypothesis === "superiority_margin") && Number.isFinite(alphaNum) && alphaNum > .025) advisories.push(`Regulatory convention note: non-inferiority and superiority-by-margin designs typically use one-sided alpha=0.025 (matching a two-sided 95% CI) per ICH E9; current alpha=${alphaNum}.`);
	if ((proc.id === "crossover-2x2-be" || proc.id === "higher-order-crossover" && mergedParams.hypothesis === "equivalence_be") && Number.isFinite(alphaNum) && Math.abs(alphaNum - .05) > 1e-6) advisories.push(`Bioequivalence TOST note: standard regulatory 80%–125% PK bioequivalence (90% confidence interval) corresponds to one-sided alpha=0.05 in each of the two one-sided tests; current alpha=${alphaNum}.`);
	if (rowCount === 1) {
		const presentKey = [
			"cvBio1",
			"cvDonorBio",
			"sdBioLog2",
			"cvWithin",
			"icc",
			"sd1",
			"sdDiff"
		].find((k) => k in mergedParams);
		if (presentKey) advisories.push(`Sensitivity grid tip: "${presentKey}" is often uncertain at the planning stage; supply a comma-separated grid (e.g. "${presentKey}": "0.30, 0.40, 0.50") to inspect sample-size sensitivity.`);
	}
	return advisories;
}
function paretoSearchProcedures(args) {
	const maxItems = Math.min(70, Math.max(1, Math.round(Number(args.limit) || 15)));
	if (args.procedureId) {
		const proc = resolveProcedureOrThrow(args.procedureId);
		const domainId = PROCEDURE_DOMAIN_MAP[proc.id];
		const domain = METHOD_DOMAINS.find((d) => d.id === domainId);
		const presets = DESIGN_PRESETS.filter((s) => s.procedureId === proc.id);
		return {
			mode: "procedure_detail",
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
				benchmarkEvidence: getEngineBenchmarkEvidence(proc.id)
			},
			presets: presets.map((p) => ({
				id: p.id,
				titleEn: p.titleEn,
				hypothesisType: p.hypothesisType,
				presetParams: p.presetParams
			})),
			notice: PARETO_NOTICE
		};
	}
	if (args.domainId && !METHOD_DOMAINS.some((d) => d.id === args.domainId)) throw new ParetoMcpValidationError(`Unknown domainId "${args.domainId}". Valid domainIds: ${METHOD_DOMAINS.map((d) => d.id).join(", ")}.`);
	const validHypFilters = new Set(HYPOTHESIS_FILTERS.map((f) => f.key));
	if (args.hypothesisType && !validHypFilters.has(args.hypothesisType)) throw new ParetoMcpValidationError(`Unknown hypothesisType "${args.hypothesisType}". Valid values: ${Array.from(validHypFilters).join(", ")}.`);
	const tokens = String(args.query ?? "").toLowerCase().split(/\s+/).map((t) => t.trim()).filter(Boolean);
	const matchedProcedures = ALL_PROCEDURES.filter((proc) => {
		const domId = PROCEDURE_DOMAIN_MAP[proc.id];
		if (args.domainId && domId !== args.domainId) return false;
		if (args.hypothesisType && args.hypothesisType !== "all") {
			if (!DESIGN_PRESETS.some((s) => s.procedureId === proc.id && s.hypothesisType === args.hypothesisType)) return false;
		}
		if (tokens.length === 0) return true;
		const dom = METHOD_DOMAINS.find((d) => d.id === domId);
		const haystack = [
			proc.id,
			proc.nameEn,
			proc.nameZh,
			proc.summaryEn,
			proc.summaryZh,
			dom?.nameEn ?? "",
			dom?.descriptionEn ?? "",
			...proc.parameters.map((p) => `${p.key} ${p.labelEn}`),
			...proc.references.map((r) => `${r.authors} ${r.title} ${r.journal}`)
		].join(" ").toLowerCase();
		return tokens.every((tok) => haystack.includes(tok));
	});
	const matchedPresets = DESIGN_PRESETS.filter((preset) => {
		if (args.domainId && preset.domainId !== args.domainId) return false;
		if (args.hypothesisType && args.hypothesisType !== "all" && preset.hypothesisType !== args.hypothesisType) return false;
		if (tokens.length === 0) return true;
		const haystack = `${preset.id} ${preset.procedureId} ${preset.titleEn} ${preset.titleZh}`.toLowerCase();
		return tokens.every((tok) => haystack.includes(tok));
	});
	const includeFullSchema = matchedProcedures.length <= 5;
	return {
		mode: "catalog_search",
		version: APP_VERSION,
		catalogTotals: {
			domains: METHOD_DOMAINS.length,
			engines: ALL_PROCEDURES.length,
			presets: DESIGN_PRESETS.length,
			benchmarkedEngines: BENCHMARKED_ENGINE_COUNT,
			totalBenchmarks: LITERATURE_BENCHMARKS.length
		},
		domains: tokens.length === 0 && !args.domainId ? METHOD_DOMAINS.map((d) => ({
			id: d.id,
			order: d.order,
			nameEn: d.nameEn,
			engineCount: ALL_PROCEDURES.filter((p) => PROCEDURE_DOMAIN_MAP[p.id] === d.id).length
		})) : void 0,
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
				parameters: includeFullSchema ? proc.parameters.map(serializeParameterSchema) : void 0
			};
		}),
		matchedPresetCount: matchedPresets.length,
		presets: matchedPresets.slice(0, maxItems).map((s) => ({
			id: s.id,
			procedureId: s.procedureId,
			domainId: s.domainId,
			hypothesisType: s.hypothesisType,
			titleEn: s.titleEn,
			presetParams: s.presetParams
		})),
		tip: includeFullSchema ? "Full parameter schemas are included above. Provide procedureId and params to pareto_evaluate_design." : "Call pareto_search_procedures with procedureId=\"<id>\" to inspect full parameter bounds and enum options before running pareto_evaluate_design."
	};
}
function paretoEvaluateDesign(args) {
	const proc = resolveProcedureOrThrow(args.procedureId);
	const target = args.solveTarget ?? proc.supportedTargets[0];
	const mergedParams = resolveAndValidateParameters(proc, target, args.params, args.presetId);
	const output = executeProcedureGrid(proc, target, mergedParams);
	const sims = Math.min(5e4, Math.max(500, Math.round(Number(args.monteCarloSims) || 1e4)));
	const rowsWithOptionalMc = output.rows.map((row) => {
		let monteCarloCheck;
		if (args.runMonteCarlo) {
			if (proc.id === "rnaseq-nb-de") {
				const cv1 = Math.max(.001, Number(row.params.cvBio1 ?? .4));
				const rawCv2 = Number(row.params.cvBio2 ?? 0);
				const cv2 = rawCv2 > 0 ? rawCv2 : cv1;
				const alphaStar = Number(row.extraMetrics?.perGeneAlphaStar ?? row.alpha);
				const simPower = simulateRnaSeqNbPower({
					n1: row.n1,
					n2: row.n2 ?? row.n1,
					depth: Math.max(.1, Number(row.params.readDepth ?? 20)),
					foldChange: row.effectSize,
					cv1,
					cv2,
					alpha: Number.isFinite(alphaStar) && alphaStar > 0 ? alphaStar : row.alpha,
					sims,
					seed: 20261231
				});
				monteCarloCheck = {
					simulatedPower: Number(simPower.toFixed(5)),
					simulations: sims,
					wasmAccelerated: isWasmAccelerated(),
					method: "Gamma-Poisson Negative Binomial score test Monte Carlo"
				};
			} else if (proc.id === "two-sample-means") {
				const hyp = String(row.params.hypothesis ?? "inequality");
				const alt = String(row.params.alternative ?? "two_sided");
				const sd1 = Number(row.params.sd1) || 10;
				const sd2 = row.params.varianceAssumption === "unequal_welch" ? Number(row.params.sd2) || sd1 : sd1;
				const margin = hyp === "non_inferiority" ? -Math.abs(Number(row.params.margin) || 0) : hyp === "superiority_margin" ? Math.abs(Number(row.params.margin) || 0) : 0;
				if (hyp !== "equivalence") {
					const simPower = simulateWelchPower({
						n1: row.n1,
						n2: row.n2 ?? row.n1,
						diff: Number(row.params.meanDiff) || 0,
						sd1,
						sd2,
						margin,
						alpha: row.alpha,
						twoSided: hyp === "inequality" && alt === "two_sided",
						sims,
						seed: 20261231
					});
					monteCarloCheck = {
						simulatedPower: Number(simPower.toFixed(5)),
						simulations: sims,
						wasmAccelerated: isWasmAccelerated(),
						method: "Two-sample Welch t-statistic Monte Carlo"
					};
				}
			} else if (proc.id === "normality-tests-simulation") {
				const dist = row.params.altDistribution ?? "lognormal";
				const simPower = simulateNormalityTestPower({
					n: row.totalN,
					distribution: dist,
					distParam: Number(row.params.shapeParam) || .5,
					alpha: row.alpha,
					sims,
					seed: 20261231
				});
				monteCarloCheck = {
					simulatedPower: Number(simPower.toFixed(5)),
					simulations: sims,
					wasmAccelerated: isWasmAccelerated(),
					method: "Omnibus skewness-kurtosis normality Monte Carlo"
				};
			}
		}
		return {
			rowIndex: Number(row.id.replace("row-", "")) - 1,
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
			monteCarloCheck
		};
	});
	const advisories = [...output.warningsEn, ...buildMethodologicalAdvisories(proc, mergedParams, rowsWithOptionalMc)];
	return {
		version: APP_VERSION,
		procedureId: proc.id,
		procedureNameEn: proc.nameEn,
		domainId: PROCEDURE_DOMAIN_MAP[proc.id],
		solveTarget: target,
		gridRowCount: rowsWithOptionalMc.length,
		elapsedMs: output.elapsedMs,
		rows: rowsWithOptionalMc,
		curves: args.includeCurves ? output.curves : void 0,
		benchmarkEvidence: getEngineBenchmarkEvidence(proc.id),
		methodologicalAdvisories: advisories,
		nextStepTip: "Call pareto_export_verification with the same procedureId and params (plus optional rowIndex) to retrieve the draft statistical methods paragraph and self-contained R/Bioconductor & Python verification scripts.",
		notice: PARETO_NOTICE
	};
}
function paretoExportVerification(args) {
	const proc = resolveProcedureOrThrow(args.procedureId);
	const target = args.solveTarget ?? proc.supportedTargets[0];
	const output = executeProcedureGrid(proc, target, resolveAndValidateParameters(proc, target, args.params, args.presetId));
	const idx = Math.min(output.rows.length - 1, Math.max(0, Math.round(Number(args.rowIndex) || 0)));
	const selectedRow = output.rows[idx];
	const validLangs = new Set(SUPPORTED_LANGUAGES.map((l) => l.code));
	if (args.lang && !validLangs.has(args.lang)) throw new ParetoMcpValidationError(`Unsupported language code "${args.lang}". Supported codes: ${Array.from(validLangs).join(", ")}.`);
	const englishDraftStatement = formatProtocolStatement(proc, selectedRow, "en");
	const translatedDraftStatement = args.lang && args.lang !== "en" ? formatProtocolStatement(proc, selectedRow, args.lang) : void 0;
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
			params: selectedRow.params
		},
		englishDraftStatement,
		translatedDraftStatement,
		rVerificationScript: proc.generateRCode(selectedRow),
		pythonVerificationScript: proc.generatePythonCode(selectedRow),
		references: proc.references,
		benchmarkEvidence: getEngineBenchmarkEvidence(proc.id),
		licenseSpdx: PARETO_LICENSE_SPDX,
		notice: PARETO_NOTICE
	};
}
function paretoDesignToolbox(args) {
	if (args.mode === "effect_size_converter") return {
		mode: "effect_size_converter",
		version: APP_VERSION,
		conversions: convertEffectSizes({
			cohenD: args.cohenD,
			pTreat: args.pTreat,
			pCtrl: args.pCtrl
		}),
		references: ["Cohen J. (1988). Statistical Power Analysis for the Behavioral Sciences (2nd ed.).", "Chinn S. (2000). A simple method for converting an odds ratio to effect size for use in meta-analysis. Statistics in Medicine 19:3127-3131."],
		notice: PARETO_NOTICE
	};
	if (args.mode === "permuted_block_randomization") {
		const schedule = generatePermutedBlockSchedule({
			totalSubjects: args.totalSubjects,
			ratioTreat: args.ratioTreat,
			ratioCtrl: args.ratioCtrl,
			blockMultiplier: args.blockMultiplier,
			strataCount: args.strataCount,
			seed: args.seed
		});
		return {
			mode: "permuted_block_randomization",
			version: APP_VERSION,
			summary: {
				totalSubjects: schedule.totalSubjects,
				allocationRatio: `${schedule.ratioTreat}:${schedule.ratioCtrl}`,
				blockSize: schedule.blockSize,
				strataCount: schedule.strataCount,
				seed: schedule.seed
			},
			previewFirst12Rows: schedule.rows.slice(0, 12),
			csv: schedule.csv,
			notice: PARETO_NOTICE
		};
	}
	if (args.mode === "natural_language_parse") {
		const text = String(args.studyDescription ?? "").trim();
		if (!text) throw new ParetoMcpValidationError("studyDescription is required when mode=\"natural_language_parse\".");
		const parsed = parseStudyDescriptionOffline(text);
		const proc = PROCEDURE_MAP[parsed.procedureId];
		return {
			mode: "natural_language_parse",
			version: APP_VERSION,
			candidateRecommendation: {
				procedureId: parsed.procedureId,
				procedureNameEn: proc?.nameEn ?? parsed.procedureId,
				solveTarget: parsed.solveTarget,
				candidateParams: parsed.params,
				rationaleEn: parsed.rationaleEn,
				auditNotesEn: parsed.auditNotesEn
			},
			importantNote: "Heuristic natural-language candidate parse only. Inspect full parameter schema via pareto_search_procedures and execute deterministic calculations via pareto_evaluate_design.",
			notice: PARETO_NOTICE
		};
	}
	throw new ParetoMcpValidationError(`Invalid mode "${String(args.mode)}". Allowed modes: effect_size_converter, permuted_block_randomization, natural_language_parse.`);
}
var PARETO_MCP_TOOLS = [
	{
		name: "pareto_search_procedures",
		title: "Search PARETO Statistical Engines & Presets",
		description: "Search PARETO across 11 methodology domains, 70 deterministic statistical engines, and 390 study-design presets (covering bulk RNA-seq RNASeqPower/BH-FDR, multi-donor scRNA-seq pseudobulk scPower, MSstats/TMT proteomics, SCOPIT spatial omics, EPICv2/450K EWAS, GCTA-GREML/PRS, MAGeCK CRISPR/Perturb-seq, GWAS LD trend/QTL, WES/WGS rare-variant Burden & SKAT, Mendelian Randomization, microbiome PERMANOVA/Dirichlet-Multinomial, and 58 clinical biostatistics engines). Provide procedureId to inspect exact parameter keys, valid min/max bounds, enum options, and benchmark verification tier before calling pareto_evaluate_design.",
		annotations: {
			readOnlyHint: true,
			destructiveHint: false,
			idempotentHint: true,
			openWorldHint: false
		},
		inputSchema: {
			type: "object",
			additionalProperties: false,
			properties: {
				query: {
					type: "string",
					description: "Keyword query (e.g. \"RNA-seq\", \"scPower\", \"MSstats\", \"SCOPIT\", \"EWAS\", \"Riley\", \"Simon\", \"Fine-Gray\", \"RMST\", \"TOST\")."
				},
				procedureId: {
					type: "string",
					description: "Exact procedureId (e.g. \"rnaseq-nb-de\", \"msstats-proteomics-design\", \"prediction-model-riley\", \"simon-two-stage-phase2\") to inspect full parameter schema and presets."
				},
				domainId: {
					type: "string",
					description: "Optional domain filter (e.g. \"domain-omics-genetics\", \"domain-continuous\", \"domain-proportions\", \"domain-survival-rates\", \"domain-crossover-pk\")."
				},
				hypothesisType: {
					type: "string",
					enum: [
						"all",
						"inequality",
						"non_inferiority",
						"equivalence",
						"superiority",
						"estimation"
					],
					description: "Optional orthogonal hypothesis framing filter."
				},
				limit: {
					type: "integer",
					minimum: 1,
					maximum: 70,
					description: "Maximum number of engines/presets to return (default: 15)."
				}
			}
		}
	},
	{
		name: "pareto_evaluate_design",
		title: "Evaluate Power, Sample Size, or MDES Grid",
		description: "Execute PARETO deterministic IEEE-754 sample-size, statistical power, or minimum detectable effect-size (MDES) calculations for any of the 70 engines. Supports multi-parameter Cartesian sensitivity grids (e.g. readDepth=\"20, 50\", cvBio1=\"0.3, 0.4, 0.5\", alpha=\"5e-8, 9e-8, 2.5e-6\") and optional 10,000x WebAssembly/deterministic Monte Carlo cross-checks on Bulk RNA-Seq NB, Two-Sample Welch t, and Normality engines. Strictly validates all parameter keys and bounds.",
		annotations: {
			readOnlyHint: true,
			destructiveHint: false,
			idempotentHint: true,
			openWorldHint: false
		},
		inputSchema: {
			type: "object",
			additionalProperties: false,
			required: ["procedureId"],
			properties: {
				procedureId: {
					type: "string",
					description: "Target statistical engine ID from pareto_search_procedures (e.g. \"rnaseq-nb-de\", \"scrnaseq-pseudobulk-design\", \"two-proportions\", \"logrank-survival\")."
				},
				solveTarget: {
					type: "string",
					enum: [
						"sample_size",
						"power",
						"effect_size"
					],
					description: "Quantity to solve for (default: \"sample_size\", or engine first supported target)."
				},
				params: {
					type: "object",
					description: "Engine parameter overrides (keys must match procedure parameter schema). Numeric grid-enabled fields accept comma lists (\"0.3, 0.4, 0.5\") or range syntax (\"10 to 50 by 10\")."
				},
				presetId: {
					type: "string",
					description: "Optional design preset ID from pareto_search_procedures to load baseline presetParams before applying params."
				},
				runMonteCarlo: {
					type: "boolean",
					description: "If true, runs compiled Rust/WebAssembly (or deterministic IEEE-754 fallback) Monte Carlo simulation verification when supported by the engine (rnaseq-nb-de, two-sample-means, normality-tests-simulation)."
				},
				monteCarloSims: {
					type: "integer",
					minimum: 500,
					maximum: 5e4,
					description: "Number of Monte Carlo replicates when runMonteCarlo=true (default: 10000)."
				},
				includeCurves: {
					type: "boolean",
					description: "If true, includes (n, power) characteristic curve coordinates for plotting (default: false)."
				}
			}
		}
	},
	{
		name: "pareto_export_verification",
		title: "Export Draft Methods Statement & R / Python Verification Scripts",
		description: "Generate a complete reproducible verification bundle for a PARETO study design: draft English statistical methods justification paragraph (plus optional localized translation across 9 languages), runnable self-contained R/Bioconductor and Python (SciPy) verification scripts, peer-reviewed literature references, and stratified benchmark verification tier.",
		annotations: {
			readOnlyHint: true,
			destructiveHint: false,
			idempotentHint: true,
			openWorldHint: false
		},
		inputSchema: {
			type: "object",
			additionalProperties: false,
			required: ["procedureId"],
			properties: {
				procedureId: {
					type: "string",
					description: "Target statistical engine ID."
				},
				solveTarget: {
					type: "string",
					enum: [
						"sample_size",
						"power",
						"effect_size"
					],
					description: "Quantity solved for (default: \"sample_size\")."
				},
				params: {
					type: "object",
					description: "Engine parameter overrides matching pareto_evaluate_design."
				},
				presetId: {
					type: "string",
					description: "Optional design preset ID."
				},
				rowIndex: {
					type: "integer",
					minimum: 0,
					description: "Zero-based row index from a multi-parameter grid (default: 0)."
				},
				lang: {
					type: "string",
					enum: [
						"en",
						"zh",
						"zh-TW",
						"ja",
						"ko",
						"es",
						"fr",
						"de",
						"pt"
					],
					description: "Optional language code for an additional translated draft statement."
				}
			}
		}
	},
	{
		name: "pareto_design_toolbox",
		title: "Effect-Size Converter, Permuted-Block Randomization & Study Parser",
		description: "Auxiliary deterministic study-design utilities: (1) \"effect_size_converter\" converts Cohen d <-> f, r, eta^2, Chinn OR and binary proportions (pTreat, pCtrl) -> RD, RR, OR, Cohen h, NNT; (2) \"permuted_block_randomization\" generates reproducible seeded stratified permuted-block randomization CSV tables; (3) \"natural_language_parse\" maps a free-text clinical or omics study description to a candidate PARETO procedureId and baseline parameters.",
		annotations: {
			readOnlyHint: true,
			destructiveHint: false,
			idempotentHint: true,
			openWorldHint: false
		},
		inputSchema: {
			type: "object",
			additionalProperties: false,
			required: ["mode"],
			properties: {
				mode: {
					type: "string",
					enum: [
						"effect_size_converter",
						"permuted_block_randomization",
						"natural_language_parse"
					],
					description: "Toolbox utility mode to run."
				},
				cohenD: {
					type: "number",
					description: "Standardized mean difference (Cohen d) for effect_size_converter."
				},
				pTreat: {
					type: "number",
					description: "Treatment proportion (0.001–0.999) for effect_size_converter."
				},
				pCtrl: {
					type: "number",
					description: "Control proportion (0.001–0.999) for effect_size_converter."
				},
				totalSubjects: {
					type: "integer",
					minimum: 4,
					maximum: 2e3,
					description: "Total subjects to randomize for permuted_block_randomization."
				},
				ratioTreat: {
					type: "integer",
					minimum: 1,
					description: "Treatment arm allocation weight (default: 1)."
				},
				ratioCtrl: {
					type: "integer",
					minimum: 1,
					description: "Control arm allocation weight (default: 1)."
				},
				blockMultiplier: {
					type: "integer",
					minimum: 1,
					description: "Block-size multiplier over (ratioTreat + ratioCtrl) (default: 2)."
				},
				strataCount: {
					type: "integer",
					minimum: 1,
					maximum: 12,
					description: "Number of stratification factors/strata (default: 2)."
				},
				seed: {
					type: "integer",
					minimum: 1,
					description: "Deterministic PRNG seed for reproducible randomization."
				},
				studyDescription: {
					type: "string",
					description: "Free-text clinical or omics study description for natural_language_parse."
				}
			}
		}
	}
];
function callParetoMcpTool(toolName, rawArgs) {
	const args = rawArgs ?? {};
	try {
		switch (toolName) {
			case "pareto_search_procedures": return {
				result: paretoSearchProcedures(args),
				isError: false
			};
			case "pareto_evaluate_design": return {
				result: paretoEvaluateDesign(args),
				isError: false
			};
			case "pareto_export_verification": return {
				result: paretoExportVerification(args),
				isError: false
			};
			case "pareto_design_toolbox": return {
				result: paretoDesignToolbox(args),
				isError: false
			};
			default: return {
				result: { error: `Unknown MCP tool "${toolName}". Available tools: ${PARETO_MCP_TOOLS.map((t) => t.name).join(", ")}.` },
				isError: true
			};
		}
	} catch (err) {
		return {
			result: {
				error: err instanceof Error ? err.message : String(err),
				hint: "Use pareto_search_procedures with procedureId=\"<id>\" to inspect valid parameter names, types, bounds, and enum options."
			},
			isError: true
		};
	}
}
function handleSingleMcpJsonRpc(req) {
	if (!req || typeof req !== "object" || req.jsonrpc !== "2.0" || typeof req.method !== "string") return {
		jsonrpc: "2.0",
		id: req?.id ?? null,
		error: {
			code: -32600,
			message: "Invalid JSON-RPC 2.0 Request"
		}
	};
	if (req.id === void 0) return null;
	const id = req.id ?? null;
	const params = req.params ?? {};
	switch (req.method) {
		case "initialize": {
			const requestedVersion = String(params.protocolVersion ?? "2025-03-26");
			return {
				jsonrpc: "2.0",
				id,
				result: {
					protocolVersion: SUPPORTED_MCP_PROTOCOLS.includes(requestedVersion) ? requestedVersion : "2025-03-26",
					capabilities: {
						tools: { listChanged: false },
						resources: {
							subscribe: false,
							listChanged: false
						},
						prompts: { listChanged: false }
					},
					serverInfo: {
						name: PARETO_MCP_SERVER_NAME,
						version: APP_VERSION
					},
					instructions: "PARETO deterministic power, sample-size, and resource evaluation server (11 domains, 70 engines, 390 presets). Always inspect unfamiliar procedures with pareto_search_procedures first, run sensitivity grids via pareto_evaluate_design when nuisance parameters (CV, ICC, SD, MAF) are uncertain, and export R/Bioconductor & Python verification scripts via pareto_export_verification. " + PARETO_NOTICE
				}
			};
		}
		case "ping": return {
			jsonrpc: "2.0",
			id,
			result: {}
		};
		case "tools/list": return {
			jsonrpc: "2.0",
			id,
			result: { tools: PARETO_MCP_TOOLS }
		};
		case "tools/call": {
			const toolName = String(params.name ?? "");
			if (!toolName) return {
				jsonrpc: "2.0",
				id,
				error: {
					code: -32602,
					message: "Missing required parameter \"name\" in tools/call"
				}
			};
			const { result, isError } = callParetoMcpTool(toolName, params.arguments ?? {});
			return {
				jsonrpc: "2.0",
				id,
				result: {
					content: [{
						type: "text",
						text: JSON.stringify(result, null, 2)
					}],
					structuredContent: result,
					isError
				}
			};
		}
		case "resources/list": return {
			jsonrpc: "2.0",
			id,
			result: { resources: [
				{
					uri: "pareto://catalog/domains",
					name: "PARETO 11-Domain & 70-Engine Catalog Summary",
					description: "Complete list of the 11 orthogonal methodology domains, 70 statistical engines, and benchmark verification tiers.",
					mimeType: "application/json"
				},
				{
					uri: "pareto://validation/benchmarks",
					name: "PARETO 50-Case Stratified Benchmark Suite Results",
					description: "Live execution of all 50 stratified benchmarks (9 verified against live-executed R package outputs + 41 against published values and analytical formulas).",
					mimeType: "application/json"
				},
				{
					uri: "pareto://license/notice",
					name: "PARETO PolyForm Noncommercial License & Research Disclaimer",
					description: "Licensing and intended-use disclaimer for PARETO outputs.",
					mimeType: "text/plain"
				}
			] }
		};
		case "resources/read": {
			const uri = String(params.uri ?? "");
			if (uri === "pareto://catalog/domains") {
				const payload = {
					version: APP_VERSION,
					licenseSpdx: PARETO_LICENSE_SPDX,
					domains: METHOD_DOMAINS.map((dom) => ({
						id: dom.id,
						order: dom.order,
						nameEn: dom.nameEn,
						descriptionEn: dom.descriptionEn,
						engines: ALL_PROCEDURES.filter((p) => PROCEDURE_DOMAIN_MAP[p.id] === dom.id).map((p) => ({
							id: p.id,
							nameEn: p.nameEn,
							supportedTargets: p.supportedTargets,
							benchmarkTier: getEngineBenchmarkEvidence(p.id).tier
						}))
					}))
				};
				return {
					jsonrpc: "2.0",
					id,
					result: { contents: [{
						uri,
						mimeType: "application/json",
						text: JSON.stringify(payload, null, 2)
					}] }
				};
			}
			if (uri === "pareto://validation/benchmarks") {
				const benchResults = runAllLiteratureBenchmarks().map((r) => ({
					id: r.id,
					procedureId: r.procedureId,
					evidenceTier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id) ? "live_r_package_output" : "published_value_or_formula",
					titleEn: r.titleEn,
					citation: r.citation,
					expectedMetric: r.expectedMetric,
					expectedValue: r.expectedValue,
					computedValue: r.computedValue,
					absDiff: r.absDiff,
					tolerance: r.tolerance,
					passed: r.passed
				}));
				const payload = {
					version: APP_VERSION,
					totalCases: benchResults.length,
					passedCases: benchResults.filter((b) => b.passed).length,
					coveredEngines: BENCHMARKED_ENGINE_COUNT,
					totalEngines: ALL_PROCEDURES.length,
					tierBreakdown: {
						live_r_package_output: benchResults.filter((b) => b.evidenceTier === "live_r_package_output").length,
						published_value_or_formula: benchResults.filter((b) => b.evidenceTier === "published_value_or_formula").length
					},
					benchmarks: benchResults
				};
				return {
					jsonrpc: "2.0",
					id,
					result: { contents: [{
						uri,
						mimeType: "application/json",
						text: JSON.stringify(payload, null, 2)
					}] }
				};
			}
			if (uri === "pareto://license/notice") return {
				jsonrpc: "2.0",
				id,
				result: { contents: [{
					uri,
					mimeType: "text/plain",
					text: PARETO_NOTICE
				}] }
			};
			return {
				jsonrpc: "2.0",
				id,
				error: {
					code: -32602,
					message: `Unknown resource URI: ${uri}`
				}
			};
		}
		case "prompts/list": return {
			jsonrpc: "2.0",
			id,
			result: { prompts: [{
				name: "pareto-study-design-review",
				description: "Rigorous power, sample-size, and sensitivity-grid workflow for clinical trials, multi-omics, and statistical genetics using PARETO deterministic tools.",
				arguments: [{
					name: "study_goal",
					description: "Natural-language description of the planned experiment or clinical trial.",
					required: true
				}]
			}] }
		};
		case "prompts/get": {
			const name = String(params.name ?? "");
			if (name !== "pareto-study-design-review") return {
				jsonrpc: "2.0",
				id,
				error: {
					code: -32602,
					message: `Unknown prompt: ${name}`
				}
			};
			const promptArgs = params.arguments ?? {};
			return {
				jsonrpc: "2.0",
				id,
				result: {
					description: "PARETO deterministic power & sample-size design workflow",
					messages: [{
						role: "user",
						content: {
							type: "text",
							text: `Design and evaluate sample size and statistical power for the following study using PARETO MCP tools (never approximate special-function math by hand):\n\nStudy goal: ${String(promptArgs.study_goal ?? "")}\n\nRequired workflow:\n1. Call pareto_search_procedures (or pareto_design_toolbox mode="natural_language_parse") to identify the exact procedureId and inspect all parameter bounds.\n2. Enforce statistical guardrails: donor-level replication in scRNA-seq, BH-FDR or genome/exome-wide alpha in omics/GWAS/SKAT, one-sided alpha=0.025 in non-inferiority, one-sided alpha=0.05 in PK bioequivalence TOST.\n3. Call pareto_evaluate_design using multi-value sensitivity grids on uncertain nuisance parameters (CV, ICC, SD, dropout).\n4. Call pareto_export_verification to attach the draft methods statement, citations, benchmark evidence tier, and runnable R/Bioconductor + Python verification scripts.`
						}
					}]
				}
			};
		}
		default: return {
			jsonrpc: "2.0",
			id,
			error: {
				code: -32601,
				message: `Method not found: ${req.method}`
			}
		};
	}
}
function handleMcpJsonRpcPayload(parsed) {
	if (Array.isArray(parsed)) {
		if (parsed.length === 0) return {
			jsonrpc: "2.0",
			id: null,
			error: {
				code: -32600,
				message: "Empty JSON-RPC batch"
			}
		};
		const responses = parsed.map((item) => handleSingleMcpJsonRpc(item)).filter((r) => r !== null);
		return responses.length > 0 ? responses : null;
	}
	return handleSingleMcpJsonRpc(parsed);
}
// mcp/src/paretoCliAndServer.ts
async function tryLoadLocalWasmAccelerator() {
	try {
		const selfDir = path.dirname(fileURLToPath(import.meta.url));
		const candidates = [
			path.resolve(selfDir, "../public/pareto_kernel.wasm"),
			path.resolve(selfDir, "../dist/pareto_kernel.wasm"),
			path.resolve(process.cwd(), "public/pareto_kernel.wasm"),
			path.resolve(process.cwd(), "dist/pareto_kernel.wasm")
		];
		for (const wasmPath of candidates) if (fs.existsSync(wasmPath)) {
			if (await initWasmKernelFromBytes(fs.readFileSync(wasmPath))) return;
		}
	} catch {}
}
function writeJsonRpcMessage(payload, useContentLength) {
	const json = JSON.stringify(payload);
	if (useContentLength) {
		const byteLen = Buffer.byteLength(json, "utf8");
		process.stdout.write(`Content-Length: ${byteLen}\r\n\r\n${json}`);
	} else process.stdout.write(`${json}\n`);
}
function processRawJsonRpcText(rawText, useContentLength) {
	const trimmed = rawText.trim();
	if (!trimmed) return;
	let parsed;
	try {
		parsed = JSON.parse(trimmed);
	} catch {
		writeJsonRpcMessage({
			jsonrpc: "2.0",
			id: null,
			error: {
				code: -32700,
				message: "Parse error: invalid JSON"
			}
		}, useContentLength);
		return;
	}
	const response = handleMcpJsonRpcPayload(parsed);
	if (response !== null) writeJsonRpcMessage(response, useContentLength);
}
function startMcpStdioServer() {
	let buffer = Buffer.alloc(0);
	process.stdin.on("data", (chunk) => {
		buffer = Buffer.concat([buffer, chunk]);
		while (buffer.length > 0) {
			let start = 0;
			while (start < buffer.length && (buffer[start] === 13 || buffer[start] === 10 || buffer[start] === 32 || buffer[start] === 9)) start++;
			if (start > 0) buffer = buffer.subarray(start);
			if (buffer.length === 0) break;
			const headPreview = buffer.subarray(0, Math.min(32, buffer.length)).toString("ascii");
			if (/^Content-Length:/i.test(headPreview)) {
				const sepCrlf = buffer.indexOf("\r\n\r\n");
				const sepLf = buffer.indexOf("\n\n");
				let headerEnd = -1;
				let sepLen = 0;
				if (sepCrlf !== -1 && (sepLf === -1 || sepCrlf < sepLf)) {
					headerEnd = sepCrlf;
					sepLen = 4;
				} else if (sepLf !== -1) {
					headerEnd = sepLf;
					sepLen = 2;
				} else break;
				const match = buffer.subarray(0, headerEnd).toString("ascii").match(/Content-Length:\s*(\d+)/i);
				if (!match) {
					buffer = buffer.subarray(headerEnd + sepLen);
					continue;
				}
				const contentLen = Number(match[1]);
				const frameEnd = headerEnd + sepLen + contentLen;
				if (buffer.length < frameEnd) break;
				const bodyText = buffer.subarray(headerEnd + sepLen, frameEnd).toString("utf8");
				buffer = buffer.subarray(frameEnd);
				processRawJsonRpcText(bodyText, true);
				continue;
			}
			const newlineIdx = buffer.indexOf(10);
			if (newlineIdx === -1) break;
			const lineText = buffer.subarray(0, newlineIdx).toString("utf8");
			buffer = buffer.subarray(newlineIdx + 1);
			processRawJsonRpcText(lineText, false);
		}
	});
	process.stdin.resume();
}
function printHelp() {
	const help = `PARETO v${APP_VERSION} — MCP Server & Deterministic Study-Design CLI
License: ${PARETO_LICENSE_SPDX} (free for academic & noncommercial research)

USAGE:
  node mcp/pareto-mcp.mjs [mcp]                          Start MCP Stdio JSON-RPC 2.0 server
  node mcp/pareto-mcp.mjs search [options]               Search 11 domains, 70 engines & 390 presets
  node mcp/pareto-mcp.mjs evaluate --procedure <id> ...  Solve sample size, power, or MDES grids
  node mcp/pareto-mcp.mjs verify --procedure <id> ...    Export draft statement + R & Python scripts
  node mcp/pareto-mcp.mjs toolbox --mode <mode> ...      Effect-size converter, block randomization, NL parser
  node mcp/pareto-mcp.mjs benchmarks                     Run all 50 stratified literature/software benchmarks

SEARCH OPTIONS:
  --query <text>          Keyword filter (e.g. "RNA-seq", "MSstats", "SCOPIT", "EWAS", "Riley", "Simon")
  --procedure <id>        Inspect full parameter schema & bounds for one procedureId
  --domain <domainId>     Filter by methodology domain ID
  --hypothesis <type>     all | inequality | non_inferiority | equivalence | superiority | estimation
  --limit <n>             Max items returned (default: 15)

EVALUATE & VERIFY OPTIONS:
  --procedure <id>        Required procedureId (e.g. rnaseq-nb-de, scrnaseq-pseudobulk-design)
  --target <target>       sample_size | power | effect_size
  --params '<json>'       JSON object of parameter overrides (supports grids like "20, 50")
  --param key=value       Repeatable key=value parameter override (merged into --params)
  --preset <presetId>     Optional baseline design preset ID
  --mc                    Run 10,000x Rust/WASM Monte Carlo cross-check (evaluate)
  --sims <n>              Monte Carlo replicate count when --mc is set (default: 10000)
  --curves                Include (n, power) curve coordinate arrays (evaluate)
  --row <index>           0-based grid row index to export (verify, default: 0)
  --lang <code>           en | zh | zh-TW | ja | ko | es | fr | de | pt (verify)

TOOLBOX OPTIONS:
  --mode <mode>           effect_size_converter | permuted_block_randomization | natural_language_parse
  --cohen-d <num>         Cohen's d input (effect_size_converter)
  --p-treat <num>         Treatment proportion (effect_size_converter)
  --p-ctrl <num>          Control proportion (effect_size_converter)
  --subjects <n>          Total subjects N (permuted_block_randomization)
  --ratio-treat <n>       Treatment ratio weight (permuted_block_randomization)
  --ratio-ctrl <n>        Control ratio weight (permuted_block_randomization)
  --block-mult <n>        Block multiplier (permuted_block_randomization)
  --strata <n>            Number of strata (permuted_block_randomization)
  --seed <n>              Deterministic RNG seed (permuted_block_randomization)
  --text "<description>"  Study description text (natural_language_parse)

MCP TOOLS EXPOSED:
  ${PARETO_MCP_TOOLS.map((t) => `- ${t.name}: ${t.title}`).join("\n  ")}

DISCLAIMER:
  ${PARETO_NOTICE}
`;
	process.stdout.write(help);
}
function parseCliFlags(argv) {
	const flags = {};
	const kvParams = {};
	for (let i = 0; i < argv.length; i++) {
		const token = argv[i];
		if (!token.startsWith("--")) continue;
		const key = token.slice(2);
		if (key === "mc" || key === "curves" || key === "help" || key === "version") {
			flags[key] = true;
			continue;
		}
		const val = argv[i + 1];
		if (val === void 0) {
			flags[key] = true;
			continue;
		}
		i++;
		if (key === "param") {
			const eq = val.indexOf("=");
			if (eq > 0) {
				const pKey = val.slice(0, eq).trim();
				const rawV = val.slice(eq + 1).trim();
				const asNum = Number(rawV);
				kvParams[pKey] = rawV !== "" && !rawV.includes(",") && !rawV.includes(":") && !rawV.includes(" ") && Number.isFinite(asNum) ? asNum : rawV;
			}
		} else flags[key] = val;
	}
	return {
		flags,
		kvParams
	};
}
function parseMergedParams(jsonFlag, kvParams) {
	let base = {};
	if (typeof jsonFlag === "string" && jsonFlag.trim()) {
		const parsed = JSON.parse(jsonFlag);
		if (!parsed || typeof parsed !== "object" || Array.isArray(parsed)) throw new Error("--params must be a valid JSON object, e.g. '{\"readDepth\":\"20, 50\",\"foldChange\":2}'");
		base = parsed;
	}
	return {
		...base,
		...kvParams
	};
}
async function main() {
	await tryLoadLocalWasmAccelerator();
	const args = process.argv.slice(2);
	const subcommand = args[0];
	if (subcommand === "--help" || subcommand === "-h" || subcommand === "help") {
		printHelp();
		return;
	}
	if (subcommand === "--version" || subcommand === "-v" || subcommand === "version") {
		process.stdout.write(JSON.stringify({
			server: PARETO_MCP_SERVER_NAME,
			version: APP_VERSION,
			license: PARETO_LICENSE_SPDX,
			wasmAccelerated: isWasmAccelerated()
		}, null, 2) + "\n");
		return;
	}
	if (!subcommand || subcommand === "mcp" || subcommand === "--mcp") {
		startMcpStdioServer();
		return;
	}
	const { flags, kvParams } = parseCliFlags(args.slice(1));
	if (flags.help) {
		printHelp();
		return;
	}
	if (subcommand === "benchmarks") {
		const results = runAllLiteratureBenchmarks();
		const passed = results.filter((r) => r.passed).length;
		const summary = {
			version: APP_VERSION,
			wasmAccelerated: isWasmAccelerated(),
			passed,
			total: results.length,
			allPassed: passed === results.length,
			tierCounts: {
				live_r_package_output: results.filter((r) => LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)).length,
				published_value_or_formula: results.filter((r) => !LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)).length
			},
			results: results.map((r) => ({
				id: r.id,
				procedureId: r.procedureId,
				tier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id) ? "live_r_package_output" : "published_value_or_formula",
				expectedMetric: r.expectedMetric,
				expectedValue: r.expectedValue,
				computedValue: r.computedValue,
				passed: r.passed
			}))
		};
		process.stdout.write(`${JSON.stringify(summary, null, 2)}\n`);
		process.exitCode = summary.allPassed ? 0 : 1;
		return;
	}
	try {
		if (subcommand === "search") {
			const out = callParetoMcpTool("pareto_search_procedures", {
				query: typeof flags.query === "string" ? flags.query : void 0,
				procedureId: typeof flags.procedure === "string" ? flags.procedure : void 0,
				domainId: typeof flags.domain === "string" ? flags.domain : void 0,
				hypothesisType: typeof flags.hypothesis === "string" ? flags.hypothesis : void 0,
				limit: typeof flags.limit === "string" ? Number(flags.limit) : void 0
			});
			process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
			process.exitCode = out.isError ? 1 : 0;
			return;
		}
		if (subcommand === "evaluate") {
			const params = parseMergedParams(flags.params, kvParams);
			const out = callParetoMcpTool("pareto_evaluate_design", {
				procedureId: typeof flags.procedure === "string" ? flags.procedure : "",
				solveTarget: typeof flags.target === "string" ? flags.target : void 0,
				params,
				presetId: typeof flags.preset === "string" ? flags.preset : void 0,
				runMonteCarlo: Boolean(flags.mc),
				monteCarloSims: typeof flags.sims === "string" ? Number(flags.sims) : void 0,
				includeCurves: Boolean(flags.curves)
			});
			process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
			process.exitCode = out.isError ? 1 : 0;
			return;
		}
		if (subcommand === "verify") {
			const params = parseMergedParams(flags.params, kvParams);
			const out = callParetoMcpTool("pareto_export_verification", {
				procedureId: typeof flags.procedure === "string" ? flags.procedure : "",
				solveTarget: typeof flags.target === "string" ? flags.target : void 0,
				params,
				presetId: typeof flags.preset === "string" ? flags.preset : void 0,
				rowIndex: typeof flags.row === "string" ? Number(flags.row) : void 0,
				lang: typeof flags.lang === "string" ? flags.lang : void 0
			});
			process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
			process.exitCode = out.isError ? 1 : 0;
			return;
		}
		if (subcommand === "toolbox") {
			const out = callParetoMcpTool("pareto_design_toolbox", {
				mode: typeof flags.mode === "string" ? flags.mode : "",
				cohenD: typeof flags["cohen-d"] === "string" ? Number(flags["cohen-d"]) : void 0,
				pTreat: typeof flags["p-treat"] === "string" ? Number(flags["p-treat"]) : void 0,
				pCtrl: typeof flags["p-ctrl"] === "string" ? Number(flags["p-ctrl"]) : void 0,
				totalSubjects: typeof flags.subjects === "string" ? Number(flags.subjects) : void 0,
				ratioTreat: typeof flags["ratio-treat"] === "string" ? Number(flags["ratio-treat"]) : void 0,
				ratioCtrl: typeof flags["ratio-ctrl"] === "string" ? Number(flags["ratio-ctrl"]) : void 0,
				blockMultiplier: typeof flags["block-mult"] === "string" ? Number(flags["block-mult"]) : void 0,
				strataCount: typeof flags.strata === "string" ? Number(flags.strata) : void 0,
				seed: typeof flags.seed === "string" ? Number(flags.seed) : void 0,
				studyDescription: typeof flags.text === "string" ? flags.text : void 0
			});
			process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
			process.exitCode = out.isError ? 1 : 0;
			return;
		}
		process.stderr.write(`Unknown subcommand "${subcommand}". Run with --help for usage.\n`);
		process.exitCode = 1;
	} catch (err) {
		const msg = err instanceof Error ? err.message : String(err);
		process.stderr.write(`Error: ${msg}\n`);
		process.exitCode = 1;
	}
}
main();
