import {
  chiSquareQuantile,
  fDistQuantile,
  gaussLegendreIntegrate,
  nonCentralFCdf,
  normalCdf,
  normalPdf,
  normalQuantile,
  studentTQuantile,
} from '../math/distributions';
import type { ProcedureDefinition } from '../types';

/** Precompute exact Binomial(m, p) PMF tables for m = 0..maxN in log-space */
function buildBinomialPmfTriangle(maxN: number, p: number): Float64Array[] {
  const clampedP = Math.min(1, Math.max(0, p));
  const tables: Float64Array[] = new Array(maxN + 1);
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

interface SimonDesignSolution {
  r1: number;
  n1: number;
  r: number;
  n: number;
  en0: number;
  pet0: number;
  alphaActual: number;
  powerActual: number;
}

/**
 * Exact Simon (1989) Controlled Clinical Trials 10:1-10 & Jung et al. (2004) Two-Stage Enumeration:
 * Stage 1 enrolls n1 subjects; stop for futility if X1 <= r1.
 * Otherwise enroll n2 = n - n1 subjects; reject H0 (declare efficacy) if X1 + X2 >= r + 1.
 */
function enumerateSimonTwoStage(
  p0: number,
  p1: number,
  alpha: number,
  targetPower: number,
  criterion: 'optimal' | 'minimax' | 'admissible',
  fixedMaxN?: number
): SimonDesignSolution {
  const nullP = Math.min(0.97, Math.max(0.005, p0));
  const altP = Math.min(0.995, Math.max(nullP + 0.02, p1));
  const maxAllowedAlpha = Math.min(0.4, Math.max(0.001, alpha));
  const reqPower = Math.min(0.995, Math.max(0.4, targetPower));

  if (fixedMaxN !== undefined) {
    const nFixed = Math.max(4, Math.min(300, Math.round(fixedMaxN)));
    const tri0 = buildBinomialPmfTriangle(nFixed, nullP);
    const tri1 = buildBinomialPmfTriangle(nFixed, altP);
    let bestFixed: SimonDesignSolution | null = null;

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
          if (
            !bestFixed ||
            rej1 > bestFixed.powerActual + 1e-6 ||
            (Math.abs(rej1 - bestFixed.powerActual) <= 1e-6 && en0 < bestFixed.en0)
          ) {
            bestFixed = {
              r1,
              n1,
              r,
              n: nFixed,
              en0,
              pet0,
              alphaActual: rej0,
              powerActual: rej1,
            };
          }
        }
      }
    }
    return (
      bestFixed ?? {
        r1: 0,
        n1: Math.floor(nFixed / 2),
        r: nFixed - 1,
        n: nFixed,
        en0: nFixed,
        pet0: 0,
        alphaActual: 0,
        powerActual: 0,
      }
    );
  }

  // Locate single-stage binomial anchor N first
  const zA = normalQuantile(1 - maxAllowedAlpha);
  const zB = normalQuantile(reqPower);
  const approxSingle = Math.ceil(
    Math.pow(
      (zA * Math.sqrt(nullP * (1 - nullP)) + zB * Math.sqrt(altP * (1 - altP))) /
        (altP - nullP),
      2
    )
  );
  const searchCap = Math.min(
    260,
    criterion === 'minimax'
      ? Math.max(25, Math.ceil(approxSingle * 1.25) + 14)
      : Math.max(35, Math.ceil(approxSingle * 1.55) + 22)
  );
  const tri0 = buildBinomialPmfTriangle(searchCap, nullP);
  const tri1 = buildBinomialPmfTriangle(searchCap, altP);

  let best: (SimonDesignSolution & { score: number }) | null = null;
  const startN = Math.max(4, Math.floor(approxSingle * 0.55));

  for (let n = startN; n <= searchCap; n++) {
    if (criterion === 'minimax' && best && n > best.n) break;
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
            const score =
              criterion === 'minimax'
                ? n * 1e6 + en0
                : criterion === 'admissible'
                  ? 0.5 * n + 0.5 * en0
                  : en0;
            if (!best || score < best.score - 1e-9) {
              best = {
                r1,
                n1,
                r,
                n,
                en0,
                pet0,
                alphaActual: rej0,
                powerActual: rej1,
                score,
              };
            }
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
function computePropensityWeightingVif(
  piTrt: number,
  cStat: number,
  weightScheme: 'iptw_ate' | 'iptw_att' | 'overlap_ato' | 'matching_atm'
): { vif: number; sigmaLp: number; alpha0: number } {
  const pi = Math.min(0.98, Math.max(0.02, piTrt));
  const targetC = Math.min(0.95, Math.max(0.5, cStat));
  if (targetC <= 0.5005) {
    return { vif: 1.0, sigmaLp: 0, alpha0: Math.log(pi / (1 - pi)) };
  }

  const expit = (x: number): number => (x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x)));

  const solveAlpha0 = (sig: number): number => {
    let lo = -12;
    let hi = 12;
    for (let it = 0; it < 36; it++) {
      const mid = 0.5 * (lo + hi);
      const meanE = gaussLegendreIntegrate(
        (z) => expit(mid + sig * z) * normalPdf(z),
        -6.5,
        6.5,
        2
      );
      if (meanE < pi) lo = mid;
      else hi = mid;
    }
    return 0.5 * (lo + hi);
  };

  // Evaluate C-statistic of e(Z) via 80-bin midpoint Riemann/trapezoid CDF on [-6.5, 6.5]
  const evalCStat = (sig: number): { c: number; a0: number } => {
    const a0 = solveAlpha0(sig);
    const bins = 96;
    const zMin = -6.5;
    const dz = 13.0 / bins;
    let cumCtrl = 0;
    let concordant = 0;
    let sumTrt = 0;
    let sumCtrl = 0;
    for (let b = 0; b < bins; b++) {
      const z = zMin + (b + 0.5) * dz;
      const e = expit(a0 + sig * z);
      const w = normalPdf(z) * dz;
      const trtMass = e * w;
      const ctrlMass = (1 - e) * w;
      concordant += trtMass * (cumCtrl + 0.5 * ctrlMass);
      cumCtrl += ctrlMass;
      sumTrt += trtMass;
      sumCtrl += ctrlMass;
    }
    const c = concordant / Math.max(1e-12, sumTrt * sumCtrl);
    return { c, a0 };
  };

  let sLo = 0;
  let sHi = 6.5;
  let a0Final = Math.log(pi / (1 - pi));
  for (let it = 0; it < 28; it++) {
    const sMid = 0.5 * (sLo + sHi);
    const res = evalCStat(sMid);
    a0Final = res.a0;
    if (res.c < targetC) sLo = sMid;
    else sHi = sMid;
  }
  const sigmaLp = 0.5 * (sLo + sHi);
  a0Final = solveAlpha0(sigmaLp);

  const tiltH = (e: number): number => {
    if (weightScheme === 'iptw_att') return e;
    if (weightScheme === 'overlap_ato') return e * (1 - e);
    if (weightScheme === 'matching_atm') return Math.min(e, 1 - e);
    return 1.0; // iptw_ate
  };

  const meanH = gaussLegendreIntegrate(
    (z) => {
      const e = Math.min(0.998, Math.max(0.002, expit(a0Final + sigmaLp * z)));
      return tiltH(e) * normalPdf(z);
    },
    -6.5,
    6.5,
    3
  );

  const meanH2OverVar = gaussLegendreIntegrate(
    (z) => {
      const e = Math.min(0.998, Math.max(0.002, expit(a0Final + sigmaLp * z)));
      const h = tiltH(e);
      return ((h * h) / (e * (1 - e))) * normalPdf(z);
    },
    -6.5,
    6.5,
    3
  );

  const vif = Math.max(1.0, (pi * (1 - pi) * meanH2OverVar) / Math.max(1e-12, meanH * meanH));
  return { vif, sigmaLp, alpha0: a0Final };
}

export const MODERN_TRIALS_CAUSAL_PROCEDURES: ProcedureDefinition[] = [
  // 1. Multivariable Clinical Prediction & AI Model Sample Size (Riley et al. 2019/2020/2024 pmsampsize & pmvalsampsize)
  {
    id: 'prediction-model-riley',
    categoryId: 'domain-regression-mediation',
    nameEn: 'Multivariable Prediction & Clinical AI Model Sample Size (Riley pmsampsize & pmvalsampsize)',
    nameZh: '多变量临床预测模型与医疗 AI 最低样本量计算（Riley pmsampsize 开发与 pmvalsampsize 外部验证）',
    summaryEn:
      'TRIPOD+AI minimum sample size for developing multivariable logistic, Cox survival, or continuous prediction models (Riley et al. 2019/2020 BMJ pmsampsize controlling shrinkage S ≥ 0.90, Nagelkerke R² optimism ≤ 0.05, and risk/SD precision—replacing the 10-EPV heuristic) and sizing external validation cohorts (Riley et al. 2021/2024 pmvalsampsize).',
    summaryZh:
      '严格遵循 TRIPOD+AI 与 BMJ/Statistics in Medicine 方法学指南（替代过时的 10 EPV 经验法则）：实现二分类 Logistic、生存 Cox 与连续结局多变量/机器学习临床预测模型开发最低样本量（Riley et al. 2019/2020 pmsampsize：同时控制全局收缩因子 S ≥ 0.90、表观 R² 乐观偏倚 ≤ 0.05 与截距/残差精度），以及外部独立验证队列样本量（pmvalsampsize：O/E 校准比、校准斜率与 C 统计量精度）。',
    formulaLatex:
      'N_{\\text{C1}} = \\left\\lceil \\frac{P}{(S-1)\\ln(1 - R_{\\text{CS}}^2/S)} \\right\\rceil, \\quad S_{\\text{C2}} = \\frac{R_{\\text{CS}}^2}{R_{\\text{CS}}^2 + \\delta R_{\\text{CS},\\max}^2}, \\quad N = \\max(N_{\\text{C1}}, N_{\\text{C2}}, N_{\\text{C3}})',
    supportedTargets: ['sample_size'],
    minN1: 20,
    parameters: [
      {
        key: 'modelStage',
        labelEn: 'Prediction Model Study Stage & Outcome Scale',
        labelZh: '临床预测模型研究阶段与结局变量类型',
        hintEn: 'Model development (binary, survival, continuous via pmsampsize) or external validation (pmvalsampsize)',
        hintZh: '模型开发阶段（二分类、生存时间、连续结局 pmsampsize）或独立外部队列验证阶段（二分类 pmvalsampsize）',
        type: 'select',
        defaultValue: 'binary_development',
        options: [
          {
            value: 'binary_development',
            labelEn: 'Binary Outcome Model Development — Logistic / Clinical AI (Riley 2020 pmsampsize type="b")',
            labelZh: '二分类结局预测模型开发 — Logistic / 医疗 AI (pmsampsize type="b")',
          },
          {
            value: 'survival_development',
            labelEn: 'Time-to-Event Prognostic Model Development — Cox PH (Riley 2020 pmsampsize type="s")',
            labelZh: '生存时间预后模型开发 — Cox 比例风险 (pmsampsize type="s")',
          },
          {
            value: 'continuous_development',
            labelEn: 'Continuous Outcome Model Development — Linear / ML (Riley 2019 pmsampsize type="c")',
            labelZh: '连续数值结局预测模型开发 — 多重线性回归 (pmsampsize type="c")',
          },
          {
            value: 'binary_external_validation',
            labelEn: 'Binary Risk Model External Validation Cohort (Riley 2021/2024 pmvalsampsize)',
            labelZh: '二分类风险模型独立外部验证队列 (Riley 2021/2024 pmvalsampsize)',
          },
        ],
      },
      {
        key: 'candidateParamsP',
        labelEn: 'Total Candidate Predictor Parameters / Degrees of Freedom (P)',
        labelZh: '候选预测因子总自由度参数个数 (P)',
        hintEn: 'Count all dummy categories, nonlinear splines, and interactions considered before selection',
        hintZh: '须计入全部多分类哑变量、非线性样条（RCS）节点及交互项总自由度（变量筛选前总数）',
        type: 'number',
        defaultValue: 12,
        min: 1,
        max: 500,
        step: 1,
        allowGrid: true,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') !== 'binary_external_validation',
      },
      {
        key: 'r2Anticipated',
        labelEn: 'Anticipated Cox-Snell R²_CS (Binary/Survival) or Adjusted R² (Continuous)',
        labelZh: '预期 Cox-Snell R²_CS（二分类/生存）或调整 R²（连续结局）',
        hintEn: 'Conservative R²_CS (e.g. 0.10–0.288 for binary, 0.051 for survival; smaller R² requires LARGER N)',
        hintZh: '建议保守取值（R² 越小信噪比越低，控制过拟合所需的样本量反而越大；支持网格输入）',
        type: 'number',
        defaultValue: 0.1,
        min: 0.005,
        max: 0.95,
        step: 0.02,
        allowGrid: true,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') !== 'binary_external_validation',
      },
      {
        key: 'shrinkageTarget',
        labelEn: 'Target Global Shrinkage Factor (S ≥ 0.90)',
        labelZh: '目标全局收缩因子（S ≥ 0.90 控制过拟合 ≤ 10%）',
        hintEn: '0.90 is the TRIPOD+AI / Riley standard (≤ 10% predictor effect overfitting)',
        hintZh: '0.90 为 Riley / BMJ 指南推荐标准（代表预测系数过拟合不超过 10%）',
        type: 'number',
        defaultValue: 0.9,
        min: 0.7,
        max: 0.99,
        step: 0.02,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') !== 'binary_external_validation',
      },
      {
        key: 'prevalencePhi',
        labelEn: 'Outcome Event Prevalence / Incidence Proportion (φ)',
        labelZh: '目标人群结局事件发生率 / 患病率 (φ)',
        hintEn: 'Overall outcome proportion in cohort (e.g. 0.174 or 0.25)',
        hintZh: '目标开发或验证队列中的结局事件比例（如 0.174 或 0.25；支持网格输入）',
        type: 'number',
        defaultValue: 0.25,
        min: 0.005,
        max: 0.99,
        step: 0.02,
        allowGrid: true,
        visibleWhen: (v) => {
          const st = String(v.modelStage ?? 'binary_development');
          return st === 'binary_development' || st === 'binary_external_validation';
        },
      },
      {
        key: 'eventRatePerTime',
        labelEn: 'Mean Event Hazard Rate per Unit Time (λ_rate)',
        labelZh: '单位时间平均结局事件发生率 (λ_rate)',
        hintEn: 'Events per person-year (e.g. 0.065 events/person-year in Riley 2020 BMJ Example 2)',
        hintZh: '每人年事件发生率（如 Riley 2020 BMJ 算例中每年发生率 0.065）',
        type: 'number',
        defaultValue: 0.065,
        min: 0.0005,
        max: 5.0,
        step: 0.005,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'survival_development',
      },
      {
        key: 'meanFollowUpTime',
        labelEn: 'Anticipated Mean Follow-Up Duration (t̄_fup)',
        labelZh: '预期队列平均随访时长 (t̄_fup)',
        hintEn: 'Mean follow-up in years/months matching rate units (e.g. 2.07 years)',
        hintZh: '与发生率时间单位一致的平均随访时长（如 2.07 年）',
        type: 'number',
        defaultValue: 2.07,
        min: 0.1,
        max: 50,
        step: 0.25,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'survival_development',
      },
      {
        key: 'horizonTimepoint',
        labelEn: 'Primary Prediction Milestone Timepoint (t*)',
        labelZh: '模型预测风险评估时间节点 (t*)',
        hintEn: 'Timepoint for risk prediction (e.g. 2-year or 5-year risk)',
        hintZh: '预测模型输出个体风险的关键时间点（如 2 年或 5 年发病风险）',
        type: 'number',
        defaultValue: 2.0,
        min: 0.1,
        max: 50,
        step: 0.5,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'survival_development',
      },
      {
        key: 'outcomeMeanIntercept',
        labelEn: 'Anticipated Outcome Mean in Population (μ_Y)',
        labelZh: '目标人群连续结局总体均值 (μ_Y)',
        hintEn: 'Used in Criterion C4 so mean outcome 95% CI margin ≤ 10% of |μ_Y| (or ≤ 0.1·SD if μ_Y ≈ 0)',
        hintZh: '用于准则 C4 确保总体均值截距 95% 置信误差不超过 10%',
        type: 'number',
        defaultValue: 1.9,
        min: -10000,
        max: 10000,
        step: 0.5,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'continuous_development',
      },
      {
        key: 'outcomeSdY',
        labelEn: 'Anticipated Outcome Standard Deviation (σ_Y)',
        labelZh: '目标人群连续结局总体标准差 (σ_Y)',
        hintEn: 'Population SD of continuous outcome Y (e.g. 0.6 L for FEV1 in Riley 2019)',
        hintZh: '连续结局变量的总体标准差（如 Riley 2019 肺功能算例 SD = 0.6）',
        type: 'number',
        defaultValue: 0.6,
        min: 0.001,
        max: 10000,
        step: 0.1,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'continuous_development',
      },
      {
        key: 'anticipatedCStat',
        labelEn: 'Anticipated Validation C-Statistic / AUROC (C)',
        labelZh: '外部验证集预期区分度 C 统计量 / AUROC (C)',
        hintEn: 'Expected validation AUROC (e.g. 0.75 or 0.80; determines linear-predictor spread & slope SE)',
        hintZh: '外部验证队列预期 ROC AUC（如 0.75 或 0.80，决定线性预测值分布宽度与校准斜率标准误）',
        type: 'number',
        defaultValue: 0.78,
        min: 0.52,
        max: 0.98,
        step: 0.02,
        allowGrid: true,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'binary_external_validation',
      },
      {
        key: 'targetSlopeCiWidth',
        labelEn: 'Target 95% CI Full Width for Calibration Slope (w_slope)',
        labelZh: '校准斜率（Calibration Slope）目标 95% 置信区间全宽 (w_slope)',
        hintEn: '0.20 corresponds to 95% CI [0.90, 1.10] around ideal slope 1.0 (Riley 2024 BMJ recommendation)',
        hintZh: '0.20 对应校准斜率 1.0 附近 [0.90, 1.10] 的目标精度（Riley 2024 BMJ 推荐标准）',
        type: 'number',
        defaultValue: 0.2,
        min: 0.05,
        max: 0.8,
        step: 0.05,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'binary_external_validation',
      },
      {
        key: 'targetCStatCiWidth',
        labelEn: 'Target 95% CI Full Width for C-Statistic (w_C)',
        labelZh: '区分度 C 统计量目标 95% 置信区间全宽 (w_C)',
        hintEn: '0.10 corresponds to ±0.05 half-width on AUROC (Riley 2024 BMJ recommendation)',
        hintZh: '0.10 对应 AUROC ±0.05 的置信半宽（Riley 2024 BMJ 推荐标准）',
        type: 'number',
        defaultValue: 0.1,
        min: 0.02,
        max: 0.3,
        step: 0.02,
        visibleWhen: (v) => String(v.modelStage ?? 'binary_development') === 'binary_external_validation',
      },
      {
        key: 'confidenceLevel',
        labelEn: 'Precision Confidence Level (1 - α)',
        labelZh: '区间估计精度置信水平 (1 - α)',
        hintEn: '0.95 standard for Riley Criterion 3 / external validation CIs',
        hintZh: '标准取 0.95（95% 置信区间精度）',
        type: 'number',
        defaultValue: 0.95,
        min: 0.8,
        max: 0.999,
        step: 0.01,
      },
      {
        key: 'dropoutRate',
        labelEn: 'Missing Predictor / Incomplete Follow-Up Rate',
        labelZh: '预测变量缺失或随访不完整比例',
        hintEn: '0 to 0.50',
        hintZh: '预留数据缺失比例（0 ~ 0.50）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n, params) => ({
      power: Number(params.confidenceLevel ?? 0.95),
      n1: n,
      totalN: n,
      effectSize: Number(params.r2Anticipated ?? params.anticipatedCStat ?? 0.1),
      effectLabelEn: 'Anticipated R² / C',
      effectLabelZh: '预期 R² / C',
    }),
    directSampleSize: (params) => {
      const stage = String(params.modelStage ?? 'binary_development');
      const conf = Math.min(0.999, Math.max(0.8, Number(params.confidenceLevel ?? 0.95)));
      const zCrit = normalQuantile(1 - (1 - conf) / 2);

      if (stage === 'binary_development') {
        const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 12)));
        const phi = Math.min(0.99, Math.max(0.005, Number(params.prevalencePhi ?? 0.25)));
        const S = Math.min(0.99, Math.max(0.6, Number(params.shrinkageTarget ?? 0.9)));
        const r2Max = 1 - Math.exp(2 * (phi * Math.log(phi) + (1 - phi) * Math.log(1 - phi)));
        const r2Cs = Math.min(0.94 * r2Max, Math.max(0.002, Number(params.r2Anticipated ?? 0.1)));

        const nC1 = Math.ceil(P / ((S - 1) * Math.log(1 - r2Cs / S)));
        const sC2 = r2Cs / (r2Cs + 0.05 * r2Max);
        const nC2 = Math.ceil(P / ((sC2 - 1) * Math.log(1 - r2Cs / sC2)));
        const nC3 = Math.ceil(Math.pow(zCrit / 0.05, 2) * phi * (1 - phi));
        const finalN = Math.max(nC1, nC2, nC3);
        const expectedEvents = Number((finalN * phi).toFixed(1));
        const epp = Number(((finalN * phi) / P).toFixed(2));
        const naive10EpvN = Math.ceil((10 * P) / phi);

        return {
          power: conf,
          n1: finalN,
          totalN: finalN,
          effectSize: Number(r2Cs.toFixed(4)),
          effectLabelEn: 'Cox-Snell R²_CS',
          effectLabelZh: 'Cox-Snell R²_CS',
          extraMetrics: {
            crit1ShrinkageN: nC1,
            crit2OptimismN: nC2,
            crit3RiskPrecisionN: nC3,
            maxCoxSnellR2: Number(r2Max.toFixed(4)),
            expectedEvents,
            eventsPerParameterEPP: epp,
            naive10EpvN,
          },
        };
      }

      if (stage === 'survival_development') {
        const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 30)));
        const S = Math.min(0.99, Math.max(0.6, Number(params.shrinkageTarget ?? 0.9)));
        const rate = Math.max(0.0001, Number(params.eventRatePerTime ?? 0.065));
        const meanFup = Math.max(0.05, Number(params.meanFollowUpTime ?? 2.07));
        const tStar = Math.max(0.05, Number(params.horizonTimepoint ?? 2.0));
        const eventFrac = Math.min(0.98, rate * meanFup);
        // Approximate max R2_CS for exponential/Poisson time-to-event model (Riley et al. 2019 Part II Eq 19)
        const lnL0PerN = eventFrac * Math.log(rate) - eventFrac;
        const r2Max = Math.max(0.15, Math.min(0.99, 1 - Math.exp(2 * Math.min(-0.08, lnL0PerN))));
        const r2Cs = Math.min(0.94 * r2Max, Math.max(0.002, Number(params.r2Anticipated ?? 0.051)));

        const nT1 = Math.ceil(P / ((S - 1) * Math.log(1 - r2Cs / S)));
        const sT2 = r2Cs / (r2Cs + 0.05 * r2Max);
        const nT2 = Math.ceil(P / ((sT2 - 1) * Math.log(1 - r2Cs / sT2)));
        // Criterion T3: cumulative incidence F(t*) = 1 - exp(-rate * t*) within ±0.05 margin
        const cumInc = 1 - Math.exp(-rate * tStar);
        const seFactor = Math.exp(-rate * tStar) * tStar * Math.sqrt(rate / meanFup);
        const nT3 = Math.ceil(Math.pow((zCrit * seFactor) / 0.05, 2));
        const finalN = Math.max(nT1, nT2, nT3);
        const expectedEvents = Math.round(finalN * eventFrac);

        return {
          power: conf,
          n1: finalN,
          totalN: finalN,
          effectSize: Number(r2Cs.toFixed(4)),
          effectLabelEn: 'Cox-Snell R²_CS',
          effectLabelZh: 'Cox-Snell R²_CS',
          extraMetrics: {
            crit1ShrinkageN: nT1,
            crit2OptimismN: nT2,
            crit3CumIncPrecisionN: nT3,
            cumIncidenceAtHorizon: Number(cumInc.toFixed(4)),
            expectedEvents,
            eventsPerParameterEPP: Number((expectedEvents / P).toFixed(2)),
          },
        };
      }

      if (stage === 'continuous_development') {
        const P = Math.max(1, Math.round(Number(params.candidateParamsP ?? 25)));
        const S = Math.min(0.99, Math.max(0.6, Number(params.shrinkageTarget ?? 0.9)));
        const R2 = Math.min(0.98, Math.max(0.01, Number(params.r2Anticipated ?? 0.2)));
        const muY = Number(params.outcomeMeanIntercept ?? 1.9);
        const sdY = Math.max(1e-4, Number(params.outcomeSdY ?? 0.6));

        // Criterion C1: exact Riley (2019 Part I) shrinkage sA(n) = 1 + (P - 2) / [n * ln(1 - R2_app(n))] >= S
        let nC1 = P + 2;
        if (P > 2) {
          while (nC1 < 500000) {
            const r2App = ((nC1 - P - 1) * R2 + P) / (nC1 - 1);
            const sA = 1 + (P - 2) / (nC1 * Math.log(Math.max(1e-12, 1 - r2App)));
            if (sA >= S) break;
            nC1++;
          }
        }
        // Criterion C2: R2_app - R2_adj <= 0.05 => 1 + P * (1 - R2) / 0.05
        const nC2 = Math.ceil(1 + (P * (1 - R2)) / 0.05);
        // Criterion C3: Residual SD multiplicative upper margin <= 10% (sqrt(df / qchisq((1-conf)/2, df)) <= 1.10)
        const alphaHalf = (1 - conf) / 2;
        let dfC3 = 10;
        while (dfC3 < 5000 && Math.sqrt(dfC3 / chiSquareQuantile(alphaHalf, dfC3)) > 1.1) {
          dfC3++;
        }
        const nC3 = dfC3 + P + 1;
        // Criterion C4: Mean outcome / intercept precision margin <= 10% of |muY| (fallback 0.10 * sdY if |muY| small)
        const marginMean = Math.max(0.1 * Math.abs(muY), 0.05 * sdY);
        const residVar = sdY * sdY * (1 - R2);
        let nC4 = P + 3;
        while (
          nC4 < 500000 &&
          studentTQuantile(1 - alphaHalf, nC4 - P - 1) * Math.sqrt(residVar / nC4) > marginMean
        ) {
          nC4++;
        }

        const finalN = Math.max(nC1, nC2, nC3, nC4);
        return {
          power: conf,
          n1: finalN,
          totalN: finalN,
          effectSize: Number(R2.toFixed(4)),
          effectLabelEn: 'Anticipated R²',
          effectLabelZh: '预期决定系数 R²',
          extraMetrics: {
            crit1ShrinkageN: nC1,
            crit2OptimismN: nC2,
            crit3ResidualSdN: nC3,
            crit4InterceptMeanN: nC4,
            subjectsPerParameter: Number((finalN / P).toFixed(2)),
          },
        };
      }

      // Binary External Validation Cohort (Riley et al. 2021 Stat Med / 2024 BMJ pmvalsampsize)
      const phi = Math.min(0.95, Math.max(0.01, Number(params.prevalencePhi ?? 0.25)));
      const cStat = Math.min(0.98, Math.max(0.52, Number(params.anticipatedCStat ?? 0.78)));
      const wSlope = Math.max(0.04, Number(params.targetSlopeCiWidth ?? 0.2));
      const wC = Math.max(0.02, Number(params.targetCStatCiWidth ?? 0.1));

      // 1) O/E ratio CI width <= 0.20 (ln(O/E) half-width <= ln(1.10) ~ 0.10): SE(ln O/E) = sqrt((1 - phi)/(N * phi))
      const wOe = 0.2;
      const seLnOeTarget = wOe / (2 * zCrit);
      const nOe = Math.ceil((1 - phi) / (phi * seLnOeTarget * seLnOeTarget));

      // 2) Calibration slope CI width <= wSlope via logit-normal LP calibrated to (phi, cStat)
      const sigmaLp = Math.SQRT2 * normalQuantile(cStat);
      const expit = (x: number): number => (x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x)));
      let loA = -10;
      let hiA = 10;
      for (let it = 0; it < 32; it++) {
        const mid = 0.5 * (loA + hiA);
        const mP = gaussLegendreIntegrate((z) => expit(mid + sigmaLp * z) * normalPdf(z), -6, 6, 2);
        if (mP < phi) loA = mid;
        else hiA = mid;
      }
      const a0 = 0.5 * (loA + hiA);
      const i00 = gaussLegendreIntegrate(
        (z) => {
          const p = expit(a0 + sigmaLp * z);
          return p * (1 - p) * normalPdf(z);
        },
        -6,
        6,
        2
      );
      const i01 = gaussLegendreIntegrate(
        (z) => {
          const lp = a0 + sigmaLp * z;
          const p = expit(lp);
          return lp * p * (1 - p) * normalPdf(z);
        },
        -6,
        6,
        2
      );
      const i11 = gaussLegendreIntegrate(
        (z) => {
          const lp = a0 + sigmaLp * z;
          const p = expit(lp);
          return lp * lp * p * (1 - p) * normalPdf(z);
        },
        -6,
        6,
        2
      );
      const infoSlopePerSubject = Math.max(1e-6, i11 - (i01 * i01) / Math.max(1e-9, i00));
      const seSlopeTarget = wSlope / (2 * zCrit);
      const nSlope = Math.ceil(1 / (infoSlopePerSubject * seSlopeTarget * seSlopeTarget));

      // 3) C-statistic CI width <= wC (Hanley-McNeil / Newcombe variance)
      const q1 = cStat / (2 - cStat);
      const q2 = (2 * cStat * cStat) / (1 + cStat);
      const seCTarget = wC / (2 * zCrit);
      let nC = 40;
      while (nC < 500000) {
        const nEv = nC * phi;
        const nNon = nC * (1 - phi);
        const varC =
          (cStat * (1 - cStat) + (nEv - 1) * (q1 - cStat * cStat) + (nNon - 1) * (q2 - cStat * cStat)) /
          Math.max(1, nEv * nNon);
        if (Math.sqrt(Math.max(0, varC)) <= seCTarget) break;
        nC++;
      }

      const finalN = Math.max(nOe, nSlope, nC);
      return {
        power: conf,
        n1: finalN,
        totalN: finalN,
        effectSize: Number(cStat.toFixed(4)),
        effectLabelEn: 'Validation C-Statistic',
        effectLabelZh: '验证集 C 统计量',
        extraMetrics: {
          critOeRatioN: nOe,
          critCalibrationSlopeN: nSlope,
          critCStatisticN: nC,
          expectedValidationEvents: Math.ceil(finalN * phi),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const stage = String(p.modelStage ?? 'binary_development');
      if (lang === 'zh') {
        if (stage === 'binary_development') {
          return `依据 TRIPOD+AI 与 Riley et al. (2019 Stat Med / 2020 BMJ, pmsampsize) 二分类多变量临床预测模型最低样本量三项准则（取代传统 10 EPV 经验法则），在候选预测参数自由度 P = ${p.candidateParamsP}、结局发生率 φ = ${p.prevalencePhi}、预期 Cox-Snell R²_CS = ${row.effectSize}（最大理论上限 R²_max = ${m.maxCoxSnellR2}）条件下：准则 1（控制过拟合收缩因子 S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 2（控制 Nagelkerke R² 乐观偏倚 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 3（总体风险截距 ±0.05 精度）需 ${m.crit3RiskPrecisionN} 例；取最大值后最低需开发样本 N = ${row.totalN} 例（预期结局事件 ${m.expectedEvents} 例，对应 EPP = ${m.eventsPerParameterEPP} 事件/参数，显著高于粗糙 10 EPV 估计的 ${m.naive10EpvN} 例）。`;
        }
        if (stage === 'survival_development') {
          return `依据 Riley et al. (2020 BMJ, pmsampsize type="s") 生存时间预后模型最低样本量准则，针对 P = ${p.candidateParamsP} 个候选参数、事件发生率 ${p.eventRatePerTime}/单位时间、平均随访 ${p.meanFollowUpTime}、预期 Cox-Snell R²_CS = ${row.effectSize}：准则 1（S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 2（乐观偏倚 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 3（t* = ${p.horizonTimepoint} 累积发病率精度）需 ${m.crit3CumIncPrecisionN} 例；取最大值后共需最低样本 N = ${row.totalN} 例（预期终点事件 ${m.expectedEvents} 例，EPP = ${m.eventsPerParameterEPP}）。`;
        }
        if (stage === 'continuous_development') {
          return `依据 Riley et al. (2019 Stat Med Part I, pmsampsize type="c") 连续结局多变量预测模型四项准则（候选参数 P = ${p.candidateParamsP}，预期 R² = ${row.effectSize}，总体均值 ${p.outcomeMeanIntercept}，SD = ${p.outcomeSdY}）：准则 C1（收缩因子 S ≥ ${p.shrinkageTarget}）需 ${m.crit1ShrinkageN} 例，准则 C2（表观与调整 R² 差值 ≤ 0.05）需 ${m.crit2OptimismN} 例，准则 C3（残差标准差误差 ≤ 10%）需 ${m.crit3ResidualSdN} 例，准则 C4（总体均值截距精度）需 ${m.crit4InterceptMeanN} 例；综合最低样本量为 N = ${row.totalN} 例（每参数 ${m.subjectsPerParameter} 例受试者）。`;
        }
        return `依据 Riley et al. (2021 Stat Med / 2024 BMJ, pmvalsampsize) 临床预测模型外部验证队列精确样本量框架（结局发生率 φ = ${p.prevalencePhi}，预期 C 统计量 = ${row.effectSize}）：O/E 校准比精度需 ${m.critOeRatioN} 例，校准斜率 95% CI 宽度 ≤ ${p.targetSlopeCiWidth} 需 ${m.critCalibrationSlopeN} 例，C 统计量 95% CI 宽度 ≤ ${p.targetCStatCiWidth} 需 ${m.critCStatisticN} 例；综合外部验证最低样本量为 N = ${row.totalN} 例（预期验证集结局事件 ≥ ${m.expectedValidationEvents} 例）。`;
      }
      if (stage === 'binary_development') {
        return `Following TRIPOD+AI and Riley et al. (2019 Stat Med / 2020 BMJ, pmsampsize) for developing a multivariable binary prediction model with P = ${p.candidateParamsP} candidate parameters, outcome prevalence φ = ${p.prevalencePhi}, and anticipated Cox-Snell R²_CS = ${row.effectSize} (max R²_CS = ${m.maxCoxSnellR2}): Criterion 1 (global shrinkage S ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, Criterion 2 (Nagelkerke R² optimism ≤ 0.05) requires ${m.crit2OptimismN}, and Criterion 3 (overall risk ±0.05 precision) requires ${m.crit3RiskPrecisionN}, yielding a minimum development sample size of N = ${row.totalN} (~${m.expectedEvents} events; EPP = ${m.eventsPerParameterEPP}, vs. ${m.naive10EpvN} under the 10-EPV rule).`;
      }
      if (stage === 'survival_development') {
        return `Following Riley et al. (2020 BMJ, pmsampsize type="s") for a time-to-event prognostic model with P = ${p.candidateParamsP} parameters, event rate ${p.eventRatePerTime}, mean follow-up ${p.meanFollowUpTime}, and anticipated Cox-Snell R²_CS = ${row.effectSize}: Criterion 1 (S ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, Criterion 2 requires ${m.crit2OptimismN}, and Criterion 3 (milestone t* = ${p.horizonTimepoint} risk precision) requires ${m.crit3CumIncPrecisionN}, yielding minimum N = ${row.totalN} (~${m.expectedEvents} events, EPP = ${m.eventsPerParameterEPP}).`;
      }
      if (stage === 'continuous_development') {
        return `Following Riley et al. (2019 Stat Med Part I, pmsampsize type="c") for a continuous-outcome multivariable prediction model (P = ${p.candidateParamsP}, R² = ${row.effectSize}, mean = ${p.outcomeMeanIntercept}, SD = ${p.outcomeSdY}): Criterion C1 (shrinkage ≥ ${p.shrinkageTarget}) requires ${m.crit1ShrinkageN}, C2 (R² optimism ≤ 0.05) requires ${m.crit2OptimismN}, C3 (residual SD ±10% precision) requires ${m.crit3ResidualSdN}, and C4 (mean precision) requires ${m.crit4InterceptMeanN}, yielding minimum N = ${row.totalN} (${m.subjectsPerParameter} subjects/parameter).`;
      }
      return `Following Riley et al. (2021 Stat Med / 2024 BMJ, pmvalsampsize) for external validation of a binary prediction model (prevalence φ = ${p.prevalencePhi}, anticipated C-statistic = ${row.effectSize}): precise O/E estimation requires ${m.critOeRatioN}, calibration slope 95% CI width ≤ ${p.targetSlopeCiWidth} requires ${m.critCalibrationSlopeN}, and C-statistic 95% CI width ≤ ${p.targetCStatCiWidth} requires ${m.critCStatisticN}, yielding a minimum validation cohort of N = ${row.totalN} (≥ ${m.expectedValidationEvents} events).`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const stage = String(p.modelStage ?? 'binary_development');
      if (stage === 'binary_development') {
        return `# R / CRAN Verification: Riley Multivariable Binary Prediction Model (pmsampsize)
# install.packages("pmsampsize")
P <- ${p.candidateParamsP}; phi <- ${p.prevalencePhi}; r2_cs <- ${row.effectSize}; S <- ${p.shrinkageTarget}
r2_max <- 1 - exp(2 * (phi * log(phi) + (1 - phi) * log(1 - phi)))
n_c1 <- ceiling(P / ((S - 1) * log(1 - r2_cs / S)))
s_c2 <- r2_cs / (r2_cs + 0.05 * r2_max)
n_c2 <- ceiling(P / ((s_c2 - 1) * log(1 - r2_cs / s_c2)))
n_c3 <- ceiling((qnorm(1 - (1 - ${p.confidenceLevel}) / 2) / 0.05)^2 * phi * (1 - phi))
cat(sprintf("Riley Binary CPM: C1=%d, C2=%d, C3=%d -> Final N = %d\\n", n_c1, n_c2, n_c3, max(n_c1, n_c2, n_c3)))
# Cross-check: pmsampsize::pmsampsize(type = "b", csrsquared = r2_cs, parameters = P, prevalence = phi, shrinkage = S)`;
      }
      if (stage === 'continuous_development') {
        return `# R / CRAN Verification: Riley Continuous Prediction Model (pmsampsize)
# pmsampsize::pmsampsize(type = "c", rsquared = ${row.effectSize}, parameters = ${p.candidateParamsP}, intercept = ${p.outcomeMeanIntercept}, sd = ${p.outcomeSdY}, shrinkage = ${p.shrinkageTarget})
cat("Minimum Continuous CPM Sample Size N =", ${row.totalN}, "\\n")`;
      }
      if (stage === 'survival_development') {
        return `# R / CRAN Verification: Riley Survival Prediction Model (pmsampsize)
# pmsampsize::pmsampsize(type = "s", csrsquared = ${row.effectSize}, parameters = ${p.candidateParamsP}, rate = ${p.eventRatePerTime}, timepoint = ${p.horizonTimepoint}, meanfup = ${p.meanFollowUpTime}, shrinkage = ${p.shrinkageTarget})
cat("Minimum Survival CPM Sample Size N =", ${row.totalN}, "\\n")`;
      }
      return `# R / CRAN Verification: Riley External Validation Sample Size (pmvalsampsize)
# pmvalsampsize::pmvalsampsize(type = "b", prevalence = ${p.prevalencePhi}, cstatistic = ${row.effectSize}, lpnormal = c(0, sqrt(2)*qnorm(${row.effectSize})))
cat("Minimum External Validation Sample Size N =", ${row.totalN}, "\\n")`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const stage = String(p.modelStage ?? 'binary_development');
      if (stage === 'binary_development') {
        return `# Python (SciPy) Verification: Riley Binary Prediction Model Criteria 1-3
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
      }
      return `# Python Verification Summary: Riley Prediction Model (${stage})
print("Required Minimum Sample Size N =", ${row.totalN})`;
    },
    references: [
      {
        authors: 'Riley RD, Ensor J, Snell KIE, Harrell FE Jr, Martin GP, Reitsma JB, Moons KGM, Collins GS, van Smeden M',
        year: 2020,
        title: 'Calculating the sample size required for developing a clinical prediction model',
        journal: 'BMJ 368:m441',
      },
      {
        authors: 'Riley RD, Snell KIE, Ensor J, Burke DL, Harrell FE Jr, Moons KGM, Collins GS',
        year: 2019,
        title: 'Minimum sample size for developing a multivariable prediction model: PART I (continuous) & PART II (binary and time-to-event outcomes)',
        journal: 'Statistics in Medicine 38(7):1262-1296',
      },
      {
        authors: 'Riley RD, Snell KIE, Archer L, Ensor J, Debray TPA, Stevens RJ, Whittle R, Collins GS',
        year: 2024,
        title: 'Evaluation of clinical prediction models (part 3): calculating the sample size required for an external validation study',
        journal: 'BMJ 384:e074821',
      },
    ],
  },

  // 2. Simon's Two-Stage Phase II Single-Arm Trial (Simon 1989 Optimal / Minimax & Jung 2004 Admissible)
  {
    id: 'simon-two-stage-phase2',
    categoryId: 'domain-adaptive-bayesian',
    nameEn: "Simon's Two-Stage Phase II Single-Arm Design (Exact Optimal, Minimax & Admissible)",
    nameZh: 'Simon 两阶段 II 期单臂肿瘤临床试验精确设计（Optimal 最优 / Minimax 极小化最大样本 / Admissible）',
    summaryEn:
      'Exact discrete binomial enumeration for Phase II single-arm futility-stopping trials (Simon 1989 Controlled Clinical Trials; Jung et al. 2004), returning exact Stage-1 futility threshold r₁/n₁, final threshold r/n, expected sample size under H₀ EN(p₀), and early-stopping probability PET(p₀).',
    summaryZh:
      '精确枚举二项分布求解肿瘤与罕见病 II 期单臂两阶段无效早停设计（对标 Simon 1989 Table 1-2 / CRAN clinfun::ph2simon 与 Jung 2004 Admissible 折衷准则）：输出第一阶段早停界值 r₁/n₁、总判效界值 r/n、无效假设下期望样本量 EN(p₀) 及早期终止概率 PET(p₀)。',
    formulaLatex:
      'R(p) = \\sum_{x_1=r_1+1}^{n_1} \\binom{n_1}{x_1}p^{x_1}(1-p)^{n_1-x_1} P\\!\\left(X_2 \\ge r + 1 - x_1\\right), \\quad \\operatorname{EN}(p_0) = n_1 + \\big(1 - P_0(X_1 \\le r_1)\\big)(n - n_1)',
    supportedTargets: ['sample_size', 'power'],
    minN1: 5,
    parameters: [
      {
        key: 'designCriterion',
        labelEn: 'Two-Stage Optimization Criterion',
        labelZh: '两阶段设计最优化准则',
        hintEn: 'Optimal minimizes EN(p₀); Minimax minimizes max N; Admissible balances 0.5·N + 0.5·EN(p₀)',
        hintZh: 'Optimal 最小化无效药物期望受试者数 EN(p₀)；Minimax 最小化最大总样本量 N；Admissible 兼顾两者折衷',
        type: 'select',
        defaultValue: 'optimal',
        options: [
          {
            value: 'optimal',
            labelEn: 'Simon Optimal Design — Minimize Expected Sample Size EN(p₀) under Null',
            labelZh: 'Simon Optimal 最优设计 — 最小化无效假设下期望样本量 EN(p₀)',
          },
          {
            value: 'minimax',
            labelEn: 'Simon Minimax Design — Minimize Maximum Total Sample Size N',
            labelZh: 'Simon Minimax 设计 — 最小化最大总入组样本量 N',
          },
          {
            value: 'admissible',
            labelEn: 'Jung (2004) Admissible Balanced Design (q = 0.5 Compromise)',
            labelZh: 'Jung (2004) Admissible 容许均衡折衷设计 (q = 0.5)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90 typical for Phase II oncology trials',
        hintZh: 'II 期探索性肿瘤试验常用 0.80 或 0.90（支持网格输入）',
        type: 'number',
        defaultValue: 0.8,
        min: 0.5,
        max: 0.99,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'One-Sided Type-I Error Alpha (α)',
        labelZh: '单侧显著性检验水准 (α)',
        hintEn: '0.05 or 0.10 standard one-sided Phase II Type-I error',
        hintZh: 'II 期单臂试验常取单侧 α = 0.05 或 0.10',
        type: 'number',
        defaultValue: 0.05,
        min: 0.005,
        max: 0.25,
        step: 0.025,
        allowGrid: true,
      },
      {
        key: 'p0Unacceptable',
        labelEn: 'Unacceptable Null Response Rate (p₀)',
        labelZh: '不可接受的历史无效客观缓解率 (p₀)',
        hintEn: 'Response rate below which therapy is uninteresting (e.g. 0.10 or 0.20)',
        hintZh: '若真实缓解率 ≤ p₀ 则认为药物无开发价值（如 0.10 或 0.20）',
        type: 'number',
        defaultValue: 0.1,
        min: 0.01,
        max: 0.9,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'p1Desirable',
        labelEn: 'Target Desirable Response Rate (p₁ > p₀)',
        labelZh: '目标预期有效客观缓解率 (p₁ > p₀)',
        hintEn: 'Clinically promising response rate warranting Phase III (e.g. 0.30 or 0.40)',
        hintZh: '具有临床进一步开发价值的目标缓解率（如 0.30 或 0.40；支持网格输入）',
        type: 'number',
        defaultValue: 0.3,
        min: 0.05,
        max: 0.98,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Fixed Maximum Total Sample Size (N, for Power Mode)',
        labelZh: '固定两阶段最大总样本量（N，求解把握度模式）',
        hintEn: 'Total Stage 1 + Stage 2 sample size N when solving for maximum achievable 2-stage power',
        hintZh: '反向评估把握度时的两阶段最大总样本量 N',
        type: 'number',
        defaultValue: 29,
        min: 5,
        max: 260,
        step: 1,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Non-Evaluable Subject Rate',
        labelZh: '疗效不可评估受试者预留比例',
        hintEn: '0 to 0.30',
        hintZh: '预留不可评估脱落比例（0 ~ 0.30）',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.4,
        step: 0.05,
      },
    ],
    evaluatePower: (maxTotalN, params) => {
      const p0 = Number(params.p0Unacceptable ?? 0.1);
      const p1 = Math.max(p0 + 0.03, Number(params.p1Desirable ?? 0.3));
      const alpha = Number(params.alpha ?? 0.05);
      const crit = String(params.designCriterion ?? 'optimal') as
        | 'optimal'
        | 'minimax'
        | 'admissible';
      const sol = enumerateSimonTwoStage(p0, p1, alpha, 0.8, crit, maxTotalN);
      return {
        power: sol.powerActual,
        n1: sol.n1,
        n2: sol.n - sol.n1,
        totalN: sol.n,
        effectSize: Number((p1 - p0).toFixed(4)),
        effectLabelEn: 'Response Gain (p₁ - p₀)',
        effectLabelZh: '缓解率提升 (p₁ - p₀)',
        extraMetrics: {
          stage1FutilityRule: `Stop if <= ${sol.r1} / ${sol.n1}`,
          finalEfficacyRule: `>= ${sol.r + 1} / ${sol.n} (r = ${sol.r})`,
          expectedN_H0: Number(sol.en0.toFixed(2)),
          pet_H0: Number(sol.pet0.toFixed(4)),
          actualAlpha: Number(sol.alphaActual.toFixed(4)),
        },
      };
    },
    directSampleSize: (params) => {
      const p0 = Number(params.p0Unacceptable ?? 0.1);
      const p1 = Math.max(p0 + 0.03, Number(params.p1Desirable ?? 0.3));
      const alpha = Number(params.alpha ?? 0.05);
      const targetPower = Number(params.power ?? 0.8);
      const crit = String(params.designCriterion ?? 'optimal') as
        | 'optimal'
        | 'minimax'
        | 'admissible';
      const sol = enumerateSimonTwoStage(p0, p1, alpha, targetPower, crit);
      return {
        power: sol.powerActual,
        n1: sol.n1,
        n2: sol.n - sol.n1,
        totalN: sol.n,
        effectSize: Number((p1 - p0).toFixed(4)),
        effectLabelEn: 'Response Gain (p₁ - p₀)',
        effectLabelZh: '缓解率提升 (p₁ - p₀)',
        extraMetrics: {
          stage1BoundaryR1: sol.r1,
          finalBoundaryR: sol.r,
          stage1FutilityRule: `Stop if <= ${sol.r1} / ${sol.n1}`,
          finalEfficacyRule: `>= ${sol.r + 1} / ${sol.n} (r = ${sol.r})`,
          expectedN_H0: Number(sol.en0.toFixed(2)),
          pet_H0: Number(sol.pet0.toFixed(4)),
          actualAlpha: Number(sol.alphaActual.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const critLabel = String(p.designCriterion ?? 'optimal').toUpperCase();
      if (lang === 'zh') {
        return `依据 Simon (1989) 两阶段 II 期单臂精确二项设计（${critLabel} 准则），检验无效缓解率 H₀: p ≤ ${p.p0Unacceptable} 对比目标缓解率 H₁: p ≥ ${p.p1Desirable}（单侧 α = ${row.alpha}，实际 I 类错误 ${m.actualAlpha}）：第一阶段入组 n₁ = ${row.n1} 例，若客观缓解例数 ≤ r₁ = ${m.stage1BoundaryR1 ?? String(m.stage1FutilityRule)} 则因无效提前终止试验（H₀ 下早停概率 PET = ${m.pet_H0}）；否则第二阶段继续入组 n₂ = ${row.n2} 例至最大总样本量 N = ${row.totalN} 例，若累计缓解例数 ≥ ${(Number(m.finalBoundaryR ?? 0) + 1)} 例（> r = ${m.finalBoundaryR}）则判定达到主要疗效终点，实际把握度为 ${(row.achievedPower * 100).toFixed(2)}%，无效假设下期望受试者数 EN(p₀) = ${m.expectedN_H0} 例。`;
      }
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
    references: [
      {
        authors: 'Simon R',
        year: 1989,
        title: 'Optimal two-stage designs for phase II clinical trials',
        journal: 'Controlled Clinical Trials 10(1):1-10',
      },
      {
        authors: 'Jung SH, Lee T, Kim K, George SL',
        year: 2004,
        title: 'Admissible two-stage designs for phase II cancer clinical trials',
        journal: 'Statistics in Medicine 23(4):561-569',
      },
    ],
  },

  // 3. Ordered Categorical Proportional-Odds Logistic Model (Whitehead 1993 / Hmisc::posamsize)
  {
    id: 'ordinal-proportional-odds',
    categoryId: 'domain-proportions',
    nameEn: 'Ordered Categorical Proportional-Odds Logistic Model (Whitehead 1993 · mRS / WHO Scale)',
    nameZh: '有序多分类比例优势比（Proportional-Odds）临床量表样本量（Whitehead 1993 · 卒中 mRS / WHO 量表）',
    summaryEn:
      'Sample size and power for ordered categorical clinical scales (e.g., 6/7-level stroke Modified Rankin Scale, WHO ordinal recovery scale, pain Likert scores) under the proportional-odds cumulative logit / tied Wilcoxon-Mann-Whitney score test (Whitehead 1993; CRAN Hmisc::posamsize).',
    summaryZh:
      '针对脑卒中改良 Rankin 量表（mRS 0-6 级）、重症临床转归有序量表、疼痛分级等有序分类终点：按 Whitehead (1993, Statistics in Medicine; CRAN Hmisc::posamsize) 累积 Logit 比例优势比（Common OR）得分检验与结校正效率因子 (1 - ∑p̄_j³) 计算精确样本量（支持优效/差异与非劣效）。',
    formulaLatex:
      'V = \\frac{n_1 n_2}{3(n_1 + n_2)}\\left(1 - \\sum_{j=1}^K \\bar{p}_j^3\\right), \\quad Z = |\\ln(\\text{OR}) - \\ln(\\text{OR}_0)|\\sqrt{V}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'commonOddsRatio',
    effectSearchBounds: () => [1.05, 15.0],
    minN1: 6,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'Hypothesis Framework',
        labelZh: '假设检验类型',
        hintEn: 'Two-sided inequality (OR ≠ 1) or one-sided ordinal non-inferiority (OR > OR_NI)',
        hintZh: '常规比例优势比差异检验（OR ≠ 1）或有序终点单侧非劣效检验（OR > OR_NI）',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Inequality / Shift Superiority (H₀: OR = 1)', labelZh: '有序分布偏移优效/差异检验 (H₀: OR = 1)' },
          { value: 'non_inferiority', labelEn: 'Ordinal Non-Inferiority (H₀: OR ≤ OR_NI)', labelZh: '有序量表非劣效检验 (H₀: OR ≤ OR_NI)' },
        ],
      },
      {
        key: 'ordinalProfile',
        labelEn: 'Control Arm Reference Category Distribution',
        labelZh: '对照组有序类别先验概率分布特征',
        hintEn: 'Standard clinical scale reference profile or uniform K-category scale',
        hintZh: '经典临床量表对照组分布或 K 分类近似均匀分布（决定结损耗因子 1 - ∑p̄³）',
        type: 'select',
        defaultValue: 'mrs_stroke_6cat',
        options: [
          {
            value: 'mrs_stroke_6cat',
            labelEn: 'Acute Stroke Modified Rankin Scale (6-Level mRS 0–5+6: 9%, 14%, 16%, 17%, 21%, 23%)',
            labelZh: '急性缺血性卒中 mRS 6 级分布 (0-5/6: 9%, 14%, 16%, 17%, 21%, 23%)',
          },
          {
            value: 'who_clinical_5cat',
            labelEn: 'Respiratory / Infectious 5-Category Clinical Status (20%, 30%, 25%, 15%, 10%)',
            labelZh: '感染/呼吸重症 5 级临床转归量表 (20%, 30%, 25%, 15%, 10%)',
          },
          {
            value: 'whitehead_4cat',
            labelEn: 'Whitehead (1993) Table I 4-Category Skewed Scale (10%, 20%, 30%, 40%)',
            labelZh: 'Whitehead (1993) Table I 经典 4 级偏态量表 (10%, 20%, 30%, 40%)',
          },
          {
            value: 'uniform_k_cat',
            labelEn: 'Balanced Equal-Probability K-Category Scale (p_j = 1/K)',
            labelZh: '等概率均衡 K 级有序量表 (p_j = 1/K，自定义级数 K)',
          },
        ],
      },
      {
        key: 'numCategoriesK',
        labelEn: 'Number of Ordered Categories (K)',
        labelZh: '有序分类总等级数 (K)',
        hintEn: 'Number of ordered levels when using Uniform K-Category profile (e.g. K = 3, 5, 7)',
        hintZh: '等概率模式下有序量表的总等级数（K 越大越接近连续无结秩和检验）',
        type: 'number',
        defaultValue: 5,
        min: 3,
        max: 15,
        step: 1,
        allowGrid: true,
        visibleWhen: (v) => String(v.ordinalProfile ?? 'mrs_stroke_6cat') === 'uniform_k_cat',
      },
      {
        key: 'power',
        labelEn: 'Target Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90 (supports multi-grid e.g. 0.80, 0.90)',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.05 two-sided for inequality; 0.025 one-sided for non-inferiority',
        hintZh: '双侧差异检验常取 0.05；单侧非劣效常取 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'commonOddsRatio',
        labelEn: 'Expected Common Proportional Odds Ratio (OR > 1 Favorable Shift)',
        labelZh: '预期共同比例优势比（Common OR > 1 代表向更佳等级偏移）',
        hintEn: 'e.g. OR = 1.50 or 1.65 in stroke thrombectomy/thrombolysis mRS shift trials; 1.0 for NI under equal effect',
        hintZh: '如卒中 mRS 序贯偏移试验常取 OR = 1.45~1.75；非劣效设计等疗效假设可填 1.0',
        type: 'number',
        defaultValue: 1.6,
        min: 0.5,
        max: 20,
        step: 0.1,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'niMarginOr',
        labelEn: 'Non-Inferiority Margin Odds Ratio (OR_NI < 1)',
        labelZh: '有序非劣效界值优势比 (OR_NI < 1)',
        hintEn: 'Lowest acceptable common OR (e.g. 0.75 or 0.80)',
        hintZh: '临床可接受的最低比例优势比下界（如 0.75 或 0.80）',
        type: 'number',
        defaultValue: 0.75,
        min: 0.2,
        max: 0.98,
        step: 0.05,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') === 'non_inferiority',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (k = n₂ / n₁)',
        labelZh: '样本分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for 1:1 randomization',
        hintZh: '1.0 为 1:1 随机分组',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.1,
      },
      {
        key: 'n1',
        labelEn: 'Control Group Sample Size (n₁)',
        labelZh: '对照组样本量 (n₁)',
        hintEn: 'Control arm subjects when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出 OR 时的对照组样本数',
        type: 'number',
        defaultValue: 220,
        min: 6,
        max: 50000,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Expected Dropout / Missing Follow-Up Rate',
        labelZh: '预期失访/脱落率',
        hintEn: '0 to 0.50',
        hintZh: '0 ~ 0.50',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const n1 = Math.max(6, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(6, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const hyp = String(params.hypothesis ?? 'inequality');
      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const orTrue = Math.max(0.05, Number(params.commonOddsRatio ?? 1.6));

      const profile = String(params.ordinalProfile ?? 'mrs_stroke_6cat');
      let p1Vec: number[];
      if (profile === 'mrs_stroke_6cat') {
        p1Vec = [0.09, 0.14, 0.16, 0.17, 0.21, 0.23];
      } else if (profile === 'who_clinical_5cat') {
        p1Vec = [0.2, 0.3, 0.25, 0.15, 0.1];
      } else if (profile === 'whitehead_4cat') {
        p1Vec = [0.1, 0.2, 0.3, 0.4];
      } else {
        const K = Math.max(3, Math.min(15, Math.round(Number(params.numCategoriesK ?? 5))));
        p1Vec = new Array(K).fill(1 / K);
      }

      // Compute shifted Group 2 probabilities under proportional odds OR
      const p2Vec: number[] = [];
      let cum1Prev = 0;
      let cum2Prev = 0;
      for (let j = 0; j < p1Vec.length; j++) {
        if (j === p1Vec.length - 1) {
          p2Vec.push(Math.max(0, 1 - cum2Prev));
        } else {
          const cum1 = Math.min(0.999999, cum1Prev + p1Vec[j]);
          const cum2 = (orTrue * cum1) / (1 - cum1 + orTrue * cum1);
          p2Vec.push(Math.max(0, cum2 - cum2Prev));
          cum1Prev = cum1;
          cum2Prev = cum2;
        }
      }

      const w1 = n1 / totalN;
      const w2 = n2 / totalN;
      let sumBarP3 = 0;
      for (let j = 0; j < p1Vec.length; j++) {
        const pBar = w1 * p1Vec[j] + w2 * p2Vec[j];
        sumBarP3 += pBar * pBar * pBar;
      }
      const efficiencyFactor = Math.max(0.05, 1 - sumBarP3);
      const fisherV = ((n1 * n2) / (3 * totalN)) * efficiencyFactor;

      let pwr: number;
      if (hyp === 'non_inferiority') {
        const orNi = Math.min(0.99, Math.max(0.1, Number(params.niMarginOr ?? 0.75)));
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
        effectLabelEn: 'Common Odds Ratio',
        effectLabelZh: '共同优势比 OR',
        extraMetrics: {
          categoriesK: p1Vec.length,
          ordinalEfficiencyFactor: Number(efficiencyFactor.toFixed(4)),
          relativeSavingsVsDichotomyPct: Number(
            (Math.max(0, (efficiencyFactor - 0.75) / efficiencyFactor) * 100).toFixed(1)
          ),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      if (lang === 'zh') {
        return `依据有序多分类比例优势比（Proportional-Odds）累积 Logit 模型（Whitehead 1993, Statistics in Medicine; CRAN Hmisc::posamsize），针对 K = ${m.categoriesK} 级有序临床量表（边缘结效率因子 1 - ∑p̄³ = ${m.ordinalEfficiencyFactor}，较生硬二分类截断约节省 ${m.relativeSavingsVsDichotomyPct}% 样本量），在预期共同比例优势比 OR = ${row.effectSize}${isNi ? `、非劣效界值 OR_NI = ${p.niMarginOr}（单侧 α = ${row.alpha}）` : `（双侧 α = ${row.alpha}）`}下，配置对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例）可达到 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。`;
      }
      return `Using Whitehead's (1993, Statistics in Medicine; CRAN Hmisc::posamsize) proportional-odds ordinal logistic model across K = ${m.categoriesK} ordered outcome categories (ordinal tie-efficiency factor 1 − ∑p̄³ = ${m.ordinalEfficiencyFactor}, ~${m.relativeSavingsVsDichotomyPct}% sample-size savings relative to binary dichotomization) with common odds ratio OR = ${row.effectSize}${isNi ? ` against non-inferiority margin OR_NI = ${p.niMarginOr} at one-sided α = ${row.alpha}` : ` at two-sided α = ${row.alpha}`}, enrolling n₁ = ${row.n1} control and n₂ = ${row.n2} treatment subjects (Total N = ${row.totalN}) achieves ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      return `# R / CRAN Verification: Proportional-Odds Ordinal Sample Size (Whitehead 1993 / Hmisc::popower)
n1 <- ${row.n1}; n2 <- ${row.n2}; N <- n1 + n2
eff_factor <- ${m.ordinalEfficiencyFactor} # 1 - sum(p_bar^3)
V <- (n1 * n2 / (3 * N)) * eff_factor
theta_diff <- ${isNi ? `log(${row.effectSize}) - log(${p.niMarginOr})` : `abs(log(${row.effectSize}))`}
z_crit <- qnorm(1 - ${isNi ? row.alpha : `${row.alpha} / 2`})
pwr <- ${isNi ? 'pnorm(theta_diff * sqrt(V) - z_crit)' : '1 - pnorm(z_crit - theta_diff * sqrt(V)) + pnorm(-z_crit - theta_diff * sqrt(V))'}
cat(sprintf("Whitehead Proportional-Odds Power (n1=%d, n2=%d): %.5f\\n", n1, n2, pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      return `# Python (SciPy) Verification: Whitehead (1993) Ordinal Proportional-Odds Power
import numpy as np
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
V = (n1 * n2 / (3.0 * (n1 + n2))) * ${m.ordinalEfficiencyFactor}
theta_diff = ${isNi ? `np.log(${row.effectSize}) - np.log(${p.niMarginOr})` : `abs(np.log(${row.effectSize}))`}
z_crit = norm.ppf(1.0 - ${isNi ? row.alpha : `${row.alpha} / 2.0`})
pwr = ${isNi ? 'norm.cdf(theta_diff * np.sqrt(V) - z_crit)' : '1.0 - norm.cdf(z_crit - theta_diff * np.sqrt(V)) + norm.cdf(-z_crit - theta_diff * np.sqrt(V))'}
print(f"Achieved Ordinal Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Whitehead J',
        year: 1993,
        title: 'Sample size calculations for ordered categorical data',
        journal: 'Statistics in Medicine 12(24):2257-2271',
      },
      {
        authors: 'Zhao YD, Rahardja D, Qu Y',
        year: 2008,
        title: 'Sample size calculation for the Wilcoxon-Mann-Whitney test adjusting for ties',
        journal: 'Statistics in Medicine 27(3):462-468',
      },
    ],
  },

  // 4. Competing Risks Subdistribution Hazard Regression (Fine-Gray sHR, Latouche et al. 2004)
  {
    id: 'competing-risks-fine-gray',
    categoryId: 'domain-survival-rates',
    nameEn: 'Competing Risks Fine-Gray Subdistribution Hazard Model (Latouche et al. 2004)',
    nameZh: '竞争风险 Fine-Gray 亚分布风险比（sHR）样本量设计（Latouche et al. 2004）',
    summaryEn:
      'Sample size, power, and required Cause-1 primary events for proportional subdistribution hazards regression (Fine & Gray 1999; Latouche, Porcher & Chevret 2004 Statistics in Medicine) in the presence of competing mortality/relapse events, administrative censoring, and covariate collinearity.',
    summaryZh:
      '面向造血干细胞移植（复发 vs 移植相关死亡）、心肾血管疾病（心血管死亡 vs 非心血管死亡）等存在竞争风险事件的研究：按 Fine & Gray (1999) 与 Latouche, Porcher & Chevret (2004, Statistics in Medicine) 亚分布风险比（sHR）模型计算所需主事件数与总入组样本量。',
    formulaLatex:
      'E_1 = \\frac{(z_{1-\\alpha/2} + z_{1-\\beta})^2 (1 + k)^2}{k [\\ln(\\text{sHR})]^2 (1 - R_{\\text{cov}}^2)}, \\quad \\text{CIF}_{1,\\text{trt}}(\\tau) = 1 - \\big(1 - \\text{CIF}_{1,\\text{ctrl}}(\\tau)\\big)^{\\text{sHR}}, \\quad N = \\left\\lceil \\frac{E_1}{\\bar{\\psi}_1} \\right\\rceil',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'subdistHazardRatio',
    effectSearchBounds: (p) =>
      Number(p.subdistHazardRatio ?? 0.65) <= 1 ? [0.1, 0.98] : [1.02, 8.0],
    minN1: 10,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error Alpha (α)',
        labelZh: '双侧显著性水准 (α)',
        hintEn: '0.05 standard',
        hintZh: '常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'subdistHazardRatio',
        labelEn: 'Target Fine-Gray Subdistribution Hazard Ratio (sHR)',
        labelZh: '目标 Fine-Gray 亚分布风险比 (sHR)',
        hintEn: 'e.g. 0.65 (35% subdistribution hazard reduction for Cause 1; supports grid "0.60, 0.65, 0.70")',
        hintZh: '主事件亚分布风险比（如 0.65 或 0.50；支持网格输入）',
        type: 'number',
        defaultValue: 0.65,
        min: 0.1,
        max: 10,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'cif1Control',
        labelEn: 'Control Arm Cause-1 Cumulative Incidence at Horizon (CIF₁,ctrl)',
        labelZh: '对照组随访期末主要事件（原因 1）累积发生率 (CIF₁,ctrl)',
        hintEn: 'Observed cumulative incidence of Cause-1 primary event in control arm (e.g. 0.30)',
        hintZh: '对照组在随访期末原因 1 主事件的累积发生率（如 0.30 = 30%，非净 Kaplan-Meier 率）',
        type: 'number',
        defaultValue: 0.3,
        min: 0.01,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'cif2Competing',
        labelEn: 'Control Arm Competing-Event Cumulative Incidence (CIF₂,comp)',
        labelZh: '对照组竞争风险事件（原因 2）累积发生率 (CIF₂,comp)',
        hintEn: 'Cumulative incidence of competing event (CIF₁ + CIF₂ must be < 1.0)',
        hintZh: '竞争事件（如非目标死因）的累积发生率（CIF₁ + CIF₂ < 1）',
        type: 'number',
        defaultValue: 0.2,
        min: 0,
        max: 0.9,
        step: 0.05,
      },
      {
        key: 'adminCensoringLoss',
        labelEn: 'Early Censoring Attenuation Fraction Before Horizon (c_cens)',
        labelZh: '随访期满前行政删失折减比例 (c_cens)',
        hintEn: '0 if all uncensored subjects reach horizon τ; e.g. 0.15 if staggered accrual censors 15% of potential Cause-1 events',
        hintZh: '0 表示所有未发生事件者均随访至期末 τ；若交错入组导致部分主事件被早期行政删失可设 0.10~0.20',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.7,
        step: 0.05,
      },
      {
        key: 'r2Covariates',
        labelEn: 'Multivariable Covariate Collinearity with Exposure (R²_cov)',
        labelZh: '暴露变量与模型其他协变量的多重决定系数 (R²_cov)',
        hintEn: '0 for randomized trial; 0.10–0.30 for observational Fine-Gray regression (Latouche / Hsieh VIF)',
        hintZh: '随机对照试验为 0；观察性多因素 Fine-Gray 回归常取 0.10~0.30',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.85,
        step: 0.05,
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (k = n₂ / n₁)',
        labelZh: '组间分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for 1:1 allocation',
        hintZh: '1.0 为 1:1 均衡分配',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.1,
      },
      {
        key: 'n1',
        labelEn: 'Control Group Sample Size (n₁)',
        labelZh: '对照组样本量 (n₁)',
        hintEn: 'Control subjects when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出 sHR 时的对照组样本量',
        type: 'number',
        defaultValue: 150,
        min: 10,
        max: 100000,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Loss-to-Follow-Up / Dropout Rate',
        labelZh: '失访/脱落预留比例',
        hintEn: '0 to 0.50',
        hintZh: '0 ~ 0.50',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const n1 = Math.max(10, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(10, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;
      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const shr = Math.max(0.05, Number(params.subdistHazardRatio ?? 0.65));
      const cif1Ctrl = Math.min(0.95, Math.max(0.005, Number(params.cif1Control ?? 0.3)));
      const cif2Ctrl = Math.min(0.98 - cif1Ctrl, Math.max(0, Number(params.cif2Competing ?? 0.2)));
      const censLoss = Math.min(0.8, Math.max(0, Number(params.adminCensoringLoss ?? 0)));
      const r2Cov = Math.min(0.9, Math.max(0, Number(params.r2Covariates ?? 0)));

      const cif1Trt = 1 - Math.pow(1 - cif1Ctrl, shr);
      const obsPsiCtrl = cif1Ctrl * (1 - censLoss);
      const obsPsiTrt = cif1Trt * (1 - censLoss);
      const pooledPsi1 = (n1 * obsPsiCtrl + n2 * obsPsiTrt) / totalN;
      const expectedCause1Events = totalN * pooledPsi1;

      const p1 = n1 / totalN;
      const p2 = n2 / totalN;
      const zSignal =
        Math.abs(Math.log(shr)) *
        Math.sqrt(totalN * p1 * p2 * pooledPsi1 * (1 - r2Cov));
      const zCrit = normalQuantile(1 - alpha / 2);
      const pwr = Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSignal) + normalCdf(-zCrit - zSignal)));

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(shr.toFixed(4)),
        effectLabelEn: 'Subdist. HR (sHR)',
        effectLabelZh: '亚分布风险比 sHR',
        extraMetrics: {
          expectedCause1Events: Number(expectedCause1Events.toFixed(1)),
          cif1TreatmentImplied: Number(cif1Trt.toFixed(4)),
          competingCif2Control: Number(cif2Ctrl.toFixed(3)),
          pooledCause1Incidence: Number(pooledPsi1.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return `依据竞争风险 Fine-Gray 比例亚分布风险样本量公式（Latouche, Porcher & Chevret 2004, Statistics in Medicine），在对照组原因 1 主事件累积发生率 CIF₁ = ${p.cif1Control}（竞争风险原因 2 累积发生率 CIF₂ = ${m.competingCif2Control}）、目标亚分布风险比 sHR = ${row.effectSize}（试验组隐含主事件累积发生率 CIF₁,trt = ${m.cif1TreatmentImplied}）及双侧 α = ${row.alpha}${Number(p.r2Covariates) > 0 ? `（协变量共线性 R² = ${p.r2Covariates}）` : ''} 条件下，共需观察到约 ${m.expectedCause1Events} 例原因 1 主要终点事件，对应入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总样本 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return `Following the Fine-Gray competing-risks proportional subdistribution hazards design formula (Latouche, Porcher & Chevret 2004, Statistics in Medicine) with control Cause-1 cumulative incidence CIF₁ = ${p.cif1Control} (competing Cause-2 CIF₂ = ${m.competingCif2Control}) and subdistribution hazard ratio sHR = ${row.effectSize} (implied treatment CIF₁ = ${m.cif1TreatmentImplied}) at two-sided α = ${row.alpha}${Number(p.r2Covariates) > 0 ? ` (covariate R² = ${p.r2Covariates})` : ''}, ~${m.expectedCause1Events} Cause-1 events across n₁ = ${row.n1} control and n₂ = ${row.n2} treatment subjects (Total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`;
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
    references: [
      {
        authors: 'Latouche A, Porcher R, Chevret S',
        year: 2004,
        title: 'Sample size formula for proportional hazards modelling of competing risks',
        journal: 'Statistics in Medicine 23(21):3263-3274',
      },
      {
        authors: 'Fine JP, Gray RJ',
        year: 1999,
        title: 'A proportional hazards model for the subdistribution of a competing risk',
        journal: 'Journal of the American Statistical Association 94(446):496-509',
      },
    ],
  },

  // 5. Restricted Mean Survival Time (RMST) under Non-Proportional Hazards & Delayed Effect (Royston & Parmar 2013 / Luo 2019)
  {
    id: 'rmst-nonph-survival',
    categoryId: 'domain-survival-rates',
    nameEn: 'Restricted Mean Survival Time (ΔRMST) under Non-Proportional Hazards & Delayed Effect',
    nameZh: '限制性平均生存时间（ΔRMST）非比例风险与免疫治疗延迟起效样本量（Royston & Parmar 2013 / SSRMST）',
    summaryEn:
      'Exact asymptotic Kaplan-Meier RMST difference and non-inferiority design at milestone horizon τ under piecewise-exponential delayed treatment separation (immuno-oncology non-proportional hazards) with uniform accrual and administrative censoring (Royston & Parmar 2013; Luo et al. 2019 SSRMST).',
    summaryZh:
      '面向肿瘤免疫治疗（PD-1/PD-L1/双抗）常见的生存曲线延迟分离等违反比例风险（Non-PH）假定场景：采用分段指数模型与复合 Gauss-Legendre 数值积分精确计算里程碑时间 τ 处限制性平均生存时间差值 ΔRMST(τ) 的优效与非劣效样本量（Royston & Parmar 2013; Luo et al. 2019 SSRMST）。',
    formulaLatex:
      '\\Delta\\operatorname{RMST}(\\tau) = \\int_0^\\tau \\!\\big[S_1(t)-S_0(t)\\big]dt, \\quad \\sigma_g^2(\\tau) = \\int_0^\\tau \\frac{\\left[\\int_t^\\tau S_g(u)du\\right]^2 \\lambda_g(t)}{S_g(t)G(t)}dt',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'postDelayHr',
    effectSearchBounds: () => [0.1, 0.98],
    minN1: 10,
    parameters: [
      {
        key: 'hypothesis',
        labelEn: 'RMST Hypothesis Type',
        labelZh: 'RMST 假设检验模式',
        hintEn: 'Superiority / inequality (ΔRMST ≠ 0) or non-inferiority (ΔRMST > -Δ_NI)',
        hintZh: 'RMST 差值优效/差异检验（ΔRMST ≠ 0）或非劣效检验（ΔRMST > -Δ_NI）',
        type: 'select',
        defaultValue: 'inequality',
        options: [
          { value: 'inequality', labelEn: 'Two-Sided Inequality / Superiority (H₀: ΔRMST(τ) = 0)', labelZh: 'RMST 差值双侧差异/优效检验 (H₀: ΔRMST(τ) = 0)' },
          { value: 'non_inferiority', labelEn: 'One-Sided Non-Inferiority (H₀: ΔRMST(τ) ≤ -Δ_NI)', labelZh: 'RMST 单侧非劣效检验 (H₀: ΔRMST(τ) ≤ -Δ_NI)' },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: '0.05 two-sided for inequality; 0.025 one-sided for non-inferiority',
        hintZh: '双侧差异检验常取 0.05；单侧非劣效常取 0.025',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'controlMedianSurv',
        labelEn: 'Control Arm Median Survival Time (m₀, Months)',
        labelZh: '对照组中位生存时间 (m₀，月)',
        hintEn: 'Baseline exponential median survival in control group (λ₀ = ln(2)/m₀)',
        hintZh: '对照组指数分布中位生存期（如 12 个月）',
        type: 'number',
        defaultValue: 12,
        min: 0.5,
        max: 240,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'delayTimeMonths',
        labelEn: 'Treatment Curve Separation Delay (t_delay, Months)',
        labelZh: '免疫/细胞治疗生存曲线延迟分离时间 (t_delay，月)',
        hintEn: '0 = proportional hazards from t = 0; e.g. 3 or 4 months for checkpoint inhibitor delayed effect',
        hintZh: '0 表示从基线即呈比例风险；免疫治疗常见 3~6 个月起效延迟期（期间 HR = 1.0）',
        type: 'number',
        defaultValue: 3,
        min: 0,
        max: 60,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'postDelayHr',
        labelEn: 'Post-Delay Treatment Hazard Ratio (HR_post)',
        labelZh: '延迟期后试验组相对风险比 (HR_post)',
        hintEn: 'Hazard ratio for t ≥ t_delay (e.g. 0.55 or 0.65; set 1.0 for equal-survival NI design)',
        hintZh: 't ≥ t_delay 后的风险比（如 0.55 或 0.65；等疗效非劣效设计可填 1.0）',
        type: 'number',
        defaultValue: 0.6,
        min: 0.1,
        max: 2.0,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'tauHorizon',
        labelEn: 'RMST Restriction Milestone Horizon (τ, Months)',
        labelZh: 'RMST 截断评估里程碑时间窗 (τ，月)',
        hintEn: 'Clinically pre-specified milestone τ (must satisfy τ ≤ T_accrual + T_followup; e.g. 24 or 36 months)',
        hintZh: '预先设定的临床评估时间窗 τ（须满足 τ ≤ 入组期 + 最短继续随访期，如 24 或 36 个月）',
        type: 'number',
        defaultValue: 24,
        min: 1,
        max: 240,
        step: 3,
        allowGrid: true,
      },
      {
        key: 'accrualDuration',
        labelEn: 'Uniform Accrual Period (T_a, Months)',
        labelZh: '均匀入组期时长 (T_a，月)',
        hintEn: '0 if all patients followed ≥ τ; otherwise uniform accrual duration (e.g. 18 months)',
        hintZh: '0 表示所有患者均随访满 τ（无早期行政删失）；否则填均匀入组月数（如 18 个月）',
        type: 'number',
        defaultValue: 18,
        min: 0,
        max: 240,
        step: 3,
      },
      {
        key: 'followUpAfterAccrual',
        labelEn: 'Additional Follow-Up After Last Enrollment (T_f, Months)',
        labelZh: '末例入组后继续随访时长 (T_f，月)',
        hintEn: 'Ensure T_a + T_f ≥ τ so Kaplan-Meier curve is identifiable at milestone τ',
        hintZh: '建议保证 T_a + T_f ≥ τ 以确保 τ 处 Kaplan-Meier 生存率可识别（如 18 个月）',
        type: 'number',
        defaultValue: 18,
        min: 1,
        max: 240,
        step: 3,
      },
      {
        key: 'niMarginMonths',
        labelEn: 'Non-Inferiority Margin on RMST (Δ_NI > 0, Months)',
        labelZh: 'RMST 非劣效界值 (Δ_NI > 0，月)',
        hintEn: 'Maximum acceptable RMST loss over [0, τ] (e.g. 1.5 or 2.0 months over 24-month window)',
        hintZh: '[0, τ] 时间窗内临床可接受的最大平均生存期损失（如 24 个月窗内允许最多差 1.5 个月）',
        type: 'number',
        defaultValue: 1.5,
        min: 0.1,
        max: 36,
        step: 0.25,
        visibleWhen: (v) => String(v.hypothesis ?? 'inequality') === 'non_inferiority',
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (k = n₂ / n₁)',
        labelZh: '组间分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for 1:1 randomization',
        hintZh: '1.0 为 1:1 随机分组',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.1,
      },
      {
        key: 'n1',
        labelEn: 'Control Group Sample Size (n₁)',
        labelZh: '对照组样本量 (n₁)',
        hintEn: 'Control subjects when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出 HR_post 时的对照组样本量',
        type: 'number',
        defaultValue: 180,
        min: 10,
        max: 50000,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Random Loss-to-Follow-Up / Dropout Rate',
        labelZh: '随机失访/脱落预留比例',
        hintEn: '0 to 0.50',
        hintZh: '0 ~ 0.50',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const n1 = Math.max(10, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(10, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;

      const hyp = String(params.hypothesis ?? 'inequality');
      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const m0 = Math.max(0.2, Number(params.controlMedianSurv ?? 12));
      const lam0 = Math.LN2 / m0;
      const tDelay = Math.max(0, Number(params.delayTimeMonths ?? 3));
      const hrPost = Math.max(0.05, Number(params.postDelayHr ?? 0.6));
      const lam1Post = lam0 * hrPost;
      const tau = Math.max(0.5, Number(params.tauHorizon ?? 24));
      const tAccrual = Math.max(0, Number(params.accrualDuration ?? 18));
      const tFollow = Math.max(0.5, Number(params.followUpAfterAccrual ?? 18));
      // Ensure administrative max follow-up covers tau (clamp effective T_a + T_f >= 1.02 * tau)
      const maxStudyTime = Math.max(tau * 1.04, tAccrual + tFollow);
      const effTf = tAccrual <= 1e-6 ? maxStudyTime : Math.max(0, maxStudyTime - tAccrual);

      const censorSurvG = (t: number): number => {
        if (tAccrual <= 1e-6 || t <= effTf) return 1.0;
        return Math.max(0.03, Math.min(1.0, (maxStudyTime - t) / tAccrual));
      };

      const surv0 = (t: number): number => Math.exp(-lam0 * t);
      const surv1 = (t: number): number =>
        t <= tDelay
          ? Math.exp(-lam0 * t)
          : Math.exp(-lam0 * tDelay - lam1Post * (t - tDelay));

      // Exact closed-form remaining integral int_t^tau S_g(u) du
      const remRmst0 = (t: number): number =>
        t >= tau ? 0 : (Math.exp(-lam0 * t) - Math.exp(-lam0 * tau)) / lam0;
      const remRmst1 = (t: number): number => {
        if (t >= tau) return 0;
        if (tau <= tDelay) return remRmst0(t);
        if (t >= tDelay) {
          return (
            Math.exp(-lam0 * tDelay) *
            ((Math.exp(-lam1Post * (t - tDelay)) - Math.exp(-lam1Post * (tau - tDelay))) /
              lam1Post)
          );
        }
        const partA = (Math.exp(-lam0 * t) - Math.exp(-lam0 * tDelay)) / lam0;
        const partB =
          Math.exp(-lam0 * tDelay) * ((1 - Math.exp(-lam1Post * (tau - tDelay))) / lam1Post);
        return partA + partB;
      };

      const rmst0 = remRmst0(0);
      const rmst1 = remRmst1(0);
      const deltaRmst = rmst1 - rmst0;

      // Exact Gill / Luo et al. (2019) variance sigma_g^2(tau) via split Gauss-Legendre integration
      const var0 = gaussLegendreIntegrate(
        (t) => {
          const r = remRmst0(t);
          return (r * r * lam0) / Math.max(1e-15, surv0(t) * censorSurvG(t));
        },
        0,
        tau,
        6
      );

      const splitPt = Math.min(tau, tDelay);
      const var1PartA =
        splitPt > 0
          ? gaussLegendreIntegrate(
              (t) => {
                const r = remRmst1(t);
                return (r * r * lam0) / Math.max(1e-15, surv1(t) * censorSurvG(t));
              },
              0,
              splitPt,
              4
            )
          : 0;
      const var1PartB =
        tau > splitPt
          ? gaussLegendreIntegrate(
              (t) => {
                const r = remRmst1(t);
                return (r * r * lam1Post) / Math.max(1e-15, surv1(t) * censorSurvG(t));
              },
              splitPt,
              tau,
              6
            )
          : 0;
      const var1 = var1PartA + var1PartB;

      const seDiff = Math.sqrt(var0 / n1 + var1 / n2);
      let pwr: number;
      if (hyp === 'non_inferiority') {
        const margin = Math.max(0.01, Number(params.niMarginMonths ?? 1.5));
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
          postDelayHr: hrPost,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      if (lang === 'zh') {
        return `依据非比例风险限制性平均生存时间（RMST）样本量设计模型（Royston & Parmar 2013; Luo et al. 2019, SSRMST），假设对照组中位生存期 m₀ = ${p.controlMedianSurv} 个月，试验组在起效延迟期 t_delay = ${p.delayTimeMonths} 个月后风险比降至 HR_post = ${p.postDelayHr}（入组期 ${p.accrualDuration} 个月，继续随访 ${p.followUpAfterAccrual} 个月），在里程碑评估窗 τ = ${p.tauHorizon} 个月处，对照组 RMST₀ = ${m.rmstControlMonths} 个月、试验组 RMST₁ = ${m.rmstTreatmentMonths} 个月，组间差值 ΔRMST(${p.tauHorizon}) = ${row.effectSize} 个月；${isNi ? `针对非劣效界值 -${p.niMarginMonths} 个月（单侧 α = ${row.alpha}）` : `采用双侧 α = ${row.alpha} 检验`}，入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例）可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return `Using the non-proportional hazards Restricted Mean Survival Time (RMST) design model (Royston & Parmar 2013; Luo et al. 2019, SSRMST) with control median survival m₀ = ${p.controlMedianSurv} months, treatment separation delay t_delay = ${p.delayTimeMonths} months, and post-delay HR = ${p.postDelayHr} (accrual ${p.accrualDuration}m, additional follow-up ${p.followUpAfterAccrual}m), at milestone horizon τ = ${p.tauHorizon} months RMST₀ = ${m.rmstControlMonths}m vs. RMST₁ = ${m.rmstTreatmentMonths}m (ΔRMST = ${row.effectSize} months); ${isNi ? `testing non-inferiority within -${p.niMarginMonths} months at one-sided α = ${row.alpha}` : `testing at two-sided α = ${row.alpha}`}, n₁ = ${row.n1} and n₂ = ${row.n2} subjects (Total N = ${row.totalN}) achieve ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      return `# R Verification: Non-PH Restricted Mean Survival Time Power (Royston & Parmar 2013 / SSRMST)
n1 <- ${row.n1}; n2 <- ${row.n2}
delta_rmst <- ${row.effectSize} # RMST1 (${m.rmstTreatmentMonths}) - RMST0 (${m.rmstControlMonths}) at tau = ${p.tauHorizon}
sd0 <- ${m.sdRmstControl}; sd1 <- ${m.sdRmstTreatment}
se_diff <- sqrt(sd0^2 / n1 + sd1^2 / n2)
${
  isNi
    ? `pwr <- pnorm((delta_rmst + ${p.niMarginMonths}) / se_diff - qnorm(1 - ${row.alpha}))`
    : `z_crit <- qnorm(1 - ${row.alpha} / 2); pwr <- 1 - pnorm(z_crit - abs(delta_rmst) / se_diff) + pnorm(-z_crit - abs(delta_rmst) / se_diff)`
}
cat(sprintf("RMST Power (tau=%g, ΔRMST=%.3f, n1=%d, n2=%d): %.5f\\n", ${p.tauHorizon}, delta_rmst, n1, n2, pwr))`;
    },
    generatePythonCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isNi = String(p.hypothesis ?? 'inequality') === 'non_inferiority';
      return `# Python (SciPy) Verification: Non-Proportional Hazards RMST Power
import numpy as np
from scipy.stats import norm

n1, n2 = ${row.n1}, ${row.n2}
delta_rmst = ${row.effectSize}
se_diff = np.sqrt(${m.sdRmstControl}**2 / n1 + ${m.sdRmstTreatment}**2 / n2)
${
  isNi
    ? `pwr = norm.cdf((delta_rmst + ${p.niMarginMonths}) / se_diff - norm.ppf(1.0 - ${row.alpha}))`
    : `z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - abs(delta_rmst) / se_diff) + norm.cdf(-z_crit - abs(delta_rmst) / se_diff)`
}
print(f"Achieved RMST Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Royston P, Parmar MKB',
        year: 2013,
        title: 'Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome',
        journal: 'BMC Medical Research Methodology 13:152',
      },
      {
        authors: 'Uno H, Claggett B, Tian L, Inoue E, Gallo P, Miyata T, et al.',
        year: 2014,
        title: 'Moving beyond the hazard ratio in quantifying the between-group difference in survival analysis',
        journal: 'Journal of Clinical Oncology 32(22):2380-2385',
      },
      {
        authors: 'Luo X, Huang B, Quan H',
        year: 2019,
        title: 'Design and monitoring of survival trials based on restricted mean survival time',
        journal: 'Clinical Trials 16(6):616-625',
      },
    ],
  },

  // 6. Proportional-Hazards Mixture Cure-Rate Survival Trial (Wang, Zhang & Lu 2012 / NPHMC)
  {
    id: 'mixture-cure-survival',
    categoryId: 'domain-survival-rates',
    nameEn: 'Proportional-Hazards Mixture Cure-Rate Survival Model (Wang, Zhang & Lu 2012 · NPHMC)',
    nameZh: '长期治愈比例混合生存模型（Mixture Cure Model）样本量（Wang et al. 2012 · CAR-T / 辅助治疗）',
    summaryEn:
      'Sample size and power for curative oncology and cell-therapy survival trials with a long-term cured plateau fraction π_g and uncured latency survival S_u,g(t), integrating exact non-proportional marginal hazards under uniform accrual and follow-up (Wang, Zhang & Lu 2012; CRAN NPHMC).',
    summaryZh:
      '面向 CAR-T 细胞疗法、肿瘤术后辅助免疫治疗、儿童血液肿瘤等存在长期临床治愈平台期（Cure Plateau）的生存试验：同时建模长期治愈率（π₀ vs π₁）与未治愈亚群潜伏期风险比（HR_u），数值积分求解非比例边缘风险下的样本量与把握度（Wang, Zhang & Lu 2012; CRAN NPHMC）。',
    formulaLatex:
      'S_g(t) = \\pi_g + (1 - \\pi_g)e^{-\\lambda_g t}, \\quad h_g(t) = \\frac{(1-\\pi_g)\\lambda_g e^{-\\lambda_g t}}{S_g(t)}, \\quad \\frac{\\mu_{\\text{LR}}}{\\sigma_{\\text{LR}}}\\sqrt{N}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'treatCureRatePi1',
    effectSearchBounds: (p) => [
      Math.min(0.92, Number(p.ctrlCureRatePi0 ?? 0.25) + 0.01),
      0.95,
    ],
    minN1: 10,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error Alpha (α)',
        labelZh: '双侧显著性水准 (α)',
        hintEn: '0.05 standard',
        hintZh: '常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'ctrlCureRatePi0',
        labelEn: 'Control Arm Long-Term Cure Fraction (π₀)',
        labelZh: '对照组长期临床治愈比例 (π₀)',
        hintEn: 'Long-term event-free plateau proportion in control arm (e.g. 0.25; 0 reduces to standard PH)',
        hintZh: '对照组长期无复发/生存平台期比例（如 0.25 = 25%；设为 0 即退化为传统无治愈生存模型）',
        type: 'number',
        defaultValue: 0.25,
        min: 0,
        max: 0.85,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'treatCureRatePi1',
        labelEn: 'Treatment Arm Long-Term Cure Fraction (π₁)',
        labelZh: '试验组长期临床治愈比例 (π₁)',
        hintEn: 'Target long-term plateau cure proportion in treatment arm (e.g. 0.40 or 0.45)',
        hintZh: '试验组目标长期治愈平台比例（如 0.40 或 0.45；支持网格输入）',
        type: 'number',
        defaultValue: 0.4,
        min: 0,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'uncuredHazardRatio',
        labelEn: 'Uncured Susceptible Subpopulation Hazard Ratio (HR_u)',
        labelZh: '未治愈易感患者潜伏期风险比 (HR_u)',
        hintEn: '1.0 if treatment improves cure fraction only; < 1.0 if it also delays relapse among uncured',
        hintZh: '1.0 表示仅提高长期治愈率；< 1.0（如 0.75）表示同时延缓未治愈患者的复发时间',
        type: 'number',
        defaultValue: 0.8,
        min: 0.15,
        max: 2.0,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'uncuredMedianMonths',
        labelEn: 'Control Uncured Subpopulation Median Survival (m_u0, Months)',
        labelZh: '对照组未治愈亚群中位复发/死亡时间 (m_u0，月)',
        hintEn: 'Median event time among susceptible (uncured) patients in control arm (e.g. 12 months)',
        hintZh: '对照组中最终会发生事件（未治愈）患者的中位事件发生时间（如 12 个月）',
        type: 'number',
        defaultValue: 12,
        min: 0.5,
        max: 180,
        step: 1,
      },
      {
        key: 'accrualDuration',
        labelEn: 'Uniform Accrual Period (T_a, Months)',
        labelZh: '均匀入组期时长 (T_a，月)',
        hintEn: 'e.g. 24 months',
        hintZh: '如 24 个月',
        type: 'number',
        defaultValue: 24,
        min: 0,
        max: 240,
        step: 3,
      },
      {
        key: 'followUpAfterAccrual',
        labelEn: 'Additional Follow-Up After Accrual (T_f, Months)',
        labelZh: '入组结束后继续随访时长 (T_f，月)',
        hintEn: 'Cure trials require mature follow-up (typically T_f ≥ 2–3 × m_u0, e.g. 36 months) to observe plateau',
        hintZh: '治愈模型需足够长随访以分辨长期平台期（通常建议 T_f ≥ 2~3 倍未治愈中位时间，如 36 个月）',
        type: 'number',
        defaultValue: 36,
        min: 3,
        max: 240,
        step: 6,
      },
      {
        key: 'allocationRatio',
        labelEn: 'Allocation Ratio (k = n₂ / n₁)',
        labelZh: '组间分配比 (k = n₂ / n₁)',
        hintEn: '1.0 for 1:1 randomization',
        hintZh: '1.0 为 1:1 随机分组',
        type: 'number',
        defaultValue: 1,
        min: 0.2,
        max: 5,
        step: 0.1,
      },
      {
        key: 'n1',
        labelEn: 'Control Group Sample Size (n₁)',
        labelZh: '对照组样本量 (n₁)',
        hintEn: 'Control subjects when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出治愈率时的对照组样本数',
        type: 'number',
        defaultValue: 160,
        min: 10,
        max: 50000,
        step: 10,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Loss-to-Follow-Up / Dropout Rate',
        labelZh: '失访/脱落预留比例',
        hintEn: '0 to 0.50',
        hintZh: '0 ~ 0.50',
        type: 'number',
        defaultValue: 0.05,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const n1 = Math.max(10, Math.round(n1Input));
      const ratio = Math.max(0.1, Number(params.allocationRatio ?? 1));
      const n2 = Math.max(10, Math.ceil(n1 * ratio));
      const totalN = n1 + n2;

      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const pi0 = Math.min(0.92, Math.max(0, Number(params.ctrlCureRatePi0 ?? 0.25)));
      const pi1 = Math.min(0.96, Math.max(0, Number(params.treatCureRatePi1 ?? 0.4)));
      const hrU = Math.max(0.05, Number(params.uncuredHazardRatio ?? 0.8));
      const mU0 = Math.max(0.5, Number(params.uncuredMedianMonths ?? 12));
      const lam0 = Math.LN2 / mU0;
      const lam1 = lam0 * hrU;
      const tA = Math.max(0, Number(params.accrualDuration ?? 24));
      const tF = Math.max(1, Number(params.followUpAfterAccrual ?? 36));
      const tau = tA + tF;

      const w0 = n1 / totalN;
      const w1 = n2 / totalN;

      const censorG = (t: number): number => {
        if (tA <= 1e-6 || t <= tF) return 1.0;
        return Math.max(0, (tau - t) / tA);
      };

      const surv0 = (t: number): number => pi0 + (1 - pi0) * Math.exp(-lam0 * t);
      const surv1 = (t: number): number => pi1 + (1 - pi1) * Math.exp(-lam1 * t);
      const haz0 = (t: number): number =>
        ((1 - pi0) * lam0 * Math.exp(-lam0 * t)) / Math.max(1e-15, surv0(t));
      const haz1 = (t: number): number =>
        ((1 - pi1) * lam1 * Math.exp(-lam1 * t)) / Math.max(1e-15, surv1(t));

      const muLr = gaussLegendreIntegrate(
        (t) => {
          const g = censorG(t);
          if (g <= 0) return 0;
          const y0 = w0 * surv0(t) * g;
          const y1 = w1 * surv1(t) * g;
          return ((y0 * y1) / Math.max(1e-15, y0 + y1)) * (haz0(t) - haz1(t));
        },
        0,
        tau,
        8
      );

      const varLr = gaussLegendreIntegrate(
        (t) => {
          const g = censorG(t);
          if (g <= 0) return 0;
          const y0 = w0 * surv0(t) * g;
          const y1 = w1 * surv1(t) * g;
          const sumY = Math.max(1e-15, y0 + y1);
          return ((y0 * y1) / (sumY * sumY)) * (y0 * haz0(t) + y1 * haz1(t));
        },
        0,
        tau,
        8
      );

      const pEvent0 = gaussLegendreIntegrate((t) => surv0(t) * haz0(t) * censorG(t), 0, tau, 6);
      const pEvent1 = gaussLegendreIntegrate((t) => surv1(t) * haz1(t) * censorG(t), 0, tau, 6);
      const expectedEvents = n1 * pEvent0 + n2 * pEvent1;

      const zSig = (Math.sqrt(totalN) * Math.abs(muLr)) / Math.max(1e-12, Math.sqrt(varLr));
      const zCrit = normalQuantile(1 - alpha / 2);
      const pwr = Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig)));

      const cureOddsRatio =
        pi0 > 0 && pi1 > 0 && pi0 < 1 && pi1 < 1
          ? Number(((pi1 / (1 - pi1)) / (pi0 / (1 - pi0))).toFixed(3))
          : undefined;

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(pi1.toFixed(4)),
        effectLabelEn: 'Treat Cure Rate π₁',
        effectLabelZh: '试验组治愈率 π₁',
        extraMetrics: {
          cureRateDifference: Number((pi1 - pi0).toFixed(4)),
          cureOddsRatio,
          expectedTotalEvents: Number(expectedEvents.toFixed(1)),
          overallEventFraction: Number(((n1 * pEvent0 + n2 * pEvent1) / totalN).toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return `依据比例风险混合治愈模型（PH Mixture Cure Model; Wang, Zhang & Lu 2012, Statistics in Medicine / CRAN NPHMC），假设对照组长期治愈平台比例 π₀ = ${p.ctrlCureRatePi0}（未治愈亚群中位生存 ${p.uncuredMedianMonths} 个月），试验组长期治愈比例提升至 π₁ = ${row.effectSize}（治愈率绝对提升 ${(Number(m.cureRateDifference) * 100).toFixed(1)}%），未治愈患者潜伏期风险比 HR_u = ${p.uncuredHazardRatio}，在均匀入组 ${p.accrualDuration} 个月、继续随访 ${p.followUpAfterAccrual} 个月及双侧 α = ${row.alpha} 下，入组对照组 n₁ = ${row.n1} 例、试验组 n₂ = ${row.n2} 例（总有效样本 N = ${row.totalN} 例，预期观察事件 ${m.expectedTotalEvents} 例）可获得 ${(row.achievedPower * 100).toFixed(2)}% 统计把握度。`;
      }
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
    references: [
      {
        authors: 'Wang S, Zhang J, Lu W',
        year: 2012,
        title: 'Sample size calculation for the proportional hazards cure model',
        journal: 'Statistics in Medicine 31(29):3959-3971',
      },
      {
        authors: 'Cai C, Wang S, Lu W, Zhang J',
        year: 2014,
        title: 'NPHMC: an R-package for estimating sample size of proportional hazards mixture cure model',
        journal: 'Computer Methods and Programs in Biomedicine 113(1):290-300',
      },
    ],
  },

  // 7. Matched 1:M Case-Control Correlated Exposure Power (Dupont 1988 / epiR::epi.sscc)
  {
    id: 'matched-case-control-dupont',
    categoryId: 'domain-proportions',
    nameEn: 'Matched 1:M Case-Control Study with Correlated Exposure (Dupont 1988 · epiR::epi.sscc)',
    nameZh: '1:M 匹配病例对照研究（含对内暴露相关性 φ）精确样本量（Dupont 1988 · epiR::epi.sscc）',
    summaryEn:
      'Exact conditional Mantel-Haenszel sample size and power for 1:M individually matched or nested biobank case-control studies accounting for within-set exposure correlation φ between matched cases and controls (Dupont 1988 Biometrics; CRAN epiR::epi.sscc).',
    summaryZh:
      '面向个体匹配（1:1 至 1:M）或队列嵌套病例对照（Nested Case-Control）流行病学与分子标志物研究：按 Dupont (1988, Biometrics; CRAN epiR::epi.sscc) 显式纳入匹配对内暴露相关系数 φ（规避独立性假设对不一致对比例的严重高估）。',
    formulaLatex:
      't_m = p_1\\binom{M}{m-1}p_{0+}^{m-1}q_{0+}^{M-m+1} + q_1\\binom{M}{m}p_{0-}^m q_{0-}^{M-m}, \\quad N_{\\text{case}} = \\frac{(z_{1-\\alpha/2}\\sqrt{V_1}+z_{1-\\beta}\\sqrt{V_\\psi})^2}{(E_\\psi - E_1)^2}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'oddsRatio',
    effectSearchBounds: () => [1.05, 20.0],
    minN1: 5,
    parameters: [
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error Alpha (α)',
        labelZh: '双侧显著性检验水准 (α)',
        hintEn: '0.05 standard',
        hintZh: '常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'oddsRatio',
        labelEn: 'Expected Exposure Odds Ratio (OR = ψ)',
        labelZh: '预期匹配暴露比值比 (OR = ψ)',
        hintEn: 'e.g. 2.0 or 3.0 (supports multi-grid "1.8, 2.5, 3.0")',
        hintZh: '预期疾病与暴露关联的比值比（如 2.0 或 3.0；支持网格输入）',
        type: 'number',
        defaultValue: 2.5,
        min: 1.05,
        max: 30,
        step: 0.25,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'p0ControlExposure',
        labelEn: 'Exposure Prevalence Among Controls (p₀)',
        labelZh: '对照组人群暴露比例 (p₀)',
        hintEn: 'Expected proportion exposed among matched controls (e.g. 0.20, 0.30, or 0.60)',
        hintZh: '对照组中暴露因素的预期流行率（如 0.20、0.30 或 0.60）',
        type: 'number',
        defaultValue: 0.3,
        min: 0.005,
        max: 0.98,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'phiCorrelation',
        labelEn: 'Matched Case-Control Exposure Correlation (φ)',
        labelZh: '匹配病例与对照间暴露相关系数 (φ)',
        hintEn: 'Dupont recommends φ = 0.20 when unknown (0 = independent; positive φ increases required pairs)',
        hintZh: 'Dupont 建议缺乏先验时保守取 φ = 0.20（年龄/居住地/家系匹配常导致暴露正相关 φ = 0.15~0.35）',
        type: 'number',
        defaultValue: 0.2,
        min: -0.3,
        max: 0.85,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'controlsPerCaseM',
        labelEn: 'Matched Controls per Case (M, 1:M Matching)',
        labelZh: '每例病例匹配的对照人数 (M，即 1:M 匹配)',
        hintEn: 'M = 1 (paired 1:1), 2, 3, or 4 (diminishing statistical gains beyond M = 4)',
        hintZh: '常用 M = 1、2、3 或 4（超过 1:4 后继续增加对照的统计效率增益极小）',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 10,
        step: 1,
        allowGrid: true,
      },
      {
        key: 'n1',
        labelEn: 'Number of Matched Case Sets (N_case)',
        labelZh: '病例组例数 / 匹配集总数 (N_case)',
        hintEn: 'Number of index cases (each matched to M controls) when solving for Power or MDES',
        hintZh: '求解把握度或最小可检出 OR 时的病例组例数',
        type: 'number',
        defaultValue: 81,
        min: 5,
        max: 50000,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Incomplete Matched-Set / Specimen Attrition Rate',
        labelZh: '匹配对缺失或生物标本不合格比例',
        hintEn: '0 to 0.40',
        hintZh: '0 ~ 0.40',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const nCases = Math.max(5, Math.round(n1Input));
      const M = Math.max(1, Math.min(12, Math.round(Number(params.controlsPerCaseM ?? 1))));
      const nControls = nCases * M;
      const totalN = nCases + nControls;

      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const psi = Math.max(1.001, Number(params.oddsRatio ?? 2.5));
      const p0 = Math.min(0.99, Math.max(0.005, Number(params.p0ControlExposure ?? 0.3)));
      const q0 = 1 - p0;
      const p1 = (p0 * psi) / (q0 + p0 * psi);
      const q1 = 1 - p1;

      // Clamp phi within feasible Bernoulli Fréchet bounds for (p1, p0)
      const phiMax = Math.min(
        Math.sqrt((p1 * q0) / (q1 * p0)),
        Math.sqrt((q1 * p0) / (p1 * q0))
      ) * 0.98;
      const phiMin = -Math.min(
        Math.sqrt((p1 * p0) / (q1 * q0)),
        Math.sqrt((q1 * q0) / (p1 * p0))
      ) * 0.98;
      const phi = Math.min(phiMax, Math.max(phiMin, Number(params.phiCorrelation ?? 0.2)));

      const p0Plus = Math.min(0.9999, Math.max(0.0001, p0 + phi * Math.sqrt((q1 * p0 * q0) / p1)));
      const p0Minus = Math.min(0.9999, Math.max(0.0001, p0 - phi * Math.sqrt((p1 * p0 * q0) / q1)));
      const q0Plus = 1 - p0Plus;
      const q0Minus = 1 - p0Minus;

      const choose = (n: number, k: number): number => {
        if (k < 0 || k > n) return 0;
        let res = 1;
        for (let i = 1; i <= k; i++) res = (res * (n - i + 1)) / i;
        return res;
      };

      let e1 = 0;
      let v1 = 0;
      let ePsi = 0;
      let vPsi = 0;
      let discordantSetProb = 0;

      for (let m = 1; m <= M; m++) {
        const tm =
          p1 * choose(M, m - 1) * Math.pow(p0Plus, m - 1) * Math.pow(q0Plus, M - m + 1) +
          q1 * choose(M, m) * Math.pow(p0Minus, m) * Math.pow(q0Minus, M - m);
        const pi0 = m / (M + 1);
        const piPsi = (m * psi) / (m * psi + M - m + 1);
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
      const pwr = Math.min(1, Math.max(0, normalCdf(numUpper / sdPsi) + normalCdf(numLower / sdPsi)));

      return {
        power: pwr,
        n1: nCases,
        n2: nControls,
        totalN,
        effectSize: Number(psi.toFixed(4)),
        effectLabelEn: 'Matched Odds Ratio',
        effectLabelZh: '匹配比值比 OR',
        extraMetrics: {
          controlsPerCaseM: M,
          caseExposurePrevalenceP1: Number(p1.toFixed(4)),
          informativeSetProbability: Number(discordantSetProb.toFixed(4)),
          effectivePhiUsed: Number(phi.toFixed(3)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      if (lang === 'zh') {
        return `依据 1:${m.controlsPerCaseM} 个体匹配病例对照研究精确样本量公式（Dupont 1988, Biometrics; CRAN epiR::epi.sscc），在对照组暴露率 p₀ = ${p.p0ControlExposure}、匹配对内暴露相关系数 φ = ${m.effectivePhiUsed}、预期比值比 OR = ${row.effectSize}（病例组暴露率 p₁ = ${m.caseExposurePrevalenceP1}，含信息非一致匹配集比例 ${(Number(m.informativeSetProbability) * 100).toFixed(1)}%）及双侧 α = ${row.alpha} 下，需入组病例 n₁ = ${row.n1} 例及匹配对照 n₂ = ${row.n2} 例（总样本 N = ${row.totalN} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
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
    references: [
      {
        authors: 'Dupont WD',
        year: 1988,
        title: 'Power calculations for matched case-control studies',
        journal: 'Biometrics 44(4):1157-1168',
      },
      {
        authors: 'Woodward M',
        year: 2014,
        title: 'Epidemiology: Study Design and Data Analysis (3rd ed.), Chapter 8',
        journal: 'Chapman & Hall / CRC Press',
      },
    ],
  },

  // 8. Observational Propensity-Score Weighting (IPTW / Overlap) & Target Trial Emulation Power (Austin 2021 / Li et al. 2019)
  {
    id: 'propensity-score-iptw-power',
    categoryId: 'domain-regression-mediation',
    nameEn: 'Observational Propensity-Score Weighting (IPTW / Overlap) & Target Trial Emulation Power',
    nameZh: '真实世界倾向性评分加权（IPTW / 重叠权重）与目标试验模拟（TTE）样本量（Austin 2021 / Li 2019）',
    summaryEn:
      'Power, required cohort size, Kish Variance Inflation Factor (VIF), and Effective Sample Size (ESS) for real-world EHR / registry causal inference using IPTW-ATE, IPTW-ATT, Overlap Weights (ATO), or Matching Weights calibrated to treatment prevalence and propensity-score C-statistic (Austin 2021; Li, Thomas & Li 2019).',
    summaryZh:
      '面向真实世界电子病历（EHR）观察性队列与目标试验模拟（Target Trial Emulation）因果推断：根据暴露比例与倾向性评分区分度 C 统计量（混杂强度），精确积分计算逆概率加权（IPTW-ATE / ATT）、最小渐近方差重叠权重（Overlap Weights, Li et al. 2019）及匹配权重的方差膨胀因子 VIF、Kish 有效样本量 ESS 与所需总样本量（Austin 2021, Statistics in Medicine）。',
    formulaLatex:
      '\\operatorname{VIF}_h = \\pi_{\\text{trt}}(1-\\pi_{\\text{trt}})\\frac{\\mathbb{E}\\!\\left[h(e)^2 / \\{e(1-e)\\}\\right]}{\\big(\\mathbb{E}[h(e)]\\big)^2}, \\quad \\operatorname{ESS} = \\frac{N}{\\operatorname{VIF}_h}, \\quad Z = \\frac{|\\Delta|}{\\sigma}\\sqrt{\\frac{N\\pi_{\\text{trt}}(1-\\pi_{\\text{trt}})}{\\operatorname{VIF}_h}}',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'standardizedDiffD',
    effectSearchBounds: () => [0.02, 2.5],
    minN1: 10,
    parameters: [
      {
        key: 'weightEstimand',
        labelEn: 'Propensity-Score Balancing Weight & Causal Estimand',
        labelZh: '倾向性评分均衡加权策略与目标因果效应量',
        hintEn: 'IPTW-ATE (1/e), IPTW-ATT, Overlap Weights ATO [e(1-e), minimum variance], or Matching Weights ATM',
        hintZh: 'IPTW-ATE（全人群平均处理效应）、IPTW-ATT（处理组效应）、Overlap 重叠权重（极值稳健最小方差）或匹配权重',
        type: 'select',
        defaultValue: 'iptw_ate',
        options: [
          {
            value: 'iptw_ate',
            labelEn: 'IPTW — Average Treatment Effect in Whole Population (ATE, h(e) = 1 · Austin 2021)',
            labelZh: '逆概率加权 IPTW — 全人群平均因果效应 (ATE, Austin 2021)',
          },
          {
            value: 'overlap_ato',
            labelEn: 'Overlap Weights — Clinical Equipoise Population (ATO, h(e) = e(1-e) · Li et al. 2019)',
            labelZh: '重叠权重 Overlap Weights — 临床均势人群最小方差估计 (ATO, Li 2019)',
          },
          {
            value: 'iptw_att',
            labelEn: 'IPTW-ATT — Average Treatment Effect on the Treated (ATT, h(e) = e)',
            labelZh: '逆概率加权 IPTW-ATT — 实际暴露人群平均处理效应 (ATT)',
          },
          {
            value: 'matching_atm',
            labelEn: 'Matching Weights — Smooth 1:1 Caliper Propensity Matching Analog (ATM, Li & Greene 2013)',
            labelZh: '匹配权重 Matching Weights — 等效 1:1 卡钳倾向评分匹配 (ATM)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error Alpha (α)',
        labelZh: '双侧显著性检验水准 (α)',
        hintEn: '0.05 standard',
        hintZh: '常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'standardizedDiffD',
        labelEn: 'Target Causal Standardized Effect Size (d = |Δ| / σ or Arcsine h)',
        labelZh: '目标标准化因果效应量 (Cohen d = |Δ| / σ)',
        hintEn: '0.20 small, 0.35 moderate, 0.50 medium clinical effect (supports grid "0.20, 0.30, 0.40")',
        hintZh: '0.20 小效应、0.35 中偏小、0.50 中等因果效应（支持网格输入）',
        type: 'number',
        defaultValue: 0.25,
        min: 0.02,
        max: 3.0,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'treatmentPrevalence',
        labelEn: 'Real-World Treatment / Exposure Prevalence (π_trt)',
        labelZh: '真实世界队列中接受新药/暴露的比例 (π_trt)',
        hintEn: 'Proportion treated in observational cohort (e.g. 0.20 or 0.30 for newly approved therapy)',
        hintZh: '观察性队列中实际接受目标干预的样本比例（如新药上市初期常为 0.15~0.35）',
        type: 'number',
        defaultValue: 0.3,
        min: 0.02,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'psCStatistic',
        labelEn: 'Anticipated Propensity-Score Model C-Statistic / AUROC (C_PS)',
        labelZh: '倾向性评分模型预期区分度 C 统计量 / AUROC (C_PS)',
        hintEn: '0.50 = no confounding (RCT); 0.65–0.75 moderate confounding; ≥ 0.80 strong confounding / positivity risk',
        hintZh: '0.50 等同随机试验；0.65~0.75 中度适应证混杂；≥ 0.80 强混杂（IPTW 方差急剧膨胀，重叠权重优势显著）',
        type: 'number',
        defaultValue: 0.75,
        min: 0.5,
        max: 0.92,
        step: 0.05,
        allowGrid: true,
      },
      {
        key: 'outcomeR2Prog',
        labelEn: 'Prognostic Variance Explained by Doubly-Robust Outcome Covariates (R²_Y)',
        labelZh: '双重稳健（AIPW）结局回归协变量解释方差比例 (R²_Y)',
        hintEn: '0 for unadjusted weighted difference; 0.15–0.30 if using AIPW / doubly-robust covariate adjustment',
        hintZh: '0 为纯加权均值比较；若采用双重稳健（AIPW）结局协变量调整可设 0.15~0.30',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.8,
        step: 0.05,
      },
      {
        key: 'n1',
        labelEn: 'Treated Subjects in Cohort (n₁ = N · π_trt)',
        labelZh: '队列中暴露组/治疗组患者数 (n₁ = N · π_trt)',
        hintEn: 'Number of treated patients when solving for Power or MDES (total cohort N = n₁ / π_trt)',
        hintZh: '求解把握度或最小可检出效应时的治疗组患者数（总队列 N = n₁ / π_trt）',
        type: 'number',
        defaultValue: 200,
        min: 10,
        max: 500000,
        step: 20,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Eligibility / PS Trimming / Missing Data Exclusion Rate',
        labelZh: '倾向评分修剪（Trimming）或随访缺失剔除率',
        hintEn: 'e.g. 0.05–0.15 if Crump [0.1, 0.9] positivity trimming is planned',
        hintZh: '如计划实施 Crump [0.1, 0.9] 极端倾向评分修剪可设 0.05~0.15',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.6,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const pi = Math.min(0.95, Math.max(0.02, Number(params.treatmentPrevalence ?? 0.3)));
      const n1 = Math.max(10, Math.round(n1Input));
      const n2 = Math.max(10, Math.round((n1 * (1 - pi)) / pi));
      const totalN = n1 + n2;

      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const d = Math.max(0.001, Number(params.standardizedDiffD ?? 0.25));
      const cPs = Math.min(0.93, Math.max(0.5, Number(params.psCStatistic ?? 0.75)));
      const r2Y = Math.min(0.85, Math.max(0, Number(params.outcomeR2Prog ?? 0)));
      const scheme = String(params.weightEstimand ?? 'iptw_ate') as
        | 'iptw_ate'
        | 'iptw_att'
        | 'overlap_ato'
        | 'matching_atm';

      const { vif } = computePropensityWeightingVif(pi, cPs, scheme);
      const effectiveTotalN = totalN / vif;
      const seStd = Math.sqrt((vif * (1 - r2Y)) / (totalN * pi * (1 - pi)));
      const zSig = d / Math.max(1e-12, seStd);
      const zCrit = normalQuantile(1 - alpha / 2);
      const pwr = Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig)));

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(d.toFixed(4)),
        effectLabelEn: 'Causal Effect d',
        effectLabelZh: '标准化因果效应 d',
        extraMetrics: {
          weightingVif: Number(vif.toFixed(4)),
          kishEffectiveSampleSize: Math.round(effectiveTotalN),
          essRetentionPct: Number(((100 / vif)).toFixed(1)),
          psCStatistic: cPs,
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const scheme = String(p.weightEstimand ?? 'iptw_ate').toUpperCase();
      if (lang === 'zh') {
        return `依据观察性队列倾向性评分加权效能模型（Austin 2021, Statistics in Medicine; Li, Thomas & Li 2019），在真实世界治疗暴露比例 π_trt = ${p.treatmentPrevalence}、倾向性评分模型区分度 C_PS = ${p.psCStatistic}（采用 ${scheme} 加权策略，权重方差膨胀因子 VIF = ${m.weightingVif}，Kish 有效样本保留率 ${m.essRetentionPct}%）及双侧 α = ${row.alpha} 下，检出标准化因果效应 d = ${row.effectSize} 共需真实世界总队列 N = ${row.totalN} 例（其中暴露组 n₁ = ${row.n1} 例、非暴露对照组 n₂ = ${row.n2} 例，加权后等效样本量 ESS = ${m.kishEffectiveSampleSize} 例），统计把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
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
        authors: 'Austin PC',
        year: 2021,
        title: 'Informing power and sample size calculations when using inverse probability of treatment weighting using the propensity score',
        journal: 'Statistics in Medicine 40(27):6150-6163',
      },
      {
        authors: 'Li F, Thomas LE, Li F',
        year: 2019,
        title: 'Addressing extreme propensity scores via the overlap weights',
        journal: 'American Journal of Epidemiology 188(1):250-257',
      },
      {
        authors: 'Hernán MA, Robins JM',
        year: 2016,
        title: 'Using big data to emulate a target trial when a randomized trial is not available',
        journal: 'American Journal of Epidemiology 183(8):758-764',
      },
    ],
  },

  // 9. Sequential Multiple Assignment Randomized Trial (SMART) & mHealth Micro-Randomized Trial (MRT)
  {
    id: 'smart-mrt-adaptive-design',
    categoryId: 'domain-clustered-longitudinal',
    nameEn: 'Two-Stage SMART Dynamic Treatment Regime & mHealth Micro-Randomized Trial (MRT)',
    nameZh: '序贯多阶段适应性随机试验（SMART 动态治疗策略）与数字医疗微随机试验（MRT）样本量',
    summaryEn:
      'Power and sample size for two-stage Sequential Multiple Assignment Randomized Trials comparing embedded Dynamic Treatment Regimes (Murphy 2005; Oetting et al. 2011) and digital-health / wearable Micro-Randomized Trials (Liao et al. 2016 Statistics in Medicine MRTSampleSize).',
    summaryZh:
      '覆盖行为医学/精神科/慢病管理常用的两阶段序贯多阶段适应性随机试验（SMART：按初期应答率重随机化并比较内嵌动态治疗策略 DTR，Murphy 2005 / Oetting 2011），以及移动医疗/可穿戴设备即时适应性干预（JITAI）微随机试验（MRT：纳入数百个决策时间点与可用率的小样本 F 检验，Liao et al. 2016 MRTSampleSize）。',
    formulaLatex:
      '\\operatorname{Var}_{\\text{SMART}}(\\hat{\\mu}_1-\\hat{\\mu}_2) = \\sigma^2\\!\\left(\\frac{2-\\gamma_1}{n_1}+\\frac{2-\\gamma_2}{n_2}\\right), \\quad \\lambda_{\\text{MRT}} = N T_{\\text{dec}} \\tau_{\\text{avail}} p(1-p) d_{\\text{prox}}^2',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'standardizedEffectD',
    effectSearchBounds: () => [0.01, 2.5],
    minN1: 8,
    parameters: [
      {
        key: 'adaptiveTrialType',
        labelEn: 'Sequential / Digital Intervention Design',
        labelZh: '多阶段动态策略或微随机试验设计类型',
        hintEn: 'Two-stage SMART comparing embedded DTRs (Murphy 2005) or wearable/mobile MRT (Liao et al. 2016)',
        hintZh: '两阶段 SMART 内嵌动态治疗策略对比（Murphy 2005），或数字医疗/可穿戴设备微随机试验 MRT（Liao 2016）',
        type: 'select',
        defaultValue: 'smart_two_stage_dtr',
        options: [
          {
            value: 'smart_two_stage_dtr',
            labelEn: 'Two-Stage SMART Comparing Embedded Dynamic Treatment Regimes (Murphy 2005 / Oetting 2011)',
            labelZh: '两阶段 SMART 内嵌动态治疗策略 (DTR) 比较 (Murphy 2005)',
          },
          {
            value: 'mrt_proximal_excursion',
            labelEn: 'Digital Health / Wearable Micro-Randomized Trial (MRT · Liao et al. 2016 MRTSampleSize)',
            labelZh: '数字医疗 JITAI 微随机试验近端效应检验 (MRT · Liao 2016)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Two-Sided Type-I Error Alpha (α)',
        labelZh: '双侧显著性检验水准 (α)',
        hintEn: '0.05 standard (or 0.025 Bonferroni when comparing multiple DTR pairs)',
        hintZh: '单对策略比较常取 0.05；多对内嵌策略同时比较可取 Bonferroni 校正值',
        type: 'number',
        defaultValue: 0.05,
        min: 0.0001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'standardizedEffectD',
        labelEn: 'Standardized DTR Difference (SMART d) or Proximal Excursion Effect (MRT d_prox)',
        labelZh: '标准化动态策略效应量 d（SMART）或单次推送近端效应 d_prox（MRT）',
        hintEn: 'SMART: d ≈ 0.35–0.50 between DTRs; MRT: d_prox ≈ 0.06–0.12 per decision point across hundreds of prompts',
        hintZh: 'SMART 动态策略间常取 d = 0.35~0.50；MRT 单次即时推送近端效应通常较小（如 d_prox = 0.06~0.12）',
        type: 'number',
        defaultValue: 0.4,
        min: 0.01,
        max: 2.5,
        step: 0.02,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'stage1ResponseRate1',
        labelEn: 'Stage-1 Response Rate in Initial Arm A₁ = +1 (γ₁)',
        labelZh: '第一阶段初始方案 1 早期应答率 (γ₁)',
        hintEn: 'Proportion responding in Stage 1 (non-responders 1 - γ₁ are re-randomized 1:1 in Stage 2)',
        hintZh: '第一阶段应答继续原方案的比例（无应答者 1 - γ₁ 进入第二阶段 1:1 二次随机化）',
        type: 'number',
        defaultValue: 0.5,
        min: 0.05,
        max: 0.95,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'smart_two_stage_dtr',
      },
      {
        key: 'stage1ResponseRate2',
        labelEn: 'Stage-1 Response Rate in Initial Arm A₁ = -1 (γ₂)',
        labelZh: '第一阶段初始方案 2 早期应答率 (γ₂)',
        hintEn: 'Stage-1 response proportion in second initial arm (e.g. 0.50)',
        hintZh: '另一初始治疗组的第一阶段应答比例（如 0.50）',
        type: 'number',
        defaultValue: 0.5,
        min: 0.05,
        max: 0.95,
        step: 0.05,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'smart_two_stage_dtr',
      },
      {
        key: 'decisionPointsT',
        labelEn: 'Total Micro-Randomization Decision Timepoints per Subject (T_dec)',
        labelZh: '每名受试者随访期内总微随机决策时间点数 (T_dec)',
        hintEn: 'e.g. 210 decision points (42 days × 5 prompts/day in HeartSteps; or 60 for 30 days × 2/day)',
        hintZh: '如 42 天每天 5 次决策共 T = 210 个微随机时间点（HeartSteps 经典设计）',
        type: 'number',
        defaultValue: 210,
        min: 5,
        max: 5000,
        step: 10,
        allowGrid: true,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion',
      },
      {
        key: 'availabilityTau',
        labelEn: 'Average Participant Availability Fraction (τ_avail)',
        labelZh: '决策点受试者平均可干预可用率 (τ_avail)',
        hintEn: 'Proportion of decision times user is eligible/available (e.g. not driving or snoozed; typically 0.60–0.85)',
        hintZh: '受试者处于可接收推送状态（非驾驶/非免打扰/在线）的平均比例（常为 0.60~0.85）',
        type: 'number',
        defaultValue: 0.75,
        min: 0.1,
        max: 1.0,
        step: 0.05,
        allowGrid: true,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion',
      },
      {
        key: 'randomizationProbP',
        labelEn: 'Micro-Randomization Intervention Probability (p_rand)',
        labelZh: '单次决策点推送干预的微随机概率 (p_rand)',
        hintEn: 'e.g. 0.40 or 0.50 probability of delivering JITAI prompt when available',
        hintZh: '可用状态下触发即时干预推送的随机化概率（如 0.40 或 0.50，平衡干预疲劳与统计效率）',
        type: 'number',
        defaultValue: 0.4,
        min: 0.05,
        max: 0.95,
        step: 0.05,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion',
      },
      {
        key: 'trendDegreesQ',
        labelEn: 'Proximal Effect Basis Degrees of Freedom (q)',
        labelZh: '近端效应时间趋势参数自由度 (q)',
        hintEn: 'q = 1 for average constant proximal effect; q = 2 for intercept + linear habituation slope over time',
        hintZh: 'q = 1 检验平均恒定近端效应；q = 2 同时检验初始效应与随时间习惯化线性衰减斜率',
        type: 'number',
        defaultValue: 1,
        min: 1,
        max: 4,
        step: 1,
        visibleWhen: (v) => String(v.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion',
      },
      {
        key: 'n1',
        labelEn: 'Subjects per Stage-1 Arm (SMART n₁) or Total Participants (MRT N)',
        labelZh: '第一阶段每臂人数（SMART n₁）或微随机总受试者数（MRT N）',
        hintEn: 'Stage-1 arm size n₁ (Total = 2·n₁) in SMART, or total enrolled users N in MRT',
        hintZh: 'SMART 模式下为第一阶段每组人数 n₁；MRT 模式下为总入组受试者数 N',
        type: 'number',
        defaultValue: 80,
        min: 8,
        max: 20000,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Participant Attrition / App Uninstall Rate',
        labelZh: '受试者脱落或数字应用卸载率',
        hintEn: '0 to 0.50 (e.g. 0.15 for behavioral / mHealth trials)',
        hintZh: '行为与数字医疗试验常见脱落率 0.10~0.20',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 0.6,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const mode = String(params.adaptiveTrialType ?? 'smart_two_stage_dtr');
      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const d = Math.max(0.005, Number(params.standardizedEffectD ?? 0.4));

      if (mode === 'mrt_proximal_excursion') {
        const N = Math.max(8, Math.round(n1Input));
        const T = Math.max(2, Math.round(Number(params.decisionPointsT ?? 210)));
        const tauAvail = Math.min(1, Math.max(0.05, Number(params.availabilityTau ?? 0.75)));
        const pRand = Math.min(0.95, Math.max(0.05, Number(params.randomizationProbP ?? 0.4)));
        const q = Math.max(1, Math.min(4, Math.round(Number(params.trendDegreesQ ?? 1))));

        const df2 = Math.max(2, N - q - 1);
        const lambdaMrt = N * T * tauAvail * pRand * (1 - pRand) * d * d;
        // Hotelling-to-F small-sample scaling ((N - q - 1) / ((N - 2) * q)) from Liao et al. (2016) Section 4
        const fCrit = fDistQuantile(1 - alpha, q, df2);
        const pwr = Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, q, df2, lambdaMrt)));

        return {
          power: pwr,
          n1: N,
          totalN: N,
          effectSize: Number(d.toFixed(4)),
          effectLabelEn: 'Proximal Effect d_prox',
          effectLabelZh: '近端效应 d_prox',
          extraMetrics: {
            totalMicroRandomizations: Math.round(N * T * tauAvail),
            expectedPromptsPerUser: Number((T * tauAvail * pRand).toFixed(1)),
            denominatorDf: df2,
            nonCentralityLambda: Number(lambdaMrt.toFixed(3)),
          },
        };
      }

      // Two-Stage SMART Comparing Two Distinct-Initial-Arm Embedded DTRs (Murphy 2005 / Oetting 2011)
      const n1 = Math.max(8, Math.round(n1Input));
      const n2 = n1;
      const totalN = n1 + n2;
      const g1 = Math.min(0.98, Math.max(0.02, Number(params.stage1ResponseRate1 ?? 0.5)));
      const g2 = Math.min(0.98, Math.max(0.02, Number(params.stage1ResponseRate2 ?? 0.5)));

      const varFactor = (2 - g1) / n1 + (2 - g2) / n2;
      const zSig = d / Math.sqrt(Math.max(1e-12, varFactor));
      const zCrit = normalQuantile(1 - alpha / 2);
      const pwr = Math.min(1, Math.max(0, 1 - normalCdf(zCrit - zSig) + normalCdf(-zCrit - zSig)));

      return {
        power: pwr,
        n1,
        n2,
        totalN,
        effectSize: Number(d.toFixed(4)),
        effectLabelEn: 'DTR Effect Size d',
        effectLabelZh: '动态策略效应 d',
        extraMetrics: {
          smartDesignInflationFactor: Number((0.5 * (2 - g1 + (2 - g2))).toFixed(3)),
          expectedStage2ReRandomized: Math.round(n1 * (1 - g1) + n2 * (1 - g2)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isMrt = String(p.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion';
      if (lang === 'zh') {
        return isMrt
          ? `依据数字医疗微随机试验（Micro-Randomized Trial, MRT）小样本非中心 F 检验公式（Liao et al. 2016, Statistics in Medicine, MRTSampleSize），每名受试者经历 T = ${p.decisionPointsT} 个决策时间点（平均可用率 τ = ${p.availabilityTau}，单次推送概率 p = ${p.randomizationProbP}，人均接收推送约 ${m.expectedPromptsPerUser} 次），在显著性水准 α = ${row.alpha}（趋势自由度 q = ${p.trendDegreesQ}）下检出标准化近端干预效应 d_prox = ${row.effectSize} 仅需受试者 N = ${row.totalN} 例（全试验累计约 ${m.totalMicroRandomizations} 人次有效微随机决策），把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `依据两阶段序贯多阶段适应性随机试验（SMART）内嵌动态治疗策略（DTR）逆概率加权方差公式（Murphy 2005; Oetting et al. 2011），在第一阶段两组应答率 γ₁ = ${p.stage1ResponseRate1}、γ₂ = ${p.stage1ResponseRate2}（无应答者进入第二阶段 1:1 二次随机化，SMART 方差膨胀系数 = ${m.smartDesignInflationFactor}）及双侧 α = ${row.alpha} 下，检出两条跨初始方案动态治疗策略间标准化效应量 d = ${row.effectSize} 需第一阶段每臂 n₁ = ${row.n1}、n₂ = ${row.n2} 例（总入组 N = ${row.totalN} 例，预期 ${m.expectedStage2ReRandomized} 例进入二阶段重随机），把握度为 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return isMrt
        ? `Following the mHealth Micro-Randomized Trial (MRT) small-sample non-central F formulation (Liao et al. 2016, Statistics in Medicine, MRTSampleSize) across T = ${p.decisionPointsT} decision points per participant (average availability τ = ${p.availabilityTau}, randomization probability p = ${p.randomizationProbP}; ~${m.expectedPromptsPerUser} prompts/user), detecting a standardized proximal excursion effect of d_prox = ${row.effectSize} (q = ${p.trendDegreesQ} df) at α = ${row.alpha} requires N = ${row.totalN} participants (~${m.totalMicroRandomizations} available micro-randomizations), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`
        : `Using the two-stage SMART embedded Dynamic Treatment Regime (DTR) weighted-mean variance formula (Murphy 2005; Oetting et al. 2011) with Stage-1 response rates γ₁ = ${p.stage1ResponseRate1} and γ₂ = ${p.stage1ResponseRate2} (SMART inflation factor = ${m.smartDesignInflationFactor} relative to a 2-arm RCT), detecting a standardized DTR difference of d = ${row.effectSize} at two-sided α = ${row.alpha} requires n₁ = ${row.n1} and n₂ = ${row.n2} subjects per Stage-1 arm (Total N = ${row.totalN}; ~${m.expectedStage2ReRandomized} Stage-2 re-randomized non-responders) for ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const isMrt = String(p.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion';
      if (isMrt) {
        return `# R Verification: mHealth Micro-Randomized Trial Power (Liao et al. 2016 / MRTSampleSize)
N <- ${row.totalN}; T_dec <- ${p.decisionPointsT}; tau <- ${p.availabilityTau}; p_rand <- ${p.randomizationProbP}
d_prox <- ${row.effectSize}; q_df <- ${p.trendDegreesQ}; df2 <- N - q_df - 1
lam <- N * T_dec * tau * p_rand * (1 - p_rand) * d_prox^2
f_crit <- qf(1 - ${row.alpha}, df1 = q_df, df2 = df2)
pwr <- 1 - pf(f_crit, df1 = q_df, df2 = df2, ncp = lam)
cat(sprintf("MRT Small-Sample F Power (N=%d, T=%d): %.5f\\n", N, T_dec, pwr))`;
      }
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
      const isMrt = String(p.adaptiveTrialType ?? 'smart_two_stage_dtr') === 'mrt_proximal_excursion';
      return `# Python (SciPy) Verification: ${isMrt ? 'Micro-Randomized Trial (MRT)' : 'Two-Stage SMART DTR'} Power
import numpy as np
from scipy.stats import f, ncf, norm

${
  isMrt
    ? `N, T_dec, tau, p_r, d, q = ${row.totalN}, ${p.decisionPointsT}, ${p.availabilityTau}, ${p.randomizationProbP}, ${row.effectSize}, ${p.trendDegreesQ}
df2 = N - q - 1
lam = N * T_dec * tau * p_r * (1.0 - p_r) * d**2
pwr = 1.0 - ncf.cdf(f.ppf(1.0 - ${row.alpha}, q, df2), q, df2, lam)`
    : `n1, n2, g1, g2, d = ${row.n1}, ${row.n2}, ${p.stage1ResponseRate1}, ${p.stage1ResponseRate2}, ${row.effectSize}
se = np.sqrt((2.0 - g1) / n1 + (2.0 - g2) / n2)
z_crit = norm.ppf(1.0 - ${row.alpha} / 2.0)
pwr = 1.0 - norm.cdf(z_crit - d / se) + norm.cdf(-z_crit - d / se)`
}
print(f"Achieved Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Murphy SA',
        year: 2005,
        title: 'An experimental design for the development of adaptive treatment strategies',
        journal: 'Statistics in Medicine 24(10):1455-1481',
      },
      {
        authors: 'Liao P, Klasnja P, Tewari A, Murphy SA',
        year: 2016,
        title: 'Sample size calculations for micro-randomized trials in mHealth',
        journal: 'Statistics in Medicine 35(12):1944-1971',
      },
      {
        authors: 'Oetting AI, Levy JA, Weiss RD, Murphy SA',
        year: 2011,
        title: 'Statistical methodology for a SMART design in the development of adaptive treatment strategies',
        journal: 'Causality and Psychopathology (Oxford University Press), pp. 179-205',
      },
    ],
  },

  // 10. Lin's Concordance Correlation Coefficient (CCC) & Obuchowski-Rockette Multi-Reader Multi-Case (MRMC) ROC
  {
    id: 'ccc-and-mrmc-diagnostic',
    categoryId: 'domain-diagnostic-agreement',
    nameEn: "Lin's Concordance Correlation (CCC) & Multi-Reader Multi-Case (MRMC) Imaging ROC",
    nameZh: 'Lin 一致性相关系数（CCC）与多阅片者多病例（MRMC 影像 AI）诊断 ROC 样本量',
    summaryEn:
      "Exact Fisher Z_c assay/platform reproducibility sample size for Lin's Concordance Correlation Coefficient ρ_c incorporating location and scale bias (Lin 1989, 1992 Biometrics; epiR::epi.ssccc) and Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) diagnostic imaging ROC study power across J readers and N cases (Obuchowski 1998, 2000; Hillis 2007).",
    summaryZh:
      '覆盖定量检测/数字病理/组学平台重现性评价的金标准 Lin 一致性相关系数（ρ_c：同时惩罚均值偏移与尺度失真，Lin 1989/1992 Biometrics），以及医学影像与放射科 AI 辅助诊断审评核心的多阅片者多病例（MRMC）Obuchowski-Rockette-Hillis 混合效应方差分析 ROC AUC 样本量设计（同时纳入阅片者人数 J 与病例数 N）。',
    formulaLatex:
      '\\sigma_{Z_c}^2 = \\frac{1}{n-2}\\!\\left[\\frac{(1-r^2)\\rho_c^2}{(1-\\rho_c^2)r^2} + \\frac{2\\rho_c^3(1-\\rho_c)u^2}{r(1-\\rho_c^2)^2} - \\frac{\\rho_c^4 u^4}{2r^2(1-\\rho_c^2)^2}\\right], \\; \\operatorname{Var}_{\\text{MRMC}} = \\frac{2}{J}\\!\\left[\\sigma_{\\tau R}^2 + \\sigma_c^2\\big(1-r_1+(J-1)(r_2-r_3)\\big)\\right]',
    supportedTargets: ['sample_size', 'power', 'effect_size'],
    effectParamKey: 'expectedMetric1',
    effectSearchBounds: (p) => [
      Math.min(0.99, Number(p.nullBenchmark0 ?? 0.85) + 0.005),
      0.999,
    ],
    minN1: 8,
    parameters: [
      {
        key: 'studyModality',
        labelEn: 'Diagnostic / Assay Validation Framework',
        labelZh: '定量一致性或影像多阅片者验证模型',
        hintEn: "Lin's Concordance Correlation Coefficient (CCC ρ_c) or Obuchowski-Rockette Multi-Reader Multi-Case (MRMC) ROC",
        hintZh: 'Lin 一致性相关系数（CCC ρ_c 定量方法比对）或 Obuchowski-Rockette 多阅片者多病例（MRMC）影像 ROC 研究',
        type: 'select',
        defaultValue: 'lin_ccc_assay',
        options: [
          {
            value: 'lin_ccc_assay',
            labelEn: "Lin's Concordance Correlation Coefficient ρ_c Assay / Biomarker Equivalence (Lin 1989, 1992)",
            labelZh: 'Lin 一致性相关系数 ρ_c 定量检测/生物标志物一致性验证 (Lin 1989/1992)',
          },
          {
            value: 'mrmc_obuchowski_roc',
            labelEn: 'Multi-Reader Multi-Case (MRMC) Diagnostic Imaging / Radiology AI ROC (Obuchowski 2000 / Hillis 2007)',
            labelZh: '多阅片者多病例 (MRMC) 医学影像 / AI 辅助阅片 ROC AUC 验证 (Obuchowski 2000)',
          },
        ],
      },
      {
        key: 'power',
        labelEn: 'Target Statistical Power (1 - β)',
        labelZh: '目标统计把握度 (1 - β)',
        hintEn: '0.80 or 0.90',
        hintZh: '常用 0.80 或 0.90',
        type: 'number',
        defaultValue: 0.8,
        min: 0.4,
        max: 0.999,
        step: 0.05,
        allowGrid: true,
        hideWhenTarget: 'power',
      },
      {
        key: 'alpha',
        labelEn: 'Significance Level (α)',
        labelZh: '检验水准 (α)',
        hintEn: 'One-sided α = 0.025/0.05 for CCC > ρ_c0; two-sided α = 0.05 for MRMC ΔAUC ≠ 0',
        hintZh: 'CCC 达标单侧检验常取 0.025 或 0.05；MRMC 两组模态差异双侧检验常取 0.05',
        type: 'number',
        defaultValue: 0.05,
        min: 0.001,
        max: 0.25,
        step: 0.005,
        allowGrid: true,
      },
      {
        key: 'nullBenchmark0',
        labelEn: 'Minimum Acceptable CCC (ρ_c0) or Reference Modality AUC (AUC₀)',
        labelZh: '最低可接受 CCC 下界 (ρ_c0) 或对照阅片模态基准 AUC₀',
        hintEn: 'CCC benchmark (e.g. 0.85 or 0.90) in CCC mode; unassisted reader AUC₀ (e.g. 0.78) in MRMC mode',
        hintZh: 'CCC 模式为最低合格一致性标准（如 0.85 或 0.90）；MRMC 模式为无 AI 常规阅片平均 AUC₀（如 0.78）',
        type: 'number',
        defaultValue: 0.85,
        min: 0.4,
        max: 0.99,
        step: 0.02,
        allowGrid: true,
      },
      {
        key: 'expectedMetric1',
        labelEn: 'Expected True CCC (ρ_c1 > ρ_c0) or AI-Assisted Modality AUC (AUC₁)',
        labelZh: '预期真实 CCC (ρ_c1) 或新模态/AI 辅助阅片预期 AUC₁',
        hintEn: 'Expected CCC (e.g. 0.92 or 0.95) in CCC mode; expected Test/AI AUC₁ (e.g. 0.85) in MRMC mode',
        hintZh: 'CCC 模式为预期真实一致性系数（如 0.92）；MRMC 模式为新模态/AI 辅助阅片预期 AUC₁（如 0.85）',
        type: 'number',
        defaultValue: 0.92,
        min: 0.45,
        max: 0.999,
        step: 0.01,
        allowGrid: true,
        hideWhenTarget: 'effect_size',
      },
      {
        key: 'locationShiftU',
        labelEn: 'Standardized Location Shift u = (μ₁ - μ₂) / √(σ₁σ₂)',
        labelZh: '两检测方法标准化均值系统偏移 u = (μ₁ - μ₂) / √(σ₁σ₂)',
        hintEn: '0 = zero systematic mean bias; 0.10–0.25 = minor assay calibration offset',
        hintZh: '0 表示无均值偏移；0.10~0.25 表示两平台间存在轻微系统截距偏移',
        type: 'number',
        defaultValue: 0.1,
        min: 0,
        max: 1.5,
        step: 0.05,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'lin_ccc_assay',
      },
      {
        key: 'scaleShiftV',
        labelEn: 'Scale Ratio v = σ₁ / σ₂',
        labelZh: '两检测方法标准差尺度比值 v = σ₁ / σ₂',
        hintEn: '1.0 = identical precision/dynamic range; e.g. 1.05 or 1.10',
        hintZh: '1.0 表示两平台测量尺度完全一致（如 1.05 表示 5% 尺度拉伸）',
        type: 'number',
        defaultValue: 1.05,
        min: 0.5,
        max: 2.0,
        step: 0.05,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'lin_ccc_assay',
      },
      {
        key: 'numReadersJ',
        labelEn: 'Number of Readers / Radiologists in MRMC Study (J)',
        labelZh: 'MRMC 研究参与阅片医师人数 (J)',
        hintEn: 'FDA MRMC pivotal reader studies typically use J = 8 to 16 independent readers (supports grid "6, 10, 16")',
        hintZh: '多阅片者确证性研究常配置 8~16 名独立阅片医师（支持网格输入如 6, 10, 16 对比阅片人数影响）',
        type: 'number',
        defaultValue: 10,
        min: 3,
        max: 60,
        step: 1,
        allowGrid: true,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'mrmc_obuchowski_roc',
      },
      {
        key: 'ctrlToCaseRatioK',
        labelEn: 'Non-Diseased to Diseased Case Ratio (k = n_neg / n_pos)',
        labelZh: '阴性对照与阳性病例样本配比 (k = n_neg / n_pos)',
        hintEn: '1.0 for 1:1 enriched MRMC reader set, or 2.0 for 2:1 negative:positive cases',
        hintZh: '富集阅片集常用 1.0（1:1 阴阳配比）或 2.0（2:1 阴阳配比）',
        type: 'number',
        defaultValue: 1,
        min: 0.25,
        max: 10,
        step: 0.25,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'mrmc_obuchowski_roc',
      },
      {
        key: 'readerModalityVar',
        labelEn: 'Reader × Modality Interaction Variance (σ²_τR)',
        labelZh: '阅片者 × 诊断模态交互作用方差 (σ²_τR)',
        hintEn: 'Obuchowski (2000) AJR Table 1 benchmarks: 0.0001 (small), 0.0003 (moderate), 0.0008 (large reader heterogeneity)',
        hintZh: 'Obuchowski (2000) 标准经验值：0.0001（小变异）、0.0003（中等阅片差异）、0.0008（大差异）',
        type: 'number',
        defaultValue: 0.0002,
        min: 0,
        max: 0.01,
        step: 0.0001,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'mrmc_obuchowski_roc',
      },
      {
        key: 'corrR1SameReader',
        labelEn: 'Within-Reader Cross-Modality Case Correlation (r₁)',
        labelZh: '同一阅片者不同模态间病例相关性 (r₁)',
        hintEn: 'Obuchowski paired-case benchmark r₁ ≈ 0.47 (paired reading reduces case variance by 1 - r₁)',
        hintZh: 'Obuchowski 经典经验值 r₁ ≈ 0.47（配对阅片可消除 47% 的病例抽样方差）',
        type: 'number',
        defaultValue: 0.47,
        min: 0,
        max: 0.9,
        step: 0.02,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'mrmc_obuchowski_roc',
      },
      {
        key: 'corrR2DiffReaderSameMod',
        labelEn: 'Between-Reader Same-Modality Correlation (r₂) minus Cross-Modality (r₃)',
        labelZh: '不同阅片者同模态与跨模态相关性差值 (r₂ - r₃)',
        hintEn: 'Obuchowski benchmark: r₂ ≈ 0.38, r₃ ≈ 0.35 → r₂ - r₃ ≈ 0.03 (typically 0.00 to 0.08)',
        hintZh: 'Obuchowski 经验值：r₂ ≈ 0.38, r₃ ≈ 0.35 → 差值 r₂ - r₃ ≈ 0.03（通常 0.00 ~ 0.08）',
        type: 'number',
        defaultValue: 0.03,
        min: 0,
        max: 0.3,
        step: 0.01,
        visibleWhen: (v) => String(v.studyModality ?? 'lin_ccc_assay') === 'mrmc_obuchowski_roc',
      },
      {
        key: 'n1',
        labelEn: 'Paired Specimens (Lin CCC n) or Diseased Positive Cases (MRMC n_pos)',
        labelZh: '配对检测样本数（Lin CCC）或阳性患病病例数（MRMC n_pos）',
        hintEn: 'Paired specimens n in CCC mode, or diseased cases n_pos in MRMC mode',
        hintZh: 'CCC 模式下为配对样本数 n；MRMC 模式下为阳性病例数 n_pos（总阅片病例 N = n_pos + n_neg）',
        type: 'number',
        defaultValue: 65,
        min: 8,
        max: 50000,
        step: 5,
        allowGrid: true,
        hideWhenTarget: 'sample_size',
      },
      {
        key: 'dropoutRate',
        labelEn: 'Unreadable Scan / Failed Assay Attrition Rate',
        labelZh: '图像伪影不可读或检测失败剔除率',
        hintEn: '0 to 0.40',
        hintZh: '0 ~ 0.40',
        type: 'number',
        defaultValue: 0,
        min: 0,
        max: 0.5,
        step: 0.05,
      },
    ],
    evaluatePower: (n1Input, params) => {
      const modality = String(params.studyModality ?? 'lin_ccc_assay');
      const alpha = Math.min(0.4, Math.max(1e-8, Number(params.alpha ?? 0.05)));
      const metric0 = Math.min(0.99, Math.max(0.3, Number(params.nullBenchmark0 ?? 0.85)));
      const metric1 = Math.min(0.999, Math.max(metric0 + 0.002, Number(params.expectedMetric1 ?? 0.92)));

      if (modality === 'lin_ccc_assay') {
        const n = Math.max(8, Math.round(n1Input));
        const u = Math.max(0, Number(params.locationShiftU ?? 0.1));
        const v = Math.max(0.2, Number(params.scaleShiftV ?? 1.05));
        const cb = Math.min(1, 2 / (v + 1 / v + u * u));

        const linZVar = (rhoC: number): number => {
          const clampedRho = Math.min(cb * 0.9995, Math.max(0.05, rhoC));
          const r = Math.min(0.9998, clampedRho / cb);
          const oneMinusRho2 = Math.max(1e-9, 1 - clampedRho * clampedRho);
          const term1 = ((1 - r * r) * clampedRho * clampedRho) / (oneMinusRho2 * r * r);
          const term2 =
            (2 * Math.pow(clampedRho, 3) * (1 - clampedRho) * u * u) /
            (r * oneMinusRho2 * oneMinusRho2);
          const term3 =
            (Math.pow(clampedRho, 4) * Math.pow(u, 4)) /
            (2 * r * r * oneMinusRho2 * oneMinusRho2);
          return Math.max(1e-8, (term1 + term2 - term3) / Math.max(2, n - 2));
        };

        const rho1Feasible = Math.min(cb * 0.999, metric1);
        const rho0Feasible = Math.min(rho1Feasible - 0.001, metric0);
        const z0 = 0.5 * Math.log((1 + rho0Feasible) / (1 - rho0Feasible));
        const z1 = 0.5 * Math.log((1 + rho1Feasible) / (1 - rho1Feasible));
        const sd0 = Math.sqrt(linZVar(rho0Feasible));
        const sd1 = Math.sqrt(linZVar(rho1Feasible));
        const zCrit = normalQuantile(1 - alpha);
        const pwr = Math.min(1, Math.max(0, normalCdf((z1 - z0 - zCrit * sd0) / sd1)));

        return {
          power: pwr,
          n1: n,
          totalN: n,
          effectSize: Number(rho1Feasible.toFixed(4)),
          effectLabelEn: "Lin's CCC ρ_c1",
          effectLabelZh: '预期 CCC ρ_c1',
          extraMetrics: {
            biasCorrectionCb: Number(cb.toFixed(4)),
            impliedPearsonR: Number(Math.min(0.9999, rho1Feasible / cb).toFixed(4)),
            nullBenchmarkCcc: Number(rho0Feasible.toFixed(4)),
          },
        };
      }

      // Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) ROC Study
      const nPos = Math.max(8, Math.round(n1Input));
      const ratioK = Math.max(0.2, Number(params.ctrlToCaseRatioK ?? 1));
      const nNeg = Math.max(8, Math.ceil(nPos * ratioK));
      const totalCases = nPos + nNeg;

      const J = Math.max(3, Math.round(Number(params.numReadersJ ?? 10)));
      const varTr = Math.max(0, Number(params.readerModalityVar ?? 0.0002));
      const r1 = Math.min(0.92, Math.max(0, Number(params.corrR1SameReader ?? 0.47)));
      const r2MinusR3 = Math.min(0.4, Math.max(0, Number(params.corrR2DiffReaderSameMod ?? 0.03)));

      const avgAuc = 0.5 * (metric0 + metric1);
      const deltaAuc = Math.abs(metric1 - metric0);
      const q1 = avgAuc / (2 - avgAuc);
      const q2 = (2 * avgAuc * avgAuc) / (1 + avgAuc);
      const varCase =
        (avgAuc * (1 - avgAuc) +
          (nPos - 1) * (q1 - avgAuc * avgAuc) +
          (nNeg - 1) * (q2 - avgAuc * avgAuc)) /
        (nPos * nNeg);

      const msNumFactor = varTr + varCase * (1 - r1 + (J - 1) * r2MinusR3);
      const msTrDenom = Math.max(1e-10, varTr + varCase * Math.max(0.01, 1 - r1 - r2MinusR3));
      const varDiffMrmc = (2 / J) * msNumFactor;

      // Hillis (2007) DDS denominator degrees of freedom for Obuchowski-Rockette F-test
      const df2Hillis = Math.max(2, (J - 1) * Math.pow(msNumFactor / msTrDenom, 2));
      const lambdaF = (deltaAuc * deltaAuc) / Math.max(1e-12, varDiffMrmc);
      const fCrit = fDistQuantile(1 - alpha, 1, df2Hillis);
      const pwr = Math.min(1, Math.max(0, 1 - nonCentralFCdf(fCrit, 1, df2Hillis, lambdaF)));

      // Asymptotic power ceiling if infinite cases were enrolled at fixed J readers
      let maxPowerAtFixedJ = 1.0;
      if (varTr > 1e-10) {
        const lamCeil = (J * deltaAuc * deltaAuc) / (2 * varTr);
        const fCritCeil = fDistQuantile(1 - alpha, 1, J - 1);
        maxPowerAtFixedJ = 1 - nonCentralFCdf(fCritCeil, 1, J - 1, lamCeil);
      }

      return {
        power: pwr,
        n1: nPos,
        n2: nNeg,
        totalN: totalCases,
        effectSize: Number(deltaAuc.toFixed(4)),
        effectLabelEn: 'MRMC ΔAUC',
        effectLabelZh: '多阅片者 ΔAUC',
        extraMetrics: {
          readersJ: J,
          totalReaderCaseReads: J * totalCases * 2,
          hillisDenominatorDf: Number(df2Hillis.toFixed(2)),
          maxPowerInfiniteCasesAtJ: Number(maxPowerAtFixedJ.toFixed(4)),
        },
      };
    },
    generateReport: (row, lang) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isCcc = String(p.studyModality ?? 'lin_ccc_assay') === 'lin_ccc_assay';
      if (lang === 'zh') {
        return isCcc
          ? `依据 Lin 一致性相关系数（Concordance Correlation Coefficient, CCC）精确 Fisher-Z 方差模型（Lin 1989, 1992, Biometrics），在系统均值偏移 u = ${p.locationShiftU}、尺度比 v = ${p.scaleShiftV}（准确度偏差校正因子 C_b = ${m.biasCorrectionCb}）条件下，以单侧 α = ${row.alpha} 检验一致性系数优于最低合格标准 H₀: ρ_c ≤ ${m.nullBenchmarkCcc}（预期真实 ρ_c1 = ${row.effectSize}，隐含 Pearson r = ${m.impliedPearsonR}），共需配对检测样本 N = ${row.totalN} 例，统计把握度达 ${(row.achievedPower * 100).toFixed(2)}%。`
          : `依据多阅片者多病例（MRMC）Obuchowski-Rockette-Hillis 混合效应方差分析 ROC 设计模型（Obuchowski 2000 AJR; Hillis 2007 Stat Med），组织 J = ${m.readersJ} 名独立阅片医师对同一阅片集进行双模态交叉判读（阅片者×模态交互方差 σ²_τR = ${p.readerModalityVar}，同一医师模态间相关性 r₁ = ${p.corrR1SameReader}，Hillis 自由度 df₂ = ${m.hillisDenominatorDf}），在双侧 α = ${row.alpha} 下检出 AUC 从 ${p.nullBenchmark0} 提升至 ${p.expectedMetric1}（ΔAUC = ${row.effectSize}），需阳性患病病例 n₁ = ${row.n1} 例、阴性对照病例 n₂ = ${row.n2} 例（总病例 N = ${row.totalN} 例，总计 ${m.totalReaderCaseReads} 人次阅片；固定 ${m.readersJ} 名阅片者理论最大把握度上限为 ${(Number(m.maxPowerInfiniteCasesAtJ) * 100).toFixed(1)}%），可达把握度 ${(row.achievedPower * 100).toFixed(2)}%。`;
      }
      return isCcc
        ? `Using Lin's (1989, 1992, Biometrics) exact Fisher-Z variance formulation for the Concordance Correlation Coefficient (CCC) with location shift u = ${p.locationShiftU} and scale ratio v = ${p.scaleShiftV} (bias correction factor C_b = ${m.biasCorrectionCb}), testing H₀: ρ_c ≤ ${m.nullBenchmarkCcc} against expected ρ_c1 = ${row.effectSize} (implied Pearson r = ${m.impliedPearsonR}) at one-sided α = ${row.alpha} requires N = ${row.totalN} paired specimens, achieving ${(row.achievedPower * 100).toFixed(2)}% power.`
        : `Following the Obuchowski-Rockette-Hillis Multi-Reader Multi-Case (MRMC) mixed-effects ROC framework (Obuchowski 2000 AJR; Hillis 2007 Stat Med) with J = ${m.readersJ} readers reading both modalities (reader×modality interaction variance σ²_τR = ${p.readerModalityVar}, within-reader correlation r₁ = ${p.corrR1SameReader}, Hillis df₂ = ${m.hillisDenominatorDf}), detecting an AUC improvement from ${p.nullBenchmark0} to ${p.expectedMetric1} (ΔAUC = ${row.effectSize}) at two-sided α = ${row.alpha} requires n₁ = ${row.n1} diseased cases and n₂ = ${row.n2} non-diseased controls (Total N = ${row.totalN} cases, ${m.totalReaderCaseReads} total reads; infinite-case power ceiling at J = ${m.readersJ} is ${(Number(m.maxPowerInfiniteCasesAtJ) * 100).toFixed(1)}%), achieving ${(row.achievedPower * 100).toFixed(2)}% power.`;
    },
    generateRCode: (row) => {
      const p = row.params;
      const m = row.extraMetrics ?? {};
      const isCcc = String(p.studyModality ?? 'lin_ccc_assay') === 'lin_ccc_assay';
      if (isCcc) {
        return `# R Verification: Lin's Concordance Correlation Coefficient Sample Size (Lin 1989, 1992)
n <- ${row.totalN}; rho0 <- ${m.nullBenchmarkCcc}; rho1 <- ${row.effectSize}
u <- ${p.locationShiftU}; cb <- ${m.biasCorrectionCb}
lin_var <- function(rc) {
  r <- min(0.9998, rc / cb)
  ((1 - r^2)*rc^2/((1 - rc^2)*r^2) + 2*rc^3*(1 - rc)*u^2/(r*(1 - rc^2)^2) - rc^4*u^4/(2*r^2*(1 - rc^2)^2)) / (n - 2)
}
z0 <- atanh(rho0); z1 <- atanh(rho1)
pwr <- pnorm((z1 - z0 - qnorm(1 - ${row.alpha}) * sqrt(lin_var(rho0))) / sqrt(lin_var(rho1)))
cat(sprintf("Lin CCC Power (n=%d, rho0=%.3f vs rho1=%.3f): %.5f\\n", n, rho0, rho1, pwr))`;
      }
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
      const isCcc = String(p.studyModality ?? 'lin_ccc_assay') === 'lin_ccc_assay';
      return `# Python (SciPy) Verification: ${isCcc ? "Lin's CCC" : 'Obuchowski-Rockette MRMC ROC'} Power
import numpy as np
from scipy.stats import norm, f, ncf

${
  isCcc
    ? `n, rho0, rho1, u, cb = ${row.totalN}, ${m.nullBenchmarkCcc}, ${row.effectSize}, ${p.locationShiftU}, ${m.biasCorrectionCb}
def lin_var(rc):
    r = min(0.9998, rc / cb)
    return ((1 - r**2)*rc**2/((1 - rc**2)*r**2) + 2*rc**3*(1 - rc)*u**2/(r*(1 - rc**2)**2) - rc**4*u**4/(2*r**2*(1 - rc**2)**2)) / (n - 2)
pwr = norm.cdf((np.arctanh(rho1) - np.arctanh(rho0) - norm.ppf(1 - ${row.alpha}) * np.sqrt(lin_var(rho0))) / np.sqrt(lin_var(rho1)))`
    : `n_pos, n_neg, J = ${row.n1}, ${row.n2}, ${m.readersJ}
A = 0.5 * (${p.nullBenchmark0} + ${p.expectedMetric1})
dA = abs(${p.expectedMetric1} - ${p.nullBenchmark0})
q1, q2 = A / (2 - A), 2 * A**2 / (1 + A)
var_c = (A*(1 - A) + (n_pos - 1)*(q1 - A**2) + (n_neg - 1)*(q2 - A**2)) / (n_pos * n_neg)
var_diff = (2.0 / J) * (${p.readerModalityVar} + var_c * (1 - ${p.corrR1SameReader} + (J - 1) * ${p.corrR2DiffReaderSameMod}))
df2 = ${m.hillisDenominatorDf}
pwr = 1.0 - ncf.cdf(f.ppf(1.0 - ${row.alpha}, 1, df2), 1, df2, dA**2 / var_diff)`
}
print(f"Achieved Power: {pwr:.5f}")`;
    },
    references: [
      {
        authors: 'Lin LI-K',
        year: 1989,
        title: 'A concordance correlation coefficient to evaluate reproducibility',
        journal: 'Biometrics 45(1):255-268',
      },
      {
        authors: 'Obuchowski NA',
        year: 2000,
        title: 'Sample size tables for receiver operating characteristic studies',
        journal: 'American Journal of Roentgenology 175(3):603-608',
      },
      {
        authors: 'Hillis SL',
        year: 2007,
        title: 'A comparison of denominator degrees of freedom methods for multiple observer ROC analysis',
        journal: 'Statistics in Medicine 26(3):596-619',
      },
    ],
  },
];
