import {
  gaussLegendreIntegrate,
  normalCdf,
  normalPdf,
  normalQuantile,
} from '../math/distributions';

export type SpendingType = 'obrien_fleming' | 'pocock' | 'hwang_shih_decani';

/**
 * Lan & DeMets (1983) cumulative alpha spending function alpha*(t) for t in [0, 1]
 */
export function cumulativeAlphaSpending(
  t: number,
  alpha: number,
  type: SpendingType,
  gamma = -4
): number {
  if (t <= 0) return 0;
  if (t >= 1) return alpha;
  if (type === 'obrien_fleming') {
    const z = normalQuantile(1 - alpha / 2);
    return Math.min(alpha, 2 * (1 - normalCdf(z / Math.sqrt(t))));
  }
  if (type === 'pocock') {
    return alpha * Math.log(1 + (Math.E - 1) * t);
  }
  // Hwang-Shih-DeCani (1990)
  if (Math.abs(gamma) < 1e-6) return alpha * t;
  return (alpha * (1 - Math.exp(-gamma * t))) / (1 - Math.exp(-gamma));
}

export interface GroupSequentialStage {
  stage: number;
  infoFraction: number;
  cumAlpha: number;
  incAlpha: number;
  efficacyZ: number;
}

export interface GroupSequentialDesignSummary {
  stages: GroupSequentialStage[];
  inflationFactor: number;
  expectedRatioH0: number;
  expectedRatioH1: number;
}

/**
 * Compute Group-Sequential Efficacy Boundaries & Sample Size Inflation Factor
 * using recursive numerical quadrature of standard Brownian motion increments (Armitage, McPherson & Rowe 1969; Jennison & Turnbull 2000)
 */
export function computeGroupSequentialDesign(
  kStages: number,
  alpha: number,
  twoSided: boolean,
  spendingType: SpendingType,
  targetPower = 0.8
): GroupSequentialDesignSummary {
  const K = Math.min(10, Math.max(1, Math.round(kStages)));
  const effAlpha = twoSided ? alpha : alpha * 2; // Map one-sided alpha via symmetric upper tail
  if (K === 1) {
    const z1 = normalQuantile(1 - (twoSided ? alpha / 2 : alpha));
    return {
      stages: [
        {
          stage: 1,
          infoFraction: 1,
          cumAlpha: alpha,
          incAlpha: alpha,
          efficacyZ: Number(z1.toFixed(4)),
        },
      ],
      inflationFactor: 1,
      expectedRatioH0: 1,
      expectedRatioH1: 1,
    };
  }

  // Discretized recursive Brownian motion density grid on standardized scale B(t_k) = sqrt(t_k) * Z_k
  const M = 160;
  let prevT = 0;
  let gridX: number[] = [0];
  let gridWeights: number[] = [1]; // point mass at B(0) = 0

  const stages: GroupSequentialStage[] = [];
  let prevCumAlpha = 0;

  for (let k = 1; k <= K; k++) {
    const tk = k / K;
    const dt = tk - prevT;
    const sdStep = Math.sqrt(dt);
    const targetCum = cumulativeAlphaSpending(tk, effAlpha, spendingType);
    const targetOneTailInc = Math.max(
      1e-9,
      twoSided ? 0.5 * (targetCum - prevCumAlpha) : 0.5 * (targetCum - prevCumAlpha)
    );
    const actualIncDisplay = twoSided ? 2 * targetOneTailInc : targetOneTailInc;

    // Probability of crossing upper boundary b_k = c_k * sqrt(tk) at stage k from surviving paths
    const tailExceedProb = (ck: number): number => {
      const bk = ck * Math.sqrt(tk);
      let prob = 0;
      for (let i = 0; i < gridX.length; i++) {
        const w = gridWeights[i];
        prob += w * (1 - normalCdf((bk - gridX[i]) / sdStep));
      }
      return prob;
    };

    // Bisection for stage k Z-boundary c_k
    let lo = 0.5;
    let hi = 8.5;
    for (let iter = 0; iter < 55; iter++) {
      const mid = 0.5 * (lo + hi);
      if (tailExceedProb(mid) > targetOneTailInc) lo = mid;
      else hi = mid;
    }
    const ck = 0.5 * (lo + hi);
    const bk = ck * Math.sqrt(tk);

    stages.push({
      stage: k,
      infoFraction: Number(tk.toFixed(4)),
      cumAlpha: Number(
        (twoSided ? targetCum : 0.5 * targetCum).toFixed(5)
      ),
      incAlpha: Number(actualIncDisplay.toFixed(5)),
      efficacyZ: Number(ck.toFixed(4)),
    });

    // Propagate surviving density inside (-bk, bk) (or (-inf, bk) for one-sided) to next stage
    if (k < K) {
      const upper = bk;
      const lower = twoSided ? -bk : -6.5 * Math.sqrt(tk);
      const h = (upper - lower) / M;
      const nextX: number[] = [];
      const nextW: number[] = [];
      for (let j = 0; j < M; j++) {
        const xMid = lower + (j + 0.5) * h;
        let density = 0;
        for (let i = 0; i < gridX.length; i++) {
          density +=
            (gridWeights[i] / sdStep) * normalPdf((xMid - gridX[i]) / sdStep);
        }
        nextX.push(xMid);
        nextW.push(density * h);
      }
      gridX = nextX;
      gridWeights = nextW;
    }
    prevT = tk;
    prevCumAlpha = targetCum;
  }

  // Evaluate overall power for drift delta (where fixed-sample drift is z_alpha + z_beta)
  const evaluateSequentialPowerAndAsn = (
    drift: number
  ): { power: number; asnRatio: number } => {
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
        const lowerCross = twoSided
          ? normalCdf((-bk - (gX[i] + meanShift)) / sdStep)
          : 0;
        stageCross += gW[i] * (upperCross + lowerCross);
      }

      totalPower += stageCross;
      if (k < K - 1) {
        asn += tk * stageCross;
        survivedProb -= stageCross;

        const upper = bk;
        const lower = twoSided ? -bk : -6.5 * Math.sqrt(tk) + drift * tk;
        const h = (upper - lower) / M;
        const nextX: number[] = [];
        const nextW: number[] = [];
        for (let j = 0; j < M; j++) {
          const xMid = lower + (j + 0.5) * h;
          let dens = 0;
          for (let i = 0; i < gX.length; i++) {
            dens +=
              (gW[i] / sdStep) *
              normalPdf((xMid - (gX[i] + meanShift)) / sdStep);
          }
          nextX.push(xMid);
          nextW.push(dens * h);
        }
        gX = nextX;
        gW = nextW;
      } else {
        asn += 1.0 * Math.max(0, survivedProb);
      }
      pT = tk;
    }

    return { power: Math.min(1, Math.max(0, totalPower)), asnRatio: asn };
  };

  const zFixedAlpha = normalQuantile(twoSided ? 1 - alpha / 2 : 1 - alpha);
  const zBeta = normalQuantile(targetPower);
  const fixedDrift = zFixedAlpha + zBeta;

  // Solve for sequential drift achieving targetPower
  let dLo = fixedDrift * 0.85;
  let dHi = fixedDrift * 1.45;
  for (let iter = 0; iter < 45; iter++) {
    const mid = 0.5 * (dLo + dHi);
    if (evaluateSequentialPowerAndAsn(mid).power < targetPower) dLo = mid;
    else dHi = mid;
  }
  const seqDrift = 0.5 * (dLo + dHi);
  const inflationFactor = Math.pow(seqDrift / fixedDrift, 2);
  const h0Stats = evaluateSequentialPowerAndAsn(0);
  const h1Stats = evaluateSequentialPowerAndAsn(seqDrift);

  return {
    stages,
    inflationFactor: Number(inflationFactor.toFixed(5)),
    expectedRatioH0: Number((h0Stats.asnRatio * inflationFactor).toFixed(4)),
    expectedRatioH1: Number((h1Stats.asnRatio * inflationFactor).toFixed(4)),
  };
}

/**
 * Bayesian Assurance (O'Hagan & Stevens 2001):
 * Expected unconditional probability of trial success integrating frequentist Power(theta)
 * over a Normal prior theta ~ N(priorMean, priorSd^2) via 32-point Gauss-Legendre quadrature
 */
export function computeNormalPriorAssurance(
  powerOfEffect: (theta: number) => number,
  priorMean: number,
  priorSd: number
): number {
  if (priorSd <= 1e-9) return powerOfEffect(priorMean);
  const lo = priorMean - 6 * priorSd;
  const hi = priorMean + 6 * priorSd;
  const val = gaussLegendreIntegrate(
    (theta) => {
      const z = (theta - priorMean) / priorSd;
      return powerOfEffect(theta) * (normalPdf(z) / priorSd);
    },
    lo,
    hi,
    6
  );
  return Math.min(1, Math.max(0, val));
}

/**
 * Conditional Power & Adaptive Sample Size Reestimation (Lan, Simon & Halperin 1982; Proschan, Lan & Wittes 2006)
 * Given interim test statistic z1 at information fraction t in (0, 1), and future drift thetaFinal = E[Z_final]:
 * CP(z1, t, theta) = Phi( (z1 * sqrt(t) + theta * (1 - t) - z_crit) / sqrt(1 - t) )
 */
export function computeConditionalPower(params: {
  zInterim: number;
  infoFraction: number;
  alphaOneSided: number;
  driftAssumption: 'observed_trend' | 'design_alternative' | 'null_trend';
  designTotalDrift?: number;
}): number {
  const { zInterim, infoFraction, alphaOneSided, driftAssumption, designTotalDrift = 2.8 } =
    params;
  const t = Math.min(0.999, Math.max(0.001, infoFraction));
  const zCrit = normalQuantile(1 - alphaOneSided);

  let drift = 0;
  if (driftAssumption === 'observed_trend') {
    drift = zInterim / Math.sqrt(t);
  } else if (driftAssumption === 'design_alternative') {
    drift = designTotalDrift;
  } else {
    drift = 0;
  }

  const arg = (zInterim * Math.sqrt(t) + drift * (1 - t) - zCrit) / Math.sqrt(1 - t);
  return Math.min(1, Math.max(0, normalCdf(arg)));
}

/**
 * Cluster-Randomized Parallel Design Effect (Eldridge, Ashby & Kerry 2006)
 * Accounts for intracluster correlation (ICC = rho) and varying cluster sizes (coefficient of variation = cvClusterSize)
 */
export function computeClusterDesignEffect(
  clusterSize: number,
  icc: number,
  cvClusterSize = 0
): number {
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
export function computeHusseyHughesSe(
  clustersK: number,
  stepsS: number,
  mPerPeriod: number,
  sigma: number,
  icc: number
): number {
  const K = Math.max(2, clustersK);
  const S = Math.max(2, Math.round(stepsS));
  const m = Math.max(1, mPerPeriod);
  const rho = Math.min(0.999, Math.max(0, icc));
  const sigma2 = sigma * sigma;

  const num =
    12 * S * sigma2 * (1 - rho) * (1 - rho + (S + 1) * m * rho);
  const den =
    K * m * (S * S - 1) * (2 * (1 - rho) + (S + 2) * m * rho);
  return Math.sqrt(Math.max(1e-18, num / Math.max(1e-12, den)));
}

/**
 * Ratio of total observations N_SW = K*(S+1)*m required in a Stepped-Wedge CRT
 * relative to total N_ind of an individually randomized 2-arm parallel trial
 */
export function computeSteppedWedgeMultiplier(
  steps: number,
  subjectsPerClusterPeriod: number,
  icc: number
): number {
  const S = Math.max(2, Math.round(steps));
  const m = Math.max(1, subjectsPerClusterPeriod);
  const rho = Math.min(0.999, Math.max(0, icc));
  return (
    (3 * S * (1 - rho) * (1 - rho + (S + 1) * m * rho)) /
    ((S - 1) * (2 * (1 - rho) + (S + 2) * m * rho))
  );
}
