import { DeterministicRng } from '../math/distributions';

export interface EffectSizeConversionResult {
  continuous: {
    cohenD: number;
    cohenF: number;
    pointBiserialR: number;
    etaSquared: number;
    chinnLogOddsRatio: number;
    chinnOddsRatio: number;
  };
  binary: {
    pTreat: number;
    pCtrl: number;
    riskDifference: number;
    riskRatio: number;
    oddsRatio: number;
    cohenArcsineH: number;
    numberNeededToTreat: number | null;
  };
}

export interface PermutedBlockRow {
  seqNo: number;
  subjectCode: string;
  stratum: string;
  blockId: string;
  arm: 'Treatment (T)' | 'Control (C)';
}

export interface PermutedBlockScheduleResult {
  totalSubjects: number;
  ratioTreat: number;
  ratioCtrl: number;
  blockSize: number;
  strataCount: number;
  seed: number;
  rows: PermutedBlockRow[];
  csv: string;
}

/**
 * Deterministic standardized & binary clinical/omics effect-size conversions
 * References: Cohen (1988), Statistical Power Analysis (2nd ed.); Chinn (2000), Stat Med 19:3127-3131.
 */
export function convertEffectSizes(input: {
  cohenD?: number;
  pTreat?: number;
  pCtrl?: number;
}): EffectSizeConversionResult {
  const dVal = Number.isFinite(input.cohenD) ? Number(input.cohenD) : 0.5;
  const cohenF = 0.5 * Math.abs(dVal);
  const pointBiserialR = dVal / Math.sqrt(dVal * dVal + 4);
  const etaSquared = (cohenF * cohenF) / (1 + cohenF * cohenF);
  const chinnLogOddsRatio = (dVal * Math.PI) / Math.sqrt(3);
  const chinnOddsRatio = Math.exp(chinnLogOddsRatio);

  const p1 = Math.min(0.999, Math.max(0.001, Number.isFinite(input.pTreat) ? Number(input.pTreat) : 0.7));
  const p2 = Math.min(0.999, Math.max(0.001, Number.isFinite(input.pCtrl) ? Number(input.pCtrl) : 0.5));
  const riskDifference = p1 - p2;
  const riskRatio = p1 / p2;
  const oddsRatio = (p1 / (1 - p1)) / (p2 / (1 - p2));
  const cohenArcsineH = 2 * Math.asin(Math.sqrt(p1)) - 2 * Math.asin(Math.sqrt(p2));
  const numberNeededToTreat =
    Math.abs(riskDifference) > 1e-9 ? Math.ceil(1 / Math.abs(riskDifference)) : null;

  return {
    continuous: {
      cohenD: Number(dVal.toFixed(6)),
      cohenF: Number(cohenF.toFixed(6)),
      pointBiserialR: Number(pointBiserialR.toFixed(6)),
      etaSquared: Number(etaSquared.toFixed(6)),
      chinnLogOddsRatio: Number(chinnLogOddsRatio.toFixed(6)),
      chinnOddsRatio: Number(chinnOddsRatio.toFixed(6)),
    },
    binary: {
      pTreat: Number(p1.toFixed(6)),
      pCtrl: Number(p2.toFixed(6)),
      riskDifference: Number(riskDifference.toFixed(6)),
      riskRatio: Number(riskRatio.toFixed(6)),
      oddsRatio: Number(oddsRatio.toFixed(6)),
      cohenArcsineH: Number(cohenArcsineH.toFixed(6)),
      numberNeededToTreat,
    },
  };
}

/**
 * Deterministic reproducible stratified permuted-block randomization schedule generator
 */
export function generatePermutedBlockSchedule(input: {
  totalSubjects?: number;
  ratioTreat?: number;
  ratioCtrl?: number;
  blockMultiplier?: number;
  strataCount?: number;
  seed?: number;
}): PermutedBlockScheduleResult {
  const nTotal = Math.min(2000, Math.max(4, Math.round(input.totalSubjects ?? 48)));
  const rT = Math.max(1, Math.round(input.ratioTreat ?? 1));
  const rC = Math.max(1, Math.round(input.ratioCtrl ?? 1));
  const mult = Math.max(1, Math.round(input.blockMultiplier ?? 2));
  const sCnt = Math.min(12, Math.max(1, Math.round(input.strataCount ?? 2)));
  const seed = Math.max(1, Math.round(input.seed ?? 20261231));

  const blockSize = (rT + rC) * mult;
  const perStratum = Math.ceil(nTotal / sCnt);
  const rng = new DeterministicRng(seed);

  const rows: PermutedBlockRow[] = [];
  let globalSeq = 1;
  let blockCounter = 1;

  for (let s = 1; s <= sCnt; s++) {
    let generatedInStratum = 0;
    while (generatedInStratum < perStratum && rows.length < nTotal) {
      const blockTemplate: Array<'Treatment (T)' | 'Control (C)'> = [];
      for (let m = 0; m < mult; m++) {
        for (let i = 0; i < rT; i++) blockTemplate.push('Treatment (T)');
        for (let i = 0; i < rC; i++) blockTemplate.push('Control (C)');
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
          subjectCode: `SUBJ-${String(globalSeq).padStart(4, '0')}`,
          stratum: sCnt === 1 ? 'Unstratified' : `S${s}`,
          blockId: `B${blockCounter}`,
          arm,
        });
        globalSeq++;
        generatedInStratum++;
      }
      blockCounter++;
    }
  }

  const header = 'SeqNo,SubjectID,Stratum,BlockID,AssignedArm';
  const body = rows.map(
    (r) => `${r.seqNo},${r.subjectCode},${r.stratum},${r.blockId},"${r.arm}"`
  );

  return {
    totalSubjects: nTotal,
    ratioTreat: rT,
    ratioCtrl: rC,
    blockSize,
    strataCount: sCnt,
    seed,
    rows,
    csv: [header, ...body].join('\n'),
  };
}
