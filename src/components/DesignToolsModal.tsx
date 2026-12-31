import { useMemo, useState, type RefObject } from 'react';
import { DeterministicRng } from '../engine/math/distributions';
import type { Language } from '../engine/types';
import { getUiText } from '../i18n/locales';

interface DesignToolsModalProps {
  dialogRef: RefObject<HTMLDialogElement | null>;
  lang: Language;
}

interface RandomizationRow {
  seqNo: number;
  subjectCode: string;
  stratum: string;
  blockId: number;
  arm: string;
}

export function DesignToolsModal({ dialogRef, lang }: DesignToolsModalProps) {
  const ui = getUiText(lang);
  const [toolTab, setToolTab] = useState<'randomization' | 'effect_converter'>('randomization');

  // Permuted-Block Randomization state
  const [totalSubjects, setTotalSubjects] = useState(48);
  const [ratioTreat, setRatioTreat] = useState(1);
  const [ratioCtrl, setRatioCtrl] = useState(1);
  const [blockMultiplier, setBlockMultiplier] = useState(2);
  const [strataCount, setStrataCount] = useState(2);
  const [rngSeed, setRngSeed] = useState(20261230);

  // Effect-Size Converter state
  const [cohenD, setCohenD] = useState(0.5);
  const [pTreat, setPTreat] = useState(0.7);
  const [pCtrl, setPCtrl] = useState(0.5);

  const unitSize = Math.max(1, Math.round(ratioTreat)) + Math.max(1, Math.round(ratioCtrl));
  const blockSize = unitSize * Math.max(1, Math.round(blockMultiplier));

  const randRows = useMemo<RandomizationRow[]>(() => {
    const rng = new DeterministicRng(Math.max(1, Math.round(rngSeed)));
    const nTotal = Math.min(2000, Math.max(4, Math.round(totalSubjects)));
    const sCnt = Math.min(12, Math.max(1, Math.round(strataCount)));
    const rT = Math.max(1, Math.round(ratioTreat));
    const rC = Math.max(1, Math.round(ratioCtrl));
    const mult = Math.max(1, Math.round(blockMultiplier));
    const perStratum = Math.ceil(nTotal / sCnt);

    const rows: RandomizationRow[] = [];
    let globalSeq = 1;
    let blockCounter = 1;

    for (let s = 1; s <= sCnt; s++) {
      let generatedInStratum = 0;
      while (generatedInStratum < perStratum && rows.length < nTotal) {
        const blockTemplate: string[] = [];
        for (let m = 0; m < mult; m++) {
          for (let i = 0; i < rT; i++) blockTemplate.push(ui.toolsArmTreatment);
          for (let i = 0; i < rC; i++) blockTemplate.push(ui.toolsArmControl);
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
            stratum: sCnt === 1 ? ui.toolsUnstratified : `S${s}`,
            blockId: blockCounter,
            arm,
          });
          globalSeq++;
          generatedInStratum++;
        }
        blockCounter++;
      }
    }
    return rows;
  }, [
    totalSubjects,
    ratioTreat,
    ratioCtrl,
    blockMultiplier,
    strataCount,
    rngSeed,
    ui.toolsArmTreatment,
    ui.toolsArmControl,
    ui.toolsUnstratified,
  ]);

  const handleDownloadRandomizationCsv = () => {
    const header = 'SeqNo,SubjectID,Stratum,BlockID,AssignedArm';
    const body = randRows.map(
      (r) => `${r.seqNo},${r.subjectCode},${r.stratum},B${r.blockId},"${r.arm}"`
    );
    const blob = new Blob([[header, ...body].join('\n')], {
      type: 'text/csv;charset=utf-8',
    });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `pareto-randomization-seed-${rngSeed}.csv`;
    a.click();
    URL.revokeObjectURL(url);
  };

  const dVal = Number.isFinite(cohenD) ? cohenD : 0.5;
  const cohenF = 0.5 * Math.abs(dVal);
  const pointBiserialR = dVal / Math.sqrt(dVal * dVal + 4);
  const etaSq = (cohenF * cohenF) / (1 + cohenF * cohenF);
  const logOrChinn = (dVal * Math.PI) / Math.sqrt(3);
  const orChinn = Math.exp(logOrChinn);

  const p1 = Math.min(0.999, Math.max(0.001, Number(pTreat) || 0.7));
  const p2 = Math.min(0.999, Math.max(0.001, Number(pCtrl) || 0.5));
  const riskDiff = p1 - p2;
  const riskRatio = p1 / p2;
  const oddsRatio = p1 / (1 - p1) / (p2 / (1 - p2));
  const cohenH = 2 * Math.asin(Math.sqrt(p1)) - 2 * Math.asin(Math.sqrt(p2));
  const nnt =
    Math.abs(riskDiff) < 1e-9 ? Number.POSITIVE_INFINITY : Math.ceil(1 / Math.abs(riskDiff));

  return (
    <dialog ref={dialogRef} aria-labelledby="design-tools-dialog-title">
      <div className="dialog-inner">
        <div className="dialog-header">
          <h1 id="design-tools-dialog-title">{ui.toolsDialogTitle}</h1>
          <form method="dialog">
            <button value="close" className="btn-secondary btn-compact">
              {ui.closeBtn}
            </button>
          </form>
        </div>

        <div className="dialog-body">
          <div
            className="tab-bar"
            role="tablist"
            aria-label="Design Tools Tabs"
            style={{ marginBlockEnd: '1rem' }}
          >
            <button
              type="button"
              role="tab"
              aria-selected={toolTab === 'randomization'}
              className="tab-btn"
              onClick={() => setToolTab('randomization')}
            >
              {ui.toolsTabRandomization}
            </button>
            <button
              type="button"
              role="tab"
              aria-selected={toolTab === 'effect_converter'}
              className="tab-btn"
              onClick={() => setToolTab('effect_converter')}
            >
              {ui.toolsTabEffectConverter}
            </button>
          </div>

          {toolTab === 'randomization' ? (
            <div role="tabpanel">
              <div
                style={{
                  display: 'grid',
                  gridTemplateColumns: 'repeat(auto-fit, minmax(155px, 1fr))',
                  gap: '0.75rem',
                  marginBlockEnd: '1rem',
                }}
              >
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-total-n">
                    {ui.toolsTotalSubjects}
                  </label>
                  <input
                    id="rand-total-n"
                    type="number"
                    min={4}
                    max={2000}
                    className="field-control"
                    value={totalSubjects}
                    onChange={(e) => setTotalSubjects(Number(e.target.value))}
                  />
                </div>
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-ratio-t">
                    {ui.toolsTreatRatio}
                  </label>
                  <input
                    id="rand-ratio-t"
                    type="number"
                    min={1}
                    max={6}
                    className="field-control"
                    value={ratioTreat}
                    onChange={(e) => setRatioTreat(Number(e.target.value))}
                  />
                </div>
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-ratio-c">
                    {ui.toolsCtrlRatio}
                  </label>
                  <input
                    id="rand-ratio-c"
                    type="number"
                    min={1}
                    max={6}
                    className="field-control"
                    value={ratioCtrl}
                    onChange={(e) => setRatioCtrl(Number(e.target.value))}
                  />
                </div>
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-block-mult">
                    {ui.toolsBlockMult(blockSize)}
                  </label>
                  <input
                    id="rand-block-mult"
                    type="number"
                    min={1}
                    max={6}
                    className="field-control"
                    value={blockMultiplier}
                    onChange={(e) => setBlockMultiplier(Number(e.target.value))}
                  />
                </div>
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-strata">
                    {ui.toolsStrataCount}
                  </label>
                  <input
                    id="rand-strata"
                    type="number"
                    min={1}
                    max={12}
                    className="field-control"
                    value={strataCount}
                    onChange={(e) => setStrataCount(Number(e.target.value))}
                  />
                </div>
                <div className="field-group">
                  <label className="field-label" htmlFor="rand-seed">
                    {ui.toolsSeed}
                  </label>
                  <input
                    id="rand-seed"
                    type="number"
                    className="field-control"
                    value={rngSeed}
                    onChange={(e) => setRngSeed(Number(e.target.value))}
                  />
                </div>
              </div>

              <div
                style={{
                  display: 'flex',
                  justifyContent: 'space-between',
                  alignItems: 'center',
                  marginBlockEnd: '0.75rem',
                  flexWrap: 'wrap',
                  gap: '0.5rem',
                }}
              >
                <span className="muted-caption">
                  {ui.toolsGeneratedSummary(randRows.length, ratioTreat, ratioCtrl, blockSize)}
                </span>
                <button
                  type="button"
                  className="btn-primary btn-compact"
                  onClick={handleDownloadRandomizationCsv}
                >
                  {ui.toolsExportCsvBtn}
                </button>
              </div>

              <div className="table-scroll" style={{ maxBlockSize: '280px' }}>
                <table className="data-table">
                  <thead>
                    <tr>
                      <th>#</th>
                      <th>{ui.toolsColSubjectId}</th>
                      <th>{ui.toolsColStratum}</th>
                      <th>{ui.toolsColBlock}</th>
                      <th>{ui.toolsColArm}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {randRows.slice(0, 120).map((r) => (
                      <tr key={r.seqNo}>
                        <td className="mono">{r.seqNo}</td>
                        <td className="mono">{r.subjectCode}</td>
                        <td>{r.stratum}</td>
                        <td className="mono">B{r.blockId}</td>
                        <td style={{ fontWeight: 600 }}>{r.arm}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </div>
          ) : (
            <div role="tabpanel" style={{ display: 'grid', gap: '1.1rem' }}>
              <div className="report-card">
                <div style={{ fontWeight: 700, marginBlockEnd: '0.65rem' }}>
                  {ui.toolsContinuousHeading}
                </div>
                <div
                  className="field-group"
                  style={{ maxInlineSize: '280px', marginBlockEnd: '0.75rem' }}
                >
                  <label className="field-label" htmlFor="conv-cohen-d">
                    {ui.toolsInputCohenD}
                  </label>
                  <input
                    id="conv-cohen-d"
                    type="number"
                    step={0.05}
                    className="field-control"
                    value={cohenD}
                    onChange={(e) => setCohenD(Number(e.target.value))}
                  />
                </div>
                <div className="kpi-strip">
                  <div className="kpi-card">
                    <div className="kpi-label">ANOVA / DOE Cohen&apos;s f</div>
                    <div className="kpi-value mono">{cohenF.toFixed(4)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">Correlation r (Point-Biserial)</div>
                    <div className="kpi-value mono">{pointBiserialR.toFixed(4)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">Variance Explained η²</div>
                    <div className="kpi-value mono">{etaSq.toFixed(4)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">Equivalent OR (exp(d·π/√3))</div>
                    <div className="kpi-value mono">{orChinn.toFixed(3)}</div>
                  </div>
                </div>
              </div>

              <div className="report-card">
                <div style={{ fontWeight: 700, marginBlockEnd: '0.65rem' }}>
                  {ui.toolsBinaryHeading}
                </div>
                <div
                  style={{
                    display: 'flex',
                    gap: '0.85rem',
                    flexWrap: 'wrap',
                    marginBlockEnd: '0.75rem',
                  }}
                >
                  <div className="field-group" style={{ minInlineSize: '180px' }}>
                    <label className="field-label" htmlFor="conv-p1">
                      {ui.toolsInputP1}
                    </label>
                    <input
                      id="conv-p1"
                      type="number"
                      min={0.001}
                      max={0.999}
                      step={0.02}
                      className="field-control"
                      value={pTreat}
                      onChange={(e) => setPTreat(Number(e.target.value))}
                    />
                  </div>
                  <div className="field-group" style={{ minInlineSize: '180px' }}>
                    <label className="field-label" htmlFor="conv-p2">
                      {ui.toolsInputP2}
                    </label>
                    <input
                      id="conv-p2"
                      type="number"
                      min={0.001}
                      max={0.999}
                      step={0.02}
                      className="field-control"
                      value={pCtrl}
                      onChange={(e) => setPCtrl(Number(e.target.value))}
                    />
                  </div>
                </div>
                <div className="kpi-strip">
                  <div className="kpi-card">
                    <div className="kpi-label">{ui.toolsRiskDiff}</div>
                    <div className="kpi-value mono">
                      {riskDiff >= 0 ? `+${riskDiff.toFixed(4)}` : riskDiff.toFixed(4)}
                    </div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">{ui.toolsRiskRatio}</div>
                    <div className="kpi-value mono">{riskRatio.toFixed(3)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">{ui.toolsOddsRatio}</div>
                    <div className="kpi-value mono">{oddsRatio.toFixed(3)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">Arcsine Cohen&apos;s h</div>
                    <div className="kpi-value mono">{cohenH.toFixed(4)}</div>
                  </div>
                  <div className="kpi-card">
                    <div className="kpi-label">{ui.toolsNnt}</div>
                    <div className="kpi-value mono">{Number.isFinite(nnt) ? nnt : '∞'}</div>
                  </div>
                </div>
              </div>
            </div>
          )}
        </div>
      </div>
    </dialog>
  );
}
