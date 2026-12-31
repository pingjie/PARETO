import { Download } from 'lucide-react';
import { useId, useRef, useState } from 'react';
import type { Language, PowerCurveSeries } from '../engine/types';
import { getUiText } from '../i18n/locales';

// Material 3 Google Blue + Okabe-Ito colorblind-safe scientific palette (zero purple)
const SERIES_COLORS = [
  '#0b57d0',
  '#146c2e',
  '#d97706',
  '#00639b',
  '#b3261e',
  '#444746',
];

interface PowerCurveChartProps {
  curves: PowerCurveSeries[];
  targetPower?: number;
  lang: Language;
}

export function PowerCurveChart({
  curves,
  targetPower = 0.8,
  lang,
}: PowerCurveChartProps) {
  const ui = getUiText(lang);
  const svgRef = useRef<SVGSVGElement | null>(null);
  const titleId = useId();
  const [hoverInfo, setHoverInfo] = useState<{
    seriesLabel: string;
    n: number;
    power: number;
    x: number;
    y: number;
  } | null>(null);

  if (!curves.length || !curves[0].points.length) {
    return null;
  }

  const allPoints = curves.flatMap((c) => c.points);
  const minN = Math.min(...allPoints.map((p) => p.n));
  const maxN = Math.max(minN + 2, ...allPoints.map((p) => p.n));

  const width = 760;
  const height = 340;
  const padLeft = 58;
  const padRight = 24;
  const padTop = 22;
  const padBottom = 46;
  const plotW = width - padLeft - padRight;
  const plotH = height - padTop - padBottom;

  const xScale = (n: number) =>
    padLeft + ((n - minN) / Math.max(1, maxN - minN)) * plotW;
  const yScale = (pwr: number) =>
    padTop + (1 - Math.min(1, Math.max(0, pwr))) * plotH;

  const xTicks = Array.from({ length: 6 }, (_, i) =>
    Math.round(minN + ((maxN - minN) * i) / 5)
  );
  const yTicks = [0, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0];

  const handleDownloadSvg = () => {
    if (!svgRef.current) return;
    const serializer = new XMLSerializer();
    const source = serializer.serializeToString(svgRef.current);
    const blob = new Blob([source], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = 'pareto-power-curve.svg';
    a.click();
    URL.revokeObjectURL(url);
  };

  return (
    <div className="chart-panel">
      <div className="chart-header">
        <div>
          <h3 className="section-subtitle">{ui.chartTitle}</h3>
          <p className="muted-caption">{ui.chartSubtitle}</p>
        </div>
        <button
          type="button"
          id="export-svg-curve-btn"
          className="btn-tonal btn-compact"
          onClick={handleDownloadSvg}
        >
          <Download size={15} aria-hidden="true" />
          <span>{ui.exportSvgBtn}</span>
        </button>
      </div>

      <div className="svg-chart-container">
        <svg
          ref={svgRef}
          viewBox={`0 0 ${width} ${height}`}
          role="img"
          aria-labelledby={titleId}
          className="power-svg"
        >
          <title id={titleId}>{ui.chartTitle}</title>

          {/* Horizontal grid lines */}
          {yTicks.map((yt) => {
            const y = yScale(yt);
            return (
              <g key={yt}>
                <line
                  x1={padLeft}
                  y1={y}
                  x2={width - padRight}
                  y2={y}
                  stroke="currentColor"
                  strokeOpacity={yt === 0.8 || yt === 0.9 ? 0.22 : 0.1}
                  strokeDasharray={yt === 0 ? undefined : '3 3'}
                />
                <text
                  x={padLeft - 8}
                  y={y + 4}
                  textAnchor="end"
                  fontSize="11"
                  fill="currentColor"
                  opacity="0.72"
                >
                  {(yt * 100).toFixed(0)}%
                </text>
              </g>
            );
          })}

          {/* Vertical grid ticks */}
          {xTicks.map((xt, idx) => {
            const x = xScale(xt);
            return (
              <g key={`${xt}-${idx}`}>
                <line
                  x1={x}
                  y1={padTop}
                  x2={x}
                  y2={height - padBottom}
                  stroke="currentColor"
                  strokeOpacity={0.08}
                />
                <text
                  x={x}
                  y={height - padBottom + 18}
                  textAnchor="middle"
                  fontSize="11"
                  fill="currentColor"
                  opacity="0.75"
                >
                  {xt}
                </text>
              </g>
            );
          })}

          {/* Target power threshold line */}
          {targetPower > 0 && targetPower < 1 && (
            <line
              x1={padLeft}
              y1={yScale(targetPower)}
              x2={width - padRight}
              y2={yScale(targetPower)}
              stroke="#d97706"
              strokeWidth="1.5"
              strokeDasharray="6 4"
            />
          )}

          {/* Axes labels */}
          <text
            x={padLeft + plotW / 2}
            y={height - 8}
            textAnchor="middle"
            fontSize="12"
            fontWeight="600"
            fill="currentColor"
          >
            {ui.chartXAxis}
          </text>
          <text
            x={15}
            y={padTop + plotH / 2}
            textAnchor="middle"
            fontSize="12"
            fontWeight="600"
            fill="currentColor"
            transform={`rotate(-90 15 ${padTop + plotH / 2})`}
          >
            {ui.chartYAxis}
          </text>

          {/* Series curves */}
          {curves.map((series, sIdx) => {
            const color = SERIES_COLORS[sIdx % SERIES_COLORS.length];
            const pathD = series.points
              .map(
                (pt, i) =>
                  `${i === 0 ? 'M' : 'L'} ${xScale(pt.n).toFixed(2)} ${yScale(pt.power).toFixed(2)}`
              )
              .join(' ');

            return (
              <g key={series.id}>
                <path
                  d={pathD}
                  fill="none"
                  stroke={color}
                  strokeWidth="2.25"
                  strokeLinecap="round"
                  strokeLinejoin="round"
                />
                {series.points.map((pt, pIdx) => {
                  const cx = xScale(pt.n);
                  const cy = yScale(pt.power);
                  return (
                    <circle
                      key={`${series.id}-${pIdx}`}
                      cx={cx}
                      cy={cy}
                      r={hoverInfo?.n === pt.n && hoverInfo?.seriesLabel === series.label ? 5.5 : 3.2}
                      fill={color}
                      className="curve-dot"
                      onMouseEnter={() =>
                        setHoverInfo({
                          seriesLabel: series.label,
                          n: pt.n,
                          power: pt.power,
                          x: cx,
                          y: cy,
                        })
                      }
                      onMouseLeave={() => setHoverInfo(null)}
                    />
                  );
                })}
              </g>
            );
          })}
        </svg>

        {hoverInfo && (
          <div className="chart-tooltip" role="status">
            <strong>{hoverInfo.seriesLabel}</strong>
            <span>
              N = {hoverInfo.n} | Power = {(hoverInfo.power * 100).toFixed(2)}%
            </span>
          </div>
        )}
      </div>

      <div className="chart-legend">
        {curves.map((s, idx) => (
          <div key={s.id} className="legend-item">
            <span
              className="legend-swatch"
              style={{ backgroundColor: SERIES_COLORS[idx % SERIES_COLORS.length] }}
            />
            <span>{s.label}</span>
          </div>
        ))}
      </div>
    </div>
  );
}
