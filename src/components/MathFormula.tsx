import katex from 'katex';
import { useEffect, useRef } from 'react';

interface MathFormulaProps {
  latex: string;
  label?: string;
}

export function MathFormula({ latex, label }: MathFormulaProps) {
  const containerRef = useRef<HTMLDivElement | null>(null);

  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;
    katex.render(latex, el, {
      displayMode: true,
      throwOnError: false,
      trust: false,
      strict: 'ignore',
    });
  }, [latex]);

  return (
    <div
      ref={containerRef}
      className="formula-bar"
      role="math"
      aria-label={label ?? 'Statistical Distribution Model'}
      title={label ?? 'Statistical Distribution Model'}
    />
  );
}
