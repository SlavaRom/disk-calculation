import type { ComplexCoefficient, NonlinearD } from "./types";

function complex({ real, imaginary }: ComplexCoefficient) {
  const sign = imaginary < 0 ? "−" : "+";
  return `${real.toPrecision(8)} ${sign} ${Math.abs(imaginary).toPrecision(8)}i`;
}

export function NonlinearDDetails({ matrix, refined }: { matrix?: NonlinearD | null; refined?: boolean }) {
  if (!matrix) {
    return <p className="hint">{refined
      ? "Матрица D недоступна для этой точки. Для сохранённого результата повторите расчёт."
      : "Для расчёта матрицы D требуется уточнённое пересечение."}</p>;
  }
  const values = [
    ["D₁₁", complex(matrix.d11)],
    ["D₁₂", complex(matrix.d12)],
    ["D₂₁", complex(matrix.d21)],
    ["D₂₂", complex(matrix.d22)],
    ["det(D)", complex(matrix.determinant)],
    ["Re(det(D))", matrix.determinant.real.toPrecision(8)],
    ["det(Re(D))", matrix.determinantOfRealPart.toPrecision(8)],
  ];
  return (
    <details className="nonlinear-d">
      <summary>Матрица D и определители</summary>
      <dl>
        {values.map(([label, value]) => (
          <div key={label}>
            <dt>{label}</dt>
            <dd>{value}</dd>
          </div>
        ))}
      </dl>
    </details>
  );
}
