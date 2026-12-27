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
  const rows = [
    [["D₁₁", matrix.d11], ["D₁₂", matrix.d12]],
    [["D₂₁", matrix.d21], ["D₂₂", matrix.d22]],
  ] as const;
  const values = [
    ["det(D)", complex(matrix.determinant)],
    ["Re(det(D))", matrix.determinant.real.toPrecision(8)],
    ["det(Re(D))", matrix.determinantOfRealPart.toPrecision(8)],
    ["λ₁", matrix.lambda1 ? complex(matrix.lambda1) : "Недоступно"],
    ["λ₂", matrix.lambda2 ? complex(matrix.lambda2) : "Недоступно"],
  ];
  return (
    <details className="nonlinear-d">
      <summary>Матрица D, определители и коэффициенты λ</summary>
      <div className="nonlinear-d-matrix">
        <table aria-label="Матрица D">
          <tbody>
            {rows.map((row) => (
              <tr key={row[0][0]}>
                {row.map(([label, value]) => (
                  <td key={label}>
                    <span className="nonlinear-d-index">{label}</span>
                    <span>{complex(value)}</span>
                  </td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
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
