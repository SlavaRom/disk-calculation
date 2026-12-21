import { useId } from "react";
import type { Parameters } from "./types";

export const geometryDescriptions: Partial<Record<keyof Parameters, string>> = {
  d: "Наружный диаметр вала",
  d0: "Диаметр полости вала",
  diskDiameter: "Наружный диаметр диска",
  diskInnerDiameter: "Диаметр центральной части на схеме",
  h1: "Толщина наружной части диска",
  h0: "Толщина центральной части на схеме",
  l1: "Координата крепления на валу",
  lr: "Длина вала",
};

const fmt = (v: number) =>
  Number.isFinite(v) ? Number(v.toPrecision(4)).toLocaleString("ru-RU") : "—";

function Dimension({
  x1,
  y1,
  x2,
  y2,
  text,
  vertical = false,
}: {
  x1: number;
  y1: number;
  x2: number;
  y2: number;
  text: string;
  vertical?: boolean;
}) {
  return (
    <g className="geometry-dimension">
      <path d={`M${x1} ${y1}L${x2} ${y2}`} />
      <path
        d={
          vertical
            ? `M${x1 - 4} ${y1}h8M${x2 - 4} ${y2}h8`
            : `M${x1} ${y1 - 4}v8M${x2} ${y2 - 4}v8`
        }
      />
      <text
        x={vertical ? x1 + 8 : (x1 + x2) / 2}
        y={vertical ? (y1 + y2) / 2 + 4 : y1 - 7}
        textAnchor={vertical ? "start" : "middle"}
      >
        {text}
      </text>
    </g>
  );
}

export function GeometryPreview({ parameters: p }: { parameters: Parameters }) {
  const id = useId().replace(/:/g, "");
  const length = p.lr ?? 1;
  const values = [
    length,
    p.d,
    p.d0,
    p.diskDiameter,
    p.diskInnerDiameter,
    p.h1,
    p.h0,
    p.l1,
  ];
  const valid =
    values.every(Number.isFinite) &&
    p.d >= 0 &&
    p.d < length &&
    p.d0 >= 0 &&
    p.d0 <= p.d &&
    p.diskDiameter >= 0 &&
    p.diskDiameter < length &&
    p.diskInnerDiameter >= 0 &&
    p.diskInnerDiameter <= p.diskDiameter &&
    p.h1 >= 0 &&
    p.h1 < length &&
    p.h0 >= 0 &&
    p.h0 <= p.h1 &&
    p.l1 > 0 &&
    p.l1 < length;
  if (!valid)
    return (
      <details className="card geometry-preview">
        <summary className="geometry-summary">Геометрия в масштабе</summary>
        <p className="geometry-note" role="status">
          Для схемы введите конечные размеры: 0 ≤ d₀ ≤ d &lt; lᵣ, 0 ≤ D₀ ≤ D &lt;
          lᵣ, 0 ≤ h₀ ≤ h₁ &lt; lᵣ и 0 &lt; l₁ &lt; lᵣ.
        </p>
      </details>
    );

  // Both projections and both coordinate directions use exactly the same scale.
  const left = Math.min(0, p.l1 - p.h1 / 2);
  const right = Math.max(length, p.l1 + p.h1 / 2);
  const scale = Math.min(
    420 / (right - left),
    180 / Math.max(p.diskDiameter, p.d),
  );
  const x = (v: number) => 46 + (v - left) * scale;
  const cy = 150;
  const y = (v: number) => cy - v * scale;
  const cx = x(p.l1);
  const faceX = 684;
  const h1Left = x(p.l1 - p.h1 / 2),
    h1Right = x(p.l1 + p.h1 / 2);
  const h0Left = x(p.l1 - p.h0 / 2),
    h0Right = x(p.l1 + p.h0 / 2);
  const top = y(p.diskDiameter / 2),
    bottom = y(-p.diskDiameter / 2);
  const webTop = y(p.diskInnerDiameter / 2),
    webBottom = y(-p.diskInnerDiameter / 2);
  const overhang = p.l1 - p.h1 / 2 < 0 || p.l1 + p.h1 / 2 > length;

  return (
    <details className="card geometry-preview">
      <summary className="geometry-summary">Геометрия в масштабе</summary>
      <p className="geometry-note">
        Размеры в метрах · Единый масштаб
      </p>
      <div className="geometry-canvas">
        <svg
          viewBox="0 0 860 330"
          role="img"
          aria-labelledby={`${id}-title ${id}-description`}
        >
          <title id={`${id}-title`}>
            Полый вал с диском: осевой разрез и вид с торца
          </title>
          <desc id={`${id}-description`}>
            Длина вала 1, наружный диаметр {p.d}, полость {p.d0}. Диаметр диска{" "}
            {p.diskDiameter}, толщина наружной части {p.h1}. Центральная часть у
            крепления: диаметр {p.diskInnerDiameter}, толщина {p.h0}. Крепление
            в точке {p.l1}. Толщины симметричны относительно точки крепления.
          </desc>
          <defs>
            <pattern
              id={`${id}-hatch`}
              width="6"
              height="6"
              patternUnits="userSpaceOnUse"
              patternTransform="rotate(45)"
            >
              <line
                x1="0"
                y1="0"
                x2="0"
                y2="6"
                stroke="#b2bfd2"
                strokeWidth="1"
              />
            </pattern>
          </defs>
          <text className="geometry-view-title" x="46" y="20">
            Осевой разрез
          </text>
          <text className="geometry-view-title" x="600" y="20">
            Вид с торца
          </text>
          {/* A central web of thickness h0 and an outer rim of thickness h1. */}
          <rect
            x={h0Left}
            y={webTop}
            width={p.h0 * scale}
            height={p.diskInnerDiameter * scale}
            className="geometry-web"
          />
          <rect
            x={h1Left}
            y={top}
            width={p.h1 * scale}
            height={((p.diskDiameter - p.diskInnerDiameter) / 2) * scale}
            className="geometry-rim"
          />
          <rect
            x={h1Left}
            y={webBottom}
            width={p.h1 * scale}
            height={((p.diskDiameter - p.diskInnerDiameter) / 2) * scale}
            className="geometry-rim"
          />
          {/* Draw shaft material and bore over the disk; d0 is exclusively the shaft bore. */}
          <rect
            x={x(0)}
            y={y(p.d / 2)}
            width={length * scale}
            height={p.d * scale}
            className="geometry-shaft"
          />
          <rect
            x={x(0)}
            y={y(p.d / 2)}
            width={length * scale}
            height={p.d * scale}
            fill={`url(#${id}-hatch)`}
          />
          <rect
            x={x(0)}
            y={y(p.d0 / 2)}
            width={length * scale}
            height={p.d0 * scale}
            className="geometry-bore"
          />
          <path
            d={`M${x(0) - 15} ${cy}H${Math.max(x(length), h1Right) + 12}`}
            className="geometry-axis"
          />
          <path
            d={`M${cx} ${top - 10}V${bottom + 15}`}
            className="geometry-axis"
          />
          <Dimension
            x1={h1Left}
            y1={top - 16}
            x2={h1Right}
            y2={top - 16}
            text={`h₁ = ${fmt(p.h1)}`}
          />
          <Dimension
            x1={h0Left}
            y1={bottom + 20}
            x2={h0Right}
            y2={bottom + 20}
            text={`h₀ = ${fmt(p.h0)}`}
          />
          <Dimension
            x1={Math.max(x(length), h1Right) + 17}
            y1={top}
            x2={Math.max(x(length), h1Right) + 17}
            y2={bottom}
            text="D"
            vertical
          />
          <Dimension x1={x(0)} y1={288} x2={x(length)} y2={288} text={`lᵣ = ${fmt(length)} м`} />
          <Dimension
            x1={x(0)}
            y1={316}
            x2={cx}
            y2={316}
            text={`l₁ = ${fmt(p.l1)}`}
          />
          <circle
            cx={faceX}
            cy={cy}
            r={(p.diskDiameter / 2) * scale}
            className="geometry-rim"
          />
          <circle
            cx={faceX}
            cy={cy}
            r={(p.diskInnerDiameter / 2) * scale}
            className="geometry-web"
          />
          <circle
            cx={faceX}
            cy={cy}
            r={(p.d / 2) * scale}
            className="geometry-shaft"
          />
          <circle
            cx={faceX}
            cy={cy}
            r={(p.d0 / 2) * scale}
            className="geometry-bore"
          />
          <path
            d={`M${faceX - (p.diskDiameter / 2) * scale - 10} ${cy}H${faceX + (p.diskDiameter / 2) * scale + 10}M${faceX} ${top - 10}V${bottom + 10}`}
            className="geometry-axis"
          />
          <Dimension
            x1={faceX - (p.diskInnerDiameter / 2) * scale}
            y1={bottom + 34}
            x2={faceX + (p.diskInnerDiameter / 2) * scale}
            y2={bottom + 34}
            text={`D₀ = ${fmt(p.diskInnerDiameter)}`}
          />
          <text
            x={faceX}
            y="296"
            textAnchor="middle"
            className="geometry-view-caption"
          >
            Вал: d = {fmt(p.d)} · полость: d₀ = {fmt(p.d0)}
          </text>
        </svg>
      </div>
      <div className="geometry-legend">
        <span>
          <i className="rim" />
          Наружная часть: D, h₁
        </span>
        <span>
          <i className="web" />У крепления: D₀, h₀
        </span>
        <span>
          <i className="shaft" />
          Вал: d
        </span>
        <span>
          <i className="bore" />
          Полость вала: d₀
        </span>
      </div>
      <div className="geometry-ratios">
        <span>
          D / lᵣ <b>{fmt(p.diskDiameter / length)}</b>
        </span>
        <span>
          D / d <b>{fmt(p.diskDiameter / p.d)}</b>
        </span>
        <span>
          d₀ / d <b>{fmt(p.d0 / p.d)}</b>
        </span>
      </div>
      <p className="geometry-note">
        Осевой разрез показан симметрично относительно точки l₁. Центральная
        часть диска имеет диаметр D₀ и толщину h₀; D₀ не обозначает отверстие.
      </p>
      {p.d === p.d0 && (
        <p className="geometry-advisory" role="status">
          При d₀ = d сечение вала равно нулю. Для расчёта требуется d₀ &lt; d.
        </p>
      )}
      {overhang && (
        <p className="geometry-advisory" role="status">
          При выбранных l₁ и h₁ диск выступает за конец вала. На схеме это
          показано без изменения размеров.
        </p>
      )}
    </details>
  );
}
