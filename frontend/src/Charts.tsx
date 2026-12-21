import {
  forwardRef,
  useEffect,
  useImperativeHandle,
  useMemo,
  useRef,
  useState,
} from "react";
import Plotly from "plotly.js-dist-min";
import type { Data, Layout, Annotations } from "plotly.js";
import type { CurvePoint, DeterminantSample, Result } from "./types";

export type ChartHandle = { png: () => Promise<string> };
const colors = ["#255fea", "#d39800", "#15875e", "#a141c4", "#e3445b"];
export const Chart = forwardRef<
  ChartHandle,
  { data: Data[]; layout: Partial<Layout>; name: string }
>(({ data, layout, name }, ref) => {
  const el = useRef<HTMLDivElement>(null);
  const ready = useRef<Promise<unknown>>(Promise.resolve());
  const [error, setError] = useState("");
  useImperativeHandle(
    ref,
    () => ({
      png: async () => {
        await ready.current;
        if (!el.current) throw Error("График ещё не готов");
        return Plotly.toImage(el.current, {
          format: "png",
          width: 1200,
          height: 750,
        });
      },
    }),
    [],
  );
  useEffect(() => {
    const node = el.current!;
    ready.current = Plotly.react(
      node,
      data,
      {
        font: { family: "Arial, sans-serif", color: "#38445b", size: 12 },
        paper_bgcolor: "#fff",
        plot_bgcolor: "#fff",
        margin: { l: 60, r: 25, t: 30, b: 55 },
        height: 390,
        hovermode: "closest",
        ...layout,
      },
      {
        responsive: true,
        scrollZoom: true,
        displaylogo: false,
        toImageButtonOptions: {
          format: "png",
          filename: name,
          width: 1200,
          height: 750,
        },
        modeBarButtonsToRemove: ["lasso2d", "select2d"],
      },
    ).catch((e) => {
      setError("Не удалось построить график");
      throw e;
    });
    const observer = new ResizeObserver(() => {
      void ready.current.then(() => Plotly.Plots.resize(node)).catch(() => {});
    });
    observer.observe(node);
    return () => observer.disconnect();
  }, [data, layout, name]);
  useEffect(() => {
    const node = el.current;
    return () => {
      if (node) Plotly.purge(node);
    };
  }, []);
  return (
    <>
      {error && <p role="alert">{error}</p>}
      <div ref={el} className="plot" aria-label={name} />
    </>
  );
});

export function DeterminantChart({ samples }: { samples: DeterminantSample[] }) {
  const data = useMemo<Data[]>(() => [{
    type: "scatter",
    mode: "lines",
    x: samples.map((p) => p.x),
    y: samples.map((p) => p.y),
    connectgaps: false,
    line: { color: colors[0], width: 2 },
    hovertemplate: "β = %{x:.8g}<br>f(β) = %{y:.6g}<extra></extra>",
  }], [samples]);
  const layout = useMemo<Partial<Layout>>(() => ({
    xaxis: {
      title: { text: "β" },
      range: [0, samples[samples.length - 1].x],
      autorangeoptions: { minallowed: 0 },
      automargin: true,
    },
    yaxis: { title: { text: "f(β) = det A(β)" }, rangemode: "tozero", zeroline: true, automargin: true },
  }), [samples]);
  return (
    <section className="card">
      <div className="card-title"><h3>График f(β)</h3></div>
      {samples.some((p) => p.y !== null)
        ? <Chart data={data} layout={layout} name="График f(β)" />
        : <p className="hint">В интервале поиска нет конечных значений определителя.</p>}
    </section>
  );
}

function polygon(c: CurvePoint[]): [number, number][] {
  return [
    [0, c[0].omega],
    ...c.map((p) => [p.a0, p.omega] as [number, number]),
    [0, c[c.length - 1].omega],
  ];
}
function rowCrossings(y: number, poly: [number, number][]) {
  const crossings: number[] = [];
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const a = poly[i],
      b = poly[j];
    if (a[1] > y !== b[1] > y)
      crossings.push(((b[0] - a[0]) * (y - a[1])) / (b[1] - a[1]) + a[0]);
  }
  return crossings.sort((a, b) => a - b);
}
function paddedRange(values: number[]): [number, number] {
  // Include the origin used to close the D-regions, but no fixed scale floor.
  let min = 0,
    max = 0;
  for (const value of values) {
    if (!Number.isFinite(value)) continue;
    min = Math.min(min, value);
    max = Math.max(max, value);
  }
  if (min === max) return [-1, 1];
  const padding = (max - min) * 0.08;
  return [min < 0 ? min - padding : 0, max > 0 ? max + padding : 0];
}
function regionData(
  r: Result,
  xrange: [number, number],
  yrange: [number, number],
): { trace: Data; annotations: Partial<Annotations>[] } {
  const n = r.dPrecision ? 400 : 160;
  const x = Array.from(
    { length: n },
    (_, i) => xrange[0] + (i * (xrange[1] - xrange[0])) / (n - 1),
  );
  const y = Array.from(
    { length: n },
    (_, i) => yrange[0] + (i * (yrange[1] - yrange[0])) / (n - 1),
  );
  const p = r.curves.slice(0, 2).map(polygon);
  // Scan each polygon once per row instead of once per pixel. This keeps
  // dense adaptive curves responsive at the higher fill resolution.
  const z = y.map((yy) => {
    const crossings = p.map((poly) => rowCrossings(yy, poly));
    const indices = [0, 0];
    return x.map((xx) => crossings.reduce((sum, row, i) => {
      while (indices[i] < row.length && row[indices[i]] <= xx) indices[i]++;
      return sum + ((row.length - indices[i]) % 2);
    }, 0));
  });
  const annotations: Partial<Annotations>[] = [];
  const visited = new Set<number>();
  for (let row = 0; row < n; row++)
    for (let col = 0; col < n; col++) {
      const seed = row * n + col;
      if (visited.has(seed)) continue;
      const kind = z[row][col];
      const queue = [seed];
      visited.add(seed);
      for (let k = 0; k < queue.length; k++) {
        const idx = queue[k],
          rr = Math.floor(idx / n),
          cc = idx % n;
        for (const [nr, nc] of [
          [rr - 1, cc],
          [rr + 1, cc],
          [rr, cc - 1],
          [rr, cc + 1],
        ]) {
          const next = nr * n + nc;
          if (
            nr >= 0 &&
            nr < n &&
            nc >= 0 &&
            nc < n &&
            !visited.has(next) &&
            z[nr][nc] === kind
          ) {
            visited.add(next);
            queue.push(next);
          }
        }
      }
      if (queue.length < 80) continue;
      const cx = queue.reduce((sum, v) => sum + (v % n), 0) / queue.length,
        cy =
          queue.reduce((sum, v) => sum + Math.floor(v / n), 0) / queue.length;
      const best = queue.reduce((a, b) =>
        Math.hypot((a % n) - cx, Math.floor(a / n) - cy) <
        Math.hypot((b % n) - cx, Math.floor(b / n) - cy)
          ? a
          : b,
      );
      annotations.push({
        x: x[best % n],
        y: y[Math.floor(best / n)],
        text: `D<sub>${kind}</sub>`,
        showarrow: false,
        font: { size: 18, color: "#38445b" },
      });
    }
  return {
    trace: {
      type: "heatmap",
      x,
      y,
      z,
      zmin: 0,
      zmax: 2,
      colorscale: [
        [0, "#ffffff"],
        [0.249, "#ffffff"],
        [0.25, "#ffe0e8"],
        [0.749, "#ffe0e8"],
        [0.75, "#f8a0cc"],
        [1, "#f8a0cc"],
      ],
      showscale: false,
      hoverinfo: "skip",
      zsmooth: false,
    },
    annotations,
  };
}
export function modeChart(r: Result): { data: Data[]; layout: Partial<Layout> } {
  return {
      data: r.modes.map(
        (m, i) =>
          ({
            type: "scatter",
            mode: "lines",
            name: `Форма ${m.number}`,
            x: m.points.map((p) => p.x),
            y: m.points.map((p) => p.y),
            line: { color: colors[i], width: 2 },
            hovertemplate:
              "x = %{x:.4f}<br>v = %{y:.6g}<extra>%{fullData.name}</extra>",
          }) as Data,
      ),
      layout: {
        xaxis: {
          title: { text: "x / L" },
          range: [0, 1],
          autorange: false,
          fixedrange: true,
          autorangeoptions: { minallowed: 0, maxallowed: 1 },
        },
        yaxis: { title: { text: "v(x)" }, autorange: true, automargin: true },
        legend: { orientation: "h" as const, y: 1.15 },
      },
  };
}
export function useModeChart(r: Result) {
  return useMemo(() => modeChart(r), [r]);
}
export function regionChart(r: Result, view?: { x: [number, number]; y: [number, number] }) {
    const points = r.curves.flat();
    const xrange = view?.x ?? paddedRange([
      ...points.map((p) => p.a0),
      ...r.intersections.map((p) => p.x),
    ]);
    const yrange = view?.y ?? paddedRange([
      ...points.map((p) => p.omega),
      ...r.intersections.map((p) => p.y),
    ]);
    const regions = regionData(r, xrange, yrange);
    const data: Data[] = [
      regions.trace,
      ...r.curves.map(
        (c, i) =>
          ({
            type: "scatter",
            mode: "lines",
            name: `Кривая ${i + 1}`,
            x: c.map((p) => p.a0),
            y: c.map((p) => p.omega),
            customdata: c.map((p) => [p.sigma, p.omega - p.sigma]),
            line: { color: colors[i], width: 2 },
            hovertemplate:
              "a₀ = %{x:.6g}<br>Ω = %{y:.6g}<br>σ = %{customdata[0]:.6g}<br>Ω − σ = %{customdata[1]:.6g}<extra>%{fullData.name}</extra>",
          }) as Data,
      ),
      {
        type: "scatter",
        mode: "markers",
        name: "Пересечения 1 и 2",
        x: r.intersections.map((p) => p.x),
        y: r.intersections.map((p) => p.y),
        marker: { color: "#17243c", size: 9 },
        text: r.intersections.map((p) => {
          if (!p.first || !p.second) return "Параметры кривых уточняются…";
          const relation = p.refined ? "=" : "≈";
          return (
            `<b>Кривая 1</b><br>σ ${relation} ${p.first.sigma.toPrecision(8)}` +
            `<br>Ω − σ ${relation} ${(p.first.omega - p.first.sigma).toPrecision(8)}` +
            `<br><b>Кривая 2</b><br>σ ${relation} ${p.second.sigma.toPrecision(8)}` +
            `<br>Ω − σ ${relation} ${(p.second.omega - p.second.sigma).toPrecision(8)}`
          );
        }),
        hovertemplate:
          "a₀ = %{x:.8g}<br>Ω = %{y:.8g}<br>%{text}<extra>Пересечение 1 и 2</extra>",
      },
    ];
    return {
      data,
      layout: {
        annotations: regions.annotations,
        xaxis: { title: { text: "a₀" }, range: xrange, automargin: true },
        yaxis: { title: { text: "Ω" }, range: yrange, automargin: true },
        legend: { orientation: "h" as const, y: 1.2 },
        margin: { t: 65 },
        uirevision: JSON.stringify([r.modelVersion, r.request]),
      },
    };
}

export function useRegionChart(r: Result) {
  return useMemo(() => regionChart(r), [r]);
}
