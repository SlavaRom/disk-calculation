import { jsPDF } from "jspdf";
import Plotly from "plotly.js-dist-min";
import { modeChart, regionChart } from "./Charts";
import { rotationRows } from "./RotationDetails";
import type { Data, Layout } from "plotly.js";
import { labels } from "./types";
import type { Parameters, Run } from "./types";
const num = (n: number) => Number.isFinite(n) ? String(n) : "не определено";

export async function exportPdf(run: Run) {
  const r = run.result;
  const response = await fetch("/fonts/NotoSans-Regular.ttf");
  if (!response.ok) throw Error("Не удалось загрузить шрифт");
  const bytes = new Uint8Array(await response.arrayBuffer());
  let binary = "";
  for (let i = 0; i < bytes.length; i += 8192)
    binary += String.fromCharCode(...bytes.subarray(i, i + 8192));
  const doc = new jsPDF({ compress: true });
  doc.addFileToVFS("NotoSans.ttf", btoa(binary));
  doc.addFont("NotoSans.ttf", "NotoSans", "normal");
  doc.setFont("NotoSans");
  doc.setProperties({ title: run.title || "Результат расчёта" });
  let y = 20;
  function page() { doc.addPage(); y = 20; }
  function text(value: string, size = 10) {
    doc.setFontSize(size);
    const lines: string[] = doc.splitTextToSize(value.replaceAll("−", "-").replaceAll("≈", "~"), 178);
    for (const line of lines) {
      if (y + size * 0.5 > 278) page();
      doc.text(line, 16, y);
      y += size * 0.5;
    }
    y += 2;
  }
  function heading(value: string) { y += 3; text(value, 15); }
  function image(png: string) {
    if (y + 112 > 278) page();
    doc.addImage(png, "PNG", 16, y, 178, 111.25);
    y += 116;
  }
  text(run.title || "Результат расчёта", 19);
  text(`Дата расчёта: ${new Date(run.createdAt).toLocaleString("ru-RU")}`);
  if (run.comment) text(run.comment);
  heading("Параметры запуска");
  if (r.request.parameters.lr === undefined) text("lᵣ = 1 м");
  for (const [key, value] of Object.entries(r.request.parameters))
    text(`${labels[key as keyof Parameters] || key} = ${num(value)}`);
  text(`M₁ = ${num(r.mass)}; J₁ = ${num(r.inertia)}`);
  if (y + 15 + (r.modes.length + 1) * 7 > 278) page();
  heading("Собственные значения и Ω = β²");
  const columns = [16, 48, 95, 145];
  function tableRow(cells: string[]) {
    doc.setFontSize(10);
    cells.forEach((cell, index) => doc.text(cell, columns[index], y));
    y += 7;
  }
  tableRow(["Форма", "β", "βᵣ, м⁻¹", "Ω = β²"]);
  for (const m of r.modes) {
    tableRow([String(m.number), num(m.beta), num(m.betaR ?? m.beta), num(m.omega)]);
  }
  page();
  heading("Собственные функции v(x)");
  image(await chartPng(modeChart(r)));
  page();
  heading("D-разбиение: общий вид кривых 1 и 2");
  if (!r.intersections.length) {
    text("Пересечений кривых 1 и 2 в заданном диапазоне нет.");
  }
  image(await regionPng());
  for (const [index, point] of r.intersections.entries()) {
    page();
    heading(`D-разбиение: пересечение 1 и 2, точка ${index + 1}`);
    text(`a₀ = ${num(point.x)}; Ω = ${num(point.y)}`);
    text(point.refined ? "Пересечение уточнено." : "Приближённое пересечение (≈).");
    for (const [i, curve] of [point.first, point.second].entries())
      text(curve
        ? `Кривая ${i + 1}: a₀ = ${num(curve.a0)}; Ω = ${num(curve.omega)}; σ = ${num(curve.sigma)}; Ω − σ = ${num(curve.omega - curve.sigma)}`
        : `Кривая ${i + 1}: параметры отсутствуют в результате расчёта.`);
    if (point.first && point.second)
      text(`(Ω − σ₂) / (Ω − σ₁) = ${num((point.second.omega - point.second.sigma) / (point.first.omega - point.first.sigma))}`);
    if (point.rotationSpeed)
      for (const [label, sign, value, unit] of rotationRows(point.rotationSpeed, point.refined))
        text(`${label} ${sign} ${value.toPrecision(8)} ${unit}`);
    image(await regionPng(point));
  }
  for (let i = 1; i <= doc.getNumberOfPages(); i++) {
    doc.setPage(i);
    doc.setFontSize(8);
    doc.text(`${i} / ${doc.getNumberOfPages()}`, 16, 290);
  }
  doc.save(`calculation-${run.createdAt.replace(/[^0-9T]/g, "-")}.pdf`);

  async function regionPng(point?: { x: number; y: number }) {
    const span = (values: number[], center: number): [number, number] => {
      let min = Infinity, max = -Infinity;
      for (const v of values) if (Number.isFinite(v)) { min = Math.min(min, v); max = Math.max(max, v); }
      const extent = Number.isFinite(max - min) ? max - min : 0;
      const half = Math.max(Math.abs(center) * 0.4, extent * 0.1, 1e-8);
      return [center - half, center + half];
    };
    // Both the overview ranges and the D-regions use only the first two curves.
    const chart = regionChart({ ...r, curves: r.curves.slice(0, 2) }, point ? {
      x: span(r.curves.slice(0, 2).flatMap(c => c.map(p => p.a0)), point.x),
      y: span(r.curves.slice(0, 2).flatMap(c => c.map(p => p.omega)), point.y),
    } : undefined);
    return chartPng(chart);
  }

  async function chartPng(chart: { data: Data[]; layout: Partial<Layout> }) {
    // Render fresh chart data so UI zoom, pan and legend state never enter the PDF.
    const node = document.createElement("div");
    node.style.cssText = "position:fixed;left:-10000px;top:0;width:1200px;height:750px";
    document.body.appendChild(node);
    try {
      await Plotly.newPlot(node, chart.data, {
        ...chart.layout, width: 1200, height: 750,
        font: { family: "Arial, sans-serif", size: 18 },
        paper_bgcolor: "#fff", plot_bgcolor: "#fff",
        margin: { l: 100, r: 40, t: 100, b: 80 },
      }, { staticPlot: true });
      return await Plotly.toImage(node, { format: "png", width: 1200, height: 750 });
    } finally { Plotly.purge(node); node.remove(); }
  }
}
