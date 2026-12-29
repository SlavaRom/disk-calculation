import { createRoot } from "react-dom/client";
import { useEffect, useRef, useState } from "react";
import type { FormEvent } from "react";
import { Chart, DeterminantChart, useModeChart, useRegionChart } from "./Charts";
import type { ChartHandle } from "./Charts";
import { initial, labels, RootSearchError } from "./types";
import type { DeterminantSample, Parameters, Request, Result, Run } from "./types";
import "./style.css";
import { NonlinearDDetails } from "./NonlinearDDetails";
import { RotationDetails } from "./RotationDetails";
import { GeometryPreview, geometryDescriptions } from "./GeometryPreview";
const HISTORY = "disklab.history.v1";
function loadHistory(): Run[] {
  try {
    const v = JSON.parse(localStorage.getItem(HISTORY) || "[]");
    return Array.isArray(v)
      ? v
          .filter(
            (x) =>
              x?.result?.modes?.length === 5 && x?.result?.curves?.length === 5,
          )
          .slice(0, 2)
      : [];
  } catch {
    return [];
  }
}
function formatRatio(numerator: number, denominator: number): string {
  const ratio = numerator / denominator;
  return denominator !== 0 && Number.isFinite(ratio)
    ? ratio.toPrecision(8)
    : "не определено";
}
async function api<T>(url: string, body?: unknown): Promise<T> {
  const r = await fetch(
    url,
    body
      ? {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(body),
        }
      : undefined,
  );
  const data = await r.json();
  if (!r.ok) {
    const message = data.message || "Ошибка сервера";
    if (Array.isArray(data.determinant)) throw new RootSearchError(message, data.determinant);
    throw new Error(message);
  }
  return data;
}
function Input({
  name,
  value,
  onChange,
  description,
  step = "any",
}: {
  name: string;
  value: number;
  onChange: (v: number) => void;
  description?: string;
  step?: number | "any";
}) {
  return (
    <label className="field">
      <span title={description}>{name}</span>
      <input
        aria-label={name}
        type="number"
        min={0}
        step={step}
        required
        value={Number.isNaN(value) ? "" : value}
        onChange={(e) =>
          onChange(e.target.value === "" ? NaN : Math.max(0, Number(e.target.value)))
        }
      />
      {description && (
        <small className="field-description">{description}</small>
      )}
    </label>
  );
}
function Panel({
  run,
  onSaved,
  position,
}: {
  run: Run;
  onSaved: (run: Run) => void;
  position?: string;
}) {
  const [r, setResult] = useState(run.result);
  const mode = useModeChart(r);
  const regions = useRegionChart(r);
  const modeRef = useRef<ChartHandle>(null);
  const regionRef = useRef<ChartHandle>(null);
  const [title, setTitle] = useState(run.title || "");
  const [comment, setComment] = useState(run.comment || "");
  const [saving, setSaving] = useState(false);
  const [exporting, setExporting] = useState(false);
  const [error, setError] = useState("");
  const [copied, setCopied] = useState(false);
  useEffect(() => {
    let cancelled = false;
    setResult(run.result);
    // Older saved results have a sparse lower branch. Re-evaluate the same
    // parameters with the current calculator rather than interpolate a line.
    if (
      ["python-main-v1", "python-main-v2-sampling"].includes(
        run.result.modelVersion,
      )
    ) {
      api<Result>("/api/calculate", run.result.request)
        .then((result) => {
          if (!cancelled) setResult(result);
        })
        .catch((e) => {
          if (!cancelled)
            setError("Не удалось уточнить параметры графика: " + e.message);
        });
    }
    return () => {
      cancelled = true;
    };
  }, [run.result]);
  const url = run.savedId
    ? `${location.origin}/calculations/${run.savedId}`
    : "";
  async function save() {
    setSaving(true);
    setError("");
    try {
      const [eigenfunctionsPng, regionsPng] = await Promise.all([
        modeRef.current!.png(),
        regionRef.current!.png(),
      ]);
      const saved = await api<{ id: string }>("/api/calculations", {
        request: r.request,
        title,
        comment,
        eigenfunctionsPng,
        regionsPng,
      });
      onSaved({ ...run, savedId: saved.id, title, comment });
    } catch (e) {
      setError((e as Error).message);
    } finally {
      setSaving(false);
    }
  }
  async function pdf() {
    setExporting(true);
    setError("");
    try {
      const { exportPdf } = await import("./exportPdf");
      await exportPdf({ ...run, title, comment, result: r });
    } catch (e) {
      setError("Не удалось сформировать PDF: " + (e as Error).message);
    } finally {
      setExporting(false);
    }
  }
  function csv() {
    const text =
      "mode,beta,betaR,omega\n" +
      r.modes.map((m) => `${m.number},${m.beta},${m.betaR ?? m.beta},${m.omega}`).join("\n");
    const u = URL.createObjectURL(
      new Blob([text], { type: "text/csv;charset=utf-8" }),
    );
    const a = document.createElement("a");
    a.href = u;
    a.download = "roots.csv";
    a.click();
    URL.revokeObjectURL(u);
  }
  return (
    <article className="result">
      {position && <div className="comparison-label">{position}</div>}
      <div className="result-heading">
        <div>
          <span className="eyebrow">РЕЗУЛЬТАТ РАСЧЁТА</span>
          <h2>{run.title || "Стержень с одним диском"}</h2>
          <p>{new Date(run.createdAt).toLocaleString("ru-RU")}</p>
        </div>
        <button className="primary" disabled={exporting} onClick={pdf}>
          {exporting ? "Формируем PDF…" : "Скачать PDF ↓"}
        </button>
      </div>
      <details className="parameters">
        <summary>Параметры этого расчёта</summary>
        <dl>
          {Object.entries(r.request.parameters).map(([k, v]) => (
            <div key={k}>
              <dt>{labels[k as keyof Parameters]}</dt>
              <dd>{v}</dd>
            </div>
          ))}
          <div>
            <dt>L</dt>
            <dd>1</dd>
          </div>
          <div>
            <dt>σ</dt>
            <dd>
              {r.request.settings.sigmaStart}…{r.request.settings.sigmaEnd}
            </dd>
          </div>
        </dl>
        <p>
          M₁ = {r.mass.toPrecision(10)} · J₁ = {r.inertia.toPrecision(10)}
        </p>
      </details>
      <section className="card">
        <div className="card-title">
          <h3>Собственные значения</h3>
          <button className="text-button" onClick={csv}>
            Скачать CSV ↓
          </button>
        </div>
        <table>
          <thead>
            <tr>
              <th>Форма</th>
              <th>Корень β</th>
              <th>βᵣ, м⁻¹</th>
              <th>ω = β²</th>
            </tr>
          </thead>
          <tbody>
            {r.modes.map((m, i) => (
              <tr key={m.number}>
                <td>
                  <span className={`dot dot-${i}`} />
                  {m.number}
                </td>
                <td>{m.beta.toPrecision(13)}</td>
                <td>{(m.betaR ?? m.beta).toPrecision(13)}</td>
                <td>{m.omega.toPrecision(10)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </section>
      <section className="card">
        <div className="card-title">
          <h3>Собственные функции</h3>
          <span>v(x)</span>
        </div>
        <Chart ref={modeRef} {...mode} name="Собственные функции" />
      </section>
      <section className="card">
        <div className="card-title">
          <h3>D-разбиение</h3>
          <span>a₀ · Ω</span>
        </div>
        <Chart ref={regionRef} {...regions} name="D-разбиение" />
        {r.dPrecision && (
          <p className="hint" role="status">
            Уточнённое D-разбиение · точек на кривую: {r.dPrecision.pointsPerCurve.join(" / ")}.
            {" "}Оценка отклонения кривых от отрезков: {r.dPrecision.maxEstimatedError.toExponential(2)}
            {" "}(допуск {r.dPrecision.tolerance.toExponential(0)}, масштабированные координаты).
            {" "}{r.dPrecision.converged ? "Допуск достигнут." : "Достигнут предел сгущения; допуск не достигнут."}
            {" "}Пересечения: допуск невязки 10⁻¹²; приближённые точки отмечены ≈.
            {" "}Это оценка сетки, а не погрешности физической модели; полнота поиска пересечений не гарантируется.
          </p>
        )}
        <div className="region-key">
          <span>
            <i />
            D₀ — вне областей
          </span>
          <span>
            <i />
            D₁ — одна область
          </span>
          <span>
            <i />
            D₂ — пересечение
          </span>
        </div>
        <div className="intersections" aria-live="polite">
          {r.intersections.length ? (
            r.intersections.map((p, i) => (
              <section className="intersection-point" key={i}>
                <h4>
                  Пересечение кривых 1 и 2
                  {r.intersections.length > 1 ? ` · точка ${i + 1}` : ""}
                </h4>
                <p>
                  a₀ {p.refined ? "=" : "≈"} <b>{p.x.toPrecision(8)}</b>, Ω{" "}
                  {p.refined ? "=" : "≈"} <b>{p.y.toPrecision(8)}</b>
                </p>
                {p.first && p.second ? (
                  <div className="intersection-parameters">
                    <p>
                      <strong>Кривая 1:</strong> σ₁ {p.refined ? "=" : "≈"}{" "}
                      <b>{p.first.sigma.toPrecision(8)}</b>; Ω − σ₁{" "}
                      {p.refined ? "=" : "≈"}{" "}
                      <b>{(p.first.omega - p.first.sigma).toPrecision(8)}</b>
                    </p>
                    <p>
                      <strong>Кривая 2:</strong> σ₂ {p.refined ? "=" : "≈"}{" "}
                      <b>{p.second.sigma.toPrecision(8)}</b>; Ω − σ₂{" "}
                      {p.refined ? "=" : "≈"}{" "}
                      <b>{(p.second.omega - p.second.sigma).toPrecision(8)}</b>
                    </p>
                    <p>
                      <strong>(Ω − σ₂) / (Ω − σ₁):</strong>{" "}
                      {p.refined ? "=" : "≈"}{" "}
                      <b>
                        {formatRatio(
                          p.second.omega - p.second.sigma,
                          p.first.omega - p.first.sigma,
                        )}
                      </b>
                    </p>
                  </div>
                ) : (
                  <p>Параметры кривых уточняются…</p>
                )}
                <RotationDetails speed={p.rotationSpeed} refined={p.refined} />
                <NonlinearDDetails matrix={p.nonlinearD} refined={p.refined} />
              </section>
            ))
          ) : (
            <p>Пересечений первых двух кривых в заданном диапазоне нет.</p>
          )}
        </div>
      </section>
      <details className="card notes">
        <summary>Особенности расчётной модели</summary>
        {r.warnings.map((w) => (
          <p key={w}>{w}</p>
        ))}
      </details>
      <section className="card save">
        <h3>Сохранить результат</h3>
        {url ? (
          <>
            <p>
              Расчёт сохранён. По ссылке доступны данные и интерактивные
              графики.
            </p>
            <a className="saved-link" href={url}>
              {url}
            </a>
            <button
              className="secondary"
              onClick={async () => {
                try {
                  await navigator.clipboard.writeText(url);
                  setCopied(true);
                } catch {
                  setError("Скопируйте ссылку вручную");
                }
              }}
            >
              {copied ? "Ссылка скопирована" : "Копировать ссылку"}
            </button>
            <div className="image-links">
              <a
                href={`/api/calculations/${run.savedId}/images/eigenfunctions`}
                target="_blank"
                rel="noreferrer"
              >
                Собственные функции PNG ↗
              </a>
              <a
                href={`/api/calculations/${run.savedId}/images/regions`}
                target="_blank"
                rel="noreferrer"
              >
                D-разбиение PNG ↗
              </a>
            </div>
            {run.comment && <p>{run.comment}</p>}
          </>
        ) : (
          <>
            <p>
              Название и комментарий необязательны. Сохранение создаст
              постоянную ссылку.
            </p>
            <label>
              Название
              <input
                value={title}
                maxLength={200}
                onChange={(e) => setTitle(e.target.value)}
                placeholder="Например: исходная геометрия"
              />
            </label>
            <label>
              Комментарий
              <textarea
                value={comment}
                maxLength={5000}
                onChange={(e) => setComment(e.target.value)}
                rows={2}
                placeholder="Заметки к результату"
              />
            </label>
            <button className="primary" disabled={saving} onClick={save}>
              {saving
                ? "Сохраняем графики и данные…"
                : "Сохранить и получить ссылку"}
            </button>
          </>
        )}
        {error && (
          <p className="error" role="alert">
            {error}
          </p>
        )}
      </section>
    </article>
  );
}
function App() {
  const [history, setHistory] = useState<Run[]>(loadHistory);
  const [request, setRequest] = useState<Request>(initial);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");
  const [determinant, setDeterminant] = useState<DeterminantSample[]>();
  const [compare, setCompare] = useState(false);
  const [shared, setShared] = useState<Run | null>(null);
  const [loading, setLoading] = useState(false);
  const [storageError, setStorageError] = useState("");
  const path = location.pathname.match(/^\/calculations\/([0-9a-f-]+)$/i);
  useEffect(() => {
    try {
      localStorage.setItem(HISTORY, JSON.stringify(history));
      setStorageError("");
    } catch {
      setStorageError(
        "Браузер не смог сохранить историю. Текущие результаты доступны до закрытия страницы.",
      );
    }
  }, [history]);
  useEffect(() => {
    if (!path) return;
    setLoading(true);
    api<{
      id: string;
      title?: string;
      comment?: string;
      createdAt: string;
      result: Result;
    }>(`/api/calculations/${path[1]}`)
      .then((v) => {
        setShared({
          key: v.id,
          savedId: v.id,
          title: v.title,
          comment: v.comment,
          createdAt: v.createdAt,
          result: v.result,
        });
        setRequest(v.result.request);
      })
      .catch((e) => setError(e.message))
      .finally(() => setLoading(false));
  }, []);
  async function calculate(e: FormEvent<HTMLFormElement>) {
    e.preventDefault();
    // The arrow step is 0.05, but precise values such as the example's μ and p
    // are allowed. Check required/min constraints without enforcing step alignment.
    for (const input of e.currentTarget.querySelectorAll<HTMLInputElement>('input[type="number"]')) {
      if (input.validity.valueMissing || input.validity.badInput || input.validity.rangeUnderflow) {
        input.reportValidity();
        return;
      }
    }
    const preciseD = ((e.nativeEvent as SubmitEvent).submitter as HTMLButtonElement | null)?.value === "precise";
    setBusy(true);
    setError("");
    setDeterminant(undefined);
    try {
      const result = await api<Result>("/api/calculate", {
        ...request,
        settings: { ...request.settings, preciseD },
      });
      const run = {
        key: crypto.randomUUID(),
        createdAt: new Date().toISOString(),
        result,
      };
      setHistory((h) => [run, ...h].slice(0, 2));
      setShared(null);
      window.history.replaceState(null, "", "/");
      setCompare(false);
    } catch (e) {
      setError((e as Error).message);
      if (e instanceof RootSearchError) setDeterminant(e.determinant);
    } finally {
      setBusy(false);
    }
  }
  function onSaved(run: Run) {
    setHistory((h) => h.map((x) => (x.key === run.key ? run : x)));
    if (shared?.key === run.key) setShared(run);
  }
  const current = path ? shared : history[0];
  const previous = history[1];
  return (
    <>
      <header>
        <a href="/" className="brand">
          <span className="brand-mark">∿</span>
          <span>
            Disk<span>Lab</span>
          </span>
        </a>
        <span className="header-subtitle">Колебания стержня с диском</span>
        <span className="header-tag">Расчётная лаборатория</span>
      </header>
      <main>
        <div className="page-title">
          <span className="eyebrow">МАТЕМАТИЧЕСКОЕ МОДЕЛИРОВАНИЕ</span>
          <h1>От параметров — к картине колебаний</h1>
          <p>
            Собственные формы и D-разбиение для стержня с одним
            диском.
          </p>
        </div>
        <div className={`workspace ${compare ? "comparing" : ""}`}>
          <aside className="sidebar">
            <form onSubmit={calculate} noValidate>
              <div className="form-heading">
                <h2>Параметры модели</h2>
                <button
                  className="text-button"
                  type="button"
                  onClick={() => setRequest(structuredClone(initial))}
                >
                  Пример ↺
                </button>
              </div>
              <p className="hint">Размеры и координата диска задаются в метрах.</p>
              <fieldset>
                <legend>Геометрия</legend>
                <div className="fields">
                  {(
                    [
                      "lr",
                      "d",
                      "d0",
                      "diskDiameter",
                      "diskInnerDiameter",
                      "h1",
                      "h0",
                      "l1",
                    ] as const
                  ).map((k) => (
                    <Input
                      key={k}
                      name={labels[k]}
                      description={geometryDescriptions[k]}
                      step={0.05}
                      value={request.parameters[k] ?? 1}
                      onChange={(v) =>
                        setRequest((r) => ({
                          ...r,
                          parameters: { ...r.parameters, [k]: v },
                        }))
                      }
                    />
                  ))}
                </div>
                <p className="hint">
                  0 ≤ d₀ &lt; d · 0 ≤ D₀ ≤ D · 0 ≤ h₀ ≤ h₁ &lt; lᵣ · 0
                  &lt; l₁ &lt; lᵣ
                </p>
              </fieldset>
              <fieldset>
                <legend>Параметры материала и модели</legend>
                <div className="fields">
                  {(["mu", "delta", "p", "alpha", "a1", "b1"] as const).map(
                    (k) => (
                      <Input
                        key={k}
                        name={labels[k]}
                        step={0.05}
                        value={request.parameters[k]}
                        onChange={(v) =>
                          setRequest((r) => ({
                            ...r,
                            parameters: { ...r.parameters, [k]: v },
                          }))
                        }
                      />
                    ),
                  )}
                </div>
              </fieldset>
              <fieldset>
                <legend>Диапазон σ</legend>
                <div className="fields">
                  <Input
                    name="Начало σ"
                    value={request.settings.sigmaStart}
                    onChange={(v) =>
                      setRequest((r) => ({
                        ...r,
                        settings: { ...r.settings, sigmaStart: v },
                      }))
                    }
                  />
                  <Input
                    name="Конец σ"
                    value={request.settings.sigmaEnd}
                    onChange={(v) =>
                      setRequest((r) => ({
                        ...r,
                        settings: { ...r.settings, sigmaEnd: v },
                      }))
                    }
                  />
                </div>
                <p className="hint">
                  Диапазон построения D-разбиения. Поиск пяти собственных корней от него не зависит.
                </p>
              </fieldset>
              <button
                type="submit"
                className="primary calculate"
                disabled={busy}
              >
                {busy ? "Вычисляем…" : "Выполнить расчёт →"}
              </button>
              <button
                type="submit"
                name="calculation"
                value="precise"
                className="secondary calculate"
                disabled={busy}
              >
                {busy ? "Вычисляем…" : "Уточнить D-разбиение"}
              </button>
              <p className="hint">
                Уточнение использует текущие параметры и диапазон σ, сгущает кривые
                до допуска 10⁻⁷ и уточняет пересечения до невязки 10⁻¹².
                Расчёт может занять больше времени.
              </p>
              <p className="hint">
                Новый расчёт появится в истории этого браузера.
              </p>
            </form>
          </aside>
          <div className="results-area">
            <GeometryPreview parameters={request.parameters} />
            {error && (
              <p className="error" role="alert">
                {error}
              </p>
            )}
            {determinant && <DeterminantChart samples={determinant} />}
            {storageError && <p className="error">{storageError}</p>}
            {loading && <p role="status">Загружаем сохранённый расчёт…</p>}
            {busy && (
              <div className="progress" role="status">
                Вычисляем корни, собственные функции и D-разбиение…
              </div>
            )}
            <div className="toolbar">
              <span>
                {shared
                  ? "Расчёт по постоянной ссылке"
                  : `История браузера · ${history.length} из 2`}
              </span>
              <button
                className={compare ? "secondary active" : "secondary"}
                disabled={history.length < 2 || !!shared}
                onClick={() => setCompare((v) => !v)}
              >
                {compare ? "Один расчёт" : "Сравнить два последних"}
              </button>
            </div>
            {current ? (
              <div className={compare ? "result-grid" : "single-result"}>
                {compare && previous && (
                  <Panel
                    key={previous.key}
                    run={previous}
                    onSaved={onSaved}
                    position="Предыдущий вариант"
                  />
                )}
                <Panel
                  key={current.key}
                  run={current}
                  onSaved={onSaved}
                  position={compare ? "Последний вариант" : undefined}
                />
              </div>
            ) : (
              !loading && !determinant && (
                <div className="empty">
                  <div className="empty-wave">∿</div>
                  <h2>Начните с первого расчёта</h2>
                  <p>
                    Контрольный пример уже введён в форму.
                    <br />
                    Нажмите «Выполнить расчёт», чтобы увидеть корни и графики.
                  </p>
                  <div className="empty-steps">
                    <span>01 Параметры</span>
                    <span>02 Вычисления</span>
                    <span>03 Сравнение</span>
                  </div>
                </div>
              )
            )}
          </div>
        </div>
      </main>
      <footer>DiskLab · Модель стержня с одним диском</footer>
    </>
  );
}
createRoot(document.getElementById("root")!).render(<App />);
