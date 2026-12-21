import type { Request, Result } from "./types";
import { RootSearchError } from "./types";
import type { Reply } from "./calculator.worker";

export function calculate(request: Request): Promise<Result> {
  return new Promise((resolve, reject) => {
    const worker = new Worker(new URL("./calculator.worker.ts", import.meta.url), {
      type: "module",
    });
    const timeout = window.setTimeout(() => {
      finish();
      reject(new Error("Расчёт занял слишком много времени. Попробуйте уменьшить диапазон σ."));
    }, 60_000);
    function finish() {
      clearTimeout(timeout);
      worker.terminate();
    }
    worker.onmessage = ({ data }: MessageEvent<Reply>) => {
      finish();
      if ("result" in data) resolve(data.result);
      else if (data.determinant) reject(new RootSearchError(data.error, data.determinant));
      else reject(new Error(data.error));
    };
    worker.onerror = () => {
      finish();
      reject(new Error("Не удалось запустить расчёт. Обновите страницу и попробуйте снова."));
    };
    try {
      worker.postMessage(request);
    } catch (error) {
      finish();
      reject(error);
    }
  });
}
