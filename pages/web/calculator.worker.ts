import { calculate } from "./disklab-pages.mjs";
import type { DeterminantSample, Request, Result } from "./types";

export type Reply = { result: Result } | { error: string; determinant?: DeterminantSample[] };

self.onmessage = ({ data }: MessageEvent<Request>) => {
  try {
    self.postMessage({ result: calculate(data) } satisfies Reply);
  } catch (error) {
    self.postMessage({
      error: error instanceof Error ? error.message : "Не удалось выполнить расчёт.",
      determinant: error instanceof Error && "determinant" in error && Array.isArray(error.determinant)
        ? error.determinant
        : undefined,
    } satisfies Reply);
  }
};
