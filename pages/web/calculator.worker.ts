import { calculate } from "./disklab-pages.mjs";
import type { Request, Result } from "./types";

export type Reply = { result: Result } | { error: string };

self.onmessage = ({ data }: MessageEvent<Request>) => {
  try {
    self.postMessage({ result: calculate(data) } satisfies Reply);
  } catch (error) {
    self.postMessage({
      error: error instanceof Error ? error.message : "Не удалось выполнить расчёт.",
    } satisfies Reply);
  }
};
