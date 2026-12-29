import { cp, mkdir, readFile, writeFile } from "node:fs/promises";

const here = new URL("./", import.meta.url);
const frontend = new URL("../frontend/", here);
const web = new URL("build/web/", here);

await mkdir(new URL("src/", web), { recursive: true });
await Promise.all([
  ...["index.html", "package.json", "package-lock.json", "tsconfig.json", "public"]
    .map((name) => cp(new URL(name, frontend), new URL(name, web), { recursive: true })),
  ...["Charts.tsx", "GeometryPreview.tsx", "NonlinearDDetails.tsx", "RotationDetails.tsx", "plotly.d.ts", "style.css", "types.ts"]
    .map((name) => cp(new URL(`src/${name}`, frontend), new URL(`src/${name}`, web))),
  ...["main.tsx", "calculate.ts", "calculator.worker.ts", "disklab-pages.d.mts"]
    .map((name) => cp(new URL(`web/${name}`, here), new URL(`src/${name}`, web))),
  cp(new URL("web/vite.config.ts", here), new URL("vite.config.ts", web)),
  cp(
    new URL("build/compileSync/js/main/productionExecutable/kotlin/disklab-pages.mjs", here),
    new URL("src/disklab-pages.mjs", web),
  ),
]);

// The server version loads the font from its origin root. Pages can live under
// a repository path, so make this URL relative to the deployed document.
const pdf = await readFile(new URL("src/exportPdf.ts", frontend), "utf8");
const rootFont = '"/fonts/NotoSans-Regular.ttf"';
if (!pdf.includes(rootFont)) {
  throw new Error("Update the GitHub Pages font path after the PDF exporter change.");
}
await writeFile(new URL("src/exportPdf.ts", web), pdf.replace(rootFont, '"./fonts/NotoSans-Regular.ttf"'));
