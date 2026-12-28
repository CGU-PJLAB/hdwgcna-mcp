import { fileURLToPath } from "node:url";
import { defineConfig } from "vite";
import { viteSingleFile } from "vite-plugin-singlefile";

const viewRoot = fileURLToPath(new URL("../src/view/", import.meta.url));
const htmlEntry = fileURLToPath(new URL("../src/view/index.html", import.meta.url));
const outputDir = fileURLToPath(new URL("../hdwgcna_mcp_app/view/dist/", import.meta.url));

export default defineConfig({
  root: viewRoot,
  plugins: [viteSingleFile()],
  build: {
    outDir: outputDir,
    emptyOutDir: true,
    rollupOptions: { input: htmlEntry },
  },
});
