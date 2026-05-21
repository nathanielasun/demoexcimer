import { defineConfig } from "vite";

// base "./" so the built bundle works when opened directly from disk
// (file://) and when served by any static host without rewriting paths.
export default defineConfig({
  base: "./",
  build: {
    outDir: "dist",
    target: "es2020",
    sourcemap: false,
  },
  server: {
    port: 5180,
    open: true,
  },
});
