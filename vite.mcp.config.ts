import { builtinModules } from 'node:module';
import { defineConfig } from 'vite';

const nodeBuiltins = new Set([
  ...builtinModules,
  ...builtinModules.map((m) => `node:${m}`),
]);

export default defineConfig({
  publicDir: false,
  plugins: [
    {
      name: 'stub-browser-only-ondevice-llm',
      enforce: 'pre',
      resolveId(source) {
        if (
          source === './onDeviceLlm' ||
          source.endsWith('/onDeviceLlm') ||
          source.endsWith('/onDeviceLlm.ts')
        ) {
          return '\0virtual:ondevice-llm-stub';
        }
        return null;
      },
      load(id) {
        if (id === '\0virtual:ondevice-llm-stub') {
          return `
            export async function queryChromeBuiltInPromptApi() {
              throw new Error('Browser Prompt API is not used in Node MCP server');
            }
            export async function queryWebGpuWebLlm() {
              throw new Error('Browser WebGPU WebLLM is not used in Node MCP server');
            }
          `;
        }
        return null;
      },
    },
  ],
  build: {
    target: 'node20',
    outDir: 'mcp',
    emptyOutDir: false,
    minify: false,
    lib: {
      entry: 'mcp/src/paretoCliAndServer.ts',
      formats: ['es'],
      fileName: () => 'pareto-mcp.mjs',
    },
    rolldownOptions: {
      external: (id) => nodeBuiltins.has(id),
      output: {
        banner: '#!/usr/bin/env node',
        codeSplitting: false,
      },
    },
  },
});
