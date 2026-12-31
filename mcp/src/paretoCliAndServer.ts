import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { initWasmKernelFromBytes, isWasmAccelerated } from '../../src/engine/wasm/wasmBridge';
import { APP_VERSION } from '../../src/i18n/locales';
import {
  callParetoMcpTool,
  handleMcpJsonRpcPayload,
  LIVE_EXECUTED_R_BENCHMARK_IDS,
  PARETO_LICENSE_SPDX,
  PARETO_MCP_SERVER_NAME,
  PARETO_MCP_TOOLS,
  PARETO_NOTICE,
} from '../../src/mcp/paretoMcpCore';
import { runAllLiteratureBenchmarks } from '../../src/validation/literatureBenchmarks';

async function tryLoadLocalWasmAccelerator(): Promise<void> {
  try {
    const selfDir = path.dirname(fileURLToPath(import.meta.url));
    const candidates = [
      path.resolve(selfDir, '../public/pareto_kernel.wasm'),
      path.resolve(selfDir, '../dist/pareto_kernel.wasm'),
      path.resolve(process.cwd(), 'public/pareto_kernel.wasm'),
      path.resolve(process.cwd(), 'dist/pareto_kernel.wasm'),
    ];
    for (const wasmPath of candidates) {
      if (fs.existsSync(wasmPath)) {
        const buf = fs.readFileSync(wasmPath);
        const ok = await initWasmKernelFromBytes(buf);
        if (ok) return;
      }
    }
  } catch {
    // Deterministic IEEE-754 TypeScript fallback remains active if WASM file is absent
  }
}

function writeJsonRpcMessage(payload: unknown, useContentLength: boolean): void {
  const json = JSON.stringify(payload);
  if (useContentLength) {
    const byteLen = Buffer.byteLength(json, 'utf8');
    process.stdout.write(`Content-Length: ${byteLen}\r\n\r\n${json}`);
  } else {
    process.stdout.write(`${json}\n`);
  }
}

function processRawJsonRpcText(rawText: string, useContentLength: boolean): void {
  const trimmed = rawText.trim();
  if (!trimmed) return;

  let parsed: unknown;
  try {
    parsed = JSON.parse(trimmed);
  } catch {
    writeJsonRpcMessage(
      {
        jsonrpc: '2.0',
        id: null,
        error: { code: -32700, message: 'Parse error: invalid JSON' },
      },
      useContentLength
    );
    return;
  }

  const response = handleMcpJsonRpcPayload(parsed);
  if (response !== null) {
    writeJsonRpcMessage(response, useContentLength);
  }
}

function startMcpStdioServer(): void {
  let buffer = Buffer.alloc(0);

  process.stdin.on('data', (chunk: Buffer) => {
    buffer = Buffer.concat([buffer, chunk]);

    while (buffer.length > 0) {
      // Skip leading CR/LF whitespace between frames
      let start = 0;
      while (
        start < buffer.length &&
        (buffer[start] === 0x0d || buffer[start] === 0x0a || buffer[start] === 0x20 || buffer[start] === 0x09)
      ) {
        start++;
      }
      if (start > 0) {
        buffer = buffer.subarray(start);
      }
      if (buffer.length === 0) break;

      // Mode A: Content-Length header framing (LSP-compatible clients)
      const headPreview = buffer.subarray(0, Math.min(32, buffer.length)).toString('ascii');
      if (/^Content-Length:/i.test(headPreview)) {
        const sepCrlf = buffer.indexOf('\r\n\r\n');
        const sepLf = buffer.indexOf('\n\n');
        let headerEnd = -1;
        let sepLen = 0;
        if (sepCrlf !== -1 && (sepLf === -1 || sepCrlf < sepLf)) {
          headerEnd = sepCrlf;
          sepLen = 4;
        } else if (sepLf !== -1) {
          headerEnd = sepLf;
          sepLen = 2;
        } else {
          break; // Wait for full header
        }

        const headerStr = buffer.subarray(0, headerEnd).toString('ascii');
        const match = headerStr.match(/Content-Length:\s*(\d+)/i);
        if (!match) {
          buffer = buffer.subarray(headerEnd + sepLen);
          continue;
        }
        const contentLen = Number(match[1]);
        const frameEnd = headerEnd + sepLen + contentLen;
        if (buffer.length < frameEnd) {
          break; // Wait for full body
        }
        const bodyText = buffer.subarray(headerEnd + sepLen, frameEnd).toString('utf8');
        buffer = buffer.subarray(frameEnd);
        processRawJsonRpcText(bodyText, true);
        continue;
      }

      // Mode B: Standard MCP newline-delimited JSON-RPC 2.0 framing
      const newlineIdx = buffer.indexOf(0x0a);
      if (newlineIdx === -1) {
        break; // Wait for newline
      }
      const lineText = buffer.subarray(0, newlineIdx).toString('utf8');
      buffer = buffer.subarray(newlineIdx + 1);
      processRawJsonRpcText(lineText, false);
    }
  });

  process.stdin.resume();
}

function printHelp(): void {
  const help = `PARETO v${APP_VERSION} — MCP Server & Deterministic Study-Design CLI
License: ${PARETO_LICENSE_SPDX} (free for academic & noncommercial research)

USAGE:
  node mcp/pareto-mcp.mjs [mcp]                          Start MCP Stdio JSON-RPC 2.0 server
  node mcp/pareto-mcp.mjs search [options]               Search 11 domains, 70 engines & 390 presets
  node mcp/pareto-mcp.mjs evaluate --procedure <id> ...  Solve sample size, power, or MDES grids
  node mcp/pareto-mcp.mjs verify --procedure <id> ...    Export draft statement + R & Python scripts
  node mcp/pareto-mcp.mjs toolbox --mode <mode> ...      Effect-size converter, block randomization, NL parser
  node mcp/pareto-mcp.mjs benchmarks                     Run all 50 stratified literature/software benchmarks

SEARCH OPTIONS:
  --query <text>          Keyword filter (e.g. "RNA-seq", "MSstats", "SCOPIT", "EWAS", "Riley", "Simon")
  --procedure <id>        Inspect full parameter schema & bounds for one procedureId
  --domain <domainId>     Filter by methodology domain ID
  --hypothesis <type>     all | inequality | non_inferiority | equivalence | superiority | estimation
  --limit <n>             Max items returned (default: 15)

EVALUATE & VERIFY OPTIONS:
  --procedure <id>        Required procedureId (e.g. rnaseq-nb-de, scrnaseq-pseudobulk-design)
  --target <target>       sample_size | power | effect_size
  --params '<json>'       JSON object of parameter overrides (supports grids like "20, 50")
  --param key=value       Repeatable key=value parameter override (merged into --params)
  --preset <presetId>     Optional baseline design preset ID
  --mc                    Run 10,000x Rust/WASM Monte Carlo cross-check (evaluate)
  --sims <n>              Monte Carlo replicate count when --mc is set (default: 10000)
  --curves                Include (n, power) curve coordinate arrays (evaluate)
  --row <index>           0-based grid row index to export (verify, default: 0)
  --lang <code>           en | zh | zh-TW | ja | ko | es | fr | de | pt (verify)

TOOLBOX OPTIONS:
  --mode <mode>           effect_size_converter | permuted_block_randomization | natural_language_parse
  --cohen-d <num>         Cohen's d input (effect_size_converter)
  --p-treat <num>         Treatment proportion (effect_size_converter)
  --p-ctrl <num>          Control proportion (effect_size_converter)
  --subjects <n>          Total subjects N (permuted_block_randomization)
  --ratio-treat <n>       Treatment ratio weight (permuted_block_randomization)
  --ratio-ctrl <n>        Control ratio weight (permuted_block_randomization)
  --block-mult <n>        Block multiplier (permuted_block_randomization)
  --strata <n>            Number of strata (permuted_block_randomization)
  --seed <n>              Deterministic RNG seed (permuted_block_randomization)
  --text "<description>"  Study description text (natural_language_parse)

MCP TOOLS EXPOSED:
  ${PARETO_MCP_TOOLS.map((t) => `- ${t.name}: ${t.title}`).join('\n  ')}

DISCLAIMER:
  ${PARETO_NOTICE}
`;
  process.stdout.write(help);
}

interface ParsedCliFlags {
  flags: Record<string, string | boolean>;
  kvParams: Record<string, number | string>;
}

function parseCliFlags(argv: string[]): ParsedCliFlags {
  const flags: Record<string, string | boolean> = {};
  const kvParams: Record<string, number | string> = {};

  for (let i = 0; i < argv.length; i++) {
    const token = argv[i];
    if (!token.startsWith('--')) continue;
    const key = token.slice(2);
    if (key === 'mc' || key === 'curves' || key === 'help' || key === 'version') {
      flags[key] = true;
      continue;
    }
    const val = argv[i + 1];
    if (val === undefined) {
      flags[key] = true;
      continue;
    }
    i++;
    if (key === 'param') {
      const eq = val.indexOf('=');
      if (eq > 0) {
        const pKey = val.slice(0, eq).trim();
        const rawV = val.slice(eq + 1).trim();
        const asNum = Number(rawV);
        kvParams[pKey] =
          rawV !== '' && !rawV.includes(',') && !rawV.includes(':') && !rawV.includes(' ') && Number.isFinite(asNum)
            ? asNum
            : rawV;
      }
    } else {
      flags[key] = val;
    }
  }
  return { flags, kvParams };
}

function parseMergedParams(
  jsonFlag: string | boolean | undefined,
  kvParams: Record<string, number | string>
): Record<string, unknown> {
  let base: Record<string, unknown> = {};
  if (typeof jsonFlag === 'string' && jsonFlag.trim()) {
    const parsed = JSON.parse(jsonFlag);
    if (!parsed || typeof parsed !== 'object' || Array.isArray(parsed)) {
      throw new Error('--params must be a valid JSON object, e.g. \'{"readDepth":"20, 50","foldChange":2}\'');
    }
    base = parsed as Record<string, unknown>;
  }
  return { ...base, ...kvParams };
}

async function main(): Promise<void> {
  await tryLoadLocalWasmAccelerator();

  const args = process.argv.slice(2);
  const subcommand = args[0];

  if (subcommand === '--help' || subcommand === '-h' || subcommand === 'help') {
    printHelp();
    return;
  }

  if (subcommand === '--version' || subcommand === '-v' || subcommand === 'version') {
    process.stdout.write(
      JSON.stringify(
        {
          server: PARETO_MCP_SERVER_NAME,
          version: APP_VERSION,
          license: PARETO_LICENSE_SPDX,
          wasmAccelerated: isWasmAccelerated(),
        },
        null,
        2
      ) + '\n'
    );
    return;
  }

  if (!subcommand || subcommand === 'mcp' || subcommand === '--mcp') {
    startMcpStdioServer();
    return;
  }

  const { flags, kvParams } = parseCliFlags(args.slice(1));
  if (flags.help) {
    printHelp();
    return;
  }

  if (subcommand === 'benchmarks') {
    const results = runAllLiteratureBenchmarks();
    const passed = results.filter((r) => r.passed).length;
    const summary = {
      version: APP_VERSION,
      wasmAccelerated: isWasmAccelerated(),
      passed,
      total: results.length,
      allPassed: passed === results.length,
      tierCounts: {
        live_r_package_output: results.filter((r) => LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)).length,
        published_value_or_formula: results.filter((r) => !LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)).length,
      },
      results: results.map((r) => ({
        id: r.id,
        procedureId: r.procedureId,
        tier: LIVE_EXECUTED_R_BENCHMARK_IDS.has(r.id)
          ? 'live_r_package_output'
          : 'published_value_or_formula',
        expectedMetric: r.expectedMetric,
        expectedValue: r.expectedValue,
        computedValue: r.computedValue,
        passed: r.passed,
      })),
    };
    process.stdout.write(`${JSON.stringify(summary, null, 2)}\n`);
    process.exitCode = summary.allPassed ? 0 : 1;
    return;
  }

  try {
    if (subcommand === 'search') {
      const out = callParetoMcpTool('pareto_search_procedures', {
        query: typeof flags.query === 'string' ? flags.query : undefined,
        procedureId: typeof flags.procedure === 'string' ? flags.procedure : undefined,
        domainId: typeof flags.domain === 'string' ? flags.domain : undefined,
        hypothesisType: typeof flags.hypothesis === 'string' ? flags.hypothesis : undefined,
        limit: typeof flags.limit === 'string' ? Number(flags.limit) : undefined,
      });
      process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
      process.exitCode = out.isError ? 1 : 0;
      return;
    }

    if (subcommand === 'evaluate') {
      const params = parseMergedParams(flags.params, kvParams);
      const out = callParetoMcpTool('pareto_evaluate_design', {
        procedureId: typeof flags.procedure === 'string' ? flags.procedure : '',
        solveTarget: typeof flags.target === 'string' ? flags.target : undefined,
        params,
        presetId: typeof flags.preset === 'string' ? flags.preset : undefined,
        runMonteCarlo: Boolean(flags.mc),
        monteCarloSims: typeof flags.sims === 'string' ? Number(flags.sims) : undefined,
        includeCurves: Boolean(flags.curves),
      });
      process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
      process.exitCode = out.isError ? 1 : 0;
      return;
    }

    if (subcommand === 'verify') {
      const params = parseMergedParams(flags.params, kvParams);
      const out = callParetoMcpTool('pareto_export_verification', {
        procedureId: typeof flags.procedure === 'string' ? flags.procedure : '',
        solveTarget: typeof flags.target === 'string' ? flags.target : undefined,
        params,
        presetId: typeof flags.preset === 'string' ? flags.preset : undefined,
        rowIndex: typeof flags.row === 'string' ? Number(flags.row) : undefined,
        lang: typeof flags.lang === 'string' ? flags.lang : undefined,
      });
      process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
      process.exitCode = out.isError ? 1 : 0;
      return;
    }

    if (subcommand === 'toolbox') {
      const out = callParetoMcpTool('pareto_design_toolbox', {
        mode: typeof flags.mode === 'string' ? flags.mode : '',
        cohenD: typeof flags['cohen-d'] === 'string' ? Number(flags['cohen-d']) : undefined,
        pTreat: typeof flags['p-treat'] === 'string' ? Number(flags['p-treat']) : undefined,
        pCtrl: typeof flags['p-ctrl'] === 'string' ? Number(flags['p-ctrl']) : undefined,
        totalSubjects: typeof flags.subjects === 'string' ? Number(flags.subjects) : undefined,
        ratioTreat: typeof flags['ratio-treat'] === 'string' ? Number(flags['ratio-treat']) : undefined,
        ratioCtrl: typeof flags['ratio-ctrl'] === 'string' ? Number(flags['ratio-ctrl']) : undefined,
        blockMultiplier: typeof flags['block-mult'] === 'string' ? Number(flags['block-mult']) : undefined,
        strataCount: typeof flags.strata === 'string' ? Number(flags.strata) : undefined,
        seed: typeof flags.seed === 'string' ? Number(flags.seed) : undefined,
        studyDescription: typeof flags.text === 'string' ? flags.text : undefined,
      });
      process.stdout.write(`${JSON.stringify(out.result, null, 2)}\n`);
      process.exitCode = out.isError ? 1 : 0;
      return;
    }

    process.stderr.write(`Unknown subcommand "${subcommand}". Run with --help for usage.\n`);
    process.exitCode = 1;
  } catch (err) {
    const msg = err instanceof Error ? err.message : String(err);
    process.stderr.write(`Error: ${msg}\n`);
    process.exitCode = 1;
  }
}

main();
