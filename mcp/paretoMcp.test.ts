import { execFileSync, spawn } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import {
  callParetoMcpTool,
  handleMcpJsonRpcPayload,
  LIVE_EXECUTED_R_BENCHMARK_IDS,
  PARETO_MCP_SERVER_NAME,
  PARETO_MCP_TOOLS,
} from '../src/mcp/paretoMcpCore';

const REPO_ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const MCP_BUNDLE_PATH = path.join(REPO_ROOT, 'mcp/pareto-mcp.mjs');
const SKILL_MD_PATH = path.join(REPO_ROOT, 'skills/pareto-study-design/SKILL.md');
const SKILL_CLI_PATH = path.join(
  REPO_ROOT,
  'skills/pareto-study-design/scripts/pareto-cli.mjs'
);
const SKILL_REF_PATH = path.join(
  REPO_ROOT,
  'skills/pareto-study-design/references/ENGINE_CATALOG_AND_GUARDRAILS.md'
);

describe('PARETO MCP JSON-RPC 2.0 Core, Deterministic Guardrails & Agent Skill', () => {
  it('negotiates MCP initialize handshake, ignores notifications, and lists 4 read-only deterministic tools', () => {
    const initResp = handleMcpJsonRpcPayload({
      jsonrpc: '2.0',
      id: 1,
      method: 'initialize',
      params: {
        protocolVersion: '2025-03-26',
        capabilities: {},
        clientInfo: { name: 'vitest-mcp-client', version: '1.0.0' },
      },
    });
    expect(initResp).not.toBeNull();
    if (!initResp || Array.isArray(initResp)) throw new Error('Expected single response');
    const initResult = initResp.result as {
      protocolVersion: string;
      serverInfo: { name: string; version: string };
      instructions: string;
    };
    expect(initResult.protocolVersion).toBe('2025-03-26');
    expect(initResult.serverInfo.name).toBe(PARETO_MCP_SERVER_NAME);
    expect(initResult.serverInfo.version).toBe('0.3.0');
    expect(initResult.instructions).toContain('PolyForm Noncommercial License 1.0.0');

    // Notifications must return null (zero stdout response)
    const notifResp = handleMcpJsonRpcPayload({
      jsonrpc: '2.0',
      method: 'notifications/initialized',
    });
    expect(notifResp).toBeNull();

    const listResp = handleMcpJsonRpcPayload({
      jsonrpc: '2.0',
      id: 2,
      method: 'tools/list',
    });
    if (!listResp || Array.isArray(listResp)) throw new Error('Expected single response');
    const toolsResult = listResp.result as { tools: typeof PARETO_MCP_TOOLS };
    expect(toolsResult.tools.map((t) => t.name)).toEqual([
      'pareto_search_procedures',
      'pareto_evaluate_design',
      'pareto_export_verification',
      'pareto_design_toolbox',
    ]);
    expect(toolsResult.tools.every((t) => t.annotations.readOnlyHint === true)).toBe(true);
  });

  it('executes search, multi-grid evaluation, R/Python verification export, toolbox utilities, and strict anti-hallucination parameter checks', () => {
    // 1. Search catalog & detailed schema
    const searchOut = callParetoMcpTool('pareto_search_procedures', {
      procedureId: 'scrnaseq-pseudobulk-design',
    });
    expect(searchOut.isError).toBe(false);
    const detail = searchOut.result as {
      mode: string;
      procedure: { id: string; benchmarkEvidence: { tier: string }; parameters: unknown[] };
    };
    expect(detail.mode).toBe('procedure_detail');
    expect(detail.procedure.id).toBe('scrnaseq-pseudobulk-design');
    expect(detail.procedure.benchmarkEvidence.tier).toBe('live_r_package_output');
    expect(detail.procedure.parameters.length).toBeGreaterThan(8);

    // 2. Reject hallucinated parameter names instead of silently falling back to defaults
    const badParamOut = callParetoMcpTool('pareto_evaluate_design', {
      procedureId: 'two-sample-means',
      params: { hallucinated_effect_key: 0.8 },
    });
    expect(badParamOut.isError).toBe(true);
    expect((badParamOut.result as { error: string }).error).toContain(
      'Unknown parameter "hallucinated_effect_key"'
    );

    // 3. Multi-parameter grid evaluation + methodological advisory checks (including new v0.3.0 engines)
    const gwasEval = callParetoMcpTool('pareto_evaluate_design', {
      procedureId: 'gwas-association-power',
      solveTarget: 'sample_size',
      params: {
        traitMode: 'quantitative_qtl',
        snpHeritabilityH2: '0.005, 0.01',
        ldR2: 1.0,
        alpha: 5e-8,
        power: 0.8,
      },
    });
    expect(gwasEval.isError).toBe(false);
    const gwasRes = gwasEval.result as {
      gridRowCount: number;
      rows: Array<{ totalN: number }>;
      benchmarkEvidence: { tier: string };
    };
    expect(gwasRes.gridRowCount).toBe(2);
    expect(gwasRes.rows[1].totalN).toBe(3921);
    expect(gwasRes.benchmarkEvidence.tier).toBe('published_value_or_formula');

    const rileyEval = callParetoMcpTool('pareto_evaluate_design', {
      procedureId: 'prediction-model-riley',
      solveTarget: 'sample_size',
      params: {
        modelStage: 'binary_development',
        prevalencePhi: 0.174,
        candidateParamsP: 24,
        r2Anticipated: 0.288,
        shrinkageTarget: 0.9,
      },
    });
    expect(rileyEval.isError).toBe(false);
    const rileyRes = rileyEval.result as {
      rows: Array<{ totalN: number }>;
      methodologicalAdvisories: string[];
    };
    expect(rileyRes.rows[0].totalN).toBe(662);
    expect(rileyRes.methodologicalAdvisories.some((a) => a.includes('candidateParamsP'))).toBe(
      true
    );

    const simonEval = callParetoMcpTool('pareto_evaluate_design', {
      procedureId: 'simon-two-stage-phase2',
      solveTarget: 'sample_size',
      params: {
        designCriterion: 'optimal',
        p0Unacceptable: 0.1,
        p1Desirable: 0.3,
        alpha: 0.05,
        power: 0.8,
      },
    });
    expect(simonEval.isError).toBe(false);
    expect(
      (simonEval.result as { rows: Array<{ totalN: number; n1: number }> }).rows[0].totalN
    ).toBe(29);
    expect(
      (simonEval.result as { rows: Array<{ totalN: number; n1: number }> }).rows[0].n1
    ).toBe(10);

    // 4. Verification bundle export (English + Chinese + R + Python)
    const verifyOut = callParetoMcpTool('pareto_export_verification', {
      procedureId: 'higher-order-crossover',
      params: {
        designCode: '2x2x4',
        hypothesis: 'equivalence_be',
        cvWithin: 0.3,
        gmr: 0.95,
        alpha: 0.05,
        power: 0.8,
      },
      lang: 'zh',
    });
    expect(verifyOut.isError).toBe(false);
    const verifyRes = verifyOut.result as {
      selectedRow: { totalN: number };
      englishDraftStatement: string;
      translatedDraftStatement: string;
      rVerificationScript: string;
      pythonVerificationScript: string;
      benchmarkEvidence: { tier: string };
    };
    expect(verifyRes.selectedRow.totalN).toBe(20);
    expect(verifyRes.englishDraftStatement).toContain('PARETO v0.3.0');
    expect(verifyRes.translatedDraftStatement.length).toBeGreaterThan(30);
    expect(verifyRes.rVerificationScript.length).toBeGreaterThan(30);
    expect(verifyRes.pythonVerificationScript.length).toBeGreaterThan(30);
    expect(verifyRes.benchmarkEvidence.tier).toBe('live_r_package_output');

    // 5. Toolbox modes
    const convOut = callParetoMcpTool('pareto_design_toolbox', {
      mode: 'effect_size_converter',
      cohenD: 0.5,
      pTreat: 0.7,
      pCtrl: 0.5,
    });
    expect(convOut.isError).toBe(false);
    const randOut = callParetoMcpTool('pareto_design_toolbox', {
      mode: 'permuted_block_randomization',
      totalSubjects: 24,
      strataCount: 2,
      seed: 42,
    });
    expect(randOut.isError).toBe(false);
    expect((randOut.result as { csv: string }).csv).toContain('SUBJ-0024');
  });

  it('serves MCP resources with exact 9 live-R + 41 published-value/formula benchmark stratification and study-design prompts', () => {
    expect(LIVE_EXECUTED_R_BENCHMARK_IDS.size).toBe(9);

    const benchRes = handleMcpJsonRpcPayload({
      jsonrpc: '2.0',
      id: 10,
      method: 'resources/read',
      params: { uri: 'pareto://validation/benchmarks' },
    });
    if (!benchRes || Array.isArray(benchRes)) throw new Error('Expected single response');
    const contents = (
      benchRes.result as { contents: Array<{ text: string }> }
    ).contents;
    const parsedBench = JSON.parse(contents[0].text) as {
      totalCases: number;
      passedCases: number;
      coveredEngines: number;
      totalEngines: number;
      tierBreakdown: {
        live_r_package_output: number;
        published_value_or_formula: number;
      };
    };
    expect(parsedBench.totalCases).toBe(50);
    expect(parsedBench.passedCases).toBe(50);
    expect(parsedBench.coveredEngines).toBe(39);
    expect(parsedBench.totalEngines).toBe(70);
    expect(parsedBench.tierBreakdown.live_r_package_output).toBe(9);
    expect(parsedBench.tierBreakdown.published_value_or_formula).toBe(41);

    const promptRes = handleMcpJsonRpcPayload({
      jsonrpc: '2.0',
      id: 11,
      method: 'prompts/get',
      params: {
        name: 'pareto-study-design-review',
        arguments: { study_goal: 'Multi-donor scRNA-seq study of T-cell subpopulation' },
      },
    });
    if (!promptRes || Array.isArray(promptRes)) throw new Error('Expected single response');
    expect(JSON.stringify(promptRes.result)).toContain('Multi-donor scRNA-seq study');
  });

  it('runs standalone mcp/pareto-mcp.mjs over stdio (newline JSON-RPC & Content-Length) and pareto-study-design Skill CLI', async () => {
    expect(fs.existsSync(MCP_BUNDLE_PATH)).toBe(true);
    expect(fs.existsSync(SKILL_MD_PATH)).toBe(true);
    expect(fs.existsSync(SKILL_CLI_PATH)).toBe(true);
    expect(fs.existsSync(SKILL_REF_PATH)).toBe(true);

    const skillText = fs.readFileSync(SKILL_MD_PATH, 'utf8');
    expect(skillText.startsWith('---\nname: pareto-study-design\n')).toBe(true);

    const skillsJson = JSON.parse(
      fs.readFileSync(path.join(REPO_ROOT, '.agents/skills.json'), 'utf8')
    ) as { entries: Array<{ path: string }> };
    expect(skillsJson.entries).toEqual([{ path: 'skills' }]);

    // 1. Test Skill CLI wrapper directly
    const cliStdout = execFileSync(
      process.execPath,
      [
        SKILL_CLI_PATH,
        'evaluate',
        '--procedure',
        'rnaseq-nb-de',
        '--params',
        '{"testScale":"hart_single","readDepth":20,"cvBio1":0.4,"foldChange":2}',
        '--mc',
        '--sims',
        '2000',
      ],
      { encoding: 'utf8' }
    );
    const cliResult = JSON.parse(cliStdout) as {
      version: string;
      rows: Array<{ n1: number; monteCarloCheck?: { wasmAccelerated: boolean; simulatedPower: number } }>;
    };
    expect(cliResult.version).toBe('0.3.0');
    expect(cliResult.rows[0].n1).toBe(7);
    expect(cliResult.rows[0].monteCarloCheck?.wasmAccelerated).toBe(true);
    expect(cliResult.rows[0].monteCarloCheck?.simulatedPower).toBeGreaterThan(0.75);
    expect(cliResult.rows[0].monteCarloCheck?.simulatedPower).toBeLessThan(0.88);

    // 2. Test live MCP Stdio JSON-RPC 2.0 child process (newline framing + Content-Length framing)
    const responses = await new Promise<string[]>((resolve, reject) => {
      const child = spawn(process.execPath, [MCP_BUNDLE_PATH, 'mcp'], {
        cwd: REPO_ROOT,
        stdio: ['pipe', 'pipe', 'pipe'],
      });

      let rawOut = '';
      child.stdout.on('data', (d: Buffer) => {
        rawOut += d.toString('utf8');
      });
      child.on('error', reject);
      child.on('close', (code) => {
        if (code !== 0) {
          reject(new Error(`MCP process exited with code ${code}`));
          return;
        }
        resolve(
          rawOut
            .split('\n')
            .map((s) => s.trim())
            .filter((s) => s.startsWith('{'))
        );
      });

      const msg1 = JSON.stringify({
        jsonrpc: '2.0',
        id: 101,
        method: 'initialize',
        params: { protocolVersion: '2025-03-26' },
      });
      const notif = JSON.stringify({
        jsonrpc: '2.0',
        method: 'notifications/initialized',
      });
      const msg2Body = JSON.stringify({
        jsonrpc: '2.0',
        id: 102,
        method: 'tools/call',
        params: {
          name: 'pareto_evaluate_design',
          arguments: {
            procedureId: 'crossover-2x2-be',
            params: { cvWithin: 0.2, gmr: 0.95, alpha: 0.05, power: 0.8 },
          },
        },
      });
      const msg2Framed = `Content-Length: ${Buffer.byteLength(msg2Body, 'utf8')}\r\n\r\n${msg2Body}`;

      child.stdin.write(`${msg1}\n${notif}\n${msg2Framed}`);
      child.stdin.end();
    });

    expect(responses.length).toBe(2);
    const r1 = JSON.parse(responses[0]) as { id: number; result: { serverInfo: { version: string } } };
    const r2 = JSON.parse(responses[1]) as {
      id: number;
      result: { structuredContent: { rows: Array<{ totalN: number }> } };
    };
    expect(r1.id).toBe(101);
    expect(r1.result.serverInfo.version).toBe('0.3.0');
    expect(r2.id).toBe(102);
    expect(r2.result.structuredContent.rows[0].totalN).toBe(20);
  });
});
