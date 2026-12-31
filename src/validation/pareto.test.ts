import katex from 'katex';
import { describe, expect, it } from 'vitest';
import {
  AI_EXAMPLE_PROMPTS,
  parseStudyDescriptionOffline,
} from '../ai/biostatCopilot';
import {
  ALL_PROCEDURES,
  DESIGN_PRESETS,
  HYPOTHESIS_FILTERS,
  METHOD_DOMAINS,
  PROCEDURE_DOMAIN_MAP,
  PROCEDURE_MAP,
} from '../catalog/procedureCatalog';
import {
  exactTostPower,
  nonCentralFCdf,
  nonCentralTCdf,
  normalCdf,
  normalQuantile,
  studentTCdf,
  studentTQuantile,
} from '../engine/math/distributions';
import {
  executeProcedureGrid,
  parseParameterGrid,
} from '../engine/solver/universalSolver';
import {
  BENCHMARKED_ENGINE_COUNT,
  LITERATURE_BENCHMARKS,
  runAllLiteratureBenchmarks,
} from './literatureBenchmarks';

describe('PARETO Mathematical Distributions & Special Functions', () => {
  it('inverts Normal and Student t quantiles to 1e-12 precision', () => {
    for (const p of [0.001, 0.025, 0.05, 0.5, 0.8, 0.9, 0.975, 0.999]) {
      const z = normalQuantile(p);
      expect(Math.abs(normalCdf(z) - p)).toBeLessThan(1e-13);
      for (const df of [2, 5, 24, 120, 2500]) {
        const t = studentTQuantile(p, df);
        expect(Math.abs(studentTCdf(t, df) - p)).toBeLessThan(1e-11);
      }
    }
  });

  it('computes Non-Central t, Non-Central F, and Exact TOST Owen-Phillips probabilities accurately', () => {
    // Central limit ncp = 0 matches central t
    expect(Math.abs(nonCentralTCdf(1.96, 50, 0) - studentTCdf(1.96, 50))).toBeLessThan(1e-12);
    // Two-sample d=0.5, n1=n2=64 -> df=126, ncp = 0.5 * sqrt(32) = 2.828427
    const tCrit = studentTQuantile(0.975, 126);
    const pwr = 1 - nonCentralTCdf(tCrit, 126, 0.5 * Math.sqrt(32));
    expect(pwr).toBeGreaterThan(0.801);
    expect(pwr).toBeLessThan(0.803);

    // Non-central F for 3-group ANOVA n=53, f=0.25 -> lambda = 159 * 0.0625 = 9.9375
    const fCrit = 3.054385;
    const fPwr = 1 - nonCentralFCdf(fCrit, 2, 156, 159 * 0.0625);
    expect(fPwr).toBeGreaterThan(0.803);
    expect(fPwr).toBeLessThan(0.808);

    // PowerTOST exact Owen's Q check: 2x2 BE N=20 (df=18), CV=0.20, GMR=0.95 -> 0.834680
    const sw = Math.sqrt(Math.log(1 + 0.04));
    const se = sw * Math.sqrt(2 / 20);
    const bePwr = exactTostPower(
      (Math.log(0.95) - Math.log(0.8)) / se,
      (Math.log(1.25) - Math.log(0.95)) / se,
      18,
      0.05
    );
    expect(Math.abs(bePwr - 0.83468)).toBeLessThan(1e-5);
  });

  it('verifies Negative Binomial Incomplete-Beta tails, Gamma-Poisson Monte Carlo RNA-seq power, and SKAT bidirectional invariance', async () => {
    const { negativeBinomialUpperTail } = await import('../engine/math/distributions');
    const { simulateRnaSeqNbPower } = await import('../engine/wasm/wasmBridge');

    // Exact NB(mean=20, phi=0.16 -> size=6.25) P(Y >= 0) = 1, P(Y >= 10) in (0.82, 0.92)
    expect(negativeBinomialUpperTail(0, 20, 0.16)).toBe(1);
    const pNb10 = negativeBinomialUpperTail(10, 20, 0.16);
    expect(pNb10).toBeGreaterThan(0.82);
    expect(pNb10).toBeLessThan(0.92);

    // Monte Carlo NB RNA-seq simulation (depth=50, cv=0.6, FC=2.0, n=12/arm, alpha=0.05) tracks analytical 0.7865
    const mcNb = simulateRnaSeqNbPower({
      n1: 12,
      n2: 12,
      depth: 50,
      foldChange: 2.0,
      cv1: 0.6,
      alpha: 0.05,
      sims: 4000,
      seed: 20261231,
    });
    expect(mcNb).toBeGreaterThan(0.73);
    expect(mcNb).toBeLessThan(0.84);

    // SKAT retains full power at 50% protective variants while unidirectional Burden collapses to Type-I error alpha
    const skatProc = PROCEDURE_MAP['rare-variant-burden-skat'];
    const baseParams = {
      numVariants: 20,
      meanMaf: 0.002,
      causalFraction: 0.5,
      betaPerAllele: 0.85,
      alpha: 2.5e-6,
    };
    const skatUnidir = skatProc.evaluatePower(4000, {
      ...baseParams,
      regionTest: 'skat',
      protectiveFraction: 0,
    }).power;
    const skatBidir = skatProc.evaluatePower(4000, {
      ...baseParams,
      regionTest: 'skat',
      protectiveFraction: 0.5,
    }).power;
    const burdenBidir = skatProc.evaluatePower(4000, {
      ...baseParams,
      regionTest: 'burden',
      protectiveFraction: 0.5,
    }).power;
    expect(Math.abs(skatUnidir - skatBidir)).toBeLessThan(1e-12);
    expect(skatBidir).toBeGreaterThan(0.8);
    expect(burdenBidir).toBeLessThan(1e-5);
  });
});

describe('PARETO Stratified Literature & Reference Software Benchmark Suite', () => {
  it('verifies all 50 stratified benchmarks (9 executed R package outputs + 41 published values/formulas) across 39 engines (12/12 Omics & Genetics)', () => {
    const results = runAllLiteratureBenchmarks();
    expect(results.length).toBe(50);
    expect(LITERATURE_BENCHMARKS.length).toBe(50);
    expect(BENCHMARKED_ENGINE_COUNT).toBe(39);
    for (const r of results) {
      expect(
        r.passed,
        `${r.id} expected ${r.expectedValue} (±${r.tolerance}), got ${r.computedValue}`
      ).toBe(true);
    }

    // Verify 100% (12/12) benchmark coverage of Multi-Omics & Statistical Genetics domain
    const omicsProcs = ALL_PROCEDURES.filter(
      (p) => PROCEDURE_DOMAIN_MAP[p.id] === 'domain-omics-genetics'
    );
    expect(omicsProcs.length).toBe(12);
    const benchmarkedSet = new Set(LITERATURE_BENCHMARKS.map((b) => b.procedureId));
    for (const op of omicsProcs) {
      expect(benchmarkedSet.has(op.id), `Omics engine ${op.id} must be benchmarked`).toBe(true);
    }
  });
});

describe('PARETO Universal Solver, 11 Independent Domains, 70 Engines & 390 Deduplicated Presets', () => {
  it('parses multi-value range and list parameter grids', () => {
    expect(parseParameterGrid('0.80, 0.90', 0.8)).toEqual([0.8, 0.9]);
    expect(parseParameterGrid('10 to 30 by 10', 10)).toEqual([10, 20, 30]);
    expect(parseParameterGrid('5e-8, 1e-5, 0.05', 5e-8)).toEqual([5e-8, 1e-5, 0.05]);
  });

  it('enforces strict 11-domain partition with zero orphans, zero duplicates, working hypothesis filters, and 70 live engines', () => {
    expect(METHOD_DOMAINS.length).toBe(11);
    expect(ALL_PROCEDURES.length).toBe(70);
    expect(DESIGN_PRESETS.length).toBe(390);

    const validDomainIds = new Set(METHOD_DOMAINS.map((d) => d.id));
    expect(validDomainIds.size).toBe(11);

    // Every procedure belongs to exactly one valid domain
    for (const proc of ALL_PROCEDURES) {
      const domId = PROCEDURE_DOMAIN_MAP[proc.id];
      expect(validDomainIds.has(domId), `Unmapped procedure ${proc.id}`).toBe(true);
    }

    // Every preset belongs to exactly one valid domain and active procedure (zero orphans)
    const orphanPresets = DESIGN_PRESETS.filter(
      (s) => !validDomainIds.has(s.domainId) || !PROCEDURE_MAP[s.procedureId]
    );
    expect(orphanPresets).toEqual([]);

    // Zero duplicate preset IDs, titles, or (procedureId, presetParams) combinations
    const presetIds = new Set(DESIGN_PRESETS.map((s) => s.id));
    const titlesEn = new Set(DESIGN_PRESETS.map((s) => s.titleEn));
    const titlesZh = new Set(DESIGN_PRESETS.map((s) => s.titleZh));
    const paramSignatures = new Set(
      DESIGN_PRESETS.map((s) => `${s.procedureId}::${JSON.stringify(s.presetParams)}`)
    );
    expect(presetIds.size).toBe(DESIGN_PRESETS.length);
    expect(titlesEn.size).toBe(DESIGN_PRESETS.length);
    expect(titlesZh.size).toBe(DESIGN_PRESETS.length);
    expect(paramSignatures.size).toBe(DESIGN_PRESETS.length);

    // Every domain has presets, and domain counts sum exactly to DESIGN_PRESETS.length
    let sumAcrossDomains = 0;
    for (const dom of METHOD_DOMAINS) {
      const domPresets = DESIGN_PRESETS.filter((s) => s.domainId === dom.id);
      expect(domPresets.length, `Domain ${dom.id} should have presets`).toBeGreaterThan(0);
      sumAcrossDomains += domPresets.length;
    }
    expect(sumAcrossDomains).toBe(DESIGN_PRESETS.length);

    // Hypothesis filter keys partition DESIGN_PRESETS cleanly
    const filterKeys = HYPOTHESIS_FILTERS.filter((f) => f.key !== 'all').map((f) => f.key);
    let sumAcrossFilters = 0;
    for (const fk of filterKeys) {
      const matching = DESIGN_PRESETS.filter((s) => s.hypothesisType === fk);
      expect(matching.length, `Hypothesis filter ${fk} should match presets`).toBeGreaterThan(0);
      sumAcrossFilters += matching.length;
    }
    expect(sumAcrossFilters).toBe(DESIGN_PRESETS.length);

    // Every procedure renders valid KaTeX, solves default grid, and exports report + R/Python scripts
    for (const proc of ALL_PROCEDURES) {
      expect(
        DESIGN_PRESETS.some((s) => s.procedureId === proc.id),
        `Procedure ${proc.id} must have at least one preset`
      ).toBe(true);

      const renderedMath = katex.renderToString(proc.formulaLatex, {
        displayMode: true,
        throwOnError: true,
      });
      expect(renderedMath, `KaTeX render failed for ${proc.id}`).toContain('katex');

      const defaults = Object.fromEntries(
        proc.parameters.map((p) => [p.key, p.defaultValue])
      );
      const out = executeProcedureGrid(proc, proc.supportedTargets[0], defaults);
      expect(out.rows.length).toBeGreaterThan(0);

      const first = out.rows[0];
      expect(first.totalN).toBeGreaterThan(0);
      expect(first.dropoutAdjustedN).toBeGreaterThanOrEqual(first.totalN);
      expect(proc.generateReport(first, 'zh').length).toBeGreaterThan(20);
      expect(proc.generateReport(first, 'en').length).toBeGreaterThan(20);
      expect(proc.generateRCode(first).length).toBeGreaterThan(20);
      expect(proc.generatePythonCode(first).length).toBeGreaterThan(20);
    }
  }, 60000);

  it('correctly routes clinical & multi-omics/genetics prompts via offline AI Study-Design Assistant across all 15 new v0.3.0 engines', () => {
    const rNi = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[0].promptZh);
    expect(rNi.procedureId).toBe('two-proportions');
    expect(rNi.params.hypothesis).toBe('non_inferiority');

    const rSurv = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[1].promptZh);
    expect(rSurv.procedureId).toBe('logrank-survival');
    expect(rSurv.params.hazardRatio).toBe(0.68);

    const rBe = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[2].promptZh);
    expect(rBe.procedureId).toBe('crossover-2x2-be');
    expect(rBe.params.cvWithin).toBe(0.22);

    const rSw = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[3].promptZh);
    expect(rSw.procedureId).toBe('stepped-wedge-crd');

    const rRoc = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[4].promptZh);
    expect(rRoc.procedureId).toBe('roc-auc');

    const rRepBe = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[5].promptZh);
    expect(rRepBe.procedureId).toBe('higher-order-crossover');
    expect(rRepBe.params.designCode).toBe('2x2x4');
    expect(rRepBe.params.cvWithin).toBe(0.35);

    const rBridge = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[6].promptZh);
    expect(rBridge.procedureId).toBe('bridging-study-iche5');
    expect(rBridge.params.globalTotalN).toBe(600);

    const rRna = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[7].promptZh);
    expect(rRna.procedureId).toBe('microarray-rnaseq-fdr');
    expect(rRna.params.totalGenes).toBe(10000);

    const rNbRna = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[8].promptEn);
    expect(rNbRna.procedureId).toBe('rnaseq-nb-de');
    expect(rNbRna.params.readDepth).toBe(20);
    expect(rNbRna.params.cvBio1).toBe(0.4);

    const rScRna = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[9].promptEn);
    expect(rScRna.procedureId).toBe('scrnaseq-pseudobulk-design');
    expect(rScRna.params.cellsPerDonor).toBe(5000);

    const rGwas = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[10].promptEn);
    expect(rGwas.procedureId).toBe('gwas-association-power');
    expect(rGwas.params.alpha).toBe(5e-8);

    const rMr = parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[11].promptEn);
    expect(rMr.procedureId).toBe('mendelian-randomization-mrnd');
    expect(rMr.params.r2InstrumentXz).toBe(0.02);

    const rSkat = parseStudyDescriptionOffline(
      'Exome sequencing rare-variant SKAT gene test across 30 rare variants at alpha=2.5e-6'
    );
    expect(rSkat.procedureId).toBe('rare-variant-burden-skat');

    const rMicro = parseStudyDescriptionOffline(
      '16S gut microbiome beta-diversity PERMANOVA study with omega2=0.05 and power 80%'
    );
    expect(rMicro.procedureId).toBe('microbiome-permanova-dmm');

    // Verify all 15 new v0.3.0 statistical engines route accurately
    expect(
      parseStudyDescriptionOffline('DIA-MS quantitative proteomics MSstats study across 6000 proteins').procedureId
    ).toBe('msstats-proteomics-design');
    expect(
      parseStudyDescriptionOffline('SCOPIT rare cell subpopulation capture for 10x Visium spatial transcriptomics').procedureId
    ).toBe('spatial-scopit-fov-design');
    expect(
      parseStudyDescriptionOffline('Illumina EPICv2 DNA methylation EWAS case-control cohort at alpha=9e-8').procedureId
    ).toBe('ewas-methylation-power');
    expect(
      parseStudyDescriptionOffline('GCTA-GREML SNP-heritability h2=0.25 and polygenic risk score validation').procedureId
    ).toBe('greml-prs-heritability');
    expect(
      parseStudyDescriptionOffline('Genome-wide pooled CRISPR-Cas9 MAGeCK screen with 4 sgRNAs per gene').procedureId
    ).toBe('crispr-pooled-screen-power');
    expect(
      parseStudyDescriptionOffline('Riley pmsampsize clinical prediction model development with 24 candidate parameters').procedureId
    ).toBe('prediction-model-riley');
    expect(
      parseStudyDescriptionOffline('Simon two-stage optimal Phase II oncology trial with p0=0.05 and p1=0.25').procedureId
    ).toBe('simon-two-stage-phase2');
    expect(
      parseStudyDescriptionOffline('90-day modified Rankin Scale mRS ordinal proportional-odds stroke trial').procedureId
    ).toBe('ordinal-proportional-odds');
    expect(
      parseStudyDescriptionOffline('Fine-Gray competing-risks cumulative incidence subdistribution hazard sHR=0.65').procedureId
    ).toBe('competing-risks-fine-gray');
    expect(
      parseStudyDescriptionOffline('Immuno-oncology delayed separation RMST restricted mean survival time at tau=24 months').procedureId
    ).toBe('rmst-nonph-survival');
    expect(
      parseStudyDescriptionOffline('CAR-T mixture cure survival trial raising long-term cure fraction from 25% to 45%').procedureId
    ).toBe('mixture-cure-survival');
    expect(
      parseStudyDescriptionOffline('1:3 matched case-control study Dupont conditional logistic OR=2.0').procedureId
    ).toBe('matched-case-control-dupont');
    expect(
      parseStudyDescriptionOffline('Observational target trial emulation using propensity score overlap weighting IPTW').procedureId
    ).toBe('propensity-score-iptw-power');
    expect(
      parseStudyDescriptionOffline('mHealth micro-randomized trial MRT push notification proximal effect').procedureId
    ).toBe('smart-mrt-adaptive-design');
    expect(
      parseStudyDescriptionOffline('Multi-reader multi-case MRMC radiology AI ROC study with 6 radiologists').procedureId
    ).toBe('ccc-and-mrmc-diagnostic');
  });

  it('enforces browser-switch detection for Chrome Prompt API & WebGPU WebLLM, retains >= 4 permissive WebLLM presets, and executes mocked Prompt API sessions', async () => {
    const { DEFAULT_GEMINI_MODEL, DEFAULT_LLM_CONFIG, queryExternalBiostatLlm } = await import(
      '../ai/biostatCopilot'
    );
    const { probeOnDeviceCapabilities, WEBLLM_MODEL_PRESETS } = await import('../ai/onDeviceLlm');

    expect(DEFAULT_GEMINI_MODEL).toBe('gemini-3.8-flash');
    expect(DEFAULT_LLM_CONFIG.model).toBe('gemini-3.8-flash');
    expect(WEBLLM_MODEL_PRESETS.length).toBeGreaterThanOrEqual(4);
    expect(
      WEBLLM_MODEL_PRESETS.every(
        (m) => m.key.startsWith('qwen') || m.key.startsWith('phi')
      )
    ).toBe(true);
    const caps = await probeOnDeviceCapabilities();
    expect(caps.promptApiSupported).toBe(false);
    expect(caps.webGpuSupported).toBe(false);

    await expect(
      queryExternalBiostatLlm(AI_EXAMPLE_PROMPTS[0].promptZh, {
        ...DEFAULT_LLM_CONFIG,
        provider: 'chrome_prompt_api',
      })
    ).rejects.toThrow('BROWSER_SWITCH_REQUIRED_PROMPT_API');

    await expect(
      queryExternalBiostatLlm(AI_EXAMPLE_PROMPTS[0].promptZh, {
        ...DEFAULT_LLM_CONFIG,
        provider: 'webgpu_webllm',
      })
    ).rejects.toThrow('BROWSER_SWITCH_REQUIRED_WEBGPU');

    // Mock Chrome Built-in LanguageModel global to verify structured JSON parsing & session cleanup
    let destroyed = false;
    const g = globalThis as unknown as { LanguageModel?: unknown };
    g.LanguageModel = {
      availability: async () => 'available',
      create: async () => ({
        prompt: async () =>
          JSON.stringify({
            procedureId: 'logrank-survival',
            solveTarget: 'sample_size',
            params: { hazardRatio: 0.65, power: 0.9 },
            rationaleZh: 'Gemini Nano 端侧识别生存终点',
            rationaleEn: 'Gemini Nano on-device detected survival endpoint',
            auditNotesZh: ['端侧离线推理完成'],
            auditNotesEn: ['On-device inference complete'],
          }),
        destroy: () => {
          destroyed = true;
        },
      }),
    };

    try {
      const rec = await queryExternalBiostatLlm(AI_EXAMPLE_PROMPTS[1].promptZh, {
        ...DEFAULT_LLM_CONFIG,
        provider: 'chrome_prompt_api',
      });
      expect(rec.source).toBe('chrome_prompt_api');
      expect(rec.procedureId).toBe('logrank-survival');
      expect(rec.params.hazardRatio).toBe(0.65);
      expect(destroyed).toBe(true);
    } finally {
      delete g.LanguageModel;
    }
  });

  it('defaults to English (en), embeds dynamic APP_VERSION disclaimers, and generates localized UI & draft statements across all 9 languages', async () => {
    const pkg = await import('../../package.json');
    const {
      APP_VERSION,
      DEFAULT_LANGUAGE,
      formatProtocolStatement,
      getProtocolTranslateUi,
      getUiText,
      localizeText,
      SUPPORTED_LANGUAGES,
    } = await import('../i18n/locales');

    expect(APP_VERSION).toBe(pkg.default.version);
    expect(DEFAULT_LANGUAGE).toBe('en');
    expect(SUPPORTED_LANGUAGES.map((l) => l.code)).toEqual([
      'en',
      'zh',
      'zh-TW',
      'ja',
      'ko',
      'es',
      'fr',
      'de',
      'pt',
    ]);

    const sampleProc = PROCEDURE_MAP['two-sample-means'];
    const defaults = Object.fromEntries(
      sampleProc.parameters.map((p) => [p.key, p.defaultValue])
    );
    const sampleRow = executeProcedureGrid(sampleProc, 'sample_size', defaults).rows[0];

    const statements = new Set<string>();
    const translateBtns = new Set<string>();
    for (const langMeta of SUPPORTED_LANGUAGES) {
      const ui = getUiText(langMeta.code);
      expect(ui.subtitleTemplate(11, 70, 390).length).toBeGreaterThan(15);
      expect(ui.validatedChip(50, 50, 39, 70)).toContain('39/70');
      expect(ui.coreEnginesTab).not.toMatch(/\d/);
      expect(ui.fullCategoriesTab).not.toMatch(/\d/);
      expect(ui.validationDialogCaption(50, 39, 70)).toContain('50');
      expect(ui.validationDialogCaption(50, 39, 70)).toContain('12/12');
      expect(ui.tutorialBtn.length).toBeGreaterThan(2);
      expect(ui.aiCopilotBtn.length).toBeGreaterThan(2);
      expect(ui.targetSampleSize.length).toBeGreaterThan(2);

      const transUi = getProtocolTranslateUi(langMeta.code);
      expect(transUi.translateBtn.length).toBeGreaterThan(4);
      expect(transUi.hideTranslationBtn.length).toBeGreaterThan(2);
      translateBtns.add(transUi.translateBtn);

      const localizedTitle = localizeText(
        sampleProc.nameEn,
        sampleProc.nameZh,
        langMeta.code
      );
      expect(localizedTitle.length).toBeGreaterThan(3);

      const stmt = formatProtocolStatement(sampleProc, sampleRow, langMeta.code);
      expect(stmt.length, `Empty statement for ${langMeta.code}`).toBeGreaterThan(40);
      expect(stmt).toContain(String(sampleRow.totalN));
      expect(stmt).toContain(`PARETO v${APP_VERSION}`);
      statements.add(stmt);
    }
    expect(APP_VERSION).toBe('0.3.0');
    expect(getUiText('en').subtitleTemplate(11, 70, 390)).toContain(
      'AI-assisted power and sample-size evaluation for trials and omics research'
    );
    expect(statements.size).toBe(9);
    expect(translateBtns.size).toBe(9);

    expect(parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[0].promptEn).procedureId).toBe(
      'two-proportions'
    );
    expect(parseStudyDescriptionOffline(AI_EXAMPLE_PROMPTS[1].promptEn).procedureId).toBe(
      'logrank-survival'
    );
  });
});
