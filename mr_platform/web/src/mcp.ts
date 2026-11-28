import type {
  GWASResult,
  IVSelectionResult,
  MRAnalysisOutput,
  MethodRecommendation,
  SensitivityResult,
} from './types';

// Legacy HTTP UI adapter — reuses tool handlers; this is not an MCP transport.
// MCP clients use the canonical stdio service. The browser uses this HTTP adapter.
// Demo responses are a separate UI preview mode and are never research results.

const MCP_SERVER_URL = '/mcp';  // Proxied by Vite to localhost:8765
let openGwasJwt = '';
export function getOpenGwasJwt(): string { return openGwasJwt; }

// Deliberately in-memory only. Reloading the page clears the credential.
export function setOpenGwasJwt(jwt: string): void {
  openGwasJwt = jwt.trim();
}

export type RuntimeMode = 'unknown' | 'real-mcp' | 'demo-fallback';

interface RuntimeState {
  mode: RuntimeMode;
  lastTool: string | null;
  lastError: string | null;
  serverUrl: string;
}

const runtimeState: RuntimeState = {
  mode: 'unknown',
  lastTool: null,
  lastError: null,
  serverUrl: MCP_SERVER_URL,
};

export function getMcpRuntimeState(): RuntimeState {
  return { ...runtimeState };
}

export interface DownloadArtifact { filename: string; content_utf8: string; sha256: string; }
export async function verifyArtifact(artifact: DownloadArtifact): Promise<void> {
  const hash = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(artifact.content_utf8));
  const actual = Array.from(new Uint8Array(hash), b => b.toString(16).padStart(2, '0')).join('');
  if (actual !== artifact.sha256) throw new Error('Downloaded artifact checksum mismatch');
}
export async function downloadArtifact(artifact: DownloadArtifact): Promise<void> {
  await verifyArtifact(artifact);
  const url = URL.createObjectURL(new Blob([artifact.content_utf8], { type: 'text/plain;charset=utf-8' }));
  const link = document.createElement('a'); link.href = url; link.download = artifact.filename;
  document.body.appendChild(link); link.click(); link.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 1000);
}
interface McpResponse {
  artifact?: DownloadArtifact;
  content: Array<{ type: string; text: string }>;
  isError?: boolean;
}

class McpToolError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'McpToolError';
  }
}

function getErrorMessage(err: unknown): string {
  return err instanceof Error ? err.message : String(err);
}

function isNetworkFailure(err: unknown): boolean {
  const message = getErrorMessage(err);
  return err instanceof TypeError || /failed to fetch|network|load failed/i.test(message);
}

async function mcpCall(toolName: string, args: Record<string, unknown>): Promise<unknown> {
  runtimeState.lastTool = toolName;
  try {
    const resp = await fetch(MCP_SERVER_URL, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        jsonrpc: '2.0',
        method: 'tools/call',
        params: {
          name: toolName,
          arguments: openGwasJwt ? { ...args, opengwas_jwt: openGwasJwt } : args,
        },
        id: Date.now(),
      }),
    });

    if (!resp.ok) {
      throw new McpToolError(`Analysis service error: ${resp.status} ${resp.statusText}`);
    }

    const data: McpResponse = await resp.json();
    if (data.isError) {
      throw new McpToolError(data.content?.[0]?.text || 'Unknown analysis service error');
    }

    const text = data.content?.[0]?.text;
    if (!text) throw new McpToolError('Empty analysis service response');

    const parsed = JSON.parse(text) as unknown;
    if (
      parsed &&
      typeof parsed === 'object' &&
      'error' in parsed &&
      typeof (parsed as { error?: unknown }).error === 'string'
    ) {
      throw new McpToolError((parsed as { error: string }).error);
    }

    runtimeState.mode = 'real-mcp';
    runtimeState.lastError = null;
    return data.artifact && parsed && typeof parsed === 'object' ? { ...parsed, download: data.artifact } : parsed;
  } catch (err) {
    if (err instanceof McpToolError || !isNetworkFailure(err)) {
      runtimeState.lastError = getErrorMessage(err);
      throw err;
    }

    if (new URLSearchParams(window.location.search).get('demo') !== '1') {
      runtimeState.lastError = getErrorMessage(err);
      throw err;
    }
    // Explicit ?demo=1 enables a UI preview when the HTTP adapter is unreachable.
    console.warn(`MCP ${toolName} unavailable, using mock:`, err);
    runtimeState.mode = 'demo-fallback';
    runtimeState.lastError = getErrorMessage(err);
    return mockMcpCall(toolName, args);
  }
}

// ============================================================
// Public API — mirrors the MCP tools defined in server.py
// ============================================================

export async function searchGwas(
  traitKeyword: string,
  options: {
    sourceFilter?: string;
    population?: string;
    minSampleSize?: number;
    maxResults?: number;
  } = {}
): Promise<GWASResult[]> {
  const result = await mcpCall('search_gwas', {
    trait_keyword: traitKeyword,
    source_filter: options.sourceFilter || 'all',
    population: options.population || 'all',
    min_sample_size: options.minSampleSize || 0,
    max_results: options.maxResults || 20,
    use_api: Boolean(openGwasJwt),
  }) as { results: GWASResult[]; n_results: number };
  return result.results;
}

export async function fetchGwas(gwasId: string, snpList?: string[]): Promise<{ id: string; data_mode?: string; warnings?: string[] }> {
  return mcpCall('fetch_gwas', { gwas_id: gwasId, use_api: Boolean(openGwasJwt), ...(snpList ? { snp_list: snpList } : {}) }) as Promise<{ id: string; data_mode?: string; warnings?: string[] }>;
}

export async function harmoniseData(
  exposureId: string,
  outcomeId: string
): Promise<unknown> {
  return mcpCall('harmonise_data', {
    exposure_gwas_id: exposureId,
    outcome_gwas_id: outcomeId,
  });
}

export async function selectInstruments(
  exposureId: string,
  outcomeId: string,
  options: {
    pThreshold?: number;
    ldClumpKb?: number;
    ldR2Threshold?: number;
    fStatThreshold?: number;
    steigerFilter?: boolean;
    sessionId?: string;
    clumping?: 'opengwas' | 'distance';
  } = {}
): Promise<IVSelectionResult> {
  return mcpCall('select_instruments', {
    exposure_gwas_id: exposureId,
    outcome_gwas_id: outcomeId,
    p_threshold: options.pThreshold || 5e-8,
    ld_clump_kb: options.ldClumpKb || 10000,
    ld_r2_threshold: options.ldR2Threshold || 0.001,
    f_stat_threshold: options.fStatThreshold || 10,
    steiger_filter: options.steigerFilter ?? false,
    session_id: options.sessionId || '',
    clumping: options.clumping ?? (openGwasJwt ? 'opengwas' : 'distance'),
  }) as Promise<IVSelectionResult>;
}

export function requireAnalysisId(result: Pick<MRAnalysisOutput, 'analysis_id' | '_audit'>): string {
  const primary = result.analysis_id;
  const audited = result._audit?.analysis_id;
  if (primary && audited && primary !== audited) throw new Error('Conflicting saved analysis identifiers.');
  const id = primary || audited;
  if (typeof id !== 'string' || !id.trim()) throw new Error('Re-run the analysis in a session to create its saved report.');
  return id.trim();
}

export async function runMr(
  exposureId: string,
  outcomeId: string,
  options: {
    methods?: string[];
    nBootstrap?: number;
    outcomeIsBinary?: boolean;
    sessionId?: string;
    selectionId?: string;
    instrumentSnps?: string[];
  } = {}
): Promise<MRAnalysisOutput> {
  const result = await mcpCall('run_mr', {
    exposure_gwas_id: exposureId,
    outcome_gwas_id: outcomeId,
    methods: options.methods || ['ivw', 'mr_egger', 'weighted_median'],
    n_bootstrap: options.nBootstrap || 1000,
    outcome_is_binary: options.outcomeIsBinary || false,
    session_id: options.sessionId || '',
    selection_id: options.selectionId,
    instrument_snps: options.instrumentSnps,
  }) as MRAnalysisOutput;
  return { ...result, analysis_id: requireAnalysisId(result) };
}

export async function sensitivityAnalysis(
  exposureId: string,
  outcomeId: string,
  sessionId?: string,
  selectionId?: string,
  instrumentSnps?: string[]
): Promise<SensitivityResult> {
  return mcpCall('sensitivity_analysis', {
    exposure_gwas_id: exposureId,
    outcome_gwas_id: outcomeId,
    session_id: sessionId || '',
    selection_id: selectionId,
    instrument_snps: instrumentSnps,
  }) as Promise<SensitivityResult>;
}

export async function createSession(
  title: string,
  description: string = '',
  hypothesis: string = ''
): Promise<{ session_id: string; created_at: string; expires_at: string }> {
  return mcpCall('create_session', {
    study_title: title,
    description,
    hypothesis,
  }) as Promise<{ session_id: string; created_at: string; expires_at: string }>;
}

export async function getSessionSummary(sessionId: string): Promise<unknown> {
  return mcpCall('get_session_summary', { session_id: sessionId });
}

export async function exportSession(
  sessionId: string, format: 'json' | 'r_script' | 'python_script' = 'json'
): Promise<void> {
  const result = await mcpCall('export_session', { session_id: sessionId, format }) as { download?: DownloadArtifact };
  if (!result.download) throw new Error('The analysis service did not return a downloadable artifact.');
  await downloadArtifact(result.download);
}

export async function generateReport(
  sessionId: string,
  options: {
    format?: 'md' | 'html';
    template?: 'standard';
    analysisId?: string;
    language?: 'en' | 'zh';
  } = {}
): Promise<{ report_path: string; report_preview: string; download?: DownloadArtifact }> {
  if (!options.analysisId?.trim()) throw new Error('Select a saved analysis before generating its report.');
  return mcpCall('generate_report', {
    session_id: sessionId,
    format: options.format || 'md',
    template: options.template || 'standard',
    language: options.language || 'en',
    analysis_id: options.analysisId,
  }) as Promise<{ report_path: string; report_preview: string; download?: DownloadArtifact }>;
}

export async function interpretResults(
  sessionId: string,
  audience: 'researcher' | 'clinician' | 'lay' = 'researcher'
): Promise<unknown> {
  return mcpCall('interpret_results', {
    session_id: sessionId,
    audience,
  });
}

export async function recommendMethods(options: {
  exposureType?: string;
  expectedNInstruments?: number;
  expectedHeritability?: number;
  knownPleiotropyRisk?: string;
  outcomeType?: string;
  outcomeSampleSize?: number;
} = {}): Promise<MethodRecommendation> {
  return mcpCall('recommend_methods', {
    exposure_type: options.exposureType || 'continuous',
    expected_n_instruments: options.expectedNInstruments || 10,
    expected_heritability: options.expectedHeritability || 0.1,
    known_pleiotropy_risk: options.knownPleiotropyRisk || 'moderate',
    outcome_type: options.outcomeType || 'binary',
    outcome_sample_size: options.outcomeSampleSize || 50000,
  }) as Promise<MethodRecommendation>;
}

// ============================================================
// Mock fallback — returns realistic demo data
// ============================================================

async function mockMcpCall(toolName: string, args: Record<string, unknown>): Promise<unknown> {
  // Simulate network latency
  await new Promise(r => setTimeout(r, 800 + Math.random() * 1200));

  switch (toolName) {
    case 'search_gwas': {
      const kw = (args.trait_keyword as string || '').toLowerCase();
      return mockSearchGwas(kw);
    }
    case 'run_mr': {
      return mockRunMr();
    }
    case 'sensitivity_analysis': {
      return mockSensitivityAnalysis();
    }
    case 'select_instruments': {
      return mockSelectInstruments();
    }
    case 'create_session': {
      return {
        session_id: `mr_${Date.now().toString(36)}`,
        created_at: new Date().toISOString(),
        expires_at: new Date(Date.now() + 30 * 86400000).toISOString(),
      };
    }
    case 'generate_report': {
      return {
        report_path: '/tmp/report.md',
        report_preview: '# MR Analysis Report\n\nMock report content...',
      };
    }
    case 'recommend_methods': {
      return {
        primary_method: 'IVW (fixed effects)',
        sensitivity_methods: ['Weighted Median', 'MR-Egger'],
        recommendations: [
          { method: 'IVW (fixed effects)', why: 'Most efficient when instruments are valid', limitations: 'Sensitive to pleiotropy' },
        ],
        additional_checks: ['Verify F-statistics > 10 for all instruments'],
      };
    }
    case 'fetch_gwas': {
      // Return a basic success response — the mock pipeline doesn't need real data
      return { id: args.gwas_id, n_snp_total: 50, source: 'demo data (mock fallback)' };
    }
    case 'harmonise_data': {
      return { n_harmonised: 45, n_removed: 5, removal_reasons: [], harmonised_snps: [] };
    }
    case 'run_colocalization': {
      return { pp_h0: 0.0, pp_h1: 0.0, pp_h2: 0.0, pp_h3: 0.2, pp_h4: 0.8, pp_h4_conditional: 0.8, n_snps: 500 };
    }
    case 'interpret_results': {
      return { claims: [], confidence_score: 0.85, overclaim_detected: false, strobe_compliant: true };
    }
    case 'export_session': {
      return { format: args.format || 'json', content: '{}' };
    }
    case 'get_session_summary': {
      return { session_id: args.session_id || 'demo', steps_completed: 3, status: 'completed' };
    }
    case 'multivariable_mr':
    case 'bidirectional_mr':
    case 'phenome_wide_mr':
    case 'drug_target_mr':
    case 'search_qtl':
    case 'fetch_qtl':
    case 'run_qtl_mr':
    case 'mediation_mr':
    case 'multi_exposure_mr':
    case 'multi_outcome_mr': {
      return { status: 'ok', note: 'Mock not implemented for advanced tool; returning empty result', results: [] };
    }
    default:
      return { error: `Mock not implemented for: ${toolName}` };
  }
}

function mockSearchGwas(kw: string): { results: GWASResult[]; n_results: number } {
  const catalog: GWASResult[] = [
    { id: 'ieu-a-2', trait: 'Body mass index', author: 'Locke et al.', year: 2015, sample_size: 339224, n_snp: 2555510, population: 'European', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '25673413', url: null, category: 'Anthropometric' },
    { id: 'ieu-b-40', trait: 'Body mass index', author: 'Yengo et al.', year: 2018, sample_size: 681275, n_snp: 2277808, population: 'European', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '30124842', url: null, category: 'Anthropometric' },
    { id: 'ieu-a-7', trait: 'Coronary heart disease', author: 'CARDIoGRAMplusC4D', year: 2015, sample_size: 184305, n_snp: 9472755, population: 'Mixed', source: 'ieu', unit: 'log odds', build: 'GRCh37', pmid: '26343387', url: null, category: 'Cardiovascular' },
    { id: 'ieu-a-23', trait: 'Type 2 diabetes', author: 'Morris et al.', year: 2012, sample_size: 149821, n_snp: 2542534, population: 'European', source: 'ieu', unit: 'log odds', build: 'GRCh37', pmid: '22885922', url: null, category: 'Metabolic' },
    { id: 'ieu-a-299', trait: 'HDL cholesterol', author: 'Willer et al.', year: 2013, sample_size: 188577, n_snp: 2522925, population: 'Mixed', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '24097068', url: null, category: 'Lipids' },
    { id: 'ieu-a-300', trait: 'LDL cholesterol', author: 'Willer et al.', year: 2013, sample_size: 188577, n_snp: 2521464, population: 'Mixed', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '24097068', url: null, category: 'Lipids' },
    { id: 'ieu-a-302', trait: 'Triglycerides', author: 'Willer et al.', year: 2013, sample_size: 188577, n_snp: 2530460, population: 'Mixed', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '24097068', url: null, category: 'Lipids' },
    { id: 'ieu-a-89', trait: 'Height', author: 'Wood et al.', year: 2014, sample_size: 253288, n_snp: 2550858, population: 'European', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '25282103', url: null, category: 'Anthropometric' },
    { id: 'ieu-a-25', trait: 'Systolic blood pressure', author: 'Intl Consortium', year: 2011, sample_size: 201529, n_snp: 2559344, population: 'European', source: 'ieu', unit: 'mmHg', build: 'GRCh37', pmid: '21909110', url: null, category: 'Cardiovascular' },
    { id: 'ieu-a-31', trait: 'Rheumatoid arthritis', author: 'Okada et al.', year: 2014, sample_size: 103638, n_snp: 8434570, population: 'Mixed', source: 'ieu', unit: 'log odds', build: 'GRCh37', pmid: '24390342', url: null, category: 'Autoimmune' },
    { id: 'ieu-a-97', trait: 'Atrial fibrillation', author: 'Christophersen et al.', year: 2017, sample_size: 537409, n_snp: 8048563, population: 'Mixed', source: 'ieu', unit: 'log odds', build: 'GRCh37', pmid: '28416818', url: null, category: 'Cardiovascular' },
    { id: 'ieu-b-25', trait: 'Smoking initiation', author: 'Liu et al.', year: 2019, sample_size: 1232091, n_snp: 6654450, population: 'European', source: 'ieu', unit: 'log odds', build: 'GRCh37', pmid: '30643251', url: null, category: 'Lifestyle' },
    { id: 'ieu-a-794', trait: 'C-reactive protein', author: 'Ligthart et al.', year: 2018, sample_size: 204402, n_snp: 10223583, population: 'European', source: 'ieu', unit: 'SD', build: 'GRCh37', pmid: '30388399', url: null, category: 'Inflammatory' },
  ];

  const filtered = catalog.filter(g =>
    g.trait.toLowerCase().includes(kw) ||
    g.id.toLowerCase().includes(kw) ||
    (g.category || '').toLowerCase().includes(kw)
  );

  return { results: filtered.slice(0, 20), n_results: filtered.length };
}

function mockRunMr(): MRAnalysisOutput {
  return {
    primary_method: 'IVW (fixed effects)',
    primary_beta: 0.312,
    primary_se: 0.048,
    primary_pval: 8.2e-11,
    primary_ci: [0.218, 0.406],
    results: [
      { method: 'IVW (fixed effects)', n_snp: 45, beta: 0.312, se: 0.048, pval: 8.2e-11, ci_lower: 0.218, ci_upper: 0.406, or: 1.366 },
      { method: 'MR-Egger', n_snp: 45, beta: 0.278, se: 0.092, pval: 0.0034, ci_lower: 0.098, ci_upper: 0.458, or: 1.321 },
      { method: 'Weighted Median', n_snp: 45, beta: 0.295, se: 0.062, pval: 2.0e-6, ci_lower: 0.174, ci_upper: 0.416, or: 1.343 },
      { method: 'Weighted Mode', n_snp: 45, beta: 0.334, se: 0.085, pval: 1.3e-4, ci_lower: 0.167, ci_upper: 0.501, or: 1.397 },
    ],
    heterogeneity: { Q_statistic: 52.3, Q_pval: 0.18, I2: 15.9, df: 44 },
    pleiotropy: { egger_intercept: -0.0021, egger_intercept_se: 0.0038, egger_intercept_pval: 0.58, i2_gx: 94.2 },
    diagnostics: {
      n_snp: 45,
      consistent_across_methods: true,
      weak_instruments_present: false,
      mean_f_statistic: 38.5,
      min_f_statistic: 21.3,
      methods_run: ['IVW (fixed effects)', 'MR-Egger', 'Weighted Median', 'Weighted Mode'],
    },
  };
}

function mockSensitivityAnalysis(): SensitivityResult {
  // Use deterministic pseudo-random for consistent rendering
  const seededRandom = (i: number, offset: number) => {
    const x = Math.sin(i * 127.1 + offset) * 43758.5453;
    return x - Math.floor(x);
  };

  return {
    heterogeneity: { Q_statistic: 52.3, Q_pval: 0.18, I2: 15.9, df: 44 },
    pleiotropy: { egger_intercept: -0.0021, egger_intercept_se: 0.0038, egger_intercept_pval: 0.58, i2_gx: 94.2 },
    leave_one_out: Array.from({ length: 45 }, (_, i) => ({
      rsid_removed: `rs${1000000 + i}`,
      beta: 0.312 + (seededRandom(i, 1) - 0.5) * 0.04,
      se: 0.049 + (seededRandom(i, 2) - 0.5) * 0.005,
      pval: seededRandom(i, 3) * 0.001,
    })),
    single_snp: Array.from({ length: 45 }, (_, i) => ({
      rsid: `rs${1000000 + i}`,
      beta: 0.312 + (seededRandom(i, 4) - 0.5) * 0.5,
      se: 0.15 + seededRandom(i, 5) * 0.1,
      pval: seededRandom(i, 6),
    })),
    summary: {
      overall_robustness: 'robust',
      key_concerns: [],
      n_instruments: 45,
    },
  };
}

function mockSelectInstruments(): IVSelectionResult {
  const seededRandom = (i: number, offset: number) => {
    const x = Math.sin(i * 127.1 + offset) * 43758.5453;
    return x - Math.floor(x);
  };
  return {
    n_instruments: 45,
    instruments: Array.from({ length: 45 }, (_, i) => ({
      rsid: `rs${1000000 + i}`,
      chr: (i % 22) + 1,
      pos: Math.floor(seededRandom(i, 7) * 250000000),
      ea: ['A', 'C', 'G', 'T'][Math.floor(seededRandom(i, 8) * 4)],
      beta: (seededRandom(i, 9) - 0.5) * 0.05,
      se: 0.008 + seededRandom(i, 10) * 0.004,
      pval: seededRandom(i, 11) * 1e-8,
      f_stat: 25 + seededRandom(i, 12) * 60,
      steiger_correct: true,
    })),
    diagnostic: {
      n_original: 5000000,
      n_after_p_filter: 320,
      n_after_ld_clump: 48,
      n_final: 45,
      p_threshold: 5e-8,
      mean_f_statistic: 38.5,
      min_f_statistic: 21.3,
    },
  };
}
