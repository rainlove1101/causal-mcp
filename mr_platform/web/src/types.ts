export interface GWASResult {
  id: string;
  trait: string;
  author: string;
  year: number;
  sample_size: number;
  n_snp: number;
  population: string;
  source: string;
  unit: string;
  build: string;
  pmid: string | null;
  url: string | null;
  category: string | null;
}

export interface MRMethodResult {
  method: string;
  n_snp: number;
  beta: number | null;
  se: number | null;
  pval: number | null;
  ci_lower: number | null;
  ci_upper: number | null;
  or: number | null;
}

export interface HeterogeneityResult {
  Q_statistic: number;
  Q_pval: number;
  I2: number;
  df: number;
}

export interface PleiotropyResult {
  egger_intercept: number;
  egger_intercept_se: number;
  egger_intercept_pval: number;
  i2_gx: number;
}

export interface MRAnalysisOutput {
  analysis_id?: string;
  _audit?: { analysis_id?: string | null };
  primary_method: string;
  primary_beta: number | null;
  primary_se: number | null;
  primary_pval: number | null;
  primary_ci: [number | null, number | null];
  results: MRMethodResult[];
  heterogeneity: HeterogeneityResult;
  pleiotropy: PleiotropyResult;
  diagnostics: {
    n_snp: number;
    consistent_across_methods: boolean;
    weak_instruments_present: boolean;
    mean_f_statistic: number;
    min_f_statistic: number;
    methods_run: string[];
  };
}

export interface MethodRecommendation {
  primary_method: string;
  sensitivity_methods: string[];
  recommendations?: Array<{
    method: string;
    why: string;
    limitations: string;
  }>;
  additional_checks?: string[];
}

export interface BidirectionalResult {
  forward: Pick<MRAnalysisOutput, 'primary_beta' | 'primary_pval' | 'primary_ci'>;
  reverse: Pick<MRAnalysisOutput, 'primary_beta' | 'primary_pval' | 'primary_ci'>;
  conclusion: {
    direction: 'nominal_association_A_to_B' | 'nominal_association_B_to_A' | 'nominal_association_both_directions' | 'inconclusive' | 'no_clear_nominal_association';
    strength: string;
    forward_pval: number | null;
    reverse_pval: number | null;
  };
}

export interface DrugTargetResult {
  gene: string;
  druggable: boolean;
  druggable_info: {
    mechanism: string;
    drugs: string[];
    indication?: string;
  } | null;
  prioritization_score: number;
  prioritization_priority: 'high' | 'medium' | 'low';
  n_instruments: number;
  mean_f_statistic: number;
  cis_mr_result: Pick<MRAnalysisOutput, 'primary_beta' | 'primary_pval' | 'primary_ci'>;
  score_breakdown: {
    mr_evidence: number;
    druggability_potential: number;
    instrument_strength: number;
    sample_size: number;
  };
}

export interface SensitivityResult {
  heterogeneity: HeterogeneityResult;
  pleiotropy: PleiotropyResult;
  leave_one_out: Array<{
    rsid_removed: string;
    beta: number | null;
    se: number | null;
    pval: number | null;
  }>;
  single_snp: Array<{
    rsid: string;
    beta: number;
    se: number;
    pval: number;
  }>;
  summary: {
    overall_robustness: 'robust' | 'cautious' | 'concerning';
    key_concerns: string[];
    n_instruments: number;
  };
}

export interface IVSelectionResult {
  selection_id?: string;
  n_instruments: number;
  instruments: Array<{
    rsid: string;
    chr: number | null;
    pos: number | null;
    ea: string | null;
    beta: number;
    se: number;
    pval: number;
    f_stat: number;
    steiger_correct: boolean;
  }>;
  diagnostic: Record<string, unknown>;
}

export interface SessionInfo {
  session_id: string;
  study_title: string;
  description: string;
  hypothesis: string;
  created_at: string;
  expires_at: string;
  steps: Array<{
    step: number;
    tool: string;
    params: Record<string, string>;
    status: string;
    created_at: string;
    result_summary: string;
  }>;
}

export type AnalysisStep = 'design' | 'instruments' | 'analysis' | 'sensitivity' | 'advanced' | 'report' | 'help';
