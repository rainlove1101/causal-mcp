import { useEffect, useState } from 'react';
import { TrendingUp, Activity } from 'lucide-react';
import { useStore } from '../store';
import { selectInstruments, runMr, sensitivityAnalysis, fetchGwas } from '../mcp';
import type { IVSelectionResult, MRAnalysisOutput, SensitivityResult } from '../types';

function responseError(value: unknown, fallback: string): string {
  if (value && typeof value === 'object' && 'error' in value) {
    const err = (value as { error?: unknown }).error;
    if (typeof err === 'string' && err.trim()) return err;
  }
  return fallback;
}

function assertIvResult(value: unknown): asserts value is IVSelectionResult {
  if (!value || typeof value !== 'object' || typeof (value as IVSelectionResult).n_instruments !== 'number') {
    throw new Error(responseError(value, 'IV selection returned no usable result'));
  }
}

function assertMrResult(value: unknown): asserts value is MRAnalysisOutput {
  if (!value || typeof value !== 'object' || !Array.isArray((value as MRAnalysisOutput).results)) {
    throw new Error(responseError(value, 'MR analysis returned no usable result'));
  }
}

function assertSensitivityResult(value: unknown): asserts value is SensitivityResult {
  if (!value || typeof value !== 'object' || !(value as SensitivityResult).summary) {
    throw new Error(responseError(value, 'Sensitivity analysis returned no usable result'));
  }
}

function displayError(err: unknown): string {
  return err instanceof Error ? err.message : String(err);
}

const autoRunKeys = new Set<string>();

export default function MRAnalysisPanel() {
  const {
    selectedExposure, selectedOutcome,
    sessionId,
    ivResult, setIvResult,
    mrResult, setMrResult,
    sensitivityResult, setSensitivityResult,
    isLoading, setLoading, setError, addLog,
    setCurrentStep,
  } = useStore();

  const [provenance, setProvenance] = useState<string[]>([]);

  // Auto-run pipeline if not already done
  useEffect(() => {
    if (!selectedExposure || !selectedOutcome || !sessionId) return;
    const key = `${sessionId || 'no-session'}:${selectedExposure.id}:${selectedOutcome.id}`;
    if (autoRunKeys.has(key)) return;
    autoRunKeys.add(key);
    runPipeline();
  }, [sessionId, selectedExposure?.id, selectedOutcome?.id]);

  const runPipeline = async () => {
    if (!selectedExposure || !selectedOutcome || !sessionId) return;
    setLoading(true);
    setError(null);
    setIvResult(null); setMrResult(null); setSensitivityResult(null); setProvenance([]);

    try {
      // Step 0: Load GWAS data into server memory (required for real MCP mode)
      addLog('Loading GWAS data...');
      const exposureSource = await fetchGwas(selectedExposure.id);
      setProvenance([`${exposureSource.id}: ${exposureSource.data_mode || 'unknown'}. ${(exposureSource.warnings || []).join(' ')}`]);

      addLog(`GWAS data loaded: ${selectedExposure.id}, ${selectedOutcome.id}`);

      // Step 1: IV selection
      addLog('Selecting instruments...');
      const iv = await selectInstruments(selectedExposure.id, selectedOutcome.id, { sessionId });
      assertIvResult(iv);
      if (!iv.selection_id || !iv.instruments.length) throw new Error('No qualifying instruments; analysis stopped.');
      setIvResult(iv);
      const instrumentSnps = iv.instruments.map(item => item.rsid);
      // Retrieve outcome associations for the selected exposure SNPs, without outcome-significance selection.
      const outcomeSource = await fetchGwas(selectedOutcome.id, instrumentSnps);
      setProvenance(old => [...old, `${outcomeSource.id}: ${outcomeSource.data_mode || 'unknown'}. ${(outcomeSource.warnings || []).join(' ')}`]);
      addLog(`Instrument selection complete: ${iv.n_instruments} IVs`);

      // Step 2: Run MR
      addLog('Running MR analysis...');
      const mr = await runMr(selectedExposure.id, selectedOutcome.id, {
        outcomeIsBinary: selectedOutcome.unit === 'log odds',
        sessionId, selectionId: iv.selection_id, instrumentSnps,
      });
      assertMrResult(mr);
      setMrResult(mr);
      const betaStr = typeof mr.primary_beta === 'number' ? mr.primary_beta.toFixed(4) : String(mr.primary_beta ?? '—');
      addLog(`MR analysis complete: ${mr.primary_method || '?'} beta=${betaStr}`);

      // Step 3: Sensitivity
      addLog('Running sensitivity analysis...');
      const sens = await sensitivityAnalysis(selectedExposure.id, selectedOutcome.id, sessionId, iv.selection_id, instrumentSnps);
      assertSensitivityResult(sens);
      setSensitivityResult(sens);
      addLog(`Sensitivity analysis complete: ${sens.summary.overall_robustness}`);

      addLog('Analysis pipeline complete');
    } catch (e) {
      const message = displayError(e);
      setError(`Analysis failed: ${message}`);
      addLog(`Error: ${message}`);
    } finally {
      setLoading(false);
    }
  };

  return (
    <div className="max-w-6xl mx-auto space-y-6 p-6">
      {/* Header */}
      <div className="card">
        <div className="flex items-center justify-between">
          <div>
            <h1 className="card-header">MR analysis results</h1>
            <p className="text-sm text-slate-500">
              {selectedExposure?.trait} → {selectedOutcome?.trait}
            </p>
          </div>
          <div className="flex gap-2">
            <button onClick={runPipeline} disabled={isLoading} className="btn-secondary text-sm">
              {isLoading ? <span className="spinner" /> : <TrendingUp size={16} />}
              <span className="ml-1">Run again</span>
            </button>
          </div>
        </div>
      </div>

      {ivResult && <p className="text-xs text-slate-600">Selection: {String(ivResult.diagnostic.clumping_method || 'see exported diagnostics')}. Distance pruning is not LD clumping. Steiger screening is unavailable.</p>}
      {provenance.length > 0 && <div className="border border-amber-200 bg-amber-50 p-3 rounded text-xs text-amber-900"><strong>Dataset provenance</strong>{provenance.map(p => <p key={p}>{p}</p>)}<p>Connection status does not certify input identity. Synthetic data are software checks.</p></div>}
      {/* IV Summary */}
      {ivResult && (
        <div className="grid grid-cols-4 gap-4">
          <StatCard label="Instruments" value={ivResult.n_instruments.toString()} />
          <StatCard label="Mean F-statistic" value={(ivResult.diagnostic.mean_f_statistic as number)?.toFixed(1) || '—'} />
          <StatCard label="Minimum F-statistic" value={(ivResult.diagnostic.min_f_statistic as number)?.toFixed(1) || '—'} />
          <StatCard label="Minimum F threshold" value={typeof ivResult.diagnostic.min_f_statistic === 'number' ? (ivResult.diagnostic.min_f_statistic >= 10 ? 'Met' : 'Below 10') : 'Unavailable'} />
        </div>
      )}

      {/* MR Results */}
      {mrResult && (
        <div className="grid grid-cols-1 lg:grid-cols-2 gap-6">
          {/* Results Table */}
          <div className="card">
            <h2 className="card-header">Causal effect estimates</h2>
            <ResultsTable results={mrResult} />
          </div>

          {/* Forest Plot */}
          <div className="card">
            <h2 className="card-header">Forest plot</h2>
            <ForestPlot results={mrResult} />
          </div>
        </div>
      )}

      {/* Sensitivity */}
      {sensitivityResult && (
        <div className="card">
          <h2 className="card-header">Sensitivity analysis</h2>
          <SensitivitySummary result={sensitivityResult} />
        </div>
      )}

      {/* Report Button */}
      {mrResult && sensitivityResult && (
        <div className="flex justify-end">
          <button
            onClick={() => setCurrentStep('report')}
            className="btn-primary flex items-center gap-2"
          >
            <Activity size={18} /> Generate report
          </button>
        </div>
      )}
    </div>
  );
}

type StatColor = 'blue' | 'green' | 'yellow';

function StatCard({ label, value, color = 'blue' }: { label: string; value: string; color?: StatColor }) {
  const colorMap = { blue: 'border-blue-200 bg-blue-50', green: 'border-green-200 bg-green-50', yellow: 'border-yellow-200 bg-yellow-50' };
  const textMap = { blue: 'text-blue-800', green: 'text-green-800', yellow: 'text-yellow-800' };
  return (
    <div className={`rounded-lg border p-4 ${colorMap[color] || colorMap.blue}`}>
      <p className="text-xs text-slate-500">{label}</p>
      <p className={`text-2xl font-bold ${textMap[color] || textMap.blue}`}>{value}</p>
    </div>
  );
}

function ResultsTable({ results }: { results: MRAnalysisOutput }) {
  const rows = Array.isArray(results.results) ? results.results : [];
  const showOr = rows.some((r) => typeof r.or === 'number');
  if (rows.length === 0) {
    return <p className="text-sm text-slate-400">No MR results available.</p>;
  }

  const formatP = (p: number | null) => {
    if (p === null || p === undefined) return '—';
    if (p < 0.001) return p.toExponential(2);
    return p.toFixed(4);
  };

  return (
    <div className="overflow-x-auto">
      <table className="table-mr">
        <thead>
          <tr>
            <th>Method</th>
            <th>SNPs</th>
            <th>Beta</th>
            <th>SE</th>
            <th>P value</th>
            <th>95% CI</th>
            {showOr && <th>OR</th>}
          </tr>
        </thead>
        <tbody>
          {rows.map((r, i) => {
            const isPrimary = r.method === results.primary_method;
            return (
              <tr key={i} className={isPrimary ? 'bg-primary-50' : ''}>
                <td className="font-medium">
                  {isPrimary && <span className="text-primary-600 mr-1">★</span>}
                  {r.method}
                </td>
                <td>{r.n_snp}</td>
                <td className="font-mono">{r.beta?.toFixed(4) || '—'}</td>
                <td className="font-mono">{r.se?.toFixed(4) || '—'}</td>
                <td className="font-mono">{formatP(r.pval)}</td>
                <td className="font-mono text-xs">[{r.ci_lower?.toFixed(4)}, {r.ci_upper?.toFixed(4)}]</td>
                {showOr && <td className="font-mono">{typeof r.or === 'number' ? r.or.toFixed(3) : '-'}</td>}
              </tr>
            );
          })}
        </tbody>
      </table>

      {/* Diagnostics */}
      <div className="mt-4 p-3 bg-slate-50 rounded text-xs space-y-1">
        <p>
          <span className="text-slate-500">Heterogeneity:</span>{' '}
          Q = {results.heterogeneity.Q_statistic?.toFixed(1)}, p = {results.heterogeneity.Q_pval?.toFixed(3)},
          I² = {results.heterogeneity.I2?.toFixed(1)}%
        </p>
        <p>
          <span className="text-slate-500">Pleiotropy:</span>{' '}
          MR-Egger intercept = {results.pleiotropy.egger_intercept?.toFixed(4)},
          p = {results.pleiotropy.egger_intercept_pval?.toFixed(3)}
        </p>
        <p>
          <span className="text-slate-500">Method consistency:</span>{' '}
          {results.diagnostics.consistent_across_methods === null || results.diagnostics.consistent_across_methods === undefined
            ? <span className="badge-yellow">Not assessable</span>
            : results.diagnostics.consistent_across_methods
            ? <span className="badge-green">Consistent</span>
            : <span className="badge-yellow">Inconsistent</span>}
        </p>
      </div>
    </div>
  );
}

function ForestPlot({ results }: { results: MRAnalysisOutput }) {
  if (!results || !results.results || !Array.isArray(results.results)) {
    return <p className="text-sm text-slate-400">No result data available.</p>;
  }
  const validResults = results.results.filter(r => r && r.beta !== null && r.se !== null);
  if (validResults.length === 0) return <p className="text-sm text-slate-400">No results available.</p>;

  const padding = 80;
  const height = validResults.length * 36 + 50;
  const plotWidth = 420;
  const xMin = Math.min(...validResults.map(r => (r.ci_lower || 0)), 0) - 0.05;
  const xMax = Math.max(...validResults.map(r => (r.ci_upper || 0)), 0) + 0.05;
  // Add margin: at least ±0.3 from zero, or 15% from data range
  const xMinPadded = Math.min(xMin, -0.3);
  const xMaxPadded = Math.max(xMax, 0.3);
  const xRange = xMaxPadded - xMinPadded;

  const xScale = (v: number) => padding + ((v - xMinPadded) / xRange) * (plotWidth - padding * 2);

  return (
    <div className="overflow-x-auto">
      <svg width={plotWidth + 160} height={height} className="text-xs">
        {/* Null line */}
        <line x1={xScale(0)} y1={10} x2={xScale(0)} y2={height - 20} stroke="#cbd5e1" strokeDasharray="4 4" />

        {validResults.map((r, i) => {
          const y = 35 + i * 36;
          const ciLo = r.ci_lower || 0;
          const ciHi = r.ci_upper || 0;
          const beta = r.beta || 0;

          return (
            <g key={i}>
              {/* Method name */}
              <text x={5} y={y + 4} fill="#475569" className="text-[11px]">{r.method}</text>

              {/* CI line */}
              <line x1={xScale(ciLo)} y1={y} x2={xScale(ciHi)} y2={y} stroke="#64748b" strokeWidth={2} />

              {/* Point estimate */}
              <circle cx={xScale(beta)} cy={y} r={4} fill="#2563eb" />

              {/* OR label */}
              <text x={plotWidth + 10} y={y + 4} fill="#475569" className="text-[10px] font-mono">
                {beta.toFixed(3)} [{ciLo.toFixed(3)}, {ciHi.toFixed(3)}]
              </text>
            </g>
          );
        })}

        {/* X-axis labels */}
        <text x={xScale(xMinPadded)} y={height - 5} fill="#94a3b8" textAnchor="start" className="text-[10px]">{xMinPadded.toFixed(2)}</text>
        <text x={xScale((xMinPadded + xMaxPadded) / 2)} y={height - 5} fill="#94a3b8" textAnchor="middle" className="text-[10px]">{((xMinPadded + xMaxPadded) / 2).toFixed(2)}</text>
        <text x={xScale(xMaxPadded)} y={height - 5} fill="#94a3b8" textAnchor="end" className="text-[10px]">{xMaxPadded.toFixed(2)}</text>
      </svg>
    </div>
  );
}

function SensitivitySummary({ result }: { result: SensitivityResult }) {
  const robustnessColor = {
    robust: 'badge-green',
    cautious: 'badge-yellow',
    concerning: 'badge-red',
  };

  return (
    <div className="space-y-4">
      <div className="flex items-center gap-4">
        <span className="text-sm text-slate-600">Overall robustness:</span>
        <span className={robustnessColor[result.summary.overall_robustness]}>
          {result.summary.overall_robustness === 'robust' ? 'Robust' :
           result.summary.overall_robustness === 'cautious' ? 'Cautious' : 'Concerning'}
        </span>
        {result.summary.key_concerns.length > 0 && (
          <span className="text-xs text-red-600">{result.summary.key_concerns.length} concerns</span>
        )}
      </div>

      {result.summary.key_concerns.length > 0 && (
        <div className="p-3 bg-red-50 rounded border border-red-100">
          <p className="text-xs font-medium text-red-700 mb-1">Concerns:</p>
          <ul className="list-disc list-inside text-xs text-red-600 space-y-1">
            {result.summary.key_concerns.map((c, i) => <li key={i}>{c}</li>)}
          </ul>
        </div>
      )}

      {/* Leave-one-out mini plot */}
      <div>
        <p className="text-xs font-medium text-slate-500 mb-2">Leave-one-out analysis</p>
        <LooPlot looData={result.leave_one_out} />
      </div>
    </div>
  );
}

function LooPlot({ looData }: { looData: SensitivityResult['leave_one_out'] }) {
  const valid = looData.filter(d => d.beta !== null && d.beta !== undefined);
  if (valid.length === 0) return <p className="text-xs text-slate-400">No data available.</p>;

  const w = 500, h = Math.max(80, valid.length * 14 + 30);
  const betas = valid.map(d => d.beta!);
  const allMin = Math.min(...betas) - 0.05;
  const allMax = Math.max(...betas) + 0.05;
  const range = allMax - allMin || 0.1;

  const scale = (v: number) => 60 + ((v - allMin) / range) * (w - 120);

  return (
    <div className="overflow-x-auto">
      <svg width={w} height={h} className="text-[10px]">
        <line x1={scale(betas.reduce((a, b) => a + b, 0) / betas.length)} y1={5} x2={scale(betas.reduce((a, b) => a + b, 0) / betas.length)} y2={h - 5} stroke="#cbd5e1" strokeDasharray="3 3" />
        {valid.map((d, i) => (
          <circle key={i} cx={scale(d.beta!)} cy={15 + i * 14} r={3} fill="#3b82f6" opacity={0.7} />
        ))}
      </svg>
    </div>
  );
}
