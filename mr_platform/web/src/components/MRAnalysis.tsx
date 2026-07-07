import { useEffect, useState } from 'react';
import { TrendingUp, Activity } from 'lucide-react';
import { useStore } from '../store';
import { selectInstruments, runMr, sensitivityAnalysis, fetchGwas } from '../mcp';
import type { MRAnalysisOutput, SensitivityResult } from '../types';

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

  const [autoRun, setAutoRun] = useState(false);

  // Auto-run pipeline if not already done
  useEffect(() => {
    if (autoRun || !selectedExposure || !selectedOutcome) return;
    setAutoRun(true);
    runPipeline();
  }, [selectedExposure, selectedOutcome]);

  const runPipeline = async () => {
    if (!selectedExposure || !selectedOutcome) return;
    setLoading(true);
    setError(null);

    try {
      // Step 0: Load GWAS data into server memory (required for real MCP mode)
      addLog('正在加载 GWAS 数据...');
      await fetchGwas(selectedExposure.id);
      await fetchGwas(selectedOutcome.id);
      addLog(`GWAS 数据已加载: ${selectedExposure.id}, ${selectedOutcome.id}`);

      // Step 1: IV selection
      addLog('正在选择工具变量...');
      const iv = await selectInstruments(selectedExposure.id, selectedOutcome.id);
      setIvResult(iv);
      addLog(`工具变量选择完成: ${iv.n_instruments} 个IV`);

      // Step 2: Run MR
      addLog('正在执行 MR 分析...');
      const mr = await runMr(selectedExposure.id, selectedOutcome.id, {
        outcomeIsBinary: selectedOutcome.unit === 'log odds',
        sessionId: sessionId || undefined,
      });
      setMrResult(mr);
      const betaStr = typeof mr.primary_beta === 'number' ? mr.primary_beta.toFixed(4) : String(mr.primary_beta ?? '—');
      addLog(`MR 分析完成: ${mr.primary_method || '?'} beta=${betaStr}`);

      // Step 3: Sensitivity
      addLog('正在执行敏感性分析...');
      const sens = await sensitivityAnalysis(selectedExposure.id, selectedOutcome.id, sessionId || undefined);
      setSensitivityResult(sens);
      addLog(`敏感性分析完成: ${sens.summary.overall_robustness}`);

      addLog('✅ 分析管道完成');
    } catch (e) {
      setError(`分析失败: ${e}`);
      addLog(`❌ 错误: ${e}`);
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
            <h1 className="card-header">MR 分析结果</h1>
            <p className="text-sm text-slate-500">
              {selectedExposure?.trait} → {selectedOutcome?.trait}
            </p>
          </div>
          <div className="flex gap-2">
            <button onClick={runPipeline} disabled={isLoading} className="btn-secondary text-sm">
              {isLoading ? <span className="spinner" /> : <TrendingUp size={16} />}
              <span className="ml-1">重新分析</span>
            </button>
          </div>
        </div>
      </div>

      {/* IV Summary */}
      {ivResult && (
        <div className="grid grid-cols-4 gap-4">
          <StatCard label="工具变量数" value={ivResult.n_instruments.toString()} />
          <StatCard label="平均 F 统计量" value={(ivResult.diagnostic.mean_f_statistic as number)?.toFixed(1) || '—'} />
          <StatCard label="最小 F 统计量" value={(ivResult.diagnostic.min_f_statistic as number)?.toFixed(1) || '—'} />
          <StatCard label="弱工具变量" value={ivResult.diagnostic.mean_f_statistic as number > 10 ? '无' : '⚠️ 有'} color="green" />
        </div>
      )}

      {/* MR Results */}
      {mrResult && (
        <div className="grid grid-cols-1 lg:grid-cols-2 gap-6">
          {/* Results Table */}
          <div className="card">
            <h2 className="card-header">因果效应估计</h2>
            <ResultsTable results={mrResult} />
          </div>

          {/* Forest Plot */}
          <div className="card">
            <h2 className="card-header">森林图</h2>
            <ForestPlot results={mrResult} />
          </div>
        </div>
      )}

      {/* Sensitivity */}
      {sensitivityResult && (
        <div className="card">
          <h2 className="card-header">敏感性分析</h2>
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
            <Activity size={18} /> 生成报告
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
            <th>方法</th>
            <th>SNP数</th>
            <th>Beta</th>
            <th>SE</th>
            <th>P值</th>
            <th>95% CI</th>
            {results.results[0]?.or && <th>OR</th>}
          </tr>
        </thead>
        <tbody>
          {results.results.map((r, i) => {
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
                {r.or && <td className="font-mono">{r.or.toFixed(3)}</td>}
              </tr>
            );
          })}
        </tbody>
      </table>

      {/* Diagnostics */}
      <div className="mt-4 p-3 bg-slate-50 rounded text-xs space-y-1">
        <p>
          <span className="text-slate-500">异质性:</span>{' '}
          Q = {results.heterogeneity.Q_statistic?.toFixed(1)}, p = {results.heterogeneity.Q_pval?.toFixed(3)},
          I² = {results.heterogeneity.I2?.toFixed(1)}%
        </p>
        <p>
          <span className="text-slate-500">多效性:</span>{' '}
          MR-Egger intercept = {results.pleiotropy.egger_intercept?.toFixed(4)},
          p = {results.pleiotropy.egger_intercept_pval?.toFixed(3)}
        </p>
        <p>
          <span className="text-slate-500">方法一致性:</span>{' '}
          {results.diagnostics.consistent_across_methods
            ? <span className="badge-green">一致</span>
            : <span className="badge-yellow">不一致</span>}
        </p>
      </div>
    </div>
  );
}

function ForestPlot({ results }: { results: MRAnalysisOutput }) {
  if (!results || !results.results || !Array.isArray(results.results)) {
    return <p className="text-sm text-slate-400">无结果数据</p>;
  }
  const validResults = results.results.filter(r => r && r.beta !== null && r.se !== null);
  if (validResults.length === 0) return <p className="text-sm text-slate-400">无结果</p>;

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
        <span className="text-sm text-slate-600">整体稳健性:</span>
        <span className={robustnessColor[result.summary.overall_robustness]}>
          {result.summary.overall_robustness === 'robust' ? '稳健' :
           result.summary.overall_robustness === 'cautious' ? '需谨慎' : '有关切'}
        </span>
        {result.summary.key_concerns.length > 0 && (
          <span className="text-xs text-red-600">{result.summary.key_concerns.length} 个关切</span>
        )}
      </div>

      {result.summary.key_concerns.length > 0 && (
        <div className="p-3 bg-red-50 rounded border border-red-100">
          <p className="text-xs font-medium text-red-700 mb-1">关切事项:</p>
          <ul className="list-disc list-inside text-xs text-red-600 space-y-1">
            {result.summary.key_concerns.map((c, i) => <li key={i}>{c}</li>)}
          </ul>
        </div>
      )}

      {/* Leave-one-out mini plot */}
      <div>
        <p className="text-xs font-medium text-slate-500 mb-2">Leave-one-out 分析</p>
        <LooPlot looData={result.leave_one_out} />
      </div>
    </div>
  );
}

function LooPlot({ looData }: { looData: SensitivityResult['leave_one_out'] }) {
  const valid = looData.filter(d => d.beta !== null && d.beta !== undefined);
  if (valid.length === 0) return <p className="text-xs text-slate-400">无数据</p>;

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
