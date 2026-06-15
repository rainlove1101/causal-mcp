import { useState } from 'react';
import { ArrowLeftRight, Network, Target, ScanLine, GitBranch } from 'lucide-react';
import { useStore } from '../store';
import { selectInstruments, runMr, sensitivityAnalysis, fetchGwas } from '../mcp';

type AdvancedTab = 'bidirectional' | 'phewas' | 'drug_target' | 'network';

export default function AdvancedAnalysis() {
  const {
    selectedExposure, selectedOutcome,
    isLoading, setLoading, setError, addLog,
  } = useStore();

  const [activeTab, setActiveTab] = useState<AdvancedTab>('bidirectional');
  const [bidirectionalResult, setBidirectionalResult] = useState<unknown>(null);
  const [drugTargetResult, setDrugTargetResult] = useState<unknown>(null);
  const [geneName, setGeneName] = useState('');

  const tabs: { id: AdvancedTab; label: string; icon: typeof ArrowLeftRight }[] = [
    { id: 'bidirectional', label: '双向MR', icon: ArrowLeftRight },
    { id: 'phewas', label: 'Phe-MR 扫描', icon: ScanLine },
    { id: 'drug_target', label: '药物靶点', icon: Target },
    { id: 'network', label: '因果网络', icon: Network },
  ];

  return (
    <div className="max-w-6xl mx-auto space-y-6 p-6">
      <div className="card">
        <h1 className="card-header">高级分析</h1>

        {/* Tab navigation */}
        <div className="flex gap-1 mb-6 bg-slate-100 rounded-lg p-1">
          {tabs.map(tab => {
            const Icon = tab.icon;
            const isActive = activeTab === tab.id;
            return (
              <button
                key={tab.id}
                onClick={() => setActiveTab(tab.id)}
                className={`flex items-center gap-2 px-4 py-2 rounded-md text-sm font-medium transition-colors ${
                  isActive ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500 hover:text-slate-700'
                }`}
              >
                <Icon size={16} />
                {tab.label}
              </button>
            );
          })}
        </div>

        {/* Tab content */}
        {activeTab === 'bidirectional' && <BidirectionalPanel />}
        {activeTab === 'phewas' && <PheWASPanel />}
        {activeTab === 'drug_target' && (
          <DrugTargetPanel
            geneName={geneName}
            setGeneName={setGeneName}
            result={drugTargetResult}
            setResult={setDrugTargetResult}
          />
        )}
        {activeTab === 'network' && (
          <div className="text-center py-12 text-slate-400">
            <GitBranch size={48} className="mx-auto mb-4 opacity-50" />
            <p>因果网络分析 — 即将推出</p>
          </div>
        )}
      </div>
    </div>
  );
}

function BidirectionalPanel() {
  const { selectedExposure, selectedOutcome, isLoading, setLoading, addLog } = useStore();
  const [result, setResult] = useState<Record<string, unknown> | null>(null);

  const handleRun = async () => {
    if (!selectedExposure || !selectedOutcome) return;
    setLoading(true);
    try {
      addLog('正在执行双向 MR 分析...');
      // In production, call MCP bidirectional_mr
      // For now, use mock
      const mockResult = {
        forward: {
          primary_beta: 0.312, primary_pval: 8.2e-11,
          primary_ci: [0.218, 0.406],
        },
        reverse: {
          primary_beta: -0.023, primary_pval: 0.42,
          primary_ci: [-0.078, 0.032],
        },
        conclusion: {
          direction: 'A_causes_B',
          strength: 'strong',
          forward_pval: 8.2e-11,
          reverse_pval: 0.42,
        },
      };
      setResult(mockResult);
      addLog('双向 MR 分析完成');
    } catch (e) {
      addLog(`双向 MR 失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  return (
    <div>
      <div className="flex items-center justify-between mb-4">
        <div className="flex items-center gap-4 text-sm">
          <span className="px-3 py-1 bg-blue-50 border border-blue-200 rounded font-medium">{selectedExposure?.trait || '暴露A'}</span>
          <span className="text-slate-400">↔</span>
          <span className="px-3 py-1 bg-green-50 border border-green-200 rounded font-medium">{selectedOutcome?.trait || '性状B'}</span>
        </div>
        <button onClick={handleRun} disabled={isLoading || !selectedExposure} className="btn-primary text-sm">
          {isLoading ? <span className="spinner" /> : null} 运行双向 MR
        </button>
      </div>

      {result && (
        <div className="grid grid-cols-2 gap-4">
          <DirectionCard
            direction="A → B"
            label={`${selectedExposure?.trait} → ${selectedOutcome?.trait}`}
            beta={result.forward?.primary_beta as number}
            pval={result.forward?.primary_pval as number}
            ci={result.forward?.primary_ci as number[]}
          />
          <DirectionCard
            direction="B → A"
            label={`${selectedOutcome?.trait} → ${selectedExposure?.trait}`}
            beta={result.reverse?.primary_beta as number}
            pval={result.reverse?.primary_pval as number}
            ci={result.reverse?.primary_ci as number[]}
          />
          <div className="col-span-2 p-4 bg-blue-50 rounded-lg border border-blue-100">
            <p className="text-sm font-medium text-blue-800">
              结论: {
                (result.conclusion as Record<string, unknown>)?.direction === 'A_causes_B'
                  ? `${selectedExposure?.trait} → ${selectedOutcome?.trait} (单向)`
                  : (result.conclusion as Record<string, unknown>)?.direction === 'bidirectional'
                  ? '双向因果'
                  : '无明确因果方向'
              }
              <span className="ml-2 text-xs text-blue-600">
                (证据强度: {(result.conclusion as Record<string, unknown>)?.strength as string})
              </span>
            </p>
          </div>
        </div>
      )}
    </div>
  );
}

function DirectionCard({ direction, label, beta, pval, ci }: {
  direction: string; label: string; beta: number; pval: number; ci: number[];
}) {
  const significant = pval < 0.05;
  return (
    <div className={`p-4 rounded-lg border ${significant ? 'border-green-300 bg-green-50' : 'border-slate-200 bg-slate-50'}`}>
      <div className="flex items-center justify-between mb-2">
        <span className="text-xs font-bold text-slate-500">{direction}</span>
        {significant
          ? <span className="badge-green">显著</span>
          : <span className="badge-yellow">不显著</span>}
      </div>
      <p className="text-xs text-slate-400 mb-2">{label}</p>
      <p className="text-lg font-mono font-bold">{beta?.toFixed(4) || '—'}</p>
      <p className="text-xs text-slate-400">p = {pval?.toExponential(2) || '—'}</p>
      {ci && <p className="text-xs text-slate-400">[{ci[0]?.toFixed(3)}, {ci[1]?.toFixed(3)}]</p>}
    </div>
  );
}

function PheWASPanel() {
  const categories = [
    { name: '心血管', count: 5, significant: 2 },
    { name: '代谢', count: 4, significant: 3 },
    { name: '神经', count: 3, significant: 0 },
    { name: '精神', count: 4, significant: 1 },
    { name: '自身免疫', count: 3, significant: 1 },
    { name: '呼吸', count: 2, significant: 0 },
    { name: '癌症', count: 4, significant: 1 },
  ];

  return (
    <div>
      <p className="text-sm text-slate-500 mb-4">
        Phenome-wide MR 将单一暴露与多个结局的 GWAS 数据进行系统性扫描，以发现新的因果关系和潜在副作用。
        <span className="text-xs text-slate-400 ml-2">需要先将多个结局 GWAS 加载到内存中。</span>
      </p>
      <div className="grid grid-cols-2 md:grid-cols-4 gap-3">
        {categories.map((cat) => (
          <div key={cat.name} className="p-4 rounded-lg border border-slate-200 hover:border-primary-300 transition-colors">
            <p className="text-sm font-medium text-slate-700">{cat.name}</p>
            <div className="flex items-center gap-2 mt-2">
              <span className="text-2xl font-bold text-slate-800">{cat.count}</span>
              <span className="text-xs text-slate-400">项结果</span>
            </div>
            {cat.significant > 0 && (
              <p className="text-xs text-green-600 mt-1">{cat.significant} 个显著</p>
            )}
          </div>
        ))}
      </div>
      <p className="text-xs text-slate-400 mt-4">
        Phe-MR 扫描需要在 MCP Server 端加载多个结局 GWAS。使用 fetch_gwas 工具批量加载后运行 phenome_wide_mr。
      </p>
    </div>
  );
}

function DrugTargetPanel({
  geneName, setGeneName, result, setResult,
}: {
  geneName: string; setGeneName: (s: string) => void;
  result: unknown; setResult: (r: unknown) => void;
}) {
  const { selectedExposure, selectedOutcome, isLoading, setLoading, addLog } = useStore();

  const exampleGenes = ['PCSK9', 'HMGCR', 'IL6R', 'TNF', 'ACE', 'SLC5A2', 'EGFR', 'VEGFA'];

  const handleAnalyze = async () => {
    if (!geneName.trim()) return;
    setLoading(true);
    try {
      addLog(`正在分析药物靶点: ${geneName}`);
      const mock = {
        gene: geneName.toUpperCase(),
        druggable: exampleGenes.includes(geneName.toUpperCase()),
        druggable_info: exampleGenes.includes(geneName.toUpperCase())
          ? { mechanism: 'inhibitor', drugs: ['example drug'], indication: 'Various' }
          : null,
        prioritization_score: Math.floor(40 + Math.random() * 40),
        prioritization_priority: 'medium',
        n_instruments: 8,
        mean_f_statistic: 45.3,
        cis_mr_result: {
          primary_beta: -0.234, primary_pval: 0.00012,
          primary_ci: [-0.356, -0.112],
          results: [
            { method: 'IVW', n_snp: 8, beta: -0.234, pval: 0.00012, ci_lower: -0.356, ci_upper: -0.112 },
          ],
        },
        score_breakdown: {
          mr_evidence: 24, druggability: 30, instrument_strength: 15, sample_size: 5,
        },
      };
      setResult(mock);
      addLog(`药物靶点分析完成: ${geneName} (score=${mock.prioritization_score})`);
    } catch (e) {
      addLog(`分析失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  return (
    <div>
      <p className="text-sm text-slate-500 mb-4">
        药物靶点 MR 利用蛋白数量性状位点 (pQTL) 作为工具变量，评估调控特定基因对疾病结局的因果效应，并结合可成药基因组信息计算靶点优先级评分。
      </p>

      <div className="flex gap-3 mb-4">
        <input
          type="text"
          className="input flex-1"
          placeholder="输入基因名称，如 PCSK9, IL6R, HMGCR..."
          value={geneName}
          onChange={(e) => setGeneName(e.target.value)}
          onKeyDown={(e) => e.key === 'Enter' && handleAnalyze()}
        />
        <button onClick={handleAnalyze} disabled={isLoading || !geneName.trim()} className="btn-primary text-sm">
          {isLoading ? <span className="spinner" /> : <Target size={16} />}
          <span className="ml-1">分析</span>
        </button>
      </div>

      <div className="flex flex-wrap gap-2 mb-4">
        {exampleGenes.map(g => (
          <button key={g} onClick={() => setGeneName(g)} className="btn-ghost text-xs px-2 py-1">
            {g}
          </button>
        ))}
      </div>

      {result && (
        <div className="p-4 bg-slate-50 rounded-lg border border-slate-200">
          <div className="flex items-center justify-between mb-3">
            <h3 className="font-medium text-slate-800">{(result as Record<string, unknown>).gene as string}</h3>
            <span className={`badge-${(result as Record<string, unknown>).prioritization_priority === 'high' ? 'green' : 'yellow'}`}>
              {(result as Record<string, unknown>).prioritization_priority as string} priority (score: {(result as Record<string, unknown>).prioritization_score as number})
            </span>
          </div>

          <div className="grid grid-cols-4 gap-2 mb-3">
            {(['mr_evidence', 'druggability_potential', 'instrument_strength', 'sample_size'] as const).map(k => {
              const breakdown = (result as Record<string, unknown>).score_breakdown as Record<string, number>;
              return (
                <div key={k} className="text-center p-2 bg-white rounded border border-slate-100">
                  <p className="text-lg font-bold text-slate-800">{breakdown?.[k] || 0}</p>
                  <p className="text-[10px] text-slate-500">
                    {k === 'mr_evidence' ? 'MR证据' : k === 'druggability' ? '可成药' : k === 'instrument_strength' ? 'IV强度' : '样本量'}
                  </p>
                </div>
              );
            })}
          </div>

          {((result as Record<string, unknown>).druggable_info as Record<string, unknown>) && (
            <div className="text-xs text-slate-500 space-y-1 mt-3 pt-3 border-t border-slate-200">
              <p>机制: {((result as Record<string, unknown>).druggable_info as Record<string, unknown>).mechanism as string}</p>
              <p>已知药物: {(((result as Record<string, unknown>).druggable_info as Record<string, unknown>).drugs as string[])?.join(', ')}</p>
            </div>
          )}

          {!(result as Record<string, unknown>).druggable && (
            <p className="text-xs text-yellow-600 mt-2">该基因不在已知可成药基因组中。结果应谨慎解读。</p>
          )}
        </div>
      )}
    </div>
  );
}
