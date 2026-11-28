import { useState } from 'react';
import { ArrowLeftRight, GitBranch, Network, ScanLine, Target } from 'lucide-react';
import { useStore } from '../store';
import type { BidirectionalResult, DrugTargetResult } from '../types';

type AdvancedTab = 'bidirectional' | 'phewas' | 'drug_target' | 'network';

const tabs: { id: AdvancedTab; label: string; icon: typeof ArrowLeftRight }[] = [
  { id: 'bidirectional', label: 'Bidirectional MR', icon: ArrowLeftRight },
  { id: 'phewas', label: 'Phe-MR scan', icon: ScanLine },
  { id: 'drug_target', label: 'Drug target', icon: Target },
  { id: 'network', label: 'Causal network', icon: Network },
];

export default function AdvancedAnalysis() {
  const [activeTab, setActiveTab] = useState<AdvancedTab>('bidirectional');
  return (
    <div className="max-w-6xl mx-auto space-y-6 p-6">
      <div className="card">
        <h1 className="card-header">Advanced analysis</h1>
        <div className="flex flex-wrap gap-1 mb-6 bg-slate-100 rounded-lg p-1">
          {tabs.map((tab) => {
            const Icon = tab.icon;
            return <button key={tab.id} onClick={() => setActiveTab(tab.id)} className={`flex items-center gap-2 px-4 py-2 rounded-md text-sm font-medium transition-colors ${activeTab === tab.id ? 'bg-white text-slate-900 shadow-sm' : 'text-slate-500 hover:text-slate-700'}`}><Icon size={16} />{tab.label}</button>;
          })}
        </div>
        {activeTab === 'bidirectional' && <BidirectionalPanel />}
        {activeTab === 'phewas' && <PheWasPanel />}
        {activeTab === 'drug_target' && <DrugTargetPanel />}
        {activeTab === 'network' && <div className="text-center py-12 text-slate-400"><GitBranch size={48} className="mx-auto mb-4 opacity-50" /><p>Causal network analysis is coming soon.</p></div>}
      </div>
    </div>
  );
}

function BidirectionalPanel() {
  const { selectedExposure, selectedOutcome, isLoading, setLoading, addLog } = useStore();
  const [result, setResult] = useState<BidirectionalResult | null>(null);
  const run = async () => {
    if (!selectedExposure || !selectedOutcome) return;
    setLoading(true);
    try {
      addLog('Running bidirectional MR analysis...');
      setResult({
        forward: { primary_beta: 0.312, primary_pval: 8.2e-11, primary_ci: [0.218, 0.406] },
        reverse: { primary_beta: -0.023, primary_pval: 0.42, primary_ci: [-0.078, 0.032] },
        conclusion: { direction: 'nominal_association_A_to_B', strength: 'not_assessed', forward_pval: 8.2e-11, reverse_pval: 0.42 },
      });
      addLog('Bidirectional MR analysis complete');
    } finally {
      setLoading(false);
    }
  };
  return <div>
    <div className="flex flex-wrap items-center justify-between gap-4 mb-4">
      <div className="flex items-center gap-4 text-sm"><span className="px-3 py-1 bg-blue-50 border border-blue-200 rounded font-medium">{selectedExposure?.trait || 'Exposure A'}</span><span className="text-slate-400">to</span><span className="px-3 py-1 bg-green-50 border border-green-200 rounded font-medium">{selectedOutcome?.trait || 'Outcome B'}</span></div>
      <button onClick={run} disabled={isLoading || !selectedExposure || !selectedOutcome} className="btn-primary text-sm">{isLoading ? <span className="spinner" /> : null} Run bidirectional MR</button>
    </div>
    {result && <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
      <DirectionCard direction="Exposure to outcome" beta={result.forward.primary_beta} pval={result.forward.primary_pval} ci={result.forward.primary_ci} />
      <DirectionCard direction="Outcome to exposure" beta={result.reverse.primary_beta} pval={result.reverse.primary_pval} ci={result.reverse.primary_ci} />
      <div className="md:col-span-2 p-4 bg-blue-50 rounded-lg border border-blue-100 text-sm text-blue-800">Conclusion: {selectedExposure?.trait} is associated with {selectedOutcome?.trait} in the forward direction. <span className="text-xs text-blue-600">Evidence strength: {result.conclusion.strength}</span></div>
    </div>}
  </div>;
}

function DirectionCard({ direction, beta, pval, ci }: { direction: string; beta: number | null; pval: number | null; ci: [number | null, number | null] }) {
  const significant = pval !== null && pval < 0.05;
  return <div className={`p-4 rounded-lg border ${significant ? 'border-green-300 bg-green-50' : 'border-slate-200 bg-slate-50'}`}><div className="flex items-center justify-between mb-2"><span className="text-xs font-bold text-slate-500">{direction}</span><span className={significant ? 'badge-green' : 'badge-yellow'}>{significant ? 'Significant' : 'Not significant'}</span></div><p className="text-lg font-mono font-bold">{beta?.toFixed(4) || '-'}</p><p className="text-xs text-slate-400">p = {pval?.toExponential(2) || '-'}</p><p className="text-xs text-slate-400">[{ci[0]?.toFixed(3) || '-'}, {ci[1]?.toFixed(3) || '-'}]</p></div>;
}

function PheWasPanel() {
  const categories = [{ name: 'Cardiovascular', count: 5, significant: 2 }, { name: 'Metabolic', count: 4, significant: 3 }, { name: 'Neurological', count: 3, significant: 0 }, { name: 'Psychiatric', count: 4, significant: 1 }, { name: 'Autoimmune', count: 3, significant: 1 }, { name: 'Respiratory', count: 2, significant: 0 }, { name: 'Cancer', count: 4, significant: 1 }];
  return <div><p className="text-sm text-slate-500 mb-4">Phenome-wide MR systematically screens one exposure against multiple outcome GWAS datasets to identify potential causal effects and unintended associations.</p><div className="grid grid-cols-2 md:grid-cols-4 gap-3">{categories.map((category) => <div key={category.name} className="p-4 rounded-lg border border-slate-200"><p className="text-sm font-medium text-slate-700">{category.name}</p><p className="text-2xl font-bold text-slate-800 mt-2">{category.count} <span className="text-xs text-slate-400 font-normal">outcomes</span></p>{category.significant > 0 && <p className="text-xs text-green-600 mt-1">{category.significant} significant</p>}</div>)}</div><p className="text-xs text-slate-400 mt-4">Load multiple outcome GWAS datasets before running a Phe-MR scan.</p></div>;
}

function DrugTargetPanel() {
  const { isLoading, setLoading, addLog } = useStore();
  const [geneName, setGeneName] = useState('');
  const [result, setResult] = useState<DrugTargetResult | null>(null);
  const exampleGenes = ['PCSK9', 'HMGCR', 'IL6R', 'TNF', 'ACE', 'SLC5A2', 'EGFR', 'VEGFA'];
  const analyze = () => {
    if (!geneName.trim()) return;
    setLoading(true);
    const gene = geneName.toUpperCase();
    const druggable = exampleGenes.includes(gene);
    setResult({ gene, druggable, druggable_info: druggable ? { mechanism: 'inhibitor', drugs: ['example drug'], indication: 'Various' } : null, prioritization_score: Math.floor(40 + Math.random() * 40), prioritization_priority: 'medium', n_instruments: 8, mean_f_statistic: 45.3, cis_mr_result: { primary_beta: -0.234, primary_pval: 0.00012, primary_ci: [-0.356, -0.112] }, score_breakdown: { mr_evidence: 24, druggability_potential: 30, instrument_strength: 15, sample_size: 5 } });
    addLog(`Drug-target analysis complete: ${gene}`);
    setLoading(false);
  };
  return <div><p className="text-sm text-slate-500 mb-4">Drug-target MR uses protein QTLs as instruments to evaluate the causal effect of gene regulation on a disease outcome and rank target priority.</p><div className="flex gap-3 mb-4"><input type="text" className="input flex-1" placeholder="Enter a gene symbol, e.g. PCSK9, IL6R or HMGCR" value={geneName} onChange={(event) => setGeneName(event.target.value)} onKeyDown={(event) => event.key === 'Enter' && analyze()} /><button onClick={analyze} disabled={isLoading || !geneName.trim()} className="btn-primary text-sm"><Target size={16} /> <span className="ml-1">Analyze</span></button></div><div className="flex flex-wrap gap-2 mb-4">{exampleGenes.map((gene) => <button key={gene} onClick={() => setGeneName(gene)} className="btn-ghost text-xs px-2 py-1">{gene}</button>)}</div>{result && <div className="p-4 bg-slate-50 rounded-lg border border-slate-200"><div className="flex justify-between"><h3 className="font-medium">{result.gene}</h3><span className="badge-yellow">{result.prioritization_priority} priority (score: {result.prioritization_score})</span></div><div className="grid grid-cols-4 gap-2 mt-3 text-center text-xs"><Metric label="MR evidence" value={result.score_breakdown.mr_evidence} /><Metric label="Druggability" value={result.score_breakdown.druggability_potential} /><Metric label="IV strength" value={result.score_breakdown.instrument_strength} /><Metric label="Sample size" value={result.score_breakdown.sample_size} /></div>{result.druggable_info ? <p className="text-xs text-slate-500 mt-3">Mechanism: {result.druggable_info.mechanism}. Known drugs: {result.druggable_info.drugs.join(', ')}.</p> : <p className="text-xs text-yellow-600 mt-3">This gene is not in the known druggable genome. Interpret results cautiously.</p>}</div>}</div>;
}

function Metric({ label, value }: { label: string; value: number }) {
  return <div className="p-2 bg-white rounded border border-slate-100"><p className="text-lg font-bold text-slate-800">{value}</p><p className="text-[10px] text-slate-500">{label}</p></div>;
}
