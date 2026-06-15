import { useState } from 'react';
import { Search, ChevronRight, Database, Users, FileText } from 'lucide-react';
import { useStore } from '../store';
import { searchGwas, createSession, recommendMethods } from '../mcp';
import type { GWASResult } from '../types';

export default function StudyDesign() {
  const {
    exposureQuery, outcomeQuery,
    setExposureQuery, setOutcomeQuery,
    exposureResults, setExposureResults,
    outcomeResults, setOutcomeResults,
    selectedExposure, setSelectedExposure,
    selectedOutcome, setSelectedOutcome,
    setSessionId, setCurrentStep,
    isLoading, setLoading, setError, addLog,
  } = useStore();

  const [hypothesis, setHypothesis] = useState('');
  const [methodsRec, setMethodsRec] = useState<unknown>(null);

  const handleSearchExposure = async () => {
    if (!exposureQuery.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const results = await searchGwas(exposureQuery);
      setExposureResults(results);
      addLog(`搜索暴露: "${exposureQuery}" → ${results.length} 个数据集`);
    } catch (e) {
      setError(`搜索失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  const handleSearchOutcome = async () => {
    if (!outcomeQuery.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const results = await searchGwas(outcomeQuery);
      setOutcomeResults(results);
      addLog(`搜索结局: "${outcomeQuery}" → ${results.length} 个数据集`);
    } catch (e) {
      setError(`搜索失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  const handleStartAnalysis = async () => {
    if (!selectedExposure || !selectedOutcome) return;

    setLoading(true);
    try {
      // Create session
      const session = await createSession(
        `${selectedExposure.trait} → ${selectedOutcome.trait}`,
        `MR analysis of ${selectedExposure.trait} on ${selectedOutcome.trait}`,
        hypothesis,
      );
      setSessionId(session.session_id);
      addLog(`会话创建: ${session.session_id}`);

      // Get method recommendations
      try {
        const rec = await recommendMethods({
          exposureType: 'continuous',
          outcomeType: selectedOutcome.unit === 'log odds' ? 'binary' : 'continuous',
        });
        setMethodsRec(rec);
        addLog('方法推荐已生成');
      } catch { /* non-critical */ }

      setCurrentStep('instruments');
    } catch (e) {
      setError(`启动失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  return (
    <div className="max-w-4xl mx-auto space-y-6 p-6">
      <div className="card">
        <h1 className="card-header">研究设计向导</h1>
        <p className="text-sm text-slate-500 mb-4">
          选择暴露和结局的GWAS数据集，启动孟德尔随机化分析。
        </p>

        {/* Hypothesis */}
        <div className="mb-6">
          <label className="block text-sm font-medium text-slate-700 mb-1">
            研究假设 (可选)
          </label>
          <input
            type="text"
            className="input"
            placeholder="例：评估 BMI 对冠心病的因果效应"
            value={hypothesis}
            onChange={(e) => setHypothesis(e.target.value)}
          />
        </div>

        {/* Exposure selection */}
        <div className="mb-6 p-4 bg-blue-50 rounded-lg border border-blue-100">
          <h2 className="text-sm font-semibold text-blue-800 mb-3 flex items-center gap-2">
            <span className="w-6 h-6 rounded-full bg-blue-600 text-white text-xs flex items-center justify-center">1</span>
            选择暴露 (Exposure)
          </h2>
          <div className="flex gap-2">
            <input
              type="text"
              className="input flex-1"
              placeholder="搜索暴露性状，如：Body mass index, LDL cholesterol..."
              value={exposureQuery}
              onChange={(e) => setExposureQuery(e.target.value)}
              onKeyDown={(e) => e.key === 'Enter' && handleSearchExposure()}
            />
            <button onClick={handleSearchExposure} disabled={isLoading} className="btn-primary flex items-center gap-1">
              <Search size={16} /> 搜索
            </button>
          </div>
          {exposureResults.length > 0 && (
            <GwasResultList
              results={exposureResults}
              selected={selectedExposure}
              onSelect={(g) => {
                setSelectedExposure(g);
                addLog(`选择暴露: ${g.trait} (${g.id}, n=${g.sample_size.toLocaleString()})`);
              }}
            />
          )}
        </div>

        {/* Outcome selection */}
        <div className="mb-6 p-4 bg-green-50 rounded-lg border border-green-100">
          <h2 className="text-sm font-semibold text-green-800 mb-3 flex items-center gap-2">
            <span className="w-6 h-6 rounded-full bg-green-600 text-white text-xs flex items-center justify-center">2</span>
            选择结局 (Outcome)
          </h2>
          <div className="flex gap-2">
            <input
              type="text"
              className="input flex-1"
              placeholder="搜索结局性状，如：Coronary heart disease, Type 2 diabetes..."
              value={outcomeQuery}
              onChange={(e) => setOutcomeQuery(e.target.value)}
              onKeyDown={(e) => e.key === 'Enter' && handleSearchOutcome()}
            />
            <button onClick={handleSearchOutcome} disabled={isLoading} className="btn-primary flex items-center gap-1">
              <Search size={16} /> 搜索
            </button>
          </div>
          {outcomeResults.length > 0 && (
            <GwasResultList
              results={outcomeResults}
              selected={selectedOutcome}
              onSelect={(g) => {
                setSelectedOutcome(g);
                addLog(`选择结局: ${g.trait} (${g.id}, n=${g.sample_size.toLocaleString()})`);
              }}
            />
          )}
        </div>

        {/* Method recommendations */}
        {methodsRec && (
          <div className="mb-4 p-3 bg-slate-50 rounded border border-slate-200">
            <p className="text-xs font-medium text-slate-500 mb-1">推荐方法</p>
            <p className="text-sm text-slate-700">
              主方法: <span className="font-mono font-medium">{(methodsRec as Record<string, unknown>).primary_method as string}</span>
              <span className="text-slate-400 mx-2">|</span>
              敏感性: <span className="font-mono">{(methodsRec as Record<string, unknown>).sensitivity_methods as string[]}</span>
            </p>
          </div>
        )}

        {/* Start button */}
        <div className="flex justify-end">
          <button
            onClick={handleStartAnalysis}
            disabled={!selectedExposure || !selectedOutcome || isLoading}
            className="btn-primary flex items-center gap-2 disabled:opacity-50"
          >
            {isLoading ? <span className="spinner" /> : <ChevronRight size={18} />}
            开始分析
          </button>
        </div>
      </div>
    </div>
  );
}

function GwasResultList({
  results, selected, onSelect,
}: {
  results: GWASResult[]; selected: GWASResult | null; onSelect: (g: GWASResult) => void;
}) {
  return (
    <div className="mt-3 space-y-2 max-h-64 overflow-y-auto">
      {results.map((g) => {
        const isSelected = selected?.id === g.id;
        return (
          <div
            key={g.id}
            onClick={() => onSelect(g)}
            className={`p-3 rounded-md border cursor-pointer transition-colors ${
              isSelected
                ? 'border-primary-500 bg-primary-50 ring-1 ring-primary-500'
                : 'border-slate-200 bg-white hover:border-slate-300 hover:bg-slate-50'
            }`}
          >
            <div className="flex items-center justify-between">
              <div className="flex items-center gap-2">
                <span className="text-sm font-medium text-slate-800">{g.trait}</span>
                <span className="badge-blue">{g.source}</span>
              </div>
              <span className="text-xs text-slate-400 font-mono">{g.id}</span>
            </div>
            <div className="flex items-center gap-4 mt-1 text-xs text-slate-500">
              <span className="flex items-center gap-1"><Users size={12} /> n={g.sample_size.toLocaleString()}</span>
              <span className="flex items-center gap-1"><Database size={12} /> {g.population}</span>
              <span className="flex items-center gap-1"><FileText size={12} /> {g.author} ({g.year})</span>
              {g.pmid && (
                <a href={`https://pubmed.ncbi.nlm.nih.gov/${g.pmid}`} target="_blank" rel="noopener"
                  className="text-primary-600 hover:underline" onClick={(e) => e.stopPropagation()}>
                  PMID: {g.pmid}
                </a>
              )}
            </div>
          </div>
        );
      })}
    </div>
  );
}
