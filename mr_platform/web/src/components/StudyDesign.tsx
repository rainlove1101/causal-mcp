import { useState } from 'react';
import { Search, ChevronRight, Database, Users, FileText, KeyRound } from 'lucide-react';
import { useStore } from '../store';
import { searchGwas, createSession, recommendMethods, setOpenGwasJwt, getOpenGwasJwt } from '../mcp';
import type { GWASResult, MethodRecommendation } from '../types';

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
  const [openGwasToken, setOpenGwasToken] = useState(getOpenGwasJwt());
  const [methodsRec, setMethodsRec] = useState<MethodRecommendation | null>(null);

  const handleSearchExposure = async () => {
    if (!exposureQuery.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const results = await searchGwas(exposureQuery);
      setExposureResults(results);
      addLog(`Exposure search: "${exposureQuery}" -> ${results.length} datasets`);
    } catch (e) {
      setError(`Search failed: ${e}`);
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
      addLog(`Outcome search: "${outcomeQuery}" -> ${results.length} datasets`);
    } catch (e) {
      setError(`Search failed: ${e}`);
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
      addLog(`Session created: ${session.session_id}`);

      // Get method recommendations
      try {
        const rec = await recommendMethods({
          exposureType: 'continuous',
          outcomeType: selectedOutcome.unit === 'log odds' ? 'binary' : 'continuous',
        });
        setMethodsRec(rec);
        addLog('Method recommendations generated');
      } catch { /* non-critical */ }

      setCurrentStep('instruments');
    } catch (e) {
      setError(`Unable to start analysis: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  return (
    <div className="max-w-4xl mx-auto space-y-6 p-6">
      <div className="card">
        <h1 className="card-header">Study design</h1>
        <p className="text-sm text-slate-500 mb-4">
          Select exposure and outcome GWAS datasets to begin a Mendelian randomization analysis.
        </p>

        <div className="mb-6 border border-slate-200 rounded-md p-4 bg-slate-50">
          <div className="flex items-center gap-2 mb-2 text-sm font-semibold text-slate-800">
            <KeyRound size={16} /> OpenGWAS token
          </div>
          <p className="text-xs text-slate-600 mb-3">
            Use your own token for live OpenGWAS searches and data. It is kept only in this browser tab and sent only with your analysis requests.
          </p>
          <input
            type="password"
            autoComplete="off"
            className="input"
            placeholder="Paste your OpenGWAS JWT token"
            value={openGwasToken}
            onChange={(e) => {
              setOpenGwasToken(e.target.value);
              setOpenGwasJwt(e.target.value);
            }}
          />
          <a className="inline-block mt-2 text-xs text-primary-700 hover:underline" href="https://api.opengwas.io/profile" target="_blank" rel="noreferrer">
            Get an OpenGWAS token
          </a>
        </div>

        <p className="text-xs text-slate-600">Instrument selection uses OpenGWAS LD clumping when a token is supplied; failures stop the analysis. Without a token it uses explicitly labeled distance pruning. Outcome associations are requested for the selected exposure SNPs.</p>
        {/* Hypothesis */}
        <div className="mb-6">
          <label className="block text-sm font-medium text-slate-700 mb-1">
            Research hypothesis (optional)
          </label>
          <input
            type="text"
            className="input"
            placeholder="Example: Estimate the causal effect of BMI on coronary heart disease"
            value={hypothesis}
            onChange={(e) => setHypothesis(e.target.value)}
          />
        </div>

        {/* Exposure selection */}
        <div className="mb-6 p-4 bg-blue-50 rounded-lg border border-blue-100">
          <h2 className="text-sm font-semibold text-blue-800 mb-3 flex items-center gap-2">
            <span className="w-6 h-6 rounded-full bg-blue-600 text-white text-xs flex items-center justify-center">1</span>
            Select exposure
          </h2>
          <div className="flex gap-2">
            <input
              type="text"
              className="input flex-1"
              placeholder="Search exposure traits, e.g. body mass index or LDL cholesterol"
              value={exposureQuery}
              onChange={(e) => setExposureQuery(e.target.value)}
              onKeyDown={(e) => e.key === 'Enter' && handleSearchExposure()}
            />
            <button onClick={handleSearchExposure} disabled={isLoading} className="btn-primary flex items-center gap-1">
              <Search size={16} /> Search
            </button>
          </div>
          {exposureResults.length > 0 && (
            <GwasResultList
              results={exposureResults}
              selected={selectedExposure}
              onSelect={(g) => {
                setSelectedExposure(g);
                addLog(`Exposure selected: ${g.trait} (${g.id}, n=${g.sample_size.toLocaleString()})`);
              }}
            />
          )}
        </div>

        {/* Outcome selection */}
        <div className="mb-6 p-4 bg-green-50 rounded-lg border border-green-100">
          <h2 className="text-sm font-semibold text-green-800 mb-3 flex items-center gap-2">
            <span className="w-6 h-6 rounded-full bg-green-600 text-white text-xs flex items-center justify-center">2</span>
            Select outcome
          </h2>
          <div className="flex gap-2">
            <input
              type="text"
              className="input flex-1"
              placeholder="Search outcome traits, e.g. coronary heart disease or type 2 diabetes"
              value={outcomeQuery}
              onChange={(e) => setOutcomeQuery(e.target.value)}
              onKeyDown={(e) => e.key === 'Enter' && handleSearchOutcome()}
            />
            <button onClick={handleSearchOutcome} disabled={isLoading} className="btn-primary flex items-center gap-1">
              <Search size={16} /> Search
            </button>
          </div>
          {outcomeResults.length > 0 && (
            <GwasResultList
              results={outcomeResults}
              selected={selectedOutcome}
              onSelect={(g) => {
                setSelectedOutcome(g);
                addLog(`Outcome selected: ${g.trait} (${g.id}, n=${g.sample_size.toLocaleString()})`);
              }}
            />
          )}
        </div>

        {/* Method recommendations */}
        {methodsRec && (
          <div className="mb-4 p-3 bg-slate-50 rounded border border-slate-200">
            <p className="text-xs font-medium text-slate-500 mb-1">Recommended methods</p>
            <p className="text-sm text-slate-700">
              Primary: <span className="font-mono font-medium">{methodsRec.primary_method}</span>
              <span className="text-slate-400 mx-2">|</span>
              Sensitivity: <span className="font-mono">{methodsRec.sensitivity_methods.join(', ')}</span>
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
            Start analysis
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
