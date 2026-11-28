import { useEffect, useRef, useState } from 'react';
import { Check, Copy, FileDown } from 'lucide-react';
import { exportSession, generateReport, downloadArtifact, getMcpRuntimeState, requireAnalysisId, verifyArtifact, type DownloadArtifact } from '../mcp';
import { useStore } from '../store';

export default function ReportPanel() {
  const { sessionId, mrResult, isLoading, setLoading, setError, addLog } = useStore();
  const [artifact, setArtifact] = useState<DownloadArtifact | null>(null);
  const [copied, setCopied] = useState(false);
  const [exported, setExported] = useState(false);
  const demo = getMcpRuntimeState().mode === 'demo-fallback';
  const reportKey = `${sessionId || ''}/${mrResult?.analysis_id || ''}`;
  const currentKey = useRef(reportKey); currentKey.current = reportKey;
  useEffect(() => { setArtifact(null); setCopied(false); }, [sessionId, mrResult?.analysis_id]);
  const generate = async () => {
    if (!sessionId || !mrResult || demo) return;
    setLoading(true); setError(null); setArtifact(null);
    try {
      const requestedKey = reportKey;
      const result = await generateReport(sessionId, { analysisId: requireAnalysisId(mrResult) });
      if (!result.download) throw new Error('The analysis service did not return a report artifact.');
      await verifyArtifact(result.download);
      if (currentKey.current !== requestedKey) return;
      setArtifact(result.download); addLog('Retrieved the saved analysis report and its checksum.');
    } catch (error) { setError(`Report failed: ${error}`); }
    finally { setLoading(false); }
  };
  const copy = async () => {
    if (!artifact) return;
    try { await navigator.clipboard.writeText(artifact.content_utf8); setCopied(true); }
    catch { setError('Unable to copy the report.'); }
  };
  const exportFile = async (format: 'json' | 'r_script' | 'python_script') => {
    if (!sessionId || demo) return;
    setLoading(true); setExported(false);
    try { await exportSession(sessionId, format); setExported(true); addLog(`Downloaded ${format} artifact.`); }
    catch (error) { setError(`Export failed: ${error}`); }
    finally { setLoading(false); }
  };
  return <div className="max-w-4xl mx-auto p-6 space-y-6"><div className="card">
    <div className="flex items-center justify-between mb-4"><h1 className="card-header">Report</h1>
      <button onClick={generate} disabled={isLoading || !mrResult?.analysis_id || !sessionId || demo} className="btn-primary text-sm flex gap-1"><FileDown size={16} />Generate saved report</button></div>
    <p className="text-xs text-slate-500 mb-4">Reports use the server's saved analysis evidence. Reporting checks do not establish full STROBE-MR adherence. R and Python exports are editable scaffolds requiring completion.</p>
    {demo && <p className="text-sm text-amber-800">Reports and exports are unavailable for the simulated preview.</p>}
    {!mrResult && <p className="text-sm text-slate-500">Complete an MR analysis before generating a report.</p>}
    {artifact && <><div className="flex gap-3 mb-3"><button onClick={copy} className="btn-secondary text-xs flex gap-1">{copied ? <Check size={14} /> : <Copy size={14} />}{copied ? 'Copied' : 'Copy'}</button>
      <button onClick={() => downloadArtifact(artifact).catch(error => setError(`Download failed: ${error}`))} className="btn-secondary text-xs">Download report</button></div>
      <p className="text-xs text-slate-500 break-all mb-3">SHA-256: {artifact.sha256}</p>
      <pre className="whitespace-pre-wrap text-sm leading-relaxed bg-slate-50 p-4 rounded border overflow-auto max-h-[600px]">{artifact.content_utf8}</pre></>}
  </div>{sessionId && <div className="card"><h2 className="card-header">Download session artifacts</h2><div className="flex flex-wrap gap-3">
    <button disabled={isLoading || demo} onClick={() => exportFile('json')} className="btn-secondary text-sm">Download JSON snapshot</button>
    <button disabled={isLoading || demo} onClick={() => exportFile('r_script')} className="btn-secondary text-sm">Download R scaffold</button>
    <button disabled={isLoading || demo} onClick={() => exportFile('python_script')} className="btn-secondary text-sm">Download Python scaffold</button>
  </div>{exported && <p className="text-xs text-green-700 mt-2">Download requested after checksum verification.</p>}</div>}</div>;
}
