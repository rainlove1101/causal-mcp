const unavailable = ['Bidirectional MR', 'Phe-MR scan', 'Drug-target prioritization', 'Causal network'];
export default function AdvancedAnalysis() {
  return <div className="max-w-4xl mx-auto p-6 space-y-6"><div className="card">
    <h1 className="card-header">Advanced analysis</h1>
    <p className="text-sm text-slate-600">Advanced analyses are currently unavailable in this browser interface.</p>
    <div className="mt-4 grid grid-cols-1 sm:grid-cols-2 gap-3">{unavailable.map(name =>
      <div key={name} className="border border-slate-200 rounded p-4"><h2 className="text-sm font-semibold">{name}</h2><p className="text-xs text-slate-500 mt-2">Unavailable in the browser release</p></div>)}</div>
    <p className="text-sm text-slate-600 mt-4">Consult the source documentation for supported tool workflows and their validation limits.</p>
  </div></div>;
}
