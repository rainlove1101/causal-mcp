import { useEffect, useState } from 'react';
import { Database, FlaskConical, Server, WifiOff } from 'lucide-react';
import { getMcpRuntimeState, type RuntimeMode } from '../mcp';

const modeConfig: Record<RuntimeMode, { label: string; detail: string; className: string; icon: typeof Server }> = {
  unknown: {
    label: 'Connection not tested',
    detail: 'Run a search or analysis to detect whether the Python bridge is available.',
    className: 'border-slate-200 bg-slate-50 text-slate-700',
    icon: Database,
  },
  'real-mcp': {
    label: 'HTTP analysis service connected',
    detail: 'The interface is connected to the Causal-MCP analysis service.',
    className: 'border-emerald-200 bg-emerald-50 text-emerald-800',
    icon: Server,
  },
  'demo-fallback': {
    label: 'Demo fallback mode',
    detail: 'The Python bridge was unavailable, so results are simulated for training and UI review.',
    className: 'border-amber-200 bg-amber-50 text-amber-900',
    icon: WifiOff,
  },
};

export default function RuntimeBanner() {
  const [state, setState] = useState(getMcpRuntimeState());

  useEffect(() => {
    const id = window.setInterval(() => setState(getMcpRuntimeState()), 500);
    return () => window.clearInterval(id);
  }, []);

  const config = modeConfig[state.mode];
  const Icon = config.icon;

  return (
    <div className={`mx-6 mt-4 border rounded-md px-3 py-2 flex items-start gap-3 ${config.className}`}>
      <Icon size={18} className="mt-0.5 shrink-0" />
      <div className="min-w-0">
        <div className="flex flex-wrap items-center gap-x-2 gap-y-1">
          <span className="text-sm font-semibold">{config.label}</span>
          <span className="text-[11px] font-mono opacity-75">{state.serverUrl}</span>
        </div>
        <p className="text-xs opacity-90">{config.detail}</p>
        {state.mode === 'demo-fallback' && state.lastError && (
          <p className="text-[11px] opacity-80 mt-1">
            Last fallback trigger: {state.lastTool} ({state.lastError})
          </p>
        )}
      </div>
      {state.mode === 'demo-fallback' && <FlaskConical size={16} className="ml-auto mt-0.5 shrink-0" />}
    </div>
  );
}
