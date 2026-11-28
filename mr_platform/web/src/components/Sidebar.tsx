import { BookOpen, ClipboardList, TrendingUp, FileText, Activity } from 'lucide-react';
import { useStore } from '../store';
import type { AnalysisStep } from '../types';

const steps: { id: AnalysisStep; label: string; icon: typeof Activity }[] = [
  { id: 'design', label: 'Study design', icon: ClipboardList },
  { id: 'instruments', label: 'IV selection', icon: Activity },
  { id: 'analysis', label: 'MR analysis', icon: TrendingUp },
  { id: 'sensitivity', label: 'Sensitivity', icon: Activity },
  { id: 'advanced', label: 'Advanced analysis', icon: TrendingUp },
  { id: 'report', label: 'Report', icon: FileText },
  { id: 'help', label: 'Help', icon: BookOpen },
];

export default function Sidebar() {
  const { currentStep, setCurrentStep, logs, sessionId } = useStore();

  const stepIndex = steps.findIndex(s => s.id === currentStep);

  return (
    <div className="w-64 min-h-screen bg-slate-900 text-slate-300 flex flex-col">
      {/* Logo */}
      <div className="p-4 border-b border-slate-700">
        <h1 className="text-white font-bold text-sm flex items-center gap-2">
          <Activity size={20} className="text-primary-400" />
          Causal-MCP
        </h1>
        <p className="text-xs text-slate-500 mt-1">Agent-ready causal MR</p>
      </div>

      {/* Session info */}
      {sessionId && (
        <div className="px-4 py-2 border-b border-slate-700">
          <p className="text-[10px] text-slate-500">SESSION</p>
          <p className="text-xs text-slate-400 font-mono truncate">{sessionId}</p>
        </div>
      )}

      {/* Steps */}
      <nav className="flex-1 p-2 space-y-1">
        {steps.map((step, i) => {
          const isActive = step.id === currentStep;
          const isPast = step.id !== 'help' && i < stepIndex;
          const Icon = step.icon;

          return (
            <button
              key={step.id}
              onClick={() => setCurrentStep(step.id)}
              className={`w-full flex items-center gap-3 px-3 py-2 rounded-md text-sm transition-colors ${
                isActive
                  ? 'bg-primary-600 text-white'
                  : isPast
                  ? 'text-slate-300 hover:bg-slate-800'
                  : 'text-slate-500 hover:bg-slate-800'
              }`}
            >
              <Icon size={16} />
              <span>{step.label}</span>
              {isPast && (
                <span className="ml-auto w-2 h-2 rounded-full bg-green-400" />
              )}
            </button>
          );
        })}
      </nav>

      {/* Logs */}
      <div className="border-t border-slate-700 p-3">
        <p className="text-[10px] text-slate-500 mb-2 uppercase">Activity log</p>
        <div className="max-h-32 overflow-y-auto space-y-1">
          {logs.length === 0 && (
            <p className="text-[10px] text-slate-600">No activity yet</p>
          )}
          {logs.slice(-15).map((log, i) => (
            <p key={i} className="text-[10px] text-slate-500 font-mono leading-tight">{log}</p>
          ))}
        </div>
      </div>
    </div>
  );
}
