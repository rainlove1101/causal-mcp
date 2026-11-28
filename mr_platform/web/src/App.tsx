import { Component, ErrorInfo, ReactNode } from 'react';
import { useStore } from './store';
import Sidebar from './components/Sidebar';
import StudyDesign from './components/StudyDesign';
import MRAnalysisPanel from './components/MRAnalysis';
import AdvancedAnalysis from './components/AdvancedAnalysis';
import ReportPanel from './components/ReportPanel';
import RuntimeBanner from './components/RuntimeBanner';
import HelpPanel from './components/HelpPanel';

class ErrorBoundary extends Component<{ children: ReactNode }, { hasError: boolean; errorMsg: string }> {
  constructor(props: { children: ReactNode }) {
    super(props);
    this.state = { hasError: false, errorMsg: '' };
  }
  static getDerivedStateFromError(error: Error) {
    return { hasError: true, errorMsg: error.message };
  }
  componentDidCatch(error: Error, info: ErrorInfo) {
    console.error('React error boundary caught:', error, info);
  }
  render() {
    if (this.state.hasError) {
      return (
        <div className="flex items-center justify-center h-screen bg-slate-100">
          <div className="card max-w-lg p-8 text-center">
            <h1 className="text-xl font-bold text-red-600 mb-4">Page rendering error</h1>
            <p className="text-sm text-slate-600 mb-4">{this.state.errorMsg}</p>
            <button
              className="btn-primary"
              onClick={() => { this.setState({ hasError: false }); window.location.reload(); }}
            >
              Reload page
            </button>
          </div>
        </div>
      );
    }
    return this.props.children;
  }
}

export default function App() {
  const { currentStep, error, setError } = useStore();

  return (
    <ErrorBoundary>
      <div className="flex h-screen">
        <Sidebar />
        <main className="flex-1 overflow-y-auto">
          <RuntimeBanner />
          {error && (
            <div className="mx-6 mt-4 p-3 bg-red-50 border border-red-200 rounded-lg flex items-center justify-between">
              <span className="text-sm text-red-700">{error}</span>
              <button onClick={() => setError(null)} className="text-red-400 hover:text-red-600 text-xs">&times;</button>
            </div>
          )}
          {currentStep === 'design' && <StudyDesign />}
          {(currentStep === 'instruments' || currentStep === 'analysis' || currentStep === 'sensitivity') && <MRAnalysisPanel />}
          {currentStep === 'advanced' && <AdvancedAnalysis />}
          {currentStep === 'report' && <ReportPanel />}
          {currentStep === 'help' && <HelpPanel />}
          <div className="mx-6 mt-6 px-4 text-xs text-slate-500">
            <span>Causal-MCP 0.1.12 · </span>
            <a href="https://github.com/rainlove1101/causal-mcp/tree/v0.1.12-r1" target="_blank" rel="noopener noreferrer" className="underline">Source and reproducibility materials</a>
            <p className="mt-1">This browser interface uses an HTTP analysis adapter. The MCP tool server is available separately over stdio.</p>
          </div>
          <footer className="mx-6 mt-8 border-t border-slate-200 px-4 py-5 text-center text-xs text-slate-500 flex flex-wrap justify-center gap-x-6 gap-y-2">
            <a href="https://beian.miit.gov.cn/" target="_blank" rel="noopener noreferrer" className="hover:text-slate-700">豫ICP备2023001812号-1</a>
            <a href="https://beian.mps.gov.cn/#/query/webSearch?code=41031102000877" target="_blank" rel="noopener noreferrer" className="hover:text-slate-700">豫公网安备41031102000877号</a>
          </footer>
        </main>
      </div>
    </ErrorBoundary>
  );
}
