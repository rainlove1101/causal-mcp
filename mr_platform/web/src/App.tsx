import { Component, ErrorInfo, ReactNode } from 'react';
import { useStore } from './store';
import Sidebar from './components/Sidebar';
import StudyDesign from './components/StudyDesign';
import MRAnalysisPanel from './components/MRAnalysis';
import AdvancedAnalysis from './components/AdvancedAnalysis';
import ReportPanel from './components/ReportPanel';
import RuntimeBanner from './components/RuntimeBanner';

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
            <h1 className="text-xl font-bold text-red-600 mb-4">页面渲染出错</h1>
            <p className="text-sm text-slate-600 mb-4">{this.state.errorMsg}</p>
            <button
              className="btn-primary"
              onClick={() => { this.setState({ hasError: false }); window.location.reload(); }}
            >
              刷新页面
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
        </main>
      </div>
    </ErrorBoundary>
  );
}
