import { useStore } from './store';
import Sidebar from './components/Sidebar';
import StudyDesign from './components/StudyDesign';
import MRAnalysisPanel from './components/MRAnalysis';
import AdvancedAnalysis from './components/AdvancedAnalysis';
import ReportPanel from './components/ReportPanel';
import RuntimeBanner from './components/RuntimeBanner';

export default function App() {
  const { currentStep, error, setError } = useStore();

  return (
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
  );
}
