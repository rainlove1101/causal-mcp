import { create } from 'zustand';
import type { GWASResult, MRAnalysisOutput, SensitivityResult, IVSelectionResult, SessionInfo, AnalysisStep } from './types';

interface AppState {
  // Session
  sessionId: string | null;
  sessionInfo: SessionInfo | null;
  currentStep: AnalysisStep;

  // Study design
  exposureQuery: string;
  outcomeQuery: string;
  exposureResults: GWASResult[];
  outcomeResults: GWASResult[];
  selectedExposure: GWASResult | null;
  selectedOutcome: GWASResult | null;

  // Analysis results
  ivResult: IVSelectionResult | null;
  mrResult: MRAnalysisOutput | null;
  sensitivityResult: SensitivityResult | null;

  // UI state
  isLoading: boolean;
  error: string | null;
  logs: string[];

  // Actions
  setSessionId: (id: string | null) => void;
  setSessionInfo: (info: SessionInfo | null) => void;
  setCurrentStep: (step: AnalysisStep) => void;
  setExposureQuery: (q: string) => void;
  setOutcomeQuery: (q: string) => void;
  setExposureResults: (r: GWASResult[]) => void;
  setOutcomeResults: (r: GWASResult[]) => void;
  setSelectedExposure: (g: GWASResult | null) => void;
  setSelectedOutcome: (g: GWASResult | null) => void;
  setIvResult: (r: IVSelectionResult | null) => void;
  setMrResult: (r: MRAnalysisOutput | null) => void;
  setSensitivityResult: (r: SensitivityResult | null) => void;
  setLoading: (v: boolean) => void;
  setError: (e: string | null) => void;
  addLog: (msg: string) => void;
  reset: () => void;
}

const initialState = {
  sessionId: null,
  sessionInfo: null,
  currentStep: 'design' as AnalysisStep,
  exposureQuery: '',
  outcomeQuery: '',
  exposureResults: [],
  outcomeResults: [],
  selectedExposure: null,
  selectedOutcome: null,
  ivResult: null,
  mrResult: null,
  sensitivityResult: null,
  isLoading: false,
  error: null,
  logs: [],
};

export const useStore = create<AppState>((set) => ({
  ...initialState,

  setSessionId: (id) => set({ sessionId: id }),
  setSessionInfo: (info) => set({ sessionInfo: info }),
  setCurrentStep: (step) => set({ currentStep: step }),
  setExposureQuery: (q) => set({ exposureQuery: q }),
  setOutcomeQuery: (q) => set({ outcomeQuery: q }),
  setExposureResults: (r) => set({ exposureResults: r }),
  setOutcomeResults: (r) => set({ outcomeResults: r }),
  setSelectedExposure: (g) => set({ selectedExposure: g, sessionId: null, ivResult: null, mrResult: null, sensitivityResult: null }),
  setSelectedOutcome: (g) => set({ selectedOutcome: g, sessionId: null, ivResult: null, mrResult: null, sensitivityResult: null }),
  setIvResult: (r) => set({ ivResult: r }),
  setMrResult: (r) => set({ mrResult: r }),
  setSensitivityResult: (r) => set({ sensitivityResult: r }),
  setLoading: (v) => set({ isLoading: v }),
  setError: (e) => set({ error: e }),
  addLog: (msg) => set((s) => ({ logs: [...s.logs, `[${new Date().toLocaleTimeString()}] ${msg}`] })),
  reset: () => set(initialState),
}));
