import { BookOpen, ExternalLink, KeyRound, ShieldCheck } from 'lucide-react';
import { useStore } from '../store';

const sections = [
  { id: 'about', label: 'About' },
  { id: 'token', label: 'OpenGWAS token' },
  { id: 'example', label: 'Worked example' },
  { id: 'results', label: 'Reading results' },
  { id: 'support', label: 'Troubleshooting' },
];

export default function HelpPanel() {
  const { setCurrentStep } = useStore();

  return (
    <div className="max-w-5xl mx-auto p-6 pb-12">
      <div className="mb-8">
        <div className="flex items-center gap-3 mb-3">
          <div className="w-10 h-10 flex items-center justify-center bg-primary-100 text-primary-700 rounded-md"><BookOpen size={22} /></div>
          <div>
            <h1 className="text-2xl font-semibold text-slate-900">Causal-MCP Help</h1>
            <p className="text-sm text-slate-500">A practical guide to Mendelian randomization workflows in this website.</p>
          </div>
        </div>
        <div className="flex flex-wrap gap-2">
          {sections.map((section) => <a key={section.id} href={`#${section.id}`} className="btn-ghost text-xs border border-slate-200">{section.label}</a>)}
        </div>
      </div>

      <section id="about" className="mb-10 scroll-mt-6">
        <h2 className="text-lg font-semibold text-slate-900 mb-3">About the website</h2>
        <div className="grid md:grid-cols-3 gap-4">
          <InfoCard title="Study design" text="Search exposure and outcome GWAS datasets, then record an optional research hypothesis." />
          <InfoCard title="MR workflow" text="Review instrument strength, causal estimates, forest plots, and sensitivity checks in one session." />
          <InfoCard title="Reproducibility" text="Retrieve the saved analysis report and download JSON snapshots or editable R/Python scaffolds." />
        </div>
      </section>

      <section id="token" className="mb-10 scroll-mt-6">
        <h2 className="text-lg font-semibold text-slate-900 mb-3">Use an OpenGWAS token</h2>
        <div className="border border-emerald-200 bg-emerald-50 p-5 rounded-lg">
          <div className="flex items-start gap-3">
            <KeyRound size={20} className="text-emerald-700 mt-0.5 shrink-0" />
            <div>
              <p className="font-medium text-emerald-900">Each OpenGWAS JWT is valid for 14 days.</p>
              <p className="text-sm text-emerald-800 mt-1">Create a personal token, paste it into the OpenGWAS token field on the Study design page, and use it only for your current session.</p>
              <a href="https://api.opengwas.io/profile" target="_blank" rel="noreferrer" className="inline-flex items-center gap-1 mt-3 text-sm font-medium text-emerald-800 hover:underline">OpenGWAS profile <ExternalLink size={14} /></a>
            </div>
          </div>
        </div>
        <div className="flex items-start gap-3 mt-4 text-sm text-slate-600">
          <ShieldCheck size={19} className="text-primary-600 shrink-0" />
          <p>Your token is held only in the browser memory of this tab. It is sent with your analysis request, never written to reports, exports, sessions, files, or server logs, and is cleared when you refresh the page.</p>
        </div>
      </section>

      <section id="example" className="mb-10 scroll-mt-6">
        <h2 className="text-lg font-semibold text-slate-900 mb-3">Worked example: BMI to coronary heart disease</h2>
        <div className="border border-slate-200 rounded-lg overflow-hidden">
          {[
            ['1', 'Open Study design', 'Optionally paste an OpenGWAS token, then enter a research hypothesis.'],
            ['2', 'Select the exposure', 'Search body mass index and choose Body mass index (ieu-b-40).'],
            ['3', 'Select the outcome', 'Search coronary heart disease and choose Coronary heart disease (ieu-a-7).'],
            ['4', 'Start analysis', 'Select Start analysis and wait for instrument selection, MR estimates, and sensitivity checks.'],
            ['5', 'Review and export', 'Check robustness before opening Report to generate an English summary or export reproducibility files.'],
          ].map(([number, title, text]) => <div key={number} className="flex gap-4 p-4 border-b border-slate-100 last:border-b-0"><span className="w-7 h-7 shrink-0 flex items-center justify-center rounded-full bg-primary-600 text-white text-xs font-semibold">{number}</span><div><p className="font-medium text-slate-800">{title}</p><p className="text-sm text-slate-500 mt-1">{text}</p></div></div>)}
        </div>
        <button onClick={() => setCurrentStep('design')} className="btn-primary mt-4">Start a study</button>
      </section>

      <section id="results" className="mb-10 scroll-mt-6">
        <h2 className="text-lg font-semibold text-slate-900 mb-3">Reading results responsibly</h2>
        <div className="grid md:grid-cols-2 gap-4 text-sm">
          <InfoCard title="Instrument strength" text="Review the number of instruments and F-statistics. Very few instruments or F-statistics below 10 require caution." />
          <InfoCard title="Method consistency" text="Compare IVW, MR-Egger, and weighted-median estimates. A single significant estimate is not sufficient on its own." />
          <InfoCard title="Sensitivity checks" text="Review heterogeneity, the MR-Egger intercept, leave-one-out results, and method consistency before making a claim." />
          <InfoCard title="Scientific use" text="MR supports causal inference under assumptions. It does not provide medical advice or definitive proof of causality." />
        </div>
      </section>

      <section id="support" className="scroll-mt-6">
        <h2 className="text-lg font-semibold text-slate-900 mb-3">Troubleshooting</h2>
        <div className="overflow-x-auto border border-slate-200 rounded-lg">
          <table className="table-mr min-w-[620px]">
            <thead><tr><th>Message or symptom</th><th>Likely cause</th><th>What to do</th></tr></thead>
            <tbody>
              <tr><td>No SNPs survived harmonisation</td><td>No usable aligned SNP overlap</td><td>Use a valid OpenGWAS token or choose another compatible dataset pair.</td></tr>
              <tr><td>OpenGWAS request failed</td><td>Missing, expired, invalid, or rate-limited token</td><td>For an expired token, generate a new JWT on the official profile page. For rate limits, wait until the documented reset time.</td></tr>
              <tr><td>Very few instruments</td><td>The exposure has few strong variants</td><td>Treat results as unstable and avoid strong causal claims.</td></tr>
              <tr><td>Analysis service unavailable</td><td>Temporary connection problem</td><td>Refresh the page. Contact the site administrator if it persists.</td></tr>
            </tbody>
          </table>
        </div>
      </section>
    </div>
  );
}

function InfoCard({ title, text }: { title: string; text: string }) {
  return <div className="border border-slate-200 bg-white rounded-lg p-4"><h3 className="font-medium text-slate-800">{title}</h3><p className="text-sm text-slate-500 mt-2 leading-6">{text}</p></div>;
}
