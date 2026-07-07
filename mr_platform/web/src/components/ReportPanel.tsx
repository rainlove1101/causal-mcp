import { useState, useMemo } from 'react';
import { FileDown, Copy, Check, Eye, Code2 } from 'lucide-react';
import { useStore } from '../store';
import { generateReport, exportSession } from '../mcp';

/** Simple Markdown-to-HTML renderer for report display */
function renderMarkdown(md: string): string {
  let html = md
    // Headers
    .replace(/^### (.+)$/gm, '<h3 class=\"text-base font-semibold text-slate-800 mt-4 mb-2\">$1</h3>')
    .replace(/^## (.+)$/gm, '<h2 class=\"text-lg font-bold text-slate-900 mt-5 mb-3 border-b pb-1\">$1</h2>')
    .replace(/^# (.+)$/gm, '<h1 class=\"text-xl font-bold text-slate-900 mt-6 mb-4\">$1</h1>')
    // Bold / italic
    .replace(/\*\*(.+?)\*\*/g, '<strong>$1</strong>')
    .replace(/\*(.+?)\*/g, '<em>$1</em>')
    // Horizontal rules
    .replace(/^---$/gm, '<hr class=\"my-4 border-slate-200\"/>')
    // Tables — convert pipe tables to HTML tables
    .replace(/^\|(.+)\|$/gm, (line) => {
      const cells = line.split('|').filter(c => c.trim() !== '');
      // Skip separator rows like |---|---|
      if (cells.every(c => /^[-:]+$/.test(c.trim()))) return '<!-- table-sep -->';
      const tag = 'td';
      return '<tr>' + cells.map(c => `<${tag} class=\"border px-2 py-1 text-sm\">${c.trim()}</${tag}>`).join('') + '</tr>';
    })
    // Wrap consecutive <tr> groups in <table>
    .replace(/(<tr>.*?<\/tr>\s*)+/g, (match) => {
      if (match.includes('<!-- table-sep -->')) {
        const clean = match.replace(/<!-- table-sep -->/g, '');
        return `<table class=\"w-full border-collapse border border-slate-300 my-3\">${clean}</table>`;
      }
      return match;
    })
    // Lists
    .replace(/^- (.+)$/gm, '<li class=\"text-sm text-slate-700 ml-4\">$1</li>')
    // Line breaks
    .replace(/\n\n/g, '<br/><br/>')
    .replace(/\n/g, '<br/>');

  // Wrap consecutive <li> in <ul>
  html = html.replace(/(<li>.*?<\/li>\s*)+/g, '<ul class=\"list-disc ml-6 my-2\">$&</ul>');

  return html;
}

export default function ReportPanel() {
  const { sessionId, mrResult, sensitivityResult, isLoading, setLoading, addLog } = useStore();
  const [reportContent, setReportContent] = useState('');
  const [reportLang, setReportLang] = useState<'en' | 'zh'>('zh');
  const [copied, setCopied] = useState(false);
  const [exported, setExported] = useState(false);
  const [viewRaw, setViewRaw] = useState(false);

  const reportHtml = useMemo(() => reportContent ? renderMarkdown(reportContent) : '', [reportContent]);

  // Auto-generate report from existing mrResult on mount
  const generateLocalReport = () => {
    if (!mrResult) return '';
    const results = mrResult;
    const isZh = reportLang === 'zh';
    const header = isZh ? '# 孟德尔随机化分析报告\n\n' : '# Mendelian Randomization Analysis Report\n\n';
    const design = isZh
      ? '## 研究设计\n\n- 主要方法: ' + results.primary_method + '\n'
      : '## Study Design\n\n- Primary method: ' + results.primary_method + '\n';
    const methods = isZh
      ? '\n### 各方法结果\n\n| 方法 | SNP数 | Beta | SE | P值 | OR | 95% CI |\n|------|-------|------|-----|------|-----|--------|\n'
      : '\n### Method Results\n\n| Method | N SNPs | Beta | SE | P-value | OR | 95% CI |\n|--------|--------|------|-----|---------|-----|--------|\n';
    const rows = (results.results || []).map((r: any) => {
      const beta = typeof r.beta === 'number' ? r.beta.toFixed(4) : '—';
      const se = typeof r.se === 'number' ? r.se.toFixed(4) : '—';
      const pval = typeof r.pval === 'number' ? (r.pval < 0.001 ? r.pval.toExponential(2) : r.pval.toFixed(4)) : '—';
      const or = r.or ? r.or.toFixed(3) : '—';
      const ci = r.ci_lower != null ? `[${r.ci_lower.toFixed(3)}, ${r.ci_upper.toFixed(3)}]` : '—';
      return `| ${r.method} | ${r.n_snp} | ${beta} | ${se} | ${pval} | ${or} | ${ci} |`;
    }).join('\n');
    const sens = isZh ? '\n\n## 敏感性分析\n\n' : '\n\n## Sensitivity Analysis\n\n';
    const het = results.heterogeneity;
    const ple = results.pleiotropy;
    const dgn = results.diagnostics;
    const hetRow = isZh
      ? `- **异质性:** Cochran's Q = ${het?.Q_statistic?.toFixed(1) ?? '—'}, p = ${het?.Q_pval?.toFixed(3) ?? '—'}, I² = ${het?.I2?.toFixed(1) ?? '—'}%\n`
      : `- **Heterogeneity:** Cochran's Q = ${het?.Q_statistic?.toFixed(1) ?? '—'}, p = ${het?.Q_pval?.toFixed(3) ?? '—'}, I² = ${het?.I2?.toFixed(1) ?? '—'}%\n`;
    const pleioRow = isZh
      ? `- **多效性:** MR-Egger intercept = ${ple?.egger_intercept?.toFixed(4) ?? '—'}, p = ${ple?.egger_intercept_pval?.toFixed(3) ?? '—'}\n`
      : `- **Pleiotropy:** MR-Egger intercept = ${ple?.egger_intercept?.toFixed(4) ?? '—'}, p = ${ple?.egger_intercept_pval?.toFixed(3) ?? '—'}\n`;
    const diag = isZh ? '\n## 诊断\n\n' : '\n## Diagnostics\n\n';
    const diagRows = [
      `${isZh ? '工具变量数' : 'Instruments'}: ${dgn?.n_snp ?? '—'}`,
      `${isZh ? '平均F统计量' : 'Mean F-statistic'}: ${dgn?.mean_f_statistic?.toFixed(1) ?? '—'}`,
      `${isZh ? '方法一致性' : 'Method consistency'}: ${dgn?.consistent_across_methods ? (isZh ? '一致' : 'Consistent') : (isZh ? '不一致' : 'Inconsistent')}`,
    ].join('\n');
    const footer = isZh
      ? '\n\n---\n\n## 数据来源\n\nGWAS 汇总统计量来自 IEU OpenGWAS。\n\n## 局限性\n\n- 基于汇总统计量，可能受样本重叠影响\n- MR 反映遗传关联，不构成确定因果关系\n- LD clumping 使用基于距离的方法\n\n*由 Causal-MCP 自动生成 | STROBE-MR 兼容*\n'
      : '\n\n---\n\n## Data Availability\n\nGWAS summary statistics sourced from IEU OpenGWAS.\n\n## Limitations\n\n- Based on summary statistics; may be affected by sample overlap\n- MR reflects genetic associations, not definitive causation\n- LD clumping uses distance-based method\n\n*Generated by Causal-MCP | STROBE-MR compliant*\n';
    return header + design + methods + rows + sens + hetRow + pleioRow + diag + diagRows + footer;
  };

  // Auto-generate on mount if mrResult available
  useState(() => {
    if (mrResult && !reportContent) {
      const content = generateLocalReport();
      if (content) setReportContent(content);
    }
  });

  const handleGenerate = async () => {
    if (!sessionId) return;
    setLoading(true);
    try {
      const result = await generateReport(sessionId, { format: 'md', language: reportLang }) as {
        report_path: string; report_preview: string;
      };
      setReportContent(result.report_preview);
      addLog(`报告已生成 (${reportLang})`);
    } catch (e) {
      addLog(`报告生成失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  const handleCopy = async () => {
    try {
      await navigator.clipboard.writeText(reportContent);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    } catch { /* clipboard API may not be available */ }
  };

  const handleExport = async (fmt: 'json' | 'r_script' | 'python_script') => {
    if (!sessionId) return;
    setLoading(true);
    try {
      await exportSession(sessionId, fmt);
      setExported(true);
      addLog(`已导出为 ${fmt}`);
      setTimeout(() => setExported(false), 2000);
    } catch (e) {
      addLog(`导出失败: ${e}`);
    } finally {
      setLoading(false);
    }
  };

  // Regenerate local report (called by button or auto on language change)

  return (
    <div className="max-w-4xl mx-auto space-y-6 p-6">
      <div className="card">
        <div className="flex items-center justify-between mb-4">
          <h1 className="card-header">报告生成</h1>
          <div className="flex items-center gap-3">
            <select
              value={reportLang}
              onChange={(e) => setReportLang(e.target.value as 'en' | 'zh')}
              className="input w-auto text-sm"
            >
              <option value="zh">中文</option>
              <option value="en">English</option>
            </select>
            <button
              onClick={() => { const c = generateLocalReport(); if (c) setReportContent(c); }}
              disabled={isLoading}
              className="btn-primary flex items-center gap-1 text-sm"
            >
              {isLoading ? <span className="spinner" /> : <FileDown size={16} />}
              生成报告
            </button>
          </div>
        </div>

        {/* Report Content */}
        {reportContent && (
          <div>
            <div className="flex items-center justify-between mb-2">
              <span className="text-xs text-slate-400">STROBE-MR 兼容格式</span>
              <div className="flex items-center gap-2">
                <button
                  onClick={() => setViewRaw(!viewRaw)}
                  className="btn-ghost text-xs flex items-center gap-1"
                  title={viewRaw ? '查看渲染' : '查看源码'}
                >
                  {viewRaw ? <Eye size={14} /> : <Code2 size={14} />}
                  {viewRaw ? '渲染' : '源码'}
                </button>
                <button onClick={handleCopy} className="btn-ghost text-xs flex items-center gap-1">
                  {copied ? <Check size={14} className="text-green-500" /> : <Copy size={14} />}
                  {copied ? '已复制' : '复制'}
                </button>
              </div>
            </div>
            {viewRaw ? (
              <pre className="bg-slate-900 text-slate-100 p-6 rounded-lg text-sm overflow-x-auto max-h-[500px] overflow-y-auto font-mono leading-relaxed whitespace-pre-wrap">
                {reportContent}
              </pre>
            ) : (
              <div
                className="bg-white border border-slate-200 p-6 rounded-lg text-sm max-h-[500px] overflow-y-auto leading-relaxed"
                dangerouslySetInnerHTML={{ __html: reportHtml }}
              />
            )}
          </div>
        )}

        {/* No results prompt */}
        {!mrResult && !reportContent && (
          <div className="text-center py-12 text-slate-400">
            <p>请先在分析面板中完成 MR 分析</p>
          </div>
        )}
      </div>

      {/* Export options */}
      {sessionId && (
        <div className="card">
          <h2 className="card-header">导出</h2>
          <div className="flex gap-3">
            <button onClick={() => handleExport('json')} className="btn-secondary text-sm">
              导出 JSON
            </button>
            <button onClick={() => handleExport('r_script')} className="btn-secondary text-sm">
              导出 R 脚本
            </button>
            <button onClick={() => handleExport('python_script')} className="btn-secondary text-sm">
              导出 Python 脚本
            </button>
          </div>
          {exported && <p className="text-xs text-green-600 mt-2">✅ 导出成功</p>}
        </div>
      )}
    </div>
  );
}
