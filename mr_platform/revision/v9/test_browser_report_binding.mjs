// Runs actual TypeScript calls against the local-only synthetic HTTP harness.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
globalThis.window={location:{search:''},setTimeout};
const fetchHttp=globalThis.fetch;
const calls=[];
globalThis.fetch=async (url,options)=>{
  const params=JSON.parse(options.body).params;calls.push(params);
  return fetchHttp(new URL(url,'http://127.0.0.1:8765'),options);
};
const api=await import(new URL('../../web/src/mcp.ts',import.meta.url));
const session=await api.createSession('Synthetic saved analysis identity check');
const sid=session.session_id, x='qa-browser-exposure',y='qa-browser-outcome';
await api.fetchGwas(x);await api.fetchGwas(y);
const firstSelection=await api.selectInstruments(x,y,{sessionId:sid,clumping:'distance'});
const snpsA=firstSelection.instruments.map(item=>item.rsid);
await api.fetchGwas(y,snpsA);
const a=await api.runMr(x,y,{sessionId:sid,selectionId:firstSelection.selection_id,instrumentSnps:snpsA,methods:['ivw']});
const secondSelection=await api.selectInstruments(x,y,{sessionId:sid,clumping:'distance',ldClumpKb:500});
const snpsB=secondSelection.instruments.map(item=>item.rsid);
await api.fetchGwas(y,snpsB);
const b=await api.runMr(x,y,{sessionId:sid,selectionId:secondSelection.selection_id,instrumentSnps:snpsB,methods:['ivw']});
assert.notEqual(a.analysis_id,b.analysis_id);
assert.notEqual(a.diagnostics.n_snp,b.diagnostics.n_snp);
assert.notEqual(a.primary_beta,b.primary_beta);
// The report page still holds A while the saved session's latest analysis is B.
const report=await api.generateReport(sid,{analysisId:api.requireAnalysisId(a)});
const request=calls.at(-1);
assert.equal(request.arguments.analysis_id,a.analysis_id);
assert.equal(report.analysis_id,a.analysis_id);
assert.equal(report.evidence.context.used_snps.length,a.diagnostics.n_snp);
assert.ok(report.download.content_utf8.includes(String(a.primary_beta)));
assert.ok(report.download.content_utf8.includes(`- Analysis: ${a.analysis_id}`));
await api.verifyArtifact(report.download);
const before=calls.length;
await assert.rejects(api.generateReport(sid),/Select a saved analysis/);
assert.equal(calls.length,before);
const result={software_version:'0.1.20',session_id:sid,all_passed:true,
  response_a:{analysis_id:a.analysis_id,beta:a.primary_beta,n_snps:a.diagnostics.n_snp},
  response_b:{analysis_id:b.analysis_id,beta:b.primary_beta,n_snps:b.diagnostics.n_snp},
  report_analysis_id:report.analysis_id,request_analysis_id:request.arguments.analysis_id,
  artifact_sha256:report.download.sha256,explicit_target_preserved_after_later_analysis:true,
  missing_target_rejected_before_http:true,scope:'Actual backend responses + actual TypeScript client and HTTP handler; synthetic fixture, no live OpenGWAS or biological validation'};
writeFileSync(new URL('./browser_analysis_binding_0.1.20.json',import.meta.url),JSON.stringify(result,null,2));
console.log(JSON.stringify(result,null,2));


