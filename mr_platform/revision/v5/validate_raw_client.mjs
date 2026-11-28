// Independent minimal JSON-RPC client implementation, not a third-party host.
import fs from 'node:fs/promises';
import {spawn} from 'node:child_process';
import readline from 'node:readline';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'../..').replaceAll('\\','/');
const out=root+'/revision/v5/qa/raw_client';await fs.mkdir(out,{recursive:true});
const env={...process.env,PYTHONPATH:root+'/src',PYTHONUTF8:'1',CAUSAL_MCP_ALLOW_SERVER_TOKEN:'0',CAUSAL_MCP_AUDIT_DIR:out+'/audit',SESSION_DIR:out+'/sessions',GWAS_CACHE_DIR:out+'/cache'};
delete env.OPENGWAS_JWT;
const proc=spawn(process.env.CAUSAL_MCP_PYTHON||'python',['-m','mr_analysis_mcp.server'],{env,windowsHide:true});
let id=0;const pending=new Map(),transcript=[];
const lines=readline.createInterface({input:proc.stdout});
lines.on('line',line=>{const obj=JSON.parse(line);if(obj.id&&pending.has(obj.id)){pending.get(obj.id)(obj);pending.delete(obj.id);}});
let stderr='';proc.stderr.on('data',x=>stderr+=x.toString());
async function request(method,params){const key=++id;const result=new Promise((resolve,reject)=>{const timer=setTimeout(()=>{pending.delete(key);reject(new Error('timeout '+method));},20000);pending.set(key,v=>{clearTimeout(timer);resolve(v);});});const req={jsonrpc:'2.0',id:key,method,params};proc.stdin.write(JSON.stringify(req)+'\n');const res=await result;transcript.push({request:req,response:res});return res;}
async function call(name,args){const res=await request('tools/call',{name,arguments:args});if(res.error||res.result.isError)throw new Error(JSON.stringify(res));return JSON.parse(res.result.content[0].text);}
try{
 const init=await request('initialize',{protocolVersion:'2025-11-25',capabilities:{},clientInfo:{name:'sourcev4-raw-node-client',version:'1.0'}});
 proc.stdin.write(JSON.stringify({jsonrpc:'2.0',method:'notifications/initialized'})+'\n');
 const inventory=await request('tools/list',{});
 const sid=(await call('create_session',{study_title:'Independent raw JSON-RPC client regression, synthetic inputs'})).session_id;
 for(const name of ['exposure','outcome'])await call('import_summary_statistics',{session_id:sid,path:root+'/revision/v5/qa/protocol/fixtures/'+name+'.csv',dataset_id:name,accession:'SYNTHETIC-RAW-CLIENT',source_url:'urn:causal-mcp:raw-client-fixture',genome_build:'GRCh37',effect_scale:'linear'});
 const mr=await call('run_mr',{session_id:sid,exposure_gwas_id:'exposure',outcome_gwas_id:'outcome',methods:['ivw'],instrument_snps:['rs0','rs1','rs2','rs3','rs4']});
 const report=await call('generate_report',{session_id:sid,language:'en'});
 const invalid=await request('tools/call',{name:'run_mr',arguments:{session_id:sid,exposure_gwas_id:'exposure',outcome_gwas_id:'outcome',methods:[]}});
 const unknown=await request('tools/call',{name:'no_such_tool',arguments:{session_id:sid}});
 const checks={initialization:init.result.protocolVersion==='2025-11-25',discovery:inventory.result.tools.length===24,numeric_MR:Number.isFinite(mr.primary_beta),five_selected_snps:mr.results[0].n_snp===5,report_analysis:report.analysis_id===mr._audit.analysis_id,invalid_method_error:invalid.result.isError===true,unknown_tool_protocol_error:unknown.error.code===-32602};
 const sourceSummary=JSON.parse(await fs.readFile(root+'/revision/v5/qa/molecular/summary.json','utf8'));
 const fixture=sourceSummary.private_trace_directory+'/PCSK9';
 const msid=(await call('create_session',{study_title:'PCSK9 archival molecular replay through raw Node.js client'})).session_id;
 const base={session_id:msid};
 await call('search_qtl',{...base,qtl_dir:fixture,keyword:'PCSK9'});
 await call('fetch_qtl',{...base,qtl_dir:fixture,feature_id:'PCSK9',source:'UKB-PPP',sample_size:34090,genome_build:'GRCh37',effect_scale:'linear'});
 await call('import_summary_statistics',{...base,path:fixture+'/outcome.csv',dataset_id:'archived_CHD_PCSK9',accession:'ieu-a-7',source_url:'https://opengwas.io/datasets/ieu-a-7',genome_build:'GRCh37',effect_scale:'log_odds'});
 const selected=await call('select_instruments',{...base,exposure_gwas_id:'qtl:PCSK9',outcome_gwas_id:'archived_CHD_PCSK9',clumping:'local_reference',ld_reference_path:sourceSummary.private_trace_directory+'/ld/PCSK9_ld.npz',ld_clump_kb:10000,ld_r2_threshold:.001,p_threshold:5e-8,f_stat_threshold:10,steiger_filter:false,sample_size_exposure:34090,sample_size_outcome:184305});
 const qmr=await call('run_qtl_mr',{...base,feature_id:'PCSK9',outcome_gwas_id:'archived_CHD_PCSK9',selection_id:selected.selection_id,instrument_snps:selected.instruments.map(x=>x.rsid),methods:['ivw','weighted_median'],seed:20261123,n_bootstrap:2000,outcome_is_binary:true});
 const aid=qmr._audit.analysis_id;
 const colo=await call('run_colocalization',{...base,analysis_id:aid,trait1_gwas_id:'qtl:PCSK9',trait2_gwas_id:'archived_CHD_PCSK9',region:{chromosome:'1',start:54500000,end:56500000},p1:1e-4,p2:1e-4,p12:1e-5,sd_prior1:.15,sd_prior2:.2});
 const bound={...base,analysis_id:aid,coloc_result_id:colo.coloc_result_id};
 const interpretation=await call('interpret_results',bound);
 const molecularReport=await call('generate_report',{...bound,language:'en'});
 await call('export_session',{...base,format:'json'});
 const expected=sourceSummary.results.find(x=>x.gene==='PCSK9');
 checks.molecular_MR_parity=Math.abs(qmr.primary_beta-expected.mr.primary_beta)<1e-12;
 checks.molecular_coloc_parity=Math.abs(colo['PP.H4']-expected.coloc['PP.H4'])<1e-12;
 checks.molecular_shared_claims=JSON.stringify(interpretation.claims)===JSON.stringify(molecularReport.interpretation.claims);
 checks.molecular_used_subset=molecularReport.evidence.context.used_snps.length===expected.used_n;
 const summary={kind:'Second client implementation using raw Node.js JSON-RPC; no SDK, LLM or third-party host',requests:transcript.length,checks,all_passed:Object.values(checks).every(Boolean),molecular_case:'PCSK9 archival real-origin replay, same prepared files and settings as SDK client',molecular_analysis_id:aid,molecular_session_id:msid};
 await fs.writeFile(out+'/summary.json',JSON.stringify(summary,null,2));console.log(JSON.stringify(summary,null,2));if(!summary.all_passed)process.exitCode=1;
}finally{const privateOut=path.resolve(root,'../mr_platform/results/sourcev5_v0112_validation_20261128/raw_node_client');await fs.mkdir(privateOut,{recursive:true});await fs.writeFile(privateOut+'/transcript.json',JSON.stringify(transcript,null,2));await fs.writeFile(out+'/transcript_synthetic_only.json',JSON.stringify(transcript.slice(0,9),null,2));await fs.writeFile(out+'/server_stderr.log',stderr);proc.stdin.end();proc.kill();}
