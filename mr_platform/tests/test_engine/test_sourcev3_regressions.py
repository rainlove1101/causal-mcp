import asyncio,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.data.harmonise import harmonise_alleles,extract_harmonised_arrays
from mr_analysis_mcp.engine.mr_methods import MRInput,weighted_median,run_mr_analysis
from mr_analysis_mcp.engine.advanced_mr import drug_target_mr_analysis

def association(ea='A',oa='T',eaf=.1,beta=.2,n=1):
    d=pd.DataFrame({'rsid':[f'rs{i}' for i in range(n)],'ea':ea,'oa':oa,'eaf':eaf,
        'beta':beta,'se':.01,'pval':1e-12,'chr':1,'pos':np.arange(n)*100+100})
    return d

def test_incompatible_palindrome_never_reaches_estimation():
    result=harmonise_alleles(association(),association('C','G',.1))
    assert result['n_harmonised']==0
    assert not len(extract_harmonised_arrays(result)['beta_exposure'])

@pytest.mark.parametrize('fout,expected',[(.1,.2),(.9,-.2)])
def test_palindrome_uses_outcome_frequency(fout,expected):
    result=harmonise_alleles(association(),association(eaf=fout))
    assert result['n_harmonised']==1
    assert extract_harmonised_arrays(result)['beta_outcome'][0]==expected

@pytest.mark.parametrize('fout',[None,.5])
def test_missing_or_ambiguous_outcome_frequency_is_removed(fout):
    outcome=association(eaf=fout)
    assert harmonise_alleles(association(),outcome)['n_harmonised']==0

def test_equal_weight_median_and_permutation_invariance():
    inp=MRInput(np.array([.1]*3),np.array([1e-12]*3),np.array([-.1,0,.1]),np.array([.01]*3),['a','b','c'])
    result=weighted_median(inp,n_bootstrap=200,seed=1)
    assert result.beta==pytest.approx(0,abs=1e-14)
    order=[2,0,1]
    perm=MRInput(inp.beta_exposure[order],inp.se_exposure[order],inp.beta_outcome[order],inp.se_outcome[order],['c','a','b'])
    assert weighted_median(perm,n_bootstrap=200,seed=1).beta==pytest.approx(result.beta)

def test_single_method_diagnostic_and_score_do_not_claim_agreement():
    inp=MRInput(np.array([.2]),np.array([.01]),np.array([.1]),np.array([.01]),['rs1'])
    assert run_mr_analysis(inp,methods=['ivw']).diagnostics['consistent_across_methods'] is None
    assert drug_target_mr_analysis(inp,inp,'PCSK9',methods=['ivw'])['prioritization_score'] is None

@pytest.mark.parametrize('methods',[[],['not_an_estimator']])
def test_empty_or_unknown_method_is_error(methods):
    inp=MRInput(np.array([.2,.3]),np.array([.01,.01]),np.array([.1,.1]),np.array([.01,.01]),['a','b'])
    with pytest.raises(ValueError):run_mr_analysis(inp,methods=methods)

def test_bound_coloc_and_qtl_reporting_chain(monkeypatch,tmp_path):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    from mr_analysis_mcp.data.qtl_schema import qtl_from_dataframe
    exposure=association('A','G',.1,n=5)
    exposure['beta']=[.3,.001,.001,.001,.001]
    outcome=exposure.copy();outcome['beta']=[.08,.003,.004,.002,.001]
    monkeypatch.setitem(server.loaded_qtl,'SYN',qtl_from_dataframe(exposure,'SYN','pqtl','synthetic'))
    monkeypatch.setitem(server.loaded_gwas,'qtl:SYN',exposure)
    monkeypatch.setitem(server.loaded_gwas,'OUT',outcome)
    async def run():
        async def call(tool,args,err=False):
            result=await server.protocol_call_tool(tool,args)
            assert bool(result.isError)==err
            return json.loads(result.content[0].text)
        sid=(await call('create_session',{'study_title':'regression'}))['session_id'];base={'session_id':sid}
        await call('run_qtl_mr',dict(base,feature_id='SYN',outcome_gwas_id='OUT',instrument_snps=['rs0'],methods=['ivw']))
        previous=server.sessions[sid]['latest_analysis_id']
        await call('run_mr',dict(base,exposure_gwas_id='qtl:SYN',outcome_gwas_id='OUT',methods=['unknown']),True)
        assert server.sessions[sid]['latest_analysis_id']==previous
        coloc=await call('run_colocalization',dict(base,trait1_gwas_id='qtl:SYN',trait2_gwas_id='OUT'))
        args=dict(base,coloc_result_id=coloc['coloc_result_id'])
        interpretation=await call('interpret_results',args)
        en=await call('generate_report',dict(args,language='en'))
        zh=await call('generate_report',dict(args,language='zh'))
        assert en['interpretation']['claims']==interpretation['claims']
        assert en['evidence']==interpretation['evidence']
        assert coloc['n_shared_variants']==5
        assert en['evidence']['context']['used_snps']==['rs0']
        assert en['evidence']['colocalization']['call_ids']==[coloc['_audit']['call_id']]
        assert en['report_path']!=zh['report_path']
        for report in [en,zh]:assert hashlib.sha256(Path(report['report_path']).read_bytes()).hexdigest()==report['report_sha256']
        await call('interpret_results',dict(base,coloc_pp_h4=.99),True)
        await call('generate_report',dict(base,template='brief'),True)
        # Replacing a loaded source cannot silently bind new evidence to old MR.
        replaced=exposure.copy();replaced['beta']*=2
        monkeypatch.setitem(server.loaded_gwas,'qtl:SYN',replaced)
        await call('run_colocalization',dict(base,trait1_gwas_id='qtl:SYN',trait2_gwas_id='OUT'),True)
    asyncio.run(run())
