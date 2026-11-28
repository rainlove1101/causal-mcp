"""All exposed estimation paths must consume an explicit, traceable set."""
import asyncio,json
import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm
from mr_analysis_mcp import server
from mr_analysis_mcp.engine.mr_methods import MRInput,run_mr_analysis


TOOLS=['run_mr','sensitivity_analysis','phenome_wide_mr','multi_outcome_mr','drug_target_mr','mediation_mr','multivariable_mr','multi_exposure_mr']
STEPS=['exposure_outcome','exposure_mediator','mediator_outcome']


@pytest.fixture
def setup(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'sessions',{})
    return tmp_path


def frame(beta,se):
    beta=np.asarray(beta);se=np.broadcast_to(se,beta.shape)
    return pd.DataFrame({'rsid':[f'rs{i}' for i in range(len(beta))],'ea':'A','oa':'G','eaf':.2,
      'beta':beta,'se':se,'pval':2*norm.sf(abs(beta/se)),'chr':1,'pos':np.arange(len(beta))*2000000+100})


async def call(tool,args,error=False):
    r=await server.protocol_call_tool(tool,args);p=json.loads(r.content[0].text)
    assert bool(r.isError)==error,p
    return p


def args_for(tool,sid):
    args=dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',methods=['ivw'])
    if tool=='sensitivity_analysis':args['run_presso']=False
    if tool=='multi_outcome_mr':args=dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_ids=['Y'],methods=['ivw'])
    if tool=='drug_target_mr':args=dict(session_id=sid,protein_qtl_gwas_id='X',disease_gwas_id='Y',gene_name='TEST',methods=['ivw'])
    if tool=='mediation_mr':args['mediator_gwas_id']='M'
    if tool in ['multivariable_mr','multi_exposure_mr']:args=dict(session_id=sid,exposure_gwas_ids=['X','M'],outcome_gwas_id='Y')
    return args


@pytest.mark.parametrize('tool',TOOLS)
@pytest.mark.parametrize('mode',['implicit_dense','unlinked_override','empty_reference'])
def test_zero_selection_cannot_be_bypassed_by_switching_estimation_tools(setup,tool,mode):
    x=frame([.01,.02,.03,.04],.02);y=frame(.3*x.beta,.001);m=frame([.12,.06,.14,.18],.01)
    server.loaded_gwas.update(X=x,Y=y,M=m)
    async def run():
        sid=(await call('create_session',{'study_title':'empty selection across all routes'}))['session_id']
        selected=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',steiger_filter=False))
        assert not selected['instruments']
        args=args_for(tool,sid)
        if mode=='unlinked_override':
            args['instrument_snps']=x.rsid.tolist()
            if tool=='mediation_mr':args['instrument_sets']={key:x.rsid.tolist() for key in STEPS}
        if mode=='empty_reference':
            if tool in ['multivariable_mr','multi_exposure_mr']:
                args.update(instrument_snps=x.rsid.tolist(),selection_ids=[selected['selection_id']])
            elif tool=='mediation_mr':args['selection_ids']={key:selected['selection_id'] for key in STEPS}
            else:args['selection_id']=selected['selection_id']
        result=await call(tool,args,True)
        assert 'error' in result
        assert not server.sessions[sid].get('mr_results')
    asyncio.run(run())


@pytest.mark.parametrize('tool',TOOLS)
def test_nonempty_selection_is_consumed_and_dense_rejected_rows_stay_out(setup,tool):
    x=frame([.12,.14,.16,.18,.001,.001],.01)
    m=frame([.2,.13,.18,.11,.3,.4],.01);y=frame(.4*x.beta+.7*m.beta,.02)
    server.loaded_gwas.update(X=x,M=m,Y=y)
    async def run():
        sid=(await call('create_session',{'study_title':'explicit selected composition'}))['session_id']
        sx=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',ld_clump_kb=500,steiger_filter=False))
        expected={f'rs{i}' for i in range(4)};assert {r['rsid'] for r in sx['instruments']}==expected
        args=args_for(tool,sid)
        if tool in ['multivariable_mr','multi_exposure_mr']:
            args.update(instrument_snps=sorted(expected),selection_ids=[sx['selection_id']])
        elif tool=='mediation_mr':
            sm=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='M',clumping='distance',ld_clump_kb=500,steiger_filter=False))
            args['instrument_sets']={key:sorted(expected) for key in STEPS}
            args['selection_ids']={'exposure_outcome':sx['selection_id'],'exposure_mediator':sx['selection_id'],'mediator_outcome':sm['selection_id']}
        else:args['selection_id']=sx['selection_id']
        result=await call(tool,args)
        if tool=='run_mr':evidence=server.sessions[sid]['analysis_contexts'][result['_audit']['analysis_id']];assert set(evidence['used_snps'])==expected
        elif tool in ['multivariable_mr','multi_exposure_mr']:assert set(result['snps_used'])==expected
        elif tool=='phenome_wide_mr':
            assert all(set(r['input_evidence']['used_snps'])==expected for r in result['results'])
        elif tool=='multi_outcome_mr':assert set(result['results'][0]['input_evidence']['used_snps'])==expected
        elif tool=='mediation_mr':
            assert all(set(r['used_snps'])==expected for r in result['input_evidence'].values())
            assert result['causal_mediation_established'] is False
        else:assert set(result['input_evidence']['used_snps'])==expected
    asyncio.run(run())


@pytest.mark.parametrize('single',[True,False])
def test_sensitivity_distinguishes_unavailable_from_observed_direction_disagreement(setup,single):
    x=frame([.1,.2,.3,.4],.01);y=frame(.2-.3*x.beta,.02)
    if single:x=x.iloc[:1].copy();y=y.iloc[:1].copy()
    server.loaded_gwas.update(X=x,Y=y)
    result=asyncio.run(call('sensitivity_analysis',dict(exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=x.rsid.tolist(),run_presso=False)))
    warnings=' '.join(result['summary']['key_concerns'])
    if single:
        assert result['summary']['method_direction_agreement'] is None
        assert 'method_direction_agreement' in result['summary']['unavailable_diagnostics']
        assert 'Inconsistent direction' not in warnings
    else:
        assert result['summary']['method_direction_agreement'] is False
        assert 'Inconsistent direction' in warnings


def test_default_combined_analysis_bootstrap_has_a_recorded_reproducible_seed():
    x=np.linspace(.1,.2,5);data=MRInput(x,np.full(5,.01),.4*x+np.array([0,.01,0,-.01,0]),np.full(5,.02),list('abcde'))
    a=run_mr_analysis(data,methods=['weighted_median'],n_bootstrap=50)
    b=run_mr_analysis(data,methods=['weighted_median'],n_bootstrap=50)
    assert a.primary_result.se==b.primary_result.se and a.primary_result.pval==b.primary_result.pval
