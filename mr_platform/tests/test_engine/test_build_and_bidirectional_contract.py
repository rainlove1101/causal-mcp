import asyncio,json
import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm
from mr_analysis_mcp import server
from mr_analysis_mcp.engine.advanced_mr import bidirectional_mr
from mr_analysis_mcp.engine.mr_methods import MRInput


@pytest.fixture
def setup(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'sessions',{})
    return tmp_path


def data(beta,se):
    beta=np.asarray(beta);se=np.broadcast_to(se,beta.shape)
    return pd.DataFrame({'rsid':[f'rs{i}' for i in range(len(beta))],'ea':'A','oa':'G','eaf':.2,
        'beta':beta,'se':se,'pval':2*norm.sf(abs(beta/se)),'chr':1,'pos':np.arange(len(beta))*2000000+100})


async def call(name,args,error=False):
    response=await server.protocol_call_tool(name,args);p=json.loads(response.content[0].text)
    assert bool(response.isError)==error,p
    return p


TOOLS=['harmonise_data','select_instruments','run_mr','sensitivity_analysis','multivariable_mr','multi_exposure_mr','multi_outcome_mr','mediation_mr','drug_target_mr','run_colocalization','phenome_wide_mr','bidirectional_mr']
@pytest.mark.parametrize('tool',TOOLS)
def test_conflicting_declared_builds_never_produce_a_pair_estimate(setup,tool):
    a=data([.1,.2,.3,.4],.01);b=a.assign(beta=.3*a.beta);z=a.assign(beta=a.beta[::-1].to_numpy())
    for frame,build in [(a,'GRCh37'),(b,'GRCh38'),(z,'GRCh37')]:frame.attrs['provenance']={'genome_build':build}
    server.loaded_gwas.update(X=a,Y=b,Z=z)
    async def run():
        args=dict(exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=a.rsid.tolist(),methods=['ivw'])
        if tool=='select_instruments':args=dict(exposure_gwas_id='X',outcome_gwas_id='Y',clumping='distance',steiger_filter=False)
        if tool=='sensitivity_analysis':args['run_presso']=False
        if tool in ['multivariable_mr','multi_exposure_mr']:args=dict(exposure_gwas_ids=['X','Z'],outcome_gwas_id='Y',instrument_snps=a.rsid.tolist())
        if tool=='multi_outcome_mr':args=dict(exposure_gwas_id='X',outcome_gwas_ids=['Y'],instrument_snps=a.rsid.tolist(),methods=['ivw'])
        if tool=='mediation_mr':args.update(mediator_gwas_id='Z',instrument_sets={k:a.rsid.tolist() for k in ['exposure_outcome','exposure_mediator','mediator_outcome']})
        if tool=='drug_target_mr':args=dict(protein_qtl_gwas_id='X',disease_gwas_id='Y',instrument_snps=a.rsid.tolist(),gene_name='TEST',methods=['ivw'])
        if tool=='run_colocalization':args=dict(trait1_gwas_id='X',trait2_gwas_id='Y')
        if tool=='phenome_wide_mr':
            del server.loaded_gwas['Z'];args=dict(exposure_gwas_id='X',instrument_snps=a.rsid.tolist(),methods=['ivw'])
        if tool=='bidirectional_mr':
            sid=(await call('create_session',{'study_title':'build gate'}))['session_id']
            ids=[]
            for name in ['X','Y']:
                # Selection itself is single-source; do not compare builds here.
                selected=await call('select_instruments',dict(exposure_gwas_id=name,session_id=sid,clumping='distance',steiger_filter=False))
                ids.append(selected['selection_id'])
            args=dict(session_id=sid,trait_a_gwas_id='X',trait_b_gwas_id='Y',forward_selection_id=ids[0],reverse_selection_id=ids[1],methods=['ivw'])
        await call(tool,args,True)
    asyncio.run(run())


def test_bidirectional_requires_two_explicit_directional_selections(setup):
    server.loaded_gwas.update(A=data([.12,.14,.16,.18],.01),B=data([.036,.042,.048,.054],.1))
    asyncio.run(call('bidirectional_mr',dict(trait_a_gwas_id='A',trait_b_gwas_id='B',methods=['ivw']),True))


def test_zero_reverse_instruments_cannot_become_strong_bidirectional_evidence(setup):
    a=data([.12,.14,.16,.18],.01);b=data(.3*a.beta,.1);server.loaded_gwas.update(A=a,B=b)
    async def run():
        sid=(await call('create_session',{'study_title':'weak reverse'}))['session_id'];ids=[]
        for name in ['A','B']:
            result=await call('select_instruments',dict(session_id=sid,exposure_gwas_id=name,clumping='distance',steiger_filter=False))
            ids.append(result['selection_id'])
        assert len(server.sessions[sid]['instrument_selections'][ids[1]]['selected_snps'])==0
        await call('bidirectional_mr',dict(session_id=sid,trait_a_gwas_id='A',trait_b_gwas_id='B',forward_selection_id=ids[0],reverse_selection_id=ids[1],methods=['ivw']),True)
    asyncio.run(run())


def test_valid_separate_directional_sets_are_consumed_without_causal_identification_claim(setup):
    x=np.array([.12,.14,.16,.18]);a=data(np.r_[x,.2*x],np.r_[[.01]*4,[.02]*4]);b=data(np.r_[.3*x,x],np.r_[[.02]*4,[.01]*4]);server.loaded_gwas.update(A=a,B=b)
    async def run():
        sid=(await call('create_session',{'study_title':'direction-specific sets'}))['session_id'];ids=[]
        for name in ['A','B']:
            result=await call('select_instruments',dict(session_id=sid,exposure_gwas_id=name,clumping='distance',ld_clump_kb=500,steiger_filter=False))
            assert len(result['instruments'])==4;ids.append(result['selection_id'])
        p=await call('bidirectional_mr',dict(session_id=sid,trait_a_gwas_id='A',trait_b_gwas_id='B',forward_selection_id=ids[0],reverse_selection_id=ids[1],methods=['ivw']))
        assert p['forward']['primary_beta']==pytest.approx(.3) and p['reverse']['primary_beta']==pytest.approx(.2)
        assert not set(p['selection_evidence']['forward_used_snps'])&set(p['selection_evidence']['reverse_used_snps'])
        assert p['conclusion']['causal_direction_identified'] is False
        assert p['conclusion']['strength']=='not_assessed'
        assert p['conclusion']['direction']=='nominal_association_both_directions'
    asyncio.run(run())


def test_core_bidirectional_significance_is_never_labeled_calibrated_causal_strength():
    x=np.array([.12,.14,.16,.18]);y=.3*x;ids=list('abcd')
    p=bidirectional_mr(MRInput(x,np.full(4,.01),y,np.full(4,.1),ids),MRInput(y,np.full(4,.1),x,np.full(4,.01),ids),methods=['ivw'])
    assert p['conclusion']['strength']=='not_assessed' and p['conclusion']['causal_direction_identified'] is False


def test_drug_target_shortcut_cannot_colocalize_different_chromosomes(setup):
    x=data([.1,.2,.3,.4],.01);x['chr']=[1,1,2,2];server.loaded_gwas.update(X=x,Y=x.assign(beta=.3*x.beta))
    p=asyncio.run(call('drug_target_mr',dict(protein_qtl_gwas_id='X',disease_gwas_id='Y',instrument_snps=x.rsid.tolist(),gene_name='TEST'),True))
    assert 'mixed chromosomes' in p['error']
