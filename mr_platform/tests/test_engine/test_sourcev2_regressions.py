import asyncio
import json
from unittest.mock import Mock

import pandas as pd
import pytest

from mr_analysis_mcp import server
from mr_analysis_mcp.engine.reporting import select_analysis, render_report
from mr_analysis_mcp.engine.iv_selection import select_instruments
from mr_analysis_mcp.data.ancestry import validate_study_ancestry
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient


def example():
    return {'primary_method':'Wald ratio','primary_beta':.3,'primary_se':.02,
            'primary_pval':1e-5,'primary_ci':[.26,.34],
            'diagnostics':{'n_snp':1,'mean_f_statistic':100},
            'pleiotropy':{'egger_intercept_pval':None},'heterogeneity':{},
            'results':[{'method':'Wald ratio','beta':.3}]}


def test_single_snp_report_has_no_negative_pleiotropy_or_agreement_claim():
    text, interp = render_report({},'mr_1',example())
    assert 'intercept test is unavailable' in text
    assert 'cannot be assessed' in text
    assert 'No directional pleiotropy was detected' not in text
    assert 'Available methods have consistent' not in text
    assert 'not calibrated probabilities or complete STROBE-MR adherence' in text


def test_report_uses_actual_method_directions():
    result = example()
    result['results'] = [{'method':'ivw','beta':.3,'se':.1,'pval':.01,'ci_lower':.1,'ci_upper':.5},{'method':'egger','beta':-.1,'se':.1,'pval':.3,'ci_lower':-.3,'ci_upper':.1}]
    result['diagnostics'].update(n_snp=10,consistent_across_methods=True)
    result['pleiotropy']['egger_intercept_pval'] = .9
    result['heterogeneity']['Q_pval'] = .8
    text, _ = render_report({},'mr_1',result)
    assert 'inconsistent effect directions' in text
    assert 'a causal interpretation is not warranted' in text


def test_analysis_numeric_order_and_explicit_selection():
    session = {'mr_results':{f'mr_{n}':{'index':n} for n in range(12)}}
    assert select_analysis(session)[0] == 'mr_11'
    assert select_analysis(session,'mr_2')[1]['index'] == 2
    with pytest.raises(ValueError, match='not found'):
        select_analysis(session,'mr_20')


@pytest.mark.parametrize('language,fmt',[('en','md'),('zh','md'),('en','html'),('zh','html')])
def test_report_handler_utf8_and_hash(monkeypatch,tmp_path,language,fmt):
    monkeypatch.setattr(server,'SESSION_DIR',tmp_path)
    monkeypatch.setitem(server.sessions,'test',{'session_id':'test','study_title':'检验',
        'mr_results':{'mr_1':example()},'latest_analysis_id':'mr_1'})
    result = asyncio.run(server.handle_generate_report({'session_id':'test','language':language,'format':fmt}))
    payload = json.loads(result[0].text)
    import hashlib
    from pathlib import Path
    blob = Path(payload['report_path']).read_bytes()
    assert hashlib.sha256(blob).hexdigest() == payload['report_sha256']
    assert payload['analysis_id'] == 'mr_1'
    assert '检验' in blob.decode('utf-8')


def frame():
    return pd.DataFrame({'rsid':['rs1','rs2'],'beta':[.2,.02],'se':[.01,.001],
                         'pval':[1e-10,1e-9],'chr':[1,2],'pos':[1,1],'eaf':[.3,.3]})


def test_steiger_request_is_unavailable_and_does_not_remove_variants():
    outcome = frame()
    outcome['beta'] = [.01,.3]
    result = select_instruments(frame(),outcome_gwas=outcome,clumping='distance',
                sample_size_exposure=10000,sample_size_outcome=10000,steiger_filter=True)
    assert [v['rsid'] for v in result['instruments']] == ['rs1','rs2']
    assert result['diagnostic']['n_after_f_filter'] == 2
    assert result['diagnostic']['n_final'] == 2
    assert result['diagnostic']['steiger_applied'] is False
    assert 'unavailable' in result['diagnostic']['steiger_skip_reason']


def test_steiger_not_run_is_not_marked_correct():
    result = select_instruments(frame(),steiger_filter=True)
    assert result['diagnostic']['steiger_applied'] is False
    assert all(v['steiger_correct'] is None for v in result['instruments'])


def test_explicit_ld_never_silently_falls_back():
    with pytest.raises(ValueError,match='explicitly requested'):
        select_instruments(frame(),clumping='opengwas')
    def broken(rsids,pvals):
        raise RuntimeError('backend unavailable')
    with pytest.raises(RuntimeError,match='backend unavailable'):
        select_instruments(frame(),clumping='opengwas',clumper=broken)


def test_ld_payload_includes_per_variant_pvalues_and_requested_window():
    client = OpenGWASClient(jwt='test-token')
    response = Mock()
    response.json.return_value = ['rs1']
    client._http.post = Mock(return_value=response)
    assert client.ld_clump(['rs1','rs2'],pvals=[1e-9,2e-8],population='EAS',
                         clump_kb=250,clump_r2=.02,pval_threshold=5e-8) == ['rs1']
    payload = client._http.post.call_args.kwargs['json']
    assert payload == {'rsid':['rs1','rs2'],'pval':[1e-9,2e-8],
                       'kb':250,'r2':.02,'pop':'EAS','pthresh':5e-8}


@pytest.mark.parametrize('ancestry',['European',None,'Mixed'])
def test_cross_ancestry_fails_closed_on_mismatch_or_missing_metadata(ancestry):
    client = Mock()
    client.gwas_info.return_value = [{'id':'study','population':ancestry}]
    with pytest.raises(ValueError,match='Ancestry verification failed'):
        validate_study_ancestry(client,['study'],'EAS')


def test_cross_ancestry_accepts_verified_metadata():
    client = Mock()
    client.gwas_info.return_value = [{'id':'study','population':'East Asian'}]
    assert validate_study_ancestry(client,['study'],'EAS')[0]['id'] == 'study'
