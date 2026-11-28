"""Compose reports exclusively from persisted, analysis-bound evidence."""
from copy import deepcopy


def compose_evidence(session, analysis_id, result, coloc_result_id=None):
    context = deepcopy(session.get('analysis_contexts', {}).get(analysis_id, {}))
    identifiers = context.get('coloc_result_ids', [])
    if coloc_result_id is None and len(identifiers) > 1:
        raise ValueError('Multiple colocalization records: select coloc_result_id explicitly')
    selected = coloc_result_id or (identifiers[0] if identifiers else None)
    evidence = {'analysis_id':analysis_id, 'context':context,
                'colocalization':None, 'colocalization_status':'not_performed'}
    merged = dict(result)
    if selected:
        if selected not in identifiers:
            raise ValueError('Colocalization record is not bound to this analysis')
        record = session.get('coloc_results', {}).get(selected)
        if record is None:
            raise ValueError('Bound colocalization record is unavailable')
        if record.get('analysis_id') != analysis_id or record.get('data_fingerprints') != context.get('data_fingerprints'):
            raise ValueError('Colocalization identity does not match the analysis snapshot')
        if not set(context.get('used_snps',[])).issubset(record.get('covered_mr_snps',[])):
            raise ValueError('Colocalization evidence does not cover the MR instrument locus')
        evidence['colocalization'] = deepcopy(record)
        evidence['colocalization_status'] = 'available'
        merged['coloc_pp_h4'] = record['result']['PP.H4']
        merged['coloc_evidence'] = {'coloc_result_id':selected, 'call_ids':record.get('call_ids', []),
            'priors':record['result'].get('priors'), 'region':record.get('region'),
            'data_fingerprints':record.get('data_fingerprints')}
    merged['analysis_evidence'] = evidence
    return merged, evidence
