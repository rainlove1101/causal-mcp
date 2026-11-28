"""Fail closed when a requested ancestry arm contradicts study metadata.

The population passed to LD/proxy APIs selects a reference panel; it cannot
change the ancestry of the GWAS participants.
"""
from __future__ import annotations


def validate_study_ancestry(client, dataset_ids, expected):
    aliases = {'EUR': {'european', 'eur'}, 'EAS': {'east asian', 'eas'}}
    if expected not in aliases:
        raise ValueError(f'Unsupported ancestry arm: {expected}')
    metadata = client.gwas_info(list(dict.fromkeys(dataset_ids)))
    if isinstance(metadata, dict):
        metadata = [dict(value, id=key) for key, value in metadata.items()]
    by_id = {m.get('id'):m for m in metadata}
    checked = []
    for dataset_id in dataset_ids:
        meta = by_id.get(dataset_id, {})
        ancestry = str(meta.get('population') or meta.get('ancestry') or '').strip()
        if ancestry.casefold() not in aliases[expected]:
            raise ValueError(f'Ancestry verification failed for {dataset_id}: expected {expected}, '
                             f'metadata={ancestry or "unavailable"}. LD population does not relabel a GWAS.')
        checked.append({'id':dataset_id, 'population':ancestry})
    return checked


def validate_study_traits(client, dataset_ids, expected_traits):
    """Exact prespecified aliases; absence or ambiguity requires manual resolution."""
    aliases = {'LDL-C': {'ldl cholesterol','ldl-c','low density lipoprotein cholesterol'},
               'HDL-C': {'hdl cholesterol','hdl-c','high density lipoprotein cholesterol'},
               'BMI': {'body mass index','bmi'}, 'SBP': {'systolic blood pressure'},
               'T2D': {'type 2 diabetes','type 2 diabetes mellitus'},
               'CHD': {'coronary heart disease','coronary artery disease'}}
    metadata = client.gwas_info(list(dataset_ids))
    if isinstance(metadata, dict):
        metadata = [dict(value,id=key) for key,value in metadata.items()]
    by_id = {m.get('id'):m for m in metadata}
    checked=[]
    for dataset_id,expected in zip(dataset_ids,expected_traits,strict=True):
        trait=str(by_id.get(dataset_id,{}).get('trait') or '').strip().casefold()
        if trait not in aliases.get(expected,{expected.casefold()}):
            raise ValueError(f'Trait verification failed for {dataset_id}: expected {expected}, metadata={trait or "unavailable"}')
        checked.append({'id':dataset_id,'trait':trait})
    return checked
