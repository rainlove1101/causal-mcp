"""Conservative merging of declared table and on-disk source metadata."""
from copy import deepcopy
import json
import re


def _merge(left, right):
    result = deepcopy(left)
    for key, value in right.items():
        if key not in result:
            result[key] = deepcopy(value)
        elif isinstance(result[key], dict) and isinstance(value, dict):
            result[key] = _merge(result[key], value)
        elif json.dumps(result[key], sort_keys=True, default=str) != json.dumps(value, sort_keys=True, default=str):
            raise ValueError(f'Conflicting source metadata field: {key}')
    return result


def with_source_metadata(frame, metadata=None):
    """Keep attrs, merge sidecar/manifest declarations, and reject conflicts.

    A local path or database membership never certifies a real-data origin.
    """
    if metadata is not None and not isinstance(metadata, dict):
        raise ValueError('Source metadata must be an object')
    result = frame.copy(deep=True)
    attrs = deepcopy(frame.attrs)
    provenance = attrs.get('provenance', {})
    if not isinstance(provenance, dict):
        raise ValueError('Table provenance must be an object')
    incoming = deepcopy(metadata or {})
    nested = incoming.pop('provenance', {})
    if not isinstance(nested, dict):
        raise ValueError('Source provenance must be an object')
    provenance = _merge(_merge(provenance, incoming), nested)
    # Some older tables stored these declarations directly in attrs.
    for key in ['data_mode', 'genome_build', 'effect_scale', 'source_accession',
                'accession', 'source_url', 'frequency_semantics', 'trait_type',
                'sample_size', 'source', 'source_family', 'qtl_type', 'tissue', 'feature_id']:
        if key in attrs:
            provenance = _merge(provenance, {key: attrs[key]})
    attrs['provenance'] = provenance
    result.attrs = attrs
    return result


def declared_data_mode(frame):
    return declared_provenance_mode(frame.attrs.get('provenance', {}))


def declared_provenance_mode(provenance):
    mode = provenance.get('data_mode')
    if mode is not None and not isinstance(mode, str):
        raise ValueError('Declared data_mode must be a string')
    mode = str(mode).strip() if mode is not None and str(mode).strip() else 'unknown'
    # These are explicit source declarations, not an inference from file
    # location or a classifier that purports to authenticate arbitrary inputs.
    # Every explicit declaration participates. A normal primary accession
    # cannot mask a synthetic marker in its source_accession alias.
    declarations = {}
    for key in ['accession', 'source_accession', 'source_url']:
        value = provenance.get(key)
        if value is not None and not isinstance(value, str):
            raise ValueError(f'Declared {key} must be a string')
        declarations[key] = (value or '').strip()
    marked = any(re.match(r'^(?:synthetic|simulation|demo)(?:$|[-:_])',declarations[key],re.I)
                 for key in ['accession','source_accession'])
    marked = bool(marked or re.search(r'\burn:[^\s]*(?::|-)(?:synthetic|simulation|demo)(?::|-|$)',declarations['source_url'],re.I))
    if marked and not is_synthetic_mode(mode):
        if mode not in {'unknown','local-association-file','api-response-origin-unverified'}:
            raise ValueError('Conflicting source metadata field: data_mode and synthetic accession/URN')
        return 'synthetic-declared'
    return mode


def is_synthetic_mode(mode):
    value = str(mode).strip().lower()
    return any(term in value for term in ['synthetic', 'demo', 'simulat'])
