"""Explicit local reference-panel r² clumping; never silently falls back."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from .chromosomes import normalize_autosome


class LocalLDClumper:
    """Use a documented NPZ r² matrix with validated variant identities.

    The file contains variant_ids, chromosomes, positions, effect_alleles,
    other_alleles, r2 and a JSON metadata scalar. Matrix rows may be a subset
    of candidates. Missing/incompatible candidates are excluded and counted.
    This reader does not authenticate the scientific source declaration.
    """
    def __init__(self, path, exposure: pd.DataFrame, population, window_kb, r2_threshold):
        path = Path(path)
        with np.load(path, allow_pickle=False) as z:
            self.ids = z['variant_ids'].astype(str)
            self.chrom = np.asarray([str(normalize_autosome(c)) for c in z['chromosomes']])
            self.pos = z['positions'].astype(int)
            self.ea, self.oa = z['effect_alleles'].astype(str), z['other_alleles'].astype(str)
            self.r2 = np.asarray(z['r2'], dtype=float)
            meta = json.loads(str(z['metadata'].item()))
        n = len(self.ids)
        if not n or len(set(self.ids)) != n or any(len(a) != n for a in [self.chrom,self.pos,self.ea,self.oa]):
            raise ValueError('LD variant identities must be nonempty, unique and aligned')
        if (self.r2.shape != (n,n) or not np.isfinite(self.r2).all()
                or (self.r2 < 0).any() or (self.r2 > 1+1e-10).any()
                or not np.allclose(self.r2,self.r2.T,rtol=0,atol=1e-10)
                or not np.allclose(np.diag(self.r2),1,rtol=0,atol=1e-10)):
            raise ValueError('Invalid LD r2 matrix')
        if meta.get('population') != population:
            raise ValueError('LD reference population does not match request')
        build = exposure.attrs.get('genome_build') or exposure.attrs.get('provenance',{}).get('genome_build')
        if not build or build != meta.get('genome_build'):
            raise ValueError('LD reference and declared exposure genome build must match')
        if not meta.get('source_url') or int(meta.get('sample_count',0)) < 3:
            raise ValueError('LD reference provenance and sample count are required')
        if window_kb <= 0 or not 0 < r2_threshold <= 1:
            raise ValueError('Invalid LD window or r2 threshold')
        if not {'rsid','chr','pos','ea','oa'} <= set(exposure.columns):
            raise ValueError('Local LD requires exposure rsid, chr, pos, ea, oa')
        if exposure.rsid.astype(str).duplicated().any():
            raise ValueError('Local LD requires unique exposure variant IDs')
        self.lookup = {rid:i for i,rid in enumerate(self.ids)}
        self.valid = set()
        for _, row in exposure.iterrows():
            rid = str(row.rsid)
            if rid not in self.lookup:
                continue
            i = self.lookup[rid]
            if (str(normalize_autosome(row.chr)) != self.chrom[i] or int(row.pos) != self.pos[i]
                    or {str(row.ea),str(row.oa)} != {self.ea[i],self.oa[i]}):
                raise ValueError(f'LD reference variant identity mismatch: {rid}')
            self.valid.add(rid)
        self.window, self.threshold = window_kb*1000, r2_threshold
        self.diagnostics = dict(backend='local_reference',reference_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                reference_metadata=meta)

    def __call__(self, rsids, pvals):
        if len(rsids) != len(pvals) or len(set(rsids)) != len(rsids):
            raise ValueError('LD candidates and P values must be aligned and unique')
        if not np.isfinite(pvals).all() or any(p<0 or p>1 for p in pvals):
            raise ValueError('Invalid LD candidate P values')
        candidates = sorted([(float(p),str(r)) for r,p in zip(rsids,pvals) if str(r) in self.valid])
        missing = sorted(set(map(str,rsids))-self.valid)
        kept = []
        for p,rid in candidates:
            i = self.lookup[rid]
            if all(self.chrom[i] != self.chrom[j] or abs(self.pos[i]-self.pos[j]) > self.window
                   or self.r2[i,j] <= self.threshold for j in (self.lookup[k] for k in kept)):
                kept.append(rid)
        self.diagnostics.update(candidate_count=len(rsids),reference_available_count=len(candidates),
                                reference_unavailable_ids=missing,retained_count=len(kept))
        if not kept:
            raise ValueError(f'No candidate has a usable local LD reference ({len(missing)} unavailable)')
        return kept
