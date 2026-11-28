"""Fetch indexed IGSR GRCh37 loci and derive auditable European dosage r².

Range responses, BGZF checksums and index coordinates are checked. No whole
chromosome download; individual-level dosages are private working artifacts.
"""
from pathlib import Path
import gzip, struct, hashlib, json, requests, numpy as np, pandas as pd

ROOT=Path(__file__).resolve().parents[2]
QA=Path(__file__).parent/'qa/extension_sources'
OUT=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128/ld';OUT.mkdir(parents=True,exist_ok=True)
VCF='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
PRE=ROOT.parent/'mr_platform/data/external_pqtl/processed'

def fetch(a,b):
    r=requests.get(VCF,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=60)
    if r.status_code!=206 or r.headers.get('Content-Range','').split('/')[0]!=f'bytes {a}-{b}':
        status=r.status_code;r.close();raise RuntimeError(f'Incorrect range response {status}')
    data=r.content;r.close()
    if len(data)!=b-a+1:raise RuntimeError('Truncated range')
    return data

def bgzf(b):
    i=0;parts=[]
    while i+18<=len(b):
        if b[i:i+4]!=b'\x1f\x8b\x08\x04':raise ValueError('Not a BGZF block')
        xlen=struct.unpack_from('<H',b,i+10)[0];extra=b[i+12:i+12+xlen];j=0;size=None
        while j+4<=len(extra):
            tag=extra[j:j+2];n=struct.unpack_from('<H',extra,j+2)[0]
            if tag==b'BC':size=struct.unpack_from('<H',extra,j+4)[0]+1
            j+=4+n
        if size is None:raise ValueError('Missing BGZF size')
        if i+size>len(b):break
        parts.append(gzip.decompress(b[i:i+size]));i+=size
    return b''.join(parts)

def index():
    b=gzip.decompress((QA/'1kg_v5b.tbi').read_bytes());assert b[:4]==b'TBI\x01'
    n,*_,n_names=struct.unpack_from('<8i',b,4);i=36+n_names;refs=[]
    for _ in range(n):
        bins={};nb=struct.unpack_from('<i',b,i)[0];i+=4
        for _ in range(nb):
            bi,nc=struct.unpack_from('<Ii',b,i);i+=8
            bins[bi]=[struct.unpack_from('<QQ',b,i+j*16) for j in range(nc)];i+=nc*16
        ni=struct.unpack_from('<i',b,i)[0];i+=4
        linear=struct.unpack_from(f'<{ni}Q',b,i);i+=ni*8;refs.append((bins,linear))
    names=b[36:36+n_names].rstrip(b'\x00').decode().split('\x00')
    return dict(zip(names,refs))

def reg2bins(start,end):
    end-=1;bins={0}
    for shift,offset in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:
        bins.update(range(offset+(start>>shift),offset+(end>>shift)+1))
    return bins

def main():
    QA.mkdir(parents=True,exist_ok=True)
    meta_dir=Path(__file__).parent/'qa/source_metadata';meta_dir.mkdir(exist_ok=True)
    for path,url in [(QA/'1kg_v5b.tbi',VCF+'.tbi'),(meta_dir/'1kg_panel',VCF.rsplit('/',1)[0]+'/integrated_call_samples_v3.20130502.ALL.panel')]:
        if not path.exists():
            r=requests.get(url,stream=True,timeout=30);r.raise_for_status()
            if int(r.headers.get('Content-Length','0'))>2000000:
                r.close();raise ValueError('Unexpected metadata file size')
            data=r.content;r.close()
            if len(data)>2000000:raise ValueError('Unexpected metadata size')
            path.write_bytes(data)
    if not (QA/'1kg_v5b_header').exists():(QA/'1kg_v5b_header').write_bytes(fetch(0,131071))
    panel=pd.read_csv(meta_dir/'1kg_panel',sep='\t')
    samples=set(panel.loc[panel.super_pop=='EUR','sample']);assert len(samples)==503
    header=bgzf((QA/'1kg_v5b_header').read_bytes()).decode()
    names=next(line for line in header.splitlines() if line.startswith('#CHROM')).split('\t')
    cols=np.array([i for i,name in enumerate(names) if name in samples]);assert len(cols)==503
    bins,linear=index()['1'];summaries=[]
    for gene,start,end in [('PCSK9',54500000,56500000),('IL6R',153400000,155500000)]:
        exp=pd.read_csv(PRE/f'{gene.lower()}_ukbppp_cis_pqtl.csv')
        poscol='pos' if 'pos' in exp else 'position';pcol='pval' if 'pval' in exp else 'p'
        exp=exp[(exp[pcol]<5e-8)&~exp.rsid.duplicated(keep=False)].copy()
        exp=exp[exp.ea.isin(list('ACGT'))&exp.oa.isin(list('ACGT'))&(exp.ea!=exp.oa)]
        exp=exp.drop_duplicates([poscol,'ea','oa']);positions=set(exp[poscol].astype(int))
        chunks=[v for k in reg2bins(start-1,end) for v in bins.get(k,[])]
        minoffset=linear[(start-1)>>14];chunks=[(a,b) for a,b in chunks if b>minoffset]
        # A locus-sized contiguous range avoids duplicate records at bin boundaries.
        a=min(a for a,b in chunks)>>16;b=(max(b for a,b in chunks)>>16)+65535
        p=OUT/f'{gene}_range.bgzf'
        if not p.exists():p.write_bytes(fetch(a,b))
        raw=p.read_bytes();records=[];dosages=[];seen=set()
        by_key={}
        for _,r in exp.iterrows():
            by_key.setdefault((int(r[poscol]),frozenset((r.ea,r.oa))),[]).append(r)
        for line in bgzf(raw).decode().splitlines():
            if not line or line.startswith('#'):continue
            row=line.split('\t')
            # BGZF block boundaries can cut a VCF line; retain only full records.
            if len(row)!=len(names) or row[0]!='1' or not row[1].isdigit():continue
            pos=int(row[1])
            if pos not in positions or len(row[3])!=1 or len(row[4])!=1 or row[3]==row[4]:continue
            pair=frozenset((row[3],row[4]));candidate=by_key.get((pos,pair),[])
            if len(candidate)!=1:continue
            r=candidate[0];rid=str(r.rsid)
            if rid in seen:continue
            gt_index=row[8].split(':').index('GT')
            gt=[row[j].split(':')[gt_index].replace('|','/').split('/') for j in cols]
            dose=np.array([sum(map(int,v)) if len(v)==2 and all(g in ('0','1') for g in v) else np.nan for v in gt],float)
            call=float(np.isfinite(dose).mean());af=float(np.nanmean(dose)/2)
            if call<.95 or min(af,1-af)<=.01:continue
            # Frequency discordance is a declared reference QC exclusion.
            reference_eaf=af if r.ea==row[4] else 1-af
            if abs(float(r.eaf)-reference_eaf)>.1:continue
            dose=np.where(np.isfinite(dose),dose,np.nanmean(dose))
            dose=(dose-dose.mean())/np.linalg.norm(dose-dose.mean())
            seen.add(rid);dosages.append(dose)
            records.append(dict(rsid=rid,chr=1,pos=pos,ea=r.ea,oa=r.oa,reference_alt=row[4],reference_alt_frequency=af,reference_rsid=row[2],call_rate=call,
              exposure_eaf=float(r.eaf),reference_ea_frequency=reference_eaf))
        info=pd.DataFrame(records);matrix=np.clip(np.array(dosages)@np.array(dosages).T,-1,1)**2;np.fill_diagonal(matrix,1.)
        meta=dict(source='IGSR 1000 Genomes phase 3 v5b',source_url=VCF,population='EUR',sample_count=503,genome_build='GRCh37',
          region=dict(chromosome='1',start=start,end=end),byte_range=[a,b],compressed_range_sha256=hashlib.sha256(raw).hexdigest(),
          index_sha256=hashlib.sha256((QA/'1kg_v5b.tbi').read_bytes()).hexdigest(),dosage='unphased diploid ALT count, mean imputation if call rate >= 0.95',
          frequency_qc='exclude abs(exposure EAF - reference EA frequency) > 0.1; reference MAF > 0.01',
          input_candidates=len(exp),matched_polymorphic_biallelic_variants=len(info),missing_ids=sorted(set(exp.rsid)-seen))
        np.savez_compressed(OUT/f'{gene}_ld.npz',variant_ids=info.rsid.to_numpy(dtype=str),chromosomes=info.chr.to_numpy(dtype=str),positions=info.pos.to_numpy(),
          effect_alleles=info.ea.to_numpy(dtype=str),other_alleles=info.oa.to_numpy(dtype=str),r2=matrix,metadata=np.array(json.dumps(meta)))
        info.to_csv(OUT/f'{gene}_variant_identity.csv',index=False)
        pd.DataFrame(dosages,index=info.rsid).to_csv(OUT/f'{gene}_standardized_dosages.csv.gz',compression='gzip')
        meta['eaf_absolute_difference_median']=float(abs(info.exposure_eaf-info.reference_ea_frequency).median())
        meta['eaf_absolute_difference_max']=float(abs(info.exposure_eaf-info.reference_ea_frequency).max())
        summaries.append(dict(gene=gene,**meta));print(json.dumps(summaries[-1]),flush=True)
    (Path(__file__).parent/'qa/local_ld').mkdir(exist_ok=True)
    (Path(__file__).parent/'qa/local_ld/input_manifest.json').write_text(json.dumps(summaries,indent=2))

if __name__=='__main__':main()
