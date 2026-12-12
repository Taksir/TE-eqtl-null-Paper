"""Inspect all main and high-quality controls by chromosome without executing pickles."""
import csv, io, pickletools, zipfile
from pathlib import Path
import numpy as np

import os
ROOT=Path(__file__).resolve().parents[2]
R=ROOT/"results"
OUT=R/"stage4"
OUT.mkdir(exist_ok=True)
# TEQ_TIEFIX=1 checks the tie-fixed sets in results/stage2c.
TIEFIX=os.environ.get("TEQ_TIEFIX")=="1"
SUFFIX="_tiefix" if TIEFIX else ""

def read_ids(path):
    # The main archives store an object array. Only extract strings and memo
    # references from the serialized list. Never deserialize executable objects.
    with zipfile.ZipFile(path) as z:
        stream=io.BytesIO(z.read("snp_id.npy"))
    assert np.lib.format.read_magic(stream)==(1,0)
    shape,fortran,dtype=np.lib.format.read_array_header_1_0(stream)
    assert not fortran
    if dtype.kind!='O':
        with np.load(path,allow_pickle=False) as f:
            return f["snp_id"]
    identifiers=[]
    memo={}
    idx=0
    previous=None
    for op,val,_ in pickletools.genops(stream):
        if op.name=="MEMOIZE":
            if previous is not None:
                memo[idx]=previous
            idx+=1
        previous=None
        if op.name in ("SHORT_BINUNICODE","BINUNICODE") and val.count(":")==3:
            previous=val
            identifiers.append(val)
        if op.name in ("BINGET","LONG_BINGET") and val in memo:
            identifiers.append(memo[val])
    assert len(identifiers)==np.prod(shape)
    return np.array(identifiers).reshape(shape)

def write(name,rows):
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    with (R/('stage2c/locus_quality.tsv' if TIEFIX else 'stage2b/locus_quality.tsv')).open() as f:
        data=list(csv.DictReader(f,delimiter='\t'))
    summary,bychr=[],[]
    for arm in ("EUR","ALL","YRI"):
        te=[r for r in data if r['arm']==arm and r['group']=='TE']
        qual=[r for r in data if r['arm']==arm and r['group']=='matched']
        for group,base in ([('main','stage2c/matched_'),('HQ','stage2c/matched_hq_')] if TIEFIX else [('main','stage2/matched_'),('HQ','stage2b/matched_hq_')]):
            t=[r for r in te if group=='main' or r['hq']=='1']
            file=R/(base+arm+'.npz')
            with np.load(file,allow_pickle=False) as z:
                inds=z['pool_idx']
                assert list(z['locus_id'])==[r['locus_id'] for r in t]
            ids=read_ids(file)
            assert ids.shape==inds.shape==(100,len(t))
            assert (inds>=0).all()
            assert all(len(np.unique(row))==len(t) for row in inds)
            # Ensure each pool index is associated with exactly one genomic ID.
            ix,first,inv=np.unique(inds.flatten(),return_index=True,return_inverse=True)
            unique_ids=ids.flatten()[first]
            assert len(set(unique_ids))==len(ix)
            assert np.array_equal(unique_ids[inv].ravel(),ids.flatten())
            if group=="main":
                assert len(qual)==10*len(t)
                assert all(ids[int(r['set']),int(r['locus_idx'])]==r['snp_id'] for r in qual)
            tc=np.array([int(r['chr']) for r in t])
            uc=np.array([int(s.split(':')[0]) for s in unique_ids])
            sc=uc[inv].reshape(inds.shape)
            assert sc.min()>=1 and sc.max()<=22
            shares=(sc==1).mean(1)
            summary.append(dict(arm=arm,group=group,TE_loci=len(t),TE_chr1=sum(tc==1),
                    TE_chr1_pct=100*np.mean(tc==1),slots=sc.size,chr1_slots=(sc==1).sum(),
                    SNP_chr1_pct=100*shares.mean(),min_pct_per_set=100*shares.min(),
                    max_pct_per_set=100*shares.max(),distinct_SNPs=len(ix),
                    distinct_chr1=(uc==1).sum(),represented_chromosomes=len(np.unique(sc))))
            for chrom in range(1,23):
                bychr.append(dict(arm=arm,group=group,chromosome=chrom,TE_loci=(tc==chrom).sum(),
                    TE_pct=100*np.mean(tc==chrom),SNP_slots=(sc==chrom).sum(),
                    SNP_pct=100*np.mean(sc==chrom),unique_SNPs=(uc==chrom).sum()))
            print(summary[-1],flush=True)
    write(f'matching_summary{SUFFIX}.tsv',summary)
    write(f'matching_chromosomes{SUFFIX}.tsv',bychr)

if __name__=='__main__':
    main()
