"""New reconstruction of the pinned historical cohort. Raw inputs stay in the local cache."""
from collections import Counter
import csv, hashlib, io, json, math, struct, zipfile
from pathlib import Path

import numpy as np

from download import ROOT, SOURCES, obtain, require

CO = json.loads((ROOT/'provenance/cohort.json').read_text())
SPLITS = ('FIT','DEV','H')
CHROMS = ['chr'+str(i) for i in range(1,23)]+['chrX','chrY']
MANIFEST = ROOT/'provenance/split.csv'
ALPHABET = 'ACGT'

def sha(data):
    return hashlib.sha256(data).hexdigest()

def rank(s):
    return sha(('MFASS-LOCO-R1/'+s).encode('ascii'))

def public_id(line):
    return 'mv2-'+sha((SOURCES['snv_data_clean.txt']['sha256']+'/'+str(line)).encode('ascii'))[:24]

def source_rows(cache):
    with obtain(cache,'sdv_simple_list.txt').open() as f:
        known = {(v['chr'],int(v['snp_position_hg37_1based']),v['ref_allele'],v['alt_allele']):float(v['delta_index'])
                 for v in csv.DictReader(f,delimiter='\t')}
    require(len(known)==1050,'Author positive key count')
    data,keys = {},set()
    missing = total = 0
    with obtain(cache,'snv_data_clean.txt').open() as f:
        for i,v in enumerate(csv.DictReader(f,delimiter='\t'),2):
            if v['category']!='mutant':
                continue
            total += 1
            if v['strong_lof']=='NA':
                require(v['v2_dpsi']=='NA','Unknown measurement')
                missing += 1
                continue
            wt,delta = float(v['nat_v2_index']),float(v['v2_dpsi'])
            y = int(delta<=-.50)
            require(math.isfinite(delta) and wt>=.50 and v['strong_lof']==('FALSE','TRUE')[y],'v2 measurement conflict')
            r,a = v['ref_allele'],v['alt_allele']
            require(len(r)==len(a)==1 and r!=a and r in ALPHABET and a in ALPHABET,'Expected biallelic SNV')
            k = v['chr'],int(v['snp_position']),r,a
            require(k not in keys and (k in known)==bool(y),'Duplicate or SDV conflict')
            if y:
                require(abs(known[k]-delta)<1e-12,'SDV effect discrepancy')
            keys.add(k)
            data[i] = (k,y,v['natural_seq'],v['strand'],int(v['rel_position']))
    require((total,missing,len(keys),sum(r[1] for r in data.values()))==(28972,1239,27733,1050),'Cohort totals')
    return data

def cohort(cache):
    data=source_rows(cache)
    counts=Counter(v[0][0] for v in data.values())
    require(counts==CO['chr_n'],'Chromosome totals')
    order=sorted(CHROMS,key=lambda c:(-counts[c],CHROMS.index(c)))
    split={c:{'F':'FIT','D':'DEV','H':'H'}['FHDFFDHF'[i%8]] for i,c in enumerate(order)}
    blocks=sum([sorted([c for c in CHROMS if (split[c]=='H')==held],key=lambda c:rank('block/'+c))
                for held in [False,True]],[])
    for name in SPLITS:
        require([c for c in CHROMS if split[c]==name]==CO['split'][name],'Split definition')
    groups={}
    for name in (*SPLITS,'all'):
        lines=[i for i,v in data.items() if name=='all' or split[v[0][0]]==name]
        require(sha(''.join(str(i)+'\n' for i in lines).encode('ascii'))==CO['line_sets'][name],'Frozen membership hash mismatch')
        groups[name]=sorted(lines,key=lambda i:rank('order/'+str(i)))
    ids=[public_id(i) for name in SPLITS for i in groups[name]]
    require(len(set(ids))==27733,'Public ID collision')
    return data,blocks,groups

def manifest(cache):
    data,blocks,groups=cohort(cache)
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['record_id','partition','loco_fold'])
    for name in SPLITS:
        for i in groups[name]:
            w.writerow([public_id(i),name,data[i][0][0]])
    return buf.getvalue().encode('ascii')

def check_manifest(cache):
    require(manifest(cache)==MANIFEST.read_bytes(),'Public split differs from frozen membership')

class Genome:
    """Read the pinned UCSC hg19 2bit file, including N blocks, ignoring soft masking."""
    def __init__(self,p):
        self.file=p.open('rb')
        tag=self.file.read(4)
        self.endian='>' if tag==bytes.fromhex('1a412743') else '<'
        require(struct.unpack(self.endian+'I',tag)[0]==0x1a412743,'Bad 2bit signature')
        version,n,_=self.integers(3)
        require(version==0,'2bit version')
        offsets={}
        for _ in range(n):
            c=self.file.read(self.file.read(1)[0]).decode('ascii')
            offsets[c]=self.integers(1)[0]
        self.index={}
        for c in CHROMS:
            self.file.seek(offsets[c])
            length,b=self.integers(2)
            starts=self.integers(b)
            sizes=self.integers(b)
            m=self.integers(1)[0]
            self.file.seek(m*8+4,1)
            self.index[c]=(length,self.file.tell(),list(zip(starts,sizes)))
        self.lut=np.array([[3,1,0,2][(v>>k)&3] for v in range(256) for k in (6,4,2,0)],dtype=np.uint8).reshape(256,4)

    def integers(self,n):
        return struct.unpack(self.endian+str(n)+'I',self.file.read(4*n))

    def window(self,c,pos):
        low=pos-1-2997
        high=low+5994
        length,offset,nblocks=self.index[c]
        require(low>=0 and high<=length and not any(s<high and s+n>low for s,n in nblocks),'Invalid reference interval')
        self.file.seek(offset+low//4)
        encoded=np.frombuffer(self.file.read((high+3)//4-low//4),dtype=np.uint8)
        return self.lut[encoded].ravel()[low%4:low%4+5994]

def encoded_archive(arrays):
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for key,v in arrays.items():
            b=io.BytesIO()
            np.save(b,v,allow_pickle=False)
            z.writestr(zipfile.ZipInfo(key+'.npy',(2026,1,1,0,0,0)),b.getvalue(),zipfile.ZIP_DEFLATED,5)
    return buf.getvalue()

def rebuild(cache):
    check_manifest(cache)
    data,blocks,groups=cohort(cache)
    genome=Genome(obtain(cache,'hg19'))
    try:
        for name in SPLITS:
            lines=groups[name]
            ref=np.empty((len(lines),5994),dtype=np.uint8)
            alt=np.empty(len(lines),dtype=np.uint8)
            block=np.empty_like(alt)
            y=np.empty_like(alt)
            for j,i in enumerate(lines):
                (chrom,pos,r,a),truth,fragment,strand,rel=data[i]
                ref[j]=genome.window(chrom,pos)
                require(ALPHABET[ref[j,2997]]==r,'Reference allele conflict')
                start=2997-(rel-1 if strand=='+' else 170-rel)
                ctx=ref[j,start:start+170]
                if strand=='-':
                    ctx=3-ctx[::-1]
                require(bytes(ctx).translate(bytes.maketrans(bytes(range(4)),b'ACGT'))==fragment.upper().encode(),'WT context conflict')
                alt[j]=ALPHABET.index(a)
                block[j]=blocks.index(chrom)
                y[j]=truth
            arrays=dict(ref=ref,alt=alt,block=block,y=y)
            blob=encoded_archive(arrays)
            if name!='H':
                require(sha(blob)==CO['author_hashes'][name+'.npz'],'Author archive byte mismatch, check pinned Python/NumPy/zlib')
            (cache/(name+'.npz')).write_bytes(blob)
            print(name,len(lines),'reference and cohort checked',sha(blob),flush=True)
    finally:
        genome.file.close()

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('--tables-only',action='store_true')
    p.add_argument('--write-manifest',action='store_true')
    a=p.parse_args()
    if a.write_manifest:
        with MANIFEST.open('xb') as out:
            out.write(manifest(a.cache))
    if a.tables_only:
        check_manifest(a.cache)
        print('Verified 27,733 public IDs and frozen split hashes')
    else:
        rebuild(a.cache)
