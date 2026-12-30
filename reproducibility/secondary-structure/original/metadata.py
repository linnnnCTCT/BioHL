"""Select public structural metadata only. No coordinates or residue assignments enter this stage."""
import gzip, re, json, hashlib, collections as co
from pathlib import Path
root=Path('private')
meta=root/'meta'
def table(typ, keys=None):
    with gzip.open(meta/f"{typ}.tsv.gz","rt") as f:
        ver=next(f); assert 'PDB: 51.26 | UniProt: 2026.04' in ver
        next(f)
        for row in f:
            if keys is None or row.split('\t',1)[0] in keys:yield row.rstrip('\r\n').split('\t')
def getindex():
    from plants import SPEC
    tax=co.defaultdict(set)
    for p,c,t,*_ in table('taxonomy'):tax[p].add(t)
    eligible={k for k,v in tax.items() if len(v)==1 and next(iter(v)) in SPEC}
    idx={}
    for row in open(meta/'entries.idx'):
        p=row.split('\t')[0].lower()
        if p not in eligible:continue
        _,head,date,title,src,author,res,method=map(str.strip,row.split('\t'))
        t=next(iter(tax[p]))
        if src.lower() not in SPEC[t][1:] or method!='X-RAY DIFFRACTION':continue
        try:res=float(res)
        except:continue
        if not 0<res<=2.50:continue
        if re.search(r'vir(us|al|ul)|phage|toxin|antibio|toxic|pathogen|resistan|allerg|effector|insecticid|antifung|disease|infect|immun|defen[cs]|herbicid|pesticid|inhibitor|antimicro|bacteri|vaccine|apoptos|unknown|hypothetical|uncharacter|cancer|nematod|venom|cytolys|phytochelatin|Elicitor|peroxynitrite|RNAse|cas[19]|ripening[- ]induced|stress-induced|myrosinase|lectin|cell death|glucosinolate|indole alkaloid|cyanogen|jasmon|salicy|phytotox|ethylene response|allene oxide',head+' '+title,re.I):continue
        idx[p]=dict(p=p,tax=t,head=head,date=date,title=title,res=res,chains={})
    for typ,key in [('uniprot','up'),('pfam','pf'),('cath_uniprot','ca')]:
        for p,ch,acc,*v in table(typ,idx):
            d=idx[p]['chains'].setdefault(ch,dict(up=[],pf=[],ca=[]))
            d[key].append([acc]+v)
    valid=[]
    for p,x in idx.items():
        acc={r[0] for a in x['chains'].values() for k in a for r in a[k]}
        if len(acc)!=1:continue
        x['acc']=next(iter(acc))
        for ch,d in sorted(x['chains'].items()):
            if len(d['up'])!=1 or not d['pf'] or not d['ca']:continue
            _,a,b,c,e,i,j=d['up'][0]
            if not all(v.isdigit() for v in [a,b,i,j]) or int(b)-int(a)!=int(j)-int(i):continue
            L=int(b)-int(a)+1
            if not 65<=L<=550:continue
            valid.append(dict(x,chain=ch,span=[int(v) for v in (a,b,i,j)],length=L))
            break
    print(json.dumps(dict(taxon=len(eligible),filtered=len(idx),mapped=len(valid),accessions=len(set(i['acc'] for i in valid)),families=len({tuple(sorted({r[1] for c in i['chains'].values() for r in c['pf']})) for i in valid}))))
    (root/'filtered.json').write_text(json.dumps(valid,indent=2))
if __name__=='__main__':getindex()
