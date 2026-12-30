from gold import *
from collections import Counter
import itertools
def read_source(x):
    b=gemmi.cif.read(str(root/'cif'/(x['p']+'.cif.gz'))).sole_block()
    c=b.get_mmcif_category('_citation.')
    sources=set()
    for i,code in enumerate(c.get('id',[])):
        if code=='primary':
            for key in ['pdbx_database_id_DOI','pdbx_database_id_PubMed']:
                if key in c and c[key][i]:sources.add(key+'='+str(c[key][i]).lower())
    authors={v.lower() for v in b.get_mmcif_category('_audit_author.').get('name',[]) if v}
    return sources,authors
def profile():
    d=checked();sets=['train','dev','test']
    source={x['id']:read_source(x) for k in sets for x in d[k]}
    result=dict(primary_id_coverage=sum(bool(v[0]) for v in source.values()),author_coverage=sum(bool(v[1]) for v in source.values()))
    result['by_split']={}
    for k in sets:
        rows=d[k]
        result['by_split'][k]=dict(chains=len(rows),focal=sum(x['tax']=='3702' for x in rows),
             source_seen_in_train=sum(x['tax'] in {u['tax'] for u in d['train']} for x in rows),
             chains_with_breaks=sum(x['breaks']>0 for x in rows),resolution_range=[min(x['res'] for x in rows),max(x['res'] for x in rows)])
    for k,l in itertools.combinations(sets,2):
        pairs=list(itertools.product(d[k],d[l]))
        out=dict(pairs=len(pairs),same_species=sum(a['tax']==b['tax'] for a,b in pairs))
        for j,name in enumerate(['same_primary_identifier','shared_depositor_name']):
            out[name]=sum(bool(source[a['id']][j]&source[b['id']][j]) for a,b in pairs)
        result[k+'_'+l]=out
    print(json.dumps(result));new(root/'background-lock.json',canon(sign(dict(at=stamp(),cohort=digest(root/'freeze.json'),summary=result))))
if __name__=='__main__':profile()
