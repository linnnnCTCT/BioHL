"""A11. Local summaries from the two supplied observations only."""
from collections import Counter


def run(s,p,lo,hi,same):
    l,r=p,p+1
    while l>lo and same(s[l-1],s[p]):
        l-=1
    while r<hi and same(s[r],s[p]):
        r+=1
    return r-l


def stats(s,p,lo,hi):
    purine=lambda a,b:(a in 'AG')==(b in 'AG')
    x=dict(same=run(s,p,max(lo,p-10),min(hi,p+11),lambda a,b:a==b),
           class_run=run(s,p,max(lo,p-10),min(hi,p+11),purine))
    for label,chars in (("gc","GC"),("purine","AG")):
        bg=sum(s[j] in chars for j in range(lo,hi))/(hi-lo)
        for k in (4,10):
            a,b=max(lo,p-k),min(hi,p+k+1)
            local=sum(s[j] in chars for j in range(a,b))/(b-a)
            x[label+str(k)]=local
            x[label+str(k)+"_contrast"]=local-bg
    for k in (4,10):
        a,b=max(lo,p-k),min(hi,p+k+1)
        counts=Counter((s[j],s[j+1]) for j in range(a,b-1))
        x["diversity"+str(k)]=len(counts)/max(1,b-a-1)
        x["repeat"+str(k)]=max(counts.values(),default=0)/max(1,b-a-1)
    return x


def context(row):
    w,o,p,l,r=row
    lo,hi=(0,l) if p<l else ((l,r) if p<r else (r,len(w)))
    before,after=stats(w,p,lo,hi),stats(o,p,lo,hi)
    out={}
    for key in before:
        out['context_before_'+key]=before[key]
        out['context_after_'+key]=after[key]
        out['context_change_'+key]=after[key]-before[key]
    return out
