"""One-way, custodian-only serialization of the TRAIN view."""
from gold import *
if __name__=='__main__':
    os.umask(0o077)
    tr=checked()['train'];ys=load_gold()
    rows=[{k:x[k] for k in ['id','seq','L','count']} for x in tr]
    packet=sign(dict(cohort=digest(root/'freeze.json'),gold=digest(root/'gold-lock.json'),inputs=rows,targets={x['id']:ys[x['id']] for x in tr}))
    new(root/'train-only.json',canon(packet))
