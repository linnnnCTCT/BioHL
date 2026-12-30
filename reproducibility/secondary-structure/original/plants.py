"""Extra green-plant reference accessions from the same frozen release."""
from metadata import *
import httpx
# Exact source-only matches.
SPEC={
'3702':('UP000006548','arabidopsis thaliana'),
'4577':('UP000007305','zea mays'),
'3055':('UP000006906','chlamydomonas reinhardtii'),
'3847':('UP000008827','glycine max'),
'39947':('UP000059680','oryza sativa japonica group','oryza sativa subsp. japonica'),
'3562':('UP000813463','spinacia oleracea'),
'3880':('UP000002051','medicago truncatula'),
'3888':('UP001058974','pisum sativum'),
'4081':('UP000004994','solanum lycopersicum'),
'4113':('UP000011115','solanum tuberosum'),
'3694':('UP000006729','populus trichocarpa'),
'29760':('UP000009183','vitis vinifera')
}
def reference(t):
    return meta/('ara.fa.gz' if t=='3702' else t+'.fa.gz')
if __name__=='__main__':
    import os
    os.umask(0o077)
    for t,(up,*names) in SPEC.items():
        f=reference(t)
        if f.exists():continue
        r=httpx.get(f'https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/{up}/{up}_{t}.fasta.gz',timeout=160)
        print(t,r.status_code,len(r.content),flush=True)
        if r.status_code==404:continue
        r.raise_for_status()
        assert gzip.decompress(r.content).startswith(b'>')
        f.write_bytes(r.content)
