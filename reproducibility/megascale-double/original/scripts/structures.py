"""Download archived experimental mmCIFs for provenance. Only relevant reference accession numbers."""
import duckdb as d,requests,concurrent.futures,gzip
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import io,json,pathlib
def refs():
 return [a[0] for a in d.sql("""select distinct left(WT_name,4) x from 'raw/dataset3_train-*.parquet' where length(wt_name)=8 and contains(mut_type,':') order by x""").fetchall()]
def load(i):
 p=pathlib.Path('raw/cif')/(i+'.cif.gz')
 if not p.exists():
  r=requests.get('https://files.rcsb.org/download/'+i+'.cif.gz',timeout=35)
  r.raise_for_status()
  assert gzip.decompress(r.content).startswith(b'data_')
  p.write_bytes(r.content)
 with gzip.open(p,'rt') as f:return MMCIF2Dict(f)
def meta(i):
 try:
  entry=load(i)
  def fields(*names):return ' | '.join(dict.fromkeys(x.replace('\n',' ') for n in names for x in entry.get('_'+n,[]) if x not in ['?','.']))
  return [i,fields('entity_src_gen.pdbx_gene_src_scientific_name','entity_src_nat.pdbx_organism_scientific','pdbx_entity_src_syn.organism_scientific'),fields('entity.pdbx_description'),fields('struct.title'),fields('struct_keywords.pdbx_keywords'),fields('struct_ref.pdbx_db_accession'),fields('exptl.method')]
 except Exception as e:print(i,type(e).__name__,str(e)[:95],flush=True);return [i,'NA']
if __name__=='__main__':
 pathlib.Path('raw/cif').mkdir(exist_ok=True)
 with concurrent.futures.ThreadPoolExecutor(5) as ex,open('work/meta.tsv','w') as f:
  for row in ex.map(meta,refs()):
   print(*row,sep='\t',file=f,flush=True)
