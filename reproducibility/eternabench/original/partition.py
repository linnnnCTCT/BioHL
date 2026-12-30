"""Local materialization. No plaintext data products are distributed by this step."""
import json
from custody import P,O,h,put
m=json.loads((P/'membership.json').read_bytes())
audit=json.loads((O/'allocation.json').read_bytes())
assert h((P/'membership.json').read_bytes())==audit['membership_sha256']
assert h((P/'checked.json').read_bytes())=='ee1b37ec9acfeaeec0f63077d4acaf56d76805f8d6041b857ad2af8a2beead38'
a={x['k']:x for x in json.loads((P/'checked.json').read_bytes())}
result={}
for s,keys in m.items():
    assert all(a[k]['split']==s for k in keys)
    selected=[{z:a[k][z] for z in ['k','i','r','shape','pos','seq','y','err','split','eternafold_B','vienna_2']} for k in keys]
    result[s]={}
    result[s]['records']=put(P/(s+'_measurements.json'),selected)
    result[s]['inputs']=put(P/(s+'_inputs.json'),[x['seq'] for x in selected])
put(O/'data_commitments.json',result)
