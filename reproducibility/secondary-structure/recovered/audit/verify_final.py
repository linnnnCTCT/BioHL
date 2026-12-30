"""Offline verification of aggregate signatures, scope, exposure and arithmetic. Python 3 + cryptography."""
from pathlib import Path
from base64 import b64decode
import json,hashlib,math
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
ROOT=Path(__file__).resolve().parent
PK='22d5aa37b2ee30b21c8ca4f486eb4878c5e82bf6c8e0c1d290390d20a6da911c'
PUB=Ed25519PublicKey.from_public_bytes(bytes.fromhex(PK))
SIZES={'test':(28,18,7942),'panel':(9,9,2330),'dev':(22,12,6169)}
BASE=('all_C','aa_only','info17','ridge17','cnn3')
def must(v):
    if not v:raise ValueError('Invalid archive or inconsistent aggregate')
def same(a,b,eps=0.000000501):
    must(math.isfinite(a) and abs(a-b)<=eps)
def digest(path):
    return hashlib.sha256((ROOT/path).read_bytes()).hexdigest()
def check(name):
    env=json.loads((ROOT/name).read_bytes())
    must(set(env)=={'public','sig','body'} and env['public']==PK)
    raw=(json.dumps(env['body'],ensure_ascii=True,sort_keys=True,separators=(',',':'))+'\n').encode()
    PUB.verify(b64decode(env['sig'],validate=True),raw)
    return env['body']
def cell(s):
    must(s['chains']==s['valid'] and 3<=s['groups']<=s['chains'])
    m=s['confusion_HEC_by_HEC_invalid']
    must(len(m)==3 and all(len(r)==4 and r[3]==0 and all(type(c) is int and c>=0 for c in r) for r in m))
    n=sum(map(sum,m))
    must(n==s['n'] and n>0)
    same(s['residue_q3'],sum(m[i][i] for i in range(3))/n)
    parts=[]
    for i in range(3):
        den=sum(m[i])+sum(r[i] for r in m)
        parts.append(2*m[i][i]/den if den else 0.)
        same(s['class_f1'][i],parts[-1])
        must(0<=abs(s['bias_HEC'][i])<=s['mae_HEC'][i]+1e-6<=1.000001)
    same(s['residue_f1'],sum(parts)/3)
    same(sum(s['bias_HEC']),0,0.0000016)
    return list(map(sum,m))
def verify_results(doc):
    sc=doc['scores']
    must(set(sc)=={'D','E0','E1',*BASE} and doc['e1_stage']==15)
    ref={}
    for method,groups in sc.items():
        must(set(groups)==({'panel'} if method=='D' else set(SIZES)))
        for scope,x in groups.items():
            must((x['chains'],x['groups'],x['n'])==SIZES[scope])
            truth=cell(x)
            must(truth==ref.setdefault(scope,truth))
            if scope!='test':
                must('strata' not in x)
                continue
            ss=x['strata']
            must(set(ss)=={'background_focal','background_other','structure_A','structure_B','structure_M','length_S','length_M','length_L'})
            for k,s in ss.items():
                v=cell(s)
                must(ref.setdefault(k,v)==v and 'strata' not in s)
            for axis in ('length','structure','background'):
                cells=[s for k,s in ss.items() if k.startswith(axis+'_')]
                must(sum(s['chains'] for s in cells)==x['chains'])
                for i in range(3):
                    for j in range(4):
                        must(sum(s['confusion_HEC_by_HEC_invalid'][i][j] for s in cells)==x['confusion_HEC_by_HEC_invalid'][i][j])
                for k in ('protein_q3','protein_f1','protein_context_gain'):
                    same(sum(s[k]*s['chains'] for s in cells)/x['chains'],x[k],0.0000011)
    pairs=doc['comparisons']
    want=[('D','E0'),('D','E1'),('E1','E0')]+[(m,b) for m in ('D','E0','E1') for b in BASE]
    must(set(pairs)=={a+'-minus-'+b for a,b in want})
    for a,b in want:
        cmp=pairs[a+'-minus-'+b]
        must(set(cmp)==({'panel'} if a=='D' else {'panel','test'}))
        for scope,t in cmp.items():
            must(set(t)=={'protein_q3','protein_f1','protein_context_gain'})
            for k,v in t.items():
                same(v['delta'],sc[a][scope][k]-sc[b][scope][k],0.0000011)
                must(sum(v['group_WTL'])==SIZES[scope][1] and len(v['group_WTL'])==3)
                must(v['ci95'][0]<=v['ci95'][1])
    must([i['round'] for i in doc['dev_checks']]==list(range(1,16)))
    for i in doc['dev_checks']:
        must(i['direction'] in ('strict increase','strict decrease'))
        must(i['supported']==(i['current']>i['prior'] if i['direction']=='strict increase' else i['current']<i['prior']))
def main():
    manifest=check('manifest.json')
    for name,f in manifest['files'].items():
        must(Path(name).name==name and digest(name)==f['sha256'] and (ROOT/name).stat().st_size==f['bytes'])
    release=check('release.json')
    must(digest('release.json')=='2e332920e0cbd35670bab928cc3a924cccd97c281f14b833496cad2e807d7e1d')
    for k in ['PREREG.md','score.py','gold-lock.json','cross-lock.json','baseline-lock.json']:
        must(release['files'][k]['sha256']==digest(k))
    g,c,b=[check(q+'-lock.json') for q in ['gold','cross','baseline']]
    must(g['source']==release['files']['freeze.json']['sha256'] and c['previous']==digest('gold-lock.json') and b['source']==digest('cross-lock.json'))
    must(b['test_accessed_for_fit']==b['dev_accessed_for_fit']==b['external_weights']==0)
    m,stop,sel,attempt,pred,out=[check(f) for f in ('M15.json','stop.json','selection.json','attempt.json','forecasts-commitment.json','HL-Q3-V14-aggregate.json')]
    must(sel['milestone']==digest('M15.json')=='1d701ae4700fa2b3687f0e0e54a01e5ab9ccec23faf6706bcb87f7aee581cd62')
    must(sel['stop_record']==digest('stop.json') and sel['cohort']==m['cohort']==g['source'] and sel['baseline']==digest('baseline-lock.json'))
    must(sel['scoring']==digest('score.py') and sel['release']==digest('release.json') and sel['gold_lock']==digest('gold-lock.json'))
    must(stop['rules']['preregistration']==digest('PREREG.md') and stop['rules']['handoff']==release['files']['handoff.md']['sha256'])
    must(stop['rules']['selection']==release['source_commitments']['finish.py'])
    must(sel['reason']==stop['reason']=='failure' and sel['coordinator_stop'] and sel['D'] and sel['E0'])
    must(m['latest_completed_milestone']==sel['E1']==out['e1_stage']==15 and stop['attempted_stage']==16 and stop['c16']['receipt']=='unconfirmed')
    must(m['test_calls']==m['test_label_bytes']==0 and m['independently_verified_view_count'] is None)
    must(m['delivered_cases']==stop['confirmed_1_to_15']['available']['examples']==120)
    must(m['delivered_context_residues']==stop['confirmed_1_to_15']['available']['context_residues']==2025)
    must([s['stage'] for s in m['completed']]==[0,1,3,6,10,15])
    for tag,mile in [('E0',m['completed'][0]),('E1',m['completed'][-1])]:
        v=sel['versions'][tag]
        must(v['source']==mile['sealed_source'] and v['admission']==mile['admission'] and v['dev_receipt']==mile['result'])
        for k in ('protein_q3','protein_f1'):must(out['scores'][tag]['dev'][k]==mile[k])
    must(attempt['locked']==out['selection']==pred['selection']==digest('selection.json') and not attempt['retry_allowed'])
    must(out['attempt']==digest('attempt.json') and out['forecast_lock']==digest('forecasts-commitment.json'))
    must(sel['direct_at']<m['at']<=stop['at']<=sel['at']<=attempt['at']<=pred['at']<=out['completed'])
    verify_results(out)
    print('PASS. Signed file chain, M15 stop, paired population counts, confusion tables and aggregate identities.')
    print('Raw observations and individual outputs are private. This check cannot independently replay the blind evaluation.')
if __name__=='__main__':main()
