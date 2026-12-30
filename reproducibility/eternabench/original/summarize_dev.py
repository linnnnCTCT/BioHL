"""Sealed baseline validation on DEV. No test records or live author code."""
import json
from custody import O,P,h,put
from metrics import load_rows,aggregate
def run():
    dev=load_rows('dev')
    pred=json.loads((P/'baseline_dev.json').read_bytes())
    result={name:aggregate(dev,b)[0] for name,b in pred.items()}
    put(P/'baseline_dev_scores.json',result)
    put(O/'dev_reference_commitment.json',dict(scores_sha256=h((P/'baseline_dev_scores.json').read_bytes()),
        dev_predictions_sha256=h((P/'baseline_dev.json').read_bytes()),methods=sorted(result),dev_only=True))
    assert len(set((rec['observations'],rec['contrasts']) for rec in result.values()))==1
    print('Reference check DEV',len(result),'aggregates committed. No TEST.')
if __name__=='__main__':run()
