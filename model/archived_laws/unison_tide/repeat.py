"""An independent Tide panel. All eight bookings and all writes are scored."""
import argparse
import json
from pathlib import Path
import tempfile

from scipy.special import expit
import numpy as np

from .law import HERE, Tide, settle, verify
from .read import GRID, field, prepare

NEW = [(2,s) for s in range(861251,861259)]


def generate(root):
    for l,s in NEW:
        settle(l,s,True,root,cls=Tide)


def trial(folder,alpha):
    row,inputs,controls,hand,z = prepare(folder)
    row['gains'] = dict(hand=dict(common=sum(hand['tide']-hand['common']),
                                   from_hand=row['hand_grid'][10]-row['hand_grid'][list(GRID).index(alpha)]))
    for meter in ('position','joint'):
        base = field(*inputs,controls['tide'],keep=meter)
        gains = {}
        for pin in ('weighted','matched','free'):
            gains[pin] = float(np.sum(base-field(*inputs,controls['tide'],pin=pin,keep=meter)))
        for key,d in [('common',controls['common']),('from_hand',expit(-alpha*z))]:
            gains[key] = float(np.sum(base-field(*inputs,d,keep=meter)))
        row['gains'][meter] = gains
    print(folder.name,row['gains']['position'],flush=True)
    return row


def run(root):
    alpha = json.loads((HERE/'scores.json').read_bytes())['hand_calibration']
    trials = [trial(root/f'L{l}-{s}',alpha) for l,s in NEW]
    longest = max(trials,key=lambda t:t['writes'])['key']
    result = {k:sum(t[k] for t in trials) for k in ('writes','strict','signs')}
    result['longest'] = longest
    for meter,models in trials[0]['gains'].items():
        result[meter] = {}
        for name in models:
            values = {t['key']:t['gains'][meter][name] for t in trials}
            result[meter][name] = dict(total=sum(values.values()),wins=sum(int(x>0) for x in values.values()),
                                        shorter=sum(x for k,x in values.items() if k!=longest))
    return dict(hand_calibration=alpha,trials=trials,summary=result)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate',action='store_true')
    parser.add_argument('--regenerate',action='store_true')
    parser.add_argument('--score',action='store_true')
    args = parser.parse_args()
    root = HERE/'repeat'
    manifest = HERE/'repeat_manifest.json'
    if args.generate:
        generate(root)
        manifest.write_text(json.dumps(verify(root,NEW),indent=2)+'\n')
    if verify(root,NEW)!=json.loads(manifest.read_bytes()):
        raise ValueError('different archive')
    if args.regenerate:
        with tempfile.TemporaryDirectory() as tmp:
            generate(Path(tmp))
            if verify(Path(tmp),NEW)!=json.loads(manifest.read_bytes()):
                raise ValueError('different regeneration')
    if args.score:
        result = run(root)
        HERE.joinpath('repeat.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        print(result['summary'])
