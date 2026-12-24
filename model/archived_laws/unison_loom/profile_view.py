"""Build the offline comparison of held angular profiles."""
import argparse
import json
from pathlib import Path
import numpy as np

from .profile_joint import HERE, KEYS, assessment, panels, electric, predict
from .profile_support import matched


def extract():
    train = [read(KEYS[4:6]) for read in [panels,electric]]
    test = [read(KEYS[6:]) for read in [panels,electric]]
    width = json.loads((HERE/'profile_width.json').read_bytes())
    support = json.loads((HERE/'profile_support.json').read_bytes())
    data = dict(angles=np.rad2deg(np.arccos(test[0].cos)).tolist(),
                readings=[p.y.T.tolist() for p in test],
                errors=[np.sqrt(p.cov.diagonal(axis1=1,axis2=2)).T.tolist() for p in test],cases={})
    data['steady_se'] = support['ring']['ball_steady']['held']['se']
    for kind in ['separate','tied']:
        for aperture in ['point','ring']:
            key = kind+'_'+aperture
            group = {}
            for label in ['ball_grow','ball_steady','arc_steady','ball_shrink']:
                if kind=='separate':
                    row = support[aperture][label]
                    _,values = matched(train,row['kind'],row['g'],row['wide'])
                    q = row['held']['q']
                else:
                    row = width[aperture][label]
                    values = predict(train,row)
                    q = row['result']['q']
                if abs(assessment(test,values)['q']-q)>1.e-6:
                    raise ValueError('held score mismatch')
                group[label] = dict(g=row['g'],q=q,curves=[x.T.tolist() for x in values])
            data['cases'][key] = group
    return data


def build():
    raw = json.dumps(extract(),separators=(',',':'),allow_nan=False)
    return (HERE/'profile_template.html').read_text().replace('/*DATA*/',raw)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    Path(parser.parse_args().output).write_text(build())
