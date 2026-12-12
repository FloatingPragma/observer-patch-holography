"""Use the catalogue's two-parameter field test on the actual charged lead."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
import subprocess

from . import listeners


def fit(s, t, d):
    det = s[0]*t[1]-s[1]*t[0]
    if not det:
        raise ValueError("Insufficient independent readings")
    return (d[0]*t[1]-d[1]*t[0])/det, (s[0]*d[1]-s[1]*d[0])/det


def run(collider, archive):
    base = collider.resolve() / 'docs/LSS'
    _, payload = listeners.geometry(listeners.native(archive, base))
    chart = payload['chart']
    edges = list(zip(chart['left'], chart['right'], strict=True))
    result = json.loads(subprocess.check_output(
        ['node', listeners.HERE/'listeners.mjs', base, '--rest'],
        input=json.dumps(payload).encode()))
    for arm in result['arms'].values():
        t = [sum(((l == f)-(r == f))*v for (l,r),v in zip(edges,arm['writes']))
             for f in range(chart['faces'])]
        # Outside faces cannot see a write at opening. Each written edge is interior.
        assert min(min(e) for e in edges[:3]) >= 0
        density = [F(6*x,k) for x,k in zip(t,chart['corners'],strict=True)] + [F(0)]
        assert [t[f] for f in arm['sides']] == list(map(F,arm['before']))
        s = [sum(((l == f)-(r == f))*(density[l]-density[r]) for l,r in edges)
             for f in arm['sides']]
        arm['spatial'] = list(map(str,s))
        arm['temporal'] = [str(F(x)-F(y)) for x,y in zip(arm['before'],arm['after'],strict=True)]
    first = result['arms']['one']
    a, mu = fit(*(list(map(F,first[k])) for k in ('spatial','before','temporal')))
    for arm in result['arms'].values():
        assert [a*F(s)+mu*F(t) for s,t in zip(arm['spatial'],arm['before'],strict=True)] == list(map(F,arm['temporal']))
    return dict(release=listeners.RELEASE, run=listeners.RUN, manifest=listeners.MANIFEST,
                lead=79044661257994, pair=[1553752667,1553752665], **result,
                coefficient=str(a), common_field_term=str(mu), matter_rest_energy=None)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('collider',type=Path)
    parser.add_argument('--archive',type=Path,default=listeners.ARCHIVE)
    parser.add_argument('--write',action='store_true')
    opt = parser.parse_args()
    result = run(opt.collider,opt.archive)
    path = listeners.HERE/'rest.json'
    if opt.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    assert result == json.loads(path.read_text())
    print(result['coefficient'],result['common_field_term'],result['matter_rest_energy'])
