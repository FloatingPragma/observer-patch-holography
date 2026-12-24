"""Convert electric signal bounds into conditional optical expansion predictions."""
from math import expm1, sqrt
import json

from scipy.integrate import quad
from scipy.stats import norm

from . import boundary, incoming
from .clock import HERE


def scales(rate):
    """Unit derivative of advanced label in affine units at each start."""
    if rate<=0:
        raise ValueError('positive rate required for a finite horizon')
    length = -expm1(-rate)/rate
    return dict(affine_span=length, minimum=rate**2/length,
                smooth=rate**2*quad(lambda s:(1+expm1(rate*s))*(30*s*s*(1-s)**2)**2,0.,1.)[0])


def response(row,z,coefficients):
    a = row['raw']
    power = max(0.,a['projection']-z*sqrt(a['variance']))**2/a['norm2']
    return dict(writes=row['n']//8, lower_power=power,
                lower_drop_per_coupling={name:{k:p[k]*power for k in ['minimum','smooth']}
                                         for name,p in coefficients.items()})


def report():
    raw = incoming.report()
    scales_by_clock = {name:scales(rate) for name,rate in boundary.CURVATURE.items() if rate>0}
    keys = [k for k in raw['signal'] if '-' in k]
    # All individual histories plus one pooled statement share the 5% budget.
    z = float(norm.isf(.05/(len(keys)+1)))
    return dict(z=z,coefficients=scales_by_clock,
                measurements={k:response(raw['signal'][k],z,scales_by_clock) for k in ['all',*keys]},
                cancellation=response(raw['cancel']['all'],z,scales_by_clock))


if __name__=='__main__':
    out = report()
    (HERE/'focusing.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out['z'],out['coefficients'])
    for key,d in out['measurements'].items():
        print(key,d['writes'],d['lower_power'],d['lower_drop_per_coupling']['hand'])
    print('cancellation',out['cancellation'])
