"""Upper bound on distinguishing correlated from independent doublet reports."""
from collections import Counter
import json
from flint import ctx,arb,arb_mat
import numpy as np

from .law import BOOKINGS,HERE
from .polarity_region import Region


def bound(law):
    # Maximal allowed mean length in every channel. All smaller heights
    # result by a contraction plus fresh noise, so this suffices uniformly.
    with ctx.workprec(128):
        size = sum(law.values())
        shape = []
        gram = []
        factor = arb(0)
        mass = []
        for i in range(3):
            column = Counter()
            for n,w in law.items():
                column[n[i]] += w
            mass.append(column)
            shape.append(sorted(column))
            c = [arb(2)*(arb(n)/6).cos() for n in shape[-1]]
            s = [arb(2)*(arb(n)/6).sin() for n in shape[-1]]
            def centre(v):
                return sum(q*column[n] for q,n in zip(v,shape[-1],strict=True))/size
            x,y = centre(c),centre(s)
            factor += (4-x*x-y*y)/6
            v = [(a-x,b-y) for a,b in zip(c,s,strict=True)]
            gram.append(arb_mat([[((a*d+b*e)/3).exp() for d,e in v] for a,b in v]))
        # Signed coefficients on the full product support. Apply one Gram
        # matrix at a time. Independence gives exact zeros before rounding.
        delta = np.empty(tuple(map(len,shape)),dtype=object)
        for ids in np.ndindex(delta.shape):
            x,y,z = n = tuple(a[j] for a,j in zip(shape,ids,strict=True))
            delta[ids] = law.get(n,0)*size**2-mass[0][x]*mass[1][y]*mass[2][z]
        if not delta.any():
            return arb(0)
        applied = delta
        for axis,M in enumerate(gram):
            a = np.moveaxis(applied,axis,0)
            prod = M*arb_mat(a.reshape(len(a),-1).tolist())
            applied = np.moveaxis(np.array(prod.tolist(),dtype=object).reshape(a.shape),0,axis)
        result = factor.exp()*sum((delta*applied).flat)/size**6
        if not result>0:
            raise ArithmeticError(result)
        return result


def run():
    totals = {'L1':arb(0),'L2':arb(0)}
    output = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        R = Region(key)
        rows = []
        for h in range(R.d.mesh.n):
            if R.admission(h):
                t = R.row(h,True)['table']
                value = bound({tuple(n):w for *n,w in t})
                totals[key[:2]] += value
                if value>0:
                    rows.append([h,value.str(12)])
        output[key] = rows
    output['sum'] = {k:v.str(12) for k,v in totals.items()}
    print(output['sum'])
    return output


if __name__=='__main__':
    (HERE/'polarity_resolution.json').write_text(json.dumps(run(),indent=2)+'\n')
