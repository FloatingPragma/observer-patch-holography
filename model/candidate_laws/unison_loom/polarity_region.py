"""Exact counting through the next receipt, conditional on calibrated preparation."""
from collections import Counter,defaultdict
from fractions import Fraction
import json
import numpy as np
from flint import arb,ctx

from . import polarity as p, phase_copies
from .phase_records import HERE,read
from .law import BOOKINGS, sphere
from .balance import endpoints


class Region:
    def __init__(self,key):
        d = read(key)
        info = p.packet(key)[0]
        self.configure(d,info)

    @classmethod
    def from_tuples(cls,d,info,raw):
        obj = cls.__new__(cls)
        obj.configure(d,info,raw)
        return obj

    def configure(self,d,info,raw=None):
        self.d,self.info = d,info
        self.faces = np.array(self.info['faces'])
        self.near = phase_copies.holders(d.mesh)[1]
        self.overlaps = phase_copies.overlaps(d.mesh)
        if raw is None:
            codes = sphere._codes(info).reshape(d.mesh.n,-1,3)
            self.words = {k+1:codes[:,k] for k in range(codes.shape[1])}
        else:
            # The first-receipt comparison supplies only the second
            # contact panel. Never reopen the complete journal here.
            self.words = {2:raw}
        self.select(2)

    def select(self, launch):
        """One-based active label, retaining a following opening for the comparison."""
        d = self.d
        if not 2 <= launch < len(d.stock) or launch not in self.words:
            raise ValueError('need the preparation and the next opening')
        self.index = t = launch-1
        zeros,twos = phase_copies.safe(d.stock[t],self.overlaps)
        total = d.stock[t].sum()-d.mesh.n
        self.need = ([] if total<0 or len(zeros) else [0])+([] if total>0 or len(twos) else [2])
        # Decode each contact directly from its own tuple. Either endpoint
        # suffices. No sign or gain from an unrevealed contact is needed.
        slots,side = endpoints(self.info)
        raw = self.words[launch].astype(int)
        own,peer = raw//27,raw//9%3
        self.before = np.empty((len(d.C),2),int)
        for s in (1,-1):
            at = side==s
            a,b = (own,peer) if s==1 else (peer,own)
            pair = np.column_stack((a[at],b[at]))
            if s==1:
                self.before[slots[at]] = pair
            else:
                np.testing.assert_array_equal(self.before[slots[at]],pair)

    def admission(self,h):
        local = self.d.stock[self.index+1,self.near[h]]
        return all(val in local for val in self.need)

    def count(self,h,*,include_second_shell=False):
        order_count,order,law = self.possible(h,include_second_shell=include_second_shell)
        actual = tuple(self.d.gains[self.index,order].astype(int))
        if not law[actual]:
            raise ValueError('missing actual gains')
        return order_count,order,law

    def possible(self,h,*,include_second_shell=False):
        """Only signs on the backward cone affect the query or its evidence."""
        if not self.admission(h):
            raise ValueError('cannot discard global flag')
        d,m = self.d,self.d.mesh
        exposed = self.near[h,m.pair].any(1)
        C = d.C[:,self.faces[h]].astype(int)
        on = C.any(1)
        if include_second_shell:
            # Keep all three slots of every origin delivered at distance two.
            # Selection depends on the receiver graph alone.
            two = self.near[h]@self.near
            on |= two[m.pair].any(1)
        selected = exposed|on
        touched = np.zeros(m.n,bool)
        for ids in m.visits[::-1]:
            i,j = m.pair[ids].T
            selected[ids] |= touched[i]|touched[j]
            touched[i] = touched[j] = selected[ids]
        remaining = np.bincount(m.pair[selected].ravel(),minlength=m.n)
        states = {(d.stock[self.index].astype(np.uint8).tobytes(),()):1}
        order = []
        for ids in m.visits:
            for e in ids[selected[ids]]:
                i,j = m.pair[e]
                remaining[i] -= 1
                remaining[j] -= 1
                if on[e]:
                    order.append(int(e))
                if exposed[e]:
                    expected = tuple(self.before[e])
                    coin = int(d.offers[self.index,e])
                new = defaultdict(int)
                for (buf,v),count in states.items():
                    a,b = buf[i],buf[j]
                    if exposed[e] and (a,b)!=expected:
                        continue
                    extra = (a+b)%2
                    choices = (coin,) if exposed[e] else ((0,1) if extra else (0,))
                    weight = 2 if not exposed[e] and not extra else 1
                    temp = bytearray(buf)
                    for s in choices:
                        x = (a+b+s)//2
                        temp[i] = x if remaining[i] else 0
                        temp[j] = a+b-x if remaining[j] else 0
                        new[bytes(temp),v+(x-a,) if on[e] else v] += count*weight
                states = new
        law = Counter()
        for (_,v),cnt in states.items():
            law[v] += cnt
        two = self.near[h]@self.near
        if not two[m.pair[order]].any(1).all():
            raise ValueError('second delivery incomplete')
        return int((selected&~exposed).sum()),order,law

    def row(self,h,detail=False):
        K,order,law = self.count(h)
        C = self.d.C[order][:,self.faces[h]].astype(int)
        points = np.array(list(law),int)
        N = sum(law.values())
        dist = Counter()
        for n,count in zip(points@C,law.values(),strict=True):
            dist[tuple(map(int,n))] += count
        # Conditional kinetic spread of the incident seam generators.
        sums = [sum(w*int(x) for w,x in zip(law.values(),col,strict=True)) for col in points.T]
        norm = sum(w*sum(int(v)**2 for v in x) for w,x in zip(law.values(),points,strict=True))
        energy = Fraction(norm*N-sum(x*x for x in sums),12*N*N)
        actual = tuple(map(int,self.d.gains[self.index,order]@C))
        report = dict(home=h,words=K,count=N,states=len(dist),energy=str(energy),
                      sign=signs(dist),mass=dist[actual]/N)
        if detail:
            report.update(faces=self.faces[h].tolist(),actual=list(actual),edges=order,
                          table=[[*n,w] for n,w in sorted(dist.items())],geometry=geometry(dist))
        return report


def marginals(law):
    for i,j in [(0,1),(1,2),(2,0)]:
        a,b,ab = Counter(),Counter(),Counter()
        for n,w in law.items():
            a[n[i]] += w
            b[n[j]] += w
            ab[n[i],n[j]] += w
        N = sum(a.values())
        product = all(ab[u,v]*N==x*y for u,x in a.items() for v,y in b.items())
        yield a,b,ab,product


def sectional(a,b,ab,product):
    # Coordinates are standardized mean amplitudes before the phase shift.
    if product:
        return arb(0)
    N = sum(a.values())
    def rotor(j):
        t = arb(j)/6
        return t.cos(),t.sin()
    v = {j:rotor(j) for j in a.keys()|b.keys()}
    def avg(x):
        return [sum(w*v[n][k] for n,w in x.items())/N for k in range(2)]
    u,w = avg(a),avg(b)
    out = arb(0)
    for i in range(2):
        for j in range(2):
            m = sum(weight*v[l][i]*v[r][j] for (l,r),weight in ab.items())/N
            out += m*(u[i]*w[j]-m)
    return out/(sum(q*q for q in u)*sum(q*q for q in w))


def classify(x):
    if x>0:
        return 1
    if x<0:
        return -1
    if x==0:
        return 0
    raise ArithmeticError('unresolved sign')


def geometry(law):
    with ctx.workprec(160):
        k = [sectional(*q) for q in marginals(law)]
        g = sum(k)
        return dict(sectional=[x.str(15) for x in k],sum=g.str(15),sign=classify(g),value=float(g.mid()))


def signs(law):
    return geometry(law)['sign']


def run():
    result = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        R = Region(key)
        rows = [R.row(h) for h in range(R.d.mesh.n) if R.admission(h)]
        counts = Counter(v['sign'] for v in rows)
        picks = {0} if R.admission(0) else set()
        if key=='L1-9092':
            picks.add(31)
        for sign in [-1,1]:
            choices = [v['home'] for v in rows if v['sign']==sign]
            if choices:
                picks.add(min(choices))
        result[key] = dict(total=R.d.mesh.n,unclassified=R.d.mesh.n-len(rows),
                           counts={str(i):counts[i] for i in [-1,0,1]},
                           active_flat=sum(v['sign']==0 and v['energy']!='0' for v in rows),
                           entries=[[v['home'],v['words'],v['count'],v['states'],v['energy'],v['sign']]
                                    for v in rows],examples=[R.row(h,True) for h in sorted(picks)])
        print(key,len(rows),counts,result[key]['active_flat'],
              [(i['home'],i['geometry']['value']) for i in result[key]['examples']],flush=True)
    return result


if __name__=='__main__':
    doc = run()
    (HERE/'polarity_region.json').write_text(json.dumps(doc,separators=(',',':')).replace('],[','],\n[')+'\n')
