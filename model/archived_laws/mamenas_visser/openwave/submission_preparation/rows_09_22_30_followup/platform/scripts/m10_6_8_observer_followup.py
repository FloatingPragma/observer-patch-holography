"""Pure-Python historical M10.6–8 workbench: donor recoil, centre twist, first notice."""
import cmath
from collections import deque
from itertools import product
import json
import math

GOLD = (1 + math.sqrt(5)) / 2
PORTS = ((0,1,GOLD),(1,GOLD,0),(-1,-GOLD,0),(0,-1,-GOLD),(1,-GOLD,0),(GOLD,0,1),
         (-GOLD,0,-1),(-1,GOLD,0),(0,1,-GOLD),(GOLD,0,-1),(-GOLD,0,1),(0,-1,GOLD))
SEAMS = [(a,b) for a in range(12) for b in range(a)
         if abs(sum((x-y)**2 for x,y in zip(PORTS[a],PORTS[b]))-4) < 1e-12]


def axis(a, b):
    u,v = PORTS[a], PORTS[b]
    cross = [u[(j+1)%3]*v[(j+2)%3]-u[(j+2)%3]*v[(j+1)%3] for j in range(3)]
    return [math.sqrt(2)*(x+y)/4+z/4 for x,y,z in zip(u,v,cross)]


def norm2(v):
    return sum(abs(x)**2 for x in v)


def pair_amplitude(donor, collector, sign, output, gap):
    # Positive SWAP books zero. At negative sign, the common turn phases on a
    # pair of seam eigenlevels add. This is <out|(W ⊗ W)(I+sign*S)/2|in>.
    turn = 1 if sign==1 else cmath.exp(-1j*gap*(donor+collector))
    return turn*(int(output==(donor,collector))+sign*int(output==(collector,donor)))/2


def recoil(n, gap):
    origin = [cmath.exp(2j*math.pi*j/n)/math.sqrt(n) for j in range(n)]
    born_hot = born_cold = cold_excited = selected = dephased = 0.
    for signs in product((1,-1),repeat=n):
        hot = []
        for j,s in enumerate(signs):
            rest = math.prod(pair_amplitude(2,0,v,(2,0),gap)
                             for k,v in enumerate(signs) if k!=j)
            transfer = pair_amplitude(1,0,s,(0,1),gap)
            amp = origin[j]*rest*transfer
            born_hot += abs(amp)**2
            cold = origin[j]*rest*pair_amplitude(0,0,s,(0,0),gap)
            born_cold += abs(cold)**2
            cold_excited += abs(origin[j]*rest*pair_amplitude(0,0,s,(0,1),gap))**2
            # Registered donor phase convention from the independently calibrated gap.
            hot.append(amp*(1 if s==1 else -cmath.exp(-1j*gap)))
        # N joint Fourier returns share every modulo-N momentum sum.
        for k in range(n):
            kernel = [cmath.exp(-2j*math.pi*k*j/n)/n for j in range(n)]
            p = n*abs(sum(a*b for a,b in zip(kernel,hot)))**2
            if k==1:
                selected += p
                dephased += n*sum(abs(a*b)**2 for a,b in zip(kernel,hot))
    assert abs(born_hot-2**-n)<1e-12 and abs(born_cold-2**(1-n))<1e-12 and cold_excited==0
    assert abs(selected/born_hot-1)<1e-11 and abs(dephased/born_hot-1/n)<1e-11
    return {"hot_donor_gate_per_start":round(born_hot,9),
            "cold_donor_gate_per_start":round(born_cold,9),
            "cold_excited_collector_per_start":round(cold_excited,9),
            "sum_one_given_hot_gate":round(selected/born_hot,9),
            "sum_one_after_address_read":round(dephased/born_hot,9)}


def twisted(vector, sign, z):
    # The basis is the two sharp occupancy locations (mark,blank), (blank,mark).
    x,y = vector
    return [(x+sign*z*y)/2,(y+sign*z.conjugate()*x)/2]


def twist():
    w = cmath.exp(2j*math.pi/3)
    records = []
    for k in (0,1,-1):
        z = w**k
        sharp = [[round(abs(a)**2,12) for a in twisted((1,0),sign,z)]
                 for sign in (1,-1)]
        cal = []
        for b in (1,1j):
            probe = [x/math.sqrt(2) for x in (1,b)]
            cal.append(round(norm2(twisted(probe,1,z)),9))
        incoherent = sum(norm2(twisted(ray,1,z))/2 for ray in ((0,1),(1,0)))
        records.append({"turns":k,"sharp_sign_location_table":sharp,"coherent_XY_plus":cal,
                        "dephased_location_plus":round(incoherent,12)})
    assert all(s["sharp_sign_location_table"]==records[0]["sharp_sign_location_table"]
               and s["dephased_location_plus"]==.5 for s in records)
    assert abs(records[1]["coherent_XY_plus"][1]-records[2]["coherent_XY_plus"][1])>.85
    return records


def front(gap, enabled=True):
    # Every ordered edge has probability 1/(2M). Before first arrival a
    # negative ab sign requires the incoming polarization discrepancy / 2.
    adjacency = [[] for p in PORTS]
    for a,b in SEAMS:
        weights = []
        for i,j in ((a,b),(b,a)):
            v = axis(i,j)
            c = math.cos(math.sqrt(norm2(v))*math.pi/5) if enabled else 1.
            projection = c+(1-c)*v[0]**2/norm2(v)
            weights.append(1-projection**2)
        w = sum(weights)/(4*len(SEAMS))
        adjacency[a].append((b,w)); adjacency[b].append((a,w))
    source = axis(0,1)
    emitted = sum(abs(pair_amplitude(1,0,s,(0,1),gap))**2 for s in (1,-1))
    weights = {1:emitted*(1-source[0]**2/norm2(source))}
    queue = deque([1]); distance = {1:0}
    while queue:
        a = queue.popleft()
        for b,w in adjacency[a]:
            if b not in distance:
                distance[b]=distance[a]+1; weights[b]=0.; queue.append(b)
            if distance[b]==distance[a]+1:
                weights[b]+=weights[a]*w
    return [round(weights[min(p for p,d in distance.items() if d==t)],13) for t in (1,2,3)]


def main():
    gap = math.pi*math.sqrt(norm2(axis(0,1)))/5
    arrived = front(gap); idle = front(gap,False)
    assert len(SEAMS)==30 and 1.42e-6<arrived[-1]<1.44e-6 and idle==[0,0,0]
    print(json.dumps({"native_seam_gap":round(gap,9),
                      "09_two_registered_rings":{str(n):recoil(n,gap) for n in (5,8)},
                      "22_twist":twist(),"30_earliest_polarization_per_original":arrived,
                      "30_idle_product_control":idle},indent=2))


if __name__=="__main__":
    main()
