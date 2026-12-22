"""Native-emitter, pinned-colour, and sector-fringe benchmarks (standard library)."""

import cmath
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
import math
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / "data" / "m10_7_colour_trials.json"
TRIALS = "442b182c4e02c3a3cd62ded0f7e0b8b82b7fdb900b4274c7e4e1bb2cb5414102"
LOCAL = ((0,1),(0,5),(0,7),(0,10),(0,11),(1,5),(1,7),(1,8),(1,9),(2,3),
         (2,4),(2,6),(2,10),(2,11),(3,4),(3,6),(3,8),(3,9),(4,5),(4,9),
         (4,11),(5,9),(5,11),(6,7),(6,8),(6,10),(7,8),(7,10),(8,9),(10,11))
OWNERS = (0, 1, 2, 3, 4, 7, 16, 6)


def dot(a, b):
    return sum(x.conjugate()*y for x,y in zip(a,b))


def normalized(a):
    return [x/math.sqrt(dot(a,a).real) for x in a]


def cross(a, b):
    return [a[(i+1)%3]*b[(i+2)%3] - a[(i+2)%3]*b[(i+1)%3] for i in range(3)]


def clock_rays():
    gold = (1+math.sqrt(5))/2
    u,v = (0,1,gold), (1,gold,0)
    g = [math.sqrt(2)*(a+b)/4 + c/4 for a,b,c in zip(u,v,cross(u,v))]
    gamma = math.pi/5*math.sqrt(dot(g,g).real)
    e = normalized(g)
    r = normalized(cross(e, (1,0,0)))
    l = [-1j*x for x in cross(e,r)]
    f = [(x+y)/math.sqrt(2) for x,y in zip(r,l)]

    def turn(stock, active=True):
        angle = -gamma if active else 0
        return [math.cos(angle)*x + math.sin(angle)*y + (1-math.cos(angle))*z*dot(e,stock)
                for x,y,z in zip(stock,cross(e,stock),e)]

    assert abs(dot(e,f)) < 1e-13 and abs(dot(f,turn(f))-cmath.exp(-1j*gamma)) < 1e-13
    return e, f, r, l, gamma, turn


def receiver_fates(source, blank, read, turn, retained):
    row = []
    for sign in (1,-1):
        a,b = turn(source,sign<0),turn(blank,sign<0)
        joint = []
        for left,right in product(read,repeat=2):
            direct, moved = dot(left,a)*dot(right,b), dot(left,b)*dot(right,a)
            amplitude = (direct+sign*moved)/2 if retained else direct/math.sqrt(2)
            joint.append(abs(amplitude)**2)
        row.append(joint)
    assert abs(sum(map(sum,row))-1) < 2e-13
    return row


def paired_recoil(n, support_on):
    # The relative plate acts on the prepared collector and its support. Read
    # all Fourier outputs at both ends, including a parked-support control.
    q = math.tau/n
    input_pair = [[cmath.exp(1j*q*(x-int(support_on)*y))/n for y in range(n)] for x in range(n)]
    waves = [[cmath.exp(1j*q*k*x)/math.sqrt(n) for x in range(n)] for k in range(n)]
    first = [[dot(waves[k], [row[y] for row in input_pair]) for y in range(n)] for k in range(n)]
    weights = [[abs(dot(v,row))**2 for v in waves] for row in first]
    assert abs(sum(map(sum,weights))-1)<1e-12
    return weights[1][n-1], weights[1][0]


def impulse():
    e,f,r,l,gamma,turn = clock_rays()
    hot = receiver_fates(f,e,[e,f],turn,True)
    cold = receiver_fates(e,e,[e,f],turn,True)
    separate = receiver_fates(f,e,[e,f],turn,False)
    assert all(abs(row[1]-.25)<2e-13 for row in hot)
    assert sum(row[1] for row in cold+separate)<1e-25
    # Rail spin comes from the *same* received f. Measure the actual last
    # positive/negative link after the native coin on both frequency bands.
    spin = [dot(r,f), dot(l,f)]
    rails = (r,l)
    coin = [[dot(a,turn(b)) for b in rails] for a in rails]
    apply = lambda a,x: [sum(v*z for v,z in zip(row,x)) for row in a]
    report = []
    for n in (8,16,32):
        balanced, stalled = paired_recoil(n,True), paired_recoil(n,False)
        assert abs(balanced[0]-1)<1e-12 and abs(stalled[1]-1)<1e-12
        assert abs(balanced[1])+abs(stalled[0])<1e-12
        q = math.tau/n
        mode = [[cmath.exp((-1 if j==0 else 1)*1j*q)*z for z in row] for j,row in enumerate(coin)]
        adjoint = [[mode[j][i].conjugate() for j in range(2)] for i in range(2)]
        eps = math.acos((mode[0][0]+mode[1][1]).real/2)
        signed = [(a-b)/(2j*math.sin(eps)) for a,b in zip(apply(adjoint,spin),apply(mode,spin))]
        bands = []
        for s in (1,-1):
            selected = [(a+s*b)/2 for a,b in zip(spin,signed)]
            weight = dot(selected,selected).real
            right,left = apply(coin,selected)
            v = (abs(right)**2-abs(left)**2)/weight
            bands.append([weight,v])
        mass = abs(math.sin(q))*math.sqrt(1/bands[0][1]**2-1)
        assert abs(mass-math.tan(gamma))<2e-12 and abs(bands[0][1]+bands[1][1])<2e-12
        report.append({"owners":n, "joint_recoil_per_original_start":round(balanced[0]/(2*n),9),
                       "parked_support_same_recoil":round(stalled[0],9), "upper_fraction":round(bands[0][0],9),
                       "upper_lower_speeds":[round(x[1],9) for x in bands], "guide_inertia":round(mass,9)})
    return {"f_over_e_emission_by_sign":[round(x[1],9) for x in hot],
            "cold_or_separate_false_emission":round(sum(row[1] for row in cold+separate),12),
            "guide":report}


def sphere(data):
    internal = [[(12*c+a,12*c+b) for c in range(data["board_cells"])] for a,b in LOCAL]
    gateways = data["gateways"]
    neighbors = [set() for _ in range(12*data["board_cells"])]
    for group in [*internal,gateways]:
        for a,b in group:
            neighbors[a].add(b)
            neighbors[b].add(a)
    return internal, gateways, neighbors


def certificate(n, vector):
    # Apply the *full* integer operator row by row. Rows with six excitations
    # are in H(trial) even though their incoming coefficient is zero.
    words = [sum(1<<i for i in positions) for w in range(min(n,6)+1)
             for positions in combinations(range(n),w)]
    incoming = {word:x for word,x in zip((w for w in words if w.bit_count()<=5),vector,strict=True)}
    norm = sum(x*x for x in vector)
    mean = second = leakage = 0
    for word in words:
        weight = word.bit_count()
        x = incoming.get(word,0)
        y = 169*weight*x
        for i in range(n-1):
            if ((word >> i) & 3) in (1, 2):
                y += 169*(x-incoming.get(word^(3<<i),0))
        for endpoint in (0,n-1):
            y += (144 if word&(1<<endpoint) else 25)*x-60*incoming.get(word^(1<<endpoint),0)
        mean += x*y
        second += y*y
        if weight==6:
            leakage += y*y
    m = Fraction(mean,338*norm)
    variance = Fraction(second,338**2*norm)-m*m
    assert 0 <= m < Fraction(1,2) and variance >= 0
    return (max(0, m-variance/(Fraction(1,2)-m)),m), leakage


def colour(data, neighbors):
    vectors = data["interval_vectors"]
    assert sha256(json.dumps(vectors,separators=(",",":")).encode()).hexdigest()==TRIALS
    intervals = {0:(Fraction(0),Fraction(0))}
    leaks = 0
    for n in range(1,20):
        intervals[n], tail = certificate(n,vectors[str(n)])
        leaks += tail>0
    assert leaks==14
    pin = Fraction(25,338)
    single = [pin+x for x in intervals[19]]
    pairs = [[2*pin+intervals[d-1][k]+intervals[19-d][k] for k in (0,1)] for d in range(1,11)]
    assert all(b[0]>a[1] for a,b in zip(pairs,pairs[1:]))
    assert max(b[1] for b in pairs)<2*single[0] and max(b-a for a,b in pairs)<Fraction(84,10**16)
    at = data["hosts"]
    assert len(set(at+data["support_sites"]))==40
    assert all(b in neighbors[a] for a,b in zip(at,data["support_sites"]))
    distance = {at[0]:0}
    pending = deque([at[0]])
    while pending:
        a = pending.popleft()
        for b in neighbors[a]-distance.keys():
            distance[b] = distance[a]+1
            pending.append(b)
    rod = [distance[a] for a in at[1:11]]
    assert rod[2]==rod[4]==rod[7]==8
    steps = [b[0]-a[1] for a,b in zip(pairs,pairs[1:])]
    pin_ray, other = [Fraction(12,13), Fraction(5,13)], [Fraction(-5,13), Fraction(12,13)]
    odd = lambda x,y: (1-abs(dot(x,y))**2)/2
    assert odd(pin_ray,pin_ray)==0 and odd(pin_ray,other)==Fraction(1,2)
    return {"interval_certificates":19, "nonzero_six_excitation_tails":leaks,
            "single_pin":round(float(single[0]),12), "two_pin_work":[round(float(a),12) for a,b in pairs],
            "largest_bound_width":float(max(b-a for a,b in pairs)), "first_last_step_ratio_lower":
            round(float(steps[0]/(pairs[-1][1]-pairs[-2][0])),7),"physical_rod_native_seams":rod,
            "co_rotated_odd_probability":float(odd(pin_ray,pin_ray)),
            "orthogonal_pair_odd_probability":float(odd(pin_ray,other))}


def sector_fringe(internal, gateways):
    n = len(OWNERS)
    rails = [12*owner+r for owner in OWNERS for r in (0,1)]
    kernel = {site:{site:Fraction(1)} for site in rails}
    schedule = internal+[gateways]*4+internal[::-1]+[gateways]*4
    q = math.tau/n
    standing = [(1,1j)[i%2]/math.sqrt(2*n) for i in range(2*n)]
    moving = [z*cmath.exp(1j*q*(i//2)) for i,z in enumerate(standing)]
    returns = {}
    for t,edges in enumerate(schedule,1):
        if t>1:
            for distribution in kernel.values():
                for a,b in edges:
                    if a in distribution or b in distribution:
                        distribution[a] = distribution[b] = (distribution.get(a,0)+distribution.get(b,0))/2
        if t not in (1,2,34,68):
            continue
        material = current = first = 0j
        for j, sign, r in product(range(n),(1,-1),(0,1)):
            i = 2*j+r
            # Exact sharp comparison followed by recording which rail received the tag.
            a = (standing[i]+sign*standing[i^1])/2
            b = (moving[i]+sign*moving[i^1])/2
            weight = b*a.conjugate()
            first += weight*cmath.exp(-1j*q*j)
            for k,site in enumerate(rails):
                paid = float(kernel[rails[i]].get(site,0))
                current += paid*weight*cmath.exp(-1j*q*(k//2))
                material += paid*weight*moving[k].conjugate()*standing[k]
        displaced = [moving[(i-2*t)%(2*n)] for i in range(2*n)]
        control = dot(moving,displaced)
        assert abs(first-1)<1e-12 and abs(current-2*n*material)<1e-12
        assert abs(material)<=1/(2*n)+1e-13 and abs(control-cmath.exp(-1j*t*q))<1e-12
        returns[t] = (material,current,control)
    out = {}
    for t in (1,34):
        one, public, control = returns[t]
        two, _, twice = returns[2*t]
        gap = 1-2*abs(one)-abs(two)
        assert gap>0 and abs(1+twice-2*math.cos(t*q)*control)<1e-12
        out[str(t)] = {"native_joint_XY":[round(z,9) for z in (one.real,one.imag)],
                       "native_current_owner_XY":[round(z,9) for z in (public.real,public.imag)],
                       "rephased_first_owner_X":1, "native_real_frequency_exclusion":round(gap,9),
                       "translated_recurrence_residual":round(abs(1+twice-2*math.cos(t*q)*control),12)}
    return out


if __name__ == "__main__":
    data = json.loads(DATA.read_bytes())
    internal,gateways,neighbors = sphere(data)
    print(json.dumps({"OW09":impulse(), "OW22":colour(data,neighbors),
                      "OW30":sector_fringe(internal,gateways)},indent=2,allow_nan=False))
