"""Exact geometric controls. These are constructed tensors, not settlement data."""
from fractions import Fraction as Q
from itertools import combinations, product

D = range(4)
E = [tuple(Q(i==j) for j in D) for i in D]
O = E[0]
PAIRS = list(combinations((1,2,3),2))
SIGNS = (-1,1,1,1)


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def scale(c,a):
    return tuple(c*x for x in a)


def frames():
    for i in (1,2,3):
        for s in (1,-1):
            yield plus(scale(Q(5,3),O),scale(Q(s*4,3),E[i]))
    for i,j in PAIRS:
        yield plus(scale(3,O),scale(2,plus(E[i],E[j])))


def metric(a,b):
    return sum(s*x*y for s,x,y in zip(SIGNS,a,b))


def square(a,b):
    # A simple 2-form squared has the algebraic Riemann symmetries.
    def wedge(x,y):
        return sum(ai*bi*(xi*yj-xj*yi)
                   for ai,xi,yi in zip(a,x,y) for bi,xj,yj in zip(b,x,y))
    return lambda x,y: wedge(x,y)**2


def ricci(r,u):
    return sum(s*r(u,e) for s,e in zip(SIGNS,E))


def tidal(r,u,d):
    # Trace the tide against three orthogonal comoving unit probes.
    # d is the unnormalised spatial boost axis in O's frame.
    norm = metric(d,d)
    i = next(i for i in range(1,4) if d[i]==0)
    transverse = E[i]
    a,b,c = d[1:]
    x,y,z = transverse[1:]
    other = (0,b*z-c*y,c*x-a*z,a*y-b*x)
    along = plus(scale(norm,O),scale(u[0],d)) if u != O else d
    assert metric(u,u)==-1 and metric(other,other)==metric(along,along)==norm
    assert all(metric(v,w)==0 for v,w in combinations((u,along,transverse,other),2))
    t = [-r(u,v)/metric(v,v) for v in (along,transverse,other)]
    assert sum(t)==-ricci(r,u)
    return 3*t[0]-sum(t)


def observations(r):
    q = []
    for u in frames():
        d = plus(u,scale(-u[0],O))
        # Y_i/x and Y_O after conversion to O's reference frequency (one).
        # This evaluates the combined ratio directly even for irrational boosts.
        measured = tidal(r,u,d)-tidal(r,O,d)
        assert measured==ricci(r,u)-ricci(r,O)
        q.append(measured)
    return q


def decode(q):
    p,m = q[:6:2],q[1:6:2]
    mixed = [Q(9,80)*(x-y) for x,y in zip(p,m)]
    diagonal = [Q(9,32)*(x+y) for x,y in zip(p,m)]
    cross = [(q[k+6]-12*(mixed[i-1]+mixed[j-1])-4*(diagonal[i-1]+diagonal[j-1]))/8
             for k,(i,j) in enumerate(PAIRS)]
    return mixed+diagonal+cross


def expected(r):
    diag = [ricci(r,e) for e in E]
    def off(i,j):
        return (ricci(r,plus(E[i],E[j]))-diag[i]-diag[j])/2
    return ([off(0,j) for j in range(1,4)]+[x+diag[0] for x in diag[1:]]
            +[off(i,j) for i,j in PAIRS])


def pilot(u,forward,backward,gain,chirp,curvature,beam):
    # Local observed phase slopes on any smooth clock. The common log
    # ruler gain contributes the same acceleration to all three axes.
    f = forward*(u[0]-u[1])
    b = backward*(u[0]+u[1])
    observed_f, observed_b = f*gain,b*gain
    x = (observed_b/observed_f)/(backward/forward)
    assert x == (forward/f)**2
    k = curvature
    trace = -beam*f*f
    a = [k,(trace-k)/2,(trace-k)/2]
    acc = [v*gain**2+chirp for v in a]
    return x,(3*acc[0]-sum(acc))/observed_f**2


def three():
    for beam,k in product((0,1,Q(-2,5)),(0,1,Q(3,8))):
        rows = [pilot(u,Q(7,3),Q(5,2),Q(i+1,i+3),7-4*i,k,beam)
                for i,u in enumerate([O,*list(frames())[:2]])]
        (one,o),(nine,b),(ninth,c) = rows
        assert (one,nine,ninth) == (1,9,Q(1,9))
        assert b+9*c==10*o and (9*o-b)/8==beam
        # Add the reverse beam in units of the same reference frequency.
        changed = [a+x*x for x,a in rows]
        assert changed[1]+9*changed[2]-10*changed[0] == Q(640,9)


def check():
    three()
    covectors = E+[plus(a,b) for a,b in combinations(E,2)]
    for a,b in combinations(covectors,2):
        r = square(a,b)
        assert decode(observations(r)) == expected(r)
    vacuum = lambda u,v: metric(u,u)*metric(v,v)-metric(u,v)**2
    assert ricci(vacuum,O)==-3 and observations(vacuum)==[0]*9
    # A dust change has just the three equal spatial entries after subtraction.
    assert decode([u[0]**2-1 for u in frames()]) == [0]*3+[1]*3+[0]*3
    worst = max(max(map(abs,decode(q))) for q in product((Q(1),Q(-1)),repeat=9))
    assert worst == Q(4,5)
    print("Three clocks, 45 sectional tests, vacuum and dust controls, 512 error corners pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
