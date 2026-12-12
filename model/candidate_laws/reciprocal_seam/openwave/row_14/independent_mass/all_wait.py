"""All-wait lower bounds from exact residuals. No final spectral filter."""
from fractions import Fraction as F
from math import isqrt, lcm
import numpy as np
from .transfer import blocks, dial, UNIT

Q = 10**12
I = range(3)


def mul(a, b):
    x,y = a
    p,q = b
    return (x*p-y*q,x*q+y*p)


def square(a):
    return a[0]**2+a[1]**2


def power(a, n):
    v = (1,0)
    for _ in range(n):
        v = mul(v,a)
    return v


def trial(p,duty,n,v,lower):
    # Align the phase of the compact centre before any kick.
    z = v*np.exp(-1j*np.angle(v[1]))
    w = [(round(float(a.real)*Q),round(float(a.imag)*Q)) for a in z]
    norm = sum(map(square,w))
    assert abs(norm-Q*Q)*10**9 < Q*Q
    h = blocks(p,duty)
    tau = min(h[0][0][0],h[0][2][2])-F(1,8)
    assert tau > F(lower+1,UNIT)+F(1,10)
    d = 101**n
    phase = power((99,20),n)
    c,s = phase
    assert F(2*c,d) == dial(n)
    den = lcm(UNIT,2*d,3888)
    err = 0
    for g,row in enumerate(h):
        for i in I:
            a = 3*g+i
            r = [sum(int(den*row[i][j])*w[3*g+j][k] for j in I)
                 - (den//UNIT)*lower*w[a][k] for k in range(2)]
            for step in (-1,1):
                other = (g+step)%9
                phi = (c,-s) if (g,other)==(0,1) else phase if (g,other)==(1,0) else (d,0)
                value = mul(phi,w[3*other+i])
                for k in range(2):
                    r[k] -= den//(2*d)*value[k]
            err += square(r)
    # A normalized vector differs from a suitable eigenvector by < 2e-9
    # before restoring its small rounding error in norm.
    assert err*10**20 < norm*den**2
    return w


def kick(rest, line, n):
    # Rational trial for exp(i k/9) with a certified ninth power and branch.
    d = 101**n
    c,s = power((99,20),n)
    t = round(float(np.tan(np.arccos(float(dial(n)/2))/18))*Q)
    assert 0 <= 25*t <= Q
    a,b,h = Q**2-t*t,2*t*Q,Q**2+t*t
    x,y = power((a,b),9)
    assert square((x*d-c*h**9,y*d-s*h**9))*10**20 < (h**9*d)**2
    cost = F(0)
    for j,(u,v) in enumerate(zip(rest,line)):
        step = (-(j//3))%9
        x,y = mul(power((a,b),step),u)
        cost += F(square((x-v[0]*h**step,y-v[1]*h**step)), Q**2*h**(2*step))
    # Triangle inequality with both trial residuals and the phase error.
    cap = isqrt(int(cost*10**16))+2
    assert cap < 310000
    return F(cap,10**8)


def all_wait(rest, line, n):
    # The norm distance to the line survives arbitrary unitary exposure.
    # All component bounds below refer to the actual superposition.
    delta = kick(rest,line,n)+F(1,10**8)
    a = [isqrt(square(x)) for x in line]
    lower = [max(F(0),F(x,Q)-delta) for x in a]
    # A single weight triple for both charges, every exposure and every momentum.
    weights = [8,1,8]
    total = [F(isqrt(sum(square(u) for u in line[i::3]))+1,Q)+delta for i in I]
    numerator = sum(weights[i]*weights[j]*lower[i]*lower[j] for i in I for j in I if i!=j)
    denominator = sum((v*w)**2 for v,w in zip(total,weights))
    score = 6+numerator/denominator
    assert score > 7
    # N only. Group charge per site is +2/9 for the minority group and −1/9 otherwise.
    margins = []
    for r in range(6):
        positive,negative = 0,0
        for j,u in enumerate(line):
            g,i = divmod(j,3)
            places = [a+int(g>0 and a>=g) for a in range(9)]
            for k,place in enumerate(places):
                if abs(place-places[4])!=r:
                    continue
                if (k//3 == i) == (r<=1):
                    positive += square(u)*(2 if r<=1 else 1)
                else:
                    negative += square(u)*(1 if r<=1 else 2)
        # Each shell has at most two sites, so either amplitude multiplier is ≤2.
        margin = (max(F(0),F(isqrt(positive),Q)-2*delta)**2
                  -(F(isqrt(negative)+1,Q)+2*delta)**2)/9
        margins.append(int(margin*10**8//1))
    return dict(distance_upper_x1e8=int(delta*10**8), score_lower_x1e6=int(score*10**6),
                shell_signed_margins_x1e8=margins)
