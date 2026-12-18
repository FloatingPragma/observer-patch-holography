"""Check a trial line, isolation, confinement and signed curvature with ball arithmetic."""

from flint import acb, acb_mat, arb, ctx

from . import trial, walk

RADIUS = 96
WIDTH = 14
TARGETS = {
    (4, 1): ((972348832, -21219), (991145139, 21210)),
    (5, 1): ((983621665, -17385), (1006533662, 17370)),
    (4, 3): ((1056223604, -7022), (1111898951, 6933)),
    (4, -1): ((861237721, -21219), (880034028, 21210)),
}


def ensure(condition, claim):
    if not condition:
        raise ArithmeticError(claim)


def square_norm(v):
    return sum(z.real*z.real+z.imag*z.imag for z in v)


def dot(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b, strict=True))


def phases(h, period, cosine):
    """Two one-mark return phases at a given cosine of the cell momentum."""
    g = arb.pi()/4
    w = (g*g+h*h).sqrt()
    a = w.cos()+acb(0, h*w.sin()/w)
    t = (a*a*walk.angle((period-2)*h)).real-(g*w.sin()/w)**2*cosine
    # Unitarity gives |t| <= 1 even when rounding straddles the endpoint.
    z = acb(0, (1-t*t).nonnegative_part().sqrt())
    common = walk.angle(-2*g-period*h)
    return common*(t+z), common*(t-z)


def separation(interior, z):
    """Product spectrum of the free marks at total momentum pi, including between grid sites."""
    n = 512
    bound = arb(3)/40
    for j in range(n//2+1):
        cosine = (2*j*arb.pi()/n).cos()
        negative = phases(interior.h, interior.period, cosine)
        neutral = phases(arb(0), interior.period, -cosine)
        for a in negative:
            for b in neutral:
                ensure(abs(a*b-z) > bound+2*arb.pi()/n, "separated continuum too close")
    return bound


def pad(values):
    return [acb() for _ in range(8)]+[acb(complex(v)) for v in values]+[acb() for _ in range(8)]


def residuals(interior, z, x, w):
    """Act on zero extensions, including all amplitudes past the trial boundary."""
    value = [-z*t for t in x]
    derivative = [-z*t for t in w]
    second = [acb() for _ in x]
    for i, j, d, entry in interior.entries(RADIUS):
        i += 8
        j += 8
        q = entry*(-1)**d
        value[i] += q*x[j]
        derivative[i] += q*(w[j]-1j*d*x[j])
        second[i] += q*(-d*d*x[j]-2j*d*w[j])
    ensure(square_norm(value) < arb("1e-26"), "line residual")
    ensure(square_norm(derivative) < arb("1e-20"), "derivative residual")
    return -(z.conjugate()*dot(x, second)).imag


def isolation(interior, z, rank):
    """Bound the inverse after a finite-rank amendment to the defect equation."""
    distance = separation(interior, z)
    g, a, b = trial.inverse(interior, complex(z), RADIUS, rank)
    ensure(a.shape == (WIDTH, rank) and b.shape == (rank, WIDTH), "amendment rank")
    core = [int(j) for j in trial.support(RADIUS)]
    cols = [pad(v) for v in g.T]
    error = [[-z*v for v in column] for column in cols]
    for i, j, d, entry in interior.entries(RADIUS, separate=True):
        q = entry*(-1)**d
        for k in range(WIDTH):
            error[k][i+8] += q*cols[k][j+8]
        if j in core:
            error[core.index(j)][i+8] += q
    for i, j, d, entry in interior.entries(RADIUS):
        if j in core:
            error[core.index(j)][i+8] -= entry*(-1)**d
    epsilon = arb("1e-10")
    ensure(sum(square_norm(r) for r in error) < epsilon**2, "free inverse residual")
    for j in range(WIDTH):
        for k in range(WIDTH):
            for l in range(rank):
                cols[k][core[j]+8] += acb(complex(a[j, l]))*acb(complex(b[l, k]))
    matrix = acb_mat([[cols[k][i+8]+int(j == k) for k in range(WIDTH)]
                      for j, i in enumerate(core)])
    inverse = matrix.inv()
    cost = sum(square_norm(col) for col in cols)*square_norm(
        inverse[i, j] for i in range(WIDTH) for j in range(WIDTH))
    ensure(1+cost.sqrt() < 250, "amended inverse")
    ensure(250*(arb("0.0002")+epsilon) < distance, "isolation radius")


def check_line(interior, seed, expected):
    price, x, w = trial.columns(interior, seed, RADIUS)
    z = walk.angle(-arb(float(price)))
    isolation(interior, z, 1)
    x, w = pad(x), pad(w)
    ensure(abs(square_norm(x)-1) < arb("1e-12"), "trial normalization")
    ensure(square_norm(w) < 625 and abs(dot(x, w)) < arb("1e-10"), "trial tangent")
    curvature = residuals(interior, z, x, w)
    near = x[2*(RADIUS+4-3):2*(RADIUS+4+4)]
    ensure(square_norm(near) > arb(".8401"), "local pair weight")
    ensure(abs(arb(float(price))-arb(expected[0])/10**9) < arb("9e-10"), "frequency")
    ensure(abs(curvature-arb(expected[1])/1000) < arb(".0007"), "curvature")
    return x


def verify(key):
    with ctx.workprec(100):
        interior = walk.Interior(*key)
        left, right = (check_line(interior, seed, expected) for seed, expected in
                       zip(trial.SEEDS[key], TARGETS[key], strict=True))
        # Sum over all offsets with the charge at an even home. Also ask
        # specifically for the vacancy one site to its right.
        ensure(abs(dot(left[::2], right[::2])) > arb(".2221"), "even charge signal")
        i = 2*(RADIUS+4+1)
        ensure(abs(left[i]*right[i]) > arb(".0941"), "joint signal")
        return TARGETS[key]


def doublet():
    with ctx.workprec(100):
        isolation(walk.Interior(4, 0), acb(3, -4)/5, 2)


if __name__ == "__main__":
    doublet()
    for key in TARGETS:
        print(key, verify(key))
