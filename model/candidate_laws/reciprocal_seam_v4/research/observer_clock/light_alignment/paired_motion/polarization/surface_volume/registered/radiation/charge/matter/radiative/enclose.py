"""Check the infinite oscillator tail and the driven work using complex balls."""

from itertools import product

import numpy as np
from flint import acb, acb_mat, arb, ctx
from scipy.linalg import eigh

from .. import box, ring
from . import two


def dagger(a):
    return a.conjugate().transpose()


def orbitals(q, drive):
    """Build the eight hops directly from occupied bit sets and Pauli entries."""
    labels = ring.basis(8, 4+q)
    index = {x: j for j, x in enumerate(labels)}
    c = (arb(2)/3).sqrt()
    unit = acb(0, 1)
    x, y = 1/(3*arb(6).sqrt()), 1/(3*arb(2).sqrt())
    directions = [(x, y, 0), (-x, y, 0), (2*x, 0, 0), (0, 0, c)]
    rate = [arb(1)/3]*3+[c]
    hops = []
    for z, j in product(range(2), range(4)):
        dx, dy, dz = directions[j]
        phase = (unit*drive).exp() if j == 3 else 1
        h = acb_mat(len(labels), len(labels))
        for col, bits in enumerate(labels):
            for slot in range(4):
                src = 4*z+slot
                if not bits & (1 << src):
                    continue
                rest = bits ^ (1 << src)
                pairs = [(slot, -rate[j]*(-1)**(slot//2)),
                         (slot ^ 2, unit*dz*(-1)**(slot % 2)),
                         (slot ^ 3, unit*dx-dy*(-1)**(slot % 2))]
                for dest, factor in pairs:
                    dst = 4*(z ^ int(j == 3))+dest
                    if rest & (1 << dst):
                        continue
                    row = index[rest | (1 << dst)]
                    sign = (-1)**sum((rest % (1 << k)).bit_count() for k in (src, dst))
                    h[row, col] += sign*phase*factor/2
        hops.append(h)
    return hops


def waves(price):
    v = [arb(8)/3]*2+[arb(4), arb(20)/3]
    eta = [1/(t*(1-t/16)).sqrt() for t in v]
    omega = [4*(t.sqrt()/4).asin() for t in v]
    c = (arb(2)/3).sqrt()
    loss = 2*(2*c+arb(5)/3)/(arb(2).sqrt()*c)*price*eta[0]
    floor = 3*omega[0]-4*loss-4*arb(2).sqrt()*c
    if not (floor > arb("-.86") and omega[0] > 5*loss and sum(omega) < arb("8.4")
            and 4*arb(2).sqrt()*c+loss < 5 and
            all(w > omega[0] for w in omega[2:])):
        raise ArithmeticError("Recheck discarded oscillator space")
    units = [(price*a).sqrt() for a in eta]
    root = arb(3).sqrt()
    paths = [[2, 0, 0, 0], [1, root, 0, 0], [1, -root, 0, 0],
             [0, 0, 1, (arb(3)/5).sqrt()]]
    return omega, [tuple(s*u*t/2 for s, u, t in zip(sign, units, row, strict=True))
                   for sign in ([1]*4, [-1, -1, 1, -1]) for row in paths]


def shift(a):
    """All full displacement entries at total occupation at most two."""
    rows = two.numbers(2).tolist()
    root = arb(2).sqrt()
    base = (-sum(x*x for x in a)/2).exp()
    factors = [[[1, -x, x*x/root],
                [x, 1-x*x, -x*(2-x*x)/root],
                [x*x/root, x*(2-x*x)/root, 1-2*x*x+x*x*x*x/2]] for x in a]

    def entry(r, s):
        value = base
        for f, i, j in zip(factors, r, s, strict=True):
            value *= f[i][j]
        return value

    return acb_mat([[entry(r, s) for s in rows] for r in rows])


def matrices(q, drive, price):
    """Blocks of P H P and P H (1-P) H P. Only hops cross the cutoff."""
    omega, increments = waves(price)
    hops = orbitals(q, drive)
    # Opposite horizontal translations at the other site have identical shifts.
    terms = [(increments[i], hops[i]+dagger(hops[4+i])) for i in range(3)]
    terms.extend((increments[i], hops[i]) for i in (3, 7))
    terms += [(tuple(-x for x in a), dagger(h)) for a, h in terms]
    translations = [shift(a) for a, _ in terms]
    leakage = []
    for i, (a, h) in enumerate(terms):
        for j, (b, g) in enumerate(terms):
            total = shift(tuple(x+y for x, y in zip(a, b, strict=True)))
            leakage.append((total-translations[i]*translations[j], h*g))
    labels = ring.basis(8, 4+q)
    n = len(labels)
    c = (arb(2)/3).sqrt()
    diagonal = [(1+c)*(2*(x & 51).bit_count()-4-q)
                + price*7*(2*(x & 15).bit_count()-4-q)**2/80 for x in labels]
    rows = two.numbers(2).tolist()
    parity = [(x & 170).bit_count() % 2 for x in labels]
    sectors = [[[], []], [[], []]]

    def combine(components, row, col):
        result = acb_mat(n, n)
        for coeff, factor in components:
            if not coeff[row, col].is_zero():
                result += factor*coeff[row, col]
        return result

    current = list(zip(translations, (h for _, h in terms), strict=True))
    for i, modes in enumerate(rows):
        energy = sum(x*w for x, w in zip(modes, omega, strict=True))
        target = [(sum(modes[:2])+p) % 2 for p in parity]
        columns = [[], []]
        for j, other in enumerate(rows):
            h = combine(current, i, j)
            if i == j:
                for a, d in enumerate(diagonal):
                    h[a, a] += d+energy
            leak = combine(leakage, i, j)
            for s in range(2):
                use = [k for k, p in enumerate(parity) if (p+sum(other[:2])) % 2 == s]
                columns[s].extend((h, leak, k) for k in use)
        for a, s in enumerate(target):
            for kind in (0, 1):
                sectors[s][kind].append([pair[kind][a, pair[2]] for pair in columns[s]])
    return sectors


def witness(h, leak, bounds, trial):
    """Verify a rank-one lower support on each active parity sector."""
    low, high, threshold = map(arb, bounds)
    n = h.nrows()
    mid = np.array([[complex(x) for x in row] for row in h.tolist()])
    form = h-leak/(arb("-.86")-threshold)
    for i in range(n):
        form[i, i] -= threshold
    vector = None
    if trial:
        raw = eigh(mid, subset_by_index=[0, 0])[1]
        vector = acb_mat(raw.tolist())
        norm = (dagger(vector)*vector)[0, 0].real
        if not (norm > 0 and (dagger(vector)*h*vector)[0, 0].real < high*norm):
            raise ArithmeticError("Trial fails upper energy check")
        form += (vector*dagger(vector))*((threshold-low)/norm)
        vector *= 1/norm.sqrt()
    central = np.array([[complex(x) for x in row] for row in form.tolist()])
    pad = arb(".00002")
    lower = acb_mat(np.linalg.cholesky(central-float(pad)*np.eye(n)).tolist())
    residue = form-lower*dagger(lower)
    for i in range(n):
        residue[i, i] -= pad
    worst = max(sum(abs(x).upper() for x in row) for row in residue.tolist())
    if not worst < pad:
        raise ArithmeticError(f"Unresolved comparison {worst} against {pad}")
    return vector


LIMITS = {(0, 0): ("-3.41342", "-3.41315", "-3.34"),
          (1, 0): ("-3.36019", "-3.36007", "-3.28"),
          (0, 1): ("-3.44558", "-3.44528", "-3.34"),
          (1, 1): ("-3.37436", "-3.37420", "-3.28")}


def certify(q, driven):
    if (q, driven) not in LIMITS:
        raise ValueError("Check sign and drive")
    with ctx.workprec(96):
        price = arb(9)/box.PHASE_DENOMINATOR
        blocks = matrices(q, arb(driven)/20, price)
        result = None
        for parity, (h, leak) in enumerate(blocks):
            if parity and q:
                continue  # Reflected horizontal axes exchange both odd parities.
            vector = witness(acb_mat(h), acb_mat(leak), LIMITS[q, driven], not parity)
            if not parity:
                result = vector
        return result


def labels(q):
    return [(tuple(modes), bits) for modes in two.numbers(2).tolist()
            for bits in ring.basis(8, 4+q) if not ((bits & 170).bit_count()+sum(modes[:2])) % 2]


def counter(driven):
    trials = [certify(q, driven) for q in (0, 1)]
    with ctx.workprec(96):
        source = dict(zip(labels(0), trials[0].entries(), strict=True))
        target = dict(zip(labels(1), trials[1].entries(), strict=True))
        transfer = sum(value*target[modes, bits+1].conjugate()
                       for (modes, bits), value in source.items() if not bits & 1)
        # Allow either observer's entire price interval via a common wave dilation.
        frac = arb(1)/20000
        if not arb(box.PRICE_PAD)/(arb(1)/12-arb(box.PRICE_PAD)) < frac:
            raise ArithmeticError("Price interval too wide")
        distance = 0
        energies = []
        for q in (0, 1):
            low, high, threshold = map(arb, LIMITS[q, driven])
            margin = arb(".00033")
            if not (frac*(5*(threshold+5)/4+arb("4.2")) < margin
                    and threshold-margin-high > arb(".07")):
                raise ArithmeticError("Insufficient separation")
            weight = (threshold-high-2*margin)/(threshold-low)
            distance += (2-2*weight.sqrt()).sqrt()
            energies.append((low-margin, high+margin))
        amplitude = abs(transfer)-distance
        if not amplitude > 0:
            raise ArithmeticError("The charged line could be dark")
        lo = energies[1][0]-energies[0][1]
        hi = energies[1][1]-energies[0][0]
        # 2^24 intervals with samples spaced 2^-12, guard .0002.
        bins = 2**24*7//(5000*44)
        tail = 1/(arb(2)*(bins-1))
        false = tail+arb(49)/4096**2
        good = (1-tail)*amplitude**2
        if not (good > arb(".15") and false < arb(".001")):
            raise ArithmeticError("Counter inconclusive")
        return dict(low=lo, high=hi, trial=abs(transfer), distance=distance,
                    accept=good, background=false)


def comparison():
    rest, driven = map(counter, (0, 1))
    guard = arb(1)/5000
    lower = 400*((driven["low"]-guard)**2-(rest["high"]+guard)**2)
    if not lower > arb(".78"):
        raise ArithmeticError("Check the measured field range")
    return rest, driven, lower


if __name__ == "__main__":
    print(comparison())
