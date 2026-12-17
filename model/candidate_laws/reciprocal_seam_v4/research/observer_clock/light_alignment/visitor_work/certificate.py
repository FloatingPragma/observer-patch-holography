"""Check the rank cutoff, work predictors and stationary ordering using Arb."""

from itertools import combinations

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np
from scipy.linalg import qr

from .....openwave.row_26 import probe_rank
from . import geometry, native, reader


def step(x, gate):
    wait, parts = gate
    x = [[a*z for z in row] for a, row in zip(wait, x, strict=True)]
    for block in parts:
        x = [[a*u+b*v for u, v in zip(row, x[j], strict=True)]
             for row, (j, a, b) in zip(x, block, strict=True)]
    return x


def positions(x, seats):
    return [square([x[k] for k in group]) for group in seats]


def square(rows):
    a = acb_mat(rows)
    return a.conjugate().transpose()*a


def work(x, s, layer):
    electric = [[arb(int(num))*v/108 for v in row]
                for row, num in zip(x, (np.array(s.fluxes)**2).sum(axis=1), strict=True)]
    field = acb_mat(x).conjugate().transpose()*acb_mat(electric)
    exchange = acb_mat(len(x[0]), len(x[0]))
    for k in layer:
        diff = [[a-b for a, b in zip(row, x[j], strict=True)]
                for row, j in zip(x, s.swaps[k], strict=True)]
        exchange += square(diff)*(arb.pi()/8)
    return field, exchange


def centred_check(effects, weights):
    """Integer witnesses of both signs, with no eigenvalue rounding assumption."""
    score = sum((e*w for e, w in zip(effects, weights, strict=True)), acb_mat(20, 20))
    centre = sum(score.entries()).real/20
    h = score-centre*acb_mat(native.neutral.ID.tolist())
    _, v = np.linalg.eigh(np.array(h.tolist(), complex))
    for sign, k in ((-1, 0), (1, -1)):
        z = acb_mat([[complex(x)] for x in np.round(64*v[:, k])])
        if not (z.conjugate().transpose()*h*z)[0, 0].real*sign > 0:
            raise ValueError("No sign witness")


def panels(visitor):
    gates = list(probe_rank.updates(visitor.sector))
    x = [[acb(int(t)) for t in row] for row in visitor.injection.real]
    seats = [np.flatnonzero(row) for row in visitor.labels.T]
    shots = {}
    costs = []
    for t in range(154):
        if t:
            x = step(x, gates[(t-1) % 3])
        if t >= 150:
            costs.append(work(x, visitor.sector, visitor.sector.layers[t % 3]))
        if visitor.stock == 5 and (t in reader.PANEL or t in (14, 70, 153)):
            shots[t] = positions(x, seats)
            if t in (12, 14, 18):
                centred_check(shots[t], native.first.SETTINGS[t][0])
    f, e = (sum((row[k] for row in costs[:3]), acb_mat(20, 20))/3 for k in (0, 1))
    switch = costs[3][0]+costs[3][1]-costs[0][0]-costs[0][1]
    return shots, dict(field=f, exchange=e, total=f+e, controller=switch)


def dimension():
    """Exact integer check for twice the sum of neutral odd projectors."""
    eye = np.eye(20, dtype=np.int64)
    z = np.zeros_like(eye)
    words = native.neutral.WORDS
    for i, j in combinations(range(6), 2):
        seq = np.arange(6)
        seq[i], seq[j] = j, i
        z += eye-eye[[words.index(tuple(np.array(w)[seq])) for w in words]]
    # Each entry in the product below has magnitude below 20^3 * 30^4.
    p = eye.copy()
    for root in (0, 6, 10, 12):
        p = p @ (z-root*eye)
    traces = [int(np.trace(np.linalg.matrix_power(z, k))) for k in range(4)]
    expected = [sum(count*root**k for count, root in ((1, 0), (5, 6), (9, 10), (5, 12)))
                for k in range(4)]
    if p.any() or traces != expected:
        raise ValueError("Check central multiplicities")
    return 1+25+81+25


def minor(ops):
    # Choose real coordinates using ordinary QR. Only the interval determinant counts.
    rows = []
    for op in ops:
        values = op.entries()
        rows.append([x.real for x in values]+[x.imag for x in values])
    _, _, pivot = qr(np.array(rows, float), mode="economic", pivoting=True)
    square = arb_mat([[r[j] for j in pivot[:len(rows)]] for r in rows])
    if square.det().contains(0):
        raise ValueError("Unresolved rank")


def calibration(lower, colour):
    shots, costs = panels(lower)
    _, reference = panels(colour)
    trace = acb_mat(native.neutral.ID.tolist())
    q = acb_mat(native.neutral.Q.tolist())
    earlier = [trace]+shots[6][:4]+[e for t in range(9, 70, 3) for e in shots[t][:6]]
    if len(earlier)+1 != dimension():
        raise ValueError("Check independent rows")
    minor(earlier+[q])
    minor(earlier+[shots[70][-1]])
    ops = dict(Q=q, uniform=acb_mat([[1]*20 for _ in range(20)])/20, home=shots[153][-1],
               **costs, colour=reference["total"])
    c = reader.fit(reader.panel(lower), reader.targets(lower, colour))
    inputs = [trace]+[e for t in reader.PANEL for e in shots[t]]
    for name, row in c.items():
        residual = ops[name]-sum((arb(float(w))*op for w, op in zip(row, inputs, strict=True)),
                                 acb_mat(20, 20))
        if not sum(abs(x)**2 for x in residual.entries()) < arb("1e-16"):
            raise ValueError("Unresolved prediction "+name)
    return dict(cut=70, rank=dimension(), error=reader.ERROR)


def check_return(visitor, parent):
    """Uniform neutral launch at X, normalization deferred until the end."""
    x = [[acb(int(row.sum().real))] for row in visitor.injection]
    index = 0 if visitor.stock == 5 else 1
    gates = list(probe_rank.updates(visitor.sector))
    for _ in range((3, 6)[index]):
        for gate in gates:
            x = step(x, gate)
    home = sum(abs(x[i][0])**2 for i in np.flatnonzero(visitor.labels[:, -1]))/20
    if not abs(home-arb(geometry.FORECAST[parent][index])) < arb("1e-8"):
        raise ValueError("Check geometry forecast")


def stationary(visitor, parent=3):
    """Enclose all proposed eigenvectors in one pass through the active gates."""
    phases, columns, bills = native.decompose(visitor)
    width = arb("1e-12")
    gap = arb("0.00101" if visitor.stock == 5 and parent == 3 else "0.00006")
    balls = [acb(complex(z)) for z in phases]
    if not all(abs(a-b) > gap for a, b in combinations(balls, 2)):
        raise ValueError("Overlapping phase discs")
    s = visitor.sector
    x = [[acb(complex(z)) for z in row] for row in columns]
    initial = x
    values = [arb(0) for _ in phases]
    recoil = [None]*len(s.edges)
    for layer, gate in zip(s.layers, probe_rank.updates(s), strict=True):
        # A pi phase at one end reverses just the visitor transfers on this edge.
        for k in layer:
            a = s.owners.index(s.edges[k][0])
            phase = [-1 if word[a] == visitor.stock else 1 for word in s.words]
            contrast = sum(abs(phase[i]*x[i][0]-phase[j]*x[j][0])**2
                           - abs(x[i][0]-x[j][0])**2 for i, j in enumerate(s.swaps[k]))
            response = arb.pi()*contrast/48
            recoil[k] = float(response)
            if not abs(response-arb(recoil[k])) < width:
                raise ValueError("Check sign contrast")
        # Only the diagonal prices of the proposed columns enter.
        field = [arb(int(num))/108 for num in (np.array(s.fluxes)**2).sum(axis=1)]
        for i, row in enumerate(x):
            for j, a in enumerate(row):
                values[j] += field[i]*abs(a)**2
                for k in layer:
                    values[j] += arb.pi()/8*abs(a-x[s.swaps[k, i]][j])**2
        x = step(x, gate)
    for j, phase in enumerate(balls):
        norm = sum(abs(row[j])**2 for row in initial)
        residual = sum(abs(x[i][j]-phase*row[j])**2 for i, row in enumerate(initial))
        if not (abs(norm-1) < width and residual < width**2/2 and
                abs(values[j]/(3*norm)-arb(float(bills[j]))) < width):
            raise ValueError("Unresolved stationary column")
    # The lowest ray lies in the uniform neutral subspace if this projection is nonzero.
    blocks = [np.flatnonzero(m) for m in visitor.labels.T]
    if not sum(abs(sum(initial[k][0] for k in b))**2 for b in blocks)/20 > arb(".99"):
        raise ValueError("Check spectator branch")
    least = {2: {5: "0.127542", 1: "0.021172"}, 3: {5: "0.141068", 1: "0.019366"}}
    if not abs(arb(float(bills[0]))-arb(least[parent][visitor.stock])) < arb("0.0000005"):
        raise ValueError("Check reported first price")
    margin = 1e-6
    if not (bills[0]+margin < np.min(bills[1:])-margin and bills[1] == np.min(bills[1:])):
        raise ValueError("Check uniqueness of the least bill")
    check_return(visitor, parent)
    if visitor.stock == 5 and parent == 3:
        # Rounding and the residual-to-ray estimate consume less than 10^-6 per entry.
        home = [sum(abs(initial[k][j])**2 for k in blocks[-1]) for j in range(len(balls))]
        for j in range(1, len(balls)):
            if not (home[j] < arb(".494249") and
                    (values[j]-values[0])/3+arb(".00004") < 14*(home[0]-home[j])):
                raise ValueError("Check home-work inequality")
        if not abs(home[0]-arb(".506484")) < arb(".0000005"):
            raise ValueError("Check home probability")
    return dict(first=float(bills[0]), second=float(bills[1]), margin=margin,
                edges=s.edges, recoil=recoil)


def recoil_bound(lower, colour):
    """Any three independent phase profiles admit a direction zero on two edges."""
    if lower["edges"] != colour["edges"]:
        raise ValueError("Different placements")
    def bounds(row):
        return [(arb(c)-arb("1e-6"), arb(c)+arb("1e-6")) for c in row["recoil"]]
    ratios = []
    for (lo, _), (a, b) in zip(bounds(lower), bounds(colour), strict=True):
        if not (lo > 0 and a > 0):
            raise ValueError("Check positivity of kick response")
        ratios.append(b/lo)
    required = (arb(lower["first"])-arb("1e-6"))/(arb(colour["first"])+arb("1e-6"))
    # Round out by integer hundredths. The comparison uses interval endpoints.
    cap = min(i for i in range(1, 1001) if sum(r < arb(i)/100 for r in ratios) >= 4)
    floor = max(i for i in range(1001) if required > arb(i)/100)
    if cap >= floor:
        raise ValueError("Recoil has not excluded the price ratio")
    return dict(at_most=cap/100, required_above=floor/100)


def audit():
    lower = native.launch(5)
    colour = native.launch(1)
    sheet = native.guide.registration()["1235"]
    with ctx.workprec(512):
        near = {5: stationary(lower), 1: stationary(colour)}
        outer = {stock: stationary(native.registered(sheet, 2, stock)[0], 2)
                 for stock in (1, 5)}
        return dict(panel=calibration(lower, colour), lower=near[5], colour=near[1],
                    outer=outer, recoil={2: recoil_bound(outer[5], outer[1]),
                                        3: recoil_bound(near[5], near[1])})
