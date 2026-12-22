"""Interval checks of first-read identifiability on an archived three-write path."""

import json

from flint import arb, acb, arb_mat, acb_mat, ctx
import numpy as np

from ...unison_loom import reader
from ...unison_reply import front, packet
from .. import acquire, return_path
from ..echo import clock
from ..watch import ratio

KEY = "relay-2025012-1"
# Rounded numerical hints only. The root certificate does not trust their accuracy.
CENTRE = ("0.4293644770587085", "1.271464993887715", "1.1991705290535766")
PATH = [[3, 8], [8, 17, 12, 13], [13, 14, 19, 5]]


def delivered():
    """Replay active commitments after the original inventory and digest checks."""
    (arm,) = (
        a
        for law, seed, s, j, a in acquire.load()
        if (law, seed, s, j) == ("relay", 2025012, 0, 0)
    )

    def check(book, name, entry):
        sig = clock.commitment(*entry)
        row = book[name]
        if any(
            s["active_sha256"] != sig
            or s["last_repair"] != len(entry[2])
            or s["last_receipt"] + 1 != s["seal"]
            for s in row["seals"]
        ):
            raise ValueError("seal")
        return sig

    origin = json.loads(acquire.BOOK.read_bytes())["cases"]
    active = check(origin, KEY, arm)
    booked = json.loads(return_path.BOOK.read_bytes())["cases"]
    i, t, h = arm
    signs = [[] for _ in range(4)]
    for name, _, j, trial in return_path.load():
        check(booked, name, trial)
        ii, tt, hh = trial
        for key in ("faces", "level", "partners", "initial_loads", "ballots"):
            if ii[key] != i[key]:
                raise ValueError("opening")
        np.testing.assert_array_equal(front._words(ii)[:3], front._words(i)[:3])
        for field in t:
            np.testing.assert_array_equal(tt[field][:3], t[field][:3])
        unchanged = hh[:3].copy()
        signs[j].append(int(unchanged[2, 5]))
        unchanged[2, 5] = h[2, 5]
        np.testing.assert_array_equal(unchanged, h[:3])
    if signs != [[s] * 8 for s in (1, -1, -1, 1)]:
        raise ValueError("archived signs")
    audit = dict(
        key=KEY,
        active=active,
        receipts=[packet.digest(b) for b in (acquire.BOOK, return_path.BOOK)],
        receivers=[s["receiver"] for s in origin[KEY]["seals"]],
        signs=signs,
    )
    return (
        reader.layout(i),
        front._words(i)[:3],
        t["lab"][:3],
        t["lo"][:3],
        t["hi"][:3],
    ), audit


def adj(M):
    return M.conjugate().transpose()


def diag(values):
    return acb_mat(
        [[v if k == j else 0 for j in range(len(values))] for k, v in enumerate(values)]
    )


def frame(port, g):
    # Only these three axes occur in the L0 layout.
    row = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1)}[port]
    return [a / (1 + g**2).sqrt() for a in row]


def projectors(port):
    a = frame(port, (1 + arb(5).sqrt()) / 2)
    x, y, z = a
    skew = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    p = acb_mat(5, 5)
    q = acb_mat(5, 5)
    for k in range(3):
        for j in range(3):
            p[k, j] = acb(int(j == k) - a[k] * a[j], -skew[k][j]) / 2
    x, y, z = frame(port, (1 - arb(5).sqrt()) / 2)
    q[3, 3], q[4, 4] = (1 + z) / 2, (1 - z) / 2
    q[3, 4], q[4, 3] = acb(x, -y) / 2, acb(x, y) / 2
    return p, q


def pulse(pair, angle):
    p, q = pair
    a = acb(0, angle).exp() - 1
    return diag([1] * 5) + p * a + q * a.conjugate()


def advance(mesh, U, E, gains):
    """Loop derivative using each cyclic product in the relevant seam frame."""
    total = [acb_mat(5, 5) for _ in U]
    for _, ids, reverse in mesh.rings:
        for edges, flags in zip(ids, reverse, strict=True):
            v = [adj(U[e]) if b else U[e] for e, b in zip(edges, flags, strict=True)]
            for j, e in enumerate(edges):
                start = j + int(flags[j])
                W = diag([1] * 5)
                for factor in v[start:] + v[:start]:
                    W = factor * W
                total[e] += W * ((-1 if flags[j] else 1) * arb(6) / len(v))
    J = diag([acb(0, 1) / 3] * 3 + [-acb(0, 1) / 2] * 2)
    out, charges = [], []
    for e, W in enumerate(total):
        grad = (W - adj(W)) / 2
        grad -= diag([grad.trace() / 5] * 5)
        C = E[e] + J * int(gains[e]) - grad / 3
        out.append(U[e] * (C / 3).exp())
        charges.append(C)
    return out, charges


def path(m, w, lab, lo, hi):
    """Only ordered contact words, address chart and the two opening readings."""
    index = {tuple(row): k for k, row in enumerate(m.pair)}
    gains = front._gains(m, w, lab)
    q = {p: projectors(p) for p in set(m.port)}
    site = 3
    rotations = []
    for k in range(3):
        turns = [
            pulse(q[p], (arb(float(lo[k, e])) - arb(float(hi[k, e]))) / arb(12).sqrt())
            for e, p in enumerate(m.port)
        ]
        if k == 0:
            U = turns
            E = [acb_mat(5, 5) for _ in U]
        j = 0
        M = diag([1] * 5)
        route = [site]
        while j < 3:
            target = int(lab[k, site, j])
            e = index[min(site, target), max(site, target)]

            def directed(op):
                return op if site < target else adj(op)

            M = directed(turns[e]) * M
            if gains[k, e]:
                M = directed(U[e]) * M
                j = lab[k, target].tolist().index(site)
                site = target
                route.append(site)
            j += 1
        row = w[k, site]
        read = bool((row // 27 != row // 3 % 3).any() and row[-1] // 3 % 3 == 1)
        if route != PATH[k] or read != (k == 2):
            raise ValueError("different path or reset")
        rotations.append(M)
        if k < 2:
            U, E = advance(m, U, E, gains[k])
    if (lab[2, 5, -1], index[5, 15], gains[2, 21], m.port[21]) != (15, 21, 0, 0):
        raise ValueError("terminal appointment")
    return rotations


def evaluate(rotations, x):
    """Return z, the Jacobian of (Re z, Im z, sum), and four sign probabilities."""
    omega = arb.pi() / 6
    p = frame(1, (1 + arb(5).sqrt()) / 2)
    axis = acb_mat([[a * b for a in p] + [0, 0] for b in p] + [[0] * 5] * 2)
    perp = diag([1] * 3 + [0] * 2) - axis
    double = diag([0] * 3 + [1] * 2)
    rho = (3 + arb(5).sqrt()) / 2
    derivative = (perp + double * rho) * acb(0, -omega)
    start = acb_mat([[1], [0], [0], [1], [0]])
    columns = [start]
    for M, v in zip(rotations, x, strict=True):
        D = (
            axis
            + perp * acb(0, -omega * v).exp()
            + double * acb(0, -rho * omega * v).exp()
        )
        columns = [D * y for y in columns]
        columns.append(derivative * columns[0])
        columns = [M * y for y in columns]
    a, b = columns[0][0, 0], -acb(0, 1) * columns[0][3, 0]
    z = a.conjugate() * b
    dz = [
        col[0, 0].conjugate() * b - a.conjugate() * acb(0, 1) * col[3, 0]
        for col in columns[1:]
    ]
    J = arb_mat([[v.real for v in dz], [v.imag for v in dz], [1, 1, 1]])
    probs = [abs(a + b * c) ** 2 / 4 for c in (1, acb(0, 1), -1, acb(0, -1))]
    return z, J, probs


def check_root(ops):
    """Contraction proof on three increments around the alternate reading."""
    centre = [arb(s) for s in CENTRE]
    radius = arb("1e-8")
    box = [v + arb(0, radius) for v in centre]
    target, J0, nom = evaluate(ops, [1, 1, 1])
    v, J, _ = evaluate(ops, centre)
    z, Jbox, other = evaluate(ops, box)
    shift = arb_mat(
        [[(v - target).real], [(v - target).imag], [sum(centre) - arb(29) / 10]]
    )
    left = J.mid().inv().mid()
    remainder = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]]) - left * Jbox
    error = left * shift
    c = max(sum(abs(u).upper() for u in row) for row in remainder.tolist())
    b = max(abs(x).upper() for x in error.entries())
    if not b + radius * c < radius or left.det().contains(0) or J0.det().contains(0):
        raise ValueError("root uncertified")
    if not z.overlaps(target):
        raise ValueError("comparison")
    changed = [*ops[:2], pulse(projectors(0), 3 * arb.pi() / 2) * ops[-1]]
    check = evaluate(changed, [1, 1, 1])[2][3]
    alternative = evaluate(changed, box)[2][3]
    if not check < arb(".445") < alternative:
        raise ValueError("unresolved analyser")
    return dict(
        z=[ratio.bounds(target.real), ratio.bounds(target.imag)],
        det=ratio.bounds(J0.det()),
        probabilities=[ratio.bounds(p) for p in nom],
        alternative_intervals=[ratio.bounds(p) for p in other],
        alternative_centre=list(CENTRE),
        radius="1e-8",
        correction_upper=ratio.bounds(b)[1],
        contraction_upper=ratio.bounds(c)[1],
        shifted_phase_three=dict(
            nominal=ratio.bounds(check), alternative=ratio.bounds(alternative)
        ),
    )


def report():
    inp, receipt = delivered()
    with ctx.workprec(160):
        result = check_root(path(*inp))
    return dict(receipt=receipt, route=PATH, certificate=result)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
