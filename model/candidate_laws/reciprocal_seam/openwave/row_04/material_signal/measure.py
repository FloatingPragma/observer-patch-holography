"""Use two ordinary source settings to test one-bit recovery by a different pair."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from math import pi, log, sqrt, exp, cos, floor, ceil
from pathlib import Path

import numpy as np
import networkx as nx
from itertools import combinations
from ...row_13.released_field.complete_sphere import Meter

from ..both_parities import addresses as prior
from ..two_returns import measure as early

from ...check_readings import check

TOL = {
    k: 10
    for k in "response bias entangled floor mean two suppressed marked missing raw corrected".split()
}


HERE = Path(__file__).parent
FILE = HERE / "result.json"
src = prior.m.src
U = 10**10
pp = early.pp
N = 2**21
SEED = 2026121604
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])
ID = np.eye(2)
AXES = [X, Y, Z]
BANKS = 4 * (3 + 6)
SIGNS = np.array([1, -1])
PARITY = np.kron(SIGNS, SIGNS)
OUT = np.tile(SIGNS, 2)


def launch(a, b, rot, omega):
    """Matrix of traced-field overlaps after the local c1 translations."""
    x = np.array([0, 0, 1, 1])
    y = np.array([0, 1, 0, 1])
    D = x[:, None] * a + y[:, None] * b
    gamma = (rot - 1) * D
    phase = omega * (x ^ y) + np.sum(D.conj() * (rot * D), axis=1).imag
    power = np.sum(abs(gamma) ** 2, axis=1)
    M = gamma @ gamma.conj().T
    assert abs(M.imag).max() < 1e-11
    f = 1j * phase - power / 2
    return np.exp(f[:, None] + f.conj()[None, :] + M)


def prepare(gram, A):
    return gram * np.kron(A, (ID + X) / 2)


def frame(rho, s, bit=True):
    """Apply the one-bit correction in the requested detector frame."""
    H = (X + Z) / sqrt(2)
    turn = np.diag([1, -1j * s])
    out = np.zeros((2, 2), complex)
    for report in SIGNS:
        k = np.kron(
            np.array([[1, -1j * report * s]]) / sqrt(2),
            (Z if bit and report < 0 else ID) @ H @ turn,
        )
        out += k @ rho @ k.conj().T
    return out


def ev(rho, observable):
    return float(np.trace(rho @ observable).real)


def diag(rho, s):
    return np.array(
        [s * ev(rho, np.kron(Y, Z)), ev(rho, np.kron(X, X)), s * ev(rho, np.kron(Z, Y))]
    )


def transfer(G, s, bit=True):
    return np.array(
        [
            [ev(frame(prepare(G, P / 2), s, bit), T) for P in (ID, X, Y, Z)]
            for T in (ID, X, Y, Z)
        ]
    )


def metrics(G, s):
    R = transfer(G, s)
    assert np.allclose(R[0], [1, 0, 0, 0], atol=2e-13)
    assert abs(R[1:3, 0]).max() < 1e-13
    v = diag(G / 4, s)
    assert abs(v - np.diag(R)[1:]).max() < 1e-12
    price = abs(R[3, 0]) / 2
    F = np.trace(R) / 4
    assert F + 1e-13 >= (v[0] + v[2]) / 2
    return dict(
        response=pp(v),
        bias=pp(R[3, 0]),
        entangled=pp(F),
        floor=pp(max(0, F - price)),
        mean=pp((2 * F + 1) / 3),
        two=pp(max(0, (v[0] + v[2]) / 2 - price)),
    )


def joint(rho, A, B):
    P = np.array(
        [
            ev(rho, np.kron((ID + i * A) / 2, (ID + j * B) / 2))
            for i in SIGNS
            for j in SIGNS
        ]
    )
    assert min(P) > -1e-13 and abs(sum(P) - 1) < 1e-12
    return np.maximum(0, P)


def sample(G, s, rng):
    rho = G / 4
    # Two ordinary product settings. The second also supplies the bias.
    P = joint(rho, s * Y, Z)
    Q = joint(rho, Z, s * Y)
    a, b = [rng.multinomial(N, h) for h in [P, Q]]
    error = sqrt(2 * log(2 * BANKS / 0.01) / N)
    alpha = PARITY @ a / N
    gamma = PARITY @ b / N
    tau = OUT @ b / N
    lower = (alpha + gamma - abs(tau) - 3 * error) / 2
    checks = []
    for j, axis in enumerate(AXES):
        for v in SIGNS:
            tagged = prepare(G, (ID + axis * v) / 2)
            # The same sender sign for every question. Receiver uses its
            # own axis and keeps both reports, with no acceptance filter.
            p = joint(tagged, s * Y, [Z, s * X, s * Y][j])
            scores = PARITY if j < 2 else OUT
            assert abs(scores @ p - ev(frame(tagged, s), axis)) < 1e-12
            c = rng.multinomial(N, p)
            checks.append(c.tolist())
    observed = np.array(
        [(-1) ** i * (PARITY if i < 4 else OUT) @ c / N for i, c in enumerate(checks)]
    )
    return dict(
        ordinary=[a.tolist(), b.tolist()],
        confirmation=checks,
        lower=floor(lower * U),
        six=floor(U * ((1 + observed.mean() - error) / 2)),
    )


def envelope(a, b, price):
    # At the odd half-turn closest to the predicted maximum, both
    # partner-conditioned angles are close to a Y reading.
    cross = 2 * sum(abs(a * b))
    scores = []
    losses = []
    for d in (a, b):
        p = np.vdot(d, d).real
        dev = price / 24 + p + cross
        assert dev < pi / 2
        scores.append(exp(-2 * p) * cos(dev))
        losses.append((1 - cos(dev)) / 2)
    return floor(U * (sum(scores) - max(losses)) / 2)


def cover(t, f, contacts, price):
    # Every disjoint pair with no cross contact in any orientation.
    g = nx.Graph(t.seams)
    m = Meter(g)
    W = 3 * f.write.T
    first = []
    bridges = {t.seams.index(tuple(sorted(e))) for e in nx.bridges(g)}
    assert bridges == set(np.flatnonzero(np.linalg.norm(W, axis=1) < 1e-10))
    blocks = [
        {t.seams.index(tuple(sorted(e))) for e in g.subgraph(C).edges()}
        for C in nx.biconnected_components(g)
    ]
    assert sum(map(len, blocks)) == 105
    links = []
    zero = 0
    within = 0
    across = 0
    same = 0
    detune = []
    for i, j in combinations(range(len(t.seams)), 2):
        left_edge, r = t.seams[i], t.seams[j]
        if len(set(left_edge + r)) < 4:
            same += 1
            continue
        if any(g.has_edge(v, u) for v in left_edge for u in r):
            across += 1
            continue
        cross = m.exact[left_edge[0]] - m.exact[left_edge[1]]
        x = Fraction(cross[r[0]] - cross[r[1]], m.den)
        assert abs(float(x) + 4 * f.nu @ (W[i].conj() * W[j]).real) < 1e-10
        assert (not x) == bool({i, j} & bridges)
        if not x:
            zero += 1
            assert not any({i, j} <= b for b in blocks)
            continue
        # Use a narrow rational enclosure for pi when rounding the wait.
        k = Fraction(314159265358979323846, 10**20)
        n = round(6 * k / abs(x))
        assert round(6 * (k + Fraction(1, 10**20)) / abs(x)) == n
        bound = envelope(W[i], W[j], float(abs(x)))
        links.append((bound, n, i, j))
        within += n <= 262145
        # Independent local price subtraction leaves the symmetric phases.
        # Use the calibrated axes. No search over phase corrections or n.
        sign = 1 if x > 0 else -1
        G = launch(W[i], W[j], np.exp(1j * n * np.angle(f.phase)), float(x) * n / 12)
        mid = diag(G / 4, sign)
        cost = max(abs(ev(G / 4, np.kron(ID, Y))), abs(ev(G / 4, np.kron(Y, ID))))
        verified = floor(U * (mid[0] + mid[2] - cost) / 2)
        assert verified >= bound
        first.append((verified, n, i, j))
        if [list(left_edge), list(r)] == contacts:
            assert float(x) == price
            for replacement in [7, 0]:
                tips = [replacement, 23, 24, 15, 29, 35]
                bills = np.array(
                    [
                        [m.work((tips, [left, right])) for right in r]
                        for left in left_edge
                    ]
                )
                offset = np.asarray(bills - bills[0, 0], float)
                assert abs(offset[1, 1] - offset[0, 1] - offset[1, 0] - price) < 1e-13
                omega = n * price / 12
                shift = -n * offset.flatten() / 6 - np.array([0, omega, omega, 0])
                G = launch(W[i], W[j], f.phase**n, omega)
                z = np.exp(1j * shift)
                bad = metrics(G * np.outer(z, z.conj()), 1)
                detune.append(
                    dict(
                        first_tip=replacement,
                        prices=[str(b) for b in bills.flat],
                        raw=bad["mean"],
                        corrected=metrics(G, 1)["mean"],
                    )
                )
    assert len(links) + zero + same + across == 5460 and len(detune) == 2

    def describe(link):
        a, n, i, j = link
        return dict(contacts=[list(t.seams[i]), list(t.seams[j])], half=n, lower=a)

    return dict(
        shared=same,
        crossed=across,
        inactive=zero,
        active=len(links),
        within=within,
        earliest=describe(min(links, key=lambda z: z[1])),
        latest=describe(max(links, key=lambda z: z[1])),
        weakest=describe(min(links)),
        first=describe(min(first)),
        detuning=detune,
    )


def natural(t, f, contacts):
    """Only the archived launch locations and orientation enter here."""
    assert all(k == 1 for k in contacts.values())
    sites = list(contacts)
    idx = [t.seams.index(uv) for uv in sites]
    graph = nx.Graph(t.seams)
    m = Meter(graph)
    W = 3 * f.write[:, idx].T
    D = np.zeros((3, 80), int)
    for i, (u, v) in enumerate(sites):
        D[i, u], D[i, v] = 1, -1
    G = np.asarray((D @ m.exact @ D.T) / m.den, float)
    rows = []
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        n = round(6 * pi / abs(G[i, j]))
        s = 1 if G[i, j] > 0 else -1
        xy = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
        ds = xy @ W[[i, j]]
        rotation = f.phase**n
        shift = -n / 12 * (G[[i, j], [i, j]] + G[i, j])
        spectator = -n / 6 * G[[i, j], k]
        cases = []
        for use in (0, 1):
            interval = 1 if use else 2
            turns = np.rint(spectator / (pi * interval)).astype(int) * interval
            axis = -shift + (turns * pi - spectator) / 2
            total = np.zeros((4, 4), complex)
            for z in (0, 1):
                field = ds + z * W[k]
                addr = np.zeros((4, 3))
                addr[:, [i, j]] = xy
                addr[:, k] = z
                cost = ((addr @ G) * addr).sum(axis=1) / 2
                ph = -n * cost / 6 + xy @ (axis - pi * z * turns)
                # Run the incoming writes, undo the selected contributions.
                # Undoing the third common shift is a change of trace basis.
                for h in range(4):
                    for b in range(4):
                        overlap = early.characteristic(
                            rotation * field[h],
                            -field[h],
                            field[b],
                            -rotation * field[b],
                        )[0]
                        total[h, b] += np.exp(1j * (ph[h] - ph[b])) * overlap / 2
            direct = metrics(total, s)
            flipped = metrics(total[np.ix_([0, 2, 1, 3], [0, 2, 1, 3])], s)
            cases.append(
                dict(
                    turns=turns.tolist(),
                    axis=pp(axis),
                    response=direct["response"],
                    bias=[direct["bias"], flipped["bias"]],
                    two=min(direct["two"], flipped["two"]),
                    mean=direct["mean"],
                )
            )
        rows.append(
            dict(positions=[i, j, k], age=n, sign=s, unread=cases[0], reported=cases[1])
        )
    return dict(sites=[list(z) for z in sites], indices=idx, cost=pp(G), rows=rows)


def run(mounted=False):
    old = json.loads(prior.FILE.read_bytes())
    prices = json.loads(early.FILE.read_bytes())
    t, c, area, _, locations, sha = src.chart(1, mounted)
    for record in (old, prices):
        assert (
            record["manifest_sha256"] == src.PINS[0] and record["archive_sha256"] == sha
        )
    f = prior.m.clock.local.Field(c.toarray(), area, t.seams, 1)
    contacts = prices["contacts"]
    a, b = 3 * f.write[:, [t.seams.index(tuple(x)) for x in contacts]].T
    np.testing.assert_allclose(
        pp(abs(np.array([a, b])) ** 2), prices["power"], atol=1, rtol=0
    )
    np.testing.assert_allclose(pp((a.conj() * b).real), prices["cross"], atol=1, rtol=0)
    price = float(Fraction(prices["clock_price"]))
    assert abs(price + 4 * f.nu @ (a.conj() * b).real) < 1e-11
    half = round(6 * pi / price)
    assert half == prices["half"]
    data = []
    rng = np.random.default_rng(SEED)
    for reverse in (False, True):
        for s in (1, -1):
            A, B = (s * b, a) if reverse else (a, s * b)
            rows = []
            for prev in prices["rows"]:
                if prev["sign"] != s:
                    continue
                n = prev["age"]
                rot = f.phase**n
                omega = s * n * price / 12
                G = launch(A, B, rot, omega)
                q = metrics(G, s)
                assert (
                    abs(
                        np.array(q["response"][::2])
                        - np.array(prev["vacuum"])[:: (-1 if reverse else 1)]
                    ).max()
                    <= 2
                )
                rows.append(dict(age=n, **q))
                if n == half:
                    counts = sample(G, s, rng)
                    no_bill = metrics(launch(A, B, rot, 0), s)
                    marked = metrics(G * np.kron(ID, np.ones((2, 2))), s)
                    missing = transfer(G, s, False)
                    assert abs(missing[:, 1:3]).max() < 1e-13
                    controls = dict(
                        suppressed=no_bill["mean"],
                        marked=marked["mean"],
                        missing=pp((np.trace(missing) / 2 + 1) / 3),
                    )
            data.append(
                dict(
                    sender=contacts[int(reverse)],
                    sign=s,
                    rows=rows,
                    **counts,
                    **controls,
                )
            )
    return dict(
        release=old["release"],
        archive_sha256=sha,
        manifest_sha256=src.PINS[0],
        prior_sha256=src.digest(prior.FILE),
        calibration_sha256=src.digest(early.FILE),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        contacts=contacts,
        half=half,
        full=prices["full"],
        clock_price=prices["clock_price"],
        seed=SEED,
        trials=N,
        means=BANKS,
        unit=U,
        tolerance=ceil(U * sqrt(2 * log(2 * BANKS / 0.01) / N)),
        envelope=envelope(a, b, price),
        cases=data,
        ordinary=natural(t, f, locations),
        cover=cover(t, f, contacts, price),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    ans = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(ans, indent=2) + "\n")
    check(ans, json.loads(FILE.read_bytes()), TOL)
    print(ans["envelope"], ans["tolerance"])
    for c in ans["cases"]:
        print(
            [c[k] for k in ("sign", "lower", "six", "suppressed", "marked", "missing")]
        )
        print(next(r for r in c["rows"] if r["age"] == ans["half"]))
