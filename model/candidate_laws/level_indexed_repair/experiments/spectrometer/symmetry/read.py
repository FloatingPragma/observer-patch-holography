"""Compare the installed response with what the two confirmed contact books resolve."""

from hashlib import sha256
from itertools import combinations
import json
from math import exp, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from engine import Settlement, VERSION, prepare  # noqa: E402
import ports  # noqa: E402
import reference  # noqa: E402


def passages(b, h, cut):
    """One received excess with no prior spare, spent on the very next entry."""
    book = []
    for row in b.journal(h):
        book.append(row)
        if row["clock"]["credit"] == cut:
            break
    assert book[-1]["kind"] == "credit" and book[-1]["clock"]["credit"] == cut
    spare = book[0]["stock"] - 1
    table = np.zeros((3, 3), dtype=int)
    # Give the input and output readers independent dictionaries to start.
    labels = list(range(6))
    constraints, debits = [], []
    for i, row in enumerate(book[1:], 1):
        port = ports.GATEWAYS.index(row["gateway"])
        if row["kind"] == "debit":
            debits.append(port)
            spare -= 1
            assert spare >= 0
            continue
        if not spare and i + 1 < len(book) and book[i + 1]["kind"] == "debit":
            other = ports.GATEWAYS.index(book[i + 1]["gateway"])
            table[port, other] += 1
            left, right = labels[port], labels[3 + other]
            if left != right:
                labels = [left if x == right else x for x in labels]
                constraints.append(dict(
                    credit=row["clock"]["credit"], version=i,
                    arrival=row["gateway"], departure=book[i + 1]["gateway"],
                ))
        spare += 1
    assert all(j == (i + 1) % 3 for i, j in zip(debits, debits[1:]))
    return dict(
        observer=book[0]["owner"], confirmedCredit=int(cut),
        consecutiveDebitPairs=len(debits) - 1, reversePairs=0,
        isolatedPassages=int(table.sum()), inOutCounts=table.tolist(),
        independentTags=len(set(labels)), identifyingReceipts=constraints,
    )


def observations(stock, mute=False):
    opening = prepare(1, stock=stock, mute_fifth=mute)
    b = Settlement(opening).advance()
    # This executor uses no continuous port family. It can replay every mark.
    scalar = reference.run(opening)
    for key, data in scalar.items():
        assert np.array_equal(getattr(b, key), data), key
    readers = [
        passages(b, int(h), cut)
        for h, cut in zip((0, opening.bea), b.direct[2:4], strict=True)
    ]
    return dict(
        stock=stock, muteFifth=mute, history=b.fingerprint(),
        scalarFields=sorted(scalar), readers=readers,
    )


def multiply(x, y):
    """Exact product of integer matrices over Z[phi], phi² = 1 + phi."""
    a, b = x
    c, d = y
    return a @ c + b @ d, a @ d + b @ c + b @ d


def sectors():
    # Project onto the +sqrt(5) adjacency triplet in the odd antipodal space.
    eye = np.eye(12, dtype=np.int64)
    graph = np.zeros_like(eye)
    for i, ring in enumerate(ports.RINGS):
        graph[i, list(ring)] = 1
    odd = eye - eye[list(ports.OPPOSITE)]
    q1 = 5 * np.ones_like(eye), np.zeros_like(eye)
    q3 = 3 * odd @ (5 * eye - graph), 6 * odd @ graph
    q8 = 60 * eye - q1[0] - q3[0], -q3[1]
    assert np.array_equal(graph @ q3[0], -q3[0] + 2 * q3[1])
    assert np.array_equal(graph @ q3[1], 2 * q3[0] + q3[1])
    angular = ports.A[:, :12, :12], ports.B[:, :12, :12]
    assert all(not part.sum(axis=0).any() and not part.sum(axis=1).any() for part in angular)
    assert ports._rank_bound(*angular) == 11
    for dim, q in ((1, q1), (3, q3), (8, q8)):
        assert all(np.array_equal(t, t.T) for t in q)
        assert [t.trace() for t in q] == [60 * dim, 0]
        assert np.array_equal(multiply(q, q), [60 * t for t in q])
        assert np.array_equal(multiply(q, angular), multiply(angular, q))
    for p, q in combinations((q1, q3, q8), 2):
        assert all(not t.any() for t in multiply(p, q))
    # A real 3-dimensional skew matrix has one squared positive rate, given
    # by minus half the trace of its square. Q3 is 60 times its projector.
    square = multiply(angular, angular)
    trace = [np.trace(t, axis1=-2, axis2=-1) for t in multiply(q3, square)]
    assert (trace[0] == -240).all() and (trace[1] == -120).all()
    assert np.all(ports.A[:, 12, :12] == 1) and not ports.B[:, 12, :12].any()
    return dict(commandCentre=1, angularIdeals=[3, 8], tripletAdjacency="+sqrt(5)",
                realProbeBlocks=[2, 3, 8], tripletPositiveSquaredRateAsOnePhi=[2, 1])


def bracket_ranks(indices):
    """Lower bounds from iterated commutators. Same reduction as ports.py."""
    # The coefficient of a bracket [D(x),D(y)] is angular(x) @ y.
    angular = (ports.A[:, :12, :12] + 4 * ports.B[:, :12, :12]) % 11
    basis = list(np.eye(12, dtype=np.int64)[list(indices)])
    sizes = [len(basis)]
    for _ in range(4):
        products = [np.einsum("i,ijk,k->j", x, angular, y) % 11
                    for x, y in combinations(basis, 2)]
        pivots = {}
        for row in basis + products:
            for j, pivot in pivots.items():
                row = (row - row[j] * pivot) % 11
            nz = np.flatnonzero(row)
            if nz.size:
                j = nz[0]
                pivots[j] = row * pow(int(row[j]), -1, 11) % 11
        basis = list(pivots.values())
        sizes.append(len(basis))
        if sizes[-1] in (sizes[-2], 12):
            break
    return sizes


def controls():
    ranks = bracket_ranks(ports.GATEWAYS)
    assert ranks == [3, 6, 12]
    opposite = 0
    for i, j in combinations(range(12), 2):
        if ports.OPPOSITE[i] == j:
            assert not ports.A[i, :12, j].any() and not ports.B[i, :12, j].any()
            opposite += 1
        else:
            assert bracket_ranks([i, j])[-1] == 12
    assert opposite == 6
    # Order-sensitive calibration on ports 0 and 1.
    assert np.array_equal(ports.A[0, :12, 1], np.eye(12)[7] - np.eye(12)[5])
    assert not ports.B[0, :12, 1].any()
    a, b = ports.A[7] - ports.A[5], ports.B[7] - ports.B[5]
    norm = [int((a*a + b*b).sum()), int((2*a*b + b*b).sum())]
    assert norm == [44, 20] and (a[0, 1], b[0, 1]) == (-2, 0)

    # Same single-command eigenvalues and rank, all generators commuting.
    phi = (1 + np.sqrt(5)) / 2
    squares = [(3, -1), (2, 1), (2, 1), (3, 4), (12, 0)]
    rates = np.sqrt([u + v * phi for u, v in squares])
    base = np.r_[rates[::-1], np.zeros(3), -rates]
    rival = np.tile(base, (12, 1))
    for i in range(12):
        rival[i, [0, i]] = base[[i, 0]]
        observed = np.linalg.eigvalsh(-1j * ports.response(np.eye(12)[i]))
        assert np.max(abs(np.sort(rival[i]) - observed)) < 1e-12
    assert np.linalg.matrix_rank(rival) == 12
    # A forecast at a finite supplied exposure. The two matrix products
    # have opposite order. Their common zeroth and first terms cancel.
    t = 1 / 200
    rad = 2 * sqrt(12) * t
    assert exp(rad) * rad**3 / 3 < 0.000015
    pulses = []
    for i in (0, 1):
        w, v = np.linalg.eigh(-1j * ports.response(np.eye(12)[i]))
        pulses.append((v * np.exp(1j*t*w)) @ v.conj().T)
    x, y = pulses
    difference = (x @ y - y @ x)[0, 1]
    assert abs(difference + 2*t*t) < 0.000015
    return dict(
        gatewayBracketRanks=ranks, fullPairs=66-opposite, commutingOppositePairs=opposite,
        positiveSquaredRatesAsOnePhi=squares, zeroMultiplicity=3,
        commutator01NormSquaredAsOnePhi=norm, commutator01Entry01=-2,
        orderForecast=dict(exposure=t, entry01=round(float(difference.real), 12),
                           lower=-0.000065, upper=-0.000035, commuting=0),
        commutingControl=dict(rank=12, matchedSinglePortSpectra=12, commutator01Entry01=0),
    )


def run():
    ordinary, muted, changed = observations(4), observations(4, True), observations(2)
    assert ordinary["history"] != muted["history"] and ordinary["readers"] == muted["readers"]
    assert ordinary["readers"][1]["independentTags"] == 1
    assert changed["readers"][0]["independentTags"] == 1
    source = {name: sha256((ROOT / name).read_bytes()).hexdigest()
              for name in ("ports.py", "opening.py", "service.c", "engine.py", "reference.py")}
    return dict(
        law=VERSION, source=source, level=1, placement=1, handSeed=1477,
        ordinary=ordinary, muted=muted, changedGrant=changed,
        installed=ports.run(), decomposition=sectors(), calibration=controls(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep the checks enabled")
    result = run()
    if sys.argv[1:] == ["--verify"]:
        assert json.loads(json.dumps(result)) == json.loads((HERE / "receipt.json").read_text())
        print("Two confirmed books, scalar replay, calibration and controls agree.")
    else:
        print(json.dumps(result, indent=2))
