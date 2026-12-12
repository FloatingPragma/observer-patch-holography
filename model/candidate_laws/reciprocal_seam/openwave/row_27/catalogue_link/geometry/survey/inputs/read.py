"""Free and local message directions at the same six receiver taps."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.volume import (
    read as vol,
)
from ..late import read as hand

HERE = Path(__file__).resolve().parent
j = vol.joint
TAG = Matrix([[0, 0, 0, 0, -1, 1]])
ELL = Matrix([1, 0, -Q(1, 2)])
R = Matrix([[1, -1, -1]])


def impulse(p, k):
    return [int(i == k) for i in range(len(p["taps"]))]


def columns(p, w):
    def at(e):
        return [Matrix([x[i] for i in j.OUT]) for x in hand.trace(p, e)]

    a, b, c = at(w)
    d, e, _ = at(impulse(p, 0))
    f, g, _ = at(impulse(p, 22))
    assert not any(a) and not any(d)
    assert TAG * f == TAG * g == Matrix([-1])
    return Matrix.hstack(b, c, e, g)


def run():
    raw = (vol.HERE / "readings.json").read_bytes()
    document = json.loads(raw)
    assert document == vol.run()
    p, w, _, _ = j.channel.launch()
    # A and B have distinct exchange signs. Divide each shift by the known signed write.
    writes = {}
    for k in (0, 22):
        endpoints = p["taps"][k][:4:3]
        writes[k] = [
            hand.s.swap_term(*(1 if i in cols else 4 for i in endpoints)).flux
            for cols in hand.s.MATCHED
        ]
    assert writes == {0: [1, -1, 1], 22: [0, -1, 0]}
    raw_gain = columns(p, w)
    x, y = vol.X * raw_gain, vol.ALT * raw_gain
    assert x[:, :3] == y[:, :3] and x[:, :3].det() == Q(1, 2368521)
    assert R * x[:, :3] == Matrix([[0, 0, -Q(1, 9)]])
    assert y[:, 3] - x[:, 3] == ELL
    assert vol.Z * x == vol.Z * y and vol.Z * ELL == Matrix([0])
    assert TAG * raw_gain == Matrix([[0, 0, 0, -1]])
    full = x.col_join(TAG * raw_gain)
    assert full.det() == -Q(1, 2368521)
    # The full response remains invertible with the held reader.
    assert y.col_join(TAG * raw_gain).det() == full.det()
    assert vol.ALT.col_join(TAG).rank() == 4
    assert (vol.X.col_join(TAG)).rank() == 4
    # All receiver differences within a face pair are constants of the free update.
    C = hand.s.bridge.paths.r.incidence(p).tolist()
    assert C[7] == C[10] == C[11] and C[22] == C[23]
    # Free pilots through a single exterior face have a second constraint.
    compact = Matrix([v[0] - v[1] for v in C])
    q = Matrix([int(i == 4) - int(i == 10) - int(i == 23) for i in range(len(w))])

    def K(v):
        return 9 * (v - Matrix(j.p.send.step(p, list(v))))

    assert K(q) == compact and K(compact) == 6 * compact
    assert q.dot(Matrix(w)) == compact.dot(Matrix(w)) == 0
    # Classical charges are present before the preparation, independent of the service.
    _, edges = j.setup()
    book, _ = j.field(edges)
    codes = Matrix(
        [book[tuple(sorted(k - j.base for k in c))][:6] for c in hand.s.MATCHED]
    ).T
    assert TAG * codes == Matrix([[0, 0, 1]])
    assert (vol.X - vol.ALT) * codes == ELL * TAG * codes
    assert vol.X * codes * Matrix([1, -2, 1]) == ELL
    assert vol.ALT * codes * Matrix([1, -2, 1]) == Matrix([0, 0, 0])
    return dict(
        manifest_sha256=j.p.send.m.PIN,
        volume_sha256=sha256(raw).hexdigest(),
        writes={str(i): v for i, v in writes.items()},
        labels=["77341 one", "77341 two", "tap 0 one", "tap 22 one"],
        rank_three=str(x[:, :3].det()),
        rank_four=str(full.det()),
        mean_reader=vol.pair.pack(x),
        held_reader=vol.pair.pack(y),
        tag=vol.pair.pack(TAG * raw_gain),
        fourth_prediction_difference=vol.pair.pack(
            x[:, :3].inv() * (y[:, 3] - x[:, 3])
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep all replay assertions enabled")
    print(json.dumps(run(), indent=2))
