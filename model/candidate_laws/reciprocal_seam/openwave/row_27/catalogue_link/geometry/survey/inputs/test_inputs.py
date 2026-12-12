from fractions import Fraction as Q
import json
from sympy import Matrix, zeros
from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_held_combination():
    p, w, _, _ = r.j.channel.launch()
    a = r.columns(p, w)
    x = r.vol.X * a
    y = r.vol.ALT * a
    # Active arms all receive the same field transfer per signed write.
    for v in [Matrix([1, 0, 1, 0]), Matrix([0, 2, -1, 0]), Matrix([1, 1, 1, -1])]:
        assert (x - y) * v == -v[3] * r.ELL
        assert r.vol.Z * x * v == r.vol.Z * y * v
    for reader in (x, y):
        assert reader[:, :2].rank() == 2
        assert reader[:, :3].rank() == 3
    recovered = x[:, :3].inv() * (y[:, 3] - x[:, 3])
    assert recovered == Matrix([-1302, Q(1539, 2), -Q(27, 2)])
    z = x.col_join(r.TAG * a)
    assert z.det() != 0
    for k in range(4):
        assert z.inv() * z[:, k] == Matrix.eye(4)[:, k]


def test_one_remote_writer_cannot_supply_third_direction():
    p, w, _, _ = r.j.channel.launch()
    # The recorded patch bounds propagation through two advances.
    C = Matrix(r.hand.s.bridge.paths.r.incidence(p).tolist())
    v = C[:, 0] - C[:, 1]
    selector = zeros(1, C.rows)
    selector[4] = 1
    selector[10] = selector[23] = -1
    inputs = 0
    for i in range(C.rows):
        if any(C[i, k] for k in [0, 1, 3]):
            continue
        e = Matrix(r.impulse(p, i))
        assert (selector * e)[0] == 0 == v.dot(e)
        inputs += 1
    assert inputs > 10
    for count in (0, 1, 2):
        y = list(r.hand.trace(p, w))[count]
        assert (selector * Matrix(y))[0] == v.dot(Matrix(y)) == 0
