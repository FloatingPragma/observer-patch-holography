"""Independent exact three-word and adverse controls for the two-input test."""

from fractions import Fraction as F
import json
import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.twins import (
    measure as m,
)


def test_archive_and_controls():
    data = json.loads(m.OUT.read_bytes())
    assert m.run() == data
    for item, price, field in zip(
        data["positive_controls"], (F(1, 12), F(1, 8)), (0, F(1, 96)), strict=True
    ):
        assert (
            F(item["forward"]) - F(item["backward"]) - field
            == price
            == F(item["inferred"])
        )
    assert data["lower_rest_energy"] is None


def test_three_word_reader():
    # b,p,q. Build the probes directly rather than extract them from c1.
    j = s.eye(3).elementary_row_op("n<->m", row1=0, row2=1)
    v = s.Matrix([-1 - 3 * s.I, -1 - s.I, 2 * s.I]) / 4
    u = j * v
    assert s.simplify((u.H * v)[0]) == s.Rational(3, 4)

    def word(x):
        b, p, q = x
        return [abs(b) ** 2, abs(p + q) ** 2 / 2, abs(p - q) ** 2 / 2]

    data = json.loads(m.OUT.read_bytes())["probes"]
    for name, a, b in [("forward", v, u), ("backward", u, v)]:
        row = data[name]
        assert list(map(str, word(a))) == row["before"]
        assert list(map(str, word(b))) == row["after"]
        x, y, z = word(a)
        assert str(x * x + (y + z) ** 2) == row["mark_blank"]
        assert str(x * x + y * y + z * z) == row["mark_all"]
        assert str(sum(t * t for t in word(b))) == row["mark_after"]
        assert row["target"] == "1"
    assert [2 * (y - x) for x, y in zip(word(v), word(u), strict=True)] == [-1, 0, 1]


def test_minimal_length_in_gate_alphabet():
    # Exact Gaussian dyadics in b,p,q. Discard repeats only up to a common phase.
    def key(v):
        return min(
            tuple((x.real, x.imag) for x in w)
            for w in (tuple(g * z for z in v) for g in (1, -1, 1j, -1j))
        )

    states = {(1, 0, 0)}
    seen = set()
    for depth in range(11):
        successors = set()
        found = False
        for b, p, q in states:
            sig = key((b, p, q))
            if sig in seen:
                continue
            seen.add(sig)

            def norm(z):
                return z.real**2 + z.imag**2

            if (
                norm(b + q) == norm(p + q)
                and norm(b - q) != norm(p - q)
                and 2 * (b.conjugate() * p).real + norm(q) != 0
            ):
                found = True
            successors.add((p, b, q))
            for i in (1j, -1j):
                successors.add((b, p * i, q * i))
                successors.add(
                    (b, (p + q + i * (p - q)) / 2, (p + q - i * (p - q)) / 2)
                )
        assert found == (depth == 10)
        states = successors


def test_support_and_isolated_momentum():
    assert m.distance(0) == 0 and m.distance(1) == 1
    assert 0.061 < m.distance(1e-6) < 0.062
    pa, pb, d, t, lower, f, h = s.symbols("pa pb d t lower f h")
    # Eliminate all unknown momenta and the common support moment.
    equations = [
        pa - pb - d,
        pb - pa - d,
        t * pa - h - (lower + f) / 2,
        t * pb - h + (lower + f) / 2,
    ]
    assert s.solve(equations, [pa, pb, d, lower], dict=True)[0][lower] == -f
    # Equal endpoint momentum allows unequal advances if there is an impulse between cuts.
    assert m.advance(F(1, 12), F(0), F(0))["forward"] == "1/24"


def test_ordinary_image_on_both_signs():
    native = m.birth.pair.native
    rows = [r for r in native.columns() if r[0] == "repair"]
    assert len({tuple(r[1:3]) for r in rows}) == 49
    selected = [r for r in rows if r[-2] == 2]
    assert len(selected) == 4
    assert {tuple(r[1:3]) for r in selected} == {(native.D, native.V)}
    # Orthogonality of the order difference to the column, retaining both coins.
    assert sum(r[-1] ** 2 * (1 if r[4] == native.U else -1) for r in selected) == 0
    assert {tuple(r[3:6]) for r in selected} == {
        (native.L, native.U, 0),
        (native.U, native.L, 3),
    }
    # The two signs need incompatible stay-versus-move corrections.
    from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.advance import (
        measure as signed,
    )

    trials = json.loads(signed.OUT.read_bytes())["trials"]
    changes = [(F(t["move"][0]) ** 2 - F(t["stay"][0]) ** 2) / 36 for t in trials]
    assert sorted(changes) == [F(-1, 6), F(1, 6)]
    assert abs(changes[1] - changes[0]) / 4 == F(1, 12)
