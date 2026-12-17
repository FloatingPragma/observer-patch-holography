"""Challenge sign, timing, full laws and the input contract."""

import cmath
from copy import deepcopy
from fractions import Fraction as F

import pytest

from . import phase_localization as p
from . import verify_phase_localization as v


@pytest.fixture(scope="module")
def result():
    data = v.load(p.OUT)
    v.compare(data, v.reconstruct())
    return data


def test_native_and_exclusive_write(tmp_path):
    data = p.build()
    destination = tmp_path / "receipt"
    p.save(data, destination)
    assert destination.read_bytes() == p.OUT.read_bytes()
    with pytest.raises(FileExistsError):
        p.save({}, destination)
    assert destination.read_bytes() == p.OUT.read_bytes()
    for bad in (float("inf"), float("nan"), 1 + 2*p.TOL):
        with pytest.raises(ArithmeticError):
            p.close(bad, 1)


def test_timing_and_phase(result):
    expected = [
        (3, F(5, 8), F(1, 2), F(1, 2), F(263, 512)),
        (7, F(1, 2), F(9, 16), F(1, 2), F(67, 128)),
        (3, F(17, 32), F(1, 2), F(129, 256), F(635, 1024)),
        (7, F(1, 2), F(1, 2), F(9, 16), F(9, 16)),
    ]
    for item, target in zip(result["two"]["witnesses"], expected, strict=True):
        rows = item["registered"]
        assert rows == item["late"]
        assert rows[:7] == item["early"][:7]
        first = next(t for t, r in enumerate(rows) if r["laws"][0] != r["laws"][1])
        real, imag = (F(s[2], v.TWO) for s in rows[3]["success"])
        left, right, joint = (F(s, v.TWO) for s in rows[7]["success"][0])
        assert (first, real, imag, left, joint) == target
        assert right == F(1, 2)
        assert all(r == rows[3] for r in rows[4:7])
        reverse = v.replay(item["words"][::-1], result["instrument"]["exchange"]["registered"], 2)
        for t, r in enumerate(reverse):
            assert r["laws"] == [rows[t]["laws"][i] for i in (0, 1, 3, 2, 4)]


def test_effect_and_rules(result):
    item = result["two"]["witnesses"][3]
    for arm, expected, scores in [
        ("registered", [-1, -15, 1, 15], (F(9, 16), F(71, 128))),
        ("early", [8, -8, -8, 8], (F(1, 2), F(9, 16))),
    ]:
        plus, minus = item[arm][7]["laws"][:2]
        delta = [F(x-y, v.TWO) for x, y in zip(plus, minus)]
        assert [x*128 for x in delta] == expected
        for indices, score in zip(((2, 3), (0, 3)), scores):
            assert (1 + sum(delta[i] for i in indices))/2 == score


def test_census(result):
    cases = result["two"]["census7"][3]
    ties, marginal = [], 0
    assert len(cases) == 40
    for case in cases:
        l, r, joint = case["registered"]["success"][0]
        a, b, early = case["early"]["success"][0]
        assert min(l, joint, early) > v.TWO//2 == r == a == b
        marginal += l == joint
        if joint == early:
            ties.append(case["words"])
    assert marginal == 30
    assert len(ties) == 2 and ties[0] == ["1211212212", "1212121212"]
    assert sorted(w.translate(str.maketrans("12", "21")) for w in ties[0]) == ties[1]


def test_transfer(result):
    t = result["transfer"]
    full = t["full"]
    assert full["late"] == full["registered"]
    assert full["early"][:7] == full["registered"][:7]
    left, right, joint = full["registered"][-1]["success"][0]
    a, b, early = full["early"][-1]["success"][0]
    half = v.FIVE//2
    assert right == half == a == b
    assert joint-1 > left > half+1
    assert (early-joint-1)*10**6 > v.FIVE
    free = t["price_free"]
    assert free["registered"][7]["success"][0] == [half, half, 537*v.FIVE//1024]
    assert free["early"][7]["success"][0] == [half, half, 281*v.FIVE//512]


def test_branch_tag_erases_contrast(result):
    case = result["two"]["witnesses"][3]
    sector, info = p.instrument()
    for z in (1, -1, 1j, -1j):
        state = p.primary(case["words"], info["link_order"], z)
        tagged = {(w, f, tape + (j,)): amp
                  for j, ((w, f, tape), amp) in enumerate(state.items())}
        out = p.v5.distribution(p.v5.release(tagged, sector.edges, 7))
        law = [0.0]*4
        for (w, _), prob in out.items():
            law[2*(w[p.INDEX[0]]-1)+w[p.INDEX[9]]-1] += prob
        p.close(law, [x/v.TWO for x in case["registered"][7]["laws"][4]])


def test_cones_and_quadrature(result):
    calendar = result["instrument"]["exchange"]["registered"]

    def cone(site, stop):
        sites = {site}
        for layer in reversed(calendar[:stop]):
            for b in layer:
                if {b, b+1} & sites:
                    sites.update((b, b+1))
        return sites

    for n, last, first in [(2, 0, 9), (3, 3, 6), (7, 7, 5)]:
        assert cone(0, n) == set(range(last+1))
        assert cone(9, n) == set(range(first, 10))
    for k, expected in enumerate([(0, 16), (8, -8), (0, 8)]):
        pair = result["two"]["witnesses"][k]["words"]
        for sl, bonds, end, sign in [(slice(4), [2, 1, 0], 0, 1),
                                     (slice(6, 10), [0, 1, 2], -1, -1)]:
            x, y = ({w[sl]: (1, 0)} for w in pair)
            for bond in bonds:
                x, y = (v.advance(col, [bond], False) for col in (x, y))
            total = sum(complex(*x[w]).conjugate()*complex(*y[w])
                        for w in x.keys() & y.keys() if w[end] == "1")
            assert total == sign*complex(*expected)


def test_mutations(result, tmp_path):
    def reject(path, value):
        corrupt = deepcopy(result)
        target = corrupt
        for k in path[:-1]:
            target = target[k]
        target[path[-1]] = value
        with pytest.raises(ValueError):
            v.compare(corrupt, result)

    info = result["instrument"]
    turns = info["exchange"]["registered"]
    for arm, calendar in [
        ("registered", turns[1:] + turns[:1]),
        ("early", turns[:2] + [[4, 0]] + turns[3:]),
        ("early", info["exchange"]["late"]),
        ("late", turns),
    ]:
        reject(["instrument", "exchange", arm], calendar)
    reject(["instrument", "electric", 2], [i for i in range(9) if i != 4])
    reject(["instrument", "owner_indices"], list(range(10)))
    reject(["instrument", "sha256", "dynamics.py"], "0"*64)
    reject(["instrument", "campaign", "shot"], False)
    reject(["transfer", "words", 0], "352121543")
    reject(["two", "denominator"], 2*v.TWO)
    reject(["transfer", "full", "registered"], result["transfer"]["price_free"]["registered"])
    path = ["two", "witnesses", 1, "registered", 3, "laws"]
    laws = result["two"]["witnesses"][1]["registered"][3]["laws"]
    reject(path, [laws[i] for i in (0, 1, 3, 2, 4)])
    # Preserve mass, signed effects, mixture identities and every score.
    reject(path, [[x+1, y-1, a, b] for x, y, a, b in laws])
    with pytest.raises(ValueError):
        v.compare({**result, "extra": 0}, result)
    bad = tmp_path / "duplicate"
    bad.write_text('{"laws": [], "laws": []}')
    with pytest.raises(ValueError, match="duplicate"):
        v.load(bad)


def test_changed_instruments_and_prior(result):
    item = result["two"]["witnesses"][3]
    calendars = result["instrument"]["exchange"]
    c = calendars["registered"]
    shifted = c[1:] + [[3]]
    wrong_bond = c[:2] + [[4, 0]] + c[3:]
    for turns, score in [(shifted, F(33, 64)), (wrong_bond, F(73, 128))]:
        record = v.replay(item["words"], turns, 2)[-1]
        assert F(record["success"][0][2], v.TWO) == score
    for arm, prior_score, later in [
        ("registered", F(2533, 4096), F(2263, 4096)),
        ("early", F(3, 5), F(9519, 16384)),
    ]:
        plus, minus = item[arm][7]["laws"][:2]
        assert F(sum(max(2*x, 3*y) for x, y in zip(plus, minus)), 5*v.TWO) == prior_score
        # Separate two-colour diagnostic at the next endpoint visit.
        rows = v.replay(item["words"], calendars[arm] + [[3]] + c[:3], 2)
        assert F(rows[11]["success"][0][2], v.TWO) == later


def test_wait_is_paid_even_when_every_exchange_is_paused():
    # The last idle phase can be invisible in all terminal probabilities.
    pair = ("3452121543", "3451212543")
    price = sum(e*e for e in p.cuts(pair[0])[:-1])/108
    for w in pair:
        state = {w: (v.SCALE, 0)}
        for count in range(1, 8):
            state = v.advance(state, [], True)
            assert list(state) == [w]
            p.close(complex(*state[w])/v.SCALE, cmath.exp(-1j*price*count))
