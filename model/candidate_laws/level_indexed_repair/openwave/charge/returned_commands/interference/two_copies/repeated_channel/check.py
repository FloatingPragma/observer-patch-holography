"""Check the archived contrast and exact predictions for a fixed binary channel."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ZERO = (F(0), F(0))
ONE = (F(1), F(0))
HALF = F(1, 2)


def times(u, v):
    a, b = u
    c, d = v
    return a * c - b * d, a * d + b * c


def conj(z):
    return z[0], -z[1]


def density(p, c):
    return [[(p, 0), c], [conj(c), (1 - p, 0)]]


def drive(rho, lam):
    return density(rho[0][0][0], times(rho[0][1], lam))


def count(left, right, z):
    # Matrix trace of E(rho_L ⊗ rho_R) on the supported 01,10 block.
    sectors = ((0, 1), (1, 0))
    effect = [[(HALF, 0), z], [conj(z), (HALF, 0)]]
    terms = []
    for i, (a, b) in enumerate(sectors):
        for j, (c, d) in enumerate(sectors):
            terms.append(times(effect[i][j], times(left[c][a], right[d][b])))
    assert sum(z[1] for z in terms) == 0
    probability = sum(z[0] for z in terms)
    assert 0 <= probability <= 1
    return probability


def measured(p, c, z, commands):
    base = density(p, c)
    driven = base
    rates = [count(base, base, z)]
    for lam in commands:
        driven = drive(driven, lam)
        rates.append((count(base, driven, z) + count(driven, base, z)) / 2)
    return rates


def infer(rates, p):
    variance = p * (1 - p)
    contrast = variance - rates[0]
    assert contrast > 0
    a, b = ((variance - q) / contrast for q in rates[1:3])
    assert 2 * a * a - 1 <= b <= a * a
    radius2 = 2 * a * a - b
    seq = [F(1), a, b]
    for _ in rates[3:]:
        seq.append(2 * a * seq[-1] - radius2 * seq[-2])
    assert rates[3:] == [variance - contrast * s for s in seq[3:]]
    return a, a * a - b, radius2


def archive():
    original = run_path(str(HERE.parent / "read.py"))
    data = original["books"](HERE.parent / "books.json.gz")
    doors = {int(s): xs for s, xs in data["doors"].items()}
    decode = run_path(str(original["EXCHANGE"] / "read.py"))["decode"]

    def book(arm, opening, bits):
        shot = data["shots"][f"{arm}/{opening}/{bits}"]
        local, _, _ = decode(shot, doors, 653)
        return local

    correct = 0
    for arm, expected_gain in (("primary", HALF), ("held", F(3, 4))):
        outlet_counts = []
        for opening in original["WORDS"]:
            # In an 11 calibration only read the OTHER outlet's number of payments.
            reference = book(arm, opening, "11")[1311]
            count1311 = sum(r[:2] == (False, 1306) for r in reference)
            split = count1311 == 1
            outlet_counts.append(count1311)
            for bits in ("12", "21", "22"):
                local = book(arm, opening, bits)
                merger = local[1676][:3]
                assert [r[:2] for r in merger[:2]] == [(True, 1679), (True, 1689)]
                assert not merger[2][0] and merger[2][2] == merger[0][2] | merger[1][2]
                forecast = split and merger[2][2] == 3
                # Compare only now to the enrolled target's locally closed ticket.
                target = local[1301]
                assert all(r[:2] == (True, 1394) for r in target[-2:])
                sales = [r for r in target[:-2] if r[:2] == (False, 1306)]
                assert forecast == (len(sales) == 1 and sales[0][2] == 3)
                correct += 1
        expected_counts = [0, 2, 1, 1] if arm == "primary" else [0, 1, 1, 1]
        assert outlet_counts == expected_counts
        assert F(outlet_counts.count(1), len(outlet_counts)) == expected_gain
    assert correct == 24
    # Reread the original four-cell calibration, including the native local close.
    panel = original["read_book"]()
    p = HALF
    variance = p * (1 - p)
    independent_rate = sum(panel["primary"].values()) / 4
    assert independent_rate == variance
    assert sum(panel["held"].values()) / 4 == F(3, 8)
    copied = (panel["primary"]["11"] + panel["primary"]["22"]) / 2
    opposite = (panel["primary"]["12"] + panel["primary"]["21"]) / 2
    return correct, len(original["WORDS"]), independent_rate, copied, opposite


def matrix_checks():
    # Non-real detector responses test the need to interchange the driven port.
    sources = [(HALF, (HALF, 0)), (F(1, 3), (F(1, 5), F(1, 4)))]
    meters = [(-HALF, 0), (F(-3, 10), F(2, 5)), (F(-1, 5), F(1, 6))]
    factors = [
        (F(i, 10), F(j, 10))
        for i, j in product(range(-10, 11), repeat=2)
        if i * i + j * j <= 100
    ]
    for (p, c), z, lam in product(sources, meters, factors):
        rates = measured(p, c, z, [lam] * 4)
        a, imag2, radius2 = infer(rates, p)
        assert (a, imag2, radius2) == (lam[0], lam[1] ** 2, sum(t * t for t in lam))
        if rates[2] == rates[0] and rates[1] != rates[0]:
            assert lam == (-1, 0)
    return len(sources) * len(meters) * len(factors)


def controls():
    # Reserve uses three and four. The first-use rates match exactly for these channels.
    def arm(lam):
        return measured(HALF, (HALF, 0), (-HALF, 0), [lam] * 4)

    unitary, damping = arm((F(-3, 5), F(4, 5))), arm((F(-3, 5), F(0)))
    assert unitary == [0, F(2, 5), F(8, 25), F(2, 125), F(576, 1250)]
    assert damping == [0, F(2, 5), F(4, 25), F(38, 125), F(136, 625)]
    assert infer(unitary, HALF)[-1] == 1
    assert infer(damping, HALF)[-1] == F(9, 25)
    # These are different uses in the same arm; it is the stationarity control.
    minus = (-1, 0)
    changing = measured(HALF, (HALF, 0), (-HALF, 0), [minus, minus, ONE])
    assert changing == [0, HALF, 0, 0]
    assert changing[:3] == arm(minus)[:3]
    assert changing[3] != arm(minus)[3]
    # A quarter-turn followed by its inverse buys a complete echo with a changed first reading.
    reversing = measured(HALF, (HALF, 0), (-HALF, 0), [(0, 1), (0, -1)])
    assert reversing == [0, F(1, 4), 0]
    # Its normalized a=0, b=1 violates b <= a² for any fixed channel in scope.

    # Measure the X sign and prepare the opposite sign: the input X expectation
    # is 2 Re c. Averaging the prepared outputs gives populations 1/2 and
    # coherence -Re c. This fixed, irreversible channel reproduces every echo
    # of the chosen plus source; either sharp Z calibration catches it.
    def flip_measured_sign(rho):
        return density(HALF, (-rho[0][1][0], 0))

    plus = density(HALF, (HALF, 0))
    driven = plus
    x_rates = []
    for _ in range(5):
        x_rates.append(count(plus, driven, (-HALF, 0)))
        driven = flip_measured_sign(driven)
    assert x_rates == arm(minus)
    for p in (F(0), F(1)):
        assert flip_measured_sign(density(p, ZERO)) == density(HALF, ZERO)
    return unitary, damping, changing


def replay(native, controls):
    correct, openings, independent, copied, opposite = native
    unitary, damped, _ = controls
    half = measured(HALF, (HALF, 0), (-HALF, 0), [(-1, 0)] * 2)
    expected = [
        [f"{correct}/24", str(openings)],
        [str(rate) for rate in (independent, copied, opposite)],
        [str(rate) for rate in half[1:]],
        [str(unitary[3]), str(damped[3])],
    ]
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("repeated-channel-half-turn", ["OW-01"])
    for frame, values in zip(deck["frames"], expected, strict=True):
        assert [item["value"] for item in frame["values"]] == values
        assert (HERE / frame["evidence"]).is_file()
        assert all(
            frame[field]
            for field in ("label", "substrate", "observer", "clock", "reading")
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    native = archive()
    tests = controls()
    replay(native, tests)
    print(f"Archived independent rate at 1301 = {native[2]} (zero contrast).")
    print(
        "1311's one-mark calibration and 1676's first issue predict 24/24 reserved 1301 readings."
    )
    print(f"Checked {matrix_checks()} exact source/detector/channel combinations.")
    for label, row in zip(("unitary", "damped", "changing"), tests, strict=True):
        print(label, " ".join(map(str, row)))
