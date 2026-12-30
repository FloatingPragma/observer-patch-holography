"""Read both sides of each priced job, its local bill, and the four calibration standards."""

from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
METER = PI / "energy/rest_pair/optical_x/mobile_meter/single_redemption"
R = run_path(str(METER / "read.py"))
CREW, OUT = tuple(R["CREW"]), tuple(R["OUT"])
C, N, T, M, Z, P, W, Y = CREW
DONORS, SCORED = R["DONORS"], set(R["SCORED"])
SITES = {
    "T": T,
    "Z": Z,
    "C": C,
    "N": N,
    "P": P,
    "W": W,
    "Y": Y,
    "shared": 33363974,
    "west": 32670726,
    "east": 32676864,
}


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def vec_value(prices, signs):
    return sum(n * sign for n, sign in zip(prices, signs, strict=True))


def calibration():
    """Use only the four old calibration purchases, withholding P and Y."""
    old, _ = R["standards"]()
    h = {u: [old[u][v] for v in OUT] for u in (T, Z, C, N)}
    qualified = []
    for sign in product((-1, 0, 1), repeat=len(OUT)):
        t = vec_value(h[T], sign)
        if (
            t > 0
            and t == vec_value(h[Z], sign)
            and not any(vec_value(h[u], sign) for u in (C, N))
        ):
            qualified.append(sign)
    assert len(qualified) == 6
    selected = min(qualified, key=lambda sign: (sum(bool(d) for d in sign), sign))
    assert selected == (-1, 0, 0, 1, -1, -1, 0, 0, 1)
    assert all(vec_value(h[T], sign) == 274 for sign in qualified)
    counts, _ = R["S"]["certify"]()
    for sign in qualified:
        gains = [
            Fraction(3 * sum(row[v] * g for v, g in zip(OUT, sign)), 2466)
            for row in (counts[u] for u in CREW)
        ]
        assert gains == [0, 0, 1, -2, 1, 0, -1, 0]
        assert sign[OUT.index(33363974)] == 0
        assert sign[OUT.index(32670726)] + sign[OUT.index(32676864)] == -1
    return qualified, selected


def pooled_panels():
    """Raw integer job multiplicities on independent panels with a pooled T scale."""
    # These local door relations imply the divisibility lower bounds:
    # g_Z=3t, g_A=3p-y, g_W1+g_W2=-3(t+p), g_Y1+g_Y2=3y-p,
    # when the four stock standards C=N=0 and T=Z=t have been imposed.
    crew = set(CREW)
    peers = R["G"]["PEERS"]
    assert set(peers(Z)) == {C, N, 33358340}
    assert set(peers(P)) == {N, Y, 33363974}
    assert set(peers(N)) == {P, W, Z}
    assert set(peers(W)) == {N, 32670726, 32676864}
    assert set(peers(Y)) == {P, 32674305, 33360903}
    counts, _ = R["S"]["certify"]()
    g4 = (0, -4, 0, 3, -3, -3, -4, 0, 3)
    g6 = (-4, 2, -5, 6, -6, -6, 0, 2, 4)
    for expected_p, expected_y, weights, scale in (
        (-1, -3, g4, 1),
        (Fraction(1, 2), Fraction(1, 2), g6, 2),
    ):
        values = {
            u: Fraction(sum(row[v] * d for v, d in zip(OUT, weights)), 2466)
            for u, row in counts.items()
        }
        assert [values[u] for u in (T, Z, C, N)] == [scale, scale, 0, 0]
        assert (values[P], values[Y]) == (scale * expected_p, scale * expected_y)
        for u in crew:
            joint = values | dict(zip(OUT, weights))
            assert 3 * values[u] == sum(joint[v] for v in peers(u))
    return g4, g6


def verify_trial(row, graph, admission):
    """Replay the actual worker and cashier ticket sequences and fallback bids."""
    initial = {int(k): v for k, v in row["initial"].items()}
    assert all(r == 1 for r, door in initial.values())
    hands = {u: d for u, (_, d) in initial.items()}
    peers = {int(u): ports[0] for u, ports in graph.items()}
    incoming = {int(u): ports[1] for u, ports in graph.items()}
    expected = {u: bytearray() for u in peers}
    boundary_index = {v: j for j, v in enumerate(OUT)}
    cash_cycle = {u: tuple(peers[u][(hands[u] + k) % 3] for k in range(3)) for u in OUT}
    assert all(payees[0] is not None for payees in cash_cycle.values())
    assert sum(v is None for cycle in cash_cycle.values() for v in cycle) == 2

    def pay(u):
        k = hands[u]
        v = peers[u][k]
        hands[u] = (k + 1) % 3
        expected[u].append(k)
        if v is not None:
            expected[v].append(3 + incoming[v].index(u))
        return v

    savings = bytes.fromhex(row["free"])
    assert len(savings) == 1 + len(DONORS) == 2518
    long_sum = [0] * len(OUT)
    retained = [0] * len(OUT)
    for tick, donor in enumerate((admission, *DONORS)):
        u = donor
        while u in CREW:
            u = pay(u)
        # An actual first attempt gave zero replenishment at just this cashier.
        saved = boundary_index.get(u, 9)
        assert savings[tick] == saved
        if saved < len(OUT):
            retained[saved] += 1
        for seller in OUT:
            for destination in cash_cycle[seller]:
                assert pay(seller) == destination
        if tick in SCORED:
            long_sum = [a + b for a, b in zip(long_sum, retained)]
    books = {int(u): bytes.fromhex(raw) for u, raw in row["books"].items()}
    assert books == {u: b for u, b in expected.items() if b}
    assert {int(k): state for k, state in row["last"].items()} == {
        u: [1, hands[u]] for u in initial
    }
    return long_sum, retained


def main():
    qualified, selected = calibration()
    g4, g6 = pooled_panels()
    data = load(HERE / "books.json.gz")
    early = load(HERE / "early.json.gz")
    original = load(METER / "receipts.json.gz")
    assert set(data) == set(early) == {"5/1", "6/-1"}
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "equal-job-charge-probe" and deck["rows"] == ["OW-01", "OW-12"]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == [
        ["0", "+1"],
        ["−1 / 0", "0 / 0"],
        ["0", "−3"],
    ]
    for key, panel in data.items():
        flight = panel["flight"]
        assert (
            flight == original[key + "/P"]["tickets"] == original[key + "/Y"]["tickets"]
        )
        assert early[key]["flight"] == flight[:7]
        assert [record[1] for record in flight[5:9]] == [W, N, P, Y]
        rows = panel["trials"] | early[key]["trials"]
        measured = {}
        for label, row in rows.items():
            at, name = label.split("/")
            admission = (
                SITES[at if name == "catch" else name] if name != "blank" else None
            )
            measured[label] = verify_trial(row, panel["graph"], admission)
        outputs = {}
        raw = {}
        positive = [i for i, s in enumerate(selected) if s > 0]
        negative = [i for i, s in enumerate(selected) if s < 0]
        for label, (long_sum, retained) in measured.items():
            at, name = label.split("/")
            base, base_retained = measured[at + "/blank"]
            delta = [q - z for q, z in zip(long_sum, base)]
            assert sum(delta) == (0 if name == "blank" else len(SCORED))
            assert sum(retained) - sum(base_retained) == int(name != "blank")
            raw[label] = delta
            outputs[label] = Fraction(3 * vec_value(delta, selected), len(SCORED))
        expected = {
            label: (
                {"W": -1, "N": 0, "P": 0, "Y": 0}[label[0]]
                if label.endswith("/catch")
                else {
                    "blank": 0,
                    "C": 0,
                    "N": 0,
                    "T": 1,
                    "Z": 1,
                    "shared": 0,
                    "west": -3,
                    "east": 0,
                }[label.split("/")[1]]
            )
            for label in rows
        }
        assert outputs == expected
        table = {
            "P/C": (918, 918),
            "P/N": (576, 576),
            "N/catch": (576, 576),
            "P/T": (1128, 306),
            "P/Z": (1320, 498),
            "W/catch": (192, 1014),
            "P/catch": (216, 216),
            "Y/catch": (72, 72),
            "P/shared": (0, 0),
            "P/west": (0, 2466),
            "P/east": (0, 0),
        }
        for label, totals in table.items():
            assert (
                tuple(sum(raw[label][i] for i in side) for side in (positive, negative))
                == totals
            )
        for sign in qualified:
            for name in (
                "P/N",
                "P/C",
                "P/T",
                "P/Z",
                "P/catch",
                "Y/catch",
                "W/catch",
                "N/catch",
            ):
                assert (
                    Fraction(3 * vec_value(raw[name], sign), len(SCORED))
                    == outputs[name]
                )
            assert vec_value(raw["P/shared"], sign) == 0
            assert 3 * vec_value(
                [a + b for a, b in zip(raw["P/east"], raw["P/west"])], sign
            ) == -3 * len(SCORED)
        # Reconstruct the pooled predictions also from the actual held single
        # capture bills, with independent-panel raw sums before fixing units.
        for weights, expected_values in (
            (g4, (-1, -3)),
            (g6, (Fraction(1, 2), Fraction(1, 2))),
        ):
            unit = vec_value(raw["P/T"], weights)
            values = tuple(
                Fraction(vec_value(raw[k], weights), unit)
                for k in ("P/catch", "Y/catch")
            )
            assert values == expected_values
        # Moving just the W negative account to the shared P/T outlet
        # keeps the same number of buyers and each procurement receipt.
        changed = list(selected)
        a, b = OUT.index(32670726), OUT.index(33363974)
        changed[a], changed[b] = changed[b], changed[a]
        wrong = [
            Fraction(3 * vec_value(raw["P/" + n], changed), len(SCORED))
            for n in ("C", "N", "T", "Z")
        ]
        assert wrong[0] != wrong[1] and wrong[2] != wrong[3]
        print(key, {k: str(v) for k, v in outputs.items() if not k.endswith("blank")})
        print("Relocated buyer, in original T units, C/N/T/Z:", *wrong)
        print(
            "Fresh funding for the 22,662 priced jobs per arm, blank/loaded:",
            9 * 2518 - sum(measured["P/blank"][1]),
            9 * 2518 - sum(measured["P/catch"][1]),
        )


if __name__ == "__main__":
    assert __debug__
    main()
