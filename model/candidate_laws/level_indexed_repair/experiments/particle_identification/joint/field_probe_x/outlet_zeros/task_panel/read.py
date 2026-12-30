"""Read the six exterior work panels and test the two proposed scalar calibrations."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLE = HERE.parents[3]
REGION = PARTICLE / "joint/exit_charge"
MOBILE = PARTICLE / "energy/rest_pair/optical_x/mobile_meter/single_redemption"
WORK = run_path(str(REGION / "read.py"))
LOAD = WORK["load"]
W, N, P, Y, A, EAST = 32670721, 33358336, 33363969, 33360896, 32674305, 32676864
WEST, Z, PT, SOUTH, B, K = 32670726, 33358343, 33363974, 33360903, 32674310, 32676871
RING = (W, N, P, Y, A, EAST)
RIM = (WEST, Z, PT, SOUTH, B, K)


def dot(row, values):
    return sum(c * v for c, v in zip(row, values, strict=True))


def receipts():
    ring = LOAD(PARTICLE / "charge/buried_target/books.json.gz")
    paid = LOAD(REGION / "books.json.gz")
    tasks = LOAD(REGION / "tasks.json.gz")
    sites = list(RING + RIM)
    assert sites == paid["ring"] + paid["rim"] == ring["ring"] + ring["rim"]
    blank = WORK["paid_boundary"](tasks, "out/blank", sites, paid["roster"])
    assert blank == [[2] * 3] * 6
    for i, u in enumerate(RIM):
        key = f"out/{i+6}"
        assert paid["cases"][key]["grants"] == [u]
        prices = WORK["paid_boundary"](tasks, key, sites, paid["roster"])
        assert prices == [[2 - int(k == i)] * 3 for k in range(6)]
        assert all(tasks[f"{key}/{side}"]["science"] == [""] * 12 for side in range(3))
    # Each basis column is reconstructed from the 320 rooted openings and
    # their bilateral science payments by the earlier reader.
    columns = [
        WORK["exit_calibration"](ring, [int(j == i) for j in range(6)], sites)
        for i in range(6)
    ]
    matrix = list(zip(*columns, strict=True))
    assert tuple(40 * x for x in matrix[1]) == (7, 18, 7, 3, 2, 3)
    # At Z distinguish a direct deposit from every ring-source opening using
    # just its earlier science word and its independently priced first job.
    slot = 3 + ring["charts"][str(Z)][1].index(N)
    for j in range(6):
        direct = paid["cases"]["out/7"]
        assert direct["grants"] == [Z]
        for row in ring["cases"][f"-1/{j}"]:
            captures = [bool(x) for x in row[6:]]
            assert sum(captures) == 1
            intake = bytes.fromhex(row[7])
            assert intake == (bytes([slot]) if captures[1] else b"")
            cost = 2 - int(captures[1])
            assert (cost, intake) != (1, b"")
    assert sum(bool(row[7]) for row in ring["cases"]["-1/1"]) == 366
    return matrix


def regional_settings(matrix):
    # Three equally weighted paid jobs at each of six catchers; let every
    # distinct payee independently receive a plus or minus coefficient.
    survivors = []
    for positive in product(range(4), repeat=6):
        g = tuple(F(2 * k - 3, 3) for k in positive)
        if g[1] != 1 or dot(matrix[1], g) != 0:
            continue
        h = [dot(row, g) for row in matrix]
        survivors.append((positive, h[2], h[3], g[2], g[0] + h[5]))
    assert len(survivors) == 4
    assert all(s[3] == -1 and sum(s[0]) < 9 for s in survivors)
    assert {r[-1] for r in survivors} == {F(-5, 4), F(-3, 2), F(-7, 4)}
    assert sum(r[1:3] == (F(-1, 2), F(-1, 2)) for r in survivors) == 2
    return survivors


def calibrated_settings(matrix):
    # Allow the measured response to a unit admitted at N to set the zero
    # per input and the independently measured Z--N contrast to set the unit.
    nrow, east = [tuple(40 * x for x in matrix[i]) for i in (1, 5)]
    from_n = tuple(int(x) for x in nrow)
    from_east = tuple(int(x) for x in east)
    half = set()
    eligible = alternatives = 0
    best = None
    for counts in product(range(4), repeat=6):
        n = dot(from_n, counts)
        unit = 40 * counts[1] - n
        if unit == 0:
            continue
        eligible += 1
        shared = F(40 * counts[2] - n, unit)
        w_pair = F(40 * counts[0] + dot(from_east, counts) - 2*n, unit)
        error = max(abs(shared), abs(w_pair))
        best = error if best is None else min(best, error)
        if (shared, w_pair) == (1, F(-9, 2)):
            half.add(tuple(F(40*k - n, unit) for k in counts))
            alternatives += 1
            assert sum(counts) != 9
        if counts == (0, 0, 1, 3, 3, 2):
            assert shared == w_pair == -F(3, 7)
    expected = (-3, 1, 1, 1, 1, -3)
    assert (eligible, alternatives, best) == (4050, 12, F(3, 7))
    assert half == {expected}
    middle = (0, 1, 1, 1, 1, 0)
    selected = [dot(row, middle) for row in matrix]
    assert [selected[i] for i in (1, 2, 3, 5)] == [F(3, 4), F(7, 8), F(7, 8), F(3, 8)]
    assert [dot(row, expected) for row in matrix] == [
        F(-3, 2), 0, F(1, 2), F(1, 2), 0, F(-3, 2)
    ]
    print("Allow N and Z to set offset per deposit and scale:", eligible,
          "eligible patterns,", alternatives, "match the half pair; best zero residual", best)


def bound(matrix, h, witness, weights, cost):
    # The unmeasured two remaining ring holdings a,b can vary arbitrarily.
    # E = 3I - adjacency recovers all six exterior gains from the ring.
    def exterior(a, b):
        values = (*h, a, b)
        return [3*x - values[i-1] - values[(i+1) % 6] for i, x in enumerate(values)]

    assert all(dot(weights, exterior(a, b)) == -cost for a, b in ((0, 0), (1, 0), (0, 1)))
    assert min(weights) >= 0 and sum(weights) == 1
    assert max(map(abs, witness)) == cost
    got = [dot(row, witness) for row in matrix]
    assert got[:4] == h and exterior(*got[4:]) == witness
    return got


def common_response(matrix):
    meter = run_path(str(MOBILE / "read.py"))
    columns, installed = meter["standards"]()
    nine = meter["OUT"]
    alternate = dict(zip(nine, (-2, 1, F(-5, 2), 3, -3, -3, 0, 1, 2), strict=True))
    frequencies, _ = meter["S"]["certify"]()
    for prices, two_new in ((installed, (-9, 4)), (alternate, (5, -7))):
        response = {u: prices.get(u, 0) for u in nine}
        response.update({
            u: sum(F(n, 2466) * prices.get(v, 0) for v, n in counts.items())
            for u, counts in frequencies.items()
        })
        for u, counts in columns.items():
            assert response[u] == sum(F(n, 822) * prices.get(v, 0) for v, n in counts.items())
        assert [response[u] for u in (33363973, Z, 33358338, N)] == [1, 1, 0, 0]
        ring = [response[u] for u in RING]
        rim = [3 * x - ring[i-1] - ring[(i+1) % 6] for i, x in enumerate(ring)]
        assert set(response) & set(RIM) == set(RIM[:4])
        assert rim[:4] == [response[u] for u in RIM[:4]]
        assert [dot(row, rim) for row in matrix] == ring
        assert tuple(rim[4:]) == two_new


def main():
    m = receipts()
    calibrated_settings(m)
    for row in regional_settings(m):
        print("positives per catcher, P, Y, shared, W pair:", *row)
    # With N=0 and Z=1, shared x and west+east s give h(W)=s/3,
    # h(P)=-1-h(W), h(Y)=3h(P)-x on the paid ring and outlet contacts.
    bound(m, [0, 0, -1, -3], [F(8, 3), 1, 0, *[F(-55, 12)] * 3],
          [0, 0, 0, F(2, 3), F(1, 4), F(1, 12)], F(55, 12))
    bound(m, [F(-3, 2), 0, F(1, 2), F(1, 2)], [F(-8, 3), 1, 1, F(7, 3), F(-8, 3), F(-8, 3)],
          [F(2, 3), 0, 0, 0, F(1, 12), F(1, 4)], F(8, 3))
    common_response(m)
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "charge-eighteen-task-panel" and deck["rows"] == ["OW-01", "OW-12"]
    assert [[x["value"] for x in frame["values"]] for frame in deck["frames"]] == [
        ["144 / 320", "729 / 729"], ["−1", "−½, −½"],
        ["280 / 320 each", "+1, −9/2"], ["−9 or +5", "+4 or −7"]
    ]
    print("At Z: price and previous intake distinguish every N or Z admission.")
    print("Smallest largest terminal gain for both optical tests:", F(55, 12), F(8, 3))
    print("Two reserved single-terminal predictions: (-9, 4) or (5, -7).")


if __name__ == "__main__":
    assert __debug__
    main()
