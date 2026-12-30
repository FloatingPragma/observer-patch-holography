"""Predict every B outlet from acquired N and K calibrations before consulting B."""

import argparse
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
CREW, B = READ["CREW"], READ["B"]
N, K, Z = 32674335, 32674328, 32674332
DOSE = 4032
EXPECTED = {
    N: (24, 3, 9, 126, 105, 591, 696, 591, 1773, 54, 42, 18),
    K: (64, 8, 24, 336, 280, 232, 1856, 232, 696, 144, 112, 48),
}
EXPECTED_B = (8, 1, 3, 42, 35, 1541, 232, 1541, 591, 18, 14, 6)


def acquire():
    lab = run_path(str(HERE / "acquire.py"))

    def capture(width, priority, reverse):
        base, ids = lab["REST"]["opening"](width, priority, "normal", True)
        blank, inbound = lab["restored"](base, ids, "flight", "")
        assert not inbound
        fill = [u for u in CREW if blank.b.stock[ids[u]] == 0]
        for u in fill:
            blank.funds(u, 1)
        for u in CREW:
            blank.funds(u, 3)
        warm = lab["settle"](blank, reverse)
        start = lab["survey"](blank)
        periods = {}
        for u in (N, K):
            shot = lab["copy"](blank.b, ids)
            i = ids[u]
            admission = [u, int(shot.b.credit[i]) + int(shot.b.debit[i]), DOSE]
            shot.funds(u, DOSE)
            paid = lab["settle"](shot, reverse)
            final = lab["survey"](shot)
            assert all(shot.b.stock[ids[v]] == 1 for v in CREW)
            periods[str(u)] = dict(admission=admission, paid=paid, final=final)
        return dict(fill=fill, warm=warm, start=start, periods=periods)

    result = {}
    for priority in (False, True):
        for reverse in (False, True):
            first = capture(3, priority, reverse)
            assert first == capture(5, priority, reverse)
            result[f"{int(priority)}/{int(reverse)}"] = first
    return result


def predicted(old, rows):
    """Read only the opening and instrument references; no A or B outcomes."""
    answers = {}
    assert set(rows) == set(old) == {"0/0", "0/1", "1/0", "1/1"}
    for key, data in rows.items():
        instrument = old[key]
        assert data["fill"] == instrument["fill"] and data["warm"] == instrument["warm"]
        assert data["start"] == instrument["warm_survey"]
        roster = {int(u): v for u, v in instrument["roster"].items()}
        exits = sorted(set(roster) - set(CREW))
        assert len(exits) == 12 and set(roster[N][0]) == {B, K, Z} and Z in exits
        hands = READ["survey"](data["start"], roster)
        assert set(data["periods"]) == set(map(str, (N, K)))
        measured = {}
        for u in (N, K):
            run = data["periods"][str(u)]
            admission_site, cut, amount = run["admission"]
            # The blank starts with no paid history. Each warm word is one
            # signed issue or receipt at this site; surveys run on spare copies.
            assert (admission_site, cut, amount) == (
                u,
                len(bytes.fromhex(data["warm"][str(u)])),
                DOSE,
            )
            stock = dict.fromkeys(CREW, 1)
            stock[u] += amount
            end, counts = READ["clearance"](
                run["paid"], hands, stock, roster, set(exits)
            )
            assert end == hands == READ["survey"](run["final"], roster)
            measured[u] = tuple(counts[v] for v in exits)
            assert sum(measured[u]) == DOSE and measured[u] == EXPECTED[u]
        inferred = {
            v: 3 * n - k - (DOSE if v == Z else 0)
            for v, n, k in zip(exits, measured[N], measured[K], strict=True)
        }
        assert tuple(inferred.values()) == EXPECTED_B and sum(inferred.values()) == DOSE
        assert 3 * measured[N][exits.index(Z)] - measured[K][exits.index(Z)] == 4623
        answers[key] = inferred
    assert all(x == answers["0/0"] for x in answers.values())
    return answers


def check(rows):
    old = READ["load"](HERE / "books.json.gz")
    guesses = predicted(old, rows)
    for key, guess in guesses.items():
        row = old[key]
        roster = {int(u): v for u, v in row["roster"].items()}
        hands = READ["survey"](row["warm_survey"], roster)
        measured = {}
        for name, u in (("A", READ["A"]), ("B", B)):
            stock = dict.fromkeys(CREW, 1)
            stock[u] += DOSE
            test = row["period"][name]
            end, counts = READ["clearance"](
                test["observations"], hands, stock, roster, set(guess)
            )
            assert end == hands == READ["survey"](test["final"], roster)
            assert sum(counts.values()) == DOSE
            measured[name] = counts
        assert guess == measured["B"]
        # Equal component vectors give equal responses under every linear
        # choice of gains. Check all non-empty unit-gain groups at A's scale.
        aperture_count = 0
        for size in range(1, len(guess) + 1):
            for selected in combinations(guess, size):
                anchor = sum(measured["A"][v] for v in selected)
                from_neighbours = Fraction(sum(guess[v] for v in selected), anchor)
                from_b = Fraction(sum(measured["B"][v] for v in selected), anchor)
                assert from_neighbours == from_b
                aperture_count += 1
        assert aperture_count == 4095
    print("Neighbour counts:", EXPECTED)
    print("Predicted B in ascending outlet order:", list(guesses["0/0"].values()))
    print(
        "12/12 B counts and all 4,095 A-normalized receiving groups agree in each panel."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true", help="First native acquisition.")
    mode.add_argument(
        "--native", action="store_true", help="Reacquire N and K and check the archive."
    )
    arg = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    path = HERE / "adjacent.json.gz"
    if arg.record or arg.native:
        data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
        if arg.record:
            with path.open("xb") as file:
                file.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
    check(READ["load"](path))
