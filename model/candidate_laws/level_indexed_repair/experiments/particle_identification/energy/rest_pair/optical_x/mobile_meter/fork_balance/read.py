"""Read the two stops of the 1940 flight on the nine local receiver clocks."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE.parent / "single_redemption/read.py"))
CHART, OUT = METER["G"], METER["OUT"]
C, N, T, M, Z, P, W, Y = METER["CREW"]
SLOTS = METER["SCORED"]


def apply_gains(counts, gains):
    return sum(gains.get(v, 0) * value for v, value in counts.items())


def check_course(row):
    held, spent, new = [row["arms"][arm] for arm in ("held", "redeemed", "fresh")]
    assert new == spent and held["start"] == spent["start"]
    parked = METER["route_prediction"](row, held, False)
    used = METER["route_prediction"](row, spent, True)
    difference = {
        v: [a - b for a, b in zip(used[v], parked[v], strict=True)] for v in OUT
    }
    assert all(
        sum(cut) == 1 and set(cut) <= {0, 1}
        for cut in zip(*difference.values(), strict=True)
    )
    means = {v: F(sum(difference[v][i] for i in SLOTS), len(SLOTS)) for v in OUT}
    return parked, used, means


def check():
    with gzip.open(HERE / "forks.json.gz", "rt") as stream:
        records = json.load(stream)
    counts, _ = METER["S"]["certify"]()
    columns, installed = METER["standards"]()
    sites = {"W": W, "P": P, "Z": Z}
    assert set(records) == {
        f"{cut}/{label}" for cut in ("5/1", "6/-1") for label in sites
    }
    measured = {}
    outputs = {}
    for key, pair in records.items():
        site = sites[key.rsplit("/", 1)[1]]
        before, after = pair["before"], pair["after"]
        flight, empty = pair["flight"], pair["empty"]
        route = (*CHART["GUIDE"][:8], site)
        tickets = flight["tickets"]
        assert [t[:2] for t in tickets] == [list(p) for p in zip(route, route[1:])]
        assert empty["tickets"] == [] and empty["preparation"] == flight["preparation"]
        assert before["site"] == N and after["site"] == site
        assert before["graph"] == after["graph"] and before["pilots"] == after["pilots"]
        for u, v, issue, receipt, debit, credit in tickets:
            assert (
                CHART["PEERS"](u)[issue] == v
                and 3 <= receipt < 6
                and debit > 0
                and credit > 0
            )
            if str(v) in before["graph"]:
                assert before["graph"][str(v)][1][receipt - 3] == u
        for u in METER["CREW"]:
            stock, pointer = before["initial"][str(u)]
            assert stock == 1 and after["initial"][str(u)] == [
                1,
                (pointer + int(u == N)) % 3,
            ]
        assert CHART["PEERS"](N)[before["initial"][str(N)][1]] == site
        parked_n, used_n, means_n = check_course(before)
        parked_v, used_v, means_v = check_course(after)
        assert used_v == used_n
        for v in OUT:
            assert (
                before["arms"]["redeemed"]["books"][str(v)]
                == after["arms"]["redeemed"]["books"][str(v)]
            )
            assert means_n[v] == F(counts[N][v], len(SLOTS))
            assert means_v[v] == F(counts[site][v], len(SLOTS))
            hand = F(sum(parked_v[v][i] - parked_n[v][i] for i in SLOTS), len(SLOTS))
            assert hand == means_n[v] - means_v[v]
        for u, means in ((N, means_n), (site, means_v)):
            assert measured.setdefault(u, means) == means
            if u in columns:
                assert all(F(columns[u][v], 822) == means[v] for v in OUT)
        outputs[key] = (
            apply_gains(means_n, installed),
            apply_gains(means_v, installed),
        )
    with gzip.open(HERE / "first-w.json.gz", "rt") as stream:
        early = json.load(stream)
    assert set(early) == {"5/1", "6/-1"}
    for cut, case in early.items():
        assert case["tickets"] == records[f"{cut}/P"]["flight"]["tickets"]
        assert case["tickets"][5][1] == case["stop"]["site"] == W
        _, _, first_w = check_course(case["stop"])
        assert first_w == measured[W]
    assert all(
        3 * measured[N][v] == sum(measured[u][v] for u in sites.values()) for v in OUT
    )
    assert {u: apply_gains(measured[u], installed) for u in (W, N, P, Z)} == {
        W: 0,
        N: 0,
        P: -1,
        Z: 1,
    }
    tight = dict(zip(OUT, (F(-3, 2), -1, 0, 3, -6, 0, 0, -1, 4), strict=True))
    assert [apply_gains(columns[u], tight) / 822 for u in (T, Z, C, N)] == [1, 1, 0, 0]
    assert [apply_gains(measured[u], tight) for u in (W, N, P, Z)] == [
        F(-1, 2),
        0,
        F(-1, 2),
        1,
    ]
    replay = json.loads((HERE / "replay.json").read_text())
    assert (
        replay["rows"] == ["OW-01", "OW-12"]
        and replay["id"] == "three-payee-charge-balance"
    )
    assert len(replay["frames"]) == 3
    actual = [outputs[f"5/1/{site}"] for site in ("W", "P", "Z")]

    def render(x):
        assert x.denominator == 1
        return f"{x.numerator:+d}".replace("-", "−") if x else "0"

    values = [[v["value"] for v in frame["values"]] for frame in replay["frames"]]
    assert values[0] == ["0", "W / P / Z"]
    assert values[1] == [
        " / ".join(render(b) for _, b in actual),
        " / ".join(render(a - b) for a, b in actual),
    ]
    assert values[2] == ["1/2 unit", "−1/2 / 0 / −1/2"]
    return outputs, measured


if __name__ == "__main__":
    assert __debug__
    readings, _ = check()
    for key, (first, second) in readings.items():
        print(
            key,
            "caught at N, caught at payee, parked-door change:",
            first,
            second,
            first - second,
        )
    print("All nine outlet balances verified independently; sharp adjacent bound 1/2.")
