"""Read the first paid word after simultaneous grants; --native repeats the shots."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
X, R, L, A = 32676889, 32676866, 32676876, 32676894
P, Q = 102, 97
FUNDS = {"X": [X], "R": [R], "both": [X, R]}


def collect(width):
    c = run_path(str(HERE / "capture.py"))
    result = {}
    for sense in (-1, 1):
        for origin in ("flight", "last"):
            flight, ids, source = c["mounted"](width, sense, origin, X)
            direct = c["control"](flight, ids, "direct")
            ip, iq, ix = (ids[u] for u in (P, Q, X))
            # Direct deposit at X, and a separate paid even-to-odd clock
            # standard. Prepare its two stations one payment before the
            # desired stock and ready door, with the same final contents.
            stock = direct.stock.copy()
            assert stock[ip] == stock[iq] == stock[ix] == 1
            stock[iq] = stock[ix] = 0
            hands = direct.hand.copy()
            hands[ip] = (hands[ip] - 1) % 3
            assert c["LAB"]["peers"](P)[hands[ip]] == Q
            cold = c["LAB"]["SP"]["Settlement"](
                replace(direct.a, stock=stock, hand=hands)
            ).advance()
            parked, admission = c["travel"](cold, ids, [X])
            assert not c["book"](cold) and not admission
            matched, pilot = c["travel"](parked, ids, [P])
            assert set(pilot) == {P, Q} and sum(map(len, pilot.values())) == 4
            assert c["capacity"](flight) == c["capacity"](matched)
            assert c["capacity"](flight)[:2] == c["capacity"](direct)[:2]
            arms = {"flight": flight, "direct": direct, "matched": matched}
            inputs = {k: int(s.progress[0]) % 2 for k, s in arms.items()}
            assert inputs == {"flight": 1, "direct": 0, "matched": 1}
            tested = {}
            seen = {P, Q, X, L, R, A}
            ends = {}
            for kind, bank in arms.items():
                menus = {}
                for control, funds in FUNDS.items():
                    end, words = c["travel"](bank, ids, funds)
                    seen.update(words)
                    assert ends.setdefault(control, c["capacity"](end)) == c[
                        "capacity"
                    ](end)
                    menus[control] = words
                tested[kind] = menus
            setup = {
                u: [int(flight.stock[ids[u]]), int(flight.hand[ids[u]])] for u in seen
            }
            roster = {
                u: [
                    c["LAB"]["peers"](u),
                    [
                        2 * flight.a.names[int(j) // 2] + int(j) % 2
                        for j in flight.a.priority[ids[u]]
                        if j >= 0
                    ],
                ]
                for u in seen
            }
            result[f"{sense}/{origin}"] = dict(
                source=source,
                lane=inputs,
                opening=setup,
                roster=roster,
                pilot=pilot,
                shots=tested,
            )
    return result


def verify(data):
    score = run_path(str(HERE / "read.py"))
    saved = score["load"](HERE / "books.json.gz")
    assert data.keys() == saved.keys()
    for key, row in data.items():
        assert row["source"] == saved[key]["ref"]
        roster = {int(u): r for u, r in row["roster"].items()}
        begin = {int(u): tuple(r) for u, r in row["opening"].items()}
        for u in begin.keys() & {int(u) for u in saved[key]["first"]}:
            assert begin[u] == tuple(saved[key]["first"][str(u)])
        assert row["lane"] == {"flight": 1, "direct": 0, "matched": 1}
        stock, door = begin[P]
        assert stock == 1 and begin[Q][0] == begin[X][0] == 1
        initial = begin | {
            P: (1, (door - 1) % 3),
            Q: (0, begin[Q][1]),
            X: (0, begin[X][1]),
        }
        assert set(map(int, row["pilot"])) == {P, Q}
        matched = score["trace"](roster, initial, [[X], [P]], [{}, row["pilot"]], 0)
        assert matched == (begin, 1)
        assert begin[R] == begin[X] == (1, 0)
        assert roster[R][0][0] == X and roster[X][0] == [L, A, R]
        for choice, grants in FUNDS.items():
            final = {}
            for kind in ("flight", "direct", "matched"):
                words = row["shots"][kind][choice]
                final[kind] = score["trace"](
                    roster, begin, [grants], [words], row["lane"][kind]
                )
            assert final["flight"] == final["matched"] == final["direct"]
            actual, direct, matched = (
                row["shots"][k][choice] for k in ("flight", "direct", "matched")
            )
            assert actual == matched
            if choice == "both":
                assert actual[str(X)] == "000301" and direct[str(X)] == "030001"
                assert roster[X][1][0] == R
                for words in (direct, actual):
                    assert score["BASE"]["incoming"](roster, X, words) == [R]
                    for u, v in ((R, X), (X, L), (X, A)):
                        assert u in score["BASE"]["incoming"](roster, v, words)
            else:
                assert actual == direct
    print(
        "At X the two-grant future is issue/receipt/issue after flight and receipt/issue/issue after direct loading. A single 102-to-97 payment before testing restores all flight responses; either single grant already agrees."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit(
            "Enable assertions; --native repeats and --record creates a missing archive."
        )
    path = HERE / "phase.json.gz"
    if sys.argv[1:]:
        data = collect(3)
        assert data == collect(4)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    verify(json.loads(gzip.decompress(path.read_bytes())))
