"""Follow each measured ticket, authenticate its author and separate the marker payments."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "read.py"))
X, L, R, P, DONOR, RING = (PREV[k] for k in ("X", "L", "R", "P", "DONOR", "RING"))
BRIGHT, DARK = 33360898, 33360900
WORKLIST = (32676868, P, RING[0])


def follow(before, row, roster, donor):
    state = {u: list(values) for u, values in before.items()}
    words = {int(u): bytes.fromhex(w) for u, w in row["words"].items()}
    n = Counter()
    path = [donor]
    while n[path[-1]] < len(words.get(path[-1], b"")):
        u = path[-1]
        op = words[u][n[u]]
        n[u] += 1
        assert op % 8 < 3 and op >> 3 == state[u][2]
        state[u][1] += 1
        v = roster[u][0][op % 8]
        received = words[v][n[v]]
        n[v] += 1
        assert (
            3 <= received % 8 < 6
            and roster[v][1][received % 8 - 3] == u
            and op >> 3 == received >> 3
        )
        state[v][0] += 1
        updated = state[u][2] | state[v][2]
        if updated != state[v][2] and updated == 3:
            assert state[v][3] is None
            state[v][3] = [v, state[v][0]]
        elif state[v][3] is None:
            state[v][3] = state[u][3]
        state[v][2] = updated
        path.append(v)
    assert all(n[u] == len(b) for u, b in words.items())
    assert row["changed"] == {str(u): state[u] for u in words}
    return state, path


def price_panel(panel, state, roster, seeded):
    for u, v, cost in ((RING[1], RING[2], 0), (RING[2], RING[3], 1 if seeded else 2)):
        n, sent, receiver, got, date = panel[str(u)]
        assert n == cost and receiver == v and roster[u][0][sent % 8] == v
        assert sent % 8 < 3 and 3 <= got % 8 < 6 and roster[v][1][got % 8 - 3] == u
        assert sent >> 3 == got >> 3 == state[u][2] and date == state[v][0] + 1


def ring_current(path):
    current = 0
    for u, v in zip(path, path[1:]):
        if u in RING and v in RING:
            i = RING.index(u)
            assert v in (RING[(i - 1) % 6], RING[(i + 1) % 6])
            current += 1 if v == RING[(i + 1) % 6] else -1
    return current


def main():
    records = PREV["load"](HERE / "books.json.gz")
    original = PREV["load"](HERE.parent / "books.json.gz")
    assert set(records) == {
        f"{t}/{case}" for t in (-1, 1) for case in ("blank", "flight")
    }
    for key, row in records.items():
        turn, case = key.split("/")
        paid = {("1", "flight"): 5167, ("-1", "flight"): 5169}.get((turn, case), 0)
        reference = original[turn][f"{case}/1/ordered/source"]
        science, _ = PREV["trace"](reference)
        assert row["original"] == [paid, paid]
        roster = {int(u): v for u, v in row["roster"].items()}
        initial = {int(u): v for u, v in row["initial"].items()}
        assert {u: v[2] for u, v in initial.items() if v[2]} == {
            33358340: 1,
            32670723: 2,
            BRIGHT: 4,
        }
        assert all(v[3] is None for v in initial.values())
        prepared, prep = follow(initial, row["prepare"], roster, BRIGHT)
        assert (
            prep[-3:] == list(WORKLIST) and len(prep) == 11 and ring_current(prep) == 0
        )
        assert (
            prepared[BRIGHT][2] == prepared[RING[0]][2] == 4 and prepared[DARK][2] == 0
        )
        held, first = follow(prepared, row["opening"], roster, DONOR)
        assert (
            first == science[:8]
            and first[-1] == RING[1]
            and held[RING[1]][3] == [RING[1], 1]
        )
        price_panel(row["prices"], held, roster, False)
        assert set(row["settings"]) == {"early", "late"}
        controls = []
        for name, u, expect in (("early", BRIGHT, RING[1]), ("late", DARK, RING[5])):
            arm = row["settings"][name]
            seeded, side = follow(held, arm["pilot"], roster, u)
            assert (
                side == [u, 33360903, RING[4], RING[3], RING[2]]
                and ring_current(side) == -2
            )
            assert seeded[RING[2]][2] == (4 if name == "early" else 0)
            price_panel(arm["prices"], seeded, roster, True)
            final, last = follow(seeded, arm["science"], roster, RING[1])
            assert first[:-1] + last == science and ring_current(science) == 5
            assert final[X][3] == [expect, 1] and final[X][2] == 7
            if case == "flight":
                assert final[L][3] == [expect, 1] and final[L][2] == 7
            else:
                assert final[L][3] is None
            for station in (X, L):
                raw = arm["science"]["words"].get(str(station), "")
                assert raw == reference["events"][str(station)][2]
            controls.append(
                {
                    s: bytes(b % 8 for b in bytes.fromhex(w))
                    for s, w in arm["science"]["words"].items()
                }
            )
        assert controls[0] == controls[1]
        print(
            key,
            "same science current +5, same pilot current −2; authors",
            RING[1],
            RING[5],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
