"""Reconstruct ordinary permission tickets, the observer's bids and free completion."""

from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
FULL = run_path(str(HERE.parents[4] / "energy/rest_pair/read.py"))
X, R, L, D, P = (BASE[k] for k in ("X", "R", "L", "D", "P"))
OBSERVER, PILOT = 32670725, 32670726
OBS = (X, R, L, D, P, OBSERVER, PILOT, 32670723)
load = BASE["load"]


def ticket(state, roster, report, u):
    n, k = state[u]
    if n < 2:
        return None
    v = roster[u][0][k]
    j = roster[v][1].index(u)
    state[u] = [n - 1, (k + 1) % 3]
    state[v][0] += 1
    report[u].append(k)
    report[v].append(3 + j)
    return v


def record():
    return {u: bytearray() for u in OBS}


def words(report):
    return {str(u): b.hex() for u, b in report.items()}


def verify():
    data = load(HERE / "books.json.gz")
    past = load(HERE.parent.parent / "paired_star.json.gz")["trials"]
    old = load(HERE.parent.parent / "opened_x.json.gz")["flights"]
    assert set(data) == {
        f"{s}/{m}" for s in (-1, 1) for m in ("optical", "short", "dark")
    }
    for key, p in data.items():
        sense, mode = key.split("/")
        source = "last" if mode == "short" else "flight"
        arm = f"{sense}/{source}"
        ref = old[f"{arm}/{X}"]
        pre = bytes.fromhex(past[arm]["prefixes"]["at_D"])
        assert sha256(pre).hexdigest() == ref["prefixSHA256"]
        assert p["reference"] == sha256(pre + bytes(ref["pay"][2:])).hexdigest()
        roster = {int(u): r for u, r in p["roster"].items()}
        initial = {int(u): r for u, r in p["initial"].items()}
        assert all(tuple(r[0]) == tuple(BASE["peers"](u)) for u, r in roster.items())
        assert initial[R] == [1, 0] and initial[X] == [int(mode != "dark"), 2]
        assert roster[R][0] == [X, P, OBSERVER] and roster[X][0] == [L, D, R]
        assert roster[PILOT][0][:2] == [32670723, OBSERVER]
        cap = None
        values = []
        for j in (0, 1, 4, 7):
            g = p["gates"][str(j)]
            st = deepcopy(initial)
            book = record()
            inc = returns = sent = 0
            for _ in range(21):
                st[R][0] += 1
                if ticket(st, roster, book, R) == X:
                    inc += 1
                    if inc <= j:
                        before = st[X].copy()
                        v = ticket(st, roster, book, X)
                        if v == R:
                            assert before == [2, 2] and st[X] == [1, 0]
                        sent += int(v is not None)
                        returns += int(v == R)
            assert words(book) == g["launch"] and inc == 7
            assert FULL["incoming"](roster, R, g["launch"]) == [X] * returns
            assert FULL["incoming"](roster, OBSERVER, g["launch"]) == [R] * 7
            # R's first and closing contacts on each of the certified backward
            # events are distinct bilateral payments; sides never pay R.
            assert st[R] == [1 + returns, 0]
            paid = []
            minimum = 3 - returns
            for bid, t in enumerate(g["trials"]):
                assert t["bid"] == bid
                dst = deepcopy(st)
                sc = record()
                dst[R][0] += bid
                for _ in range(3):
                    ticket(dst, roster, sc, R)
                dst[PILOT][0] += 2
                for _ in range(2):
                    ticket(dst, roster, sc, PILOT)
                assert words(sc) == t["books"]
                heard = FULL["incoming"](roster, OBSERVER, t["books"])
                assert heard in ([PILOT], [R, PILOT])
                paid.append(heard == [R, PILOT])
                if "deferred" not in t:
                    assert bid != minimum
                    continue
                assert bid == minimum and dst[R] == [1, 0]
                late = record()
                for _ in range(inc - int(mode == "dark") - sent):
                    assert ticket(dst, roster, late, X) is not None
                assert words(late) == t["deferred"]
                dst[R][0] += returns
                final = FULL["read"](
                    roster, dst, [], p["free"], lane=int(mode != "dark")
                )
                assert cap is None or final == cap
                cap = final
                assert (
                    sum(n for n, h in final.values())
                    == sum(n for n, h in initial.values()) + 26
                )
                contacts = (
                    sum(map(len, g["launch"].values()))
                    + sum(map(len, t["books"].values()))
                    + sum(map(len, t["deferred"].values()))
                    + sum(map(len, p["free"].values()))
                ) // 4
                assert t["clearance"] == [0, contacts, contacts]
            assert (
                paid == [bid >= minimum for bid in range(4)] and len(g["trials"]) == 4
            )
            values.append((returns, paid.index(True)))
        assert values == (
            [(0, 3), (0, 3), (1, 2), (2, 1)]
            if mode == "dark"
            else [(0, 3), (1, 2), (2, 1), (3, 0)]
        )
        print(key, values, "(received returns, first accepted bid); restored total 26")
    print(
        "Three observed backward receipts at R replace three local grants. The late-settlement audit attributes zero net creation to the pool."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
