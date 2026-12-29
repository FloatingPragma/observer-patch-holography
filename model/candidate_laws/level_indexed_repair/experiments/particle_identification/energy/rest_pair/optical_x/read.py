"""Read W and its payee, compare restored books and recover work at both traps."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["load"]
A, B, M, W, K, PAYEE, PROBES = (
    BASE[k] for k in ("A", "B", "M", "W", "K", "PAYEE", "PROBES")
)
X = 32676889
OPT = HERE.parents[2] / "photon/charged_target/converted_pair"


def score(roster, stages):
    heard = BASE["incoming"](roster, W, *stages[:5])
    paid = BASE["incoming"](roster, PAYEE, *stages[:5])
    assert heard in ([K], [M, K])
    assert paid == ([W] if heard == [M, K] else [])
    return bool(paid)


def trace(roster, initial, grants, stages, lane):
    state = initial.copy()
    for funds, words in zip(grants, stages, strict=True):
        state = BASE["read"](roster, state, funds, words, lane)
        # The same only grant(s) in each stage start on a known lane.
        # Recover the next lane from the last actual issue via deterministic
        # local service, including the two closing quiet visits.
        live = {u: [*row] for u, row in initial.items()}
        for u in funds:
            live[u][0] += 1
        quiet = 0
        while quiet < 2:
            incoming = {}
            for u, (stock, door) in live.items():
                if u % 2 != lane or stock <= 1:
                    continue
                count = min(3, stock - 1)
                for j in range(count):
                    v = roster[u][0][(door + j) % 3]
                    incoming[v] = incoming.get(v, 0) + 1
                live[u] = [stock - count, (door + count) % 3]
            for v, n in incoming.items():
                live[v][0] += n
            lane = 1 - lane
            quiet = 0 if incoming else quiet + 1
        assert all(tuple(r) == state[u] for u, r in live.items())
        initial = state
    return state, lane


def main():
    data = load(HERE / "books.json.gz")
    old = load(OPT / "opened_x.json.gz")["flights"]
    prefix = load(OPT / "paired_star.json.gz")["trials"]
    canon = load(HERE.parent / "reset.json.gz")
    run_path(str(HERE.parent / "reset.py"))["verify"](canon)
    controlled = {
        "none": (0, 0),
        "A": (1, 0),
        "X": (0, 1),
        "direct": (1, 1),
        "optical": (1, 1),
    }
    assert set(data) == {f"{i}/{s}" for i in (-1, 1) for s in ("flight", "last")}
    for key, p in data.items():
        roster = {int(u): v for u, v in p["roster"].items()}
        for field, dest in [(p["ref"], X), (p["diverted"]["ref"], 32676893)]:
            s = old[f"{key}/{dest}"]
            pre = bytes.fromhex(prefix[key]["prefixes"]["at_D"])
            assert sha256(pre).hexdigest() == s["prefixSHA256"]
            new = pre + bytes(s["pay"][2:])
            assert field["prefix"] == sha256(new).hexdigest()
            assert field["payments"] == len(new) // 2 and field["start"] == s["source"]
            assert field["last"] == [32676891, A, dest]
            assert field["capture"][str(A)].endswith(bytes([s["pay"][2]]).hex())
            assert field["capture"][str(dest)].endswith(bytes([s["pay"][3]]).hex())
        first = {int(u): tuple(row) for u, row in p["first"].items()}
        assert first[A] == (1, 0) and first[X] == (1, 0)
        ends = {}
        budget = {}
        for kind, (a, x) in controlled.items():
            initial = first | {A: (a, 0), X: (x, 0)}
            tests = p["rows"][kind]
            win = (2 - a, 2 - x)
            assert set(tests) == {
                f"{win[0] - 1}/{win[1]}",
                f"{win[0]}/{win[1] - 1}",
                f"{win[0]}/{win[1]}",
            }
            for label, stages in tests.items():
                ap, xp = map(int, label.split("/"))
                ok = score(roster, stages)
                assert ok == ((ap, xp) == win)
                grants = [[A] * ap, [X] * xp, [PROBES[1]], [M], [K]]
                if ok:
                    grants.append([B, M])
                end, lane = trace(
                    roster, initial, grants, stages, 1 if kind == "optical" else 0
                )
                if not ok:
                    continue
                # Every winning arm ends at both physical outlets with full
                # work conservation, including all restoration payments.
                assert all(
                    BASE["incoming"](roster, u, stages[5]) == [z]
                    for u, z in ((32674317, 32674328), (32676871, 32676868))
                )
                assert BASE["incoming"](roster, A, stages[1]) == [X] and BASE[
                    "incoming"
                ](roster, M, stages[1]) == [32676868]
                budget[kind] = sum(map(len, grants))
                assert (
                    sum(r[0] for r in end.values())
                    == sum(r[0] for r in initial.values()) + budget[kind]
                )
                ends[kind] = (end, lane)
                # Register the same anchored M, W, independent payee and
                # both reset-outlet jobs by named contact even if priority differs.
                c = canon[0]
                rc = {int(u): v for u, v in c["roster"].items()}
                known = c["tests"]["local"]["A"]
                bid, close, res = known["tests"][1]
                for station in (M, W, PAYEE, 32674317, 32676871):
                    ours = BASE["incoming"](roster, station, *stages[1:])
                    theirs = BASE["incoming"](
                        rc, station, known["probe"], bid, close, res["B"]
                    )
                    assert ours == theirs
        assert all(e == ends["none"] for e in ends.values())
        assert budget == {"none": 9, "A": 8, "X": 8, "direct": 7, "optical": 7}
        unit = 511 / (budget["none"] - budget["A"])
        assert (budget["A"] - budget["optical"]) * unit == 511
        diverted = p["diverted"]
        init = {int(u): tuple(r) for u, r in diverted["first"].items()}
        assert init[X][0] == 0
        trace(roster, init, [[A], [X], [PROBES[1]], [M], [K]], diverted["stages"], 1)
        assert not score(roster, diverted["stages"])
        print(
            key,
            "restored costs",
            list(budget.values()),
            "diverted W job",
            score(roster, diverted["stages"]),
        )
    print(
        "W's anchored job and both restoration outlets match. An optical capture at X saves one of A's calibrated work units, 511 keV equivalent."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
