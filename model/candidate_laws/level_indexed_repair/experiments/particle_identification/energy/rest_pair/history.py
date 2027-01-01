"""A common invoice and paid clock readings at W on the restored-capture apparatus."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "endpoint.py"))
A, B, M, K, W, S, PROBES, DONORS = (
    D[k] for k in ("A", "B", "M", "K", "W", "S", "PROBES", "DONORS")
)
audit, load, job = (D[k] for k in ("audit", "load", "job"))
OUT = HERE / "history.json.gz"
ARMS = {"blank": [], "one": [1], "pair": [1, 1], "joint": [2]}
CUTS = ("shared", "shared_break")


def collect(width, reverse):
    import numpy as np

    lab = run_path(str(HERE / "acquire.py"))
    P = lab["P"]

    def pay(bank, ids, funds, *, pause=False):
        refs = [ids[u] for u in funds]
        trial = P.reserve(bank, refs)
        if pause:
            assert funds == [S, S]
            P.advance_reserved(trial, refs[:1], limit=0, reverse=reverse)
            assert (
                trial.remaining == {refs[0]: 1}
                and trial.stock[refs[0]] == bank.stock[refs[0]] + 1
            )
            assert not np.any(trial.credit + trial.debit)
            refs = refs[1:]
        P.advance_reserved(trial, refs, reverse=reverse)
        assert trial.settled and not trial.remaining and not trial.stock[trial.a.sink]
        start = bank.credit + bank.debit
        page = {}
        for i in np.flatnonzero(trial.credit + trial.debit != start):
            u = 2 * trial.a.names[i // 2] + int(i % 2)
            word = trial.words(i)[int(start[i]) :].tobytes()
            assert all(b < 6 for b in word)
            page[str(u)] = word.hex()
        return trial, page

    data = []
    for rev, old in enumerate(load(HERE / "shared.json.gz")):
        panels = {}
        for cut in CUTS:
            base, ids = lab["opening"](width, bool(rev), cut, True)
            if cut == "shared":
                # Recreate the earlier blank's winning pre-probe bid.
                extra, p, q = old["tests"][cut]["rows"]["blank"]["tests"][2]
                ref = base
                for funds, receipt in zip(
                    ([S], [S], PROBES, [K]), (*extra, p, q), strict=True
                ):
                    ref, actual = pay(ref, ids, funds)
                    assert actual == receipt
            rows = {}
            for key, fills in ARMS.items():
                rest = base
                incoming = []
                for n in fills:
                    rest, moved = pay(rest, ids, [S] * n)
                    incoming.append(moved)
                assert incoming == old["tests"][cut]["rows"][key]["capture"]
                tested, probe = pay(rest, ids, PROBES)
                work = tested
                tests = []
                for bid in range(3):
                    if bid:
                        work, pulse = pay(work, ids, [S])
                    end, stop = pay(work, ids, [K])
                    tests.append([pulse if bid else {}, stop])
                    if cut == "shared" and bid + sum(fills) == 2:
                        for name in (
                            "hand",
                            "stock",
                            "sent",
                            "credit",
                            "debit",
                            "mask",
                            "page",
                            "offer",
                            "ack",
                            "known",
                            "front",
                            "direct",
                            "first",
                        ):
                            assert np.array_equal(
                                getattr(end, name), getattr(ref, name)
                            ), name
                        assert end.progress[0] % 2 == ref.progress[0] % 2
                        if key != "joint":
                            assert end.funding_log == ref.funding_log
                rows[key] = [probe, tests]
            panels[cut] = rows
            if cut == "shared":
                paused, begin = pay(base, ids, [S, S], pause=True)
                pressed, ask = pay(paused, ids, PROBES)
                last, stop = pay(pressed, ids, [K])
                assert last.progress[0] % 2 == ref.progress[0] % 2
                for name in (
                    "hand",
                    "stock",
                    "credit",
                    "debit",
                    "mask",
                    "sent",
                    "page",
                    "offer",
                    "ack",
                    "known",
                    "front",
                    "direct",
                    "first",
                ):
                    assert np.array_equal(getattr(last, name), getattr(ref, name))

                def grants(bank):
                    return [
                        [int(e["version"]) - 1, e["grantsSincePrevious"]]
                        for e in bank.journal(ids[S])
                        if "grantsSincePrevious" in e
                    ]

                batch, _ = pay(base, ids, [S, S])
                panels["paused"] = [
                    begin,
                    ask,
                    stop,
                    grants(paused),
                    grants(batch),
                    grants(ref),
                ]

        data.append(panels)
    return data


def status(roster, initial, stages):
    state, books, dates = audit(roster, initial, stages)
    stop = stages[-1][1]
    before = {}
    for _, stage in stages[:-1]:
        for u, text in stage.items():
            before[u] = before.get(u, "") + text
    ok = job(roster, before, stop)
    return ok, (state, books, {u: ss for u, ss in dates.items() if ss})


def difference(ref, end):
    a, b, _ = ref
    x, y, _ = end
    assert a == x and set(b) == set(y)
    assert all(Counter(b[k]) == Counter(y[k]) for k in b)
    return {k for k in b if b[k] != y[k]}


def two():
    for rev, (paid, early) in enumerate(
        zip(load(HERE / "paid.json.gz"), load(HERE / "balance.json.gz"), strict=True)
    ):
        roster = {int(k): v for k, v in paid["roster"].items()}
        panel = paid["tests"]["normal"]
        initial = {int(k): tuple(v) for k, v in panel["first"].items()}
        for key in ("", "A", "B", "AB"):
            row = panel["rows"][key]
            cap = ([DONORS[c] for c in key], row["capture"])
            late = [([DONORS[c]], words) for c, words in row["late"]]
            first = [cap, (PROBES, row["probe"]), *late, ([K], row["spent"])]
            bid = "".join(c for c in "AB" if c not in key)
            top, probe, close = early["tests"][key]["trials"][bid]
            second = [
                cap,
                ([DONORS[c] for c in bid], top),
                (PROBES, probe),
                ([K], close),
            ]
            ok, end = status(roster, initial, first)
            yes, front = status(roster, initial, second)
            assert ok and yes
            if not key:
                ref = front
                assert ref[2] == {k: [0] for k in (*PROBES, K, *DONORS.values())}
            assert front == ref and end[2] == ref[2]
            changed = {u for c, u in zip("AB", (A, B)) if c not in key}
            if key == ("A" if rev else "B"):
                changed.add(M)
            assert difference(ref, end) == changed
    print(
        "Two remote donors, five first admissions at version zero in each successful order."
    )


def one(new):
    for rev, (old, tests) in enumerate(
        zip(load(HERE / "shared.json.gz"), new, strict=True)
    ):
        roster = {int(k): v for k, v in old["roster"].items()}
        assert set(tests) == set(CUTS) | {"paused"}
        for cut in CUTS:
            panel = old["tests"][cut]
            initial = {int(k): tuple(v) for k, v in panel["first"].items()}
            assert set(tests[cut]) == set(ARMS)
            for key, fills in ARMS.items():
                prior = panel["rows"][key]
                prep = [
                    ([S] * n, w) for n, w in zip(fills, prior["capture"], strict=True)
                ]
                rest, _, _ = audit(roster, initial, prep)
                assert (rest[A][0], rest[B][0]) == (
                    int(sum(fills) == 2),
                    int(sum(fills) >= 1),
                )
                assert not any(
                    u in (M, W, K, *PROBES) for _, book in prep for u in map(int, book)
                )
                measured, tests_here = tests[cut][key]
                assert len(tests_here) == 3
                program = [*prep, (PROBES, measured)]
                hits = []
                for i, (pulse, stop) in enumerate(tests_here):
                    if i:
                        program.append(([S], pulse))
                    else:
                        assert not pulse
                    ok, end = status(roster, initial, program + [([K], stop)])
                    hits.append(ok)
                    if ok and not any(hits[:-1]):
                        winner = end
                if cut == "shared_break":
                    assert not any(hits)
                    continue
                price = 2 - sum(fills)
                assert hits == [i >= price for i in range(3)]
                more, probe, close = prior["tests"][price]
                before = [
                    *prep,
                    *[([S], w) for w in more],
                    (PROBES, probe),
                    ([K], close),
                ]
                ok, early = status(roster, initial, before)
                assert ok
                if key == "blank":
                    ref = early
                assert early[:2] == ref[:2]
                assert (
                    winner[2]
                    == early[2]
                    == {
                        S: [0, 0 if key == "joint" else 1],
                        K: [0],
                        PROBES[0]: [0],
                        PROBES[1]: [0],
                    }
                )
                changed = difference(ref, winner)
                assert len(winner[1][S]) == 2 and max(winner[1][S]) < 3
                expected = {"blank": {A, B}, "one": {A}, "pair": set(), "joint": set()}[
                    key
                ]
                if not rev and expected:
                    expected.add(M)
                assert changed == expected
                print(rev, key, price, sorted(changed))
        begin, ask, stop, paused, batch, serial = tests["paused"]
        assert (
            paused == [[0, [1, 1]]]
            and batch == [[0, [2]]]
            and serial == [[0, [1]], [1, [1]]]
        )
        # No service on the intermediate admission. Both singles are
        # available on the next visit. Check the actual signed words.
        assert begin == old["tests"]["shared"]["rows"]["joint"]["capture"][0]
        assert [ask, stop] == [
            tests["shared"]["joint"][0],
            tests["shared"]["joint"][1][0][1],
        ]
        assert not any(u in (K, *PROBES) for u in map(int, begin))
    print(
        "Two singles before service match the serial books. Admission groups distinguish all three."
    )
    print("W prices 2,1,0,0 under either priority. No diverted success.")


def alternatives():
    # Extra charge on S admissions after version zero, or after the first grant.
    def charges(dates):
        return (
            len(dates) + sum(v > 0 for v in dates),
            len(dates) + max(0, len(dates) - 1),
        )

    assert charges([0]) == (1, 1)
    assert charges([0, 1]) == (3, 3)
    assert charges([0, 0]) == (2, 3)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] in (["--record"], ["--native"]):
        data = collect(3, False)
        assert all(collect(w, r) == data for w, r in ((3, True), (5, False), (5, True)))
        if sys.argv[1:] == ["--record"]:
            one(data)
            with OUT.open("xb") as f:
                f.write(
                    gzip.compress(
                        json.dumps(
                            data, separators=(",", ":"), sort_keys=True
                        ).encode(),
                        mtime=0,
                    )
                )
        assert load(OUT) == data
    else:
        assert not sys.argv[1:]
    alternatives()
    two()
    one(load(OUT))


if __name__ == "__main__":
    main()
