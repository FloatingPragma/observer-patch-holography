"""Test the cover property and time a remote signal from jointly signed records."""

from collections import Counter
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load = OLD["LAB"]["load"]


def audit(stage, data):
    words, issued, anc = OLD["graph"](stage["words"], data["roster"])
    receipts = {i: r for r, i in issued.items()}
    assert len(receipts) == len(issued)
    for h, start in data["start"].items():
        assert sum(v[0] == int(h) for v in issued) == stage["end"][h] - start
    for receipt, issue in issued.items():
        assert issue in anc[receipt]
        assert not any(issue in anc[mid] for mid in anc[receipt])
    return words, receipts, anc


def classify(setting, arr, data):
    words, receipts, anc = arr
    route = data["route"]
    w = route[0]
    funded = [w, *(data["landmarks"][i] for i in setting)]
    origin = {}
    for h in funded:
        first = next(
            (i for i, byte in enumerate(words.get(h, ())) if byte % 8 < 3), None
        )
        if first is not None:
            origin[h] = (h, first)

    def sources(event):
        return {h for h, root in origin.items() if root == event or root in anc[event]}

    # First local issue after the previous acceptance, with the next registered payee.
    path = []
    k = -1
    for send, accept in pairwise(route):
        i = next(
            (
                f
                for f in range(k + 1, len(words.get(send, ())))
                if words[send][f] % 8 < 3
            ),
            None,
        )
        if i is None:
            return None
        paid = (send, i)
        got = receipts.get(paid)
        if got is None or got[0] != accept or sources(paid) != {w}:
            return None
        path.append((paid, got))
        k = got[1]
    start = path[0][0]
    stop = path[-1][1]
    marks = []
    for emitter, mark in receipts.items():
        fresh = sources(emitter)
        if (
            mark[0] == w
            and fresh
            and w not in fresh
            and start in anc[mark]
            and mark in anc[stop]
        ):
            marks.append((mark, emitter, frozenset(fresh)))
    marks.sort()

    def credit(r):
        site, idx = r
        return data["start"][str(site)] + sum(
            v % 8 >= 3 for v in words[site][: idx + 1]
        )

    return path, marks, [credit(m) for m, _, _ in marks], credit(stop)


def sixth_ticket(data, path):
    # The next distinct enrolled receiver beyond C on the query-only reference.
    w, a, b, c, _ = data["landmarks"]
    original = data["books"]["no_pilot"]["on"]
    outbound = OLD["LAB"]["trace"](w, original["words"], data["roster"])
    assert list(outbound[:6]) == data["route"]
    target = outbound[6]
    rose = data["books"]["1x3"]
    words, paid, anc = audit(rose["on"], data)
    root_w = path[0][0]
    root_a = (a, 0)
    roots = {event for event, past in anc.items() if not past}
    assert roots == {root_a, root_w}

    def causes(event):
        return roots & (anc[event] | {event})

    assert all(causes(issue) == {root_w} for issue, _ in path)
    arrived = path[-1][1]
    assert arrived == (c, 2)
    onward = min(
        (
            ticket
            for ticket in paid
            if ticket[0] == c and ticket[1] > arrived[1] and paid[ticket][0] == target
        ),
        default=None,
    )
    assert onward and onward == (c, 7) and causes(onward) == roots
    remote = paid[onward]
    assert (
        remote == (target, 4)
        and sum(byte % 8 >= 3 for byte in words[target][: remote[1] + 1]) == 3
    )
    first_b = path[1][0]
    assert first_b[0] == b and remote == min(
        event for event in paid.values() if event[0] == target and first_b in anc[event]
    )
    pair = sorted(
        mark
        for author, mark in paid.items()
        if mark[0] == w
        and causes(author) == {root_a}
        and root_w in anc[mark]
        and mark in anc[remote]
    )
    assert len(pair) == 2
    dates = [
        data["start"][str(w)] + sum(t % 8 >= 3 for t in words[w][: k + 1])
        for _, k in pair
    ]
    assert dates == [23, 24] and pair[0] in anc[arrived] and pair[1] not in anc[arrived]
    assert pair[0] in anc[pair[1]] and pair[1] in anc[remote]
    # The lone fifth-leg clock mark has its own physical delivery to C.
    marker = pair[0]
    pilot_issue = next(i for i, r in paid.items() if r == marker)
    c_pilot = (c, 0)
    assert (
        pilot_issue == (a, 1)
        and paid[w, 2] == c_pilot
        and marker in anc[c_pilot]
        and c_pilot in anc[arrived]
    )
    # C's complete tape agrees with the guide-only specimen. Even T's whole
    # prefix through its third receipt agrees. The joint causal record distinguishes the trials.
    off, _, _ = audit(rose["off"], data)
    assert (
        off[c] == words[c]
        and off[target][: remote[1] + 1] == words[target][: remote[1] + 1]
    )
    print(
        "Five W-only payments bracket W[23]. The later joint ticket reaches the next outward observer after W[23] and W[24]."
    )


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert (
        data["histories"] == ["01/11", "11/01"]
        and data["landmarks"] == old["landmarks"]
    )
    assert set(data["books"]) == (
        {"no_pilot"}
        | {f"{p}x{n}" for p in (1, 3, 4) for n in (1, 2, 3, 4, 5, 6, 9, 12)}
        | {f"1x{m},{p}x{n}" for p in (3, 4) for m, n in product((1, 3, 6), repeat=2)}
    )
    for owner, row in data["roster"].items():
        live = [h for h in row["doors"] if h is not None]
        assert len(set(live)) == len(live) and all(
            h % 2 != int(owner) % 2 for h in live
        )
    count = Counter()
    signatures = {}
    for program, arms in data["books"].items():
        setting = (
            {}
            if program == "no_pilot"
            else {
                int(t.split("x")[0]): int(t.split("x")[1]) for t in program.split(",")
            }
        )
        for mode, stage in arms.items():
            arr = audit(stage, data)
            count["payments"] += len(arr[1])
            if len(setting) == 1:
                p, n = next(iter(setting.items()))
                if n in (1, 3):
                    compare = old["row"]["arms"][
                        f"{p}/{n}/" + ("both" if mode == "on" else "pilot")
                    ]
                    assert stage["words"] == compare["words"]
            if mode == "on":
                outcome = classify(setting, arr, data)
                signatures[program] = outcome
                if outcome:
                    _, marks, credits, stop = outcome
                    count[len(marks)] += 1
                    if credits:
                        print(
                            program,
                            "W marks",
                            credits,
                            "C arrival",
                            stop,
                            "pilot issuers",
                            [str(u[0])[-6:] for _, u, _ in marks],
                        )
    assert count == Counter({"payments": 19139, 0: 15, 1: 15})
    assert len(signatures) == 43
    path, _, credits, arrival = signatures["1x3"]
    assert (credits, arrival) == ([23], 20)
    sixth_ticket(data, path)
    print(
        "enrolled pulse survives",
        sum(n for k, n in count.items() if isinstance(k, int)),
        "of",
        len(signatures),
        count,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
