"""Find strictly bracketed W pilot receipts in the order proved by the signed books."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))


def graph(words, roster):
    codes = {int(k): tuple(bytes.fromhex(s)) for k, s in words.items()}
    pred = {}
    sent, received = defaultdict(list), defaultdict(list)
    for h, tape in codes.items():
        for i, c in enumerate(tape):
            e = (h, i)
            pred[e] = {(h, i - 1)} if i else set()
            port = c % 8
            if port < 3:
                to = roster[str(h)]["doors"][port]
                if to is not None:
                    sent[h, to].append(e)
            else:
                assert port < 6
                src = roster[str(h)]["incoming"][port - 3]
                received[src, h].append(e)
    assert sent.keys() == received.keys()
    issuer = {}
    for link, sends in sent.items():
        for s, r in zip(sends, received[link], strict=True):
            assert codes[s[0]][s[1]] // 8 == codes[r[0]][r[1]] // 8
            pred[r].add(s)
            issuer[r] = s
    fol = defaultdict(list)
    counts = {v: len(prev) for v, prev in pred.items()}
    for v, prev in pred.items():
        for u in prev:
            fol[u].append(v)
    ready = deque(v for v, n in counts.items() if not n)
    ancestors = {}
    while ready:
        v = ready.popleft()
        ancestors[v] = set().union(*(ancestors[p] | {p} for p in pred[v]))
        for u in fol[v]:
            counts[u] -= 1
            if counts[u] == 0:
                ready.append(u)
    assert len(ancestors) == len(pred)
    return codes, issuer, ancestors


def main():
    data = LAB["load"](HERE / "books.json.gz")
    row = data["row"]
    land = data["landmarks"]
    w, _, b, _, _ = land
    for j in (1, 3, 4):
        s = land[j]
        for n in (1, 3):
            for mode in ("query", "pilot", "both"):
                arm = row["arms"][f"{j}/{n}/{mode}"]
                words, issued, anc = graph(arm["words"], data["roster"])
                marks = sorted(r for r in issued if r[0] == w)
                assert all(
                    sum(r[0] == h for r in issued) == end - start
                    for h, start, end in zip(
                        land, row["start"], arm["end"], strict=True
                    )
                )
                if mode == "pilot":
                    print(j, n, "pilot alone", len(marks))
                    continue
                departures = sorted(i for i in issued.values() if i[0] == w)
                launch = departures[0]
                (target,) = [r for r, i in issued.items() if i == launch]
                assert (launch, target) == ((w, 0), (b, 0))
                reply = next(
                    (b, k)
                    for k in range(target[1] + 1, len(words[b]))
                    if words[b][k] % 8 < 3
                )
                first = next((m for m in marks if reply in anc[m]), None)
                assert first is not None
                independent = [
                    r
                    for r in marks
                    if launch not in anc[issued[r]]
                    and issued[r] != launch
                    and (issued[r] == (s, 0) or (s, 0) in anc[issued[r]])
                ]
                inside = [
                    r for r in independent if launch in anc[r] and r in anc[first]
                ]
                before = [r for r in inside if r in anc[target]]
                after = [r for r in inside if reply in anc[r]]
                waiting = [r for r in inside if target in anc[r] and r in anc[reply]]
                # A ticket can have an independently proved inner clock mark only when
                # both endpoint comparisons follow from joint records.
                marked_transit = [
                    (i, r, m)
                    for r, i in issued.items()
                    for m in independent
                    if i in anc[m] and m in anc[r]
                ]
                all_transit = [
                    (i, r, m)
                    for r, i in issued.items()
                    for m in marks
                    if i in anc[m] and m in anc[r]
                ]
                assert not (before or waiting or after or all_transit or marked_transit)
                assert all(
                    m not in anc[target]
                    and target not in anc[m]
                    and m not in anc[reply]
                    and reply not in anc[m]
                    for m in inside
                )
                measured = (row["start"][0] + marks.index(first) + 1, len(inside))
                expected = {
                    (1, 1): (24, 1),
                    (1, 3): (25, 2),
                    (3, 1): (23, 0),
                    (3, 3): (26, 1),
                    (4, 1): (23, 0),
                    (4, 3): (23, 0),
                }
                assert measured == ((23, 0) if mode == "query" else expected[j, n])
                print(
                    j,
                    n,
                    mode,
                    "W receipts",
                    len(marks),
                    "first response date",
                    row["start"][0] + marks.index(first) + 1,
                    "independent",
                    len(independent),
                    "inside",
                    len(inside),
                    "outward/wait/return",
                    len(before),
                    len(waiting),
                    len(after),
                    "all ticket-interior marks",
                    len(all_transit),
                    len(marked_transit),
                    "W launch",
                    launch[1],
                    "B receipt",
                    target[1],
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
