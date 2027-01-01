"""Reconstruct the grants from M, then predict P's dates and H's stopped jobs."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
buyer = BASE["BEAT"]["buyer"]
DIGEST = "e8ced8b9f51b24b0e1e1a5053f7ec9b87b81a77be4c9f526321b1e09ce5be0f3"
P, H, C1, M, C3, T = 0, 1, 6, 7, 10, 11


def extend(lab, layout):
    ids = lab["ids"]
    tip = {2: 121, 202: 59}[lab["level"]]
    leaf = ids[C3]
    pair = [tip, ids[M]] if lab["reverse_priority"] else [ids[M], tip]
    assert layout == dict(
        ids=ids + [tip],
        hand=lab["hand"] + [2],
        near=lab["near"][:C3]
        + [[tip, ids[M], lab["sink"]], [lab["sink"], lab["sink"], leaf]],
        priority=lab["priority"][:C3] + [pair + [-1], [leaf, -1, -1]],
    )
    return {**lab, **layout, "stock": lab["stock"] + [1]}


def replay(lab, row, offset, late, dose):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in ds] for ds in lab["near"]]
    take = [[ids.index(v) for v in qs if v >= 0] for qs in lab["priority"]]
    lanes = [[i for i, u in enumerate(lab["ids"]) if u % 2 == bit] for bit in (0, 1)]
    size = len(send)
    stock, hand = lab["stock"] + [0], lab["hand"][:]
    words = [bytearray() for _ in send]
    hist = [[] for _ in send]
    known = [[0] * size for _ in send]
    log, work = [], []

    def stop(i):
        pages = defaultdict(bytearray)
        for d in range(stock[i] - 1):
            door = (hand[i] + d) % 3
            pages[i].append(door)
            v = send[i][door]
            if v < size:
                pages[v].append(3 + take[v].index(i))
        return {str(u): w.hex() for u, w in pages.items()}

    step = j = 0
    cut = None
    while stock[-1] < 2050 + dose:
        paid = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                d = hand[u]
                v = send[u][d]
                hand[u] = (d + 1) % 3
                words[u].append(d)
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for v in lanes[1 - step % 2]:
            for k, u in enumerate(take[v]):
                if (u, v) in paid:
                    words[v].append(3 + k)
                    known[v] = list(map(max, known[v], known[u]))
                    known[v][v] = len(hist[v]) + 1
                    hist[v].append(known[v])
        j += int((H, P) in paid)
        credit = len(hist[M])
        debit = len(words[M]) - credit
        if not log and (credit if late else debit) == offset + 7 + late:
            log.append([len(words[M]), 2])
            stock[M] += 2
        if cut is None and debit == offset + 10:
            cut = j, [bytes(w) for w in words]
            assert (H, P) in paid and credit == offset + 8 and send[M][hand[M]] == C3
            if dose:
                log.append([len(words[M]), dose])
                stock[M] += dose
            else:
                work = [stop(i) for i in range(size)]
        elif size == 12 and cut is not None:
            if (P, H) in paid and j == cut[0]:
                assert (C1, H) in paid and (C1, M) not in paid
                assert ((C3, M) in paid) == (not late)
                assert stock[M] - 1 == dose + 1 - late
            if (H, P) in paid and j == cut[0] + 1:
                assert ((M, C1) in paid) == (dose + 1 - late >= 3)
            if dose == 2 and (P, H) in paid and j in (cut[0] + 1, cut[0] + 2):
                work.append(stop(H))
        step += 1
        assert step < 5000
    assert stock[:-1] == [1] * size
    assert (
        log
        == row["log"]
        == [[14 + 2 * offset + late, 2]] + ([[18 + 2 * offset, dose]] if dose else [])
    )
    assert work == row["work"] and [w.hex() for w in words] == row["words"]
    for v in lanes[1] if size == 12 else [H]:
        assert row[str(v)] == [[a[v] for a in hist[P]], [a[P] for a in hist[v]]]
    return cut


def compare(lab, panel, offset):
    j = 19 if not offset else 74
    extended = len(lab["ids"]) == 12
    for dose in range(4) if extended else (2,):
        a, b = [panel[f"{dose}/{i}"] for i in (0, 1)]
        cuts = [replay(lab, r, offset, i, dose) for i, r in enumerate((a, b))]
        assert cuts[0][0] == cuts[1][0] == j
        if not extended:
            assert a["words"][:2] == b["words"][:2] and a["1"] == b["1"]
            return
        x, y = [c[1] for c in cuts]
        assert [i for i in range(12) if x[i] != y[i]] == [M, C3, T]
        assert x[C3][:-2] == y[C3] and x[T][:-2] == y[T]
        assert x[C3][-2:] == bytes((0, 3 + lab["priority"][C3].index(lab["ids"][T])))
        assert x[T][-2:] == bytes((3, 2))
        assert a["words"][P] == b["words"][P]
        changed = {v for v in (1, 2, 4, M, 9, T) if a[str(v)][0] != b[str(v)][0]}
        assert changed == (set(), set(), {H, M, T}, {M, T})[dose]
        assert a["11"][1] != b["11"][1] and a["words"][M] != b["words"][M]
        if dose != 2:
            assert a["words"][H] == b["words"][H] and a["1"] == b["1"]
        for i, r in enumerate((a, b)):
            ticket = panel[f"0/{i}"]["work"][C3]
            k = int("7" in ticket)
            assert k == 1 - i and ("11" in ticket) == bool(i)
            reader = {"words": r["words"], "front": r["1"]}
            marks, (_, b_arm) = buyer(lab, reader, P, 570)
            _, (c, d) = buyer(lab, reader, H, 570)
            hit = int(k + dose >= 3)
            assert d == b_arm == (b_arm[:8] * 72)[:570]
            assert c[j - 1 : j + 2] == (1, hit, 1 - hit)
            forecast = marks[j + 1] + 1 + b_arm[j % 8] + hit
            assert marks[j + 2] == forecast
            if dose >= 2:
                middle = buyer(lab, dict(words=r["words"], front=r["7"]), P, 570)[0]
                assert middle[j + 2] == 8 + offset + k
            if dose == 2:
                jobs = [len(bytes.fromhex(w["1"])) for w in r["work"]]
                assert jobs == [1024 + marks[n] - 3 * (n - 1) for n in (j + 2, j + 3)]
                assert (forecast, *jobs) == (
                    (37 + k, 1001 + k, 1000) if j == 19 else (133 + k, 932 + k, 932)
                )
    u, v = [panel[f"0/{i}"]["work"] for i in (0, 1)]
    assert [i for i in range(12) if u[i] != v[i]] == [C3]
    for pages in (u, v):
        assert [
            len(bytes.fromhex(pages[i].get(str(i), ""))) for i in (C1, M, C3, T)
        ] == [2, 0, 1, 0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = BASE["load"](HERE.parents[1] / "free.json.gz", BASE["BEAT"]["HASH"])
    labs = [r for r in raw if (r["side"], r["extension"]) == (2, 1)]
    results = BASE["load"](HERE / "books.json.gz", DIGEST)
    assert len(labs) == 4
    for lab, (layout, first, repeat, absorb) in zip(labs, results, strict=True):
        new = extend(lab, layout)
        compare(new, first, 0)
        compare(new, repeat, 24)
        compare(lab, absorb, 0)
    print(
        "8 paired challenges, 24 paired dose controls, 4 absorber controls, 224 stopped readings"
    )
