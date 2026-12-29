"""Verify observer dates, signed bilateral words and the final one-surplus counts."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEVELS = (0, 1, 2, 3, 202)


def named_event(u, w, page):
    side = w & 7
    assert side < 6
    if side < 3:
        return (u, page["neighbours"][side], w >> 3), True
    return (page["incoming"][side - 3], u, w >> 3), False


def read_witness(level, data, sample):
    path = sample["path"]
    j, a, _, b, _ = path
    core = {j, a, b}
    assert path == [j, a, j, b, j] and len(core) == 3
    pages = sample["pages"]
    rim = {v for u in core for v in pages[u]["neighbours"] if v is not None} - core
    assert set(pages) == core | rim
    marks = {
        str(2 * int(home) + lane): 1 << i
        for i, (home, lane) in enumerate(data["sources"])
    }
    stock, credit, debit, mask = {}, {}, {}, {}
    starts = {}
    for u, p in pages.items():
        old = bytes.fromhex(p["prior"])
        credit[u] = sum((w & 7) >= 3 for w in old)
        debit[u] = len(old) - credit[u]
        stock[u] = 4 + credit[u] - debit[u]
        assert stock[u] >= 1
        seen = marks.get(u, 0)
        for w in old:
            if (w & 7) >= 3:
                seen |= w >> 3
            else:
                assert seen == w >> 3
        mask[u] = seen
        starts[u] = (credit[u], debit[u])
    assert all(stock[u] == 1 + int(u == j) for u in core)
    first = stock.copy()
    events = []
    for k, (source, payee) in enumerate(zip(path, path[1:])):
        words = {u: bytes.fromhex(p["four"][k]) for u, p in pages.items()}
        assert all(len(words[u]) == int(u in (source, payee)) for u in core)
        sent, is_sent = named_event(source, words[source][0], pages[source])
        got, is_issue = named_event(payee, words[payee][0], pages[payee])
        assert sent == got == (source, payee, mask[source]) and is_sent and not is_issue
        assert stock[source] == 2 and stock[payee] == 1
        for u in pages:
            for w in words[u]:
                (_, _, payload), out = named_event(u, w, pages[u])
                if out:
                    assert stock[u] >= 2 and mask[u] == payload
                    stock[u] -= 1
                    debit[u] += 1
                else:
                    stock[u] += 1
                    credit[u] += 1
                    mask[u] |= payload
        events.append((source, payee, debit[source], credit[payee], sent[2]))
    assert all(stock[u] == first[u] for u in core)
    quiet = all((credit[u], debit[u]) == starts[u] for u in rim)
    return events, quiet


def bare(example):
    j = example["station"]
    x = list(bytes.fromhex(example["four"]))
    a, b = [example["neighbours"][x[i] & 7] for i in (0, 2)]
    assert None not in (a, b) and j != a != b and j != b
    assert [example["incoming"][(x[i] & 7) - 3] for i in (1, 3)] == [a, b]
    assert all((x[i] & 7) < 3 for i in (0, 2)) and all(
        3 <= (x[i] & 7) < 6 for i in (1, 3)
    )


def verify():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    for level in LEVELS:
        row = data[str(level)]
        simple = row["counts"]
        assert row["issues"] - row["workingReceipts"] == 3 * row["working"]
        assert (
            row["bare"] >= simple["local"] >= simple["quietRim"] >= simple["globalOne"]
        )
        assert row["homes"] == (3226 if level == 202 else 20 * 4**level)
        bare(row["bareExample"])
        for kind, sample in row["witnesses"].items():
            events, quiet = read_witness(level, row, sample)
            assert quiet or kind not in ("quietRim", "globalOne")
            assert sample["domainSurplus"] != 1 or quiet
            if kind == "unmarked":
                assert all(e[-1] == 0 for e in events)
            if kind == "globalOne":
                assert sample["domainSurplus"] == 1
        tail = row["lastWalk"]
        for i, (u, v, w, r, issue, receipt) in enumerate(tail):
            assert issue > 0 and (w & 7) < 3
            if v is None:
                assert i == len(tail) - 1 and r is None and receipt is None
            else:
                assert receipt > 0 and 3 <= (r & 7) < 6 and w >> 3 == r >> 3
                assert tail[i + 1][0] == v
        path = [v[0] for v in tail] + ([None] if tail else [])
        found = [
            i
            for i in range(max(len(tail) - 3, 0))
            if path[i] == path[i + 2] == path[i + 4] and path[i + 1] != path[i + 3]
        ]
        assert len(found) == simple["globalOne"]
        if found:
            i = found[0]
            sample = row["witnesses"]["globalOne"]
            events, _ = read_witness(level, row, sample)
            assert events == [
                (u, v, d, c, w >> 3) for u, v, w, r, d, c in tail[i : i + 4]
            ]
            assert row["issues"] - sample["issuedThroughReturn"] == len(tail) - i - 4
        print(
            level,
            simple,
            "final-walk four-contact opportunities",
            max(0, len(tail) - 4),
        )
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
