"""Bound the final receipt latency from the W and S books in their one installed order."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
W, S, V, H, PRE = [OLD[k] for k in ("W", "S", "V", "H", "PRE")]


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def signed(row):
    books = {}
    paid, heard = Counter(), Counter()
    for site, raw in row["pages"].items():
        home = int(site)
        out, inc = row["charts"][site]
        book = []
        for b in bytes.fromhex(raw):
            mark, opcode = divmod(b, 8)
            assert mark < 8 and opcode < 6
            if opcode < 3:
                entry = (home, out[opcode], mark)
                paid[entry] += 1
            else:
                entry = (inc[opcode - 3], home, mark)
                heard[entry] += 1
            book.append(entry)
        books[home] = book
    assert paid == heard
    return books


def position(book, edge):
    return [i for i, event in enumerate(book) if event[:2] == edge]


def verify(row, parent, source, mode, due):
    assert row["charts"] == parent["charts"] and row["retired"] == parent["retired"]
    assert row["charts"][str(W)][1] == [V, H, S]
    assert row["charts"][str(S)][1][:2] == [W, PRE]
    books = signed(row)
    old = OLD["signed"](parent)
    for site, events in books.items():
        edges = [e[:2] for e in events]
        if site in (W, S):
            edges.pop(position(events, (W, S))[-1])
        assert edges == [e[:2] for e in old[site]]
    w, s = books[W], books[S]
    w_ticks = position(w, (S, W))
    s_issues = position(s, (S, W))
    issued = position(w, (W, S))[-1]
    received = position(s, (W, S))[-1]
    assert w_ticks[due - 1] < issued < w_ticks[due]
    assert s_issues[due - 1] < received < s_issues[due]
    science = position(s, (PRE, S))
    marked = [i for i, k in enumerate(w_ticks, 1) if w[k][2] & 4]
    if mode == "withheld":
        assert not science and not marked and len(w_ticks) == 15
        return
    expected = 3 if source == "mirror" else 1
    assert w[issued][2] == s[received][2] == (expected if due <= 12 else expected | 4)
    assert len(science) == 1 and s[science[0]][2] == expected | 4
    assert marked == list(range(13, 17))
    assert s_issues[11] < science[0] < s_issues[12]
    assert all(w[w_ticks[k - 1]][2] == expected | 4 for k in marked)
    first_joined = next(i for i, k in enumerate(w_ticks, 1) if w[k][2] & 1)
    if due <= 12:
        assert received < science[0] and first_joined == due + 1
    else:
        assert science[0] < s_issues[12] < received and first_joined == 13
    if due == 12:
        assert w_ticks[11] < issued and received < science[0] < s_issues[12]
        assert w[w_ticks[12]][2] == s[s_issues[12]][2]


def main():
    rows, parent = load(HERE / "books.json.gz"), load(HERE.parent / "books.json.gz")
    assert len(rows) == 10
    for key, row in rows.items():
        sense, source, mode, due = key.split("/")
        verify(row, parent[f"{sense}/{source}/{mode}"], source, mode, int(due))
    print(
        "Ten final-contact trials passed including earlier, later and withheld controls."
    )
    print(
        "At fixed W and S priority, S's science intake is after W tick 12 and before W tick 13."
    )
    print(
        "The early W question can put the J/X mark on tick 12. The last payer's own bit first arrives on 13."
    )


if __name__ == "__main__":
    assert __debug__
    main()
