"""Read S's first ordinary payee through U's first payment to T and at clearance."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[1] / "charge"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read(row, roster, s, u, t):
    pages = {}
    cutoff = None
    scientific_first = None
    for cut in row["cuts"]:
        issued, received = Counter(), Counter()
        for name, raw in cut["entries"].items():
            v = int(name)
            doors, payers = roster[name]
            words = bytes.fromhex(raw)
            for mark in words:
                assert 0 <= mark < 6
                if mark < 3:
                    target = doors[mark]
                    issued[v, target] += 1
                    if v == s and scientific_first is None:
                        scientific_first = target
                else:
                    received[payers[mark - 3], v] += 1
            pages[v] = pages.get(v, b"") + words
        assert issued == received and issued
        if cutoff is None and issued[u, t]:
            cutoff = pages.copy()
    return cutoff, pages, scientific_first


def different(a, b):
    return {v for v in a.keys() | b.keys() if a.get(v, b"") != b.get(v, b"")}


def main():
    data = load(HERE / "books.json.gz")
    calibrate = runpy.run_path(str(CHARGE / "read.py"))["calibrate"]
    weights, _ = calibrate(load(CHARGE / "books.json.gz"))
    assert len(data["guides"]) == 6 and len(data["rosters"]) == 2
    totals = Counter()
    witnesses, other_at_end = [], []
    for i, group in enumerate(data["guides"]):
        s, u, t, _, w = group[:5]
        q = weights[s]
        assert weights[t] == 3 - q and weights[w] == q
        for pri, roster in enumerate(data["rosters"]):
            (x,) = set(roster[str(u)][0]) - {s, t}
            for mode in ("both", "sham", "no-S", "no-X", "less-S"):
                if mode not in ("both", "sham") and i:
                    continue
                rows = [data["cases"][f"{i}/{pri}/{rest}/{mode}"] for rest in (0, 1)]
                assert rows[0]["grants"] == rows[1]["grants"]
                starts, receipts = [], []
                for row in rows:
                    # Preselect K from S's held cold task before examining any
                    # scientific response at K. Check both ticket endpoints.
                    _, side, ordinal, credit, k, slot, next_credit = row["cold"][
                        str(s)
                    ][0]
                    assert (ordinal, credit) == (1, 0) and next_credit >= 1
                    assert (
                        roster[str(s)][0][side] == k
                        and roster[str(k)][1][slot - 3] == s
                    )
                    starts.append(k)
                    receipts.append(slot)
                assert starts[0] == starts[1] and receipts[0] == receipts[1]
                k, slot = starts[0], receipts[0]
                assert k not in (s, u, x, t, w)
                if not pri and mode == "both":
                    witnesses.append(k)
                evidence = [read(row, roster, s, u, t) for row in rows]
                for rest, (cutoff, pages, first) in enumerate(evidence):
                    if first is not None:
                        assert first == k
                    word = pages.get(k, b"")
                    assert word in (b"", bytes([slot]), bytes([slot, slot, 0]))
                    # A positive response can be called on K's second receipt from
                    # S. The following debit independently confirms usable work.
                    fires = word.count(slot) == 2
                    assert fires == (bool(rest) and mode in ("both", "no-X"))
                    totals[mode, rest, fires] += 1
                    if mode == "both":
                        assert (
                            first == k
                            and cutoff is not None
                            and cutoff[k] == bytes([slot])
                        )
                        assert pages.get(w, b"") == b""
                    if i == 0 and mode == "no-X":
                        intake = sum(mark >= 3 for mark in pages.get(u, b""))
                        assert intake < 2
                if mode == "both":
                    (early_a, a, _), (early_b, b, _) = evidence
                    assert different(early_a, early_b) == {s, u}
                    extra = different(a, b) - {s, u}
                    assert k in extra and not {t, w, x} & extra
                    assert len(extra) == (3 if i == 4 else 2)
                    if not pri:
                        other_at_end.append(extra)
                if i == 0 and mode == "sham":
                    assert not any(cut for row in rows for cut in row["cuts"])
        print(f"guide {i}, q(S)={q}, K={witnesses[-1]}")
    assert len(set(witnesses)) == 6 and not set.intersection(*other_at_end)
    assert totals["both", 1, True] == totals["both", 0, False] == 12
    print("At U's first payment to T only S and U distinguish the 12 pairs.")
    print(
        "K's second receipt signals occupied S in all 12; every vacant control is silent at that threshold."
    )
    print(
        "First guide: occupied no-X also fires K at both priorities, although U has fewer than two receipts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
