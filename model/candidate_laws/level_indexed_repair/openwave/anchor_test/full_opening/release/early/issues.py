"""Test the same questions after W's issues and receipts on whole opening 5007."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[4] / "openRSI/phase_marks/seven.py"))
DIGEST = "578f05c0b67c24b78ca16ba744fd2a52d7d9034bdb423e3c5b6b950646102888"
FIRST = "c4730754cfa6e7088dcbd00b83dbda987933eac87076ad0b74d0930849274000"
W = 35


def books():
    free = None
    receipt, issue = {}, {}
    for folder, digest in S["SIX"]["ARCHIVES"].items():
        data = decompress((HERE.parent / folder / "books.json.gz").read_bytes())
        assert sha256(data).hexdigest() == digest
        table, rows = json.loads(data)
        for flip, n, bid, tick, dose, mark, prep, pages in rows:
            if (flip, n, bid) != (False, 96, 3):
                continue
            setup = [table[k] for k in prep]
            word = bytes.fromhex(table[pages[W]])
            if not dose:
                assert not tick and free is None
                free = setup, word
            elif dose == 3:
                assert mark == 2 * tick - 1 and tick not in receipt
                receipt[tick] = setup, word
    data = decompress((HERE / "issues.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    first = json.dumps(rows[:12], separators=(",", ":")).encode()
    assert sha256(first).hexdigest() == FIRST
    for tick, mark, prep, pages in rows:
        assert mark == 2 * tick and tick not in issue and len(pages) == 38
        issue[tick] = prep, bytes.fromhex(pages[W])
    assert set(receipt) == set(range(25, 43)) and set(issue) == set(range(25, 39))
    setup, reference = free
    assert len(reference) >= 84
    assert all((x >= 251) == (i % 2 == 0) for i, x in enumerate(reference[:84]))
    for words, offset in ((receipt, 1), (issue, 0)):
        for t, (start, w) in words.items():
            cut = 2 * t - offset
            assert start == setup and w[:cut] == reference[:cut]
            if offset:
                assert w[cut] < 251
            words[t] = S["company"](w[cut:], 58 if t <= 37 else 5)
    return receipt, issue


def responses(receipt, issue):
    names = [f"R{d}" for d in range(6)]
    names += [f"B{k}" for k in (1, 3, 4, 5, *range(53, 59))]
    names += [f"I{d}.{k}" for d in (1, 2) for k in range(1, 6)]
    rows = []
    for j in range(25):
        t, sent = 25 + j // 2, j % 2
        word = (issue if sent else receipt)[t]
        early = (word[1],) + tuple(receipt[t + d][1] for d in range(1, 6))
        late = word[52:58]
        assert early == tuple(int((t - 25 + d) % 6 == 2) for d in range(6))
        assert late == receipt[t][52:58]
        waits = tuple(x for d in (1, 2) for x in issue[t + sent + d - 1][:5])
        row = early + word[:1] + word[2:5] + late + waits
        rows.append(dict(zip(names, row, strict=True)))
        print(
            "I" if sent else "R",
            t,
            *("".join(map(str, v)) for v in (word[:5], late, waits)),
        )
    assert [t for t in range(25, 37) if receipt[t][:5] != issue[t][:5]] == [
        27,
        29,
        30,
        33,
        35,
        36,
    ]
    assert issue[30][:5] == (0, 0, 0, 0, 1) and not issue[30][57]
    assert issue[37][52] == 1 and receipt[25][52] == 0
    return names, rows


def minimum(names, rows):
    pairs = list(combinations(range(25), 2))
    all_pairs = (1 << len(pairs)) - 1
    cover = {
        k: sum((rows[i][k] != rows[j][k]) << b for b, (i, j) in enumerate(pairs))
        for k in names
    }
    chosen = "R0 R2 R3 R4 B3 B53 B54 B56 B58 I2.4".split()
    assert len(names) == 26 and len(chosen) == 10 and len(pairs) == 300
    assert all(any(rows[i][k] != rows[j][k] for k in chosen) for i, j in pairs)

    def feasible(uncovered, slots):
        if not uncovered:
            return True
        if not slots:
            return False
        # A successful selection must cover this one remaining pair.
        bit = min(
            (i for i in range(len(pairs)) if (uncovered >> i) & 1),
            key=lambda i: len(by_pair[i]),
        )
        return any(feasible(uncovered & ~c, slots - 1) for c in by_pair[bit])

    by_pair = [
        {c for c in cover.values() if (c >> bit) & 1} for bit in range(len(pairs))
    ]
    assert not feasible(all_pairs, 9)
    print("All 300 pairs, minimal fixed menu of raw bits", *chosen)


def regular(rows):
    word = [row["R0"] for row in rows]
    assert word == [0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0] * 2 + [0]
    assert all(word[:-k] != word[k:] for k in range(1, 12))
    # Every nonzero cyclic shift breaks the pattern on the 25 rays.
    assert all(word != word[k:] + word[:k] for k in range(1, 25))
    # In the product construction use a 12-ray period and a 3-turn period.
    assert [3 * i + j for i in range(12) for j in range(3)] == list(range(36))


if __name__ == "__main__":
    names, rows = responses(*books())
    minimum(names, rows)
    regular(rows)
