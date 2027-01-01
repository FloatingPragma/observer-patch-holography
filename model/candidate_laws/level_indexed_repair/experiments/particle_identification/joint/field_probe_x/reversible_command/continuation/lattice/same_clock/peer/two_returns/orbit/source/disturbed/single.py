"""Select at most one named payment on P's ongoing record."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
R, V, F = (B[k] for k in ("R", "V", "F"))
DIGEST = "c901b59167f630eefcb628747d84c32b140ce1999b74bd90d722c44e3cb64b96"


def table(ref):
    slow = {a: tuple(ref[(j + a) % 8] for j in range(30, 40)) for a in range(8)}
    index = defaultdict(list)
    for fast in product((0, 1), repeat=10):
        if any(sum(fast[j : j + 4]) < 3 for j in range(7)):
            continue
        for a, strip in slow.items():
            index[tuple(x + y for x, y in zip(fast, strip, strict=True))].append(a)
    pairs = {w: v for w, v in index.items() if len(v) == 2}
    assert Counter(map(len, index.values())) == {1: 246, 2: 21}
    assert all(a % 2 != b % 2 for a, b in pairs.values())
    triggers = set()
    for size in range(1, 11):
        for prefix in {w[:size] for w in pairs}:
            if any(prefix[:m] in triggers for m in range(1, size)):
                continue
            if all(
                slow[a][size - 1] != slow[b][size - 1]
                for w, (a, b) in pairs.items()
                if w[:size] == prefix
            ):
                triggers.add(prefix)
    assert len(triggers) == 14
    return index, slow, triggers


def identify(data, counts, membership):
    index, slow, triggers = data
    selected = None
    seen = ()
    for i, n in enumerate(counts):
        seen += (n,)
        if seen in triggers:
            assert selected is None
            selected = (i, membership(i))
    possible = index[seen]
    if selected is not None:
        j, bit = selected
        possible = [a for a in possible if slow[a][j] == bit]
    (phase,) = possible
    return phase


def audit():
    stats = Counter()
    for panel, digest, keys in (
        ("books", B["DIGEST"], R["KEYS"]),
        ("single", DIGEST, R["CONTROLS"]),
    ):
        raw = decompress((HERE / (panel + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        labs = json.loads(raw)
        assert [lab["sites"][0] for lab in labs] == [662994, 1728332]
        for lab in labs:
            p, h, d, s, x, f, y = lab["sites"]
            chart = {int(k): v for k, v in lab["chart"].items()}
            assert set(lab["runs"]) == set(keys)
            observed = {}
            for key, run in lab["runs"].items():
                if panel == "single":
                    stats["payments"] += V["replay"](lab, chart, key)
                word = bytes.fromhex(run["words"][str(p)])
                groups = word.split(bytes(range(3)))[1:103]
                assert all(3 + chart[p][1].index(h) in group for group in groups)
                counts = tuple(len(g) - 1 for g in groups)
                early = F["stream"](word, chart[p][1], s)[:16]
                index = table(early[8:16])

                def ask(j):
                    stats["asked"] += 1
                    return 3 + chart[p][1].index(s) in groups[30 + j]

                a = identify(index, counts[30:40], ask)
                (q,) = F["learned"](run, p, h, chart, 9, 16)
                dates = B["dates"](q, a)
                signs = F["shifted"](F["slow_signs"](early), a)
                assert a == (3 * int(key[1]) - 2 * int(key[2])) % 8
                assert F["learned"](run, p, h, chart) == dates
                costs = B["prices"](run)
                assert all(
                    costs[j + 1] - costs[j] == 2 - counts[36 + j] for j in range(3)
                )
                slow = F["stream"](word, chart[p][1], s)
                assert slow[30:40] == index[1][a]
                start = 32 + early.index(True)
                assert signs == tuple(
                    int(slow[t] == slow[t + 3]) for t in range(start, start + 8)
                )
                fast = F["stream"](word, chart[p][1], f)
                assert all(sum(fast[j : j + 4]) >= 3 for j in range(2, 99))
                observed[key] = ("".join(map(str, counts[30:])), dates)
                stats["ambiguous"] += int(len(index[0][counts[30:40]]) == 2)
                stats["dates"] += len(dates)
            if panel == "single" and p == 662994:
                first = ("E30", "G43", "J33")
                assert {observed[k][0][:9] for k in first} == {"111121111"}
                assert len({observed[k][1] for k in first}) == 3
                assert observed["E30"][0][:10] == observed["G43"][0][:10]
                assert observed["U30"][0] == observed["W43"][0] == "12112111" * 9
                assert observed["U30"][1] != observed["W43"][1]
    return dict(stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(audit())
