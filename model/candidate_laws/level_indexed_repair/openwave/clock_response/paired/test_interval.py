"""Test command order at four fixed readings against all the payments."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "replay.py"))
DATES = (61, 85, 109, 133)
DIGEST = "94d1baa2acb86b977dee5a408ce55f47a63c9734d9105c5a8998ab99a1f645de"


def positions(label):
    b, k, d = label
    return b * k, (b * k + d) % 4


def check():
    raw = decompress((HERE / "interval.json.gz").read_bytes())
    print("Digest", sha256(raw).hexdigest(), flush=True)
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["sites"][:2] for lab in labs] == [[662994, 662999], [1728332, 1728345]]
    total = 0
    for lab in labs:
        p, h, _, _, _, f, _ = lab["sites"]
        chart = {int(u): row for u, row in lab["chart"].items()}
        assert len(lab["runs"]) == 72
        times = set()
        openings = set()
        switches = Counter()
        before, after = Counter(), Counter()
        for q in range(24):
            arms = {}
            for seq in ("AAA", "AAI", "AIA"):
                run = lab["runs"][f"{q}.{seq}"]
                n, doses = R["verify"](lab, chart, q, seq)
                total += n
                labels = R["observe"](lab, chart, q, seq, DATES)
                for i, (prev, nxt) in enumerate(zip(labels, labels[1:])):
                    assert nxt[0] == prev[0] ^ int(seq[i] == "A")
                    assert prev[2] == nxt[2]
                    assert positions(nxt)[0] == (positions(prev)[0] - 2 - doses[i]) % 4
                arms[seq] = labels
            a, b, c, d = arms["AAA"]
            assert c == a and d == b and arms["AAI"] == [a, b, a, a]
            e, g, u, v = arms["AIA"]
            assert (e, g) == (a, b) and positions(g) == positions(u)
            word = bytes.fromhex(lab["runs"][f"{q}.AIA"]["words"][str(p)])
            opening = word.split(bytes(range(3)))[1:37]
            fallback = (
                1 + (sum(3 + chart[p][1].index(f) in s for s in opening) // 3) % 3
            )
            openings.add((*a, fallback))
            assert u[1] == v[1] == (fallback if a[0] else a[1])
            assert v == (a[0], u[1], a[2])
            pos, mark = positions(a)
            end, last = positions(v)
            switches["position"] += int(pos != end)
            switches["C"] += int(bool(mark) != bool(last))
            before[pos, mark] += 1
            after[end, last] += 1
            times.add(tuple(map(positions, (a, b, v))))
            loss = {lab["runs"][f"{q}.{seq}"]["loss"] for seq in arms}
            assert len(loss) == 1
        assert len(openings) == 24
        assert sum(b for b, _, _, _ in openings) == 18
        assert all(k == l for b, k, d, l in openings if not b)
        assert {d for _, _, d, _ in openings} == ({2, 3} if p == 662994 else {0, 2})
        assert before == after and len(times) == 24
        assert switches == {"position": 12, "C": 8 if p == 662994 else 4}
        print(p, switches, len(times), "distinct joint histories", flush=True)
    assert total == 2844672
    print(total, "delivered payments")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
