"""Two non-donors recover a net fraction. Keep the two cuts and test single-bit errors."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cycles.py"))
W, D, HAND = C["W"], C["D"], C["HAND"]
DIGEST = "a99c60cacbd2770f7b4b80ea469218018c23cf6c645a46082841d12ff259552f"
KEEP = (0, 1, 2, 3, 5, 6, 10, 11, 58, 59, 317, 723)
SIZES = [
    (291, 531, 291, 531),
    (581, 981, 651, 1041),
    (831, 1031, 961, 1041),
    (1001, 1041, 1041, 1041),
    (1041, 1041, 1041, 1041),
]


def prediction(x):
    # Issue all currently available surplus at one worker at a time.
    # Only its three door counts matter for the balance at each clearance.
    paid = Counter()
    received = Counter()
    bal = Counter()
    hand = dict(zip(D, HAND, strict=True))
    readings = []
    for _ in range(5):
        bal[3] += x
        bal[10] += 1040 - x
        while any(bal.values()):
            for u in D:
                m = bal[u]
                if not m:
                    continue
                bal[u] = 0
                for j, v in enumerate(D[u]):
                    sent = (m + 2 - (j - hand[u]) % 3) // 3
                    if v:
                        bal[v] += sent
                        received[v] += sent
                    paid[u, v] += sent
                hand[u] = (hand[u] + m) % 3
        readings.append(
            (
                paid[3, 8],
                paid[10, 23],
                sum(paid[3, v] for v in D[3]),
                received[3],
                received[19],
                received[40],
            )
        )
    return readings


def advances(cuts):
    v = [0] * 6
    out = []
    for *values, digest in cuts:
        assert len(bytes.fromhex(digest)) == 32
        v = [a + b for a, b in zip(v, values, strict=True)]
        out.append(tuple(v))
    return out


def replay(x, rev, full, cuts):
    grant, start, *laps = full
    assert grant == [3, x, 10, 1040 - x] and start == [121, 122]
    opening = (start, [[0, 0]] * 8, HAND, 1, [u % 2 for u in D])
    for idx, ((words, marks), cut) in enumerate(zip(laps, cuts, strict=True)):
        assert (
            sha256(
                json.dumps([words, marks], separators=(",", ":")).encode()
            ).hexdigest()
            == cut[-1]
        )
        run = W["Replay"](opening, rev, 3, x, 10, 1040 - x).finish()
        assert run.report()[0] == words
        assert run.local() == W["F"]["clip"](marks, opening[0])
        if idx:
            assert run.raw == marks
        a, b = [
            run.words[u].count(3 + W["SLOTS"][rev, u].index(peer))
            for u, peer in ((8, 3), (23, 10))
        ]
        debit = sum(run.words[3].count(k) for k in range(3))
        assert cut[:-1] == [a, b, debit, len(run.words[3]) - debit, *map(len, marks)]
        now = [v + len(m) for v, m in zip(opening[0], marks, strict=True)]
        opening = (
            now,
            run.known.values(),
            run.hand.values(),
            run.lane,
            run.sides.values(),
        )


def message(obs):
    return obs[1][:2] + (sum(obs[0][:2]) % 2,)


def check():
    # Build a blind decoding table from the recurrence before reading the archive.
    forecast = {x: prediction(x) for x in range(1041)}
    decoder = {message(y): x for x, y in forecast.items()}
    assert len(decoder) == 1041
    records = W["R"]["read"](HERE / "two_cuts.json.gz", DIGEST)
    assert [k for k, *_ in records] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    old = C["panel"]()
    for (key, *rows), (okey, *prior) in zip(records, old, strict=True):
        rev = key[0]
        assert key == okey
        old_laps = {g[1]: [g, start, *laps[:5]] for g, start, *laps in prior}
        sizes = [[set() for _ in range(4)] for _ in range(5)]
        pairs = defaultdict(list)
        for expected, (label, cuts, full) in zip(range(1041), rows, strict=True):
            assert len(cuts) == 5
            obs = advances(cuts)
            x = decoder[message(obs)]
            assert x == label == expected
            assert obs == forecast[x]
            assert (x in KEEP) == (full is not None)
            if x in KEEP:
                replay(x, rev, full, cuts)
            if x in old_laps:
                if full is None:
                    # X=4 retains digests here and full records in cycles.json.gz.
                    assert x == 4
                    replay(x, rev, old_laps[x], cuts)
                else:
                    assert full == old_laps[x]
                n, paid = C["predict"](x)
                assert Q(104 * x, 60216 + 87 * x) == Q(paid[3] - n[3], paid[3])
            for j, y in enumerate(obs):
                seq = tuple(k[:2] for k in obs[: j + 1])
                for s, v in zip(
                    sizes[j], (y[0], y[:2], tuple(t[0] for t in seq), seq), strict=True
                ):
                    s.add(v)
            pairs[obs[1][:2]].append((x, obs))
            _, _, i, n, _, _ = obs[1]
            assert Q(i - n, i) == Q(2 * x, forecast[x][1][2])
        assert [tuple(map(len, t)) for t in sizes] == SIZES
        assert Counter(map(len, pairs.values())) == {1: 921, 2: 60}
        changes = Counter()
        for group in pairs.values():
            if len(group) == 2:
                (x, p), (y, q) = group
                assert y == x + 1
                changes[q[0][0] - p[0][0], q[0][1] - p[0][1]] += 1
                assert decoder[message(p)[:2] + (1 - message(p)[2],)] == y
        assert changes == {(1, 0): 30, (0, -1): 30}
        print("reverse", rev, "all 1041, 60 ambiguous pairs resolved by parity")
    for i, j, n, ab in [
        (0, 1, 1, (193, 483)),
        (10, 11, 2, (392, 960)),
        (58, 59, 3, (628, 1400)),
    ]:
        assert forecast[i][n - 1][:2] == forecast[j][n - 1][:2] == ab
    assert forecast[5][3][0] == forecast[6][3][0] == 778


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
