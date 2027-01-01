"""Check N's local readout and the exact positive sectors of the four-worker drive."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
LAB = run_path(str(BASE / "read.py"))
S = LAB["S"]
N, W, P, Z = LAB["CREW"]
assert (N, W, P, Z) == (33358336, 32670721, 33363969, 33358343)
STATES = S["reachable"]()
SITES = "NWPZ"
ZERO = "N" * 6


def follow(s, sequence, out, incoming):
    """From the measured chart, predict only N's local issue and receipt bytes."""
    word = bytearray()
    for letter in sequence:
        u = SITES.index(letter)
        hands = list(s)
        while True:
            k = hands[u]
            hands[u] = (k + 1) % 3
            if u == 0:
                word.append(out[k])
                u = k + 1
            elif k == 0:
                word.append(incoming[u - 1])
                u = 0
            else:
                break
        new = tuple(hands)
        assert S["step"](s, letter) == (new, (SITES[u], k))
        a, b = S["charge"](s)
        x, y = S["GENERATORS"][letter]
        assert S["charge"](new) == ((a + x) % 18, (b + y) % 3)
        s = new
    return s, bytes(word)


def local_reader():
    fingerprint = sha256(decompress((BASE / "books.json.gz").read_bytes())).hexdigest()
    assert (
        fingerprint
        == "57c5196c31c5d4c9ac89fcc3397ec13b780338bc4fa58d6607a72d99f8a4f8b9"
    )
    data = LAB["read"]("books.json.gz")
    assert set(data) == {"5/1", "6/-1"}
    first, later = {}, {}
    durations = Counter()
    for mount, lab in data.items():
        chart = {int(k): v for k, v in lab["chart"].items()}
        home = lab["preparation"]["start"]
        out, incoming = [
            tuple(side.index(v) + 3 * j for v in (W, P, Z))
            for j, side in enumerate(chart[N])
        ]
        for s in STATES:
            row = lab["offsets"]["".join(map(str, s))]
            snapshot = row["start"]
            assert LAB["offsets"](snapshot, home) == s
            ticks = {}
            for part in row["serial"][:6]:
                LAB["inspect"](part, chart, ticks, snapshot, funds=[N])
                snapshot = part["after"]
            after, calibration = follow(s, ZERO, out, incoming)
            assert after == LAB["offsets"](snapshot, home) == s
            assert calibration == LAB["nword"](row, 6)
            assert len(calibration) == 12 and sum(b >= 3 for b in calibration) == 3
            assert first.setdefault(calibration, s) == s
            words = later.setdefault(s, {})
            for donor in SITES:
                target, block = follow(s, donor + ZERO, out, incoming)
                assert target == S["step"](s, donor)[0]
                assert words.setdefault(block, target) == target
                if mount == "5/1":
                    durations[sum(b >= 3 for b in block)] += 1
            assert len(words) == 4 and len(set(words.values())) == 4
            assert not any(x.startswith(y) for x in words for y in words if x != y)
    assert len(first) == len(later) == 54
    return first, later, durations


def power(k):
    # Coordinates of zeta^k in 1,zeta,...,zeta^5 for a primitive 18th root.
    # zeta^9 = -1 and zeta^6 = zeta^3 - 1.
    sign, j = divmod(k % 18, 9)
    v = [0] * 6
    if j < 6:
        v[j] = 1
    else:
        v[j - 3], v[j - 6] = 1, -1
    return tuple((-1) ** sign * x for x in v)


def eigen(a, b, direction):
    terms = [
        power(direction * (a * x + 6 * b * y)) for x, y in S["GENERATORS"].values()
    ]
    return tuple(map(sum, zip(*terms, strict=True)))


def real_modes():
    real = {}
    for a, b in product(range(18), range(3)):
        val = eigen(a, b, 1)
        if val == eigen(a, b, -1):
            assert val[1:] == (0,) * 5
            real[a, b] = val[0]  # four times the eigenvalue
    assert real == {
        (0, 0): 4,
        (9, 0): -4,
        **{(a, b): 1 for a in (0, 6, 12) for b in (1, 2)},
        **{(a, b): -1 for a in (3, 9, 15) for b in (1, 2)},
    }
    return real


def verify_transfers(later):
    # Fix the names of the three bins by their values at alpha = 0 modulo 3.
    perms = tuple(permutations(range(3)))
    charges = {s: S["charge"](s) for s in later}
    assert len(charges) == len(set(charges.values())) == 54
    for i, j in product(perms, repeat=2):
        rows = (perms[0], i, j)
        f = {s: rows[a % 3][b] for s, (a, b) in charges.items()}
        assert Counter(f.values()) == {0: 18, 1: 18, 2: 18}
        for s, words in later.items():
            assert Counter(f[t] for t in words.values()) == Counter([0, 1, 2, f[s]])
    for s, words in later.items():
        # Joint product of beta with alpha+beta reveals alpha modulo 3.
        a = charges[s][0]
        assert Counter((charges[t][0] - a) % 3 for t in words.values()) == {0: 1, 1: 3}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    first, later, durations = local_reader()
    verify_transfers(later)
    print(
        "N",
        N,
        "starts",
        len(first),
        "blocks by receipt length",
        sorted(durations.items()),
    )
    print("Real modes, four times the eigenvalue", real_modes())
