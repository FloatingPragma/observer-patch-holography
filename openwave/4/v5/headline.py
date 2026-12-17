"""OW-04. Archived v5 starts, simulated first-end counts, supplied free release.

This bounded replay takes the full-stream uniqueness index as an input. It
identifies the partner by reciprocal records, without assuming a unique point.
"""

import json
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import acos, cos, hypot, log, pi, sin, sqrt
from pathlib import Path
from struct import unpack, unpack_from

DATA = Path(__file__).resolve().parent / "data"
PINS = {
    "pair_sites": "55b9ce8599cc34c2a89cbbc88426204fffd9e885ef3609e2a309433fb3992a66",
    "pair_window": "c736124b4157a7a98bc7cf4aa495646983da15a7f4d09935fc83c6cde7679402",
}
MANIFEST = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
BANK = "ffd874575516b24d321ec003f1a6e6b0f547b99af1cd0967c54b0c90a7f79522"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
N = 2**48
EPS = sqrt(log(2 * 1760 / 0.001) / (2 * N)) + 1e-10


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(name):
    raw = (DATA / (name + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == PINS[name], name + " digest")
    doc = json.loads(raw)
    require(doc["manifest"] == MANIFEST, "v5 run")
    return doc


def registrations(doc):
    require(doc["join"] == JOIN and doc["ldc"] == BANK, "archive pins")
    require(len(set(doc["panel"])) == 7, "receiver panel")
    rows = {r[0]: r for r in doc["rows"]}
    names = {r[1]: r[0] for r in rows.values()}
    require(len(rows) == len(names) == len(doc["rows"]) == 1723, "register")
    raw = {k: bytes.fromhex(r[3]) for k, r in rows.items()}
    slots = {k: unpack_from("<3H", b, 8) for k, b in raw.items()}
    for k, b in raw.items():
        home, _, _, _, reports = unpack("<IHHBH", bytes.fromhex(rows[k][6]))
        e = rows[k][4]
        require(home == k and reports & 3 == b[0], "receiver opening")
        for load, q in zip(b[:2], e[3:], strict=True):
            require(load <= 2 and q in ({0}, {-3, 0, 1}, {-3})[load], "load/charge")
        require(
            all((x == -128) == (s == 0) for x, s in zip(e[:3], slots[k], strict=True)),
            "ports",
        )
        require(sum(x for x in e[:3] if x != -128) == e[4] - e[3], "current")

    def neighbours(k):
        for j, s in enumerate(slots[k]):
            if not s:
                continue
            h = names[rows[k][2][j]]
            t = rows[h][2].index(rows[k][1])
            require(slots[h][t] == s and rows[h][4][t] == -rows[k][4][j], "link")
            code = raw[k][4 + j] & 15
            require(raw[h][4 + t] & 15 == 4 * (code & 3) + (code >> 2), "matched loads")
            yield h, code

    cases, walls = [], []
    aliases = both = 0
    for a, listed in doc["homes"]:
        require(rows[a][7] >= 0 and rows[a][4][:3] == [0, 0, 0], "first end")
        left = dict(neighbours(a))
        require(len(left) == 3 and all(x & 3 == 1 for x in left.values()), "openings")
        peers = [h for h in left if raw[h][1] != 2]
        require(peers == [listed], "unique partner")
        b = peers[0]
        right = dict(neighbours(b))
        require(raw[a][1] == raw[b][1] == 1, "both single")
        require([h for h in right if raw[h][1] != 2] == [a], "closed component")
        walls.extend(h for h in (*left, *right) if h not in (a, b))
        qa, qb = rows[a][4][4], rows[b][4][4]
        require(qa != qb, "charge detector blind")
        cases.append([a, b, qa, qb])
        both += rows[b][7] >= 0
        aliases += sum(
            h != b
            and left[h] == left[b]
            and rows[h][4][4] == qb
            and rows[h][6][8:] == rows[b][6][8:]
            for h in left
        )
    require(
        len(cases) == 352 and len({k for r in cases for k in r[:2]}) == 704, "pairs"
    )
    require(
        (len(walls), len(set(walls)), both, aliases) == (1021, 1019, 156, 19),
        "controls",
    )
    return cases


def margin(q):
    """Rational bounds for the exact gate. delta=2r-pi/2=2d²/(r+g)."""
    g, h = Q(314159, 400000), Q(314160, 400000)
    s = Q(q * q, 216) ** 2
    lo, hi = 2 * s / (2 * h + s / (2 * g)), s / g
    # c=-sin(delta), delta-delta³/6 <= sin(delta) <= delta.
    amin, amax = g * g / (g * g + s), h * h / (h * h + s)
    require(0 < lo <= hi < Q(8, 1000) and Q(99, 100) < amin <= amax <= 1, "split")
    require(
        amin * (1 + lo - hi**3 / 6) > Q(998, 1000) and amax * (1 + hi) < Q(1002, 1000),
        "copy",
    )
    # x²+y²-2cxy=1-c² for consecutive cosines forces max(|x|,|y|)>.7.
    t, c = Q(7, 10), Q(8, 1000)
    require(2 * t * t * (1 + c) < 1 - c * c, "cosine invariant")
    near, far = (1 - t) / 2, Q(99, 100) * (1 + t) / 2
    require(min(Q(499, 1000) - near, far - Q(501, 1000)) > Q(34, 100), "two-visit gap")


def native(q):
    """Iterate the two orders, dropping the common phase exp(-i(g+d))."""
    margin(q)
    g, d = pi / 4, q * q / 216
    r = hypot(g, d)
    u, v = cos(r) + 1j * d * sin(r) / r, 1j * g * sin(r) / r
    a, b, p = 1, 0, [0]
    for _ in range(257):
        a, b = u * a + v * b, v * a + u.conjugate() * b
        require(abs(abs(a) ** 2 + abs(b) ** 2 - 1) < 1e-12, "order probability")
        p.append(abs(b) ** 2)
    return [p[1], p[2], p[103], p[257], (1 - p[1]) * p[256] + p[1] * (1 - p[256])]


def forecast(p, y):
    """Only two first-end frequencies enter. Bound the full early error box."""
    require(abs(p - 0.5) + EPS < 0.001, "first visit")
    c = y / (2 * p) - 1
    lo, hi = (y - EPS) / (2 * (p + EPS)) - 1, (y + EPS) / (2 * (p - EPS)) - 1
    require(-0.008 < lo <= c <= hi < 0.008, "second visit")
    amin, amax = 2 * (p - EPS) / (1 - lo), 2 * (p + EPS) / (1 - hi)
    require(0.99 < amin <= 1, "amplitude")
    a, w = 2 * p / (1 - c), acos(c)
    da, dw = max(a - amin, amax - a), max(w - acos(hi), acos(lo) - w)
    return [
        (a * sin(n * w / 2) ** 2, da + n * dw / 2 + EPS + 1e-10) for n in (103, 257)
    ]


def compare(cases, doc):
    require(doc["trials"] == N and doc["source"] == BANK, "shot bank")
    exact = {q: native(q) for q in (1, 3, 4)}
    counts = Counter()
    error = allowance = law = 0
    gap = wrong = 1
    for case, row in zip(cases, doc["samples"], strict=True):
        require(case == row[:4], "matched appointments")
        require(all(type(h) is int and 0 <= h <= N for h in row[4:]), "counts")
        rates = [h / N for h in row[4:]]
        p, y, short, long, copied = rates
        predictions = forecast(p, y)
        for observed, (pred, radius) in zip((short, long), predictions, strict=True):
            require(abs(observed - pred) < radius, "held forecast")
            error, allowance = max(error, abs(observed - pred)), max(allowance, radius)
        require(abs(copied - predictions[1][0]) > predictions[1][1], "copied control")
        gap = min(gap, abs(long - copied))
        q = abs(case[2] - case[3])
        counts[q] += 1
        law = max(law, *(abs(x - z) for x, z in zip(rates, exact[q], strict=True)))
        wrong = min(wrong, *(abs(y - v[1]) for j, v in exact.items() if j != q))
    require(
        counts == {1: 146, 3: 60, 4: 146} and law < EPS < wrong / 2, "native controls"
    )
    return {
        "pairs": len(cases),
        "per_contrast": dict(counts),
        "held": 2 * len(cases),
        "copied_rejected": len(cases),
        "opening_aliases_with_charge": 19,
        "largest_error": round(error, 12),
        "largest_allowance": round(allowance, 12),
        "minimum_copy_gap": round(gap, 12),
        "largest_law_error": round(law, 12),
        "minimum_wrong_contrast_error_at_two": round(wrong, 12),
        "per_rate_allowance": round(EPS, 12),
    }


def replay():
    return compare(registrations(read("pair_sites")), read("pair_window"))


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":")))
