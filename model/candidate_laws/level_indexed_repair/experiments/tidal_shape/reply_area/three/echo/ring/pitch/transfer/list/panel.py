"""Fixed pseudo-random admission lists and endpoint comparisons for the two-arm experiment."""

from hashlib import sha256
from itertools import product

SEED = b"intake-8/pitch/2027-01-02/blind/v1"
SIZES = {"short": (16, 1100, 3000), "long": (64, 4400, 12000)}


def tickets(panel, representative, denominator, row):
    """High byte threshold on an indexed pseudorandom sequence, fixed before service."""
    n, length, _ = SIZES[panel]
    assert 0 <= row < n and denominator in (2, 4)
    key = SEED + f"/{panel}/{representative}/{denominator}/{row}/".encode()
    raw = b"".join(
        sha256(key + str(i).encode()).digest() for i in range((length + 31) // 32)
    )
    return bytes(v < 256 // denominator for v in raw[:length])


def cases():
    for q in (2, 4):
        for i in range(8):
            yield "short", i, q
        yield "long", 0, q


def freeze():
    data = b"".join(tickets(*c, j) for c in cases() for j in range(SIZES[c[0]][0]))
    return len(data), sha256(data).hexdigest()


def openings(row, read):
    _, offsets = read["normalize"](row)
    anchor = tuple((i - j) % 3 for i, j in zip(row["first"], offsets, strict=True))

    def cycle(h):
        a = read["signals"](read["ports"](False), h)[64:104]
        return min(tuple(a[i:] + a[:i]) for i in range(40))

    found = {cycle(anchor): anchor}
    for h in product(range(3), repeat=6):
        hands = (0, *h)
        found.setdefault(cycle(hands), hands)
    assert len(found) == 8
    return [
        [(i + j) % 3 for i, j in zip(hands, offsets, strict=True)]
        for hands in found.values()
    ]


if __name__ == "__main__":
    print(freeze())
