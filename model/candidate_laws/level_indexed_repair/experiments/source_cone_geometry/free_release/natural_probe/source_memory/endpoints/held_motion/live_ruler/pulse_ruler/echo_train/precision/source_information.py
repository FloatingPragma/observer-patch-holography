"""Information about the prepared source in the same books that time the echoes.

Condition on guide, release, direction, and echo protocol. For an ensemble
with supplied occupied fraction p, a deterministic binary-source detector has
mutual information H_b(p) if its two outputs differ, zero if they coincide.
On the ring two named observers have the same partition, so pooling their
two readings still carries H_b(p). These are preparation and record entropies.
"""

from bisect import bisect_left
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def first_payee(shot, chart, home):
    """Pair the first local issue with its recipient's first matching receipt."""
    book = bytes.fromhex(shot["words"][str(home)])
    issue = book[0]
    port = issue % 8
    assert port < 3
    peer = chart[home][0][port]
    inlet = 3 + chart[peer][1].index(home)
    journal = bytes.fromhex(shot["words"][str(peer)])
    j = next(i for i, w in enumerate(journal) if w % 8 == inlet)
    assert journal[j] // 8 == issue // 8
    return port, peer, j + 1


def pilot_dates(shot, chart, home, sender, bit):
    book = bytes.fromhex(shot["words"][str(home)])
    use = [(j, peer) for j, peer in enumerate(chart[home][1], 3) if peer in chart]
    op, payer = use[-1]
    assert payer != sender
    marks = [j for j, w in enumerate(book) if w % 8 == op]
    inlet = 3 + chart[home][1].index(sender)
    dates = []
    for i, w in enumerate(book):
        if w % 8 == inlet and w & bit:
            j = bisect_left(marks, i)
            assert all(z % 8 >= 3 for z in book[i : marks[j] + 1])
            dates.append(j + 1)
    return dates


def radar_rate(shot, chart, n):
    a, b = shot["path"]
    A = pilot_dates(shot, chart, a, b, 16)
    B = pilot_dates(shot, chart, b, a, 8)
    if shot["mode"] == "break":
        assert len(A) == 3 and len(B) == 4
        return None
    assert len(A) == len(B) == n
    twice_mid = [x + y for x, y in zip(A, A[1:])]
    assert all(
        2 * (y - x) == v - u
        for (x, y), (u, v) in zip(
            zip(B[1:], B[2:]), zip(twice_mid, twice_mid[1:]), strict=True
        )
    )
    return Fraction(2 * (B[-1] - B[1]), twice_mid[-1] - twice_mid[0])


def read(level, n):
    filename = HERE / f"echo-{level}-{n}.json.gz"
    archive = json.loads(gzip.decompress(filename.read_bytes()))
    chart = {int(h): v for h, v in archive["chart"].items()}
    cases = archive["cases"]
    groups = (
        [("Level 2", "blank", "direct")]
        if level == 2
        else [(guide, f"{guide}/0", f"{guide}/1") for guide in ("ring", "bypass")]
    )
    for guide, empty, occupied in groups:
        pairs = list(
            zip(cases[empty]["pulses"], cases[occupied]["pulses"], strict=True)
        )
        assert len(pairs) == (6 if n == 257 else 1)
        for vacant, funded in pairs:
            assert (vacant["mode"], vacant["path"], vacant["fund"]) == (
                funded["mode"],
                funded["path"],
                funded["fund"],
            )
            rates = [radar_rate(s, chart, n) for s in (vacant, funded)]
            assert rates == ([None, None] if vacant["mode"] == "break" else [1, 1])
            if level == 2:
                # Compare actual post-opening continuations, including all
                # payload bits and every enrolled satellite, on matched drives.
                assert vacant["words"] == funded["words"]
                continue
            y, f, _, _ = cases[empty]["homes"]
            assert (y, f) == (199, 202) and (y, f) == tuple(
                cases[occupied]["homes"][:2]
            )
            first = [first_payee(s, chart, f) for s in (vacant, funded)]
            pair = [bytes.fromhex(s["words"]["201"])[1] % 8 for s in (vacant, funded)]
            # Only the door numbers supply the two decoders. Attenuating or
            # hiding all payload labels therefore preserves these conclusions.
            if guide == "ring":
                assert first == [(1, 201, 1), (2, 197, 2)] and pair == [2, 0]
                assert (
                    len(set(pair)) == len(set(first)) == len(set(zip(pair, first))) == 2
                )
            else:
                assert first == [(1, 201, 1)] * 2 and pair == [2, 2]
        result = "H_b(p), duplicated at F and 201" if guide == "ring" else "0"
        print(
            f"{guide}, N={n}, {len(pairs)} matched protocols: source information {result}; completed radar rates both 1."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for count in (257, 1025):
        for level in (2, 202):
            read(level, count)
