"""One grant, cyclic service, known opening doors. Decode without tracing the path."""

from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE / "continuing.py"))
ZERO = (0,) * 6


def observations(frame, ring, rim, roster):
    """Clock phases, contact parities, outward receipts and paid returns."""
    phase, cross, outward, inward = [], [], [], []
    for i, (u, w) in enumerate(zip(ring, rim, strict=True)):
        doors, slots = roster[str(u)]
        v = ring[(i + 1) % 6]
        book = bytes.fromhex(frame.get(str(u), ""))
        phase.append(sum(b >= 3 for b in book) % 3)
        cross.append((book.count(doors.index(v)) + book.count(3 + slots.index(v))) % 2)
        doors, slots = roster[str(w)]
        catcher = bytes.fromhex(frame.get(str(w), ""))
        outward.append(catcher.count(3 + slots.index(u)))
        inward.append(catcher.count(doors.index(u)))
    assert sum(outward) - sum(inward) == 1
    return tuple(phase), tuple(cross), tuple(outward), tuple(inward)


def negative(outward, inward, edge2, edge5):
    """Only boundary tickets. The second half of the ring has the negative gain."""
    return (sum(outward[3:]) + sum(inward[3:]) + edge2 + edge5) % 2


def payment(row, hand, n, v):
    return n // 3 + int((row.index(v) - hand) % 3 < n % 3)


def decode(doors, start, phase, edges, outward, inward):
    """Local lift of each phase, then three disjoint comparisons on the ring."""
    lower = []
    for i, sent in enumerate(outward):
        d = (doors[i].index(i + 6) - start[i]) % 3
        # The e-th outward payment occurred at 3(e-1)+d+1.
        lower.append(max(0, 3 * sent + d - 2))
    ticks = []
    for i in range(6):
        base = inward[i] + sum(
            payment(doors[j], start[j], lower[j], i) for j in ((i-1) % 6, (i+1) % 6)
        )
        ticks.append(base + (phase[i] - base) % 3)

    def pay(i, j, s):
        return payment(doors[i], start[i], ticks[i] + int(i == s), j)

    candidates = []
    for s in range(6):
        if any(pay(i, i + 6, s) != outward[i] for i in range(6)):
            continue
        if any(ticks[i] != inward[i] + pay((i-1) % 6, i, s) + pay((i+1) % 6, i, s)
               for i in range(6)):
            continue
        if any((pay(i, (i+1) % 6, s) + pay((i+1) % 6, i, s)) % 2 != bit
               for i, bit in edges.items()):
            continue
        candidates.append(s)
    assert len(candidates) == 1
    source, = candidates
    after = tuple((start[i] + ticks[i] + int(i == source)) % 3 for i in range(6))
    return source, tuple(ticks), after


def chart(ring, rim, roster):
    return [[(ring + rim).index(u) for u in roster[str(v)][0]] for v in ring]


def assay(hand, doors, readings):
    phase, cross, out, back = readings
    sign = negative(out, back, cross[2], cross[5])
    answers = [
        decode(doors, hand, phase, {i: cross[i] for i in triple}, out, back)
        for triple in ((0, 2, 4), (1, 3, 5))
    ]
    assert answers[0] == answers[1] and sign == answers[0][0] // 3
    return answers[0]


def verify(data, hand):
    ring, rim, roster = data["ring"], data["rim"], data["roster"]
    doors = chart(ring, rim, roster)
    result = []
    for frame in data["frames"][48:]:
        source, ticks, hand = assay(hand, doors, observations(frame, ring, rim, roster))
        result.append((source, ticks))
    return result


def census():
    """Find necessary contacts among the native Level 1 shots on vacant catchers."""
    levels = HERE.parent / "levels"
    small = C["load"](levels / "books.json.gz")
    lab = runpy.run_path(str(levels / "read.py"))
    _, _, _, shifts, _ = lab["mounting"]()
    ring, rim, roster = small["ring"], small["rim"], small["charts"]
    doors = chart(ring, rim, roster)
    missing_sign, missing_source = set(), set()
    for j, opening in enumerate(lab["OPENINGS"]):
        hand = tuple((u + v) % 3 for u, v in zip(opening, shifts, strict=True))
        alternatives = []
        for s in range(6):
            frame = dict(zip(map(str, ring + rim), small["cases"][str(s)][j], strict=True))
            readings = observations(frame, ring, rim, roster)
            source, ticks, _ = assay(hand, doors, readings)
            exact = tuple(sum(w >= 3 for w in bytes.fromhex(frame[str(u)])) for u in ring)
            assert source == s and ticks == exact
            alternatives.append((tuple(frame[str(v)] for v in rim), exact, readings[1]))
        for i, j2 in combinations(range(6), 2):
            words, counts, bits = alternatives[i]
            w, x, b = alternatives[j2]
            if words != w:
                continue
            diff = tuple(k for k in range(6) if bits[k] != b[k])
            if i // 3 != j2 // 3 and len(diff) == 1:
                missing_sign.add(diff[0])
            if counts == x:
                missing_source.add(diff)
    assert missing_sign == {2, 5}
    assert missing_source == {tuple(sorted((i, (i + 1) % 6))) for i in range(6)}
    return len(lab["OPENINGS"]) * 6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Both alternating panels and the two boundary bits verified on", census(), "shots.")
