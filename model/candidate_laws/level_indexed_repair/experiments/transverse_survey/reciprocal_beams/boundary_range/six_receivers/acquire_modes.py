"""First-exit and receiver-funded second-pass surveys on the original source banks."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire_beams import (  # noqa: E402
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)

RING = (13, 4, 15, 30, 47, 26)
GATES = (24, 1, 28, 51, 70, 45)
SWITCHES = ((0, 3), (2, 9), (4, 13), (6, 1))


def move(bank, starts, stop=None, *, ring=RING):
    """Release one unit at a time from each named home, stopping at first exit."""
    interior = set(ring) - {stop}
    active = interior | set(starts)
    contacts = {h: tuple(map(int, bank.near[h])) for h in active}
    hands = {h: int(bank.hand[h]) for h in active}
    script = array("i")
    for start, count in starts.items():
        for _ in range(count):
            h = start
            while True:
                script.append(h)
                v = contacts[h][hands[h]]
                hands[h] = (hands[h] + 1) % 3
                if v not in interior:
                    break
                h = v
    pay(bank, script)
    assert all(bank.hand[h] == hand for h, hand in hands.items())


def survey(source, origin, dose, repeat=False, stop=None):
    inside = origin in RING
    funding = {origin: dose if inside else 3 * dose}
    bank = reserve(source, funding)
    begin = checkpoint(bank)
    advance_reserved(bank, funding, limit=0)
    move(bank, funding, stop)
    first = since(bank, begin)
    if not repeat:
        return first
    # Each receiving gate spends exactly the surplus its own first-pass receipts
    # supplied. Every complete turn pays once inward and twice to idle contacts.
    starts = {g: int(bank.stock[g]) - 1 for g in GATES}
    assert sum(starts.values()) == dose and all(n % 3 == 0 for n in starts.values())
    begin = checkpoint(bank)
    move(bank, starts)
    assert all(bank.hand[h] == source.hand[h] for h in RING + GATES)
    assert all(bank.stock[h] == 1 for h in RING)
    assert sum(int(bank.stock[g]) - 1 for g in GATES) == dose // 3
    return [first, since(bank, begin)]


def run():
    result = {}
    for seed in (1501, 1502):
        raw = archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for m in range(16):
            source = settle(cold, grants(m, SWITCHES, "location"))
            assert (
                since(source, checkpoint(cold))
                == raw["modes"]["location"]["runs"][str(m)]["words"]
            )
            for j, h in enumerate(RING):
                assert set(map(int, source.near[h])) == {
                    RING[j - 1],
                    RING[(j + 1) % 6],
                    GATES[j],
                }
            arm = {f"gate/{g}": survey(source, g, 40) for g in GATES}
            for h in (13, 47):
                arm[f"home/{h}"] = survey(source, h, 40)
            if m in (0, 3):
                for h in (13, 47):
                    arm[f"twice/{h}"] = survey(source, h, 2400, repeat=True)
                arm["hold/24"] = survey(source, 24, 40, stop=30)
            result[f"{seed}/{m}"] = arm
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "32 native source prefixes, six terminals, two internal launches, and funded second passes verified."
    )
