"""Two local reports and the delay of a newly affordable payment."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLAGS = (False, True)
CUTS = ("ordinary", "reverse", "vacancies", "last", "level1")
TRIALS = list(product((61191, 61209), FLAGS, range(6), ("on", "mute", "off")))
PRIVATE = list(product(range(61220, 61228), (2, 4, 7), FLAGS))
HASHES = {
    "cuts": "4f37aa9d1b96ae9a5fa1c1306f393b499f5599740922a624ff13a4d6142e13f7",
    "marks": "18d66f611793fa9db474d387acddcf80f008c03c5610b829133498f368bb4582",
    "private": "166c9a6831798fe0090dd9ecc2f245eafac9c70e566504714810e24804dc269a",
}


def divide(total, order):
    """Count doors in a cyclic prefix from the opening hand."""
    if not order or total < 0:
        raise ValueError("A nonempty working cycle and nonnegative budget are required.")
    turns, rest = divmod(total, len(order))
    return {peer: turns + (n < rest) for n, peer in enumerate(order)}


def budget(opening, credits, retired, cycle):
    """Uses no working issues, neighbour's book or settlement flag."""
    return divide(max(0, opening + credits - 1) - retired, cycle)


def forecasts(opening, hand, site):
    """At the incoming receipt, name the debit, its ticket and full turns ahead."""
    near, order, words = site
    credit = debits = 0
    for word in bytes.fromhex(words):
        op = word & 7
        if op < 3:
            assert op == (hand + debits) % 3
            debits += 1
            continue
        credit += 1
        n = opening + credit - 1
        if n == 0:
            continue
        assert n > debits
        destination = near[(hand + n - 1) % 3]
        # Nominal ordinal on this door. Collector doors are not matched.
        ordinal = 1 + (n - 1) // 3
        delay = (n - 1 - debits) // 3
        yield credit, order[op - 3], n, destination, ordinal, delay


def rows(name):
    raw = gzip.decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    cases = {"cuts": CUTS, "marks": TRIALS, "private": PRIVATE}[name]
    for config, (case, digest, body, lengths) in zip(cases, json.loads(raw), strict=True):
        assert config == (case if name == "cuts" else tuple(case))
        assert len(bytes.fromhex(digest)) == 32
        books = {int(h): row[:3] for h, row in body.items()}
        starts = {int(h): row[3:] for h, row in body.items()}
        yield config, books, starts, lengths


def check_cuts(data):
    """Audit the cross-section before and after each group of deliveries."""
    case, sites, starts, checkpoints = data
    words = {h: bytes.fromhex(row[2]) for h, row in sites.items()}
    at = Counter()
    debit, credit, retired = Counter(), Counter(), Counter()
    paid, heard = Counter(), Counter()
    waits = {}
    cycles = {}
    for h, (_, hand) in starts.items():
        near = sites[h][0]
        cycle = [v for v in near[hand:] + near[:hand] if v in sites]
        assert cycle and len(set(cycle)) == len(cycle)
        cycles[h] = cycle

    def audit():
        differences = {}
        excess = flying = 0
        for h, (opening, _) in starts.items():
            claim = budget(opening, credit[h], retired[h], cycles[h])
            stock = opening + credit[h] - debit[h]
            assert stock >= 0
            extra = max(0, stock - 1)
            excess += extra
            gap = 0
            for v, amount in claim.items():
                assert heard[h, v] <= paid[h, v] <= amount
                gap += amount - paid[h, v]
                flying += paid[h, v] - heard[h, v]
                if amount != heard[h, v]:
                    differences[h, v] = amount - heard[h, v]
            assert gap == extra
        assert sum(differences.values()) == excess + flying
        # The remaining length is revealed only for this test of the result.
        assert bool(differences) == any(at[h] < len(words[h]) for h in sites)
        return excess, flying, differences

    initial = audit()
    first = None
    samples = in_flight = 0
    for sizes in checkpoints:
        pending = []
        for h, width in zip(sorted(sites), bytes.fromhex(sizes), strict=True):
            assert width <= 3
            chunk = words[h][at[h]:at[h] + width]
            assert len(chunk) == width
            if not width:
                continue
            if (chunk[0] & 7) >= 3:
                pending.append((h, chunk))
                continue
            near = sites[h][0]
            opening, hand = starts[h]
            assert width == min(3, opening + credit[h] - debit[h] - 1)
            for w in chunk:
                assert (w & 7) == (hand + debit[h]) % 3
                v = near[w & 7]
                debit[h] += 1
                at[h] += 1
                if v not in sites:
                    retired[h] += 1
                else:
                    paid[h, v] += 1
                    waits[h, v, paid[h, v]] = w >> 3
        _, flying, _ = audit()
        assert flying == sum(len(chunk) for _, chunk in pending)
        in_flight += bool(flying)
        for h, chunk in pending:
            for w in chunk:
                op = w & 7
                assert 3 <= op <= 5
                v = sites[h][1][op - 3]
                at[h] += 1
                credit[h] += 1
                heard[v, h] += 1
                assert waits.pop((v, h, heard[v, h])) == w >> 3
        extra, flying, diff = audit()
        assert not flying and not waits
        samples += 1
        if first is None:
            first = (heard.total(), extra, len(diff))
    assert all(at[h] == len(words[h]) for h in sites)
    assert not diff and paid == heard
    if case == "last":
        assert initial == (1, 0, {(33, 20): 1})
        assert not heard and retired == {33: 1}
        # Reserving the burn immediately would forecast no working
        # deliveries, even though 33 can pay. Ignoring the loss leaves
        # the initial credit outstanding even after the only payment.
        assert sites[33][0][starts[33][1]] not in sites
        assert budget(2, 0, 0, cycles[33]) == {20: 1, 24: 0}
        assert budget(2, 0, 1, cycles[33]) == {20: 0, 24: 0}
    return samples, in_flight, initial[0], first, heard.total(), retired.total()


def checks():
    return {data[0]: check_cuts(data) for data in rows("cuts")}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(checks())
