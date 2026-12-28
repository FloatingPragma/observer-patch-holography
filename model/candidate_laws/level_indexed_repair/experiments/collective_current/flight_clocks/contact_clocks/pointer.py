"""Transfer the supplied modular dial using one order bit, without the later wire ranks."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from . import compare, panels, score
    from .....three_phase import bright
else:
    sys.path[:0] = [str(HERE), str(HERE.parents[3])]
    import compare
    import panels
    import score
    from three_phase import bright


def order(source, x, y):
    ready = False
    for issue, block in groupby(panels.events(source), key=lambda e: e[0]):
        if not issue:
            ready = True
        elif ready:
            receivers = [h for _, h in block][:3]
            if x in receivers and y in receivers:
                yield int(receivers.index(x) < receivers.index(y))


def ranks(row, credits):
    # The sender is the listener's only external supplier in these panels.
    serial = credit = 0
    chosen = set(credits)
    for issue, h in row:
        if not issue:
            credit += 1
            if h is None:
                serial += 1
                if credit in chosen:
                    yield serial


def transfer(first, second, bits, earlier, calls):
    x, a, pulses = first
    y, b, anchors = second
    i = list(ranks(a[x], pulses))
    j, _ = ranks(b[y], anchors)
    assert len(bits) == len(i) == len(pulses)
    if calls is None:
        return [None] * (len(i) - 2)
    result = []
    for wire, bit, row in zip(i[2:], bits[2:], calls, strict=True):
        if not score.complete(row):
            result.append(None)
            continue
        paid = sum(n + (hit and prior) for (n, hit), prior in zip(row, earlier, strict=True))
        fixed = paid + j + wire - i[0]
        result.append((fixed + bit - bits[0], fixed))
    return result


def estimate(sites, panel):
    sender, left, right = panel
    data = panels.disclose(sites, panel)
    if isinstance(data, int):
        return []
    for listener, group, _ in data:
        assert set(sites[listener]["near"]) - group.keys() == {sender}
    bits = list(order(sites[sender], left, right))
    priority = sites[right]["priority"]
    earlier = [priority.index(h) < priority.index(sender)
               for h in sorted(set(priority) - {sender})]
    calls = compare.prepare(*data)()
    return transfer(*data, bits, earlier, calls)


def series(new):
    return [
        [estimate(sites, p) for p in panels.panels({h: s["near"] for h, s in sites.items()})]
        for sites in panels.archive(new)
    ]


def dial(j):
    sector, = [i for i in range(3) if bright(0, j, 1, i)]
    return j // 3, sector


def grade(forecast, new):
    stats = Counter()
    for sites, batch in zip(panels.archive(new), forecast, strict=True):
        roles = panels.panels({h: s["near"] for h, s in sites.items()})
        for panel, calls in zip(roles, batch, strict=True):
            sender, _, right = panel
            readings = score.receipts(sites[right], sender)
            pairs = [(u, readings[j - 1][0]) for (u, _, j), _ in score.reveal(sites, panel)]
            if len(pairs) <= 2:
                stats["short"] += 1
                assert not calls
                continue
            (x, y), (a, b) = pairs[:2]
            for (credit, truth), guess in zip(pairs[2:], calls, strict=True):
                stats["tests"] += 1
                if guess is None:
                    continue
                stats["called"] += 1
                u, v = dial(truth)
                predicted, fixed = guess
                stats["sector_errors"] += int(predicted % 3 != v)
                stats["winding_errors"] += int(predicted // 3 != u)
                stats["fixed_bit_errors"] += int(fixed != truth)
                stats["affine_errors"] += int((b - y) * (credit - x) != (a - x) * (truth - y))
    return stats


def check_digest(raw):
    score.frozen("pointer-books.json.gz", "0d30c415a895cdcbebc144c88bbce2b35f26cd7410e8897871ccd6754b62d634")
    saved = score.frozen("pointer.json.gz", "ee6bcbf93ff581fb6c8f3b5ceca3562dd7bc66c4c05e6f814be7a7498d56089e")
    assert panels.encode(saved) == raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", action="store_true")
    args = parser.parse_args()
    file = HERE / "pointer.json.gz"
    raw = panels.encode(series(True))
    if args.freeze:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
        print("Uncompressed SHA256", sha256(raw).hexdigest())
    else:
        check_digest(raw)
        print("New", grade(json.loads(raw), True))
        print("Earlier", grade(series(False), False))
