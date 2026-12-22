"""Count the actual exterior records left compatible with an observer's clock answer."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import log, fsum
import json
import numpy as np

from . import forecast as f, packet, read, settle as s


def census(rows, total=256):
    """Each row is a distinct exterior setting, its arm class and the inside report."""
    counts = defaultdict(Counter)
    for sign, inside in rows:
        counts[inside][sign] += 1
    if total < 2 or any(
        sum(c[k] for c in counts.values()) * 2 != total for k in (-1, 1)
    ):
        raise ValueError("incomplete reference")
    ratio = Fraction(1)
    bins = []
    entropy = []
    openness = []
    derivatives = []
    for label, c in sorted(counts.items()):
        n = c[1] + c[-1]
        diff = c[1] - c[-1]
        bins.append([label, n, diff])
        p = n / total
        entropy.append(-p * log(p))
        openness.append(p * log(n))
        derivatives.append(-diff * (1 + log(p)) / total)
        ratio *= Fraction(n) ** diff
    ds = (log(ratio.denominator) - log(ratio.numerator)) / total
    k = fsum(openness)
    h = fsum(entropy)
    if abs(h + k - log(total)) > 1e-12 or abs(ds - fsum(derivatives)) > 1e-12:
        raise ArithmeticError("bad balance")
    return dict(
        cells=len(bins),
        bins=bins,
        S=h,
        K=k,
        dS=ds,
        dK=-ds,
        numerator=ratio.numerator,
        denominator=ratio.denominator,
    )


def record_keys(before, reply):
    """Reconstruct the 8 exterior bits from the delivered contacts and offers."""
    gains = read.flow(before)
    arm = ""
    for cut in f.PATTERN:
        value = gains @ cut
        if abs(value) != 5:
            raise ValueError("wrong cap transfers")
        arm += "p" if value > 0 else "m"
    word = 0
    for j, h in enumerate(s.HOMES):
        ids = np.flatnonzero((f.PAIRS == h).any(1))
        for i, e in enumerate(ids):
            value = reply["lo"][e] - reply["hi"][e]
            if not value:
                raise ValueError("bad offer")
            word += int(value > 0) << (3 * j + i)
    return arm, word


def section(name):
    before = packet.read(name)
    reply = packet.read(name, True)
    meta = json.loads((packet.VIEW / name / "manifest.json").read_bytes())
    arms = s.book(name)
    groups = defaultdict(dict)
    unordered = {}
    for key, row in before.items():
        seed, q, tag, word = arms[key]
        arm, bits = record_keys(row, reply[key])
        if (arm, bits) != (tag, word):
            raise ValueError("wrong settings")
        dest, _ = read.departure(row, reply[key], f.directions(row))
        group = groups[(seed, q)]
        if (arm, bits) in group:
            raise ValueError("repeated exterior report")
        # The actual openings may differ across arms, never across assigned ranks
        # at the same setting, except for the order within a pair.
        pairs = np.sort(np.stack((reply[key]["lo"], reply[key]["hi"])), axis=0)
        ref = unordered.setdefault((seed, q, arm), pairs)
        np.testing.assert_array_equal(pairs, ref)
        case = meta["cases"][key]
        labels = tuple(item["seal"] for item in case["seals"])
        offsets = tuple(int(t - case["writes"]) for t in labels)
        group[arm, bits] = (1 if arm in ("pm", "mp") else -1, dest, labels, offsets)
    out = {}
    for (seed, q), group in groups.items():
        if len(group) != 256:
            raise ValueError("missing completions")
        offsets = {r[-1] for r in group.values()}
        if len(offsets) != 1:
            raise ValueError("changing seal overhead")
        clocks = []
        for j in range(4):
            numbers = [(sign, labels[j]) for sign, _, labels, _ in group.values()]
            clock = census(numbers)
            clock["mean"] = sum(t for _, t in numbers) / 256
            clock["dMean"] = sum(sign * t for sign, t in numbers) / 256
            clocks.append(clock)
        if any(
            k["dS"] != clocks[0]["dS"] or k["dMean"] != clocks[0]["dMean"]
            for k in clocks
        ):
            raise ValueError("different clock partitions")
        dest = census([(sign, d) for sign, d, _, _ in group.values()])
        if dest["numerator"] != dest["denominator"]:
            raise ArithmeticError("nonproduct slope")
        joint = census([(sign, int(d == s.INSIDE)) for sign, d, _, _ in group.values()])
        out[f"{seed}_{q}"] = dict(
            clock=clocks[0],
            offsets=list(offsets.pop()),
            destinations=dest,
            coincidence=joint,
        )
    return out


def report():
    sets = ("all", "reverse")
    manifests = {x: s.digest(packet.VIEW / x / "manifest.json") for x in sets}
    panels = {k: v for x in sets for k, v in section(x).items()}
    if len(panels) != 4:
        raise ValueError("different opening comparison")
    return dict(
        plan=s.digest(s.HERE / "STOCK_PLAN.md"), manifests=manifests, panels=panels
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
