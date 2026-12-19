"""Directly mark possible ancestors through the slots in home 1279's copy."""

import json
import numpy as np

from . import read, flat, projection


def advance(lab, markers):
    current = [0] * len(lab)
    ready = list(range(len(lab)))
    while ready:
        a = ready.pop()
        i = current[a]
        if i == 3:
            continue
        b = lab[a][i]
        j = current[b]
        if j < 3 and lab[b][j] == a:
            markers[a] = markers[b] = markers[a] | markers[b]
            current[a] += 1
            current[b] += 1
            ready.extend((a, b))
    if min(current) != 3:
        raise ValueError("broken contact list")


def compare(lab, start, targets, tag, through):
    """Follow potential access directly. These are ancestry flags in a reader."""
    T, n, _ = lab.shape
    answers = np.full((n, len(targets)), T + 1, dtype="i4")
    markers = [1 << i for i in range(n)]
    full = (1 << n) - 1
    seen = [0] * len(targets)
    for t in range(start, through + 1):
        if t > start:
            advance(lab[t - 1].tolist(), markers)
        for j, target in enumerate(targets):
            received = markers[target] & full
            if tag == "out":
                flags = received & ~seen[j]
                while flags:
                    bit = flags & -flags
                    answers[bit.bit_length() - 1, j] = t
                    flags ^= bit
            else:
                sent = received if tag == "reply" else seen[j]
                markers[target] |= sent << ((j + 1) * n)
            seen[j] = received
        if tag != "out":
            for h, word in enumerate(markers):
                for j in range(len(targets)):
                    if answers[h, j] > t and word >> ((j + 1) * n + h) & 1:
                        answers[h, j] = t
    return answers


def run():
    base, ex, flatcases = [
        json.loads((read.HERE / name).read_bytes())
        for name in ("results.json", "flat.json", "projection.json")
    ]
    info, tape, _, seals = read.run.receive(read.KEY, 1279, read.ROOT)
    if seals != base["seals"]:
        raise ValueError("wrong source")
    lab = tape["lab"]
    sender, local, *_ = read.run.receive(read.KEY, 0, read.ROOT)
    names = np.array(ex["cases"][0]["centers"])
    out, back = read.sweep(*read.order.links(sender, local["lab"]), names)
    primary = {
        style: read.replies(out, back, int(style == "one_later"))
        for style in ("reply", "one_later")
    }
    checks = []
    for case, expected in zip(ex["cases"], flatcases["checks"], strict=True):
        tag, start, targets = case["table"], case["label"], case["centers"]
        homes = np.setdiff1d(np.arange(lab.shape[1]), targets)
        end = min(len(lab), start + 48)
        rows = compare(lab, start, targets, tag, end)[homes]
        if np.any(rows > end) or len(rows) != case["rows"]:
            raise ValueError("unresolved endpoint")
        np.testing.assert_array_equal(names, targets)
        np.testing.assert_array_equal(primary[tag][start, homes], rows)
        if (
            flat.splits(rows, homes) != case["witnesses"]
            or projection.table(case, rows, homes) != expected
        ):
            raise ValueError("different groups")
        # Independently compare every candidate pair against the other three.
        available = []
        for pair in read.PAIRS:
            complement = sorted(set(range(5)) - set(pair))
            gap = rows[:, complement].min(axis=1) - rows[:, pair].max(axis=1)
            h = int(gap.argmax())
            if gap[h] <= 0:
                raise ValueError("missing comparison")
            available.append(
                dict(
                    pair=list(pair),
                    source=int(homes[h]),
                    readings=rows[h].tolist(),
                    gap=int(gap[h]),
                )
            )
        saved = base["tables"][tag]["witness"]
        if saved["label"] == start and saved["pairs"] != available:
            raise ValueError("different leading pairs")
        checks.append(
            dict(
                table=tag,
                label=start,
                last=int(rows.max()),
                margin=min(x["gap"] for x in available),
            )
        )
    for tag, report in base["tables"].items():
        check = report["reversal"]
        for t, x in zip(check["labels"], check["readings"], strict=True):
            measured = compare(lab, t, check["targets"], tag, max(x))[check["source"]]
            np.testing.assert_array_equal(measured, x)
    return checks


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
