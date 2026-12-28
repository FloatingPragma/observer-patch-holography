"""Ordinary clearance predictions from records closed before the first joint grant."""

from collections import Counter

from unmounted import CALIBRATE, calibrate, rotations, unique


def programme(outer):
    return [[outer[(i + j) % 5] for j in range(2 + i % 4)] for i in range(24)]


def training(before):
    """Read only exterior journals. Count deliveries into the hidden three."""
    line, outer, ports = (before[k] for k in ("line", "outer", "ports"))
    near = {int(h): site["near"] for h, site in ports.items()}
    middle, = [h for h in outer if h in near[line[1]]]
    words = {int(h): bytes.fromhex(raw) for h, raw in before["words"].items()}
    assert set(words) == set(outer) and not set(words).intersection(line)
    sample, start = [], [0] * len(outer)
    for end in before["cuts"]:
        issued, received = Counter(), Counter()
        for h, lo, hi in zip(outer, start, end, strict=True):
            assert lo <= hi <= len(words[h])
            for w in words[h][lo:hi]:
                op = w & 7
                assert op < 6
                if op < 3:
                    issued[near[h][op]] += 1
                else:
                    received[ports[str(h)]["priority"][op - 3], h] += 1
        sample.append((tuple(issued[h] for h in line), received[line[0], 0],
                       received[line[1], middle]))
        start = end
    assert len(sample) == CALIBRATE and start == [len(words[h]) for h in outer]
    states = rotations(line, near)
    phases = calibrate(line, states, middle, sample, "both")
    return phases, states


def project(before, report, wrong=False):
    """Forecast each continuation using the last reported issues outside the line."""
    line, outer, sink = (before[k] for k in ("line", "outer", "sink"))
    phases, states = training(before)
    answers = []
    for z in sorted(phases):
        orders = dict(zip(line, states[z], strict=True))
        used = Counter()
        history = []
        for batch in programme(outer):
            ticks, back = Counter(), 0
            for home in batch:
                while home != sink:
                    if home not in orders:
                        near, last = report(home)
                        assert len(near) == 3 and last in range(3)
                        k = (last + 1 + int(wrong and home == 0)) % 3
                        orders[home] = near[k:] + near[:k]
                    target = orders[home][used[home] % 3]
                    used[home] += 1
                    back += int(home == line[0] and target == 0)
                    ticks[target] += 1
                    home = target
            history.append([*(ticks[h] for h in line), back])
        answers.append(history)
    return answers


def audit(rows):
    assert set(rows) == {"0", "1", "2", "3", "4", "202"}
    result = {}
    for key, row in rows.items():
        before, reports = row["before"], row["reports"]
        assert not {str(h) for h in before["line"]}.intersection(reports)
        heard = set()

        def last(h):
            heard.add(h)
            return reports[str(h)]

        answers = project(before, last)
        queried = len(heard)
        wrong = project(before, last, wrong=True)
        assert len(heard) == len(reports)
        assert answers == row["sealed"]
        observed = row["observed"]
        assert observed in answers
        agree = [unique(a) for a in zip(*answers, strict=True)]
        result[key] = dict(
            witnesses=queried, phases=len(answers),
            increments=sum(sum(v[:3]) for v in agree),
            returns=sum(v[3] for v in agree),
            controlErrors=min(sum(a != b for a, b in zip(path, observed, strict=True))
                              for path in wrong),
        )
    return result
