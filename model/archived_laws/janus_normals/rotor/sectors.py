"""Retrospective test of one modular time law for the acute and obtuse records."""

from math import log, sqrt

from . import measure


def sectors():
    for record in measure.records():
        for name, mode, slot, rows in record["rows"]:
            if (mode, slot) != ("once", 1):
                continue
            by_sign = []
            for group in (2, 4):
                keep = [row for row in rows if row[0] == group]
                n, _, (_, y, _), _, _ = measure.estimate(mode, slot, keep)
                # Range length two, simultaneous over eight conditional means.
                by_sign.append((n, y, sqrt(2*log(320)/n)))
            yield name, by_sign


if __name__ == "__main__":
    for panel, scores in sectors():
        print(panel, scores, "lower sum", sum(y-d for _, y, d in scores))
