"""Compare signed fringes with frozen work-based forecasts."""

from . import apparatus, reader


def check(filled, predictions, rng, *, unwind):
    rows = []
    for item in predictions:
        case = item["case"]
        counts = apparatus.charged(filled, case, item["wave"], item["count"], rng, unwind=unwind)
        a, b = reader.point(counts, case)
        x, y, radius = item["forecast"]
        rows.append(dict(**item, counts=counts, values=[a, b],
                         misses=int(abs(x-a) > radius)+int(abs(y-b) > radius)))
    return rows
