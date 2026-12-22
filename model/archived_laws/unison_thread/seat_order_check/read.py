"""Predict the varying longitudinal response from appointments and one sign."""

import json
import numpy as np
from scipy.sparse import csr_matrix

from ..seat_flux import order, read as field
from . import packet

RECEIPTS = "fc93adc75b1cb6a307c387672392c11c4f2ecbe640cef9252db6ba9f8dfdb3d9"


def deliveries():
    if packet.run.booking.digest(packet.BOOK) != RECEIPTS:
        raise ValueError("changed receipts")
    meta = json.loads(packet.BOOK.read_bytes())
    cases = meta.pop("cases")
    if list(cases) != packet.KEYS or meta != dict(
        packet.identity(), numpy="2.3.5", file=packet.run.booking.digest(packet.DATA)
    ):
        raise ValueError("wrong panel or archive")
    with np.load(packet.DATA, allow_pickle=False) as file:
        for key, item in cases.items():
            data = {
                k: file[key + "_" + k]
                for k in ("words", "opening", "divergence", "edges", "ranks", "lab")
            }
            if (
                len(data["words"]) != item["writes"]
                or data["lab"].shape != data["words"].shape
            ):
                raise ValueError("wrong number of active contacts")
            yield key, data


def first_close(words):
    """Preparation certificate. Stop the search at the first eligible count."""
    for t, row in enumerate(words[:-1], 1):
        load = row[:, -1] // 3 % 3
        if np.count_nonzero(load == 0) == np.count_nonzero(load == 2) == 1:
            return t
    return None


def orders(ranks, labels):
    """No positions, measurements, contact words or sign supplied."""
    both = []
    request = None
    for i, row in enumerate(labels):
        options = order.covers(len(ranks), order.hits(ranks, row))
        if len(options) == 1 and request is None:
            ((a, b),) = options
            request = (i, a, b)
        both.append(options | {(b, a) for a, b in options})
    forward, full = order.filter_paths(both, labels, local=None)
    return dict(inversions=both, forward=forward, orders=full), request


def orient(candidates, labels, request, sign):
    rows = candidates.copy()
    if request is not None:
        i, a, b = request
        if not (a < b and sign in (-1, 1) and rows[i] == {(a, b), (b, a)}):
            raise ValueError("invalid anchor")
        rows[i] = {(a, b) if sign == 1 else (b, a)}
    elif sign is not None:
        raise ValueError("unexpected bit")
    return order.filter_paths(rows, labels, local=None)


def predict(rows, edges):
    """Use all and only forced signed pairs, before opening the field reports."""
    mask = np.array([len(row) == 1 for row in rows])
    if mask.sum() < 2:
        return mask, None
    pairs = np.array([next(iter(row)) for row in rows if len(row) == 1])
    if np.all(pairs == pairs[0]):
        return mask, None
    lap, g = field.network(edges, 80)
    x = field.center(g[pairs[:, 0]] - g[pairs[:, 1]])
    return mask, (csr_matrix(lap), x)


def score(prediction, divergence):
    mask, model = prediction
    if model is None:
        return None
    lap, x = model
    y = field.center(divergence[mask])
    unit = field.fit(y, x, lap)
    reverse = field.fit(y, -x, lap)
    return dict(
        gain=unit["gain"],
        se=unit["se"],
        z=unit["z"],
        reverse_z=reverse["z"],
        unit_log_vs_zero=(unit["gain"] - 0.5) / unit["se"] ** 2,
    )


def verify(stages, truth):
    """Score only after reconstruction and field prediction."""
    for i, row in enumerate(truth):
        loads = row[:, -1] // 3 % 3
        (p,) = np.flatnonzero(loads == 2).tolist()
        (m,) = np.flatnonzero(loads == 0).tolist()
        for name, rows in stages.items():
            if (p, m) not in rows[i]:
                raise ValueError("excluded recorded pair")
            if name in ("inversions", "forward", "orders") and (m, p) not in rows[i]:
                raise ValueError("orientation leaked before bit")


def case(data):
    words = data["words"]
    start = first_close(words)
    result = dict(writes=len(words), first=start, eligible=start is not None)
    if start is None:
        return result
    labels = data["lab"][start:]
    stages, request = orders(data["ranks"], labels)
    bit = anchor = None
    if request is not None:
        i, a, _ = request
        bit = int(words[start + i - 1, a, -1]) // 3 % 3 - 1
        anchor = dict(close=start + i, home=a, sign=bit)
    fwd, full = orient(stages["inversions"], labels, request, bit)
    stages.update(bit_forward=fwd, bit_full=full)
    prediction = predict(full, data["edges"])
    fit = score(prediction, data["divergence"][start:])
    verify(stages, words[start - 1 : -1])
    return dict(
        **result,
        n=len(labels),
        anchor=anchor,
        stages={name: order.summarize(rows) for name, rows in stages.items()},
        forced=int(prediction[0].sum()),
        ambiguous=int((~prediction[0]).sum()),
        verified=len(labels),
        response=fit,
    )


def report():
    return {key: case(data) for key, data in deliveries()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
