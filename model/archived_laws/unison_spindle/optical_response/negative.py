"""Test magnetic convexity using face pairs chosen without the tested meter errors."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtri

from ...chime import ports
from ...unison_loom import connection, reader
from ..reunion_stock import read as source
from ..seal_survey import larger

HERE = Path(__file__).parent
BOOK = "60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee"
WINDOWS = (24, 48, 80, 128)
RANKS = (2, 10, 20)
VAR = 97 / 300
# Three weighted comparisons for each window, three lag-only control sizes.
TESTS = 12 * (3 * len(WINDOWS) + len(RANKS))
LIMIT = -float(ndtri(0.01 / (2 * TESTS)))


def meter(report):
    return report[:, :, 0] * (2 / 15) + report[:, :, 2] * (3 / 10)


def predict(info, first_difference, gain):
    """Calculate weights solely from the public settings and transfers."""
    layout = reader.layout(info)
    model = connection.Mesh(info)
    np.testing.assert_array_equal(layout.pair, model.ends)
    z = np.sqrt(1 / 3) / 2 * first_difference
    a = np.expm1(1j * z)[:, None, None]
    links = np.eye(5) + a * ports.P[layout.port] + a.conj() * ports.Q[layout.port]
    electric = np.zeros_like(links)
    reports = []
    for g in gain:
        loops, gradient = model.evaluate(links)
        reports.append(connection.channels(loops))
        links, electric = model.step(links, electric, g, gradient)
    return meter(np.array(reports))


def inputs(info, tape):
    """Only role of the transaction log in prediction is the signed gain."""
    layout = reader.layout(info)
    book = source.words(info, layout)[: max(WINDOWS)]
    gain = book[:, :, 2] - book[:, :, 0]
    setup = {k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")}
    return setup, tape["lo"][0] - tape["hi"][0], gain


def hexagons(faces):
    """Relabel hexagons consecutively and keep every neighbouring pair once."""
    m = np.bincount(np.ravel(faces))
    use = m == 6
    assert (m == 5).sum() == 12 and np.all(use | (m == 5))
    order = use.cumsum() - 1
    edges = np.array(
        sorted(set(tuple(sorted((f[i], f[i - 1]))) for f in faces for i in range(3)))
    )
    return use, order[edges[use[edges].all(1)]]


def weights(pred, edges):
    """Accumulate edge weights onto faces before computing the uncertainty."""
    index = np.argsort(pred, axis=1, kind="stable").reshape(len(pred), -1, 2)
    sorted_values = np.take_along_axis(pred[:, :, None], index, axis=1)
    w = np.maximum(0, -sorted_values.mean(2))
    pairs = np.empty_like(pred)
    np.put_along_axis(pairs, index.reshape(pred.shape), np.repeat(w, 2, axis=1), axis=1)
    e = np.maximum(0, -pred[:, edges].mean(2))
    neighbours = np.array(
        [
            np.bincount(edges.ravel(), np.repeat(a, 2), minlength=pred.shape[1])
            for a in e
        ]
    )
    return dict(
        sorted=(pairs, w > 0),
        adjacent=(neighbours, e > 0),
        uniform=(np.ones_like(pred), None),
    )


def score(y, w, forecast=None):
    if not w.sum():
        return None
    mean = float((w * y).sum() / w.sum())
    se = float(np.sqrt(VAR * (w * w).sum()) / w.sum())
    row = dict(
        observed=mean, se=se, z=mean / se, low=mean - LIMIT * se, high=mean + LIMIT * se
    )
    if forecast is not None:
        row["predicted"] = float((w * forecast).sum() / w.sum())
    return row


def survey(info, tape):
    use, edges = hexagons(info["faces"])
    pred = predict(*inputs(info, tape))[:, use]
    chosen = weights(pred, edges)
    # The real trace readings enter for the first time here.
    obs = meter(tape["rate"])[:, use]
    windows = {}
    for n in WINDOWS:
        group = {}
        for name, (w, selected) in chosen.items():
            item = score(obs[:n], w[:n], pred[:n])
            if selected is not None and item is not None:
                item["pairs"] = int(selected[:n].sum())
            group[name] = item
        windows[str(n)] = group
    order = np.argsort(obs[0:-1:2], axis=1, kind="stable")
    lag = {}
    for k in RANKS:
        chosen = np.take_along_axis(obs[1::2], order[:, :k], axis=1)
        lag[str(k)] = score(chosen, np.ones_like(chosen))
    return dict(writes=len(obs), hexagons=int(use.sum()), windows=windows, lag=lag)


def sample():
    root = source.records.generate.HERE
    book = (root / "spindle.json").read_bytes()
    assert sha256(book).hexdigest() == BOOK
    for key, row in json.loads(book).items():
        yield ("sample", key, root / "sample" / "spindle", row)


def run(large):
    items = {}
    for job in list(sample()) + [("L3", key, large, None) for key in larger.KEYS]:
        _, info, tape = source.extract(job)
        data = survey(info, tape)
        items[job[1]] = data
        print(job[1], data["writes"], data["windows"]["48"]["sorted"], flush=True)
    assert len(items) == 12
    return dict(
        l2=BOOK,
        l3=larger.PINS["spindle/manifest.json"],
        tests=TESTS,
        limit=LIMIT,
        cases=items,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("large", type=Path)
    data = run(parser.parse_args().large)
    (HERE / "negative.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
