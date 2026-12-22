"""Cross-check measured paths, interval predictions and the all-upper archive."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import arb, ctx
from . import certificate, inversion, paths, reader

BOOK = Path(__file__).resolve().parents[1] / "radar" / "records.json.gz"
PIN = "d6d3fb730e7c8d556a09268a633e49fd5b560f7a0927aa807229afd62873a9e5"
PLACES = 60


def check_table(data):
    raw = paths.probabilities(PLACES)
    model, d, q = inversion.identify(raw, PLACES)
    rates = inversion.spectrum(model, d, q)
    inferred = inversion.solve(model, d, q)
    assert set(inferred) == set(data) == set(reader.senders())
    bands = ("1e-14", "1e-11", "1e-12", "1e-12")
    for a, items in inferred.items():
        for direct, predicted, tol in zip(data[a], items, bands, strict=True):
            assert (direct.nrows(), direct.ncols()) == (
                predicted.nrows(),
                predicted.ncols(),
            )
            for x, y in zip(direct.entries(), predicted.entries(), strict=True):
                assert y.overlaps(x) and abs(x - y) < arb(tol)
    digits = {key: certificate.rounded(val, 13) for key, val in rates.items()}
    for key in ("price", "angle", "admission"):
        assert abs(rates[key] - arb(1) / 16) < arb("1e-13")
    for label, ratio in (
        ("angular_units", rates["angle"] / rates["price"]),
        ("approval_units", rates["admission"] / rates["price"]),
    ):
        assert abs(ratio - 1) < arb("1e-12")
        digits[label] = certificate.rounded(ratio, 11)
    return dict(
        rates=digits,
        smallest=str(
            min(float(x) for table in raw.values() for row in table for x in row)
        ),
        entries=sum(len(row) for v in raw.values() for row in v),
    )


def archive():
    """Previously published control at upper hands everywhere. Work with
    observed nonreserve questions per stay. A return through no selected
    relay contributes zero, including immediate reversals."""
    rows = gzip.decompress(BOOK.read_bytes())
    if sha256(rows).hexdigest() != PIN:
        raise ValueError("Unexpected one-half archive")
    output = []
    flat = []
    for arm in json.loads(rows):
        a = arm["home"]
        if a not in (0, 5, 13, 19) or len(arm["records"]) != 128:
            raise ValueError("Incorrect opening or return count")
        sender, holder, visits, repeat, first = [], [], [], [], []
        g = reader.ground(a)
        opposite = int(np.argmax(np.diag(g)))
        for route, totals, counts in arm["records"]:
            if a in route or len(route) != len(counts) or not route:
                raise ValueError("Incomplete route")
            first.append(route[0])
            repeat.append(int(route[0] == route[-1]))
            sender.append(totals[2])
            holder.append(
                sum(
                    u + v
                    for h, (u, v, *_) in zip(route, counts, strict=True)
                    if h == opposite
                )
            )
            visits.append(route.count(opposite))
        for column in (repeat, visits, sender, holder):
            flat.append(column)
        # For a half launched to i the expected visits to h are 3 G_ih.
        assert (g[first, opposite] == 20).all()
        output.append([a, opposite, sum(repeat), sum(visits), sum(sender), sum(holder)])
    if len(set(r[0] for r in output)) != 4:
        raise ValueError("Missing or repeated stream")
    totals = np.array(flat).reshape(4, 4, 128).transpose(1, 0, 2).reshape(4, -1)
    return dict(
        rows=output,
        means=totals.mean(axis=1).tolist(),
        standard_errors=(
            totals.std(axis=1, ddof=1) / np.sqrt(totals.shape[1])
        ).tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable checks")
    cert, data = certificate.certify()
    with ctx.workprec(420):
        forecast = check_table(data)
    return dict(archive=archive(), forecast=forecast, certificate=cert)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
