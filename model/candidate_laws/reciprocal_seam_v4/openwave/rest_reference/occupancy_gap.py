"""Predict the one-lower spatial and temporal scales from two-lower charge records."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

from flint import arb, ctx

from . import electric_gap as eg

OUT = Path(__file__).with_suffix(".json")
PINS = {
    "records.json": "f548ad70c73697b9301b34ed489dbd8e940767ec7bd77ba7772d073bed5a7770",
    "results.json": "6ed1780043ae57ea5cc714e977d15121199fdd70a19b7069d31ff369cc31c97a",
}


def extract(folder):
    raw, fits = [(folder / name).read_bytes() for name in PINS]
    assert [sha256(b).hexdigest() for b in (raw, fits)] == list(PINS.values())
    data = json.loads(raw)
    for row, fit in zip(data["rows"], json.loads(fits)["details"], strict=True):
        assert all(row[k] == fit[k] for k in ("f", "receiver", "kind"))
        row["prices"] = fit["prices"]
    return data


def predict(row, n, eps):
    lo, hi = row["prices"]
    r = eg.box(lo[0], hi[0]) / (arb.pi() / 2)
    p = arb(row["hits"][0] / n, eps)
    return r, dict(
        kappa=eg.endpoints(2 * abs(r).asinh()),
        half_gap=eg.endpoints(2 * (p.sqrt() * abs(r)).asin()),
    )


def report(data):
    spatial = json.loads(eg.sg.OUT.read_bytes())
    assert data["manifest_sha256"] == spatial["manifest"] == eg.sg.PIN
    n = data["copies"]
    eps = sqrt(log(2 * 192 / 0.01) / (2 * n)) + 1e-12
    result = []
    with ctx.workprec(160):
        for receiver in sorted({q["receiver"] for q in data["rows"]}):
            for kind in ("native", "screened"):
                rows, checks = [], []
                for row in data["rows"]:
                    if row["receiver"] != receiver or row["kind"] != kind:
                        continue
                    f = row["f"]
                    r, pred = predict(row, n, eps)
                    key = f"uniform_{f}"
                    bounds = spatial["profiles"][key]["bounds"]
                    x = (1 - eg.box(*bounds["intercept"])) / (
                        2 * eg.box(*bounds["transfer"])
                    )
                    rows.append((r, x))
                    checks.append(
                        dict(
                            f=f,
                            **pred,
                            matches=all(eg.covers(pred[k], bounds[k]) for k in pred),
                        )
                    )
                assert [q["f"] for q in checks] == [-3, -2, -1, 0]
                (_, x), (u, y), (v, z), _ = rows
                assert x > z and u < 0 < v
                calibrated = max(y.upper(), z.upper()) - (-u * v).lower()
                free = eg.opposite_bound(rows)[1]
                limits = [
                    eg.endpoints((a / z.lower()).sqrt())[1]
                    for a in (calibrated, arb(free))
                ]
                result.append(
                    dict(
                        receiver=receiver,
                        kind=kind,
                        forecasts=checks,
                        maximum_fraction=limits,
                    )
                )
    return dict(pins=PINS, input=data, allowance=eps, results=result)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--packet", type=Path)
    folder = parser.parse_args().packet
    data = extract(folder) if folder else json.loads(OUT.read_bytes())["input"]
    OUT.write_text(json.dumps(report(data), indent=2, allow_nan=False) + "\n")
