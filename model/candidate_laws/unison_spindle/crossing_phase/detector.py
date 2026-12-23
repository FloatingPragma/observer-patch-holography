"""Check the alternative timing against the fresh detector, counting each read once."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from . import pairs, records, delay
from .generate import KEYS


def deliveries(root, orientation, projection, data):
    manifest = (root / "manifest.json").read_bytes()
    ledger = json.loads(manifest)
    if list(ledger) != KEYS:
        raise ValueError("incomplete detector manifest")
    first = 0
    reads = []
    for key, info, tape, s, _ in records.matched(orientation, projection):
        receipt, (other, control, marks) = records.panel.receive(root, key)
        if receipt != ledger[key] or info != other or tape.keys() != control.keys():
            raise ValueError("different receipts or ordinary records")
        for field in tape:
            np.testing.assert_array_equal(tape[field], control[field], strict=True)
        np.testing.assert_array_equal(s != 0, marks != 0)
        end = np.searchsorted(data["booking"], key, side="right")
        keep = slice(first, end)
        if end <= first or not (data["booking"][keep] == key).all():
            raise ValueError("wrong booking order")
        ix = (data["write"][keep] - 1, data["end"][keep])
        if not (marks[ix] != 0).all():
            raise ValueError("absent detector sign")
        reads.append(marks[ix] > 0)
        first = end
    if first != len(data["terms"]):
        raise ValueError("leftover bookings")
    return sha256(manifest).hexdigest(), np.concatenate(reads)


def bet(y, forecast, centre, radius):
    # Clip only the betting target to stay finite. The tested interval
    # retains both endpoints and the full numerical margin.
    p = forecast.clip(1e-12, 1 - 1e-12)
    q = np.clip(p, centre - radius, centre + radius)
    if not ((q > 0) & (q < 1)).all():
        raise ValueError("invalid test probability")
    return float(np.where(y, np.log(p) - np.log(q), np.log1p(-p) - np.log1p(-q)).sum())


def predict(data, eps):
    ids = pairs.reciprocal(data)
    blocks = []
    for start in range(0, len(ids), 4096):
        part = ids[start : start + 4096]
        terms = data["terms"][part]
        parity = data["end"][part] % 2
        xy, keep, _ = pairs.solve(terms, parity, eps)
        if not keep.any():
            continue
        _, radius, size = pairs.certify(terms[keep], xy[keep], eps)
        second = terms[keep].copy()
        second[:, :, -1] *= np.where(parity[keep], 1j, -1j)
        first = abs(second @ pairs.ORDINARY) ** 2
        gap, _ = pairs.value(second, xy[keep])
        pad = np.repeat(4 * size * radius + eps, 2)
        blocks.append((part[keep].ravel(), first.ravel(), (first + gap).ravel(), pad))
    if not blocks:
        raise ValueError("no certified pair")
    return tuple(np.concatenate(seq) for seq in zip(*blocks, strict=True))


def score(data, eps, observed):
    ix, nominal, other, pad = predict(data, eps)
    if len(np.unique(ix)) != len(ix):
        raise ValueError("repeated sign")
    y = observed[ix]
    return dict(
        pairs=len(ix) // 2,
        signs=len(ix),
        plus=int(y.sum()),
        ordinary=float(nominal.sum()),
        alternate=float(other.sum()),
        against_box=bet(y, nominal, other, pad),
        against_opening=bet(y, other, nominal, eps),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("panel", "results", "orientation", "projection", "detector"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    saved = json.loads(opt.results.read_bytes())
    with np.load(opt.panel, allow_pickle=False) as archive:
        data = dict(archive)
    digest, signs = deliveries(opt.detector, opt.orientation, opt.projection, data)
    result = score(data, saved["tolerance"], signs)
    result["minimum"] = delay.score(data, saved["tolerance"], signs)
    if result["pairs"] != saved["reciprocal"]["certified"]:
        raise ValueError("different pair selection")
    print(
        json.dumps(
            dict(manifest=digest, bookings=len(KEYS), **result),
            indent=2,
            allow_nan=False,
        )
    )
