"""One local residence bit read together with the reunion recipient."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.openwave import split_exit

from . import (
    candidate,
    cosigners,
    echo,
    flight,
    outside,
    rim_field,
    rim_read,
    rim_report,
)

HOME = 13
BITS = Path(__file__).with_name("residence.json")


def local(job):
    """Check a local mark against the opening and all paid arrivals."""
    folder, record, row = job
    name, pair, recipient, _ = row
    assert name == record["law"] and list(rim_read.launch(record)) == pair
    offers = echo.packet(folder, record)
    marked = False
    visited = HOME in pair
    for kind, _, _, who, bits, _, before, after, _ in offers:
        if HOME not in who:
            continue
        i = who.index(HOME)
        marked |= before[i] == 7 and bits[i]
        visited |= kind == "reserve" and before[i] == 6 and after[i] == 7
        if after[i] == 8:
            assert recipient == HOME
    assert marked == visited
    return int(marked)


def upstream():
    """Use the residence intervals, including departure, from the Duet study."""
    a, b, m = split_exit.sample(outside.contacts())
    assert len(a) == 240
    rows = []
    for start, end, clocks in zip(a, b, m, strict=True):
        assert start.sum() == 2 and end.sum() == 1
        rows.append(
            (tuple(np.flatnonzero(start)), int(end.argmax()), int(clocks[HOME] > 0))
        )
    return rows


def trials(panels, bits):
    out = {name: [] for name in flight.LAWS}
    adjacent = (r for k in rim_read.OUTER for r in panels[k]["records"])
    for (name, pair, h, _), bit in zip(adjacent, bits, strict=True):
        assert type(bit) is int and bit in (0, 1)
        out[name].append((tuple(pair), h, bit))
    assert all(len(v) == 3072 for v in out.values())
    out["duet_archive"] = upstream()
    return out


def response(z):
    h, b = rim_field.system(z)
    ids = [outside.PAIRS.index(e) for e in outside.links()]
    keep = [k for k, p in enumerate(outside.PAIRS) if HOME not in p]
    q = np.linalg.solve(h, b)
    zero = np.zeros_like(q)
    zero[keep] = np.linalg.solve(h[np.ix_(keep, keep)], b[keep])
    assert np.min(q - zero) > -1e-13
    return q, zero, ids


def score(trials):
    out = {}
    here = np.r_[HOME, outside.contacts()[HOME]]
    for name, pages in trials.items():
        z = 1 if name == candidate.NAME else exp(-1 / 32)
        q, zero, ids = response(z)
        hit = (q - zero)[ids]
        y = np.array([[bit, bit * int(h in here)] for pair, h, bit in pages])
        x = hit[[outside.links().index(pair) for pair, h, bit in pages]]
        n = len(pages)
        out[name] = dict(
            n=n,
            counts=y.sum(axis=0).tolist(),
            forecast=[float(x.sum() / n), float(x[:, here].sum() / n)],
            radius=sqrt(log(2 * 6 / 0.05) / (2 * n)),
            smallest=float(
                np.linalg.svd(np.column_stack((hit, zero[ids])), compute_uv=False)[-1]
            ),
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--adjacent", type=Path)
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    if args.save and not args.adjacent:
        p.error("--save needs the original adjacent panels")
    panels, _ = rim_report.unpack(gzip.decompress(rim_report.PAGES.read_bytes()))
    if args.adjacent:
        with ProcessPoolExecutor(max_workers=5) as pool:
            labels = (
                flight.encode(
                    list(
                        pool.map(
                            local, cosigners.jobs(args.adjacent, panels), chunksize=12
                        )
                    )
                )
                + b"\n"
            )
        if args.save:
            with args.save.open("xb") as f:
                f.write(labels)
        else:
            assert labels == BITS.read_bytes()
    else:
        labels = BITS.read_bytes()
    print(sha256(labels).hexdigest())
    print(json.dumps(score(trials(panels, json.loads(labels))), indent=2))
