"""Change only opening draws. Settle Spindle in full on each input."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from scipy.special import ndtr, ndtri

from ...unison import observer, versions
from .. import law, trial_booking as booking
from . import records as rec

KERNEL_FILE = "docs/arc/kernel/sphere.js"
KERNEL_HASH = "58d981a28455cb991acc2d999dd9b5616986d671506c8997127ec7b98f4688a2"


class Openings:
    """Two optional swaps or single Gaussian quantile shifts. No detector results enter."""

    def __init__(self, rng, where, lower_only):
        self.rng = rng
        self.where = where
        self.lower_only = lower_only
        self.write = 0

    def __getattr__(self, item):
        return getattr(self.rng, item)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == (2, 480):
            self.write += 1
            if self.write in self.where:
                e = self.where[self.write]
                if self.lower_only:
                    x[0, e] = ndtri((ndtr(x[0, e]) + 0.5) % 1.0)
                else:
                    x[:, e] = x[::-1, e].copy()
        elif size not in ((162, 4), 480):
            raise ValueError("new random stream shape")
        return x


def settle(seed, flips, collider, lower_only):
    factory = np.random.default_rng
    stream = Openings(factory(seed), flips, lower_only)

    def inputs(tag):
        return stream if tag == seed else factory(tag)

    # Scope the factory to this one simulation in a single-process driver.
    # Hand stream [seed,638] receives the original generator.
    with patch.object(np.random, "default_rng", inputs):
        log, tape, book = law.settle(2, seed, collider)
    if stream.write != log["passes"] or log["schedules_checked"] != 2:
        raise ValueError("incomplete simulation")
    versions.audit(log, tape, book)
    return log, tape, book


def contacts(info, trip):
    """Read only the local before, partner before, after and partner after words."""
    codes = rec.sphere._codes(info).reshape(320, -1, 3).astype(int)

    def word(t, u, v):
        if t > info["passes"]:
            return None
        c = codes[u, t - 1, info["partners"][u].index(v)]
        return [int(c // k % 3) for k in (27, 9, 3, 1)]

    m, n = trip["moves"], trip["depth"]
    start, end = m[0][2], m[n][2]
    return [
        word(m[0][0], start, m[0][3]),
        word(m[n - 1][0], end, m[n - 1][2]),
        word(m[n][0], end, m[n][3]),
        word(m[-1][0], start, m[-1][2]),
    ]


def compare(key, trip, base, collider, output, lower_only=False):
    _, info, tape, signs, _ = base
    m = trip["moves"]
    settings = [a[:2] for a in (m[0], m[trip["depth"]])]
    receivers = list(dict.fromkeys([0, 319, m[0][2], m[trip["depth"]][2]]))
    rows = {}
    for a, b in product((0, 1), repeat=2):
        flags = str(a) + str(b)
        changes = {t: e for (t, e), swap in zip(settings, (a, b)) if swap}
        log, y, book = settle(int(key.split("-")[1]), changes, collider, lower_only)
        seals = []
        for who in receivers:
            reported, data, h, seal = observer.delivered(
                log, y, book, who, corner_bundle=True
            )
            if "seed" in reported:
                raise ValueError("private input")
            if not seals:
                decoded, readings, hand = reported, data, h
            else:
                if decoded != reported or not np.array_equal(hand, h):
                    raise ValueError("different receipts")
                for name in readings:
                    np.testing.assert_array_equal(readings[name], data[name])
            seals.append(seal)
        if (
            decoded["initial_loads"] != info["initial_loads"]
            or decoded["partners"] != info["partners"]
        ):
            raise ValueError("different preparation")
        if not changes:
            if decoded != info:
                raise ValueError("archive disagreement")
            np.testing.assert_array_equal(hand, signs)
            for name in readings:
                np.testing.assert_array_equal(tape[name], readings[name])
        limit = min(info["passes"], decoded["passes"])
        old = tape["lo"][:limit] > tape["hi"][:limit]
        new = readings["lo"][:limit] > readings["hi"][:limit]
        if set(zip(*np.nonzero(old != new))) != {
            (t - 1, e) for t, e in changes.items() if t <= limit
        }:
            raise ValueError("unplanned comparison change")
        path = output / flags
        path.mkdir(parents=True, exist_ok=False)
        (path / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(path / "pass.npz", **y)
        np.savez_compressed(path / "versions.npz", **book)
        rows[flags] = dict(
            writes=decoded["passes"],
            words=contacts(decoded, trip),
            receipts=seals,
            files={f: booking.digest(path / f) for f in booking.FILES},
        )
        print(key, flags, decoded["passes"], rows[flags]["words"], flush=True)
    return dict(settings=settings, arms=rows)


def run(repo, output, lower_only=False):
    flight = json.loads((rec.HERE / "flight.json").read_bytes())["results"]
    out = {}
    with TemporaryDirectory() as folder:
        root = Path(folder)
        src = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + KERNEL_FILE]
        )
        if sha256(src).hexdigest() != KERNEL_HASH:
            raise ValueError("wrong kernel")
        (root / KERNEL_FILE).parent.mkdir(parents=True)
        (root / KERNEL_FILE).write_bytes(src)
        (root / "package.json").write_text('{"type":"module"}')
        for base in rec.receipts():
            key = base[0]
            chosen = flight[key]["tests"]["home"]["excluded"]
            if not chosen:
                continue
            trips = rec.record(base[1], base[2])["trips"]
            for idx in chosen:
                name = f"{key}-{idx}"
                if lower_only and name != "L2-110093-239":
                    continue
                out[name] = compare(
                    key, trips[idx], base, root, output / name, lower_only
                )
                if lower_only:
                    break
            if lower_only and out:
                break
    return dict(
        kernel=booking.KERNEL, kernel_hash=KERNEL_HASH, manifests=rec.PINS, results=out
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--lower-only", action="store_true")
    args = p.parse_args()
    result = run(args.collider, args.output, args.lower_only)
    (rec.HERE / ("lower.json" if args.lower_only else "replies.json")).write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
