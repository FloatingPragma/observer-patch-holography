"""Re-execute ordinary Spindle with Python and compare with every Collider record."""

import json

import numpy as np

from ...unison import versions
from .. import law, trial_booking
from . import generate, radius, validation
from .read import HERE


def run():
    results = {}
    for group, pin in [("neutral", radius.PIN), ("check", validation.PIN)]:
        base = HERE / group
        if trial_booking.digest(base / "manifest.json") != pin:
            raise ValueError("different run")
        book = json.loads((base / "manifest.json").read_bytes())
        openings = {
            f"L2-{seed}": (seed, x) for seed, x in generate.openings(group == "check")
        }
        if list(openings) != list(book):
            raise ValueError("changed openings")
        for key, (seed, stock) in openings.items():
            path = base / "records" / key
            if {p.name: trial_booking.digest(p) for p in path.iterdir()} != book[key][
                "files"
            ]:
                raise ValueError("changed files")
            log, tape, versions_book = law.settle(2, seed)
            versions.audit(log, tape, versions_book)
            if log["initial_loads"] != stock or json.loads(
                json.dumps(log)
            ) != json.loads((path / "home.json").read_bytes()):
                raise ValueError("different home record")
            for name, values in [("pass", tape), ("versions", versions_book)]:
                with np.load(path / (name + ".npz")) as archive:
                    if set(values) != set(archive):
                        raise ValueError("different channels")
                    for k, v in values.items():
                        np.testing.assert_array_equal(v, archive[k], strict=True)
            results[key] = dict(
                writes=log["passes"],
                final=log["stop_flags"][-1],
                strict=log["strict_repairs"],
            )
            print(key, results[key], flush=True)
    return dict(manifests=[radius.PIN, validation.PIN], checked=results)


if __name__ == "__main__":
    (HERE / "replay.json").write_text(json.dumps(run(), indent=2) + "\n")
