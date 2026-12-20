"""Joint comparison on settled deliveries. Intrinsic observations stay on their own arm."""

from pathlib import Path
import sys
import json
from hashlib import sha256
from functools import partial
import numpy as np
from ..unison_return_field.replay import delivered
from ..unison_tally.meters import require
from . import wave, contact, mixed
from .law import TITLES, settings


def archive(root, panel, reader):
    return delivered(root / panel, TITLES[panel], settings(panel), reader)


def run(root, panel):
    if panel == "paired":
        controls = archive(root, "ordinary", contact.witness)

        def compare(info, tape, name, arm):
            return contact.analyze(info, tape, name, arm, witness)

        pairs = archive(root, panel, compare)
        for hand, heading, booking, other, witness in controls:
            name, key, spec, score, _ = next(pairs)
            require(
                (name, key, spec) == (hand, heading, booking)
                and other["rows"] == score["rows"],
                "match",
            )
            yield name, key, score
        require(next(pairs, None) is None, "extra")
        return
    read = mixed.read if panel == "area" else partial(wave.read, mono=panel == "pulse")
    reference = None
    for name, key, spec, score, record in archive(root, panel, read):
        if spec["arm"] == "linked":
            reference = record
        elif record:
            require(
                np.array_equal(reference["stock"], record["stock"]), "changed stock"
            )
            score["changed"] = int(
                (abs(reference["charge"] - record["charge"]) > 2 * wave.E).sum()
            )
        yield name, key, score


def main(root, panels):
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in panels:
        check = ("paired", "ordinary") if panel == "paired" else (panel,)
        for p in check:
            for hand in ("spindle", "loom"):
                receipt = sha256(
                    (root / p / hand / "manifest.json").read_bytes()
                ).hexdigest()
                print(
                    p,
                    hand,
                    receipt,
                    "original" if receipt == pins[p][hand] else "different replay",
                    flush=True,
                )
        if panel == "ordinary":
            continue
        output = {}
        for name, key, data in run(root, panel):
            print(name, key, data, flush=True)
            output[name + key] = data
        (root / panel / "observations.json").write_text(
            json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main(
        Path(sys.argv[1]), sys.argv[2:] or ("pilot", "live", "pulse", "paired", "area")
    )
