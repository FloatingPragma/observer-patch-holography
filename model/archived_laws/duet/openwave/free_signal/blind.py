"""Independent sign prediction from a frozen list of blank detector results."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.receipts import same
from . import lottery, reference

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220323


def read(table, n, bit, k, tag):
    rays = {(i, b): complex(x, y) for i, b, _, x, y in table}
    blank = np.array([rays.get((i, b), 0j) for i, b in zip(n, bit, strict=True)])
    signal = 2 * 1j**k * np.where(tag == 0, 1, np.where(tag == 3, -1, 0))
    return signal * np.conj(blank) / np.where(blank == 0, 1, np.abs(blank)), blank != 0


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    frozen = json.loads(reference.OUT.read_text())
    assert frozen["seed"] != SEED
    data, checks = lottery.sample(SEED)

    def column(name):
        return data[name][data["kept"]]

    decoded, supported = read(
        frozen["references"], *(column(name) for name in ("ticks", "bit", "k", "tag"))
    )
    predicted = np.sign(decoded.imag)
    target = column("heard") == 2
    # Unblind after predicting and choosing the comparison.
    s = column("s")

    def grade(mask):
        stats = reference.compare(mask, supported, s, decoded)
        stats.update(
            correct=int(sum(mask & (predicted == s))),
            wrong=int(sum(mask & (predicted == -s))),
            unanswered=int(sum(mask & (predicted == 0))),
        )
        return stats

    main = grade(target)
    other = grade(~target)
    delivered = column("stage") == 2
    assert not np.any(delivered & ~target)
    late = grade(delivered)
    false = grade(target & ~delivered)
    diff = s[delivered] * decoded[delivered].imag * np.cos(5 / 18) - decoded[
        delivered
    ].real * np.sin(5 / 18)
    late.update(
        perpendicular=float(diff.mean()),
        perpendicular_se=float(diff.std(ddof=1) / np.sqrt(len(diff))),
    )
    return dict(
        seed=SEED,
        calibration=frozen["seed"],
        openings=lottery.N,
        checks=checks,
        addresses=main,
        without_addresses=other,
        delivered=late,
        undelivered=false,
    )


def verify():
    trial = collect()
    assert same(json.loads(OUT.read_text()), trial)
    return trial


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["addresses"])
