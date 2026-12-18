"""Calculate finite count tables and compare two independent readings of the cost."""

import json
from dataclasses import asdict, is_dataclass

import numpy as np

from ..sector import Law
from .coincidence import forecast
from .comparison import compare, experiment
from .echo import coincidences, evaluate, journey, long_visit, records
from .histories import PINS, census
from .ordered import path_delay
from .panel import PENTAGON, STAR, Panel
from .survey import recover, tag_tables


def _encode(obj):
    if is_dataclass(obj):
        return asdict(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(type(obj))


def continuous(layout):
    rows = tag_tables(Panel(layout, "colour"), 0.015)
    result = {"homes": layout.homes, "tags": rows, "recovered_links": recover(rows, 1e-5)}
    for block in ("colour", "weak"):
        data = experiment(layout, block)
        result[block] = {"tables": data, "comparison": compare(data, 1e-6)}
    return result


def coherent(law, block):
    reports, check = coincidences(block, law)
    data = records(block, law)
    return {
        "law": law, "block": block, "counts": reports,
        "forecast": forecast(reports, 1e-4), "fourth_home_read": check,
        "pulse_readings": data, "pulse_check": evaluate(data, 1e-6),
    }


def main():
    report = {
        "source": "Paired Seam, calculated probabilities",
        "wiring": {"release": PINS["release"], "seed": PINS["seed"]},
        "continuous": [continuous(layout) for layout in (STAR, PENTAGON)],
        "ordered": {
            "first_pass": [census(level) for level in range(1, 5)],
            "journey": {block: journey(block) for block in ("colour", "weak")},
            "long_visit": long_visit(1, limit=64, error=5e-6),
            "pentagon": {
                block: [path_delay(Panel(PENTAGON, block), w, 1e-6) for w in (1, 1.19)]
                for block in ("colour", "weak")
            },
            "coherent": [
                coherent(law, block) for block in ("colour", "weak") for law in
                (Law(), Law(branch="repair"), Law(branch="repair", imbalance=0.5, electric=2))
            ],
        },
    }
    print(json.dumps(report, indent=2, allow_nan=False, default=_encode))


if __name__ == "__main__":
    main()
