"""Positive transport bounds, numerical sky intervals and the cold abundance floor."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json

from .. import galaxies as sky
from .transport import HERE


def run(write):
    path = HERE / "astronomy.json"
    old = {} if write else json.loads(path.read_text())["cases"]
    catalog, geometry = sky.survey.read_catalogue()
    cases = {}
    for baseline in (Q(1), Q(3, 2)):
        for kind, contrast in (("independent", Q(51, 256)), ("arbitrary", Q(1, 4))):
            name = f"{baseline}/{kind}"
            limits = (baseline * (1 - contrast), baseline * (1 + contrast))
            cases[name] = sky.compare(
                catalog, geometry, limits, old.get(name, {}), write
            )
    floor = Q("2.278")
    minimum = {}
    for name, cap in (("independent", Q(307, 256)), ("arbitrary", Q(5, 4))):
        n = 1
        while cap**n < floor:
            n += 1
        minimum[name] = dict(
            single_ratio=str(cap),
            minimum_baseline_per_baryon=str(floor / cap),
            joint_order_needed=n,
            prior_order_ceiling=str(cap ** (n - 1)),
            first_ceiling_above_floor=str(cap**n),
        )
    data = dict(
        flat_total_floor=str(floor),
        counts=minimum,
        inputs={
            k: sha256(sky.survey.INPUTS[k].read_bytes()).hexdigest()
            for k in ("table1.dat", "table2.dat")
        },
        cases=cases,
    )
    if write:
        path.write_text(json.dumps(data, indent=1) + "\n")
    else:
        assert data == json.loads(path.read_text())
    print({n: p["counts"]["excluded"] for n, p in cases.items()}, minimum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
