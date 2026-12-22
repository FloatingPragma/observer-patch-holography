"""Replay a blank cell with its one active boundary contact enabled or held."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from .geometry import check_receipt
from .reader import read
from .reference import BASE, EFFECT, X, draw, operators


def compare(folder, level, c, p):
    rec = read(folder, level, c)
    gates = [r for r in rec["external"] if -1 in r["AB_sign"]]
    if (
        any(rec["first_sectors"])
        or len(gates) != 1
        or p in [r["port"] for r in rec["external"]]
    ):
        raise ValueError(
            "The witness requires a blank word, one active gateway and an interior detector"
        )
    cases = {}
    for arm in ("enabled", "held"):
        rho = [np.outer(X, X) for _ in range(12)]
        for link in rec["external"]:
            a, q = link["port"], link["peer_port"]
            low = c < link["peer_cell"]
            for sign in link["AB_sign"]:
                if arm == "enabled":
                    rho[a] = mv.channel(
                        operators(a if low else q, q if low else a, int(sign < 0)),
                        rho[a],
                    )
        signs = [1] * 30
        seed = BASE + level
        for i in reversed(range(30)):
            a, b = mv.LABELLING[i]
            minus = draw(seed, c, 192 + i, (1 - np.trace(rho[a] @ rho[b]).real) / 2)
            signs[i] = 1 - 2 * int(minus)
            op = operators(a, b, int(minus))
            rho[a], rho[b] = mv.channel(op, rho[a]), mv.channel(op, rho[b])
        probs = [mv.probability(x, EFFECT) for x in rho]
        readers = [
            [int(draw(seed, c, t + j, probs[j])) for j in range(12)] for t in (224, 240)
        ]
        if arm == "enabled":
            cut = rec["second_sweep"]
            if signs != cut["internal_AB_sign_by_seam"] or readers != [
                cut["internal_reader_A"],
                cut["internal_reader_B"],
            ]:
                raise ValueError(
                    "Density execution differs from this cell's actual measurements"
                )
            if readers[0][p] * readers[1][p] != 1:
                raise ValueError("Interior witness was not seen by both readers")
        elif (
            any(sign < 0 for sign in signs)
            or any(map(any, readers))
            or max(map(abs, probs)) > 1e-14
        ):
            raise ValueError("Unexpected response with the cell's boundary held")
        cases[arm] = dict(
            interior_detector_AB=[r[p] for r in readers],
            internal_AB_sign_by_seam=signs,
            reader_A=readers[0],
            reader_B=readers[1],
            interior_click_probability=probs[p],
        )
    return dict(
        level=level,
        cell=c,
        port=p,
        first_sector_word=rec["first_sectors"],
        initial_interior_detector_AB=[
            rec["internal_reader_A"][p],
            rec["internal_reader_B"][p],
        ],
        active_gateway=gates[0],
        cases=cases,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    a = ap.parse_args()
    data = json.loads((a.folder / "activation.json").read_text())
    checks = []
    for level in (6, 12, 13):
        pop = next(row for row in data["levels"] if row["level"] == level)
        example = pop["first_example_by_sector_and_active_gateways"].get("0:1")
        if example:
            checks.append(compare(a.folder, level, *example))
    check_receipt(a.folder / "boundary_control.json", checks)
