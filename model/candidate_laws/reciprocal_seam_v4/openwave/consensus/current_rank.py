"""A signed response of one wing and six ordered taps of the guide current."""

import json
from pathlib import Path

import numpy as np

from . import wing_records as w

OUT = Path(__file__).with_suffix(".json")
STOPS = (0, 1, 3, 4, 6, 7)


def selector(sheet, marked, erase=False, native=False):
    words, step = w.apparatus(sheet, native)
    v = np.all(words == w.LAUNCH, axis=1).astype(complex)[:, None]
    for i, links in enumerate(w.SOURCE):
        v = step(links) @ v
        if marked and i == 0:
            v = v * np.column_stack((words[:, 2] == 0, words[:, 2] == 4))
    selected = np.sum(words[:, :3] == 4, axis=1) == 1
    hit = selected & (words[:, 1] == 4)
    spare = words[:, 0] == 4
    flag = float(np.sum(v[selected].real ** 2 + v[selected].imag ** 2))
    rates = {}
    for j in (0, 2):
        for kick in (1, 3):
            u = v
            for _ in range(kick):
                u = step((1,)) @ u
            if erase:
                # Compare to an unread spare question immediately after the kick.
                u = np.hstack([u * spare[:, None], u * (~spare)[:, None]])
            for _ in range(j):
                u = step((2,)) @ u
            u = step((1,)) @ u
            rates["1" * kick + "2" * j + "1"] = float(
                np.sum(u[hit].real ** 2 + u[hit].imag ** 2)
            )
    response = (
        2 * (rates["1221"] - rates["111221"] - rates["11"] + rates["1111"]) / flag
    )
    return dict(flag=flag, joint=rates, response=response)


def result():
    guides = w.g.registration()
    row = guides["1235"]
    return dict(
        manifest=json.loads(w.g.INPUTS.read_bytes())["manifest"],
        left={k: s[0][:3] for k, s in guides.items()},
        coherent=selector(row, False),
        marked=selector(row, True),
        erased=selector(row, False, erase=True),
        guide_sweeps=STOPS,
        current_skew=np.kron(np.eye(3), [[0, 0.5], [-0.5, 0]]).tolist(),
        one_wing_error_floor=round(1 / 60**0.5, 14),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
