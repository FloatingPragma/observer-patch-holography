"""Can D distinguish the retained launch bit without being given the bit?"""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from ..sky import balls, sky


def sorter(after, query):
    # After: A flags, so vacate C. Before: C flags, so vacate A
    # with an A-H transposition that restores C.
    if after:
        prepare = (3, 3)
        read = sky.permutation((3, 1, 2, 0, 4, 5))
    else:
        prepare = (2, 2, 3, 3, 2, 2)
        read = sky.permutation((2, 1, 0, 3, 4, 5))
    # A retained flag triggers exactly the AC swap used in the transport.
    word = prepare + ((2, 2) if query else ()) + read
    u = sky.product(word)
    back = sky.product(
        word[::-1]
    )  # Each two-pulse swap is its own inverse up to phase.
    assert abs((back @ u) / (back @ u)[0, 0] - sky.ROOT).max() < 1e-12
    click = sky.ROOT[:, [0]] @ sky.ROOT[[0], :]
    return back @ (sky.ROOT - click) @ u, back @ click @ u


def crossed():
    # Possible claim: the transported contrast automatically retunes the
    # echo. Test both words on both ensembles, with the original BD bypass.
    records = []
    assert abs(sky.product(sky.ROUTE)[:2, :2]).max() < 1e-12
    for word, nominal in zip(("01", "0001011"), (F(3, 4), F(7, 8)), strict=True):
        r, _, _ = balls.echo(word)
        assert abs(r - float(nominal)) < 1e-12
        pairs = tuple(i for c in word for i in (1 - int(c), 3 + int(c)))
        back = tuple(i for i in reversed(pairs) for _ in range(3))
        gate = sky.product(pairs + (1, 1, 3, 3) + back + sky.ROUTE)[:2, 2:4]
        assert abs(gate.conj().T @ gate - float(nominal**2) * sky.EYE).max() < 1e-12
        for moved in (False, True):
            # Centre of the tagged cell, conditional on AC.
            flag = sky.product((2, 2) if moved else ())[:, 3]
            starts = [
                (F(7, 8), sky.ROOT[:, 2]),
                (F(1, 16), sky.ROOT[:, 3]),
                (F(1, 16), flag),
            ]
            hit = sum(float(w) * np.linalg.norm(gate @ v[2:4]) ** 2 for w, v in starts)
            contrast = sum(
                float(w) * (abs(v[2]) ** 2 - abs(v[3]) ** 2) for w, v in starts
            )
            actual = F(7, 8) if moved else F(3, 4)
            assert abs(hit - float(nominal**2)) + abs(contrast - float(actual)) < 1e-12
            records.append(
                {
                    "word": word,
                    "moved": moved,
                    "at_fair_primary": str(nominal**2 / 2),
                    "angle_only": str(actual**2 / 2),
                    "residual": str((nominal**2 - actual**2) / 2),
                }
            )
    return records


def run():
    raw = sky.registration()
    endpoints = []
    for after in (False, True):
        flag = sky.ROOT[:, 2 if after else 3]
        no, yes = sorter(after, False)
        stop, passage = sorter(after, True)
        # All possible untagged AC inputs and both DB blank inputs.
        assert abs(yes[:, :4]).max() < 1e-12
        assert abs(no[:, :4] / no[0, 0] - sky.ROOT[:, :4]).max() < 1e-12
        assert abs(stop @ flag).max() < 1e-12
        assert abs(abs(np.vdot(flag, passage @ flag)) - 1) < 1e-12
        # Check both sides' signed answers after D has read the tag.
        for axis in sky.AXES:
            for sign in (-1, 1):
                v = sky.prepare(axis, sign)
                for inside in (True, False):
                    a, b = sky.effects(inside, axis)
                    w = (no @ v)[2:4]
                    assert abs(np.vdot(w, (a - b) @ w) - sign) < 1e-12
        # Independent bit on the same prepared endpoint controls for incidence.
        r = F(7, 8) if after else F(3, 4)
        weights = [1 + r, 1 - r]
        ctrl = sum(
            float(w) / 32 * np.linalg.norm(passage @ sky.ROOT[:, j]) ** 2
            for j, w in enumerate(weights, 2)
        )
        expect = (1 + r if after else 1 - r) / 32
        assert abs(ctrl - float(expect)) < 1e-12
        endpoints.append(
            {
                "r": str(r),
                "D_conditional_AC": "1/16",
                "independent_bit": str(expect),
                "coarse_Fisher_over_q": ["1", "1", str(1 / (1 - r * r))],
                "D_tag_Fisher_over_q": ["16/15", "16/15", "30/7"],
            }
        )
    return {
        **{k: raw[k] for k in ("manifest", "extract", "homes")},
        "endpoints": endpoints,
        "crossed": crossed(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=2) + "\n"
        )
    print(data)
