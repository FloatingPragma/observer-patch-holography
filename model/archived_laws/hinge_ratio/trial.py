"""Compare a common signal with a contrast on full settled spheres."""

from flint import fmpq as F
from itertools import permutations, product
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import contacts
from ..hinge_pairs import kernel as fixed
from .agreement import switched, tree_sides
from . import kernel, reader, delay


def layouts(s, root, rank):
    """First admissible placement per central home. No use of the readings."""
    tree = set()
    for i, k in tree_sides(s, root, rank):
        j = int(s.across[i, k])
        tree.update([(i, j), (j, i)])
    for centre, arms in enumerate(s.across.tolist()):
        near = {centre, *arms}
        second = set(s.across[arms].ravel()) - near
        for a, b, c in permutations(range(3)):
            via_b = s.across[arms[b]].tolist()
            choices = [
                (x, y)
                for x in via_b
                if x in second
                for y in s.across[x].tolist()
                if y not in near | second and (x, y) in tree
            ]
            if choices:
                x, y = choices[0]
                source = next(h for h in s.across[arms[a]].tolist() if h in second)
                yield dict(
                    centre=centre,
                    order=[a, b, c],
                    arms=arms,
                    source=source,
                    mark=[x, y],
                )
                break


def run(level, control=False, late=False):
    s = Screen(level)
    seed = (14130315 if late else 14130312) + level
    count = 1 if late else 3
    root = (7, 0, 12)[level]
    rank = np.arange(s.n_corners)[::-1] if level == 1 else None

    def execute(opening, length):
        if not control:
            return kernel.release(s, opening, length, root, rank)
        data, sha = fixed.release(s, opening, length, root, rank)
        for t in range(length):
            data[t] *= F(1, fixed.GAIN ** (t + 1))
        return data, sha

    pilot, pilot_sha = execute(law.opening(s, seed), 1)
    # First incoming signs are the opposites of the local outgoing signs.
    blank = -np.sign(pilot[0, :, 0, :]).astype(int)
    peer, corner, back = [v[:, :, :3] for v in contacts(s, False)]
    trials = []
    for panel in layouts(s, root, rank):
        j = panel["centre"]
        a, b, c = panel["order"]
        x, y = panel["mark"]
        prepared = blank.copy()
        prepared[x, s.across[x] == y] *= -1
        prepared[y, s.across[y] == x] *= -1

        def outward(data):
            return data[:, peer[j], corner[j], back[j]]

        observations = []
        previous = {}
        for probe, source in product((False, True), repeat=2):
            selected = ([panel["source"]] if source else []) + ([x] if probe else [])
            opening = switched(s, prepared, selected)
            data, trace = execute(opening, 5 if late else 3)
            local = data[:2, j]
            sent = outward(data[:2])
            prediction = reader.forecast(local, sent, panel["order"])
            if not source:
                previous[probe] = (local, sent)
            else:
                old, prior = previous[probe]
                if not np.array_equal(old[0], local[0]) or not np.array_equal(
                    prior, sent
                ):
                    raise ValueError("Earlier change")
                if np.any(old[1, :, [b, c]] != local[1, :, [b, c]]):
                    raise ValueError("Probe contamination")
            sign = np.sign(sent[0, 0, c])
            measured = reader.score(prediction, sign * outward(data[2:])[0, :, c])
            measured["bits"] = [
                max(
                    max(int(v.numerator).bit_length(), int(v.denominator).bit_length())
                    for v in row.flat
                )
                for row in data
            ]
            if late:
                measured["later"] = delay.score(
                    data[:, j], outward(data), panel["order"], control
                )
            observations.append(
                dict(switch_source=source, switch_probe=probe, sha256=trace, **measured)
            )
        trials.append(dict(**panel, readings=observations))
        if len(trials) == count:
            break
    if len(trials) != count:
        raise ValueError("Missing placements")
    return dict(
        level=level,
        seed=seed,
        root=root,
        reverse=level == 1,
        control=control,
        pilot=pilot_sha,
        placements=trials,
    )


def survey(control=False, late=False):
    return [run(i, control, late) for i in range(3)]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--late", action="store_true")
    args = parser.parse_args()
    print(json.dumps(survey(args.control, args.late), indent=2))
