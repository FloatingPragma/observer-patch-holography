"""Offer the two live stocks beside vacancy 254 in both orders and read its direction."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ....electric import ElectricField, swap_term
from ...row_26.exterior_stock import experiment as contact
from ..receiver_ports import experiment as ports

HERE = Path(__file__).resolve().parent
SIDES = (249, 242)
HOME = 254
N = 2**30
SEED = 254249242


def incoming(chart, owners, edges, words, rows):
    faces, _, initial = ports.bench(rows, chart)
    openings = [tuple(sorted((u, HOME))) for u in SIDES]
    assert all(row["core"] for row in (rows[str(u)] for u in (*SIDES, HOME)))
    assert [
        (rows[str(u)]["load"], rows[str(u)]["electric"][6]) for u in (*SIDES, HOME)
    ] == [(1, 1), (1, 1), (0, 0)]
    assert all(initial[edge] == 0 for edge in openings)
    face_list = chart["faces"] + [faces[0]]
    assert all(sum(u in f and HOME in f for f in face_list) == 1 for u in SIDES)
    by_mark = {m: [] for m in (0, 3, 6, 8)}
    for _, stocks in words:
        flux = initial.copy()
        for (i, j), value in zip(edges, stocks, strict=True):
            u, v = owners[i], owners[j]
            flux[min(u, v), max(u, v)] = value if u < v else -value
        field = ElectricField(flux, flux, faces=face_list)
        for mark in range(9):
            f, opposite = (field.read(side, HOME) for side in SIDES)
            assert f == -opposite
            if mark in by_mark:
                by_mark[mark].append(f)
            if mark < 8:
                field.step()
    return by_mark


def crossing(f, quarters):
    # All three single-colour words have the same calibrated electric charge.
    moved = {swap_term(word, 0, f).flux for word in (1, 2, 3)}
    assert moved == {f - 1}
    bias = ((f - 1) ** 2 - f**2) / 18
    gap2 = contact.number(1 + bias**2)
    return (
        1 - contact.IV.cos(quarters * contact.IV.pi * contact.IV.sqrt(gap2) / 2)
    ) / (2 * gap2)


def read_orders(weights, table):
    totals = [[contact.number(0) for _ in range(3)] for _ in SIDES]
    direct = contact.number(0)
    for weight, (p, q) in zip(weights, table, strict=True):
        w = contact.number(Q(weight))
        # Columns name the final vacant owner: 249, 242 or still 254.
        for counts, law in zip(
            totals,
            ((p, (1 - p) * q, (1 - p) * (1 - q)), ((1 - q) * p, q, (1 - p) * (1 - q))),
            strict=True,
        ):
            for j, term in enumerate(law):
                counts[j] += w * term
        direct += w * (p - q)
    contrast = sum(line[0] - line[1] for line in totals) / 2
    difference = contrast - direct
    assert difference.a <= 0 <= difference.b
    for line in totals:
        assert sum(line).a <= 1 <= sum(line).b
    return totals, contrast


def shot_bank(arms, random):
    signed = []
    counts = []
    for orders in arms:
        rows = []
        for law in orders:
            probs = [float(prob.mid) for prob in law]
            assert abs(sum(probs) - 1) < 1e-12
            rows.append(random.multinomial(N, probs).tolist())
        counts.append(rows)
        signed.append(sum(row[0] - row[1] for row in rows) / (2 * N))
    contrast = signed[0] - signed[1]
    # Each of the 4N draws has signed output in [-1,1] and weight 1/(2N).
    # Bonferroni for both switches; outward allowance for probability rounding.
    error = sqrt(2 * log(4 / 0.01) / N) + 1e-12
    return dict(
        N_per_order_per_arm=N,
        counts=counts,
        sample_contrast=contrast,
        simultaneous_99_interval=[contrast - error, contrast + error],
    )


def run(archive=None):
    if not __debug__:
        raise ValueError("Assertions check the inputs and instrument")
    source = ports.original
    chart, owners, edges, words, h, _, selectors = source.meter.chamber(archive)
    snapshot = ports.HERE / "three_incident_faces.json"
    rows = json.loads(snapshot.read_text())
    assert chart["manifest_sha256"] == ports.PIN
    if archive:
        run_dir = archive / chart["release"] / "observations" / chart["run"]
        assert ports.acquire(run_dir) == rows
    held, equal, energy, _, _ = source.source_mixtures(h, selectors)
    fields = incoming(chart, owners, edges, words, rows)
    result = {}
    random = np.random.Generator(np.random.PCG64(SEED))
    for mark, values in fields.items():
        result[str(mark)] = {}
        for quarters in (1, 256):
            kernels = {
                f: crossing(f, quarters) for f in set(values) | {-x for x in values}
            }
            table = [(kernels[f], kernels[-f]) for f in values]
            for name, pair in (("weighed", held), ("equal_energy", equal)):
                outcomes = [read_orders(weights, table) for weights in pair]
                third = sum(
                    Q(w) * f**3 for w, f in zip(pair[0] - pair[1], values, strict=True)
                )
                assert (
                    sum(
                        Q(w) * f for w, f in zip(pair[0] - pair[1], values, strict=True)
                    )
                    == 0
                )
                contrast = outcomes[0][1] - outcomes[1][1]
                row = dict(
                    signed_direction_change=contact.bounds(contrast),
                    coefficient_of_u_cubed=str(-Q(8, 295245) * third),
                )
                if quarters == 256 and mark == 6:
                    row["simulated_counts"] = shot_bank(
                        [out[0] for out in outcomes], random
                    )
                result[str(mark)].setdefault(str(quarters), {})[name] = row

    return dict(
        manifest_sha256=ports.PIN,
        snapshot_sha256=sha256(snapshot.read_bytes()).hexdigest(),
        outer_vacancy_labels=list(SIDES),
        central_site=HOME,
        independent_contact_energy_difference=str(energy),
        count_seed=SEED,
        appointments=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, help="Directory containing the named release"
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    path = HERE / "result.json"
    if args.verify:
        if result != json.loads(path.read_text()):
            raise ValueError("Recomputed directional readouts differ")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(result["appointments"]["6"]["256"])
