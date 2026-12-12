"""Compare the intact double to the unshifted split with three booked contacts."""

import argparse
import cmath
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .. import measure as native
from ...light_balance.support.medium import measure as source

OUT = Path(__file__).with_name("readings.json")
A, H, B = source.A, source.H, source.B


def apparatus(collider=None):
    data = json.loads(source.OUT.read_bytes())
    replay = data["native"]
    if collider is not None:
        native.verify_source(collider)
        assert replay == source.acquire(
            collider, json.loads(source.reference.OUT.read_bytes())
        )
    assert data["manifest_sha256"] == native.l.MANIFEST
    assert data["lead"] == 79044661257994
    start = replay["initial"]
    assert [start[str(x)] for x in (A, H, B)] == [6, 0, 0]
    # Restoring the blank would expose both vacancies to a fresh repair.
    assert all(len(native.repair_terms(6, start[str(x)])) == 4 for x in (H, B))

    records = {}
    for op, _, _, *row in native.columns():
        if op == "repair":
            records.setdefault(tuple(row[:-1]), 49 + len(records))
    block = [7 * native.D + native.V]
    terms = []
    keys = ("left", "right", "changeThirds", "coin", "collar", "amplitudeHalves")
    for hit in replay["opening"]:
        t = hit["term"]
        terms.append([t[k] for k in keys])
        block.append(records[tuple(terms[-1][:-1])])
    j = native.echo()
    assert not any(i in block and k not in block for i, k in j.todok())
    echo = np.array(j.extract(block, block), float)
    np.testing.assert_array_equal(2 * echo[1:, 0], [t[-1] for t in terms])
    receiver = np.array([native.V] + [t[1] for t in terms])
    assert set(receiver) == {native.V, native.U, native.L}
    assert all(t[2] == -native.Q[t[1]] for t in terms)
    pulses = np.stack([native.phases(i)[receiver] for i in (1, -1)])
    return data, terms, echo, receiver, pulses


def counts(echo, receiver, pulse, lag, *, mark_blank=False, moved=1):
    """Joint probabilities indexed by first sign, middle charge and final word.

    lag is the accumulated extra phase angle on the two singles relative to DV.
    The charged middle bin evolves separately. Its unit field norm suffices.
    """
    b, s, m = [receiver == k for k in (native.V, native.U, native.L)]
    bins = np.zeros((2, 2, 3))
    phase = pulse * (b + cmath.exp(-1j * lag) * (s + moved * m))
    for h, first in enumerate((s, m)):
        returned = echo.conj().T @ (first * echo[:, 0])
        for flag, gate in enumerate(((b, s) if mark_blank else (b | s,), (m,))):
            for middle in gate:
                out = echo @ (phase * middle * returned)
                bins[h, flag] += [np.sum(abs(out[q]) ** 2) for q in (b, s, m)]
    assert abs(bins.sum() - 1) < 1e-12
    return bins


def score(bins):
    return float(np.einsum("hjk,h,k->", bins, [1, -1], [0, 1, -1]))


def decode(scores):
    # Matched two-pulse words at +pi/6 and -pi/6, including a common unknown offset.
    z = [complex((x + y) / sqrt(3), y - x) for x, y in scores]
    if any(abs(abs(v) - 0.5) > 1e-10 for v in z):
        return None
    if abs(z[0] * z[2] - z[1] ** 2) > 1e-10:
        return None
    return round(cmath.phase(z[1] / z[0]), 12)


def run(collider=None):
    data, terms, echo, receiver, pulses = apparatus(collider)
    output = {k: data[k] for k in ("release", "run", "manifest_sha256", "lead")}
    cases = {}
    for name, rate, per_pulse, waits, marked in [
        ("field_only", 0, 0, (0, 1, 2), False),
        ("extra_per_wait", 1 / 36, 0, (0, 1, 2), False),
        ("pulse_only", 0, 0.37, (0, 1, 2), False),
        ("both", 1 / 36, 0.37, (0, 1, 2), False),
        ("one_extra_wait", 1 / 36, 0, (0, 1, 3), False),
        ("blank_copied", 1 / 36, 0, (0, 1, 2), True),
    ]:
        rows = [
            [
                counts(echo, receiver, p, rate * n + 2 * per_pulse, mark_blank=marked)
                for p in pulses
            ]
            for n in waits
        ]
        scores = [[round(score(v), 14) + 0.0 for v in pair] for pair in rows]
        cases[name] = dict(scores=scores, radians_per_record=decode(scores))
        if name in ("field_only", "extra_per_wait"):
            cases[name]["one_wait_bins"] = np.round(rows[1], 14).tolist()
    return dict(
        **output,
        observers=[A, H],
        signed_terms=terms,
        settings=["positive", "negative"],
        bins=["first s,m", "middle neutral,charged", "final b,s,m"],
        scope="Calculated on the booked echo. Equal field action on b and s.",
        cases=cases,
        independent_material_gap=None,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert body == OUT.read_text()
    else:
        OUT.write_text(body)
