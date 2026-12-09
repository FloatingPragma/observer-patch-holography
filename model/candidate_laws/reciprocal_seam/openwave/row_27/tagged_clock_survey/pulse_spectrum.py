"""Recover the reciprocal wave operator from one local, clocked signed trace."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import sympy as sp


from ....electric import ElectricField, swap_term
from ...row_26.tagged_mass_response.proper_ball import clock_survey as survey
from . import measure as six

HERE = Path(__file__).resolve().parent


def readings(fixture, swapped, stop=9):
    source_words = {int(i): v for i, v in fixture["stocks"].items()}
    flux = {(a, b): v for a, b, v in fixture["electric"]}
    if swapped:
        source_words[52], source_words[40] = source_words[40], source_words[52]
        flux[40, 52] = -swap_term(4, 5, 3).flux
    faces = fixture["faces"]
    launch = six.STATIONS["248"][1]
    receiver = six.STATIONS["203"][1]
    ref = ElectricField(flux, flux, faces=faces)
    mark = ElectricField(flux, flux, faces=faces)
    calibrated = survey.clock_decoder()
    with patch.object(survey, "STATIONS", six.STATIONS):
        clocks = [survey.LocalClock(faces, name, calibrated) for name in ("248", "203")]
    before = mark.read(*launch)
    mark.apply_term(*launch, swap_term(*(source_words[i] for i in launch), before))
    current = mark.read(*launch) - before
    assert current and set(launch).isdisjoint(receiver)
    records = []
    for step in range(stop + 1):
        records.append(
            [
                clocks[0].mark(),
                clocks[1].mark(),
                str(ref.read(*receiver)),
                str(mark.read(*receiver)),
            ]
        )
        if step < stop:
            ref.step()
            mark.step()
            for clock in clocks:
                clock.advance()
    trace = [F(m) - F(b) for _, _, b, m in records]
    assert trace[0] == 0 and trace[1] != 0
    return records, [(b - a) / trace[1] for a, b in zip(trace, trace[1:])]


def recover(samples):
    # P_0=1, P_1=x and P_(j+1)=x P_j-P_(j-1) are monic.
    # Their integrals are the normalized differences of consecutive seam readings.
    moments = []
    x = sp.Symbol("x")
    for j, y in enumerate(samples[:6]):
        p = sp.Poly(sp.chebyshevu(j, x / 2), x)
        moments.append(sp.Rational(y) - sum(p.nth(i) * moments[i] for i in range(j)))

    def avg(p):
        return sum(v * moments[k[0]] for k, v in sp.Poly(p, x).terms())

    p0 = 1
    a1 = moments[1]
    p1 = x - a1
    b1sq = avg(p1**2)
    a2 = avg(x * p1**2) / b1sq
    p2 = (x - a2) * p1 - b1sq * p0
    b2sq = avg(p2**2) / b1sq
    a3 = avg(x * p2**2) / avg(p2**2)
    assert min(b1sq, b2sq) > 0
    return sp.Matrix(
        [
            [a1, sp.sqrt(b1sq), 0],
            [sp.sqrt(b1sq), a2, sp.sqrt(b2sq)],
            [0, sp.sqrt(b2sq), a3],
        ]
    )


def propagate(A, count):
    last = sp.zeros(3, 1)
    now = sp.eye(3)[:, 0]
    values = []
    for _ in range(count):
        values.append(now[0])
        last, now = now, A * now - last
    return values


def check(archive):
    portable = json.loads((six.HERE / "source.json").read_bytes())
    assert portable["manifest_sha256"] == survey.MANIFEST
    if archive:
        manifest = (
            archive / survey.RELEASE / "observations" / survey.RUN / "manifest.json"
        )
        assert sha256(manifest.read_bytes()).hexdigest() == survey.MANIFEST
        assert six.archive_fixture(archive) == portable
    arms = {}
    for arm, swapped in [("original", False), ("exchanged", True)]:
        records, normalized = readings(portable, swapped)
        A = recover(normalized[:6])
        J = 9 * (2 * sp.eye(3) - A)
        assert J == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
        assert normalized == propagate(A, len(normalized))
        arms[arm] = {
            "sender_mark_receiver_mark_blank_marked": records,
            "normalized_increments": list(map(str, normalized)),
            "stiffness": J.tolist(),
        }
    assert (
        arms["original"]["normalized_increments"]
        == arms["exchanged"]["normalized_increments"]
    )
    # Keep all local coefficients except the far-end potential. First five readings coincide.
    control_J = J.copy()
    control_J[2, 2] += 1
    control_A = 2 * sp.eye(3) - control_J / 9
    values = propagate(control_A, 9)
    intact = propagate(A, 9)
    assert values[:5] == intact[:5] and values[5] - intact[5] == -sp.Rational(1, 9**5)
    assert recover(values[:6]) == control_A
    return {
        "release": portable["release"],
        "run": portable["run"],
        "manifest_sha256": portable["manifest_sha256"],
        "source": [52, 40],
        "launch": [248, 251],
        "read": [203, 200],
        "arms": arms,
        "far_diagonal_plus_one_normalized_sixth_mark_difference": str(
            values[5] - intact[5]
        ),
        "held_receiver_marks": [
            r[1]
            for r in arms["original"]["sender_mark_receiver_mark_blank_marked"][-3:]
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument(
        "--record",
        action="store_true",
        help="replace the receipt with a mounted replay",
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("The verifier uses assertions.")
    result = json.dumps(check(args.archive), indent=2, default=int) + "\n"
    receipt = HERE / "pulse-spectrum.json"
    if args.record:
        if args.archive is None:
            parser.error("--record requires --archive")
        receipt.write_text(result)
    elif receipt.read_text() != result:
        raise ValueError(
            "The recovered spectrum or clock readings differ from the receipt"
        )
    print(
        "Matched both three-face operators, the far-face control and six held signed increments."
    )
