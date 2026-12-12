"""Reference-free action and echo phase changes at two identified electrodes."""

import argparse
from cmath import exp as cis_exp, phase
from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, ceil, exp, log, sqrt
from pathlib import Path
from struct import Struct

from model.candidate_laws.reciprocal_seam.openwave.row_14.transfer_clock import gate
from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo import (
    read as echo,
)

HERE = Path(__file__).resolve().parent
PATH = [
    1360241580,
    1360241574,
    1360241575,
    1360241572,
    1360241240,
    1360241243,
    1360241242,
]
S, R = echo.S, echo.R


def preload(full=False):
    p, apparatus = echo.prepare(full)  # verifies the cut, extra bytes and initial shot
    data = echo.native.sample()
    for number, raw in json.loads((echo.HERE / "helper.json").read_bytes()).items():
        i, pos = int(number), 0
        data[i] = {}
        for name, fmt in echo.native.FORMATS.items():
            data[i][name] = Struct(fmt).unpack_from(bytes.fromhex(raw), pos)
            pos += Struct(fmt).size
    cut = json.loads((echo.native.HERE / "record.json").read_bytes())["cases"][0]
    rows, links, _ = echo.native.links(data, set(cut["inside"]) | {echo.HELPER})
    base = {x: echo.native.label(x, row) for x, row in rows.items()}
    setup = [(v[0], v[3]) for v in cut["cut"]] + [(R[1], echo.HELPER)]
    word = gate.path_word(PATH)
    assert len(word) == 11 and all(e in links for e in setup + word)
    zero = {tuple(sorted(e)): 0 for e in setup + word}
    labels, opening = gate.apply(base, zero, setup)
    after, writes = gate.apply(labels, zero, word)
    assert len(opening) == 4 and all(tuple(sorted(e)) not in opening for e in (S, R))
    assert [x for x in PATH if labels[x] != after[x]] == [PATH[0], PATH[-1]]
    # Compare original identities even if two labels are of the same kind.
    tags = {x: x for x in PATH}
    for a, b in word:
        tags[a], tags[b] = tags[b], tags[a]
    assert [tags[x] for x in PATH] == [PATH[-1], *PATH[1:-1], PATH[0]]
    bias = [writes.get(e, 0) - writes.get(e[::-1], 0) for e in (S, R)]
    currents = [gate.Q[labels[y]] - gate.Q[labels[x]] for x, y in (S, R)]
    assert currents == [apparatus["source_write"], apparatus["reply_write"]]
    # Propagate the actual challenge current relative to idle. No absolute
    # electric reading, pulse turn or assumed light speed enters the ratio.
    e = [F(0)] * len(p["taps"])
    e[6] = F(currents[0])
    seen = -echo.step(p, e, [F(0)] * len(p["ids"]))[0][23]
    return dict(
        path=[links[e] for e in word[:6]],
        bookings=len(word),
        charged_labels=[labels[x] for x in PATH],
        preloaded_labels=[after[x] for x in PATH],
        writes=[[a, b, v] for (a, b), v in sorted(writes.items())],
        assay=[links[S], links[R]],
        order_shifts=currents,
        preload_shifts=bias,
        received_shift=str(seen),
    )


def infer(s, r, back):
    """Each input is a pair of two-component readings, aligned by setting."""

    def change(pair):
        a, b = (complex(*v) for v in pair)
        if not a or not b:
            raise ValueError("unresolved coherence")
        return phase(b * a.conjugate())

    x, y, z = map(change, (s, r, back))
    if min(x, y, z) <= 0:
        raise ValueError("need positive resolved phase changes on the working branch")
    return dict(sender_g=x / 8, relay_g=y / 2, ratio=4 * y / x, response=z / (4 * y))


def forecast():
    # Half the failure probability for each bank family. Bounds round up.
    n, m = 2**24, 2**42
    local = sqrt(log(16 / 0.005) / (2 * n))
    outer = sqrt(20 * 4 / (0.005 * m))

    def upper(x):
        return ceil(x * 1e9) / 1e9

    return dict(
        local_trials_per_setting=n,
        echo_trials_per_setting=m,
        local_angle_error=upper(2 * asin(2 * sqrt(2) * local / exp(-16 * 32 / 5832))),
        echo_angle_error=upper(2 * asin(sqrt(2) * outer * 18 / exp(-32 / 5832))),
    )


def predictions(case):
    g = echo.H / (2 * echo.cuts.source.KAPPA)
    (a, b), (u, v) = case["order_shifts"], case["preload_shifts"]
    k = F(case["received_shift"])
    assert (a, b, u, v) == (-4, 1, 1, -1)
    rotations = [-2 * g * d * w for d, w in ((a, u), (b, v), (b, k))]
    # Set the first analyser axis midway between the two echo phases.
    # The two X returns now coincide exactly. Quote the Y response per
    # visibility, with the half difference convention of the proof.
    vx = echo.H**2 / 2
    psi = float(rotations[2]) / 2
    amplitudes = [-float(vx) * cis_exp(1j * t) for t in (-psi, psi)]
    assert amplitudes[0].real == amplitudes[1].real

    def components(z):
        return [round(z.real, 14), round(z.imag, 14)]

    local = [[[1, 0], components(cis_exp(1j * float(t)))] for t in rotations[:2]]
    echo_pair = [components(z) for z in amplitudes]
    fit = infer(*local, echo_pair)
    assert abs(fit["ratio"] - 1) < 1e-11 and abs(fit["response"] - 1 / 9) < 1e-11
    return dict(
        phase_changes_radians=list(map(str, rotations)),
        normalized_action_ratio=str(4 * rotations[1] / rotations[0]),
        one_way_gain=str(rotations[2] / (4 * rotations[1])),
        midpoint_control_per_visibility=echo_pair,
        forecast=forecast(),
    )


def record(full=False):
    case = preload(full)
    base = (echo.HERE / "record.json").read_bytes()
    tick = (echo.HERE.parent / "tick" / "record.json").read_bytes()
    assert echo.measure() == json.loads(base)
    prior = json.loads(tick)["cases"][0]
    assert prior["faces"] == [77348, 77458]
    readings = predictions(case)
    assert readings["phase_changes_radians"][0] == prior["readings"][0]["rotation"][0]
    return dict(
        release=echo.native.stock.m.RELEASE,
        run=echo.native.stock.m.RUN,
        manifest_sha256=echo.native.stock.m.PIN,
        shot=0,
        echo_sha256=sha256(base).hexdigest(),
        tick_sha256=sha256(tick).hexdigest(),
        preparation=case,
        readings=readings,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = record(args.full)
    if args.verify:
        assert result == json.loads((HERE / "record.json").read_bytes())
        print("Verified the charged preload, local phase shifts and return quadratures")
    else:
        print(json.dumps(result, indent=2))
