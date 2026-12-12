"""Active two-way signal between the plates of the first charged cut."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import atanh, cos, sqrt
from pathlib import Path
from struct import Struct

from model.candidate_laws.reciprocal_seam.electric import swap_term

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.cuts import (
    native,
    read as cuts,
)

HERE = Path(__file__).resolve().parent
S = (1360241572, 1360241575)
R = (1360241240, 1360241243)
HELPER = 1360241242
DIGEST = "5c9bfd8c0ec24e86d11e2215a3a46cb3dfd7558298276955c76eeb01f24ef664"
H = F(1, 3)


def prepare(full=False):
    data = native.sample(full)
    extra = json.loads((HERE / "helper.json").read_bytes())
    assert list(extra) == ["275366", "275389"]
    assert sha256(bytes.fromhex("".join(extra.values()))).hexdigest() == DIGEST
    for number, text in extra.items():
        i, block, pos = int(number), bytes.fromhex(text), 0
        data[i] = {}
        for name, fmt in native.FORMATS.items():
            parser = Struct(fmt)
            data[i][name] = parser.unpack_from(block, pos)
            if full:
                path = native.stock.m.ARCHIVE / native.stock.m.RUN / "material" / name
                with path.open("rb", buffering=0) as f:
                    f.seek(i * parser.size)
                    assert f.read(parser.size) == block[pos : pos + parser.size]
            pos += parser.size
        assert pos == len(block) and data[i]["core-mask.u8"] == (1,)
        assert data[i]["rows.u8"][47] == 1
    catalogue = cuts.source.source_data()
    c = cuts.case(data, catalogue, cuts.CASES[0])
    assert c == json.loads((native.HERE / "record.json").read_bytes())["cases"][0]
    assert c["charged"]["work"] == "1/12"
    inside = set(c["inside"])
    rows, addr, _ = native.links(data, inside | {HELPER})
    assert {y for x, y in addr if x == HELPER} == {R[1]}
    assert set(S) <= inside and not inside.intersection((*R, HELPER))
    assert any((t[0], t[3]) == (S[0], R[0]) for t in c["cut"])
    assert R[1] in [t[3] for t in c["cut"]]
    labels = {x: native.label(x, row) for x, row in rows.items()}

    def write(x, y):
        z = swap_term(labels[x], labels[y])
        labels[x], labels[y] = z.left, z.right
        return z.flux

    for x, _, _, y, _, _ in c["cut"]:
        assert write(x, y) == 1
    assert swap_term(*(labels[x] for x in R)).flux == 0
    assert write(R[1], HELPER) == 1
    launch, reply = write(*S), write(*R)
    assert (launch, reply) == (-4, 1)
    patch = catalogue[1][c["row"]]
    assert patch["taps"][6][:6] == addr[S] and patch["taps"][23][:6] == addr[R[::-1]]
    assert patch["ids"][:4] == [77348, 77458, 77339, 77352]
    assert patch["corners"][:4] == [6, 6, 114, 6] and patch["complete"]
    faces = list(zip(patch["left"], patch["right"], strict=True))
    assert faces[6] == (1, 3) and faces[23] == (2, 3)
    assert all(0 <= x < 4 for edge in faces if set(edge) & {1, 3} for x in edge)
    assert all(b >= 0 for a, b in faces if a < 4)
    return patch, dict(
        sender=addr[S],
        relay=addr[R],
        primer=addr[R[1], HELPER],
        source_write=launch,
        reply_write=reply,
    )


def step(p, e, flux):
    # Only the local cones identified in prepare are read.
    edges = list(zip(p["left"], p["right"], strict=True))
    f = flux.copy()
    for (x, y), z in zip(edges, e, strict=True):
        f[x] -= H * z
        if y >= 0:
            f[y] += H * z
    b = [v * 6 / k for v, k in zip(f, p["corners"], strict=True)]
    return [
        z + H * (b[x] - (b[y] if y >= 0 else 0))
        for (x, y), z in zip(edges, e, strict=True)
    ], f


def sharp(p, launch, enabled=True):
    # Common terminal and primer gradients persist. Both probe edges are off-cut.
    e = list(map(F, p["e"]))
    e[6] += launch
    u, f = step(p, e, [F(0)] * len(p["ids"]))
    seen = -u[23]  # Oriented 1240 to 1243, opposite the patch dart.
    answer = int(enabled and seen < F(22, 171))
    out = u.copy()
    out[23] -= answer
    back, _ = step(p, out, f)
    return dict(
        sender=list(map(str, [e[6], u[6], back[6]])),
        relay=list(map(str, [-e[23], seen])),
        reply=answer,
    )


def coherent(blank, pulse):
    # First splitter after one comparison. No readout required at that time.
    angles = [(1 + 2 * F(row["relay"][1])) / 108 for row in (blank, pulse)]
    x, y = angles
    assert 0 < y < x < 1
    # The positive echo magnitude is visibility * sin((x+y)/2) sin((x-y)/2) / 9.
    u, v = (x + y) / 2, (x - y) / 2
    lower = (1 - F(32, 2 * 54**2)) * (u - u**3 / 6) * (v - v**3 / 6) / 9
    upper = u * v / 9
    assert F(529, 10**8) < lower < upper < F(533, 10**8)
    return dict(
        phase_radians=list(map(str, angles)),
        interaction_per_visibility=[0, 0, 0, round((cos(x) - cos(y)) / 18, 14)],
        magnitude_bounds=[0.00000529, 0.00000533],
        trials_per_arm_forecast=2**52,
        failure_upper=round(16 * 40 / (2**52 * (5e-6) ** 2), 10),
    )


def geometry():
    # Supplied clock and radius identifications for the consistency test.
    a, b = sqrt(1 / 6), sqrt(7) / 6
    gap = atanh(b) - atanh(a)
    hl = (1 / a - 1 / b) * gap
    product = F(1, 12) * H
    required = product / hl
    ratio = required * 2 * 137.036
    j = 1 - (b - a) / gap
    tau = (
        2
        * (ratio - 1)
        / (a * b + j + sqrt((a * b + j) ** 2 + 4 * a * b * j * (ratio - 1)))
    )
    assert abs((1 + a * b * tau) * (1 + j * tau) - ratio) < 1e-9
    return dict(
        WT=str(product),
        round_HL=round(hl, 12),
        required_gamma=round(required, 10),
        illustrative_multiple=round(ratio, 9),
        nonround_tau=round(tau, 9),
    )


def measure(full=False):
    p, setup = prepare(full)
    blank, pulse, off = [
        sharp(p, q, allow)
        for q, allow in [
            (0, True),
            (setup["source_write"], True),
            (setup["source_write"], False),
        ]
    ]
    assert blank["reply"] == 0 and pulse["reply"] == 1
    assert F(pulse["sender"][2]) - F(off["sender"][2]) == H**2
    return dict(
        release=native.stock.m.RELEASE,
        run=native.stock.m.RUN,
        manifest_sha256=native.stock.m.PIN,
        shot=0,
        cut_sha256=native.DIGEST,
        extra_sha256=DIGEST,
        apparatus=setup,
        sharp=dict(blank=blank, pulse=pulse, blocked=off),
        coherent=coherent(blank, pulse),
        geometry_control=geometry(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure(args.full)
    if args.verify:
        assert result == json.loads((HERE / "record.json").read_bytes())
        print("Verified both echo protocols on 77348–77458")
    else:
        print(json.dumps(result, indent=2))
