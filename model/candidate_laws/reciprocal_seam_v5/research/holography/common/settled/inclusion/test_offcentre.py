"""Independent checks of ticket restrictions, the link, and the signed reading."""

import json
from math import acos, cos, log, pi, sin, sqrt, tan
from pathlib import Path

import numpy as np

from ..journey.test_readings import assert_same
from . import offcentre as o


def receipt():
    return json.loads(Path(__file__).with_name("offcentre.json").read_text())


def test_same_word_in_every_ball():
    d = receipt()
    # The digest of the drawn tickets is compared after the numbers of the record.
    out = o.run()
    tickets = [x.pop("ticket_table_sha256") for x in (out, d)]
    assert_same(out, d)
    assert tickets[0] == tickets[1]
    assert len(d["inclusions"]) == 24
    words = np.array(
        [0] + [o.pack(i, j, x) for i in (0, 1) for j in range(o.T) for x in range(3)]
    )
    assert len(np.unique(words)) == 1 + 2 * o.T * 3 and max(words) < 2**16
    classes = {}
    for name, r in d["cuts"].items():
        cut = r["tickets"]
        public = np.array([o.restrict(int(w), cut) for w in words])
        classes[name] = public
        assert len(np.unique(public)) == 1 + sum(cut) * 3
        centre = np.array(r["centre"])
        angle = r["measured_aperture"]
        for j, cell in enumerate(d["cells"]):
            point = np.array(cell["controller_point"])
            sep = acos(float(np.clip(centre @ point, -1, 1)))
            threshold = (cos(sep) - cos(angle)) / (sin(angle) * point[0])
            assert abs(max(0, threshold) - cut[j] / o.T) <= 0.5 / o.T
    for a, b in d["inclusions"]:
        cut = d["cuts"][a]["tickets"]
        back = np.array([o.restrict(int(w), cut) for w in classes[b]])
        assert np.array_equal(back, classes[a])
        assert d["cuts"][a]["TV"] <= d["cuts"][b]["TV"]


def test_physical_bit_chain():
    # Every bit restores T and starts with H empty. The same proof
    # composes for all 16-bit payloads without feedback from any cut.
    p = o.path.p
    for bit in (0, 1):
        v = p.ket([0, 1, 0])
        if not bit:
            v = p.apply(v, (1, 2), 2, field=-1)
        for answer in (bit, 0):
            v = p.apply(v, (0, 1), 2, field=-2)
            o.journal.close(p.position(v, 0), answer)
        if not bit:
            v = p.apply(v, (1, 2), 2, field=-1)
        o.journal.close(abs(v), p.ket([0, 1, 0]))


def test_activation_first_slots_and_null_control():
    data = receipt()
    for j, side in enumerate(o.CELLS):
        for k in (6, 8):
            row = data["cuts"][f"{side}_pi_{k}"]
            flux = (-1) ** j * tan(pi / (2 * k)) / sqrt(2)
            o.journal.close(row["ideal_weighted_flux"], flux)
            assert (
                abs(row["activation_slope"] - flux)
                < row["activation_width"] + 0.5 / o.T
            )
            assert abs(row["entropy_slope"] - row["gate_slope"]) < row["entropy_width"]
            assert (
                row["sign_odd_bounds"][0] <= log(2) * flux <= row["sign_odd_bounds"][1]
            )
        a, b = data["first_disclosures"][side][j]["samples"]
        for signs, counts in enumerate((a, b)):
            small, big = [data["cuts"][f"{side}_pi_{k}"] for k in (8, 6)]
            assert counts[0] == sum(small["disclosed_counts"][signs][j])
            assert counts[0] + counts[1] == sum(big["disclosed_counts"][signs][j])
    for name in ("origin", "enclosing"):
        row = data["cuts"][name]
        assert row["gate_slope"] == row["TV_without_program_ticket"] == 0
        assert row["TV"] > 0
        assert abs(row["entropy_slope"]) <= row["entropy_width"]
