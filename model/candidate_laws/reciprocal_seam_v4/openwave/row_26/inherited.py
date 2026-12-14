"""Reconstruct two unchanged booked comparisons and distinguish a one-edge release."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ....reciprocal_seam import candidate as parent
from ....reciprocal_seam.electric import swap_term
from ... import candidate, dynamics

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.parents[3] / "reciprocal_seam/openwave"
PUMP = SOURCE / "row_26/catalogue_source/stress/total/retained/ledger/pump"
CONTACT = SOURCE / "row_27/catalogue_link/geometry/rates/contact"
PIN = (
    "f3dbeb75cc2c0ab6a142969e229987ca65465783f61ccb3e3f793d68e11a0b5f",
    "9bfafca92114b3ed5c82de7e820469c4a58cdae96f58c472e18aa9efd06fb341",
    "0faa24f6e8a95e83e35fc8077fce15ce9bb533f3c50f3ed21fe860b81f1acf16",
)
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def receipt(folder, digest):
    raw = (folder / "readings.json").read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Changed parent evidence")
    d = json.loads(raw)
    assert d["manifest_sha256"] == MANIFEST
    assert d["release"] == "20261203-electric-seams-v1" and d["run"] == "level202-r7904"
    return d


def meter(station):
    d = list(map(Q, station["first"]))
    r = list(map(Q, station["unit_reply"]))
    assert sum(d) == sum(r) == 0 and r == [Q(1, 171), 0, -Q(1, 171)]
    norm = sum(x * x for x in d)
    a = sum(x * y for x, y in zip(d, r, strict=True)) / norm
    b = (d[0] * r[1] - d[1] * r[0]) / norm
    assert (a, b) == (Q(station["dot"]), Q(station["area"]))
    for coefficient, key in ((a, "lag"), (b, "turn")):
        assert all(value * coefficient > 0 for value in station[key])
    return [str(a), str(b), str(norm * (a * a + 3 * b * b))]


def released(edge):
    a, b = edge
    # Fresh isolated calibration with one colour and one upper, no transverse drive.
    t = swap_term(1, 4, 0)
    s = dynamics.Sector([(a, b)], {a: 1, b: 4}, [0])
    assert s.fluxes[s.words.index((t.left, t.right))] == (t.flux,)
    return dict(
        owners=edge,
        booked_flux=t.flux,
        probability_after_one_release_count=round(float(s.distribution(1)[(4, 1)]), 12),
    )


def run(replay=False):
    assert candidate.BOOKED_PROTOCOL
    assert all(candidate.PARAMETERS[k] == val for k, val in parent.PARAMETERS.items())
    data = [
        receipt(d, h)
        for d, h in zip((PUMP, CONTACT, CONTACT / "paired"), PIN, strict=True)
    ]
    pump, _, paired = data
    assert paired["parent_sha256"] == PIN[1]
    if replay:
        from ....reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.paired import (
            read,
        )

        for module, record in zip((read.pump, read.c, read), data, strict=True):
            assert module.run() == record

    def paid(row):
        i, o = (Q(row[k + "_to_field"]) for k in ("inside", "outside"))
        assert i + o == Q(row["field"])
        return [str(i), str(o)]

    paths = [paid(t["history"][-1]) for t in pump["paths"]]
    assert sum(Q(t["weight"]) for t in pump["paths"]) == 1
    x, z, y = map(Q, pump["second_moments"])
    energy = (12 * x + 2 * y - 4 * z) / 36
    assert all(Q(i) + Q(o) == energy for i, o in paths)
    return dict(
        release=pump["release"],
        run=pump["run"],
        manifest_sha256=MANIFEST,
        parent_sha256=list(PIN),
        payments=paths,
        local_control=paid(pump["controls"][0]),
        energy=str(energy),
        reply_interval=paired["first_changed_component"],
        codes=[
            {str(s["owner"]): meter(s) for s in code["stations"]}
            for code in paired["codes"]
        ],
        separate_pair=released(paired["face_77340"]["positive_exchanges"][0]),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    print(json.dumps(run(parser.parse_args().replay), indent=2))
