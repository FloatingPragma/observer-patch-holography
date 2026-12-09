"""Read the same tag on two independent ports of receiver 249."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....electric import ElectricField, swap_term
from ...row_27.tagged_clock_survey.material_scattering import experiment as original

HERE = Path(__file__).resolve().parent
TAPS = [(251, 249), (254, 249)]
TAG = (248, 251, 1, 4)
PILOT = (254, 242, 0, 1)
CONTACT = (203, 200)
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def acquire(folder):
    raw = (folder / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("wrong run manifest")
    directory = folder / "material"

    def read(name, dtype, width):
        return np.memmap(directory / name, mode="r", dtype=dtype).reshape(-1, width)

    peers = read("neighbors.u32", "<u4", 3)
    reverse = read("reverse.u8", "u1", 3)
    rows = read("rows.u8", "u1", 48)
    electric = read("electric.i8", "i1", 8)
    core = read("core-mask.u8", "u1", 1)
    keys = read("keys.u64", "<u8", 1)
    owners = set()
    for first in range(3):
        u, slot = 249, first
        visited = []
        while u not in visited:
            visited.append(u)
            if len(visited) > 6:
                raise ValueError("incident face longer than six")
            v, back = int(peers[u, slot]), int(reverse[u, slot])
            if int(peers[v, back]) != u:
                raise ValueError("nonreciprocal slot")
            u, slot = v, (back + 1) % 3
        if (u, slot) != (249, first):
            raise ValueError("face closure")
        owners.update(visited)
    return {
        str(u): dict(
            key=int(keys[u, 0]),
            neighbors=peers[u].tolist(),
            reverse=reverse[u].tolist(),
            ports=rows[u, 4:7].tolist(),
            load=int(rows[u, 1]),
            electric=electric[u].tolist(),
            core=int(core[u, 0]),
        )
        for u in sorted(owners)
    }


def bench(rows, chart):
    faces, enabled = [], []
    flux = {(a, b): v for a, b, v in chart["electric"]}
    for first in range(3):
        u, slot = 249, first
        cycle = []
        added = {}
        admissible = True
        while u not in cycle:
            cycle.append(u)
            r = rows[str(u)]
            v, back = r["neighbors"][slot], r["reverse"][slot]
            s = rows[str(v)]
            assert s["neighbors"][back] == u and s["reverse"][back] == slot
            live = bool(
                r["core"]
                and s["core"]
                and r["ports"][slot] >> 4 != 3
                and s["ports"][back] >> 4 != 3
            )
            admissible &= live
            if live:
                f = r["electric"][slot]
                assert f == -s["electric"][back] and f != -128
                added[min(u, v), max(u, v)] = f if u < v else -f
            u, slot = v, (back + 1) % 3
        assert (u, slot) == (249, first)
        if admissible:
            for edge, value in added.items():
                assert flux.get(edge, value) == value
                flux[edge] = value
        faces.append(cycle)
        enabled.append(admissible)
    assert enabled == [True, False, True] and set(faces[2]) == set(chart["faces"][0])
    assert len(set(faces[0]) & set(chart["faces"][0])) == 2
    ear = rows["249"]
    assert all(
        ear["electric"][6] != rows[str(v)]["electric"][6] for v in ear["neighbors"]
    )
    assert all(
        (rows[str(u)]["load"], rows[str(u)]["electric"][6]) == pair
        for u, pair in [(254, (0, 0)), (242, (1, 1))]
    )
    return faces, enabled, flux


def observe(raw, faces, launch, exchange):
    field = ElectricField(raw, raw, faces=faces)
    if launch:
        a, b, first, second = launch
        field.apply_term(a, b, swap_term(first, second, field.read(a, b)))

    def taps():
        return tuple(field.read(a, b) for a, b in TAPS)

    field.step()
    front = taps()
    field.step()
    incident = field.read(*CONTACT)
    if exchange:
        field.apply_term(*CONTACT, swap_term(5, 1, incident))
    field.step()
    post = taps()
    field.step()
    return incident, (front, post, taps())


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def run(folder=None):
    if not __debug__:
        raise RuntimeError("run the enrolled instrument checks with assertions enabled")
    chart, nodes, edges, words, _, _, _ = original.meter.chamber(None)
    rows = json.loads((HERE / "three_incident_faces.json").read_text())
    if folder is not None and acquire(folder) != rows:
        raise ValueError("wrong instrument snapshot")
    assert chart["manifest_sha256"] == PIN
    faces, admitted, base = bench(rows, chart)
    optics = chart["faces"] + [faces[0]]
    original_table, _ = original.read_table(chart, nodes, edges, words)
    vectors = None
    for i, (_, values) in enumerate(words):
        raw = base.copy()
        for (u, v), f in zip(edges, values, strict=True):
            a, b = nodes[u], nodes[v]
            raw[min(a, b), max(a, b)] = f if a < b else -f
        records = {
            (pulse, stock): observe(raw, optics, pulse, stock)
            for pulse in (None, TAG, PILOT)
            for stock in (0, 1)
        }
        assert records[None, 0][0] == original_table[i][0, 0][2]
        assert records[TAG, 0][0] == original_table[i][1, 0][2]
        direct = tuple(
            difference(a, b) for a, b in zip(records[TAG, 0][1], records[None, 0][1])
        )
        pilot = tuple(
            difference(a, b) for a, b in zip(records[PILOT, 0][1], records[None, 0][1])
        )
        kick = tuple(
            difference(a, b) for a, b in zip(records[TAG, 1][1], records[TAG, 0][1])
        )
        for pulse in (None, PILOT):
            assert kick == tuple(
                difference(a, b)
                for a, b in zip(records[pulse, 1][1], records[pulse, 0][1])
            )
        if vectors is not None:
            assert (direct, pilot, kick) == vectors
        vectors = (direct, pilot, kick)
    assert direct[0] == (Q(1, 9), 0) and pilot[0] == (0, Q(1, 9)) and kick[0] == (0, 0)
    assert det(direct[0], pilot[0]) == Q(1, 81)
    old_bytes = (original.HERE / "result.json").read_bytes()
    old = json.loads(old_bytes)
    assert old["manifest_sha256"] == PIN and Q(old["contact_to_next_far_gain"]) == Q(
        4, 9
    )
    coeff = [det(s, d) / Q(4, 9) for s, d in zip(kick, direct, strict=True)]
    assert coeff[1] == Q(11, 243)

    def pairs(x):
        return [[str(a), str(b)] for a, b in x]

    def scaled_band(band, coefficient):
        # Retain the outward rounding of the prior count and analytic bounds.
        lo = (Q(str(band[0])) * coefficient * 10**12).__floor__()
        hi = (Q(str(band[1])) * coefficient * 10**12).__ceil__()
        return [lo / 10**12, hi / 10**12]

    effects = {}
    for t in ("120", "540"):
        held = old["held"][t]
        equal = old["equal_energy_controls"][t]
        effects[t] = {}
        for step, k in [(3, 1), (4, 2)]:
            c = coeff[k]
            assert c > 0
            effects[t][str(step)] = dict(
                held_prediction=scaled_band(held["far_field_contrast"], c),
                transferred_interval_99=scaled_band(held["field_from_counts_99"], c),
                equal_energy_prediction=scaled_band(equal["far_field_contrast"], c),
            )
    return dict(
        release=chart["release"],
        run=chart["run"],
        manifest_sha256=PIN,
        enrolled_source_words=len(words),
        previous_scatter_receipt_sha256=sha256(old_bytes).hexdigest(),
        incoming_taps=TAPS,
        incident_faces=faces,
        complete=admitted,
        charged_contact=CONTACT,
        original_and_pilot_front_determinant="1/81",
        direct=pairs(direct),
        independent_pilot=pairs(pilot),
        full_minus_parked_exchange=pairs(kick),
        face_advances=[1, 3, 4],
        determinant_to_original_flux=list(map(str, coeff)),
        source_comparisons=effects,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.loads(json.dumps(run(args.run_directory)))
    if args.verify:
        if output != json.loads((HERE / "result.json").read_text()):
            raise ValueError("receipt mismatch")
        print(
            "Verified the two incoming ports, source-dependent late mix and independent pilot."
        )
    else:
        print(json.dumps(output, indent=2))
