"""Read the star's native partner receipts and calibrate the weak analyzer on its three ports."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...row_12.closed_components.measure import (
    MANIFESTS,
    fetch_inputs,
    require,
    sharp_basis,
)
from ...row_13.released_field.frozen_aperture import Aperture
from ..spin_and_exchange.lifts import registered_float_turns

HERE = Path(__file__).resolve().parent
STAR_CERT = HERE.parents[1] / "row_13/released_field/hole-stars.json"
Q = [0, 1, 1, 1, 0, -3, -3]


def weak_meter():
    rotations, generators = registered_float_turns()
    lower = np.array([0, 1], dtype=complex)
    upper = np.array([1, 0], dtype=complex)
    turn = rotations[2, 3:, 3:]
    result = []
    for g in generators:
        projector = -g[3:, 3:]
        pulse = expm(1j * np.pi / 6 * g[3:, 3:])
        pole = float((lower @ projector @ lower).real)
        flip = float(abs(upper @ pulse @ lower) ** 2)
        require(
            abs(flip - np.sin(np.pi / 12) ** 2 * 4 * pole * (1 - pole)) < 1e-13,
            "Angular calibration",
        )
        other = np.eye(2) - projector
        require(
            abs(abs(upper @ expm(-1j * np.pi / 6 * other) @ lower) ** 2 - flip) < 1e-13,
            "Opposite port",
        )
        for meter in (projector, pulse):
            turned = turn @ meter @ turn.conj().T
            require(
                np.allclose(
                    (turn @ upper).conj() @ turned @ (turn @ lower),
                    upper @ meter @ lower,
                ),
                "Co-rotation",
            )
            require(
                np.allclose(
                    (turn @ lower).conj() @ turned @ (turn @ lower),
                    lower @ meter @ lower,
                ),
                "Co-rotation",
            )
        # The same port projector acts on the weak centre with any tip state of trace one.
        for tip in (
            np.diag([1, 0, 0, 0]),
            np.diag([0, 1, 0, 0]),
            np.diag([0, 0, 1, 0]),
            np.diag([0, 1 / 3, 1 / 3, 1 / 3]),
        ):
            joint = np.kron(np.outer(lower, lower), tip)
            require(
                abs(np.trace(joint @ np.kron(projector, np.eye(4))) - pole) < 1e-13,
                "Vacant or recoloured tip",
            )
        result.append([round(pole, 12), round(flip, 12)])
    return result


class Records:
    def __init__(self, path, name):
        self.name = name
        folder = path / name
        if name in MANIFESTS:
            m, raw = fetch_inputs(path, name)
            port_file = (folder / "material/ports.u8").read_bytes()
            require(
                sha256(port_file).hexdigest()
                == m["files"][name + "/material/ports.u8"]["sha256"],
                "Port hash",
            )
            self.ports = np.frombuffer(port_file, dtype="u1").reshape(-1, 3)
            self.rows = np.frombuffer(raw["rows.u8"], dtype="u1").reshape(-1, 48)
            self.elec = np.frombuffer(raw["electric.i8"], dtype="i1").reshape(-1, 8)
            self.nbr = np.frombuffer(raw["neighbors.u32"], dtype="<u4").reshape(-1, 3)
            self.back = np.frombuffer(raw["reverse.u8"], dtype="u1").reshape(-1, 3)
            self.ids = range(len(self.rows))
            self.shot = json.loads(raw["electric-summary.json"])["shot"]
        else:
            cut = Aperture(folder)
            self.rows, self.nbr, self.back, self.elec = (
                cut.rows,
                cut.nbr,
                cut.back,
                cut.electric,
            )
            self.ids = cut.ids
            self.ports = np.memmap(
                folder / "material/ports.u8", dtype="u1", mode="r"
            ).reshape(-1, 3)
            m = json.loads((folder / "manifest.json").read_bytes())
            self.shot = json.loads(
                (folder / "material/electric-summary.json").read_bytes()
            )["shot"]
        self.seed = m["seed"]
        self.manifest = sha256((folder / "manifest.json").read_bytes()).hexdigest()

    def settled(self, a):
        row, electric = self.rows[a], self.elec[a]
        born = int(row[2]) == 2
        initial = sharp_basis(int(row[0]), int(self.ids[a]), self.seed, self.shot)
        val = (4 if electric[6] == 0 else 5) if born else initial
        require(Q[initial] == electric[5] and Q[val] == electric[6], "Native cut")
        return val

    def origin(self, a, booked):
        s = int(self.elec[a, 7])
        if not booked or s == -128:
            return a
        b, t = int(self.nbr[a, s]), int(self.back[a, s])
        require(self.elec[b, 7] == t and self.nbr[b, t] == a, "Exclusive booking")
        step = int(self.elec[a, 3]) - int(self.elec[a, s])
        require(
            step == Q[self.settled(b)] - Q[self.settled(a)]
            and self.elec[a, 4] == self.elec[a, s],
            "Forward and inverse",
        )
        return b

    def edges(self, a):
        for s in range(3):
            if self.elec[a, s] == -128:
                continue
            b, t = int(self.nbr[a, s]), int(self.back[a, s])
            require(
                self.nbr[b, t] == a
                and self.back[b, t] == s
                and self.elec[b, t] == -self.elec[a, s],
                "Facing edge",
            )
            yield s, b, t

    def birth_mate(self, a):
        # Read the signed service at the opposite owner without consulting the centre's mate slot.
        matches = [b for _, b, t in self.edges(a) if int(self.rows[b, 4 + t]) >> 4 == 1]
        require(len(matches) == int(self.rows[a, 2] == 2), "Strict-birth record")
        if matches:
            (b,) = matches
            require(
                self.nbr[a, int(self.rows[a, 3])] == b
                and {self.settled(a), self.settled(b)} == {4, 5},
                "Opposite weak tags",
            )
            return b
        return None


def census(records, centres, meter, booked):
    count, exits, ancestry, pole_rank, flip_rank = (
        Counter(),
        Counter(),
        Counter(),
        Counter(),
        Counter(),
    )
    examples = []

    def val(a):
        return records.settled(records.origin(a, booked))

    for h in centres:
        edges = list(records.edges(h))
        if len(edges) != 3:
            continue
        count["three_facing_gates"] += 1
        source = records.origin(h, booked)
        mate = records.birth_mate(source)
        if mate is not None:
            count["birth_control_facing_agrees_with_held_receipt"] += 1
        tips = [b for _, b, _ in edges]
        colours = [val(j) for j in tips]
        if val(h) != 5 or any(c not in (1, 2, 3) for c in colours):
            continue
        count["lower_weak_and_three_colours"] += 1
        count[
            "three_distinct_sharp_seed_colours"
            if len(set(colours)) == 3
            else "repeated_sharp_seed_colours"
        ] += 1
        ports = list(map(int, records.ports[h]))
        for ranks, index in [(pole_rank, 0), (flip_rank, 1)]:
            readings = [meter[p][index] for p in ports]
            ranks[str(readings.count(max(readings)))] += 1
        if mate is None:
            ancestry["no_strict_birth_for_central_stock"] += 1
        elif mate in [records.origin(b, booked) for b in tips]:
            ancestry["original_mate_stock_at_tip"] += 1
        elif mate in tips:
            ancestry["former_mate_address_now_holds_colour"] += 1
        else:
            ancestry["original_mate_address_outside_star"] += 1
        if len(examples) < 3:
            examples.append(
                dict(
                    centre=int(records.ids[h]),
                    tips=[int(records.ids[b]) for b in tips],
                    colours=colours,
                    ports=ports,
                )
            )
        for b in tips:
            for s, v, _ in records.edges(b):
                if v in [h, *tips] or val(v) != 0:
                    continue
                field = int(records.elec[b, s])
                if booked and records.elec[b, 7] == s:
                    field = int(records.elec[b, 3])
                # The star's gradient is supported exactly on the three central spokes.
                work = Fraction((field - 1) ** 2 - field**2, 18)
                exits[str(work)] += 1
    require(
        ancestry["original_mate_stock_at_tip"] == 0,
        "Strict birth outputs two weak stocks",
    )
    return dict(
        counts=dict(count),
        ancestry=dict(ancestry),
        polarization_max_tie=dict(pole_rank),
        weak_transition_max_tie=dict(flip_rank),
        legal_tip_exit_work=dict(exits),
        examples=examples,
    )


def run(archive):
    cert = json.loads(STAR_CERT.read_bytes())["level202_three_arm_witnesses"]
    meter = weak_meter()
    output = {}
    for name in [*MANIFESTS, "level202-r7904"]:
        records = Records(archive, name)
        if name in MANIFESTS:
            centres = range(len(records.rows))
        else:
            centres = [
                int(records.ids.searchsorted(w["centre"])) for w in cert.values()
            ]
            for a, w in zip(centres, cert.values(), strict=True):
                require(
                    records.ids[a] == w["centre"]
                    and sorted(int(records.ids[b]) for _, b, _ in records.edges(a))
                    == w["three_facing_tips"],
                    "Named region",
                )
        output[name] = dict(
            manifest_sha256=records.manifest,
            seed=records.seed,
            shot=records.shot,
            settled=census(records, centres, meter, False),
            booked=census(records, centres, meter, True),
        )
        if name.startswith("level202"):
            output[name]["named_controls"] = [
                dict(
                    centre=int(records.ids[h]),
                    settled_stocks=[
                        records.settled(j)
                        for j in [h, *[b for _, b, _ in records.edges(h)]]
                    ],
                    ports=list(map(int, records.ports[h])),
                )
                for h in centres
            ]
    return dict(
        protocol_sha256=sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        port_polarization_and_transition=meter,
        spheres=output,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run(args.archive)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        require(json.loads(path.read_bytes()) == receipt, "Changed receipt")
    for n, s in receipt["spheres"].items():
        print(
            n,
            *[
                (
                    stage,
                    s[stage]["counts"],
                    s[stage]["ancestry"],
                    s[stage]["legal_tip_exit_work"],
                )
                for stage in ("settled", "booked")
            ],
        )
