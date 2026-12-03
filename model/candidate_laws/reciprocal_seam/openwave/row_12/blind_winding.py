"""Predict balanced ownership cuts from independently selected matter, then test their field dynamics."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import log, sin, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ...electric import ElectricField, swap_term, CHARGE_THIRDS
from ...particles.standard_model.quark_channels import ANGLE, sheet

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "blind-winding-protocol.json"
PREDICTION = HERE / "blind-winding-prediction.json"
RECEIPT = HERE / "blind-winding-field.json"
SELECTION = HERE / "blind-endpoint-predictions.json"
ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"
)


def check(value, condition):
    if not value:
        raise ValueError(condition)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def edge(a, b):
    return (min(a, b), max(a, b))


class CoreBoundary(Exception):
    """A fixed measurement aperture touches the halo."""


class Chart:
    def __init__(self, archive, manifest_hash):
        manifest = archive / "manifest.json"
        check(digest(manifest) == manifest_hash, "Run manifest changed")
        spec = json.loads(manifest.read_bytes())
        self.arrays = {}
        for key, dtype, width in [
            ("neighbors.u32", "<u4", 3),
            ("reverse.u8", "u1", 3),
            ("core-mask.u8", "u1", 1),
            ("keys.u64", "<u8", 1),
        ]:
            filename = archive / "material" / key
            entry = spec["files"][spec["run"] + "/material/" + key]
            check(
                filename.stat().st_size == entry["bytes"], "Native array size changed"
            )
            self.arrays[key] = np.memmap(filename, dtype=dtype, mode="r").reshape(
                -1, width
            )
        self.graph = self.arrays["neighbors.u32"]
        self.back = self.arrays["reverse.u8"]
        self.faces = {}

    def follow(self, row, slot):
        peer = int(self.graph[row, slot])
        back = int(self.back[row, slot])
        if (
            not self.arrays["core-mask.u8"][row, 0]
            or not self.arrays["core-mask.u8"][peer, 0]
        ):
            raise CoreBoundary
        check(
            self.graph[peer, back] == row and self.back[peer, back] == slot,
            "Peer or reverse slot mismatch",
        )
        return peer, back

    def face(self, row, slot):
        if (row, slot) in self.faces:
            return self.faces[row, slot]
        start = (row, slot)
        path = []
        while (row, slot) not in path:
            check(len(path) < 6, "Invalid polygon length")
            path.append((row, slot))
            row, reverse = self.follow(row, slot)
            slot = (reverse + 1) % 3
        check((row, slot) == start and len(path) in (5, 6), "Open polygon")
        # Recover precisely the same directed edges using the inverse successor.
        row, slot = start
        reversed_path = []
        for _ in path:
            reversed_path.append((row, slot))
            row, slot = self.follow(row, (slot - 1) % 3)
        check(
            (row, slot) == start and reversed_path == [path[0], *reversed(path[1:])],
            "Reverse polygon disagrees",
        )
        ix = min(
            range(len(path)),
            key=lambda i: (int(self.arrays["keys.u64"][path[i][0], 0]), path[i][1]),
        )
        fixed = tuple(path[ix:] + path[:ix])
        for point in fixed:
            self.faces[point] = fixed
        return fixed

    def cut(self, region):
        links = {}
        for row in region:
            for slot in range(3):
                peer, rev = self.follow(row, slot)
                if peer in region:
                    continue
                before = self.face(peer, rev)
                after = self.face(row, slot)
                check(before not in links and before != after, "Branched cut")
                links[before] = (after, row, peer)
        start = here = min(links)
        walk = []
        for _ in range(len(links)):
            here, a, b = links[here]
            walk.append((a, b))
        check(
            here == start and len(set(walk)) == len(links),
            "Cut omits a boundary crossing",
        )
        return walk

    def prepare(self, source, receiver, port):
        peer, reverse = self.follow(source, port)
        check(peer == receiver, "Booking does not follow native gate")
        first = self.face(source, port)
        second = self.face(receiver, reverse)
        groups = [(first,), (first, second)]
        expanded = set(groups[1])
        for face in groups[1]:
            for row, slot in face:
                peer, t = self.follow(row, slot)
                try:
                    expanded.add(self.face(peer, t))
                except CoreBoundary:
                    continue
        groups.append(tuple(sorted(expanded)))
        near = min(int(x) for x in self.graph[receiver] if x != source)
        bypass = min(
            r for f in groups[1] for r, s in f if r not in (receiver, source, near)
        )
        regions = {
            "receiver": [receiver],
            "enlarged": [receiver, near],
            "source": [source],
            "both": [source, receiver],
            "bypass": [bypass],
        }
        cuts = {key: self.cut(region) for key, region in regions.items()}
        faces = [[[r for r, s in face] for face in group] for group in groups]
        return {
            "regions": regions,
            "ordered_boundary_copies": cuts,
            "face_apertures": faces,
        }


def normalized_rows(selection):
    """Extract pre-exchange enrollment and stock reads from the frozen selection receipt."""
    candidates = []
    for w in selection["admissions"]:
        src, dst = w["source"], w["receiver"]
        charges = []
        for home in (src, dst):
            colours, lower = home["colour_ports"], home["lower_weak_port"]
            check(
                len(set(colours)) == 3 and lower not in colours,
                "Unbalanced owner stock filling",
            )
            port = home["gate_port"]
            charges.append(1 if port in colours else -3 if port == lower else 0)
        check(charges == w["gate_charges_thirds"], "Independent mouth charge differs")
        check(
            charges[0] - charges[1] == w["predicted_receiver_change_thirds"],
            "Wrong prospective signed lift",
        )
        candidates.append((src["row"], dst["row"], src["slot"], *charges))
    return candidates


def predict(selection_path, archive):
    selection = json.loads(selection_path.read_bytes())
    chart = Chart(archive, selection["native_manifest_sha256"])
    rows = sorted(normalized_rows(selection))
    witnesses = {}
    rejected = []
    for a, b, slot, qa, qb in rows:
        delivery = qa - qb
        tag = "fractional" if delivery % 3 else "zero" if delivery == 0 else "whole"
        if tag == "whole" or tag in witnesses:
            continue
        try:
            geometry = chart.prepare(a, b, slot)
        except CoreBoundary:
            rejected.append(
                {
                    "source_row": a,
                    "receiver_row": b,
                    "kind": tag,
                    "reason": "incomplete native chart",
                }
            )
            continue
        expected = {
            key: str(F(delivery * (int(b in cells) - int(a in cells)), 3))
            for key, cells in geometry["regions"].items()
        }
        witnesses[tag] = {
            "source_row": a,
            "receiver_row": b,
            "source_slot": slot,
            "before_material_thirds": [qa, qb],
            "predicted_turns_after_booking": expected,
            **geometry,
        }
    return {
        "protocol_sha256": digest(PROTOCOL),
        "selection_sha256": digest(selection_path),
        "native_manifest_sha256": selection["native_manifest_sha256"],
        "candidates": len(rows),
        "refused_before_witness": rejected,
        "witnesses": witnesses,
    }


def matter(w, gates, weights, rng):
    a, b = w["before_material_thirds"]
    count = 262144
    bound = sqrt(2 * log(2 * 8 / 0.01) * float(weights @ weights) / count) / sin(ANGLE)
    results = {}
    for site, (opening, arrived) in [("source", (a, b)), ("receiver", (b, a))]:
        readings = {}
        for stage, q in [("opening", opening), ("delivered", arrived)]:
            labels = {1: [0, 1, 2], 0: [3], -3: [4]}[q]
            local = np.mean(
                np.diagonal(gates, axis1=1, axis2=2)[:, labels].imag, axis=1
            )
            counts = rng.binomial(count, (1 + local) / 2)
            charge = float(weights @ (2 * counts / count - 1) / sin(ANGLE))
            check(
                abs(charge - q / 3) < bound,
                "Independent material reader misses its calibrated charge",
            )
            readings[stage] = {
                "counts": counts.tolist(),
                "charge_over_e": charge,
            }
        difference = (
            readings["delivered"]["charge_over_e"]
            - readings["opening"]["charge_over_e"]
        )
        results[site] = {
            "stages": readings,
            "owner_charge_over_e": difference,
        }
    return {
        "shots_per_port": count,
        "simultaneous_charge_radius_99": bound,
        "owner_difference_radius_99": 2 * bound,
        "owners": results,
    }


def incidence(edges, faces):
    pos = {e: i for i, e in enumerate(edges)}
    c = np.zeros((len(edges), len(faces)), dtype=object)
    for j, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            c[pos[edge(a, b)], j] = 1 if a < b else -1
    return c


def solver(c, opening, d):
    # Common-denominator integer recurrence for the electric field with B(0)=0.
    prev = np.array(opening, dtype=object)
    now = d * d * prev - c @ (c.T @ prev)
    for _ in range(1, d):
        prev, now = now, 2 * d * d * now - c @ (c.T @ now) - d**4 * prev
    return [F(v, d ** (2 * d)) for v in now]


def stationary_dressing(c, opening):
    # Remove all active face circulation. These changes have zero owner divergence.
    cs = sp.Matrix(c.tolist())
    initial = sp.Matrix(opening)
    coeff = (cs.T * cs).inv() * (cs.T * initial)
    static = initial - cs * coeff
    check(cs.T * static == sp.zeros(cs.cols, 1), "Incorrect curl-free field")
    return [F(v) for v in static]


def read_cuts(field, w):
    readings = {}
    for label, crossings in w["ordered_boundary_copies"].items():
        values = [field.read(a, b) for a, b in crossings]
        check(
            all(
                field.read(b, a) == -v
                for (a, b), v in zip(crossings, values, strict=True)
            ),
            "Facing electrodes disagree",
        )
        turn = sum(values, F()) / 3
        check(
            turn == F(field.enclosed(w["regions"][label]), 3),
            "Ordered cut / native enclosure disagree",
        )
        readings[label] = str(turn)
    return readings


def panel(w):
    donor = w["source_row"]
    receiver = w["receiver_row"]
    qa, qb = w["before_material_thirds"]
    words = {-3: 5, 0: 4, 1: 1}
    term = swap_term(words[qa], words[qb])
    check(
        CHARGE_THIRDS[term.left] == qb and CHARGE_THIRDS[term.right] == qa,
        "Swap does not deliver stocks",
    )
    observed = []
    for faces in w["face_apertures"]:
        edge_set = {
            edge(a, b) for cut in w["ordered_boundary_copies"].values() for a, b in cut
        }
        edge_set.update(
            edge(a, b)
            for face in faces
            for a, b in zip(face, face[1:] + face[:1], strict=True)
        )
        edges = sorted(edge_set)
        c = incidence(edges, faces)
        initial = ElectricField(edges, faces=faces)
        check(
            all(v == "0" for v in read_cuts(initial, w).values()),
            "Nonzero opening perimeter",
        )
        initial.apply_term(donor, receiver, term)
        opening = [initial.read(*e) for e in edges]
        turns = w["predicted_turns_after_booking"]
        check(
            read_cuts(initial, w) == turns,
            "Booking does not produce predicted enclosure",
        )
        static = stationary_dressing(c, opening)
        initial_support = {i for i, v in enumerate(opening) if v}
        settings = []
        for d in (3, 6, 12):
            native = ElectricField(
                edges, dict(zip(edges, opening, strict=True)), faces=faces
            )
            flipped = ElectricField(
                edges,
                dict(zip(edges, opening, strict=True)),
                faces=[f[::-1] for f in faces],
            )
            dressed = ElectricField(
                edges, dict(zip(edges, static, strict=True)), faces=faces
            )
            h = F(1, d)
            for _ in range(d):
                native.step(h)
                flipped.step(h)
                dressed.step(h)
                check(
                    read_cuts(native, w) == read_cuts(dressed, w) == turns,
                    "Lost predicted turn under continuation",
                )
            values = [native.read(*e) for e in edges]
            check(
                values == solver(c, opening, d),
                "Independent held-out recurrence differs",
            )
            check(
                values == [flipped.read(*e) for e in edges],
                "Face orientation changes electric prediction",
            )
            check(
                static == [dressed.read(*e) for e in edges],
                "Curl-free dressing was not stationary",
            )
            budget = sum(v * v for v in values)
            fraction = (
                (
                    sum(v * v for i, v in enumerate(values) if i not in initial_support)
                    / budget
                )
                if budget
                else None
            )
            settings.append(
                {
                    "step": str(h),
                    "held_out_time": "1",
                    "booked_edge_thirds": str(native.read(donor, receiver)),
                    "nonzero_seams": sum(v != 0 for v in values),
                    "off_opening_electric_square_fraction": round(float(fraction), 8)
                    if fraction is not None
                    else None,
                    "matches_parked_opening": values == opening,
                    "matches_reversible": True,
                    "all_seams_thirds": [str(v) for v in values],
                    "enclosing_turns": read_cuts(native, w),
                }
            )
            for _ in range(d):
                native.step(h, inverse=True)
            check(
                [native.read(*e) for e in edges] == opening
                and all(v == 0 for v in native._magnetic.values()),
                "Inverse field mismatch",
            )
            undo = swap_term(term.left, term.right, native.read(donor, receiver))
            native.apply_term(donor, receiver, undo)
            check(
                undo.left == words[qa]
                and undo.right == words[qb]
                and all(native.read(*e) == 0 for e in edges),
                "Inverse exchange mismatch",
            )
        # Start with a separately injected circulation on the first face and no endpoints.
        pulse = ElectricField(
            edges, dict(zip(edges, c[:, 0], strict=True)), faces=faces
        )
        check(
            all(v == "0" for v in read_cuts(pulse, w).values()),
            "Circulation blank changed a charge",
        )
        pulse.step(F(1, 3))
        check(
            any(pulse.read(*e) != v for e, v in zip(edges, c[:, 0], strict=True)),
            "Stopped source-free field step",
        )
        check(
            all(v == "0" for v in read_cuts(pulse, w).values()),
            "Final circulation blank changed a charge",
        )
        observed.append(
            {
                "face_count": len(faces),
                "edges": edges,
                "opening_field_thirds": opening,
                "same_charge_curl_free_thirds": [str(v) for v in static],
                "settings": settings,
            }
        )
    return observed


def run(p):
    gates, weights, _, _ = sheet()
    rng = np.random.default_rng(2026120348)
    check(digest(PROTOCOL) == p["protocol_sha256"], "Changed preregistration")
    cases = {}
    for key in ("fractional", "zero"):
        if key not in p["witnesses"]:
            continue
        w = p["witnesses"][key]
        cases[key] = {
            "material_detector": matter(w, gates, weights, rng),
            "apertures": panel(w),
        }
    return {
        "protocol_sha256": p["protocol_sha256"],
        "prediction_sha256": digest(PREDICTION),
        "units": "Field numbers in e/3 and signed enclosing turns in e units. All endpoint measurements after booking refer to the fresh balanced owner preparation.",
        "cases": cases,
        "scope": "Native source-free evolution in each commissioned aperture, with interior compensators and inactive gateways parked. A controlled stationary curl-free dressing has identical charge and enclosing turns. The source-free field law has no separately measured confinement coupling or species-sensitive response in this comparison.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--selection", type=Path, default=SELECTION)
    cli.add_argument("mode", choices=("predict", "measure", "verify"))
    args = cli.parse_args()
    pred = predict(args.selection, args.archive)
    text = json.dumps(pred, indent=2) + "\n"
    if args.mode == "predict":
        PREDICTION.write_text(text)
    else:
        check(
            text == PREDICTION.read_text(),
            "Frozen prediction differs; validate enrollment first",
        )
        measured = json.dumps(run(pred), indent=2) + "\n"
        if args.mode == "measure":
            RECEIPT.write_text(measured)
        else:
            check(RECEIPT.read_text() == measured, "Receipt does not reproduce")
        print(
            {
                k: {
                    n: sum(s[n] for a in v["apertures"] for s in a["settings"])
                    for n in ("matches_parked_opening", "matches_reversible")
                }
                for k, v in json.loads(measured)["cases"].items()
            }
        )
