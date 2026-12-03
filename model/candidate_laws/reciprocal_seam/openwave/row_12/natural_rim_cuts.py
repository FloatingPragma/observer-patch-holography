"""Read dual-electric perimeter changes on one archived fractional-stock booking."""

import argparse
import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np


RUN = "level202-r7904"
COMPONENT = 79044077650042
RELEASE = "20261203-electric-seams-v1"
RECEIPT = Path(__file__).with_name("natural-rim-cuts.json")
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
LDC = Path(__file__).resolve().parents[6] / "large-defect-collider"
RIM_SHA = "0abde1f0105b666ac84129a22cdb63b3670795d8cbe5b63c1dca825b03175889"
REGIONS = {
    "source": (248,),
    "receiver": (251,),
    "receiver_plus_one": (250, 251),
    "receiver_plus_two": (250, 251, 253),
    "both_sides": (248, 250, 251, 253),
    "bypass": (200,),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(archive, ldc, hash_inputs):
    audit = archive / "audits" / (RUN + "-defect-catalogue")
    registry_path = archive / RUN / "manifest.json"
    subprocess.run(
        [
            "node",
            ldc / "tools/verify-discovery-register.mjs",
            RUN,
            audit,
            registry_path,
            audit,
        ],
        check=True,
        capture_output=True,
    )
    registry = json.loads(registry_path.read_bytes())
    discovery = json.loads((audit / "discovery.json").read_bytes())
    name = RUN + "-rim-transfer.json"
    old_path = ldc / "docs/LSS/data/excitations" / name
    old = json.loads(old_path.read_bytes())
    require(
        sha(old_path) == RIM_SHA
        and old["native_manifest_sha256"]
        == sha(registry_path)
        == discovery["native_manifest_sha256"]
        and old["catalogue_sha256"] == discovery["products"]["catalogue"]["sha256"]
        and registry["release"] == RELEASE == old["release"]
        and registry["run"] == RUN == old["run"],
        "Archive and booking receipt disagree",
    )
    material = archive / RUN / "material"
    input_hashes = {}

    def array(filename, dtype, width):
        path = material / filename
        description = registry["files"][RUN + "/material/" + filename]
        require(
            description["sha256"] == old["native_input_sha256"][filename],
            "Rim input hash changed",
        )
        require(
            path.stat().st_size
            == registry["owners"] * width * np.dtype(dtype).itemsize,
            "Wrong row layout",
        )
        if hash_inputs:
            require(
                sha(path) == description["sha256"],
                "Raw input bytes differ: " + filename,
            )
        input_hashes[filename] = description["sha256"]
        return np.memmap(path, dtype=dtype, mode="r").reshape(-1, width)

    adjacency = array("neighbors.u32", "<u4", 3)
    reverse = array("reverse.u8", "u1", 3)
    electric = array("electric.i8", "i1", 8)
    keys = array("keys.u64", "<u8", 1)
    core = array("core-mask.u8", "u1", 1)
    route = old["archive"]["witnesses"]["named_lower"]["booked_routes"][2]
    controlled = old["commissioned"]["named_selective_control"]
    require(
        old["archive"]["witnesses"]["named_lower"]["component_id"]
        == controlled["component_id"]
        == COMPONENT
        and [route["row"], route["peer"]]
        == [controlled["booked_source_row"], controlled["booked_receiver_row"]]
        == [248, 251]
        and [int(electric[r, 7]) for r in (248, 251)]
        == [route["slot"], route["peer_slot"]]
        and all(int(electric[r, 7]) == -128 for r in (200, 250, 253)),
        "Changed booking on the registered patch",
    )

    def face(row, slot):
        """Identify the native face on the left of one directed outgoing gateway."""
        visited = []
        while (row, slot) not in visited:
            require(core[row, 0] and len(visited) < 6, "Incomplete native face")
            visited.append((row, slot))
            peer, opposite = int(adjacency[row, slot]), int(reverse[row, slot])
            require(
                adjacency[peer, opposite] == row and reverse[peer, opposite] == slot,
                "Slot disagreement",
            )
            row, slot = peer, (opposite + 1) % 3
        require(
            (row, slot) == visited[0] and len(visited) in (5, 6), "Open native face"
        )
        return min(3 * int(keys[r, 0]) + s for r, s in visited)

    def pointers(row, slot):
        primary = int(electric[row, slot])
        if int(electric[row, 7]) == slot:
            forward, inverse = map(int, electric[row, 3:5])
            require(
                primary != -128 and forward != -128 and inverse == primary,
                "Incomplete booked gate",
            )
            return [primary, forward, inverse]
        # The booked full exchange acts only on its registered seam.
        return [None if primary == -128 else primary] * 3

    def cut(region):
        successors = {}
        for row in region:
            for slot, peer in enumerate(map(int, adjacency[row])):
                if peer in region:
                    continue
                opposite = int(reverse[row, slot])
                first, last = face(peer, opposite), face(row, slot)
                require(
                    first != last and first not in successors, "Dual boundary branches"
                )
                inside, outside = pointers(row, slot), pointers(peer, opposite)
                require(
                    all(
                        (a is b is None) or (a is not None and b == -a)
                        for a, b in zip(inside, outside, strict=True)
                    ),
                    "Facing electrodes disagree",
                )
                successors[first] = dict(
                    faces=[first, last],
                    inner_row=row,
                    inner_slot=slot,
                    outer_row=peer,
                    outer_slot=opposite,
                    outward_thirds=inside,
                    peer_thirds=outside,
                )
        ordered = []
        first = last = min(successors)
        while True:
            crossing = successors[last]
            ordered.append(crossing)
            last = crossing["faces"][1]
            if last == first:
                break
            require(len(ordered) < len(successors), "Dual contour did not close")
        require(len(ordered) == len(successors), "Multiple boundary loops")
        sums = []
        for stage in range(3):
            values = [b["outward_thirds"][stage] for b in ordered]
            sums.append(None if None in values else sum(values))
        initial, settled = [
            sum(int(electric[r, col]) for r in region) for col in (5, 6)
        ]
        after = sum(
            int(electric[int(adjacency[r, int(electric[r, 7])]), 6])
            if int(electric[r, 7]) != -128
            else int(electric[r, 6])
            for r in region
        )
        predicted = [settled - initial, after - initial, settled - initial]
        if all(k is not None for k in sums):
            require(
                sums == predicted,
                "Complete contour disagrees with independently predicted charge change",
            )
        change = None if sums[1] is None else sums[1] - sums[0]
        return dict(
            rows=list(region),
            reconstructed_closed_contour=ordered,
            enclosing_turns=[None if s is None else str(Fraction(s, 3)) for s in sums],
            booked_turn_change=None if change is None else str(Fraction(change, 3)),
            booked_change_mod_one=None
            if change is None
            else str(Fraction(change % 3, 3)),
            initial_and_settled_stock_thirds=[initial, settled],
            stock_thirds_from_forward_and_inverse_permutations=[after, settled],
        )

    cuts = {name: cut(rows) for name, rows in REGIONS.items()}
    controls = {}
    for arm, readings in controlled["arms"].items():
        controls[arm] = [
            [
                r["sweeps"],
                r["receiver_charge_thirds"],
                r["source_to_receiver_field_thirds"],
            ]
            for r in readings
        ]
    return dict(
        schema="oph.ow12.archived-fractional-transfer-contours.v1",
        run=RUN,
        release=RELEASE,
        component_id=COMPONENT,
        native_manifest_sha256=sha(registry_path),
        catalogue_sha256=old["catalogue_sha256"],
        signed_discovery_sha256=sha(audit / "discovery.json"),
        native_input_sha256=input_hashes,
        rim_receipt=dict(
            url="https://ldc.floatingpragma.ai/LSS/data/excitations/" + name,
            sha256=RIM_SHA,
        ),
        orientation="For each outward crossing, walk from the right face to the left face using the three native rotating slots. Check the opposite electrode. Begin each reconstructed closed walk at its lowest face ID.",
        stages=[
            "primary sharp change",
            "booked idle full exchange",
            "inverse exchange",
        ],
        meter="The archive stores signed primary flux changes relative to the initial preparation, then the forward and inverse readings on the booked seam. A seam outside the booking retains its primary reading by the native full-exchange rule. A missing primary electrode stays unavailable.",
        material_comparison="Initial and settled charges are archived sharp readings. Subsequent material sums are predicted by swapping those settled charges over the reciprocal booking, then undoing it. Separately prepared matched LDC controls read receiving stock charge.",
        cuts=cuts,
        commissioned_controls=dict(
            source="Independent matched replicas in the linked LDC rim receipt.",
            columns=[
                "ordinary_sweeps_after_intervention",
                "receiver_charge_thirds",
                "source_outward_field_thirds",
            ],
            arms=controls,
        ),
        inference="The two fully read receiver-side contours gain +1/3 turn at a booked transfer, and the source contour loses 1/3. The single receiver has one unread crossing. The source and bypass already carried a seeded +e/3 stock with zero recorded primary increments. The records establish a differential dual-electric winding. Absolute initial field balance, spontaneous selection of a quark string and the colour representation of this transferred stock remain open. The modulo-one turn is reconstructed from the electrical readings.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        type=Path,
        default=ARCHIVE,
        help="Mounted release observations root.",
    )
    parser.add_argument(
        "--ldc", type=Path, default=LDC, help="Large Defect Collider checkout."
    )
    parser.add_argument(
        "--hash-inputs",
        action="store_true",
        help="Read all five full native files and verify their digests.",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Compare every emitted record against the saved receipt.",
    )
    args = parser.parse_args()
    result = run(args.archive, args.ldc, args.hash_inputs)
    if args.verify:
        require(
            result == json.loads(RECEIPT.read_bytes()),
            "Saved natural winding receipt differs",
        )
        for name, record in result["cuts"].items():
            print(name, record["enclosing_turns"])
    else:
        print(json.dumps(result, indent=2, ensure_ascii=False))
