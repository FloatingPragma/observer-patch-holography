"""Read the booked echo aperture's *separate* archived electric reference."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from struct import pack, unpack

from ....cosmology.level13_observers.history.stream import ARCHIVE, EXPECTED, require


HERE = Path(__file__).resolve().parent
MANIFEST = EXPECTED["level13"]
OWNERS = (0, 67108864, 3, 268435456)
ROW_LAYOUTS = {"electric.i8": "<8b", "neighbors.u32": "<3I", "reverse.u8": "<3B"}


def report(archive):
    root = archive/"level13"
    raw = (root/"manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, "Different native manifest")
    meta = json.loads(raw)
    received = {}
    inspected = {}
    used = Counter()

    def read(owner, name):
        key = name, owner
        if key not in received:
            width = {"electric.i8": 8, "neighbors.u32": 12, "reverse.u8": 3}[name]
            ref = meta["files"][f"level13/material/{name}"]
            p = root/"material"/name
            require(p.stat().st_size == ref["bytes"], "Different extent from registered release")
            with p.open("rb") as f:
                f.seek(width*owner)
                buf = f.read(width)
            require(len(buf) == width, "Missing record at native owner")
            received[key] = buf
            used[name] += 1
        return unpack(ROW_LAYOUTS[name], received[key])

    for a in OWNERS:
        ea = read(a, "electric.i8")
        neighbors = read(a, "neighbors.u32")
        reverse = read(a, "reverse.u8")
        arms = []
        for s, (b, t) in enumerate(zip(neighbors, reverse)):
            require(read(b, "neighbors.u32")[t] == a and read(b, "reverse.u8")[t] == s,
                    "No reciprocal comparison")
            eb = read(b, "electric.i8")[t]
            e = ea[s]
            require((e == eb == -128) or (e != -128 and eb != -128 and e == -eb),
                    "Relative flux signs do not agree")
            if e != -128:
                arms.append({"peer": b, "slots": [s, t],
                             "primary_outward_changes_by_end": [e, eb]})
        require(sum(x["primary_outward_changes_by_end"][0] for x in arms) == ea[6]-ea[5],
                "The owner's recorded relative Gauss balance differs")
        trial = None
        if ea[7] != -128:
            require(0 <= ea[7] <= 2 and ea[3] != -128 and ea[4] != -128,
                    "Incomplete reversible exchange control")
            trial = {"peer": neighbors[ea[7]], "slot": ea[7], "after_swap": ea[3],
                     "after_return": ea[4]}
        inspected[str(a)] = {"matched_initial_charge": ea[5], "matched_primary_charge": ea[6],
                             "enrolled_gateway_reads": arms, "separate_booked_swap": trial}

    # Signed primary changes vanish on the investigated owners. This is a
    # comparison to the electrical preparation, not to a zero-field vacuum.
    require(all(x["primary_outward_changes_by_end"] == [0, 0]
                for data in inspected.values() for x in data["enrolled_gateway_reads"]),
            "Unexpected nonzero primary changes at one booked observer")
    require(inspected["67108864"]["matched_primary_charge"] == 1 and
            inspected["0"]["matched_primary_charge"] == 0, "Different named charge readings")
    returned = inspected["268435456"]["separate_booked_swap"]
    require(returned["after_swap"] == -4 and returned["after_return"] == 0,
            "Different reversible signed control")
    digest = sha256()
    for (name, owner), buf in sorted(received.items()):
        digest.update(name.encode()+b"\x00"+pack("<Q", owner)+buf)
    return {"release": meta["release"], "manifest_sha256": MANIFEST,
            "number_of_record_spans": dict(sorted(used.items())), "sample_sha256": digest.hexdigest(),
            "units": "thirds of e", "primary_flux_reference": "change from the prepared seam flux",
            "aperture": inspected,
            "scope": "Electric records are a separate archived matched preparation and swaps. "
                     "They do not measure stress or the added echo tags."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    actual = json.dumps(report(args.archive), indent=2) + "\n"
    if args.verify:
        require(actual == (HERE/"vacuum-records.json").read_text(), "Electric receipt differs")
        print("Verified named Level 13 relative flux, charge and reversible contrast")
    else:
        print(actual, end="")


if __name__ == "__main__":
    main()
