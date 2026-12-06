"""Verify the four gravity and overlap routes on their respective constructions."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from ...receipts import matches
from ...row_26.guard_reconstruction.sphere_transfer import DEFAULT, HERE as GUARDS
from . import birth_records, exterior_clocks, field_records, transverse

HERE = Path(__file__).resolve().parent


def native_optics():
    raw = (GUARDS / "joint-exterior.json").read_bytes()
    receipt = json.loads(raw)
    panels = {}
    for level in ("level2", "level202"):
        book = receipt[level]["optics"]
        pairs = book["receivers"]
        assert all(
            r["second_mark"] - r["first_mark"] == 4
            and r["receiver_updates_per_sender_update_between_marks"] == 1
            and r["deliberate_wait"] == r["first_mark"] + 1
            for r in pairs
        )
        panels[level] = dict(
            sender=book["sender"],
            compared_branch_pairs=book["matched_branch_pairs"],
            receiver_heads=[r["exterior_head"] for r in pairs],
            calibrated_update_ratios=[
                r["receiver_updates_per_sender_update_between_marks"] for r in pairs
            ],
            delayed_launch_control_updates=1,
        )
    return dict(source_sha256=sha256(raw).hexdigest(), panels=panels)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=DEFAULT)
    ap.add_argument(
        "--write", action="store_true", help="Regenerate the deposited result."
    )
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("Verification requires enabled assertions.")
    result = dict(
        release="20261203-electric-seams-v1",
        birth_records=birth_records.acquire(args.archive),
        geometry=transverse.acquire(args.archive),
        exterior_clocks=exterior_clocks.acquire(),
        seam_optics=native_optics(),
        neutral_source=field_records.acquire(args.archive),
    )
    output = HERE / "result.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2) + "\n")
    elif not matches(output, result):
        raise SystemExit("Gravity record comparison differs.")
    print(
        "Verified the matched entropy, transverse geometry, exterior clock and neutral source comparisons."
    )
