"""Small seeded runs of Double Check with exact receipts.

Run from the repository root:

  python -m model.archived_laws.double_check.run            compare with records/receipts.json
  python -m model.archived_laws.double_check.run --write    write the receipts

Every number here is an integer count or a digest of bytes, so the comparison
is exact on any machine. The larger runs are in records/ with their commands.
"""

import hashlib
import json
import sys
from pathlib import Path

from . import experiments, fast, textbook
from .law import Sphere

RECORDS = Path(__file__).resolve().parent / "records"
SEED = 2026122300000        # the settlement with index r on level l uses SEED + 100 * l + r


class Serial:
    """Stands in for a process pool."""

    @staticmethod
    def map(function, jobs):
        return [function(job) for job in jobs]


def journals():
    out = {}
    for level, runs in ((0, 4), (1, 2)):
        for r in range(runs):
            seed = SEED + 100 * level + r
            f = fast.Fast(level, seed)
            used = f.settle()
            out[f"level {level} seed {seed}"] = dict(
                homes=f.screen.n_homes, activations=used, failed_checks=len(f.journal),
                journal_sha256=hashlib.sha256(fast.encode(f)).hexdigest())
    return out


def kept_settlement():
    out = []
    for r in range(4):
        s = Sphere(0, seed=f"receipt/{r}", record=False)
        used = s.settle()
        fresh = s.memory.fresh
        s.sweep(5)
        out.append(dict(activations=used, fresh_answers=fresh, kept_answers=int(s.memory.fixed.sum()),
                        sides=s.screen.n_sides, fresh_answers_in_5_more_sweeps=s.memory.fresh - fresh))
    return out


def three_ways():
    out = {}
    for memory in ("kept", "stored"):
        got = experiments.mermin(Serial, 1, 2, 16, "receipt", memory, resettled=False)
        out[memory] = dict(
            table={k: [round(v["mean"] * v["trials"]), v["trials"]] for k, v in got["product_of_all_answers_by_settings"].items()},
            sum=got["mermin_sum"], unordered=got["the_three_questions_share_no_home_and_no_record"])
    return out


def boundary():
    got = experiments.boundary(Serial, 1, 2, "receipt")
    keep = ("vote_around_a_region_equals_parity_of_reversed_corners_inside",
            "joint_turn_of_a_rim_equals_parity_of_odd_homes_inside", "no_check_changed_by_these_readings",
            "patches_that_are_discs", "on_discs_open_questions_equal_outward_rim_corners_minus_one",
            "discs_where_every_rim_corner_leads_outside", "of_those_open_questions_equal_rim_sides_minus_one")
    return {k: got[k] for k in keep}


def pair():
    out = {}
    for kind in ("corner", "home"):
        got = experiments._pair((1, f"receipt/{kind}", kind, "kept", 40))
        out[kind] = dict(sweeps=got["sweeps"], met_at_sweep=got["life"], start_distance=got["start_distance"],
                         two_or_none=got["quiet_counts_two_or_none"], most_at_once=got["most_failed_at_once"],
                         other_kind_failed=got["other_kind_failed"])
    return out


def receipts():
    return dict(
        law="Double Check",
        journals=journals(),
        kept_settlement_20_homes=kept_settlement(),
        three_ways_80_homes=three_ways(),
        boundary_80_homes=boundary(),
        pair_80_homes=pair(),
        textbook=textbook.against_textbook("tetrahedron", 150, 1),
        two_signs=dict(zip(("settled_questions", "unsettled_questions"), fast.equivalence("tetrahedron", 150, 0))),
    )


def main():
    got = json.loads(json.dumps(receipts()))
    path = RECORDS / "receipts.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(got, indent=1, sort_keys=True) + "\n")
        print("wrote", path)
        return
    want = json.loads(path.read_text())
    assert got == want, "the receipts differ"
    print("Double Check: the receipts are reproduced exactly")


if __name__ == "__main__":
    main()
