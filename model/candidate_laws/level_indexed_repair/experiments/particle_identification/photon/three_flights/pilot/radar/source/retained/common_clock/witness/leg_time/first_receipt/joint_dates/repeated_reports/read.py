"""Read the third clock and paid flight intervals without running the scheduler."""

from pathlib import Path
import argparse
import gzip
import json
from runpy import run_path

HERE = Path(__file__).resolve().parent
PILOTS = {417: 422, 160: 1601, 320: 327, 167: 162}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def verify(joint):
    originals = load(joint / "twin_reports.json.gz")
    guide = run_path(str(joint / "guide.py"))
    ref = run_path(str(joint / "mark_report_read.py"))
    for start, archive in ((3, "early_rounds.json.gz"), (20, "rounds.json.gz")):
        data = load(HERE / archive)
        assert set(data) == set(ref["OPENINGS"])
        for guide_index, key in enumerate(ref["OPENINGS"]):
            for name, row in data[key].items():
                ink, live, rounds, delay = map(int, name.split("/"))
                baseline = originals[key][f"{ink}/{live}"]["raw"]
                projected = ref["project"]({"raw": row["raw"], "added": row["extra"]})
                assert ref["directions"](projected) == ref["directions"](baseline)
                dirty = {
                    u
                    for u in set(projected) | set(baseline)
                    if projected.get(u) != baseline.get(u)
                }
                expected_dirty = (
                    (10, 8)[guide_index]
                    if start == 20 and ink and live and rounds
                    else 0
                )
                assert len(dirty) == expected_dirty
                books, partners = guide["RELAY"]["L"]["signed"](row["raw"], False)
                clocks = {
                    u: [i for i, e in enumerate(books[u]) if e[:2] == ("in", v)]
                    for u, v in PILOTS.items()
                }
                assert all(len(stamps) == 36 for stamps in clocks.values())

                def ordinal(event):
                    home, i = event
                    return sum(mark < i for mark in clocks[home])

                extra = set()
                cycle = {}
                for job, caller, tickets in row["jobs"]:
                    assert len(tickets) == 3
                    assert {r[0] for _, r in tickets} == set(
                        guide["RELAY"]["P"]["peers"](caller)
                    )
                    for issue, receipt in tickets:
                        assert partners[tuple(receipt)] == tuple(issue)
                        if job != "original":
                            extra.update((tuple(issue), tuple(receipt)))
                    if job == "original":
                        continue
                    cross = next((s, r) for s, r in tickets if r[0] in (417, 160))
                    witness = next(r for _, r in tickets if r[0] in (320, 167))
                    cycle[job] = cross, witness
                assert extra == {
                    (int(u), i) for u, entries in row["extra"].items() for i in entries
                }
                assert set(cycle) == set(range(2 * rounds))
                prior_return = None
                for i in range(rounds):
                    (a_send, b_in), c_note = cycle[2 * i]
                    (b_send, a_in), d_note = cycle[2 * i + 1]
                    assert a_send[0] == a_in[0] == 417 and b_send[0] == b_in[0] == 160
                    assert b_in[1] < b_send[1] and a_send[1] < a_in[1]
                    if prior_return is not None:
                        assert prior_return[1] < a_send[1]
                    prior_return = a_in
                    n = start + i * (1 if delay == 0 else 2 if start == 3 else 3)
                    assert ordinal(a_send) == n and ordinal(c_note) == n + guide_index
                    assert ordinal(b_in) == n - 1 + guide_index
                    elapsed = 0 if delay == 0 else 1 if start == 3 else 2
                    assert ordinal(b_send) == n + guide_index + elapsed
                    assert ordinal(a_in) == ordinal(d_note) == n + elapsed
                    if start == 3 and delay:
                        assert sum(b_in[1] < j < b_send[1] for j in clocks[160]) == 2
                    if start == 3 and not delay:
                        assert clocks[417][n - 1] < a_send[1] < a_in[1] < clocks[417][n]
    print(
        "320's held A20 calls arrive after marks 20 and 21 on the two guides. A3 calls arrive after marks 3 and 4."
    )
    print(
        "All original books and labels return on all 32 early trials. Late marked active trials change labels at 10 or 8 homes."
    )
    print(
        "Eight immediate round trips each fit inside one 417 interval. A two-mark wait at 160 moves three answer bins from 3,4,5 to 4,6,8."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("joint_dates", type=Path, nargs="?", default=HERE.parent)
    if not __debug__:
        raise SystemExit("Use assertions.")
    verify(parser.parse_args().joint_dates.resolve())
