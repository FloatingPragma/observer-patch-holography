"""Verify the paid preparation and identify its subsequent two-grant release."""

from collections import Counter
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "protocol.py"))
R = P["R"]
M = run_path(str(HERE.parent / "read.py"))


def audit():
    shot = run_path(str(HERE.parent / "single_shot" / "read.py"))
    receipt_chart = shot["physical_chart"]()
    answers = {}
    lookup = R["decode_scan"]()
    routes = R["corrections"](P["TARGET"])
    confirm = P["check_confirmation"]()
    chart = M["read_chart"]()
    sites, doors, _ = chart
    exterior = tuple(
        next(i for i, v in enumerate(doors[j]) if v not in sites[:6])
        for j in range(6, 12)
    )
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    held_words, collisions, distances, decoded = set(), [], [], []
    fixed_prefix = None
    for record, (opening, enrolled) in zip(archive, P["enroll"](), strict=True):
        assert record["opening"] == opening and tuple(record["pair"]) == enrolled
        if opening == 0:
            if fixed_prefix is None:
                fixed_prefix = record["panels"]
            assert record["panels"] == fixed_prefix
        prices = M["read_panels"](
            opening, record["steps"], record["panels"], chart, exterior
        )
        exits = [t.index(1) for t in prices]
        assert all(sorted(t) == [1, 2, 2, 2, 2, 2] for t in prices)
        start = 36 if opening in (531, 619) else 0
        control = list(P["DESCENDING"]) * 2 if start else []
        if start:
            assert exits[:18] == exits[18:36]
            collisions.append(tuple(exits[:18]))
        # Select the correction from invoices only. Keep the enrolled phase out of this reader.
        signature = tuple(exits[start : start + 13])
        actions = routes[lookup[signature]]
        assert tuple(record["actions"]) == actions
        assert record["steps"] == [list(range(6))] + [
            [s] for s in (*control, *R["SCAN"][:13], *actions, *P["CONFIRM"])
        ]
        held = tuple(exits[-18:])
        held_words.add(held)
        assert confirm[held] == P["TARGET"]
        distances.append(len(actions))
        shot["check_shot"](record["shot"], receipt_chart)
        identified = tuple(shot["classify"](record["shot"]))
        measured = shot["reading"](record["shot"])
        assert answers.setdefault(identified, measured) == measured
        assert identified == enrolled
        decoded.append(identified)
    assert len(collisions) == 2 and collisions[0] == collisions[1]
    assert len(held_words) == 1 and set(decoded) == set(P["PAIRS"])
    max_classes = []
    for n in range(1, 7):
        subsets = combinations(range(6), n)
        max_classes.append(
            max(
                len(
                    {
                        tuple((early[j], late[j]) for j in subset)
                        for early, late in answers.values()
                    }
                )
                for subset in subsets
            )
        )
    assert max_classes == [3, 9, 14, 19, 21, 21]
    return dict(
        enrollments=len(decoded),
        pairs=len(set(decoded)),
        distances=Counter(distances),
        common_confirmation=next(iter(held_words)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
