"""Independently match each notebook contact, original flight and detector reading."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(books, sides, descending):
    issued, taken = {}, {}
    count = Counter()
    recv = defaultdict(list)
    for name, hexes in books.items():
        u = int(name)
        doors = sides[name]
        order = sorted(doors, reverse=u in descending)
        credit = 0
        for w in bytes.fromhex(hexes):
            op = w & 7
            assert op < 6
            if op < 3:
                edge = (u, doors[op])
                count["out", edge] += 1
                issued[*edge, count["out", edge]] = (w >> 3, credit)
            else:
                edge = (order[op - 3], u)
                count["in", edge] += 1
                taken[*edge, count["in", edge]] = w >> 3
                recv[u].append(edge[0])
                credit += 1
    assert {k: v[0] for k, v in issued.items()} == taken
    return issued, recv


def old_prefixes(cases):
    optical = load(HERE.parent / "angular_aperture" / "books.json.gz")["books"][
        "5/1/open"
    ].copy()
    assert optical.pop("167") == "02" and optical["160"] == "0403"
    optical["160"] = "04"
    old = load(PARTICLES / "energy" / "guide_balance" / "books.json.gz")["short"][
        "cases"
    ]
    lengths = {}
    for s in (1940, 2027, 2011, 1835, 1913):
        measured = cases[f"meter/{s}/0/0/0"]
        if s == 1940:
            assert optical == {
                k: v for k, v in measured.items() if k not in ("162", "185")
            }
            prefix = optical
        else:
            (r,) = [v for v in old.values() if v["funding"] == [[s]]]
            prefix = r["pages"]
            for u, v in prefix.items():
                assert measured[u] == (v + "00" if u == "1841" else v)
        lengths[s] = sum(len(bytes.fromhex(v)) for v in prefix.values()) // 2
    assert lengths == {1940: 30, 2027: 18, 2011: 18, 1835: 18, 1913: 18}
    return lengths


def score():
    raw = load(HERE / "books.json.gz")
    cases = raw["cases"]
    path = raw["paths"]
    original = old_prefixes(cases)
    paths = {
        s: (
            path["photon"]
            if s == 1940
            else path["matter"][str(s)] + path["joining"][1:]
        )
        for s in original
    }
    assert {s: len(p) - 1 + s % 2 for s, p in paths.items()} == dict.fromkeys(
        original, 30
    )
    assert {s: len(p) - 1 for s, p in paths.items()} == {
        1940: 30,
        2027: 29,
        2011: 29,
        1835: 29,
        1913: 29,
    }
    assert all(p[-2:] == [417, 160] and p[0] == s for s, p in paths.items())
    classes = defaultdict(set)
    echo = {}
    for key, b in cases.items():
        mode, s, n, rev, m = key.split("/")
        s, n, rev, m = map(int, (s, n, rev, m))
        issued, recv = contacts(
            b, raw["sides"], set(raw["descending"]) | ({160} if rev else set())
        )
        expected = Counter()
        if s:
            scientific = paths[s]
            expected.update(zip(scientific, scientific[1:]))
            assert issued[417, 160, 1] == (m, 1)
        if n:
            ref = path["pilot"][: n + 1][::-1]
            assert len(ref) == len(set(ref)) and (
                not s or set(ref) & set(paths[s]) == {160}
            )
            assert ref[0] % 2 == 0
            expected.update(zip(ref, ref[1:]))
        if mode == "echo":
            outcome = 1825 if s == 1940 else 417
            expected.update([(160, 417), (417, 320), (320, outcome)])
            assert b["320"].endswith("0400" if s == 1940 else "0402")
            assert b["160"] == "0400"
            echo[s] = outcome
        else:
            task = bool(n and (s or mode == "deposit"))
            if task:
                expected.update([(160, 167), (167, 162)])
            expected[185, 162] += 1
            assert b["162"] == (("0b04" if m else "0304") if task else "04")
            if n and s:
                signal_first = n > 30 or (n == 30 and rev)
                assert recv[160] == ([417, 167] if signal_first else [167, 417])
                downstream = sorted(set(path["pilot"]) | {162, 185})
                classes[n, rev, m].add(tuple(b.get(str(u), "") for u in downstream))
        assert expected == Counter((u, v) for u, v, j in issued)
    assert len(classes) == 8 and all(len(v) == 1 for v in classes.values())
    assert echo == {s: 1825 if s == 1940 else 417 for s in original}
    return dict(
        exposures=len(cases),
        archived_contacts=original,
        shared_ticket=[417, 160, 1],
        arrived_from={"optical": 320, "donors": 422},
        scientific_contact_count={"optical": 30, "donors": 29},
        common_arrival_service=30,
        reference_lengths=[28, 30, 32],
        science_first_ascending=[False, False, True],
        science_first_descending=[False, True, True],
        task_witness_162={
            "both": "0304",
            "single_or_dark": "04",
            "added_mark": "0b04",
            "local_substitute": "0304",
        },
        echo_target_from_320=echo,
    )


if __name__ == "__main__":
    result = score()
    path = HERE / "readings.json"
    if "--record" in sys.argv:
        path.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(json.dumps(result)) == json.loads(path.read_text())
    print(
        "All 59 bilateral books, five original flight prefixes, ties, tasks and echo controls verified."
    )
