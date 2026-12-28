"""Read two placements on one mounted receiver before paying its tasks."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402

GATES = (10, 11)
PAIRS = [(0, 12), (4, 8), (12, 0), (8, 4)]
CONTROL = (0, 0)


def archive(seed):
    folder = CUT / "nested_sources" if seed == 1501 else CUT
    return load(folder / f"books-202-{seed}.json.gz")


def measure(seed, opening):
    import numpy as np
    sys.path.insert(0, str(HERE.parent))
    from measure import (Settlement, advance_reserved, checkpoint, grants, hold,
                         prepare, reserve, since, tasks)

    settings = prepare(202, seed=seed, stock=4, reverse_priority=True)
    cold = Settlement(replace(settings, mask=np.zeros_like(settings.mask))).advance()
    assert (cold.stock[cold.a.active] == 1).all()
    raw = {}
    for dose in (0, 32):
        arms = {}
        for first, second in [*PAIRS, CONTROL]:
            sites1 = grants(first, opening["sourcePairs"], "location")
            sites2 = grants(second, opening["sourcePairs"], "location")
            balanced = Counter(sites1 + sites2) == {0: 2, 2: 2, 4: 1, 13: 1, 6: 1, 1: 1}
            assert balanced == ((first, second) != CONTROL)
            probe = [0] * dose
            bank = reserve(cold, sites1 + sites2 + 2 * probe)
            phases = []
            for sites in (sites1, sites2):
                start = checkpoint(bank)
                advance_reserved(bank, sites, limit=0)
                hold(bank, sites)
                if probe:
                    advance_reserved(bank, probe, limit=0)
                    hold(bank, probe)
                phases.append(since(bank, start))
            phases.append(tasks(bank))
            arms[f"{first}+{second}"] = phases
        raw[str(dose)] = arms
    return raw


def gate_counts(words):
    received = []
    for h in GATES:
        local = words.get(h, b"")
        assert all(3 <= word & 7 <= 5 for word in local)
        received.append(len(local))
    return received


def check(seed, raw, single, dose):
    sites = {int(h): row for h, row in archive(seed)["sites"].items()}
    assert [sites[h]["near"][0] for h in GATES] == [23, 22]
    assert set(raw) == {f"{first}+{second}" for first, second in [*PAIRS, CONTROL]}
    by_first = {}
    reference = None
    for first, second in [*PAIRS, CONTROL]:
        stage1, stage2, spend = map(book, raw[f"{first}+{second}"])
        src = book(single["source"][f"{first}/early"])
        query_name = "ask" if dose else "blank"
        probe = book(single["arms"][f"{first}/early/{query_name}"]["query"])
        expected = {h: bytes(w & 7 for w in src.get(h, b"") + probe.get(h, b""))
                    for h in src.keys() | probe.keys()}
        assert expected == stage1
        full = {h: stage1.get(h, b"") + stage2.get(h, b"")
                for h in stage1.keys() | stage2.keys()}
        incidence(sites, stage1)
        incidence(after_source(sites, stage1), stage2)
        mounted_end = after_source(sites, full)
        receipts = gate_counts(full)
        records, _, _, issues, returns, _, _ = incidence(mounted_end, spend)
        on_door = []
        for gate, available in zip(GATES, receipts):
            assert len(spend.get(gate, b"")) == available
            assert all((word & 7) < 3 for word in spend.get(gate, b""))
            task = [t for t in issues if t[:2] == (gate, 0)]
            assert all(records[returns[t]][0] == sites[gate]["near"][0] for t in task)
            on_door.append(len(task))
        reading = (mounted_end, spend)
        if (first, second) == CONTROL:
            control = dict(receipts=receipts, tasks=on_door, sameDoorCounts=mounted_end == reference[0])
            continue
        if reference is None:
            reference = reading
            combined = dict(receipts=receipts, tasks=on_door)
        else:
            assert reference == reading
        by_first[first] = (gate_counts(stage1), gate_counts(stage2))

    delta = []
    for column in range(len(GATES)):
        cold = {m: vals[0][column] for m, vals in by_first.items()}
        mixed = cold[0] + cold[12] - cold[4] - cold[8]
        fresh_minus_carried11 = cold[12] - by_first[0][1][column]
        fresh_minus_carried01 = cold[8] - by_first[4][1][column]
        assert mixed == fresh_minus_carried11 - fresh_minus_carried01
        delta.append(mixed)
    return dict(firstThenSecond=by_first, coldContrast=delta,
                balanced=combined, repeated00Control=control)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="replace the native stage books")
    parser.add_argument("--native", action="store_true", help="replay on the reference law")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    path = HERE / "carryover-books.json.gz"
    if opt.record or opt.native:
        runs = {str(s): measure(s, archive(s)) for s in (1499, 1500, 1501)}
        payload = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
        if opt.record:
            path.write_bytes(gzip.compress(payload, mtime=0))
        assert gzip.decompress(path.read_bytes()) == payload
    single = load(HERE.parent / "books.json.gz")
    stored = load(path)
    assert set(stored) == {"1499", "1500", "1501"}
    for key, doses in stored.items():
        assert set(doses) == {"0", "32"}
        for dose, arms in doses.items():
            print(key, dose, json.dumps(check(int(key), arms, single[key], int(dose))))
