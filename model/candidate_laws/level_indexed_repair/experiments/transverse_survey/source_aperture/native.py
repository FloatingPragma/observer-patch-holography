"""Acquire finite-bandwidth echo receipts on the unmodified native repair service."""

import argparse
import json
import sys
from dataclasses import replace

import numpy as np

from census import (
    ARMS,
    BEACONS,
    CALLER,
    HERE,
    classes,
    enrollment,
    load_books,
    menus,
    predicted,
)

sys.path.insert(0, str(HERE.parents[2]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402


def receipts(bank, home, credit, debit):
    for word in bank.words(home)[credit + debit :]:
        op = int(word) & 7
        if op < 3:
            continue
        credit += 1
        peer = int(bank.a.priority[home, op - 3])
        side = bank.a.near[peer].tolist().index(home)
        yield credit, [peer, side, int(bank.sent[peer, side])], int(word) >> 3


def acquire(bank, arm, gate, names, reference, mute=None, groups=()):
    """The only added actions set a locally retained bit after a local receipt."""
    source = [8]
    for h, setting in zip((0, 2), arm):
        source.extend([h] * 3 if setting == "1" else bank.a.near[h].tolist())
    run = reserve(bank, source + [9, 48])
    grants, releases, armed = source, {}, False
    seen, trigger, caller, source18 = {}, [], [], []
    watched = set(names) | {9, 48, 18, CALLER}
    # In the aggregate instrument each responder has exactly one of three bits.
    # Readers sharing a class do not need to distinguish one another.
    code = np.zeros_like(bank.mask)
    for slot, group in enumerate(groups, 1):
        assert CALLER not in group and not np.any(code[list(group)])
        code[list(group)] = 1 << slot
    activated = np.zeros_like(code, dtype=bool)
    source_stamps = bank.known[18].copy()
    while grants or not run.settled:
        cuts = {h: (int(run.credit[h]), int(run.debit[h])) for h in watched}
        advance_reserved(run, grants, limit=1)
        armed = armed or run.debit[9] > cuts[9][1]
        grants = []
        for h in (9, 48):
            if str(h) in releases or (h == 9 and not armed):
                continue
            for credit in range(cuts[h][0] + 1, int(run.credit[h]) + 1):
                if h == 48 or gate == "first" or credit % 2 == int(gate == "odd"):
                    releases[str(h)] = [credit, int(run.credit[h])]
                    grants.append(h)
                    break
        for credit, ticket, mask in receipts(run, CALLER, *cuts[CALLER]):
            caller.append([credit, ticket, mask])
            if not trigger:
                assert credit == 1910 and mask == 0
                trigger = [credit, ticket]
                run.mask[CALLER] |= 1
        for slot, h in enumerate(names, 1):
            if h in seen:
                continue
            for credit, ticket, mask in receipts(run, h, *cuts[h]):
                if mask & 1:
                    seen[h] = [credit, ticket, mask]
                    if h != mute:
                        run.mask[h] |= 1 << slot
                    break
        if groups:
            # A previously inactive home can learn the request only by receiving
            # it on this half. It cannot pay until a later half.
            new = (code != 0) & ~activated & ((run.mask & 1) != 0)
            run.mask[new] |= code[new]
            activated |= new
        for credit, ticket, _ in receipts(run, 18, *cuts[18]):
            carried = run.known[ticket[0]]
            source_stamps = np.maximum(source_stamps, carried)
            source18.append([credit, ticket, carried.tolist(), source_stamps.tolist()])
        assert np.array_equal(source_stamps, run.known[18])
    assert releases == reference["releases"] and run.stock[-1] == bank.stock[-1] + 9
    for h in (18, 48):
        assert run.known[h].tolist() == reference[f"marks{h}"]
    days = bank.credit + bank.debit
    changed = np.flatnonzero(run.credit + run.debit != days)
    assert set(map(str, changed)) == set(reference["words"])
    for h in changed:
        original = np.frombuffer(bytes.fromhex(reference["words"][str(h)]), dtype="u1")
        assert np.array_equal(run.words(h)[days[h] :] & 7, original & 7)
    record = {
        "slots": list(names),
        "mute": mute,
        "trigger": trigger,
        "caller": caller,
        "firstChallenge": {str(h): v for h, v in seen.items()},
        "source18": source18,
        "marks48": run.known[48].tolist(),
        "releases": releases,
    }
    if groups:
        record["enrolledCounts"] = [len(g) for g in groups]
        record["activatedCounts"] = [
            int(np.count_nonzero(activated[list(g)])) for g in groups
        ]
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    doc = load_books()
    graph = prepare(202, seed=1499, placement=1, stock=4, reverse_priority=True)
    bank = Settlement(replace(graph, mask=np.zeros_like(graph.mask))).advance()
    for name, row in doc["stations"].items():
        h = int(name)
        assert [
            graph.near[h].tolist(),
            graph.priority[h].tolist(),
            int(bank.credit[h]),
            int(bank.debit[h]),
            bank.sent[h].tolist(),
        ] == row
    data = {"opening": bank.fingerprint(), "menu": {}, "batches": []}
    for gate, arms in menus(doc).items():
        print("Four source preparations:", gate, flush=True)
        data["menu"][gate] = {
            arm: acquire(bank, arm, gate, BEACONS, arms[arm]) for arm in ARMS
        }
    nominal = doc["branches"]["00"]
    profile = predicted(doc, nominal)
    names = enrollment(profile)
    for start in range(0, len(names), 4):
        print("Four checked identities:", names[start : start + 4], flush=True)
        data["batches"].append(
            acquire(bank, "00", "even", names[start : start + 4], nominal)
        )
    data["mute9"] = acquire(bank, "01", "even", BEACONS, doc["branches"]["01"], mute=9)
    data["permute"] = acquire(
        bank, "01", "odd", BEACONS[::-1], doc["controls"]["odd"]["01"]
    )
    groups = classes(profile, map(int, doc["stations"]))
    data["allSites"] = acquire(bank, "00", "even", (), nominal, groups=groups)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    print("Replayed 24 tagged preparations with unchanged payment routes and funding.")


if __name__ == "__main__":
    main()
