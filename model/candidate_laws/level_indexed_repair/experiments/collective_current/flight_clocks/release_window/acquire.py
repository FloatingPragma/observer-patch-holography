"""Repeat one free flight at all reachable local release entries of station 51."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[2] / "four_body_field")]
from patch_probe import common_cut, FLIGHT
from continuation import reserve, advance_reserved
from reacquire import books, snapshot


def version(bank, site):
    return int(bank.credit[site] + bank.debit[site])


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def acquire(opening, start, gate, reference_gate, allow_missed=False, after_batch=None):
    bank = reserve(opening, [72] if gate == "dark" else [72, 51])
    reference_release = None
    released = False
    packets = {0: [], 51: [], 72: []}
    release = None
    skipped = set()
    while True:
        if reference_release is None and version(bank, 72) == reference_gate:
            reference_release = [reference_gate, int(bank.credit[72])]
            advance_reserved(bank, [72], limit=0)
        local_entry = version(bank, 51)
        cleared = gate == "cleared" and bank.settled and reference_release is not None
        if not released and (gate == local_entry or cleared):
            release = [local_entry, int(bank.credit[51])]
            advance_reserved(bank, [51], limit=0)
            released = True
        if bank.settled:
            break
        starts = {v: version(bank, v) for v in packets}
        carried = {
            int(u): [bank.known[u].tolist(), bank.page[u].tolist()]
            for v in packets
            for u in bank.priority[v]
            if u >= 0
        }
        advance_reserved(bank, limit=1)
        if allow_missed:
            for station, requested in ((51, gate), (72, reference_gate)):
                if isinstance(requested, int) and starts[station] < requested < version(
                    bank, station
                ):
                    skipped.add(station)
        for v, prev in starts.items():
            for entry, word in enumerate(bank.words(v)[prev:], prev + 1):
                op = int(word) & 7
                if op < 3:
                    continue
                u = int(bank.priority[v, op - 3])
                side = bank.near[u].tolist().index(v)
                ticket = [u, side, int(bank.sent[u, side])]
                # The canonical half-service sends at most one ticket per door.
                marks, pages = carried[u]
                packets[v].append(
                    dict(
                        entry=entry,
                        ticket=ticket,
                        word=int(word),
                        marks=marks,
                        pages=pages,
                    )
                )
        if after_batch is not None:
            after_batch(bank)
    if reference_release is None or (gate != "dark" and not released):
        if not allow_missed:
            raise AssertionError("The preselected local release gate was missed")
        assert (release is None and 51 in skipped) or (
            reference_release is None and 72 in skipped
        )
        return dict(
            gate=gate,
            referenceRelease=reference_release,
            release=release,
            missed=True,
            finalVersions=[version(bank, 51), version(bank, 72)],
            books=books(bank, start),
        )
    journals = {str(v): digest(list(bank.journal(v))) for v in packets}
    return dict(
        gate=gate,
        release=release,
        referenceRelease=reference_release,
        books=books(bank, start),
        journalHashes=journals,
        receipts=packets,
    )


def run(held, extra_date=None):
    archive = json.loads(gzip.decompress(FLIGHT.read_bytes()))
    opening = common_cut(archive)
    start = snapshot(opening)
    cases = []
    groups = [(3483, ["dark", *range(3477, 3484), "cleared"])]
    if held:
        groups = [(j, ["dark", 3483, "cleared"]) for j in (3484, 3486)]
    if extra_date is not None:
        remaining = (
            list(range(3477, 3483))
            if extra_date in (3484, 3486)
            else [*range(3477, 3484), "cleared"]
        )
        groups = [(extra_date, ["dark", *remaining])]
    for date, gates in groups:
        for gate in gates:
            row = acquire(
                opening, start, gate, date, allow_missed=extra_date is not None
            )
            if date == 3483 and gate in ("dark", 3483):
                name = "reference-shut" if gate == "dark" else "reference-51"
                assert row["books"] == archive["arms"][name]["local"]
            cases.append(row)
    # Store the shared opening once; raw words for each individual acquisition
    # identify every changed observer. A station with no new words is silent.
    roster = {}
    for row in cases:
        words = {}
        for u, book in row.pop("books").items():
            header = {k: v for k, v in book.items() if k != "words"}
            assert roster.setdefault(u, header) == header
            words[u] = book["words"]
        row["words"] = words
    return dict(sink=archive["sink"], opening=roster, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--held", action="store_true", help="Use the two held reference dates."
    )
    group.add_argument(
        "--extra-date",
        type=int,
        choices=range(3484, 3488),
        help="Measure the previously untested releases at this reference entry.",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    evidence = run(args.held, args.extra_date)
    name = "held-books" if args.held else "books"
    if args.extra_date is not None:
        name = f"extra-{args.extra_date}"
    path = HERE / f"{name}.json.gz"
    raw = json.dumps(evidence, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(evidence["cases"]), "native exposures", sha256(raw).hexdigest())
