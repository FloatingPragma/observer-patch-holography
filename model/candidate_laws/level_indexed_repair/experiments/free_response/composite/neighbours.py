"""Try every allowed reader pair within two contacts of the catch."""

from itertools import product
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "exchange.py"))
study, reader = lab["study"], lab["reader"]


def check(repeat):
    original = study["book"](lab["ARCHIVE"])
    if repeat:
        engine = runpy.run_path(str(HERE / "credits.py"))
        law = engine["whole"]
    tested = 0
    for priority, roster in enumerate(original["rosters"]):
        if repeat:
            mesh, raw_ids, _ = engine["native"]["assemble"](4, priority, False)
        for key, names, edges, empty, trials in lab["mounts"]():
            near = study["ball"](names[lab["design"]["D"]], 2)
            even, odd = (sorted(u for u in near if u % 2 == i) for i in (0, 1))
            rows = original["data"][f"{key}/{priority}"]
            assert len(even) == 3 and len(odd) == 7
            assert not near.intersection(u for trial in trials for batch in trial for u in batch)
            for pair in product(even, odd):
                seen = []
                journals = []
                if repeat:
                    cold, ids = engine["opening"](mesh, raw_ids, names, edges, empty, pair=pair)
                for trial, (_, record) in zip(trials, rows, strict=True):
                    books = record[0]
                    if repeat:
                        bank = cold
                        for funding in trial:
                            grants = [ids[u] for u in funding]
                            bank = law.reserve(bank, grants)
                            law.advance_reserved(bank, grants)
                            assert bank.settled
                        journals.append([list(bank.journal(ids[u])) for u in pair])
                    # Reconstruct the two mark series from directed contacts,
                    # independently of where the native readers were placed.
                    logs, local = reader["trace"](books, roster, pair)
                    if repeat:
                        for series, events in zip(local, journals[-1]):
                            assert series == [e["latestForeignCredit"] for e in events
                                              if e["kind"] == "credit"]
                            assert not any(e.get("grantsSincePrevious") for e in events)
                    seen.append(([logs.get(u, b"") for u in pair], local))
                assert seen[0] == seen[1]
                if repeat:
                    assert journals[0] == journals[1]
                tested += 1
    return tested


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--repeat"]):
        raise SystemExit("Enable assertions. Use --repeat for native reader journals.")
    print(check(bool(sys.argv[1:])))
