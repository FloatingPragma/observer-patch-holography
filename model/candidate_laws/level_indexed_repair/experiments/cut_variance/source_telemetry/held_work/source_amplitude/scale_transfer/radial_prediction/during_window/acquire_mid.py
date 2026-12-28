"""Release an independently funded unit during or after the measured source windows."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
radial = run_path(str(HERE.parent / "acquire.py"))
DONORS = radial["DONORS"]
checkpoint = radial["checkpoint"]
since = radial["since"]
advance = radial["advance_reserved"]
pay = radial["pay"]


def cohort(bank, interior, donors):
    ends = Counter()
    for h in donors:
        advance(bank, [h], limit=0)
        path = array("i")
        # The native bank turns the doors. Only the gate that stops the
        # flight is mounted; no side choice or outcome is supplied.
        while h in interior:
            path.append(h)
            recipient = int(bank.near[h, bank.hand[h]])
            pay(bank, path)
            h = recipient
        ends[h] += 1
    return ends


def trial(source, region, stations, early, late, when, marked):
    cohorts = dict(early=early, late=late, probe=[0])
    order = (
        ("early", "probe", "late") if when == "during" else ("early", "late", "probe")
    )
    marks = (2, 3, 5, 7)
    budget = Counter([*early, *late, 0])
    if marked:
        budget.update({h: sum(marks) for h in stations})
    bank = radial["reserve"](source, budget)
    tapes, start_books, delivered = {}, {}, Counter()
    for name, code in zip((*order, "tasks"), marks, strict=True):
        if marked:
            advance(bank, {h: code for h in stations}, limit=0)
        start = checkpoint(bank)
        start_books[name] = {str(h): int(start[h]) for h in stations}
        if marked:
            for h in stations:
                assert (bank.funding_log[h, int(start[h])])[-1] == code
        if name == "tasks":
            for h, n in sorted(delivered.items()):
                assert int(bank.stock[h]) - 1 == n + (sum(marks) if marked else 0)
                pay(bank, array("i", [h]) * n)
        else:
            delivered.update(cohort(bank, region, cohorts[name]))
        tapes[name] = since(bank, start)
    assert delivered.total() == 13 and not bank.remaining
    return dict(tapes=tapes, starts=start_books)


def run(held):
    rows = {}
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    source_library = (
        radial["CUT"].parent
        / "transverse_survey/reciprocal_beams/boundary_range/free_return/source_records.py"
    )
    get_source = run_path(str(source_library))["source_archive"]
    for seed in (1499, 1500, 1503) if held else (1502, 1501):
        original = get_source(seed)
        sites = {int(h): s for h, s in original["sites"].items()}
        cold = radial["Settlement"](
            radial["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        cuts = list(radial["rims"](sites, cold.a.sink))[:9]
        region = cuts[8][0]
        stations = sorted({v for _, rim in cuts for edge in rim for v in edge})
        halo = sorted(region - cuts[7][0])[:4]
        pairs = radial["switches"](cold)
        for m in range(16):
            source = radial["settle"](
                cold, [p[(m >> i) & 1] for i, p in enumerate(pairs)]
            )
            assert (
                since(source, checkpoint(cold))
                == original["modes"]["location"]["runs"][str(m)]["words"]
            )
            bits = [int(source.debit[h] - source.credit[h]) - 3 for h in DONORS]
            assert all(b in (0, 1) for b in bits)
            for mode in ("balanced", "opposed"):
                early = [h for h, b in zip(DONORS, bits) if b]
                late = [h for h, b in zip(DONORS, bits) if not b]
                for h, b in zip(halo, bits, strict=True):
                    n = 1 if mode == "balanced" else 2 * (1 - b)
                    early.extend([h] * n)
                    late.extend([h] * (2 - n))
                for when in ("during", "after"):
                    a = trial(source, region, stations, early, late, when, True)
                    assert a == trial(
                        source, region, stations, early, late, when, False
                    )
                    if when == "after" and seed == 1502:
                        tape = a["tapes"]
                        homes = tape["early"].keys() | tape["late"].keys()
                        assert {
                            h: tape["early"].get(h, "") + tape["late"].get(h, "")
                            for h in homes
                        } == archive[f"{seed}/{m}/{mode}"]["pulses"]
                    rows[f"{seed}/{m}/{mode}/{when}"] = a
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required")
    raw = json.dumps(run(args.held), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / ("held-books.json.gz" if args.held else "books.json.gz")
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "All marked source and free-flight histories agree with the unmarked payment controls."
    )
