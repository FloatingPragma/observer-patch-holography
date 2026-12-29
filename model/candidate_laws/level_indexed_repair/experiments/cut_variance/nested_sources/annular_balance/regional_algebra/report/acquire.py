"""Perform locally enabled full turns on the 0–3 working door after clearance."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HOMES = (0, 3)


def first_positive(tape):
    excess = 0
    for page, word in enumerate(tape, 1):
        excess += 1 if word & 7 < 3 else -1
        if excess > 0:
            return page
    return None


def native(ann):
    cut = ann.parents[1]
    law = run_path(str(cut / "acquire.py"))
    loader = run_path(str(HERE / "read.py"))["load"]
    original = loader(ann / "books.json.gz")
    held = loader(ann / "regional_algebra/held/sources.json.gz")
    held_rims = loader(ann / "regional_algebra/held/books.json.gz")
    topology = loader(cut / "books-202-1500.json.gz")
    sims = {int(h): v for h, v in topology["sites"].items()}
    rims = list(
        run_path(str(cut / "shared/measure.py"))["rims"](sims, topology["sink"])
    )
    observers = {str(h) for r in (3, 4, 5) for e in rims[r][1] for h in e}
    pay = run_path(str(cut / "source_telemetry/held_work/measure.py"))["pay"]
    result = {}
    for seed in (1500, 1502, 1507, 1508):
        opening = law["Settlement"](
            law["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        arms = {}
        for mask, donor in [(m, d) for m in range(8) for d in HOMES] + [
            (6, 5),
            (0, None),
        ]:
            bystanders = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
            grants = ([] if donor is None else [donor]) + bystanders
            source = law["settle"](opening, grants)
            assert (source.stock[source.a.active] == 1).all()
            key = f"{mask}/{donor}" if donor is not None else "blank"
            old = law["paid_words"](opening, source)
            prior = {str(h): old.get(str(h), "") for h in HOMES}
            if seed in (1500, 1502) and donor in HOMES:
                assert old == original[str(seed)]["arms"][key]
            if seed in (1507, 1508):
                assert prior == held[str(seed)]["arms"][key]
                if donor in HOMES:
                    assert {
                        h: w for h, w in old.items() if h in observers
                    } == held_rims[str(seed)][key]
            starts = {}
            for h in HOMES:
                counters = Counter(int(w) & 7 for w in source.words(h))
                assert all(counters[i] == int(source.sent[h, i]) for i in range(3))
                starts[h] = {
                    "ordinalCounts": [counters[i] for i in range(6)],
                    "page": int(source.credit[h] + source.debit[h]),
                    "credit": int(source.credit[h]),
                }
                assert starts[h]["page"] == sum(counters.values())
            tests = {}
            registered = {
                h: first_positive(bytes.fromhex(prior[str(h)])) is not None
                for h in HOMES
            }
            for mode in ("conditional", "disabled", "unconditional"):
                budgets = {h: 3 for h in HOMES}
                bank = law["reserve"](source, budgets)
                law["advance_reserved"](bank, budgets, limit=0)
                assert all(
                    bank.funding_log[h, starts[h]["page"]][-1] == 3
                    and bank.stock[h] == 4
                    for h in HOMES
                )
                assert not bank.remaining
                for h in HOMES:
                    if mode == "unconditional" or (
                        mode == "conditional" and registered[h]
                    ):
                        pay(bank, array("i", [h] * 3))
                tests[mode] = dict(
                    words=law["paid_words"](source, bank),
                    surplus={h: int(bank.stock[h]) - 1 for h in HOMES},
                )
            arms[key] = dict(prior=prior, starts=starts, tests=tests)
        result[str(seed)] = arms
        print("Replayed", seed, flush=True)
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Assertions required.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(
        native(ann.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if o.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 216 native conditional-report and control windows.")
