"""Give the same interior reporters the same funds in all sixteen preparation histories."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FUNDS = {0: 1, 9: 1, 18: 3, 7: 3, 5: 3}


def funded_locally(words):
    excess = 0
    for w in words:
        excess += 1 if w & 7 < 3 else -1
        if excess > 0:
            return True
    return False


def run(ann):
    cut = ann.parents[1]
    law = run_path(str(cut / "acquire.py"))
    pay = run_path(str(cut / "source_telemetry/held_work/measure.py"))["pay"]
    read = run_path(str(HERE / "read.py"))
    originals = read["load"](ann / "books.json.gz")["1502"]["arms"]
    exterior = ann / "regional_algebra/stock/exterior"
    after_inside = run_path(str(exterior / "acquire.py"))["mount"]
    exterior_alone = read["load"](exterior / "books.json.gz")
    setup = read["load"](cut / "books-202-1500.json.gz")
    sites = {int(h): row for h, row in setup["sites"].items()}
    base = law["Settlement"](
        law["prepare"](202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    records = {}
    for mask in range(8):
        for donor in (0, 3):
            label = f"{mask}/{donor}"
            pre = law["settle"](
                base, [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))]
            )
            prior = law["paid_words"](base, pre)
            assert prior == originals[label]
            active = funded_locally(bytes.fromhex(prior.get("9", "")))
            starts = {h: int(pre.credit[h] + pre.debit[h]) for h in FUNDS}
            cases = {}
            joint = {}
            for mode in ("enabled", "held18", "heldMarker"):
                bank = law["reserve"](pre, FUNDS)
                law["advance_reserved"](bank, FUNDS, limit=0)
                assert all(
                    bank.funding_log[h, starts[h]][-1] == amount
                    and bank.stock[h] == 1 + amount
                    for h, amount in FUNDS.items()
                )

                def heard(receiver, payer):
                    code = 3 + list(pre.priority[receiver]).index(payer)
                    return any(
                        w & 7 == code for w in bank.words(receiver)[starts[receiver] :]
                    )

                pay(bank, array("i", [0]))
                if active:
                    pay(bank, array("i", [9]))
                if mode != "held18" and heard(18, 9):
                    pay(bank, array("i", [18] * 3))
                if heard(7, 18):
                    pay(bank, array("i", [7] * 3))
                if mode != "heldMarker":
                    pay(bank, array("i", [5] * 3))
                cases[mode] = law["paid_words"](pre, bank)
                if mode == "enabled":
                    # Pass this exact continuing bank; the next mount only adds its
                    # new reservation. Its local 4/6 predicates use pre-report pages.
                    assert any(bank.stock[h] != pre.stock[h] for h in FUNDS)
                    assert int(bank.credit[4]) == int(pre.credit[4])
                    later = after_inside(law, pay, sites, bank, prior, "report")
                    standard = exterior_alone[f"1502/{label}"]
                    assert later == standard["books"]["report"]
                    assert int(bank.credit[4]) == standard["credit4"]
                    joint = dict(
                        credit4=int(bank.credit[4]),
                        exteriorWords=later,
                        combined={
                            str(h): cases[mode].get(str(h), "") + later.get(str(h), "")
                            for h in (0, 4)
                        },
                    )

            counts = {
                h: [
                    int(base.credit[h]),
                    int(base.debit[h]),
                    int(pre.credit[h]),
                    int(pre.debit[h]),
                ]
                for h in (0, 9)
            }
            records[label] = dict(clocks=counts, cases=cases, joint=joint)
    return records


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(run(ann.resolve()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if o.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reacquired 48 interior windows and 16 sequential exterior surveys on the continuing native banks."
    )
