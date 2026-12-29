"""Read the pulse-order partitions and validate conditional Fourier bounds independently."""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
SHUTTER = (HERE.parents[3] / "experiments/particle_identification/families"
           / "chiral_count/flavour/product_command/shutter")
NATIVE = run_path(str(SHUTTER / "read.py"))
TARGET = "33363974"
ORDERS = tuple("".join(p) for p in permutations("012"))


def partition(signatures):
    classes = {}
    for key, value in signatures.items():
        classes.setdefault(value, []).append(key)
    return tuple(sorted(tuple(sorted(members)) for members in classes.values()))


def check_fourier(groups):
    # Coordinates in 1, omega for omega = exp(i*pi/3). Both arithmetic and
    # ideal analyzer probabilities are exact, independent of native emissions.
    roots = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    for group in groups:
        frequencies = []
        for k in range(6):
            parts = [roots[k * ORDERS.index(order) % 6] for order in group]
            a, b = map(sum, zip(*parts))
            frequencies.append(Fraction(a*a + a*b + b*b, 36))
        assert frequencies[0] == Fraction(len(group)**2, 36)
        assert sum(frequencies) == Fraction(len(group), 6)
        assert max(frequencies) / sum(frequencies) == Fraction(len(group), 6)


def check():
    with gzip.open(SHUTTER / "books.json.gz", "rt") as handle:
        cases = [c for c in json.load(handle) if str(c["target"]) == TARGET]
    with gzip.open(HERE / "books.json.gz", "rt") as handle:
        panels = json.load(handle)
    found = {}
    for records, case in zip(panels, cases, strict=True):
        donors = list(map(str, case["donors"]))
        assert len(records) == 6 * 8 and donors[2] == "33363969"
        inputs = [case["start"]["pages"][u] for u in donors]
        missing = [(NATIVE["SLOTS"] - set(row)).pop() for row in inputs]
        final_contacts = None
        for mask in range(8):
            exterior = [{}, {}]
            winners = {}
            for order in ORDERS:
                trial = case["trials"][order]
                prefix = trial["prefix"]
                registered = bytes.fromhex(prefix["words"][TARGET])
                observed = tuple(donors.index(str(case["priority"][TARGET][b % 8 - 3]))
                                 for b in registered[1:])
                assert len(registered) == 4 and observed == tuple(map(int, order))
                immediate, final = records[f"{order}/{mask}"]
                for j, panel in enumerate((immediate, final)):
                    assert bytes.fromhex(panel["words"][TARGET]).startswith(registered)
                    assert panel["pages"][TARGET] == prefix["pages"][TARGET]
                    exterior[j][order] = json.dumps(NATIVE["exterior"](panel, TARGET), sort_keys=True)
                immediate_payments = NATIVE["contacts"](immediate, case)
                assert immediate_payments.total() == 21 + 10*mask.bit_count()
                assert sum(map(sum, immediate["funding"].values())) == 18 + 10*mask.bit_count()
                paid = NATIVE["contacts"](final, case)
                if final_contacts is None:
                    final_contacts = paid
                assert paid == final_contacts and paid.total() == 635
                assert sum(map(sum, final["funding"].values())) == 51
                if mask in (0, 7):
                    arm = trial["choices"]["reply" if mask == 0 else "shutter"]
                    assert immediate == arm[0 if mask == 0 else 1] and final == arm[-1]
                exposed = []
                for k, (u, slot) in enumerate(zip(donors, missing, strict=True)):
                    if mask & (1 << ((k-1) % 3)):
                        continue
                    candidates = [i for i, row in enumerate(inputs) if slot in row]
                    winning = next(int(i) for i in order if int(i) in candidates)
                    page = inputs[winning][slot]
                    assert immediate["pages"][u][slot] == final["pages"][u][slot] == page
                    exposed.append(winning)
                winners[order] = tuple(exposed)
            groups = partition(winners)
            assert partition(exterior[0]) == partition(exterior[1]) == groups
            check_fourier(groups)
            if mask == 1:
                assert groups == (("012",), ("021", "201"), ("102", "120"), ("210",))
                for word, writer_date in (("012", [33363996, 1]), ("021", [33360896, 2])):
                    assert records[f"{word}/1"][0]["pages"][donors[0]]["6"] == writer_date
            if mask == 2:
                for word, author in (("021", 33363992), ("201", 33363969)):
                    assert records[f"{word}/2"][0]["pages"][donors[1]]["5"] == [author, 1]
            sizes = tuple(sorted(map(len, groups)))
            protected = mask.bit_count()
            ceilings = (Fraction(sum(n*n for n in sizes), 36), Fraction(max(sizes), 6))
            summary = sizes, Fraction(len(sizes), 6), *ceilings
            assert found.setdefault(protected, summary) == summary
    assert len(panels) == len(cases) == 2
    assert found == {
        0: ((1, 1, 1, 1, 1, 1), 1, Fraction(1, 6), Fraction(1, 6)),
        1: ((1, 1, 2, 2), Fraction(2, 3), Fraction(5, 18), Fraction(1, 3)),
        2: ((3, 3), Fraction(1, 3), Fraction(1, 2), Fraction(1, 2)),
        3: ((6,), Fraction(1, 6), 1, 1),
    }
    return found


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions on.")
    found = check()
    for k, (sizes, order, phase, heralded) in sorted(found.items()):
        print(f"{k} pages protected: classes {sizes}, order score {order}, "
              f"conditional phase ceiling {phase} (accepted: {heralded}).")
    a = Fraction(5, 6)
    at_a = min(a/3, a/6+Fraction(1, 9))/a
    assert at_a == Fraction(3, 10)
    expected = [["4", "635"], [str(found[1][1]), str(found[2][1])],
                [str(found[1][2]), str(found[1][3])], [str(a), str(at_a)]]
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("courier-order-phase", ["OW-01", "OW-12"])
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == expected
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
