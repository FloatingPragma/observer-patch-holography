"""Compare a deposited job bill with a return, then compose independently measured tables."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "ledger.py"))
D = L["D"]


def products(values):
    assert len(values) == 2306
    mean = F(sum(values[:2304]), 2304)
    c = [v-mean for v in values]
    moments = [sum(c[i]*c[i+k] for i in range(2304)) for k in range(3)]
    return mean, tuple(m/moments[0] for m in moments)


def compose(table):
    bills = D["READ"]
    old = bills["read"](D["BILLS"] / "jobs.json.gz", bills["DIGEST"])
    # Verify signed jobs separately from the new short runs.
    checked = bills["check"]()
    for label in D["LABELS"]:
        for order in D["M"]["ORDERS"]:
            row = old[label][order]
            observations, _ = bills["measured"](bytes.fromhex(row["requested"]))
            for i in range(2):
                lookup = table[label, i]
                assert set(lookup) == set(D["GRID"])
                prediction = [lookup[D["code"](b)] for b in observations]
                mean, correlations = products(prediction)
                count, target = checked[label, order][0][i]
                assert mean == (9, 7)[i] - count
                assert correlations == target


def check(audit=None):
    counts, missed = Counter(), Counter()
    table, paired, cross, flipped = {}, {}, {}, 0
    for label, i, flip, s, idx, key, paid, result in L["trials"](audit):
        start, group, arrival, first, second, launch, issue, at_y, reply, back, gap, donor = result
        assert group == start-2
        if key in ("ten", "spent"):
            counts[key] += 1
            missed[key] += start != D["forecast"](paid)[i]
            continue
        assert first and second
        budget = paid if key == "kept" else key
        assert start == D["forecast"](budget)[i]
        assert table.setdefault((label, i), {}).setdefault(budget, start) == start
        counts["funded"] += 1
        if key != "kept" and key != paid:
            counts["reallocated"] += 1
        else:
            # Match trial and control by local inquiry, independent of the refund label.
            name = (label, i, flip, s, idx)
            if key == "kept":
                assert paired.pop(name) == result
            else:
                paired[name] = result
            if not i and s == (0, 0):
                assert (launch, issue, at_y, reply, back) == (5, 15, 6, 7, 7)
                assert (start, gap, donor) == (7+idx, 2+idx, (32676866, 32670748)[idx])
                assert arrival == (7+flip if not idx else 8)
        name = (label, i, s, idx, key)
        if flip:
            prev = cross.pop(name)
            assert prev[0] == start
            flipped += prev[2] != arrival
        else:
            cross[name] = result
    assert not paired and not cross
    assert counts == dict(ten=144, spent=144, funded=1296, reallocated=1008)
    assert missed == dict(ten=24, spent=92)
    compose(table)
    return counts["funded"], flipped, missed["spent"], missed["ten"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Funded, moved by priority, spent misses, pulse-ten misses", check())
