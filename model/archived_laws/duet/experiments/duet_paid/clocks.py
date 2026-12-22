"""Check both local readiness records against the rate seen by the payment detector."""

import gzip
from hashlib import sha256
import json
from math import exp, sqrt

from scipy.stats import beta

from . import read, weigh


def repayments():
    for name, result in (("meter", "weigh"), ("delays", "resolved")):
        raw = gzip.decompress((read.BASE / (name + ".json.gz")).read_bytes())
        expected = json.loads((read.BASE / (result + ".json")).read_bytes())
        assert sha256(raw).hexdigest() == expected["sha256"]
        for row in json.loads(raw):
            groups = [(None, row[-1])] if name == "meter" else row[-1]
            for _, records in groups:
                for r in records:
                    back = r[-1]
                    assert (back is not None) == (r[4] == [-1, 1])
                    if back is not None:
                        yield row[0], back


def count(rows):
    counts = {d: [0, 0, 0] for d in (0, 2, 16)}
    for d, (status, a, b, before, answers, after) in rows:
        assert (status, a, b) == ("transferred", 19, 5)
        q = {0: 6, 2: 7, 16: 21}[d]
        assert before[:4] == [1, 1, q, q + 1] and after[:4] == [1, 1, q + 1, q]
        read.approved(answers)
        counts[d][0] += 1
        for home, value in enumerate(answers[0], 1):
            counts[d][home] += int(value == "ready")
    return counts


def report():
    counts = count(repayments())
    changes = json.loads((read.BASE / "resolved.json").read_bytes())["changes"]
    results = []
    tail = 0.01 / 12
    for i, home in enumerate((5, 19)):
        for d, (total, *hits) in counts.items():
            k = hits[i]
            low = float(beta.ppf(tail, k, total - k + 1)) if k else 0.0
            high = float(beta.isf(tail, k + 1, total - k)) if k < total else 1.0
            excess = {0: 0, 2: 1, 16: 15}[d]
            expected = exp((3 + sqrt(5) - 6 - i - excess) / 32)
            item = dict(
                post=d,
                home=home,
                total=total,
                ready=k,
                interval=[low, high],
                expected=expected,
                agrees=low <= expected <= high,
            )
            if d == 0:
                blank = (low, high)
            else:
                if not blank[0]:
                    raise ValueError("No positive reference rate")
                ratio = (low / blank[1], high / blank[0])
                tests = []
                for p in changes:
                    if p["d"] == d:
                        compatible = any(
                            weigh.overlap(
                                ratio, (a, b if b is not None else float("inf"))
                            )
                            for a, b in p["ratios"]
                        )
                        tests.append(dict(split=p["split"], compatible=compatible))
                assert sorted(t["split"] for t in tests) == [4, 8]
                item.update(ratio=ratio, native=exp(-excess / 32), tests=tests)
            results.append(item)
    return results


def main():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    results = json.loads(json.dumps(report(), allow_nan=False))
    path = read.BASE / "clocks.json"
    if path.exists():
        read.compare(results, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(results, f, indent=2, allow_nan=False)
            f.write("\n")
    for item in results:
        print(item)


if __name__ == "__main__":
    main()
