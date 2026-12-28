"""Bounds against hidden complete transfers, with an independent count per release."""
from math import log, sqrt

from .analysis import D, G


def mixture_limit(n, count, t, mean):
    """One of ten one-sided Bernstein tests. A negative discriminant rejects the family."""
    if t not in range(5):
        raise ValueError("The separation proof covers delays zero through four")
    target = D*G**t*(1 if t < 4 else 64/81)
    p = log(1000)/count
    # Conditional mean lies between -.36*target and target. Bound the
    # added variance by (1+.36)*target times the deficit from target.
    a = target-mean + 4*p/3
    b = 2*p*1.36*target
    v = 2*p*1.8/(3*n)
    disc = v+a*b+b*b/4
    if disc < 0:
        raise ValueError("Count model rejected")
    upper = a+b/2+sqrt(disc)
    if upper < 0:
        raise ValueError("No compatible deficit")
    return min(1., upper/(.64*target))


def limits(record):
    if record["literal"]:
        raise ValueError("Use the echo service")
    n, count = record["n"], record["count"]
    a = record["arms"][0]
    means = [a["sums"][t]/(3*n*count*3**t) for t in range(4)]
    means.append((a["sums"][4]-17*record["lag_four"])/(98*3*n*count))
    return [mixture_limit(n, count, t, x) for t, x in enumerate(means)]


if __name__ == "__main__":
    import json
    from pathlib import Path

    for line in Path(__file__).with_name("receipts.jsonl").read_text().splitlines():
        row = json.loads(line)
        if not row["literal"]:
            print(row["n"], " ".join(f"{bound:.6f}" for bound in limits(row)))
