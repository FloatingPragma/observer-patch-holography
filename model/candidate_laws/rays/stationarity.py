"""Count completions of public Rays books. No physical area is used."""

from collections import Counter
from itertools import pairwise, product
from math import comb, log2
import json

from model.candidate_laws.rays.geometry.records import read, SEEDS
from model.candidate_laws.rays.projection import dot_code
from model.candidate_laws.rays.run import calibration


def entropy(p):
    return -p * log2(p) - (1 - p) * log2(1 - p)


def first_page(page, obs, roots, F, m, total):
    """Count exact exterior multiplicities at fixed m for the full first write."""
    visible = sorted({a for a, _ in page})
    # Each factor counts distinct sign strings by the visible substring
    # and number of aligned steps. Unseen laps contribute a binomial factor.
    table = Counter({("", 0): 1})
    unseen = F
    for a in visible:
        path = sorted(k for k in obs if k[0] == a)
        dots = [dot_code(obs[i][0], obs[j][0]) for i, j in pairwise(path)]
        unseen -= sum(abs(d) == 1 for d in dots)
        factor = Counter()
        for signs in product((-1, 1), repeat=len(path)):
            codes = [x * y * d for (x, y), d in zip(pairwise(signs), dots, strict=True)]
            if -5 in codes:
                continue
            reading = "".join(
                "+" if s > 0 else "-"
                for k, s in zip(path, signs, strict=True)
                if k in page
            )
            factor[reading, codes.count(1)] += 1
        updated = Counter()
        for (left, b), n in table.items():
            for (right, c), z in factor.items():
                updated[left + right, b + c] += n * z
        table = updated
    outside_starts = 2 ** (len(roots) - len(visible))
    counts = Counter()
    for (word, b), n in table.items():
        if 0 <= m - b <= unseen:
            counts[word] += n * outside_starts * comb(unseen, m - b)
    assert sum(counts.values()) == total
    measured = "".join("+" if obs[k][1] > 0 else "-" for k in sorted(page))
    assert counts[measured] > 0
    least = min(counts, key=lambda w: (counts[w], w))
    most = min(counts, key=lambda w: (-counts[w], w))
    kd = log2(counts[most] / counts[least])
    assert kd > 0
    return dict(
        keys=sorted(page),
        measured=measured,
        feasible=len(counts),
        completion_histogram={
            str(d): n for d, n in sorted(Counter(counts.values()).items())
        },
        transfer_from=least,
        transfer_to=most,
        openness_derivative_bits=round(kd, 10),
    )


def count(n, seed, code):
    books, entries = read(n, seed)
    # Recover port and sign from the complete translated word, never from
    # archive dictionary order or metadata about the prescribed programme.
    obs = {k: code[tuple(map(tuple, word))] for k, word in entries.items()}
    roots = {a for a, j in obs}
    steps = {}
    classes = {}
    for a in sorted(roots):
        path = sorted(k for k in obs if k[0] == a)
        assert [k[1] for k in path] == list(range(1, len(path) + 1))
        r = 0
        classes[path[0]] = 0
        for i, j in pairwise(path):
            q, x = obs[i]
            v, y = obs[j]
            d = dot_code(q, v)
            if abs(d) == 5:
                assert 5 * x * y == d
            else:
                steps[i, j] = x * y * d
                r += 1
            classes[j] = r
    F = len(steps)
    m = sum(v == 1 for v in steps.values())
    assert 0 < m < F
    assert all(v in (-1, 1) for v in steps.values())
    # Under uniform book counting each visible independent sign contributes
    # one bit. The actual aligned increments have mean 1/sqrt(5).
    gaps = Counter()
    for pages in books.values():
        known = {}
        for page in pages:
            for k in page:
                known.setdefault(k[0], set()).add(classes[k])
            distances = [y - x for s in known.values() for x, y in pairwise(sorted(s))]
            gaps[len(distances) == 0] += 1
            loss = sum(1 - entropy((1 + 5 ** (-d / 2)) / 2) for d in distances)
            assert (loss == 0) == (not distances)
        assert len(distances) == F
    ticks = {k: t for t, page in enumerate(books[0], 1) for k in page}
    i, j = min(steps, key=lambda pair: (max(ticks[k] for k in pair), pair))
    # One product is the inside. Exterior coordinates include all lap starts
    # and every remaining free product. Counts are exact integers.
    plus = 2 ** len(roots) * comb(F - 1, m - 1)
    minus = 2 ** len(roots) * comb(F - 1, m)
    Z = 2 ** len(roots) * comb(F, m)
    assert plus + minus == Z and plus * F == Z * m
    p = m / F
    kd = log2(plus / minus)
    sd = log2((1 - p) / p)
    assert abs(sd + kd) < 1e-12

    def deficit(x):
        return log2(Z) - entropy(x) - x * log2(plus) - (1 - x) * log2(minus)

    eps = min(p, 1 - p) / 4
    assert abs(deficit(p)) < 1e-12 and min(deficit(p - eps), deficit(p + eps)) > 0
    one_gap = 1 - entropy((1 + 5 ** (-0.5)) / 2)
    return dict(
        homes=n,
        seed=seed,
        starts=len(roots),
        free_products=F,
        aligned=m,
        full_book_bits=len(roots) + F,
        unconditional=dict(
            nonempty_prefixes=sum(gaps.values()),
            saturated=gaps[True],
            not_saturated=gaps[False],
            whole_book_gap_bits=round(F * one_gap, 10),
            one_product_gap_bits=round(one_gap, 10),
        ),
        observed=dict(
            home=0,
            pair=[i, j],
            both_by_write=max(ticks[i], ticks[j]),
            product=steps[i, j],
        ),
        full_first_write=first_page(books[0][0], obs, roots, F, m, Z),
        fixed_total=dict(
            plus=str(plus),
            minus=str(minus),
            stock=str(Z),
            entropy_derivative_bits=round(sd, 10),
            openness_derivative_bits=round(kd, 10),
            analytic_step=round(eps, 12),
            deficits_bits=[round(deficit(s), 11) for s in (p - eps, p, p + eps)],
        ),
    )


def check():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    code = calibration()
    return [count(n, s, code) for n in (20, 80) for s in SEEDS]


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
