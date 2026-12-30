"""Source-row exhaustion for two tasks together with their sign within one contact."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
models = runpy.run_path(str(HERE / "bound.py"))
Counts, weights = models["Counts"], models["Q"]
expand = models["solver"]["expand"]


def branch(test, domains, local):
    """Keep ambiguous distant rows. A local contradiction suffices."""
    choices = [(domains[i].bit_count(), i) for i in local if domains[i].bit_count() > 1]
    if not choices:
        return True
    _, i = min(choices)
    options = domains[i]
    while options:
        trial = domains.copy()
        bit = options & -options
        options -= bit
        trial[i] = bit
        if test.prune(trial, [i]) and branch(test, trial, local):
            return True
    return False


def survives(test, target, local):
    """Cover every legal source row without branching on free exterior traffic."""
    domains = test.domains(target, expand({target}))
    if not test.prune(domains, range(len(domains))):
        return False
    options = domains[test.root]
    while options:
        trial = domains.copy()
        bit = options & -options
        options -= bit
        trial[test.root] = bit
        if test.prune(trial, [test.root]) and branch(test, trial, local):
            return True
    return False


def exclude():
    counts = Counter()
    signs = {}
    distances = Counter()
    for w in sorted(weights):
        test = Counts(w, weights, weights[w], ready={}, units=2)
        candidates = expand(test.targets)
        assert candidates <= set(test.sites)
        balls = [{w}]
        for _ in range(5):
            balls.append(expand(balls[-1]))
        local = [i for i, u in enumerate(test.sites) if u in balls[2]]
        for target in sorted(candidates - balls[1]):
            if survives(test, target, local):
                assert target in balls[5], (w, target)
                distance = next(i for i, b in enumerate(balls) if target in b)
                distances[distance] += 1
                sign = 2 * weights[w] % 3
                assert signs.setdefault(target, sign) == sign
        counts[test.cap] += len(candidates - balls[5])
    return sorted(counts.items()), sorted(distances.items()), len(signs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(exclude())
