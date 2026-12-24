"""Exercise clock covers using actual, independently prepared Fold launches."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from itertools import combinations

from .. import architecture
from .release import all_records, issue, reference


@lru_cache(maxsize=2)
def plans(n):
    _, records = all_records(n)
    logs = [[frozenset(x for x, _ in page) for page in row] for row in records]
    arms = list(map(set, reference(n)["arms"]))
    assert all(not a & b for a, b in combinations(arms, 2))
    names = set().union(*logs[0])
    for arm in arms:
        assert arm <= names
        assert all(arm & batch for row in logs for batch in row)
    return logs, arms


def verify(n, control, marker, addresses, seed):
    logs, arms = plans(n)
    g = architecture.bind()[n]
    arm = arms[control % 2]
    selected = set(arm)
    if control == 2:
        selected -= logs[0][1]
    if marker is not None:
        selected.add(marker)
    keys = {addresses[name] for name in selected}
    report, raw = issue(g, seed, False, keys)
    assert issue(g, seed, True, keys) == (report, raw)
    seen = set()
    for h, log in enumerate(logs):
        expected = [
            {addresses[label] for label in page & selected}
            for page in log
            if page & selected
        ]
        actual = list(map(set, report[h]))
        assert actual == expected
        if control < 2:
            assert len(actual) == len(log)
        if marker is not None:
            e = addresses[marker]
            signal = next((k, p[e]) for k, p in enumerate(report[h]) if e in p)
            seen.add(signal[1])
            k = next(k for k, page in enumerate(log) if marker in page)
            if control < 2:
                assert signal[0] == k
            elif h == 0:
                assert k > 1 and signal[0] == k - 1
    assert len(seen) == int(marker is not None)
    return raw, next(iter(seen), None)


def verify_signal(args):
    n, marker, addresses, seed = args
    logs, arms = plans(n)
    digest = sha256()
    signals = set()
    runs = reads = paired = shifted = 0
    for i in range(2):
        if marker is not None and marker in arms[i]:
            continue
        raw, s = verify(n, i, marker, addresses, seed)
        signals.add(s)
        runs += 1
        reads += n * int(marker is not None)
        digest.update(raw)
    assert len(signals) == 1
    if marker is not None and runs == 2:
        paired = n
    if (
        marker is not None
        and marker not in arms[0]
        and any(marker in p for p in logs[0][2:])
    ):
        raw, s = verify(n, 2, marker, addresses, seed)
        assert s in signals
        digest.update(raw)
        shifted = 1
    return digest.digest(), (runs, reads, paired, shifted)


def collect(n, workers):
    addresses, _ = all_records(n)
    logs, _ = plans(n)
    assert set(addresses) == set.union(*(set(page) for page in logs[0]))
    seed = 570000000 if n == 20 else 580000000
    markers = [None] + sorted(addresses)
    digest = sha256()
    totals = [0] * 4
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for raw, row in pool.map(
            verify_signal, ((n, k, addresses, seed + j) for j, k in enumerate(markers))
        ):
            digest.update(raw)
            for i, v in enumerate(row):
                totals[i] += v
    result = [totals, digest.hexdigest()]
    assert result == reference(n)["sparse"]
    return totals
