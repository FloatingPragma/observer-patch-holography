"""Recover a receiving turn from signed paths with one entire contact removed."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
WAITS = runpy.run_path(str(HERE / "waits.py"))
Contacts = WAITS["Contacts"]


def load(radius=0, name="unaligned"):
    rows = json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))
    for row in rows:
        n = row["sizes"][radius]
        for field in ("sites", "names", "doors", "slots"):
            row[field] = row[field][:n]
        row["arms"]["fresh"]["pages"] = row["arms"]["fresh"]["pages"][:n]
    return rows


def visible(c, hidden):
    """Only matched ends on other contacts, with no guessed timestamps."""
    for (i, j), payments in c.sent.items():
        if {i, j} == hidden:
            continue
        for k, ticket in payments:
            if k <= 32 and ticket in c.arrival:
                n = c.arrival[ticket][0]
                if n <= 32:
                    yield (i, k), (j, n)


def chart(payments):
    """Independent origins. Reject path disagreement or reversed local marks."""
    edges = defaultdict(list)
    for u, v in payments:
        edges[u].append((v, 1))
        edges[v].append((u, -1))
    seen = {}
    for root in edges:
        if root in seen:
            continue
        seen[root] = root, 0
        todo = [root]
        while todo:
            u = todo.pop()
            for v, sign in edges[u]:
                proposed = root, seen[u][1] + sign
                if v not in seen:
                    seen[v] = proposed
                    todo.append(v)
                elif seen[v] != proposed:
                    raise ValueError("Inconsistent routes")
    last = {}
    for (i, k), (root, t) in sorted(seen.items()):
        if (root, i) in last and last[root, i] >= t:
            raise ValueError("Inconsistent local order")
        last[root, i] = t
    return seen


def bracket(times):
    """Interpolate only between original marks. A full local turn takes at least two steps."""
    filled = times.copy()
    for (i, k), (root, t) in times.items():
        if times.get((i, k+2)) == (root, t+4):
            point = (root, t+2)
            if filled.setdefault((i, k+1), point) != point:
                raise ValueError("Inconsistent bracket")
    return filled


def predict(times, i, j):
    by_date = {point: k for (u, k), point in times.items() if u == j}
    if len(by_date) != sum(u == j for u, k in times):
        raise ValueError("Ambiguous mark")
    return {k: by_date.get((root, t+1)) for (u, k), (root, t) in times.items() if u == i}


def compare(c, interpolate=False):
    for i, j in WAITS["TREE"] + [(5, 0)]:
        times = chart(visible(c, {i, j}))
        dates = bracket(times) if interpolate else times
        for src, dst in ((i, j), (j, i)):
            guesses = predict(dates, src, dst)
            for k, ticket in c.sent[src, dst]:
                if 3 <= k <= 15:
                    guess = guesses.get(k)
                    actual = c.arrival[ticket][0]
                    local = c.cost(src, dst, k, actual) == 1
                    isolated = (src, k) not in times or (dst, actual) not in times
                    yield src, dst, k, guess, actual, local, isolated


def score(c, interpolate=False):
    result = Counter()
    for i, j, k, guess, actual, local, isolated in compare(c, interpolate):
        result["tested"] += 1
        result["isolated"] += int(isolated)
        result["local_misses"] += int(not local)
        if guess is not None:
            result["answered"] += 1
            result["wrong"] += int(guess != actual)
            result["recovered"] += int(not local and guess == actual)
    return result


if __name__ == "__main__":
    old = WAITS["CIRCUIT"]["READER"]["load"]()
    for sample in (old, load()):
        for arm in sample[0]["arms"]:
            total = Counter()
            for row in sample:
                total.update(score(Contacts(row, arm)))
            print(arm, dict(total))
    for radius in (1, 2, 4):
        counts = Counter()
        for row in load(radius):
            counts.update(score(Contacts(row, "fresh")))
        print("radius", radius, dict(counts))
    for name in ("unaligned", "bracket"):
        counts = Counter()
        for row in load(1, name):
            counts.update(score(Contacts(row, "fresh"), True))
        print("interpolated", name, dict(counts))
