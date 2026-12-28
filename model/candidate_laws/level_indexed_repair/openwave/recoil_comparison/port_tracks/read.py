"""Reconstruct each track from bilateral notebooks and check exact turn thresholds."""

import argparse
from collections import Counter
from decimal import Decimal, localcontext
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "experiments/particle_identification"))
from matter.neutral_pair.read import read, append_books  # noqa: E402

SETTINGS = {
    "p-low": (1835, 3),
    "p-high": (1834, 6),
    "n-low": (1836, 7),
    "n-high": (1838, 2),
    "reference": (1, 0),
}


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def follow(words, roster, prior=None):
    """At each step exactly one spendable surplus has the remaining issue."""
    counts, views = read(words, roster, prior)
    balance = Counter()
    for (u, v), n in counts.items():
        balance[u] += n
        balance[v] -= n
    assert sorted(x for x in balance.values() if x) == [-1, 1]
    u = next(k for k, v in balance.items() if v == 1)
    route = [u]
    index = Counter()
    for _ in range(counts.total()):
        paid, v, _, _, ticket = views[u][index[u]]
        assert not paid
        index[u] += 1
        received, payer, _, _, other_ticket = views[v][index[v]]
        assert received and u == payer and ticket == other_ticket
        index[v] += 1
        route.append(v)
        u = v
    assert all(index[x] == len(rows) for x, rows in views.items())
    return route, views


def cutoff(n, k, milli):
    # Compare threshold in MeV against milli/1000 without rounding sqrt(5).
    residual = 511 * (2 * n + 5 * k) - 2 * milli
    if residual < 0:
        return -1
    scaled = residual**2 - 5 * (511 * k) ** 2
    return (scaled > 0) - (scaled < 0)


def threshold(n, k):
    with localcontext() as c:
        c.prec = 45
        return str(
            (Decimal(".511") * (n + k * (5 - Decimal(5).sqrt()) / 2)).quantize(
                Decimal(".000000001")
            )
        )


def task(book, prior, roster, end, witness, expected):
    assert book["0"] == {}
    edges, view = read(book["1"], roster, prior)
    assert edges == Counter([(end, witness)] if expected else [])
    if expected:
        assert view[witness][0][:4] == (True, end, 1, 1)
    return view


def audit():
    book = load("books.json.gz")
    marker = load("labels.json.gz")
    spine = book["spine"]
    assert len(spine) == len(set(spine)) == 1841
    assert book["working"] == 10200 and book["gateways"] == [0, 1, 7]
    end, witness = spine[-2:]
    report = dict(end=end, witness=witness, referencePayer=spine[-3], tracks={})
    traces = {}
    for order in ("standard", "reversed"):
        modes = book["modes"][order]
        roster = book["intakes"][order]
        late_words = set()
        for label, (L, k) in SETTINGS.items():
            shot = modes[label]
            assert shot["openingResidents"] == book["working"] - 2
            path, view = follow(shot["flight"], roster)
            assert len(path) == L + 2 and path[-2:] == [spine[-3], end]
            given = [
                (i, path[i])
                for i in range(1, len(path) - 1)
                if path[i - 1] == path[i + 1]
            ]
            assert len(given) == k
            assert all(
                len(set(roster[str(u)][0])) == 3 and -1 not in roster[str(u)][1]
                for u in path
            )
            assert view[end][0][:4] == (True, spine[-3], 1, 1)
            # Removing each back-and-forth gives the registered simple suffix.
            backbone = path.copy()
            for index, _ in reversed(given):
                a, b, c = path[index - 1], path[index], path[index + 2]
                doors = roster[str(a)][0]
                assert (doors.index(b) + 1) % 3 == doors.index(c) and b not in spine
                assert [r[3] for r in view[a] if r[0]] == [1, 2]
                del backbone[index : index + 2]
            assert backbone == spine[-len(backbone) - 1 : -1]
            task(shot["tasks"], shot["flight"], roster, end, witness, True)
            audit_case = marker[order][label]
            changed = audit_case["updatedFlight"]
            assert set(changed) <= set(shot["flight"])
            marked = shot["flight"] | changed
            assert follow(marked, roster)[0] == path
            task(audit_case["tasks"], marked, roster, end, witness, True)
            assert all(
                (int(w, 16) >> 3) == 2
                for w in [marked[str(end)], audit_case["tasks"]["1"][str(witness)]]
            )
            late_words.add(
                (
                    marked[str(end)],
                    audit_case["tasks"]["1"][str(end)],
                    audit_case["tasks"]["1"][str(witness)],
                )
            )
            if label != "reference":
                mid = 938300 if label.startswith("p") else 939600
                assert cutoff(L - k, k, mid - 50) > 0 and cutoff(L - k, k, mid + 50) < 0
                assert cutoff(L - k, k, mid) == (-1 if label.endswith("low") else 1)
            reading = dict(
                start=path[0],
                payments=len(path) - 1,
                different=L - k,
                returns=k,
                returnSites=[u for _, u in given],
                distinctInteriorRegisters=len(set(path[1:-1])),
                endpointMask=int(shot["flight"][str(end)], 16) >> 3,
                idealThresholdMeV=threshold(L - k, k),
            )
            if order == "standard":
                traces[label] = path
                report["tracks"][label] = reading
            else:
                assert reading == report["tracks"][label] and path == traces[label]
        assert len(late_words) == 1
        for name, expected in (("dark", False), ("direct", True)):
            shot = modes[name]
            assert shot["flight"] == {}
            task(shot["tasks"], {}, roster, end, witness, expected)
        interrupted = modes["interrupted"]
        assert interrupted["openingResidents"] == book["working"] - 3
        first, _ = follow(interrupted["flight"], roster)
        after, _ = follow(interrupted["resumption"], roster, interrupted["flight"])
        assert first[-1] == after[0] == interrupted["stop"]
        assert first + after[1:] == traces["n-high"]
        task(interrupted["tasks"], interrupted["flight"], roster, end, witness, False)
        task(
            interrupted["resumedTasks"],
            append_books(interrupted["flight"], interrupted["resumption"]),
            roster,
            end,
            witness,
            True,
        )
        report["interruption"] = dict(
            site=first[-1], before=len(first) - 1, after=len(after) - 1
        )
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(audit(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as out:
            out.write(result)
    assert path.read_text() == result
    print(result, end="")
