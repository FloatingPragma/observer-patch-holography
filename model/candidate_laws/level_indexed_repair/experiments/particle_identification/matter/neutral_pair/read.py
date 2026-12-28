"""Independently read closed cuts, local tickets, capture inventories and task payments."""

from collections import Counter, defaultdict
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
A, B, TRAP, TASK = 1841, 332, 345, 350


def append_books(*cases):
    out = {}
    for books in cases:
        for home, word in books.items():
            out[home] = out.get(home, "") + word
    return out


def read(words, rosters, prior=None):
    prior = prior or {}
    sent, got = {}, {}
    views = defaultdict(list)
    for h, w in words.items():
        u = int(h)
        doors, priority = rosters[h]
        previous = bytes.fromhex(prior.get(h, ""))
        counts = Counter(b % 8 for b in previous)
        credits = sum(b % 8 >= 3 for b in previous)
        for i, b in enumerate(bytes.fromhex(w), len(previous) + 1):
            op = b % 8
            counts[op] += 1
            incoming = op >= 3
            if incoming:
                v = priority[op - 3]
                side = rosters[str(v)][0].index(u)
                ident = (v, side, counts[op])
                table = got
                credits += 1
            else:
                v = doors[op]
                ident = (u, op, counts[op])
                table = sent
            assert ident not in table
            table[ident] = (b // 8, v if not incoming else u)
            views[u].append((incoming, v, i, credits, ident))
    assert sent == got
    edges = Counter((k[0], v) for k, (_mask, v) in sent.items())
    return edges, views


def flux(edges, region):
    return sum(n * (int(u in region) - int(v in region)) for (u, v), n in edges.items())


def score():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(data["query"]) == 18
    expected_grants = {
        "off": [],
        "A": [A],
        "B": [B],
        "together": [A, B],
        "A-B": [A, B],
        "B-A": [B, A],
    }
    views = {}
    report = {}
    hits = Counter()
    for key, row in data["trials"].items():
        priority, early, mode = key.split("/")
        roster = data["rosters"][priority]
        prime, opening = read(row["prime"], roster)
        donor = A if early == "A" else 369
        assert prime == Counter({(donor, 328): 1})
        assert opening[328][0][3] == 1
        before = append_books(row["prime"], *row["flight"])
        flight, book = read(append_books(*row["flight"]), roster, row["prime"])
        job, job_view = read(row["task"], roster, before)
        survey, _ = read(row["inventory"], roster, before)
        inventory = {u: flux(survey, {u}) for u in data["query"]}
        occupied = sorted(u for u, n in inventory.items() if n == 1)
        assert set(inventory.values()) <= {0, 1}
        grants = Counter(expected_grants[mode])
        for u in (
            set(inventory) | set(data["near"]) | {h for edge in flight for h in edge}
        ):
            assert grants[u] - flux(flight, {u}) == int(u in occupied)
        assert occupied == (
            [] if not grants else [TRAP] if grants.total() == 1 else [TRAP, 1852]
        )
        assert job == (Counter({(TRAP, TASK): 1}) if grants else Counter())
        if grants:
            assert book[TRAP][0] == (True, B, 1, 1, (B, 2, 1))
            assert job_view[TASK][0] == (True, TRAP, 1, 1, (TRAP, 1, 1))
        if mode == "A":
            arc = data["arcs"][1 if early == "A" else 0]
            assert flight == Counter(zip(arc, arc[1:] + [TRAP], strict=True))
        if mode == "B":
            assert flight == Counter({(B, TRAP): 1})
        hits.update(
            prime=sum(prime.values()),
            flight=sum(flight.values()),
            task=sum(job.values()),
            survey=sum(survey.values()),
        )
        views[key] = flight
        report[key] = dict(
            deposits=occupied,
            task=len(job_view[TASK]),
            scienceWork=sum(flight.values()),
        )
    summaries = {}
    for p, rosters in data["rosters"].items():
        group = set(data["near"])
        regions = {
            "A": {A},
            "B": {B},
            "A+neighbors": {A, *rosters[str(A)][0]},
            "B+neighbors": {B, *rosters[str(B)][0]},
            "ring+side": group,
            "ring+side+trap": group | {TRAP},
        }
        for prime in ("A", "other"):
            a = views[f"{p}/{prime}/A"]
            b = views[f"{p}/{prime}/B"]
            pairs = {name: [flux(a, r), flux(b, r)] for name, r in regions.items()}
            assert pairs == {
                "A": [1, 0],
                "B": [0, 1],
                "A+neighbors": [1, 0],
                "B+neighbors": [-1, 0],
                "ring+side": [1, 1],
                "ring+side+trap": [0, 0],
            }
            summaries[f"{p}/{prime}"] = pairs
    return dict(
        preparations=len(report),
        matchedWorkingTransfers=dict(hits),
        cuts=summaries,
        readings=report,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = HERE / "readings.json"
    result = score()
    payload = json.dumps(result, indent=2) + "\n"
    if args.write:
        output.write_text(payload)
    assert output.read_text() == payload
    print(result["preparations"], "histories", result["matchedWorkingTransfers"])
