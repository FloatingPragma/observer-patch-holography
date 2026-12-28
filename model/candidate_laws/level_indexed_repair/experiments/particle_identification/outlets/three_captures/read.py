"""Match both books, test record order, and enumerate all solvent source assignments."""

import argparse
from collections import Counter
from graphlib import TopologicalSorter
import gzip
import itertools
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from matter.neutral_pair.read import append_books, read


def causal_order(views):
    graph, arrival, emission = {}, {}, {}
    for u, rows in views.items():
        for incoming, _, entry, _, ticket in rows:
            event = (u, entry)
            graph[event] = {(u, entry - 1)} if entry > rows[0][2] else set()
            (arrival if incoming else emission)[ticket] = event
    assert arrival.keys() == emission.keys()
    for ticket, event in arrival.items():
        graph[event].add(emission[ticket])
    order = tuple(TopologicalSorter(graph).static_order())
    past = {}
    for event in order:
        past[event] = set(graph[event])
        for parent in graph[event]:
            past[event].update(past[parent])
    return order, past


def allocations(views, positions):
    """Follow each spendable grant in every solvent way through the dated tickets."""
    order, _ = causal_order(views)
    records = {(u, row[2]): row for u, rows in views.items() for row in rows}
    for event in order:
        u = event[0]
        incoming, _, _, _, ticket = records[event]
        old, new = (ticket, u) if incoming else (u, ticket)
        after = set()
        for state in positions:
            for i, loc in enumerate(state):
                if loc == old:
                    after.add(state[:i] + (new,) + state[i + 1 :])
        assert after, "Paid ticket has no solvent assignment"
        positions = after
    return positions


def check_originals(sites, roster, case, flight, marked):
    """Recover the first label-0/1 original from compact tickets and the opening."""
    books = append_books(flight, case["query"])
    _, views = read(books, roster)
    order, past = causal_order(views)
    masks = Counter(
        {sites["hub"]: 4, sites["relays"][0]: 2, sites["inputs"][0]: int(marked)}
    )
    words = {int(u): bytes.fromhex(raw) for u, raw in books.items()}
    cut = {int(u): len(bytes.fromhex(raw)) for u, raw in flight.items()}
    pages, at_issue, at_capture, authors = {}, {}, {}, {}
    for u, entry in order:
        incoming, _, _, credit, ticket = views[u][entry - 1]
        payload = words[u][entry - 1] // 8
        if incoming:
            joined = masks[u] | payload
            if joined == 3 and joined != masks[u]:
                # A first exact meeting seals the local credit; a received
                # original can be copied only into an empty page.
                assert u not in pages
                stamp = (u, credit)
                authors[stamp] = (u, entry)
                pages[u] = stamp
            masks[u] = joined
            carried = at_issue[ticket]
            if u not in pages and carried is not None:
                pages[u] = carried
        else:
            assert payload == masks[u]
            at_issue[ticket] = pages.get(u)
        if cut.get(u) == entry and u in pages:
            at_capture[str(u)] = list(pages[u])
    assert at_capture == case["flightPages"]
    assert {str(u): list(pages[u]) for u in sites["tasks"] if u in pages} == case[
        "witnessPages"
    ]
    return authors, past


def verify_case(sites, roster, case, marked):
    inputs, traps, tasks = (sites[k] for k in ("inputs", "traps", "tasks"))
    prior = {}
    positions = {(None, None, None)}
    for group, frame in zip(case["admissions"], case["flight"], strict=True):
        positions = {
            tuple(u if u in group else loc for u, loc in zip(inputs, state))
            for state in positions
        }
        _, views = read(frame, roster, prior)
        positions = allocations(views, positions)
        prior = append_books(prior, frame)
    _, views = read(prior, roster)
    authors, past = check_originals(sites, roster, case, prior, marked)
    deposits = [u for u in traps if u in views]
    for u in deposits:
        assert len(views[u]) == 1 and views[u][0][0] and views[u][0][2:4] == (1, 1)
    assert all(
        {u for u in state if u is not None} == set(deposits) for state in positions
    )
    edges, query = read(case["query"], roster, prior)
    due = [(u, v) for u, v in zip(traps, tasks) if u in deposits]
    assert edges == Counter(due)
    for u, v in due:
        assert query[u][0][2:4] == (2, 1) and query[v][0][2:4] == (1, 1)
    # Componentwise ablation is tested on all eight joint funding subsets.
    grants = {u for group in case["admissions"] for u in group}
    assert deposits == [v for u, v in zip(inputs, traps) if u in grants]
    return dict(
        deposits=deposits,
        positions=positions,
        words=prior,
        authors=authors,
        past=past,
        unordered=all(
            (u, 1) not in past[v, 1] for u, v in itertools.permutations(deposits, 2)
        ),
        hub=views.get(sites["hub"], []),
    )


def score():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    expected_mounts = {
        f"{h}/{r}/{p}" for h in (1841, 330) for r in range(3) for p in range(2)
    }
    assert set(archive) == expected_mounts
    result = {}
    for key, bank in sorted(archive.items()):
        sites, rows = bank["sites"], bank["trials"]
        modes = [str(n) for n in range(8)] + ["parentFirst", "helpersFirst"]
        assert set(rows) == {f"{flag}/{mode}" for flag in (0, 1) for mode in modes}
        traps, tasks = sites["traps"], sites["tasks"]
        author = [sites["relays"][0], 1]
        outputs = {
            name: verify_case(
                sites, bank["rosters"], case, marked=name.startswith("1/")
            )
            for name, case in rows.items()
        }
        for mode in modes:
            dark, light = outputs[f"0/{mode}"], outputs[f"1/{mode}"]
            assert dark["positions"] == light["positions"]
            assert rows[f"0/{mode}"]["witnessPages"] == {}
            case = rows[f"1/{mode}"]
            expected = bool(
                light["deposits"]
                and traps[0] in light["deposits"]
                and mode != "helpersFirst"
            )
            for trap, task in zip(traps, tasks):
                page = author if expected and trap in light["deposits"] else None
                assert case["flightPages"].get(str(trap)) == page
                assert case["witnessPages"].get(str(task)) == page

        full = outputs["1/7"]
        early = outputs["1/parentFirst"]
        late = outputs["1/helpersFirst"]
        origin = full["authors"][tuple(author)]
        for trap, witness in zip(traps, tasks):
            assert origin in full["past"][trap, 1]
            assert (trap, 1) in full["past"][witness, 1]
        assert all(
            (u, 1) not in full["past"][v, 1]
            for u, v in itertools.permutations(tasks, 2)
        )
        assert full["unordered"]
        assert full["positions"] == set(itertools.permutations(traps))
        assert early["positions"] == {
            (traps[0], a, b) for a, b in itertools.permutations(traps[1:])
        }
        assert {state[0] for state in late["positions"]} == {traps[0]}
        assert full["words"].keys() == early["words"].keys()
        different = [
            int(u) for u in full["words"] if full["words"][u] != early["words"][u]
        ]
        assert different == [sites["hub"]]
        for field in ("flightPages", "query", "witnessPages"):
            assert rows["1/7"][field] == rows["1/parentFirst"][field]

        def first_hub_payment(result):
            return next(row[3] for row in result["hub"] if not row[0])

        assert first_hub_payment(full) == 3 and first_hub_payment(early) == 1
        result[key] = dict(
            traps=traps,
            witnesses=tasks,
            original=author,
            subsets={str(i): outputs[f"1/{i}"]["deposits"] for i in range(8)},
            possibleParentCapture={
                k: sorted({s[0] for s in outputs["1/" + k]["positions"]})
                for k in ("7", "parentFirst", "helpersFirst")
            },
            firstHubPaymentCredit=[first_hub_payment(full), first_hub_payment(early)],
            unorderedJointCapturePairs=3,
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    output = parser.parse_args()
    data = json.dumps(score(), indent=2) + "\n"
    path = HERE / "readings.json"
    if output.write:
        path.write_text(data)
    assert path.read_text() == data
    print(
        "Verified every ticket, three independently payable captures, 6 joint assignments and 2 parent-first assignments on each of 12 mountings."
    )
