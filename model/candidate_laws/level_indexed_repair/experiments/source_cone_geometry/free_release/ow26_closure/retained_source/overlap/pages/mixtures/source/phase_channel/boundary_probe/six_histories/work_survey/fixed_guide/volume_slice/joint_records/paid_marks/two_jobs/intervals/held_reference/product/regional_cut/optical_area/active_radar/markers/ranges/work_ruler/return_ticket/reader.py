"""Identify the latest active mirror issue whose signed ticket can reach D."""


def matching_tickets(parents):
    incoming = {}
    for destination, preds in parents.items():
        cross = [n for n in preds if n[0] != destination[0]]
        assert len(cross) <= 1
        if cross:
            (issue,) = cross
            assert issue not in incoming
            incoming[issue] = destination
    return incoming


def backward(parents, endpoint):
    reaches = {endpoint}
    todo = [endpoint]
    while todo:
        e = todo.pop()
        for p in parents[e]:
            if p not in reaches:
                reaches.add(p)
                todo.append(p)
    return reaches


def return_ticket(row, original, positive, parents, incoming, past):
    a, b, first_issue, d = original
    if d not in past:
        past[d] = backward(parents, d)
    mirror = b[0]
    page = bytes.fromhex(row["words"][str(mirror)])
    for i in range(len(page), b[1], -1):
        issue = (mirror, i)
        target = incoming.get(issue)
        if target not in past[d] or bool(page[i - 1] // 8 & 2) != positive:
            continue
        assert page[i - 1] % 8 < 3 and issue[1] >= first_issue[1]
        remote = bytes.fromhex(row["words"][str(target[0])])[target[1] - 1]
        assert remote % 8 >= 3 and remote // 8 == page[i - 1] // 8
        if not positive:
            # A missing bit is only visible directly from the mirror.
            if target != d:
                continue
        return [a, b, issue, d]
    raise ValueError(("No paid return ticket", original))


def check():
    from collections import Counter
    from fractions import Fraction as Q
    from graphlib import TopologicalSorter
    from itertools import product
    from pathlib import Path
    from runpy import run_path

    here = Path(__file__).resolve().parent
    work = run_path(str(here.parent / "read.py"))
    radar = work["RADAR"]
    markers = work["MARKERS"]
    load = radar["load"]
    base = load(markers.parents[1] / "held.json.gz")
    distort = work["check_purchases"](base)
    vertices = base["vertices"]
    charts = load(here / "charts.json.gz")
    assert charts.keys() == base["samples"].keys() and len(charts) == 8
    books = {mode: load(markers / (mode + ".json.gz")) for mode in ("fresh", "notch")}
    mask = bytes(w & ~24 for w in range(256))
    complete, moved, relayed, outbound = Counter(), Counter(), Counter(), Counter()
    checked = 0
    for name, prep in base["samples"].items():
        raw = prep["zero"]
        graph = radar["history"](raw, base["roster"])
        order = list(TopologicalSorter(graph).static_order())
        receipts, past = matching_tickets(graph), {}
        issuer = {heard: issue for issue, heard in receipts.items()}
        assert len(issuer) == len(receipts)
        baseline = {h: bytes.fromhex(s).translate(mask) for h, s in raw.items()}
        paths = [{} for _ in vertices]
        for mode, archive in books.items():
            assert (
                archive["vertices"] == vertices
                and archive["samples"].keys() == charts.keys()
            )
            for key, row in archive["samples"][name].items():
                a, b, gate, dwell = map(int, key.split("/"))
                assert baseline == {
                    h: bytes.fromhex(s).translate(mask) for h, s in row["words"].items()
                }
                old = radar["nodes"](row, vertices[a], vertices[b], mode == "fresh")
                if None in old:
                    assert old[-1] is None
                    continue
                dates = return_ticket(row, old, mode == "fresh", graph, receipts, past)
                paths[a][mode, b, gate, dwell] = dates
                ticket, first_return = dates[2:]
                heard = receipts[ticket]
                # A one-ticket positive seed must reach the sender of D's actual
                # payment (or be that very payment). A prior event only at D's
                # home could order D without putting a bit on its arriving ticket.
                last_issue = issuer[first_return]
                if last_issue not in past:
                    past[last_issue] = backward(graph, last_issue)
                assert heard == first_return or (
                    mode == "fresh" and heard in past[last_issue]
                )
                # A is deliberately the first marked launch. Check separately
                # how often its particular ticket can feed B's first reception.
                launch, first_land = dates[:2]
                first_payer = issuer[first_land]
                if first_payer not in past:
                    past[first_payer] = backward(graph, first_payer)
                launch_dest = receipts.get(launch)
                reaches_b = launch_dest == first_land or (
                    mode == "fresh" and launch_dest in past[first_payer]
                )
                outbound[mode] += reaches_b
                relayed[mode] += heard != first_return
                moved[mode] += old[2] != dates[2]
                complete[mode] += 1
        if name in radar["BAD"]:
            prompt = paths[2]["fresh", 1, 9, 0]
            delayed = paths[2]["fresh", 1, 9, 3]
            assert prompt == delayed and receipts[prompt[2]][0] == vertices[0]
        for a, (shots, proofs) in enumerate(zip(paths, charts[name], strict=True)):
            page = bytes.fromhex(raw[str(vertices[a])])
            ticks = [(vertices[a], j) for j, w in enumerate(page, 1) if w % 8 >= 3]
            fixed_ticks = {p: Q(t) for t, p in enumerate(ticks, 1)}
            free = sorted(
                {n for nodes in shots.values() for n in nodes} - fixed_ticks.keys()
            )
            peers = [b for b in range(len(vertices)) if b != a]
            for bits, (den, nums) in zip(
                product((0, 1), repeat=3), proofs, strict=True
            ):
                expected_length = {
                    b: Q(work["BOUNDS"][tuple(sorted((a, b)))][bit], 100)
                    for b, bit in zip(peers, bits, strict=True)
                }
                fixed = fixed_ticks | {
                    n: Q(v, den) for n, v in zip(free, nums, strict=True)
                }
                for (_, b, _, _), ns in shots.items():
                    start, heard, returned, end = (fixed[n] for n in ns)
                    assert start < heard < returned < end
                    assert (
                        radar["SCALES"][a] * (heard - start + end - returned)
                        == expected_length[b]
                    )
                radar["check_extension"](graph, order, fixed)
                checked += 1
    assert complete == {"fresh": 384, "notch": 184} and checked == 256
    assert moved == {"fresh": 316, "notch": 152}
    assert relayed == {"fresh": 192, "notch": 0}
    assert outbound == {"fresh": 80, "notch": 48}
    print(
        "Completed shots",
        dict(complete),
        "later contributing issue",
        dict(moved),
        "via another receiver",
        dict(relayed),
    )
    print("First outbound issue itself can carry the first landing", dict(outbound))
    print(
        f"{checked} full strict-DAG extensions. Both measured work tetrahedra fit every shot at all four fixed scales."
    )
    print(
        f"Return clocks still admit a volume-preserving change in LMR area by a factor {distort}."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
