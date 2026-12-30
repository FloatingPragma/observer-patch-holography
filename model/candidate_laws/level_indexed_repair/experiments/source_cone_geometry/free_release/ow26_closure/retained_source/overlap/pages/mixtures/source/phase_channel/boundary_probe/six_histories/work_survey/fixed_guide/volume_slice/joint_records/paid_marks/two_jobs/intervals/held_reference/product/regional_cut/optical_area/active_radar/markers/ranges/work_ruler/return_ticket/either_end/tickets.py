"""Match the two first receptions to their latest contributing paid launch tickets."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MIRROR = run_path(str(HERE.parent / "reader.py"))
matching_tickets = MIRROR["matching_tickets"]
backward = MIRROR["backward"]


def latest_ticket(row, first, first_receipt, tag, positive, graph, incoming, past):
    home, lo = first
    if first_receipt not in past:
        past[first_receipt] = backward(graph, first_receipt)
    (signer,) = (n for n in graph[first_receipt] if n[0] != first_receipt[0])
    if signer not in past:
        past[signer] = backward(graph, signer)
    page = bytes.fromhex(row["words"][str(home)])
    for i in range(len(page), lo - 1, -1):
        issue = (home, i)
        received = incoming.get(issue)
        if bool(page[i - 1] // 8 & tag) != positive:
            continue
        if received != first_receipt and (not positive or received not in past[signer]):
            continue
        assert received in past[first_receipt] and page[i - 1] % 8 < 3
        paid = bytes.fromhex(row["words"][str(received[0])])[received[1] - 1]
        assert paid % 8 >= 3 and paid // 8 == page[i - 1] // 8
        return issue
    raise ValueError(("No contributing launch", first, first_receipt, tag))


def return_ticket(row, original, positive, graph, incoming, past):
    start, held, first_response, end = original
    a = latest_ticket(row, start, held, 1, positive, graph, incoming, past)
    c = latest_ticket(row, first_response, end, 2, positive, graph, incoming, past)
    return [a, held, c, end]


def check():
    from collections import Counter
    from fractions import Fraction as Q
    from graphlib import TopologicalSorter
    from itertools import product

    work = run_path(str(HERE.parents[1] / "read.py"))
    radar = work["RADAR"]
    markers, load = work["MARKERS"], radar["load"]
    panel = load(markers.parents[1] / "held.json.gz")
    survey_area_factor = work["check_purchases"](panel)
    books = {mode: load(markers / (mode + ".json.gz")) for mode in ("fresh", "notch")}
    charts = load(HERE / "charts.json.gz")
    assert charts.keys() == panel["samples"].keys() and len(charts) == 8
    vertices = panel["vertices"]
    changed, relays, total = Counter(), Counter(), Counter()
    mask = bytes(w & ~24 for w in range(256))
    extensions = 0
    for name, specimen in panel["samples"].items():
        raw = specimen["zero"]
        baseline = {h: bytes.fromhex(s).translate(mask) for h, s in raw.items()}
        graph = radar["history"](raw, panel["roster"])
        order = list(TopologicalSorter(graph).static_order())
        incoming, past = matching_tickets(graph), {}
        paths = [{} for _ in vertices]
        for mode, archive in books.items():
            assert (
                archive["vertices"] == vertices
                and archive["samples"].keys() == charts.keys()
            )
            for key, row in archive["samples"][name].items():
                assert baseline == {
                    h: bytes.fromhex(s).translate(mask) for h, s in row["words"].items()
                }
                a, b, gate, dwell = map(int, key.split("/"))
                first = radar["nodes"](row, vertices[a], vertices[b], mode == "fresh")
                if None in first:
                    assert first[3] is None
                    continue
                launch, land, reply, end = return_ticket(
                    row, first, mode == "fresh", graph, incoming, past
                )
                assert (
                    reply
                    == MIRROR["return_ticket"](
                        row, first, mode == "fresh", graph, incoming, past
                    )[2]
                )
                paths[a][mode, b, gate, dwell] = launch, land, reply, end
                changed[mode, "launch"] += launch != first[0]
                changed[mode, "reply"] += reply != first[2]
                relays[mode, incoming[launch] != land, incoming[reply] != end] += 1
                total[mode] += 1
        for a, (shots, corners) in enumerate(zip(paths, charts[name], strict=True)):
            owner = vertices[a]
            page = bytes.fromhex(raw[str(owner)])
            credits = [(owner, i) for i, w in enumerate(page, 1) if w % 8 >= 3]
            ticks = {n: Q(j) for j, n in enumerate(credits, 1)}
            unanchored = sorted(
                {n for route in shots.values() for n in route} - ticks.keys()
            )
            peers = [b for b in range(4) if b != a]
            for bits, (den, values) in zip(
                product((0, 1), repeat=3), corners, strict=True
            ):
                lengths = {
                    b: Q(work["BOUNDS"][tuple(sorted((a, b)))][bit], 100)
                    for b, bit in zip(peers, bits, strict=True)
                }
                fixed = ticks | {
                    n: Q(t, den) for n, t in zip(unanchored, values, strict=True)
                }
                for (_, b, _, _), points in shots.items():
                    launch, land, reply, end = (fixed[n] for n in points)
                    assert launch < land < reply < end
                    assert (
                        radar["SCALES"][a] * (land - launch + end - reply) == lengths[b]
                    )
                radar["check_extension"](graph, order, fixed)
                extensions += 1
    assert total == {"fresh": 384, "notch": 184} and extensions == 256
    assert changed == {
        ("fresh", "launch"): 304,
        ("fresh", "reply"): 316,
        ("notch", "launch"): 136,
        ("notch", "reply"): 152,
    }
    assert relays == {
        ("fresh", False, False): 192,
        ("fresh", True, True): 192,
        ("notch", False, False): 184,
    }
    print("Later contributing issue than first marked issue", sorted(changed.items()))
    print("Relayed on outward and return legs", sorted(relays.items()))
    print(
        f"All 568 complete two-leg records fit both measured work tetrahedra using {extensions} exact full-order extensions."
    )
    print(
        f"The same timing box admits the volume-preserving area factor {survey_area_factor}."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
