"""Read the enrollment and every funded response from the two ends of its ticket."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "recurring_charge"
prior = runpy.run_path(str(PRIOR / "read.py"))
read_books = prior["read_books"]
PLUS, ZERO, G, W, A, B = 32676884, 32676874, 32676889, 32676876, 32670739, 32676879
OUTPUTS = (A, B, G)


def ticket(words, roster, src, dst, mark):
    local, paid = read_books(words, roster)
    assert paid == {(src, dst, mark): 1}
    assert local[dst] == [("in", src, mark)] and len(local) == 2


def check(panel, reference):
    roster = reference["roster"]
    source, marked = panel["source"], panel["marked"]
    old_flight = reference["cases"]["plus" if source == PLUS else "zero"]["frames"]
    path = [source, *prior["ROUTE"]]
    assert len(panel["prefix"]) == len(old_flight) == 17
    for i, (words, old_words) in enumerate(
        zip(panel["prefix"], old_flight, strict=True)
    ):
        ticket(words, roster, path[i], path[i + 1], int(marked))
        # Recover the original complete flight after muting the supplied test mark.
        assert {
            k: bytes(w % 8 for w in bytes.fromhex(v)).hex() for k, v in words.items()
        } == old_words
    assert W not in path and path[-1] == G
    assert [
        tuple(arm[k] for k in ("release", "pilot")) for arm in panel["crosses"]
    ] == list(product((False, True), repeat=2))
    rates = {}
    for arm in panel["crosses"]:
        release, pilot = arm["release"], arm["pilot"]
        incoming = []
        for on, event, u, mark in (
            (release, arm["admission"], G, int(marked)),
            (pilot, arm["control"], A, 2 * int(marked)),
        ):
            if on:
                assert event["status"] == 0
                ticket(event["words"], roster, u, W, mark)
                incoming.append(mark)
            else:
                assert event is None
        outgoing_mark = sum(incoming)
        assert len(arm["settings"]) == 3
        for k, setting in enumerate(arm["settings"]):
            assert setting["grants"] == k and setting["credit"] == len(incoming)
            events = setting["issues"]
            assert len(events) == k + len(incoming) + 1
            assert events[-1] == {"status": 8, "words": {}}
            ports = []
            for j, event in enumerate(events[:-1]):
                port = OUTPUTS[j % 3]
                assert event["status"] == 0
                ticket(event["words"], roster, W, port, outgoing_mark)
                ports.append(port)
            rates[release, pilot, k] = Counter(ports)
    for k in range(3):
        dark, signal, pilot, both = (
            rates[s, p, k] for s, p in ((0, 0), (1, 0), (0, 1), (1, 1))
        )
        assert signal == pilot == dark + Counter({OUTPUTS[k]: 1})
        assert both == pilot + Counter({OUTPUTS[(k + 1) % 3]: 1})


if __name__ == "__main__":
    with gzip.open(PRIOR / "books.json.gz") as stream:
        prior_panels = {
            p["priority"]: p for p in json.load(stream)["panels"] if not p["gap"]
        }
    with gzip.open(HERE / "books.json.gz") as stream:
        panels = json.load(stream)
    assert [(p["priority"], p["marked"], p["source"]) for p in panels] == list(
        product((0, 1), (False, True), (PLUS, ZERO))
    )
    for p in panels:
        check(p, prior_panels[p["priority"]])
    print("96 settings. The isolated calibration finds all three excess outputs.")
    print("With the pilot present the marginal signal changes output in 3/3 settings.")
