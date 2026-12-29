"""Match both ends of every transfer on the enrolled regional reports."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
regions = run_path(str(HERE / "regions.py"))
ROOT = regions["ROOT"]


def decode(reader, states, path, sites, local, episode):
    parent, order = regions["tree"](path)
    totals = []
    load = Counter()
    for k, frame in enumerate(episode["frames"]):
        start = states[ROOT]
        assert episode["rootMarks"][k] == [
            start["credit"],
            start["credit"] + start["debit"],
        ]
        words = reader["book"](frame)
        traffic, both = reader["payments"](states, words)
        assert sum(traffic.values()) == len(both)
        load.update(traffic)
        for h in order:
            received = sum(traffic[v, h] for v, p in parent.items() if p == h)
            subtotal = 1 + local[h][k] + received
            if h == ROOT:
                totals.append(subtotal)
            else:
                assert all(traffic[h, n] == subtotal for n in sites[h]["near"])
        states = reader["after_source"](states, words)
    s = states[ROOT]
    assert episode["rootMarks"][2] == [s["credit"], s["credit"] + s["debit"]]
    assert totals == episode["rootTotals"]
    answers = [v - len(path) for v in totals]
    assert answers == [sum(v[k] for v in local.values()) for k in (0, 1)]
    return answers, load, states


def measure(lab, reader, source_book):
    cases = lab["load"](HERE / "regional-books.json.gz")
    assert len(cases) == 33
    sites = {int(k): v for k, v in source_book["sites"].items()}
    first = regions["region"](sites, 4)
    second = regions["region"](sites, 6)
    paths = {"4": first, "6": second, "tag": first[: first.index(ROOT) + 1]}
    assert (
        len(lab["boundary"](set(first), sites)) == 13
        and len(lab["boundary"](set(second), sites)) == 15
    )
    gross, example, predictions = {}, {}, {}
    for m in [str(i) for i in range(16)] + ["blank"]:
        tape = (
            {} if m == "blank" else source_book["modes"]["location"]["runs"][m]["words"]
        )
        placement = reader["book"](tape)
        start = reader["after_source"](sites, placement)
        flow, _ = reader["payments"](sites, placement)
        net2 = sum(flow[2, n] - flow[n, 2] for n in sites[2]["near"])
        assert net2 in (0, 1)
        reference = {}
        for swap in [0] if m == "blank" else [0, 1]:
            states = start
            nets = {}
            for name, path in paths.items():
                ep = cases[f"{m}/{swap}"][name]
                if name == "tag":
                    bit = 0 if swap else net2
                    local = {h: (0, 0) for h in path}
                    local[2] = (bit, 1 - bit)
                else:
                    local = {}
                    for h in path:
                        outside = [n for n in sites[h]["near"] if n not in path]
                        counts = [
                            sum(flow[h, n] for n in outside),
                            sum(flow[n, h] for n in outside),
                        ]
                        local[h] = counts[::-1] if swap else counts
                ans, load, states = decode(reader, states, path, sites, local, ep)
                if swap:
                    assert reference[name] == load
                else:
                    reference[name] = load
                if name == "tag":
                    funded = ans[0]
                else:
                    target = int(name)
                    canonical = ans[::-1] if swap else ans
                    if not swap:
                        gross[m, target] = canonical
                    else:
                        assert gross[m, target] == canonical
                    nets[target] = canonical[0] - canonical[1]
                if m in ("0", "blank") and not swap:
                    example[f"{m}/{name}"] = dict(
                        gross=ans,
                        marks=ep["rootMarks"],
                        reportTickets=sum(load.values()),
                    )
            if m == "blank":
                assert nets == {4: 0, 6: 0} and net2 == 0
            else:
                # Use the branch bit only when both aggregate readings leave the branch open.
                possibilities = set()
                for b1 in (0, 1):
                    for b2 in (0, 1):
                        for b3 in (0, 1):
                            if nets == {4: 2 - b1 - b2, 6: 2 - b1 - b3}:
                                possibilities.add(
                                    (
                                        b1,
                                        (1 if not b3 else 3)
                                        if b1 == 0
                                        else (2 if not b2 else 4),
                                    )
                                )
                answers = {c for b, c in possibilities}
                if len(answers) > 1:
                    answers = {c for b, c in possibilities if b == 1 - funded}
                [selected] = answers
                predictions[int(m), swap] = selected
    return gross, example, predictions
