"""Withhold competing writers and test an ordinary release after the joint receipt."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "acquire.py"))
control = run_path(
    str(HERE.parents[1] / "shell_balance/marker_flights/vacancy/check.py")
)


def run(width):
    from continuation import reserve

    launches = {}
    groups = lab["read"](HERE.parent / "books.json.gz")["2"]["groups"]
    sites = [home for group in groups for home in group]

    def launch(arm, bank, receiver, interior, loc, give, words, pages):
        start = bank
        rows = []
        vacancy = None
        for n in range(1, 25):
            previous = bank
            bank = give(previous, [receiver])
            events = words(bank, previous)
            count = int(bank.credit[loc(receiver)] - previous.credit[loc(receiver)])
            rows.append([count, events])
            if (
                vacancy is not None
                or not count
                or set(map(int, events)).intersection(interior)
            ):
                continue
            first = bytes.fromhex(events[str(receiver)])[0] % 8
            assert first < 3
            target = lab["RIG"]["chart"](receiver)[first]
            altered = reserve(previous, [])
            assert altered.stock[loc(target)] == 1
            altered.stock[loc(target)] -= 1
            altered.stock[altered.a.sink] += 1
            assert pages(altered, receiver) == pages(previous, receiver)
            stopped = control["continue_copy"](altered, loc, receiver, {})
            vacancy = {"admission": n, "target": target, **stopped}
        prices = {}
        for phase, cut in (("before", start), ("after", bank)):
            measurements = {}
            for home in sites:
                child = give(cut, [home])
                records = words(child, cut)
                first = bytes.fromhex(records[str(home)])[0]
                assert first % 8 < 3
                peer = lab["RIG"]["chart"](home)[first % 8]
                assert any(word % 8 >= 3 for word in bytes.fromhex(records[str(peer)]))
                # A quiet one-grant probe has exactly one first issue; the paid
                # path reader checks its address against the neighbour's book.
                measurements[home] = [first, peer, records[str(peer)]]
            prices[phase] = measurements
        launches[arm] = {
            "prices": prices,
            "initial": pages(start, receiver),
            "final": pages(bank, receiver),
            "shots": rows,
            "vacancy": vacancy,
        }

    basic = lab["capture"](width, ("both",), launch)
    ref = lab["read"](HERE / "books.json.gz")[str(width)]
    assert json.loads(json.dumps(basic["settings"]["both"])) == ref["settings"]["both"]
    baseline = launches.copy()
    launches.clear()
    guarded = lab["capture"](width, ("guard",), launch)
    return {
        "guard": guarded["settings"]["guard"],
        "flights": baseline,
        "guard_shots": launches,
        "roster": basic["roster"],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    panels = {w: run(w) for w in (3, 5)}
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "held.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Replayed the guarded writers, 24-release trains, vacancy controls and six local prices on both collars."
    )
