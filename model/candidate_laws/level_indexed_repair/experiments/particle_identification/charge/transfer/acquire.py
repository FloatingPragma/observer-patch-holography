"""Acquire both ends of each scientific payment and task prices on held copies."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "circulation"))
from trial import physical, prices  # noqa: E402
from acquire import assemble  # noqa: E402

FIXTURES = {"+": (32676866, 32670725, 32670726), "-": (32674318, 32674313, 32676880)}
MENU = {
    "blank": (0, 0),
    "source": (1, 0),
    "pump": (0, 4),
    "combined": (1, 4),
    "turned": (1, 4),
}


def exposure(width, priority, fixture, setting, roster):
    source, relay, target = fixture
    mesh, ids, _ = assemble(width, priority, False)
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    stock[ids[source]] = stock[ids[relay]] = 1
    for u in (source, target):
        hand[ids[u]] = (physical.chart(u).index(relay) + 1) % 3
    side = physical.chart(relay).index(source)
    assert physical.chart(relay)[(side + 1) % 3] == target
    hand[ids[relay]] = (side + int(setting == "turned")) % 3
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()

    count_source, count_relay = MENU[setting]
    grants = [source] * count_source + [relay] * count_relay
    return record(cold, ids, fixture, roster, grants)


def record(cold, ids, fixture, roster, grants):
    """Read tickets and challenge disposable copies at every active cut."""
    names = {i: u for u, i in ids.items()}

    def panel(bank):
        return prices(bank, ids, fixture, roster, through_cost=True)

    admitted = [ids[u] for u in grants]
    bank = physical.reserve(cold, admitted)
    physical.advance_reserved(bank, admitted, limit=0)
    initial = panel(bank)
    cuts = []
    while not bank.settled:
        start = bank.credit + bank.debit
        bank.advance(limit=1)
        entries = {}
        for i in np.flatnonzero(bank.credit + bank.debit != start):
            u = names[int(i)]
            doors = physical.chart(u)
            incoming = tuple(names[int(j)] for j in bank.priority[i] if j >= 0)
            assert set(incoming) == {v for v in doors if not physical.drain(v // 2)}
            assert roster.setdefault(u, (doors, incoming)) == (doors, incoming)
            words = bank.words(i)[int(start[i]) :]
            for word in words:
                if word < 3:
                    assert bank.near[i, word] == ids[doors[word]]
            entries[u] = words.tobytes().hex()
        if entries:
            cuts.append(dict(entries=entries, panel=panel(bank)))
    return dict(grants=grants, cold=panel(cold), admission=initial, cuts=cuts)


def run(width):
    rosters = [{}, {}]
    cases = {}
    for sign, fixture in FIXTURES.items():
        for priority, roster in enumerate(rosters):
            for setting in MENU:
                cases[f"{sign}/{priority}/{setting}"] = exposure(
                    width, priority, fixture, setting, roster
                )
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    records = run(4)
    assert records == run(7)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("20 exposures, all native tickets and price panels match at both collars.")
