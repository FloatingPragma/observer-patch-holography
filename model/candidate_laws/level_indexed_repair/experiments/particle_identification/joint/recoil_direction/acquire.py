"""Native source, independently released probe and disposable work standards."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "recurring_charge"
old = runpy.run_path(str(ORIGINAL / "acquire.py"))
sphere, counts, delta, price = (
    old[k] for k in ("sphere", "counts", "delta", "challenge")
)
G, L, R = 32676889, 32676876, 32676866


def shot(bare, ids, reporters, source, incident, payee, marked):
    stock, hand, mask = bare.a.stock.copy(), bare.a.hand.copy(), bare.a.mask.copy()
    for v in (L, R):
        stock[ids[v]] = 1
        hand[ids[v]] = sphere.chart(v).index(G)
    hand[ids[G]] = sphere.chart(G).index(payee)
    if marked:
        mask[ids[incident]] = 2
        if source is not None:
            mask[ids[source]] = 1
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert cold.settled and not counts(cold).any()
    funds = [] if source is None else [ids[source]]
    bank = sphere.reserve(cold, funds)
    sphere.advance_reserved(bank, funds, limit=0)

    def step(bank):
        before = counts(bank)
        bank.advance(limit=1)
        return delta(bank, before)

    flight = []
    while not bank.settled:
        if frame := step(bank):
            flight.append(frame)
    assay = old["inventory"](bank, ids, reporters)

    def panel(bank):
        return [price(bank, ids, z) for z in (G, payee)]

    panels = [panel(bank)]
    probe = sphere.reserve(bank, [ids[incident]])
    sphere.advance_reserved(probe, [ids[incident]], limit=0)
    interaction = []
    for stops in (1, 2):
        while not probe.settled and len(interaction) < stops:
            if frame := step(probe):
                interaction.append(frame)
        panels.append(panel(probe))
    return dict(flight=flight, assay=assay, interaction=interaction, prices=panels)


def run(width):
    with gzip.open(ORIGINAL / "books.json.gz") as stream:
        header = json.load(stream)
    reporters = header["reporters"]
    rosters, cases = [], {}
    for priority in range(2):
        bare, ids, roster = old["apparatus"](width, priority, False, reporters)
        rosters.append(roster)
        for incident in (L, R):
            for payee in (L, R):
                for marked in (0, 1):
                    key = f"{priority}/{incident}/{payee}/{marked}"
                    cases[key] = {
                        name: shot(bare, ids, reporters, s, incident, payee, marked)
                        for name, s in (
                            ("plus", old["PLUS"]),
                            ("zero", old["ZERO"]),
                            ("direct", G),
                            ("blank", None),
                        )
                    }
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("64 preparations, both physical collars agree.")
