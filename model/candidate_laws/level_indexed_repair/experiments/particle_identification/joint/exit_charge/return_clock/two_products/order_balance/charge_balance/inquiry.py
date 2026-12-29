"""Run successive single-grant challenges at the candidate catcher on real and preset routes."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / "acquire.py"))
PAIR, S, RING, RIM, LEADS, A, B = (
    BASE[k] for k in ("PAIR", "S", "RING", "RIM", "LEADS", "A", "B")
)
WATCH = RIM[3]
EXTERNAL, POSITIVE = 32674323, 32674332
FAR, NEAR, ENTRY = 32674318, 32674317, 32674328


def acquire(width):
    with gzip.open(HERE / "books.json.gz") as stream:
        original = json.load(stream)
    reporters, support = original["reporters"], original["support"]
    sites = sorted(set(original["sites"]) | set(support) | {EXTERNAL})
    groups = []
    for priority in (0, 1):
        bare, ids, roster = PAIR["lab"]["apparatus"](width, priority, False, reporters)
        names = {i: u for u, i in ids.items()}
        stock = np.zeros_like(bare.a.stock)
        doors = np.zeros_like(bare.a.hand)
        stock[[ids[u] for u in RING]] = 1
        doors[[ids[u] for u in RING]] = BASE["ORDER"]["HANDS"]
        for path in LEADS.values():
            for u, v in zip(path, path[1:]):
                stock[ids[u]] = 1
                doors[ids[u]] = S.chart(u).index(v)

        def enroll(words):
            for key in words:
                u = int(key)
                outgoing = list(S.chart(u))
                incoming = [names[int(i)] for i in bare.priority[ids[u]] if i >= 0]
                assert set(incoming) == {v for v in outgoing if not S.drain(v // 2)}
                assert roster.setdefault(str(u), [outgoing, incoming]) == [
                    outgoing,
                    incoming,
                ]
            return words

        def assay(bank):
            prices = PAIR["prices"](bank, ids, price_sites)
            for row in prices.values():
                enroll(row["words"])
            return dict(
                prices=prices, assay=enroll(PAIR["inventory"](bank, ids, reporters))
            )

        def admit(bank, us):
            local = [ids[u] for u in us]
            child = S.reserve(bank, local)
            S.advance_reserved(child, local, limit=0)
            return child

        def pay(bank, u):
            start = PAIR["counts"](bank)
            assert PAIR["mounted"](bank, [ids[u]]) == 0
            return enroll(PAIR["delta"](bank, start))

        cases = {}
        for donor, path in LEADS.items():
            modes = ["route", "preset"] + (
                ["outside", "balanced"] if donor == POSITIVE else []
            )
            if donor == ENTRY:
                modes.extend(["near", "far"])
            for mode in modes:
                hand = doors.copy()
                opening = stock.copy()
                price_sites = sites
                if mode in ("near", "far"):
                    price_sites = sorted(set(sites) | {NEAR, FAR})
                    for u, v in ((FAR, NEAR), (NEAR, ENTRY)):
                        assert opening[ids[u]] == 0
                        opening[ids[u]] = 1
                        hand[ids[u]] = S.chart(u).index(v)
                if mode == "preset":
                    for u in path[:-2]:
                        hand[ids[u]] = (hand[ids[u]] + 1) % 3
                cold = S.Settlement(replace(bare.a, stock=opening, hand=hand)).advance()
                assert cold.settled and not PAIR["counts"](cold).any()
                if mode == "preset":
                    grants = [B]
                    early = []
                elif mode in ("near", "far"):
                    grants = [FAR if mode == "far" else NEAR]
                    early = ([FAR] if mode == "far" else []) + [NEAR, *path[:-2]]
                elif mode == "outside":
                    assert (
                        stock[ids[EXTERNAL]] == 0
                        and S.chart(EXTERNAL)[doors[ids[EXTERNAL]]] == POSITIVE
                    )
                    grants = [EXTERNAL, EXTERNAL]
                    early = [EXTERNAL, *path[:-2]]
                else:
                    grants = [donor] + ([EXTERNAL] if mode == "balanced" else [])
                    early = path[:-2]
                before = assay(cold)
                bank = admit(cold, grants)
                feed = [pay(bank, v) for v in early]
                held = assay(bank)
                common = pay(bank, B)
                modes_out = {}
                for enable in (0, 1):
                    live = admit(bank, [A] * enable)
                    cuts = []
                    while not live.settled:
                        start = PAIR["counts"](live)
                        live.advance(limit=1)
                        if frame := PAIR["delta"](live, start):
                            cuts.append(enroll(frame))
                    end = assay(live)
                    index = ids[WATCH]
                    probe = S.reserve(live, [index] * 30)
                    shots = []
                    for _ in range(30):
                        start = PAIR["counts"](probe)
                        S.advance_reserved(probe, [index])
                        assert probe.settled
                        shots.append(enroll(PAIR["delta"](probe, start)))
                    modes_out[str(enable)] = dict(
                        cuts=cuts, end=end, shots=shots, after=assay(probe)
                    )
                cases[f"{donor}/{mode}"] = dict(
                    grants=grants,
                    cold=before,
                    feed=feed,
                    held=held,
                    common=common,
                    arms=modes_out,
                )
        groups.append(dict(roster=roster, cases=cases))
    return dict(watch=WATCH, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(7)
    assert data == acquire(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "inquiry.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 30-grant inquiries reproduce on physical collars seven and nine at both priorities."
    )
