"""Run the original optical source into two separately assayed sign stations."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BENCH = runpy.run_path(str(HERE.parent / "recoil_spectrum/acquire.py"))
LAB, RIG, READ = (BENCH[k] for k in ("LAB", "RIG", "READ"))
A, B, T = LAB["A"], LAB["B"], LAB["T"]
D, N, U, W = 32676894, 32676893, 32676889, 32676868
PROBES = (T, B, D, N)
STANDARDS = {"positive": [T], "negative": [D], "both": [T, D], "work": [N], "off": []}


def assay(bank, ids, u):
    trial = LAB["reserve"](bank, [ids[u], ids[u]])
    events = []
    while (event := LAB["paid"](trial, ids, u)) is not None:
        events.append(event)
    for n in (1, 2):
        LAB["admit"](trial, [ids[u]], limit=0)
        event = LAB["paid"](trial, ids, u)
        if event is not None:
            return [events, n, event]
    raise AssertionError("Two grants failed to buy a first issue.")


def reporters(bank, ids, order):
    trial = LAB["reserve"](bank, [ids[u] for u in order])
    reports = []
    for u in order:
        LAB["admit"](trial, [ids[u]], limit=0)
        event = LAB["paid"](trial, ids, u)
        if event is None:
            reports.append(None)
            continue
        v = LAB["peers"](u)[event[0]]
        reports.append([*event, int(trial.credit[ids[v]])])
    return reports


def opening(width, turn, case):
    mesh, ids, rail = BENCH["setup"](width, turn, B, B, False, case == "miss")
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    assert LAB["peers"](B)[(LAB["peers"](B).index(T) + 1) % 3] == D
    hand[ids[D]] = LAB["peers"](D).index(N)
    hand[ids[N]] = LAB["peers"](N).index(W)
    stock[ids[N]] = 0
    if case == "capture":
        stock[ids[D]] = 0
    if case in STANDARDS:
        stock[ids[B]] = 0
    mesh = replace(mesh, stock=stock, hand=hand)
    for u in (T, B, D, N, A, U, W):
        assert tuple(int(k) for k in mesh.priority[ids[u]] if k >= 0) == tuple(
            ids[v] for v in READ["inbound"](u)
        )
    starts = STANDARDS.get(
        case, [] if case == "blank" else [B if case == "last" else 1940]
    )
    return mesh, ids, rail, starts


def take(width):
    output = {"prefixes": {}, "cases": {}}
    for turn in (1, -1):
        optical = READ["path_of"](
            LAB["archive"]["runs"][f"{turn}/flight"][0]["history"], 1940
        )
        for case in ("flight", "miss", "last", "blank", "capture", *STANDARDS):
            mesh, ids, rail, starts = opening(width, turn, case)
            bank = LAB["SP"]["Settlement"](mesh).advance()
            assert bank.settled and not bank.credit.any()

            def panel():
                return [assay(bank, ids, u) for u in PROBES]

            rec = {"opening": panel(), "cuts": [], "suffix": {}}
            grants = [ids[u] for u in starts]
            bank = LAB["reserve"](bank, grants)
            LAB["admit"](bank, grants, limit=0)
            if case in ("flight", "last", "capture"):
                prefix = [B, T] if case == "last" else [*optical[:-1], *rail, T]
                bank.advance(limit=len(prefix) - 1 + prefix[0] % 2)
                prefix_key = f"{turn}/{'last' if case == 'last' else 'flight'}"
                raw = RIG["serialize"](LAB["book"](bank), prefix)
                assert output["prefixes"].setdefault(prefix_key, raw) == raw
                rec["cuts"].append(panel())
                suffix = [T, B, D] if case == "capture" else [T, B, D, N]
                rec["steps"] = []
                for u, v in zip(suffix, suffix[1:]):
                    rec["steps"].append(BENCH["one"](bank, ids, u, v))
                    rec["cuts"].append(panel())
                before = LAB["book"](bank)
                bank.advance()
                assert LAB["book"](bank) == before
            else:
                bank.advance()
                if case == "miss":
                    path = optical[: optical.index(2011) + 1]
                    output["prefixes"][f"{turn}/miss"] = RIG["serialize"](
                        LAB["book"](bank), path
                    )
                else:
                    rec["suffix"] = LAB["book"](bank)
            assert bank.settled
            rec["final"] = panel()
            rec["reports"] = {
                name: reporters(bank, ids, order)
                for name, order in (
                    ("N-T-D", (N, T, D)),
                    ("N-D-T", (N, D, T)),
                    ("T-D-N", (T, D, N)),
                )
            }
            output["cases"][f"{turn}/{case}"] = rec
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Both collars reproduce the two optical senses and all ten preparations.")
