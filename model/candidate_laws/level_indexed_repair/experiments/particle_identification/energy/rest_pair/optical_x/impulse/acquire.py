"""Fresh three-port campaigns on the single 1940 deposit at X."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(
    str(
        HERE.parents[4]
        / "source_cone_geometry/free_release/recoil_target/optical_return/acquire.py"
    )
)
LAB, BASE, X, R, L, D = (G[k] for k in ("LAB", "BASE", "X", "R", "L", "D"))
PORTS = (R, L, D)
RIM = {v for u in PORTS for v in LAB["peers"](u) if v != X}
SITES = (X, *PORTS, *sorted(RIM))


def words(bank, ids, sites):
    return {str(u): bank.words(ids[u]).tobytes().hex() for u in sites}


def panel(bank, ids):
    return {u: G["test"](bank, ids, u) for u in SITES}


def pay(bank, ids, u):
    event = LAB["paid"](bank, ids, u)
    if event is None:
        return None
    side, received = event
    v = LAB["peers"](u)[side]
    assert received is not None
    return [u, v, side, received, int(bank.debit[ids[u]]), int(bank.credit[ids[v]])]


def run(width):
    assert len(RIM) == 6
    out = {}
    for sense in (-1, 1):
        ids, arms = G["prepare"](width, sense, R)
        for name, original in arms.items():
            initial = panel(original, ids)
            past = words(original, ids, SITES)
            rows = {}
            common = None
            for source in PORTS:
                others = sorted(RIM - set(LAB["peers"](source)))
                assert len(others) == 4
                doses = [ids[u] for u in others for _ in range(3)]
                bank = LAB["reserve"](original, [ids[source]] * 9 + doses)
                steps = []
                for _ in range(9):
                    LAB["admit"](bank, [ids[source]], limit=0)
                    sent = pay(bank, ids, source)
                    answer = pay(bank, ids, X)
                    assert sent
                    steps.append([sent, answer])
                end = panel(bank, ids)
                raw = words(bank, ids, SITES)
                LAB["admit"](bank, doses, limit=0)
                matched = panel(bank, ids)
                endpoint = (
                    bank.stock.tobytes(),
                    bank.hand.tobytes(),
                    int(bank.progress[0]) % 2,
                )
                final = LAB["reserve"](bank, []).advance()
                assert final.settled
                future = BASE["archive_delta"](bank, final, ids)
                reading = dict(
                    journals=future,
                    issues=int((final.debit - bank.debit).sum()),
                    writers=len(future),
                    collector=int(final.stock[bank.a.sink]),
                )
                if common is None:
                    common = (endpoint, future)
                else:
                    assert common == (endpoint, future)
                rows[source] = dict(
                    steps=steps,
                    books=raw,
                    end=end,
                    compensation=others,
                    matched=matched,
                    free=reading,
                )
            out[f"{sense}/{name}"] = dict(past=past, opening=initial, rows=rows)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing file.")
    small = run(3)
    large = run(4)
    for key in small:
        for u in PORTS:
            a, b = small[key]["rows"][u], large[key]["rows"][u]
            both = {"3": a.pop("free"), "4": b.pop("free")}
            assert a == b
            a["free"] = b["free"] = both
    assert small == large
    data = json.dumps(small, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Three physical inlets, optical/direct/vacancy, both senses and collars; compensated free tapes match."
    )
