"""Let 7 report its own first paid door to 0 after the two completed exposures."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
LAB = BASE["LAB"]


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def report(base, panel, symbol, budget):
    sites = panel["sites"]
    bank = LAB["reserve"](base, {7: budget})
    assert not bank.mask.any()
    bank.mask[7] |= symbol
    LAB["advance_reserved"](bank, {7: budget})
    assert bank.settled and not bank.remaining
    cut = base.credit + base.debit
    words = {str(u): bank.words(u)[cut[u] :].tobytes().hex() for u in sites}
    return {
        "words": words,
        "start_credit": base.credit[sites].tolist(),
        "start_debit": base.debit[sites].tolist(),
        "collected": int(bank.stock[panel["sink"]] - base.stock[panel["sink"]]),
    }


def run():
    before = load(HERE.parents[1] / "books.json.gz")
    exposed = load(HERE.parent / "books.json.gz")
    out = {}
    for key, panel in before.items():
        seed, reverse = map(int, key.split("/"))
        bank = BASE["make_opening"](seed, bool(reverse), panel)
        rows = []
        for pair in exposed[key]:
            current = {}
            for name, shots in pair.items():
                child = bank
                for shot in shots:
                    child, obs = BASE["pay"](child, shot["payer"], panel["sites"])
                    assert obs == shot
                cut7 = int(bank.credit[7] + bank.debit[7])
                logs = [
                    idx
                    for (u, idx), grants in child.funding_log.items()
                    if u == 7 and idx >= cut7 and grants == (1,)
                ]
                assert len(logs) == 1
                door = int(child.words(7)[logs[0]])
                assert door < 3
                current[name] = {
                    "live": report(child, panel, 1 << door, 3),
                    "fixed": report(child, panel, 1, 3),
                    "unmarked": report(child, panel, 0, 3),
                    "unfunded": report(child, panel, 1 << door, 0),
                }
            bank, _ = BASE["pay"](bank, 0, panel["sites"])
            rows.append(current)
        out[key] = rows
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; optional --record writes a new file.")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "reports.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(p.read_bytes()) == data
    print("48 reports with fixed-symbol, unmarked and unfunded controls reproduced.")
