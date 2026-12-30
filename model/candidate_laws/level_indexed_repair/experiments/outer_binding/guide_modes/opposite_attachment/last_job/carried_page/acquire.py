"""Pass a signed original through two receivers that never served during loading."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
G, F, PAY = BASE["G"], BASE["F"], BASE["PAY"]
SITES = (195, 354, 417, 484, 547, 474, 409)
DOSES = (354, 358)
THIRD = (417, 484, 1196, 2)


def readers(bank):
    result = {}
    for u in SITES:
        pages = []
        for packed in map(int, bank.page[u]):
            pages.append([(packed & 0xFFFFFFFF) - 1, packed >> 32] if packed else None)
        result[str(u)] = {
            "credit": int(bank.credit[u]),
            "mask": int(bank.mask[u]),
            "pages": pages,
        }
    return result


def load(dose, third, relay):
    mesh, source, buyer = F["opening"](202)
    script, _, _, _ = F["loading"](mesh, source, buyer, dose)
    stocks, marks = mesh.stock.copy(), np.zeros_like(mesh.mask)
    stocks[source] += dose
    if relay:
        stocks[[547, 474]] += 1
    for power, site in enumerate((1091, 354, third, 0, 1)):
        marks[site] = 1 << power
    bank = G["Settlement"](replace(mesh, stock=stocks, mask=marks))
    assert PAY["mounted"](bank, script) == 0
    assert np.flatnonzero(bank.stock[: mesh.sink] > 1).tolist() == [buyer]
    assert bank.stock[buyer] == 2 and not any(
        bank.credit[u] or bank.debit[u] for u in (547, 474, 409)
    )
    return bank


def run(base, mode, reverse=False):
    bank = G["reserve"](base, {484: 2})
    cut = bank.credit + bank.debit
    if mode == "science":
        G["advance_reserved"](bank, reverse=reverse)
    elif mode == "replacement":
        # Keep the original job at 195 throughout this independently funded exposure.
        G["advance_reserved"](bank, [484], limit=0)
        while True:
            active = [
                int(u)
                for u in np.flatnonzero(bank.stock[: bank.a.sink] >= 2)
                if u != 195
            ]
            if not active:
                break
            assert len(active) == 1 and PAY["mounted"](bank, active) == 0
    else:
        assert mode == "held"
    return dict(books=PAY["words"](bank, cut), readers=readers(bank))


def capture():
    cases = {}
    sites = set(SITES)
    for dose in DOSES:
        arms = {}
        for third in THIRD:
            bank = load(dose, third, True)
            empty = load(dose, third, False)
            prep = PAY["words"](bank)
            assert PAY["words"](empty) == prep and readers(bank) == readers(empty)
            arms[str(third)] = case = dict(preparation=prep, opening=readers(bank))
            for mode in ("science", "replacement", "held"):
                case[mode] = run(bank, mode)
            assert run(bank, "science", True) == case["science"]
            case["noRelay"] = run(empty, "science")
            sites.update(map(int, prep))
            for mode in ("science", "replacement", "held", "noRelay"):
                sites.update(map(int, case[mode]["books"]))
        cases[str(dose)] = arms
    mesh, _, _ = F["opening"](202)
    return dict(
        cases=cases,
        chart={
            int(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in sites
        },
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    path = HERE / "books.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced 32 native exposures, including reversed ordinary science service."
    )
