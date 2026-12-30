"""Race one independently funded pulse against two returns on the same receiver."""

from pathlib import Path
from runpy import run_path
from collections import Counter
from functools import cache
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
G, PAY, F = BASE["G"], BASE["PAY"], BASE["F"]
DOSES = (354, 355)
BUYER = 195


@cache
def spur():
    mesh, source, buyer = F["opening"](202)
    forbidden = set()
    for n in DOSES:
        _, stock, hand, _ = F["loading"](mesh, source, buyer, n)
        forbidden.update(F["prediction"](mesh, buyer, stock, hand))
    end = [buyer, 152, 117, 84]

    def extend(path):
        if len(path) == 52:
            return path[::-1]
        for v in sorted(map(int, mesh.near[path[-1]])):
            if (
                v != mesh.sink
                and mesh.active[v]
                and v not in forbidden
                and v not in path
            ):
                result = extend([*path, v])
                if result:
                    return result
        return None

    path = extend(end)
    assert len(path) == len(set(path)) == 52
    return tuple(path)


def park(bank, site):
    bank.stock[site] -= 1
    bank.stock[bank.a.sink] += 1


def mount(dose, path=None, skip_first=False):
    original, _, buyer = BASE["prepared"](202, dose)
    path = spur() if path is None else path
    bank = G["reserve"](original, {u: 5 for u in path[:-1]})
    cut = bank.debit + bank.credit
    grants, scraps = Counter(), Counter()
    start = 1 if skip_first else 0
    for u, v in zip(path[start:], path[start + 1 :]):

        def fund(count):
            if count:
                grants[u] += count
                G["advance_reserved"](bank, {u: count}, limit=0)

        assert bank.stock[u] <= 1
        fund(1 - int(bank.stock[u]))
        while int(bank.a.near[u, bank.hand[u]]) != v:
            recipient = int(bank.a.near[u, bank.hand[u]])
            assert recipient != buyer
            fund(1)
            assert PAY["mounted"](bank, [u]) == 0
            park(bank, recipient)
            scraps[recipient] += 1
    assert int(bank.stock[buyer]) == 2
    assert (
        original.hand[152] == bank.hand[152]
        and original.hand[buyer] == bank.hand[buyer]
    )
    assert all(bank.stock[u] == 1 for u in path[:-1])
    assert int((bank.stock[: bank.a.sink] > 1).sum()) == 1
    return bank, dict(grants), dict(scraps), PAY["words"](bank, cut)


def race(dose, science, reference, reverse=False):
    bank, grants, scraps, setup = mount(dose)
    cut = bank.credit + bank.debit
    path = spur()
    if not science:
        park(bank, BUYER)
    if reference:
        G["advance_reserved"](bank, [path[0]], limit=0)
    payers = []
    for _ in range(180):
        old = int(bank.debit[BUYER] + bank.credit[BUYER])
        G["advance_reserved"](bank, limit=1, reverse=reverse)
        for word in bank.words(BUYER)[old:]:
            tag = int(word) & 7
            if tag < 3:
                continue
            payer = int(bank.a.priority[BUYER, tag - 3])
            payers.append(payer)
            if payer in (152, 242):
                park(bank, BUYER)
        if not np.any(bank.stock[: bank.a.sink] >= 2):
            break
    else:
        raise AssertionError("Unsettled race")
    assert payers.count(152) == int(reference)
    assert payers.count(242) == payers.count(240) == int(science)
    return (
        dict(buyerPayers=payers, books=PAY["words"](bank, cut)),
        dict(grants=grants, scraps=scraps, books=setup),
        bank.a,
    )


def capture():
    rows = {}
    charts = {}
    for dose in DOSES:
        rows[str(dose)] = cases = {}
        for science, reference, name in [
            (True, True, "both"),
            (True, False, "science"),
            (False, True, "reference"),
            (False, False, "blank"),
        ]:
            trial, mounted, mesh = race(dose, science, reference)
            assert race(dose, science, reference, reverse=True)[0] == trial
            cases[name] = trial
            cases["installation"] = mounted
            for u in set(trial["books"]) | set(mounted["books"]):
                site = int(u)
                charts[u] = [mesh.near[site].tolist(), mesh.priority[site].tolist()]
    return dict(path=spur(), chart=charts, cases=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    archive = HERE / "receipts.json"
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not archive.exists():
        archive.write_text(data)
    assert archive.read_text() == data
    for dose, cases in json.loads(data)["cases"].items():
        print(
            dose,
            {
                k: cases[k]["buyerPayers"]
                for k in ("both", "science", "reference", "blank")
            },
        )
