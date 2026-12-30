"""Locally trigger the reference with the same 195→240 ticket that starts the science."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
G, PAY, F = LAB["G"], LAB["PAY"], LAB["F"]
PATH = (
    240,
    197,
    154,
    117,
    84,
    59,
    36,
    21,
    8,
    3,
    0,
    5,
    12,
    25,
    10,
    23,
    40,
    65,
    42,
    67,
    44,
    27,
    46,
    31,
    14,
    29,
    16,
    33,
    54,
    75,
    48,
    73,
    50,
    77,
    100,
    71,
    96,
    69,
    98,
    129,
    94,
    127,
    92,
    123,
    90,
    63,
    88,
    61,
    86,
    119,
    152,
    195,
)


def trial(dose, funded, timing, reverse=False):
    bank, grants, scraps, setup = LAB["mount"](dose, PATH, skip_first=True)
    buyer = 195
    mesh, source, _ = F["opening"](202)
    _, stock, hand, _ = F["loading"](mesh, source, buyer, dose)
    flight = F["prediction"](mesh, buyer, stock, hand)
    second = flight.index(buyer, 3)
    assert set(flight[: second + 1]) & set(PATH) == {240, 195}
    cut = bank.credit + bank.debit
    # The held science can make this first payment with the reference escrow still shut.
    assert PAY["mounted"](bank, [buyer]) == 0
    assert int(bank.stock[240]) == 2
    if funded:
        # Local first science receipt at 240 operates the reference escrow.
        G["advance_reserved"](bank, [240], limit=0)
    if timing != "ordinary":
        # After the shared trigger, both actual queues can be held for finite service.
        # 240 first pays its original reply, then starts the extra branch to 197.
        assert funded and PAY["mounted"](bank, [240, 240]) == 0
        # Preserving stock at the terminal, hold 195 after its second science issue.
        assert PAY["mounted"](bank, [buyer]) == 0
        sciences = flight[3:second]
        pilots = list(PATH[1:-1])
        script = pilots + sciences if timing == "pilotFirst" else sciences + pilots
        assert PAY["mounted"](bank, script) == 0
        assert int(bank.stock[buyer]) == 3
    else:
        for _ in range(160):
            old = int(bank.credit[buyer] + bank.debit[buyer])
            G["advance_reserved"](bank, limit=1, reverse=reverse)
            for w in bank.words(buyer)[old:]:
                tag = int(w) & 7
                if tag >= 3 and int(bank.a.priority[buyer, tag - 3]) in (152, 242):
                    LAB["park"](bank, buyer)
            if not (bank.stock[: bank.a.sink] >= 2).any():
                break
        else:
            raise AssertionError("Unsettled ordinary service")
    return (
        PAY["words"](bank, cut),
        dict(grants=grants, scraps=scraps, books=setup),
        mesh,
    )


def capture():
    chart, cases = {}, {}
    for n in LAB["DOSES"]:
        branches = {}
        for name in ("ordinary", "science", "pilotFirst", "scienceFirst"):
            timing = "ordinary" if name == "science" else name
            funded = name != "science"
            books, installation, mesh = trial(n, funded, timing)
            if timing == "ordinary":
                assert books == trial(n, funded, timing, reverse=True)[0]
            branches[name] = books
            for u in set(books) | set(installation["books"]):
                chart[u] = [mesh.near[int(u)].tolist(), mesh.priority[int(u)].tolist()]
        cases[str(n)] = dict(arms=branches, installation=installation)
    return dict(path=PATH, chart=chart, cases=cases)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    path = HERE / "common.json"
    archive = json.dumps(capture(), sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not path.exists():
        path.write_text(archive)
    assert path.read_text() == archive
    for n, case in json.loads(archive)["cases"].items():
        print(n, {k: v["195"] for k, v in case["arms"].items()})
