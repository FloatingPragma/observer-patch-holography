"""Send one native grant through two independently prepared return contacts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPTICAL = HERE.parents[2] / "photon/charged_target/converted_pair"
OPEN = run_path(str(OPTICAL / "opened_x.py"))
LAB, EXP, DRIVE, D, N, A, J = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "D", "N", "X", "L")
)
peers = LAB["peers"]
B, C = 32670739, 32676879
SITES = (J, A, B, C)
assert peers(J) == (B, C, A)


def prepare(width, sense, condition, second, third, first):
    case = "blank" if condition == "dark" else "flight"
    landing = N if condition == "diverted" else A
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    assert [int(stock[ids[u]]) for u in SITES] == [1, 0, 1, 0]
    stock[ids[B]] = int(second)
    stock[ids[C]] = int(third)
    for u, v in ((D, landing), (A, J), (B, J), (C, J), (J, first)):
        hand[ids[u]] = peers(u).index(v)
    bank = LAB["SP"]["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert bank.settled and not bank.mask.any() and not LAB["book"](bank)
    funding = [ids[u] for u in starts]
    bank = LAB["reserve"](bank, funding)
    LAB["admit"](bank, funding)
    assert bank.settled
    return bank, ids


def clock(bank, ids, site):
    index = ids[site]
    return [int(bank.credit[index]), int(bank.debit[index])]


def observation(bank, ids):
    # Destructive challenges take place on separate reserved copies.
    return {
        "clocks": [clock(bank, ids, u) for u in SITES],
        "prices": [EXP["assay"](bank, ids, u) for u in SITES],
    }


def probe(parked, ids, launch, before):
    funding = [ids[J]] if launch else []
    bank = LAB["reserve"](parked, funding)
    original = LAB["book"](bank)
    LAB["admit"](bank, funding, limit=0)
    admitted = observation(bank, ids) if launch else before
    assert admitted["clocks"] == before["clocks"] and LAB["book"](bank) == original
    steps = []
    previous = admitted
    while not bank.settled:
        issued, received = int(bank.debit.sum()), int(bank.credit.sum())
        bank.advance(limit=1)
        if int(bank.debit.sum()) == issued:
            assert int(bank.credit.sum()) == received
            continue
        assert (
            int(bank.debit.sum()) == issued + 1
            and int(bank.credit.sum()) == received + 1
        )
        current = observation(bank, ids)
        payers = [
            u
            for i, u in enumerate(SITES)
            if current["clocks"][i][1] > previous["clocks"][i][1]
        ]
        payees = [
            u
            for i, u in enumerate(SITES)
            if current["clocks"][i][0] > previous["clocks"][i][0]
        ]
        (u,), (v,) = payers, payees
        send = int(bank.words(ids[u])[-1])
        take = int(bank.words(ids[v])[-1])
        assert peers(u)[send] == v and take == 3 + DRIVE["READ"]["inbound"](v).index(u)
        steps.append(
            {
                "ticket": [
                    u,
                    v,
                    send,
                    take,
                    clock(bank, ids, u)[1],
                    clock(bank, ids, v)[0],
                ],
                "after": current,
            }
        )
        previous = current
    final = LAB["book"](bank)
    assert all(final[u].startswith(words) for u, words in original.items())
    suffix = {
        u: words[len(original.get(u, "")) :]
        for u, words in final.items()
        if words != original.get(u, "")
    }
    assert all(u in SITES for u in suffix)
    assert sum(len(words) // 2 for words in suffix.values()) == 2 * len(steps)
    return {
        "before": before,
        "admitted": admitted,
        "steps": steps,
        "suffix": suffix,
        "clear": observation(bank, ids),
    }


def take(width):
    histories, rows = {}, {}
    for sense in (-1, 1):
        for condition, case, landing in (
            ("caught", "flight", A),
            ("diverted", "flight", N),
            ("dark", "blank", A),
        ):
            original, _ = OPEN["flight"](width, sense, case, landing, assay=False)
            history = LAB["book"](original)
            histories[f"{sense}/{condition}"] = history
            # The previously unused exit is vacant for every two-reflector
            # arm. A separate C-first arm installs a return contact at C.
            settings = [
                (second, 0, name, first)
                for second in (0, 1)
                for name, first in (("A", A), ("B", B))
            ] + [(0, third, "C", C) for third in (0, 1)]
            for second, third, name, first in settings:
                parked, ids = prepare(width, sense, condition, second, third, first)
                # The actual source, every paid word and the landing match
                # the existing optical catch experiment before this probe.
                assert LAB["book"](parked) == history
                assert not any(
                    parked.debit[ids[u]] or parked.credit[ids[u]] for u in (J, B, C)
                )
                assert int(parked.credit[ids[A]]) == (condition == "caught")
                before = observation(parked, ids)
                for launch in (0, 1):
                    row = probe(parked, ids, launch, before)
                    route = [first] if launch else []
                    available = {
                        A: condition == "caught",
                        B: bool(second),
                        C: bool(third),
                    }
                    next_door = {A: B, B: C, C: A}
                    while route and available[route[-1]]:
                        mirror = route[-1]
                        available[mirror] = False
                        route.extend([J, next_door[mirror]])
                    actual = [
                        (step["ticket"][0], step["ticket"][1]) for step in row["steps"]
                    ]
                    assert actual == list(zip([J, *route], route))
                    rows[f"{sense}/{condition}/{second}/{third}/{name}/{launch}"] = row
    return {
        "sites": list(SITES),
        "row_key": "sense/condition/B_resident/C_resident/first/launch",
        "clock_columns": ["receipts", "issues"],
        "ticket_columns": [
            "payer",
            "payee",
            "sent_word",
            "received_word",
            "payer_issue",
            "payee_receipt",
        ],
        "preparations": histories,
        "rows": rows,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars matched all 72 trials with three independently challenged return contacts."
    )
