"""Check the paid branch decision, subsequent purchases and local ordinals."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CATCH = 3227


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def main():
    books = load(HERE / "books.json.gz")
    past = load(HERE.parent / "books.json.gz")
    sites = load(HERE.parent.parent / "books.json.gz")["sites"]
    ids = {site[0]: int(k) for k, site in sites.items()}
    assert set(books) == {
        f"{cut}/{vacancy}" for cut in (247, 251) for vacancy in (0, 1)
    }
    for tag, pair in sorted(books.items()):
        assert set(pair) == {"retained", "substitute"}
        assert pair["retained"] == pair["substitute"]
        for origin, rows in pair.items():
            prefix = past[f"{tag}/{origin}"]["closing"]
            attempts, payments, charges = [], [], []
            who = CATCH
            funds = 0
            step = iter(rows)
            for site, kind, ticket in step:
                assert site == who and kind == "bid"
                attempts.append(ticket)
                if ticket is None:
                    assert next(step) == [who, "fund", 1]
                    funds += 1
                    continue
                payer, payee, word, receipt, issue, credit = ticket
                assert ids[payer] == who
                assert sites[str(who)][1][word % 8] == ids[payee]
                assert 3 <= receipt % 8 < 6 and word // 8 == receipt // 8 == 31
                assert sites[str(ids[payee])][2][receipt % 8 - 3] == who
                assert issue > 0 and credit > 0
                charges.append(funds)
                funds = 0
                if not payments:
                    assert attempts == prefix
                    who = ids[payee]
                payments.append(ticket)
            assert len(payments) == 3 and len(charges) == 3
            assert charges == [2 if tag == "251/1" else 1, 0, 1]
            assert who == (3048 if tag == "247/1" else 3408)
            assert payments[2][4] == payments[1][4] + 1
            assert payments[2][2] % 8 == (payments[1][2] % 8 + 1) % 3
        print(
            f"{tag}: catcher → {who} on receipt {payments[0][5]}, grants {charges}, "
            f"follow-up payouts {payments[1][4]},{payments[2][4]}."
        )
    print("Matched both origin types on all four settings.")


if __name__ == "__main__":
    assert __debug__
    main()
