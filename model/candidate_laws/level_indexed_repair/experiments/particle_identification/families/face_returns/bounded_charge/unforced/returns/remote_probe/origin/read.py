"""Audit complete labeled local words, terminal debits and paid capacity tests."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
S, V = 3048, 3227


def main():
    assert __debug__
    records = OLD["load"](HERE / "books.json.gz")
    previous = OLD["load"](HERE.parent / "books.json.gz")
    sites = previous["sites"]
    ids = {row[0]: int(u) for u, row in sites.items()}
    seen = set()
    for cut in (247, 251):
        for vacant in (0, 1):
            tag = f"{cut}/{vacant}"
            same, sub = [
                records[f"{tag}/{kind}"] for kind in ("retained", "substitute")
            ]
            assert same["science"]["books"] == sub["science"]["books"]
            assert (same["cold"], same["closing"]) == (sub["cold"], sub["closing"])
            for kind, data, funding in (
                ("retained", same, []),
                ("substitute", sub, [S]),
            ):
                seen.add(f"{tag}/{kind}")
                assert data["grants"] == funding
                assert data["opening"] == [1 + int(kind == "retained"), 1 - vacant]
                frame = data["science"]
                edges, exits = OLD["score"](frame, sites, funding)
                book = frame["books"]
                # Complete raw bytes retain both the door and all five marks.
                # The two stored opening ordinals date every following byte.
                assert all(
                    type(x) is int and x >= 0
                    for a, b, _ in book.values()
                    for x in (a, b)
                )
                assert all(
                    raw and all((w >> 3) == 31 for w in bytes.fromhex(raw))
                    for _, _, raw in book.values()
                )
                captured = vacant and cut == 247
                expected_payments = 1 if captured else (994 if cut == 247 else 990)
                assert sum(edges.values()) + sum(exits.values()) == expected_payments
                assert len(book) == (2 if captured else (389 if cut == 247 else 387))
                if captured:
                    assert edges == {(S, V): 1} and not exits
                    assert book[str(V)][:2] == [737, 740]
                else:
                    assert len(exits) == 1 and sum(exits.values()) == 1
                    assert next(iter(exits))[0] == 6259
                expected_price = 1 + vacant
                for task, price in (
                    (data["cold"], expected_price),
                    (data["closing"], expected_price - int(captured)),
                ):
                    assert task[:-1] == [None] * price
                    payer, payee, w, r, issue, credit = task[-1]
                    assert (
                        ids[payer] == V
                        and issue > 0
                        and credit > 0
                        and w >> 3 == r >> 3 == 31
                    )
                    assert sites[str(V)][1][w % 8] == ids[payee]
                    assert sites[str(ids[payee])][2][r % 8 - 3] == V and 3 <= r % 8 < 6
                payouts = sum(
                    (w % 8) < 3 for w in bytes.fromhex(book.get(str(V), [0, 0, ""])[2])
                )
                assert data["closing"][-1][4] == data["cold"][-1][4] + payouts
                key = f"{cut}/local/0/{V if vacant else 'None'}"
                if kind == "substitute":
                    assert frame == previous["runs"][key]
                elif not vacant:
                    assert frame == previous["runs"][f"{cut}/blank/1/None"]
            print(
                f"Cut {cut}, vacancy {vacant}: {expected_payments} payments, {len(book)} "
                f"identical working books, price {len(same['cold']) - 1} → {len(same['closing']) - 1}."
            )
    assert seen == set(records)


if __name__ == "__main__":
    main()
