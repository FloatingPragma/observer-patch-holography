"""Test neutral admissions on the same openings and the group-valued balance."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
q, ball, audit, row = (reader[k] for k in ("q", "ball", "audit", "row"))


def verify(base, controls):
    guides = json.loads((HERE / "guides.json").read_text())
    paths = json.loads((HERE / "controls.json").read_text())
    full, short = reader["check"](base, guides)
    assert base["reverse"] == controls["reverse"]
    roster = reader["roster_for"](controls)
    for sign, p, (launch, direct) in zip(
        (1, 1, -1), paths, controls["matched"], strict=True
    ):
        donor, relay = p[:2]
        assert launch["cold"] == direct["cold"]
        assert donor in q and relay not in q and len(p) == 7
        assert [cut["entries"] for cut in launch["cuts"][1:]] == [
            cut["entries"] for cut in direct["cuts"]
        ]
        charged, _ = audit(launch, roster, 6)
        blank, _ = audit(direct, roster, 5)
        assert charged == p and blank == p[1:]
        assert relay in ball(p[-2], 4) - ball(p[-1], 4)
        short += [(sign, row(charged, relay, True)), (-sign, row(blank, relay, True))]
    assert len(short) == 13 and reader["signed_sum"](short) == {(): 3}
    assert reader["rank"]([r for _, r in short]) == 12

    # The order-six reading joins the measured ternary change to stock parity.
    # On a neutral launch stock parity would instead assign the source +3.
    def amount(k):
        return 1 if not k else q.get(k[1], 3)

    for _, r in full + short:
        assert sum(w * amount(k) for k, w in r.items()) % 3 == 0
    assert all(
        sum(w * amount(k) for k, w in r.items()) % 6 == 0 for _, r in full + short[:-6]
    )
    assert [sum(w * amount(k) for k, w in r.items()) % 6 for _, r in short[-6:]] == [
        0,
        3,
    ] * 3

    def half(k):
        return 1 if not k else -Fraction(q.get(k[1], 0), 2)

    assert [sum(w * half(k) for k, w in r.items()) for _, r in short] == [0] * 5 + [
        -Fraction(3, 2)
    ] * 2 + [0] * 6
    return short


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books, controls = [
        json.loads(gzip.decompress((HERE / k).read_bytes()))
        for k in ("books.json.gz", "controls.json.gz")
    ]
    assert [b["reverse"] for b in controls] == [False, True] and len(books) == 2
    assert verify(books[0], controls[0]) == verify(books[1], controls[1])
    print(
        "Three matched suffixes. Eleven exterior balances and two returns sum with signs to 3."
    )
    print(
        "Rank 12. Stock parity extends the ternary reading only without neutral-zero admissions."
    )
