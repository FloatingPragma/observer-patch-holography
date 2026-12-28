"""Recover source, inventory, local work and exit contrast from the paid words."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "recurring_charge"
reader = runpy.run_path(str(OLD / "read.py"))
assay, meter, read_books, signed = (
    reader[k] for k in ("assay", "meter", "read_books", "signed")
)
U, F, W, P = 32676884, 32676979, 32676887, 32676891
DOORS = [F, W, P]
PARK = [
    32670721,
    32670723,
    32670725,
    32674305,
    32674309,
    32674313,
    32674315,
    32674317,
    32674321,
    32674323,
]


def payments(roster, words, payer, series, tag):
    local, paid = read_books(words, roster)
    assert local.get(payer, []) == [("out", v, tag) for v in series]
    assert paid == Counter((payer, v, tag) for v in series)
    for v in set(series):
        assert local[v] == [("in", payer, tag)] * series.count(v)
    return Counter(series)


def omit_marks(words):
    return {z: [x % 8 for x in bytes.fromhex(raw)] for z, raw in words.items()}


def check_arm(c, roster, q, offsets, mode, k, j):
    originals = mode in ("live", "plain", "preturned")
    source_tag = int(originals and mode != "plain")
    incident_tag = 0 if mode == "plain" else 2
    expected_admission = (
        [F] * 7 if originals else [U] * 3 + PARK[:4] if mode == "direct" else PARK[:7]
    )
    dose = 0 if mode == "preturned" else k
    assert c["admission"] == expected_admission
    assert c["preparation"] == [U] * dose + PARK[7 : 9 - dose]
    assert len(c["admission"] + c["preparation"]) == 9
    stock = Counter([F, P] + c["admission"] + c["preparation"])
    source_doors = roster[str(F)][0]
    source_sequence = (
        [source_doors[(source_doors.index(U) + t) % 3] for t in range(7)]
        if originals
        else []
    )
    assert source_sequence.count(U) == (3 if originals else 0)
    for payer, series, tag, frame in (
        (F, source_sequence, source_tag, c["capture"]),
        (U, DOORS[:j], source_tag, c["turns"]),
    ):
        payments(roster, frame, payer, series, tag)
        stock[payer] -= len(series)
        stock.update(series)
    if originals:
        assert source_sequence.count(U) - j >= 1
    h = k if mode == "preturned" else j
    s = stock[U]
    assert s == (0 if mode == "empty" else 3) + dose - j
    sides = assay(c["assay"], roster, offsets)
    inventory = {z: signed(sides[z] + q.get(z, 0) * stock[z]) for z in offsets}
    assert sides[U] == h and inventory[U] == signed(k)
    work = c["work"]
    assert work["free"] == max(0, s - 1) and work["cost"] == (1 if s else 2)
    assert 2 + work["free"] - work["cost"] == s

    def outgoing(n):
        return [DOORS[(h + i) % 3] for i in range(n)]

    payments(roster, work["words"], U, outgoing(work["free"] + 1), source_tag)
    counts = []
    for on, shot in enumerate(c["shots"]):
        assert shot["grant"] == (P if on else PARK[9])
        payments(roster, shot["incident"], P, [U] if on else [], incident_tag)
        n = max(0, s + on - 1)
        assert shot["paid"] == n and shot["stop"] == 8
        counts.append(
            payments(
                roster,
                shot["out"],
                U,
                outgoing(n),
                source_tag | (incident_tag if on else 0),
            )
        )
    assert len(counts) == 2
    delta = [counts[1][v] - counts[0][v] for v in DOORS]
    expect = [] if not s else [DOORS[(s + h - 1) % 3]]
    assert delta == [expect.count(v) for v in DOORS] and delta[0] - delta[1] == signed(
        k
    )
    return inventory, s, delta


def main():
    if not __debug__:
        raise SystemExit("Enable assertions for verification.")
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((OLD / "books.json.gz").read_bytes()))
    assert len(data) == 42
    for priority in range(2):
        (panel,) = [
            r for r in old["panels"] if r["priority"] == priority and not r["gap"]
        ]
        roster = panel["roster"]
        q, offsets = meter(roster, old["support"], old["reporters"])
        assert (
            len(q) == 36
            and len(offsets) == 85
            and q[U] == 1
            and offsets[U] == [0, 1, 2]
        )
        assert roster[str(U)][0] == DOORS and all(
            v in offsets and q.get(v, 0) == 0 for v in DOORS + PARK
        )

        def arm(mode, k, j):
            return data[f"{priority}/{mode}/{k}/{j}"]

        results = {}
        for k in range(3):
            for mode, js in (
                ("live", range(3)),
                ("plain", [k]),
                ("direct", [k]),
                ("empty", [0]),
                ("preturned", [0]),
            ):
                for j in js:
                    results[mode, k, j] = check_arm(
                        arm(mode, k, j), roster, q, offsets, mode, k, j
                    )
        ref = results["live", 0, 0][0]
        for (mode, k, j), (inv, s, delta) in results.items():
            # Replacing the opening source may change the common profile elsewhere.
            base = (
                ref
                if mode in ("live", "plain", "preturned")
                else results[mode, 0, 0][0]
            )
            assert {v: signed(inv[v] - base[v]) for v in inv if inv[v] != base[v]} == (
                {U: signed(k)} if k else {}
            )
        for k in range(3):
            live = arm("live", k, k)
            preturned = arm("preturned", k, 0)
            assert (
                live["work"] == preturned["work"]
                and live["shots"] == preturned["shots"]
            )
            # At equal occupied stock, every port records one probe-on payment.
            assert live["shots"][1]["paid"] == 3 and live["shots"][0]["paid"] == 2
            for control in ("plain", "direct"):
                for lo, co in zip(
                    live["shots"], arm(control, k, k)["shots"], strict=True
                ):
                    for channel in ("incident", "out"):
                        assert omit_marks(lo[channel]) == omit_marks(co[channel])
            assert results["live", k, k][1] == 3
        for j in range(3):
            shots = [arm("live", k, j)["shots"][1] for k in range(3)]
            assert all(row["incident"] == shots[0]["incident"] for row in shots)
            assert all(bytes.fromhex(row["out"][str(U)])[0] % 8 == j for row in shots)
    print(
        "42 preparations, 84 probe/sham arms. Paid 85-site inventories locate each live sign change only at 32676884."
    )
    print(
        "Incoming credit 4. At each preturn count, signed F minus W response is 0,+1,-1. Same-stock probe-on exits are one per port."
    )
    print(
        "Preturned controls have identical fresh marked probe books. Direct deposits and unmarked controls reproduce directions."
    )
    print(
        "A genuinely empty target absorbs one probe without a payout; direct one/two-unit admissions reproduce opposite signs."
    )


if __name__ == "__main__":
    main()
