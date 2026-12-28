"""Read Ada's returned offers and compare both retained originals on R1 and R2."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
from engine import PAIRS, Settlement, prepare

EXPECTED = {
    "LIR-01-WHOLE-L4": (21_059_970, 10, 9),
    "LIR-01-PATCH-202": (6_643_230, 6, 4),
}


def page(opening, raw):
    if not raw:
        return None
    credit, one_based_writer = divmod(int(raw), 1 << 32)
    writer = one_based_writer - 1
    return dict(
        writerRegister=writer,
        writerAddress=opening.address(writer),
        writerCredit=credit,
    )


def direct_receipts(bank):
    """Read original door tape, locating each Ada receipt and its Bea issuer."""
    home, peer = 0, bank.a.bea
    peer_side = bank.near[peer].tolist().index(home)
    slot = bank.priority[home].tolist().index(peer)
    sends = [
        i for i, word in enumerate(bank.words(peer), 1) if int(word) % 8 == peer_side
    ]
    tickets = {}
    credit = ordinal = 0
    for entry, word in enumerate(bank.words(home), 1):
        opcode = int(word) % 8
        if opcode < 3:
            continue
        credit += 1
        if opcode != 3 + slot:
            continue
        ordinal += 1
        peer_entry = sends[ordinal - 1]
        assert int(bank.words(peer)[peer_entry - 1]) >> 3 == int(word) >> 3
        tickets[credit] = dict(
            AdaCredit=credit,
            AdaEntry=entry,
            BeaEntry=peer_entry,
            BeaSide=peer_side,
            ticketOrdinal=ordinal,
        )
    assert ordinal == len(sends)
    return tickets


def run(row):
    opening = prepare(**row["settings"])
    bank = Settlement(opening).advance()
    assert bank.settled and bank.fingerprint() == row["history"]
    payments, ack_count, joint_count = EXPECTED[row["run"]]
    assert int(bank.debit.sum()) == int(bank.sent.sum()) == row["payments"] == payments
    assert int(bank.stock[-1]) == row["absorbed"]
    assert int(bank.credit.sum()) == payments - row["absorbed"]
    assert int(bank.credit.sum() + bank.debit.sum()) == row["entries"]
    assert list(map(int, bank.credit[[0, opening.bea]])) == [
        row["credits"]["ada"],
        row["credits"]["bea"],
    ]
    tickets = direct_receipts(bank)
    pairs = []
    for idx, pair in enumerate(PAIRS):
        ack = int(bank.ack[idx])
        a, b = (page(opening, value) for value in bank.page[[0, opening.bea], idx])
        same = a is not None and a == b
        pairs.append(
            dict(
                pair=list(pair),
                returnedOffer=tickets[ack] if ack else None,
                AdaRetained=a,
                BeaRetained=b,
                jointOriginalAtClearance=same,
            )
        )
    acknowledged = [r for r in pairs if r["returnedOffer"]]
    correct = [r for r in acknowledged if r["jointOriginalAtClearance"]]
    disagree = [r for r in acknowledged if not r["jointOriginalAtClearance"]]
    assert len(acknowledged) == ack_count and len(correct) == joint_count
    assert all(
        r["AdaRetained"] is not None and r["BeaRetained"] is not None
        for r in acknowledged
    )
    return dict(
        run=row["run"],
        settings=row["settings"],
        historyFingerprint=row["history"],
        payments=payments,
        workingReceipts=int(bank.credit.sum()),
        AdaRegister=0,
        AdaAddress=opening.address(0),
        BeaRegister=opening.bea,
        BeaAddress=opening.address(opening.bea),
        clearanceCredits=row["credits"],
        returnedOffers=ack_count,
        jointOriginalsAmongReturned=joint_count,
        differingPairsAmongReturned=[r["pair"] for r in disagree],
        pairs=pairs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    manifest = json.loads((LAW / "fixtures/release.json").read_bytes())
    runs = [run(r) for r in manifest["runs"] if r["run"] in EXPECTED]
    assert [r["run"] for r in runs] == list(EXPECTED)
    payload = json.dumps(dict(release=manifest["release"], runs=runs), indent=2) + "\n"
    path = HERE / "standard.json"
    if args.write:
        path.write_text(payload)
    else:
        assert path.read_text() == payload
    for result in runs:
        print(
            result["run"],
            result["payments"],
            "payments;",
            result["returnedOffers"],
            "returned offers;",
            result["jointOriginalsAmongReturned"],
            "joint originals; differing pairs",
            result["differingPairsAmongReturned"],
        )
