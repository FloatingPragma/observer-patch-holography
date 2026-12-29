"""Distinguish an affordable local payment from a payment received from observer 24."""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def price(h, packet, origins):
    o = origins[str(h)]
    expected = defaultdict(list)
    notes = bytes.fromhex(packet.get(str(h), ""))
    for b in notes:
        k = b & 7
        assert k < 3
        expected[o["near"][k]].append(b >> 3)
    for peer, values in expected.items():
        receipts = bytes.fromhex(packet[str(peer)])
        assert all(3 <= (b & 7) < 6 for b in receipts)
        if str(peer) in origins:
            assert all(
                origins[str(peer)]["priority"][(b & 7) - 3] == h for b in receipts
            )
        assert [b >> 3 for b in receipts] == values
    assert set(map(int, packet)) == ({h} | set(expected) if notes else set())
    return len(notes)


def decode(case):
    origins = case["origins"]
    words = case["receivingBooks"]
    observed = {}
    for h in (24, 22, 2):
        o = origins[str(h)]
        sent = o["sent"][:]
        for j, b in enumerate(bytes.fromhex(words[str(h)]), o["page"] + 1):
            k = b & 7
            assert k < 3
            sent[k] += 1
            if o["near"][k] == 11:
                assert h not in observed
                observed[h] = (h, k, sent[k], o["credit"], j, b >> 3)
    o = origins["11"]
    matches = []
    for t, b in enumerate(bytes.fromhex(words["11"]), 1):
        slot = (b & 7) - 3
        assert 0 <= slot < 3
        h = o["priority"][slot]
        u, k, n, c, j, tag = observed.pop(h)
        assert tag == b >> 3
        matches.append(
            dict(
                ticket=[u, k, n],
                payload=tag,
                sourceCredit=c,
                sourcePage=j,
                receiverCredit=o["credit"] + t,
                receiverPage=o["page"] + t,
            )
        )
    assert not observed
    work = {
        when: {str(h): price(h, case[when][str(h)], origins) for h in (24, 11)}
        for when in ("diagnosedWorkBefore", "diagnosedWorkAfter")
    }
    fresh = bytes.fromhex(case["followingAt11"])
    assert all((b & 7) < 3 for b in fresh)
    return dict(
        before=work["diagnosedWorkBefore"],
        after=work["diagnosedWorkAfter"],
        directFundingPage=case["directFundingPage"],
        nextOrdinaryIssuesAt11=len(fresh),
        arrivals=matches,
    )


def read():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        book = json.load(f)
    assert set(book) == {
        f"{m}/{p}/{s}/{d}"
        for m in (10, 11)
        for p in (0, 1)
        for s in (0, 1)
        for d in (0, 1)
    }
    out = {k: decode(b) for k, b in book.items()}
    for m in (10, 11):
        for p in (0, 1):
            cases = [[out[f"{m}/{p}/{s}/{d}"] for d in (0, 1)] for s in (0, 1)]
            baseline = cases[0][0]
            for s in (0, 1):
                for d in (0, 1):
                    r = cases[s][d]
                    assert r["before"]["24"] == 2 + s and r["after"]["24"] == 0
                    assert r["before"]["11"] == baseline["before"]["11"] + d
                    assert r["after"]["11"] == baseline["after"]["11"] + s + d
                    assert r["after"]["11"] == r["before"]["11"] + len(r["arrivals"])
                    assert [t["ticket"][0] for t in r["arrivals"]] == (
                        [24, 22, 2] if s else [22, 2]
                    )
                    assert r["arrivals"][0]["receiverCredit"] == 19012
                    if s:
                        assert (
                            r["arrivals"][0]["ticket"] == [24, 1, 6537]
                            and r["arrivals"][0]["sourceCredit"] == 18243
                        )
            assert cases[1][0]["after"] == cases[0][1]["after"]
            assert (
                cases[1][0]["nextOrdinaryIssuesAt11"]
                == cases[0][1]["nextOrdinaryIssuesAt11"]
            )
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = json.dumps(read(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if a.record:
        dest.write_text(raw)
    assert dest.read_text() == raw
    print(
        "Verified matched work probes and dated funding controls on all sixteen arms."
    )
