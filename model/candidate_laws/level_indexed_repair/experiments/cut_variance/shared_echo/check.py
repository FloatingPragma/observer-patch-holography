"""Match the request and return on both clocks; compare with the archived earlier loop."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "shared"


def ticket(rows, identity, action):
    matches = [r for r in rows if r[4] == identity and r[2] == action]
    assert len(matches) == 1
    return matches[0]


def prior(words, home, sites):
    h = sites[home]
    credits = h["credit"]
    out = h["sent"][:]
    inbound = {}
    rows = []
    for loc, byte in enumerate(
        bytes.fromhex(words.get(str(home), "")), h["credit"] + h["debit"] + 1
    ):
        port = byte & 7
        if port < 3:
            peer = h["near"][port]
            out[port] += 1
            t = [home, port, out[port]]
            kind = "send"
        else:
            peer = h["priority"][port - 3]
            side = sites[peer]["near"].index(home)
            key = (peer, side)
            inbound[key] = inbound.get(key, sites[peer]["sent"][side]) + 1
            credits += 1
            t = [peer, side, inbound[key]]
            kind = "receive"
        rows.append([loc, credits, kind, peer, t, byte >> 3])
    return rows


def same_contact(a, b):
    assert a[2] == "send" and b[2] == "receive" and a[4:] == b[4:]


def check():
    cases = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    inputs = json.loads(gzip.decompress((SHARED / "relay-books.json.gz").read_bytes()))
    old = json.loads(
        gzip.decompress((HERE.parent / "books-202-1500.json.gz").read_bytes())
    )
    sites = {int(h): row for h, row in old["sites"].items()}
    all_cases = {(m, i, k) for m in inputs for i in (2, 11) for k in range(3)}
    checked = set()
    for arm, settings in cases.items():
        m, i = arm.split("/")
        i = int(i)
        a = prior(inputs[m][i], 45, sites)
        b = prior(inputs[m][i], 66, sites)
        p = [45, 0, 638]
        q = [66, 2, 650]
        a0, b0 = ticket(a, p, "send"), ticket(b, p, "receive")
        b1, a1 = ticket(b, q, "send"), ticket(a, q, "receive")
        same_contact(a0, b0)
        same_contact(b1, a1)
        assert (a0[1], b0[1], b1[1], a1[1]) == (1909, 1945, 1945, 1910)
        for power, book in settings.items():
            n = int(power)
            assert book["sinkAdmissions"] == 1 + n
            for who, old_rows, key in ((45, a, "home"), (66, b, "end")):
                prev = old_rows[-1]
                for row in book[key]:
                    assert row[0] == prev[0] + 1 and row[1] == prev[1] + int(
                        row[2] == "receive"
                    )
                    assert (
                        sites[who]["near"]
                        if row[2] == "send"
                        else sites[who]["priority"]
                    ).count(row[3]) == 1
                    prev = row
            c, d = book["home"], book["end"]
            ask = ticket(c, [45, 0, 639], "send")
            heard = ticket(d, [45, 0, 639], "receive")
            ans = ticket(d, [66, 2, 651], "send")
            got = ticket(c, [66, 2, 651], "receive")
            same_contact(ask, heard)
            same_contact(ans, got)
            assert heard == book["gateReceipt"] == d[0]
            assert [
                u for u in d if u[0] <= book["firstCut"]["66"] and u[2] == "send"
            ] == book["firstResponse"]
            assert [r[3] for r in book["firstResponse"]] == [43, 95, 45][: 1 + n]
            assert (ask[1], heard[1], ans[1], got[1]) == (1911, 1946, 1948 - n, 1912)
            assert (got[0] <= book["firstCut"]["45"]) == (n == 2)
            # Compare every crossing of the enrolled pair in chronological ticket order.
            for src, dst, home, peer in ((c, d, 45, 66), (d, c, 66, 45)):
                outgoing = [z[4:] for z in src if z[2:4] == ["send", peer]]
                incoming = [z[4:] for z in dst if z[2:4] == ["receive", home]]
                assert outgoing == incoming
            tag = 0 if m == "disabled" else (16 if m == "truthful" else 8)
            assert (ask[5] & 24) == (tag if i == 11 else 0)
            assert (got[5] & 24) == (tag if i == 11 or n == 0 else 0)
            checked.add((m, i, n))
    assert checked == all_cases and len(checked) == 18
    print("18 same-clock request/reply pairs; 45 measures 1 credit in every case.")
    print("0, 1, 2 added units at 66 give 2, 1, 0 local credits of dwell.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check()
