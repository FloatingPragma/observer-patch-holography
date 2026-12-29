"""Read the original 45 and 66 journals on the three matched source cuts."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENDPOINTS = (45, 66)


def decode(words, opening, home):
    credit = opening["credit"]
    tx = opening["sent"].copy()
    incoming = {int(h): n for h, n in opening["peerSent"].items()}
    rows = []
    for page, b in enumerate(bytes.fromhex(words), opening["version"] + 1):
        port = b & 7
        if port < 3:
            peer = opening["near"][port]
            tx[port] += 1
            ticket = [home, port, tx[port]]
            kind = "send"
        else:
            assert port < 6
            peer = opening["priority"][port - 3]
            incoming[peer] += 1
            credit += 1
            ticket = [peer, incoming[peer]]
            kind = "receive"
        rows.append(
            dict(
                page=page,
                credit=credit,
                kind=kind,
                peer=peer,
                ticket=ticket,
                bits=b >> 3,
            )
        )
    return rows


def pair(local, other, after=None):
    for e in local:
        if e["kind"] != "send" or (after is not None and e["page"] <= after):
            continue
        # The caller only asks about the opposite named endpoint.
        match = [
            y
            for y in other
            if y["kind"] == "receive"
            and y["ticket"] == [e["ticket"][0], e["ticket"][2]]
            and y["bits"] == e["bits"]
        ]
        assert len(match) == 1
        yield e, match[0]


def assess(data):
    histories = {}
    out = {}
    for m in ("10", "11"):
        src = data[m]
        assert {int(k): v for k, v in src["markerCounts"].items() if v} == {
            153 if m == "10" else 105: 1
        }
        out[m] = {}
        for stage, arm in src["stages"].items():
            assert (
                arm["parkedActive"]
                == {"original": 0, "before229": 24698, "after96": 24890}[stage]
            )
            assert arm["endpointFlags"] == [31, 31]
            out[m][stage] = {}
            for mode in ("silent", "ordinary", "immediate"):
                trial = arm[mode]
                rows = {}
                for h in ENDPOINTS:
                    rows[h] = decode(
                        trial["words"].get(str(h), ""), arm["origins"][str(h)], h
                    )
                histories[m, stage, mode] = rows
                if mode == "silent":
                    assert (
                        not trial["words"]
                        and trial["absorbed"] == 0
                        and trial["direct"] is None
                    )
                    continue
                assert trial["grants"] == {"26": 11, "144": 10}
                assert trial["absorbed"] == 21 + 3 * (mode == "immediate")
                fortyfive = [e for e in rows[45] if e["peer"] == 66]
                sixtysix = [e for e in rows[66] if e["peer"] == 45]
                calls = list(pair(fortyfive, sixtysix))
                assert len(calls) == trial["issuedRequests"]
                send, receive = calls[7]
                assert send["ticket"] == trial["requestedTicket"]
                reply, returned = next(pair(sixtysix, fortyfive, receive["page"]))
                assert send["page"] < returned["page"]
                dates = (
                    [send["credit"], returned["credit"]],
                    [receive["credit"], reply["credit"]],
                )
                d = trial["direct"]
                assert [send["ticket"], reply["ticket"]] == [
                    d["requestTicket"],
                    d["replyTicket"],
                ]
                assert dates == (d["caller"], d["responder"])
                dt, wait = (b - a for a, b in dates)
                assert (dt, wait) == (d["elapsed"], d["turnaround"])
                if mode == "immediate":
                    assert trial["threeAt66"] and trial["gate"] == [
                        receive["credit"],
                        receive["page"],
                    ]
                    assert dt == 1 and wait == 0
                else:
                    assert not trial["threeAt66"] and wait == 2
                # Neighbouring seventh ticket in the earlier plan, examined after
                # the registered eighth-return comparison on this remount.
                previous, at_66 = calls[6]
                back, at_45 = next(pair(sixtysix, fortyfive, at_66["page"]))
                seventh = dict(
                    caller=[previous["credit"], at_45["credit"]],
                    responder=[at_66["credit"], back["credit"]],
                    request=previous["ticket"],
                    reply=back["ticket"],
                )
                if stage == "original":
                    assert seventh["caller"] == [1930, 1932] and seventh[
                        "responder"
                    ] == [1961, 1963]
                else:
                    end = 1973 if stage == "after96" and m == "11" else 1974
                    assert seventh == dict(
                        caller=[1971, end],
                        responder=[1988, 1990],
                        request=[45, 0, 659],
                        reply=[66, 2, 683],
                    )
                out[m][stage][mode] = dict(
                    caller=dates[0],
                    responder=dates[1],
                    requests=len(calls),
                    seventh=seventh,
                )
            # The funded intervention takes place only after the same actual request.
            for h in ENDPOINTS:
                f = histories[m, stage, "immediate"][h]
                u = histories[m, stage, "ordinary"][h]
                action = "send" if h == 45 else "receive"
                through = next(
                    i
                    for i, e in enumerate(u)
                    if e["kind"] == action
                    and e["ticket"][0] == 45
                    and e["ticket"][-1] == arm["ordinary"]["requestedTicket"][-1]
                    and e["peer"] == 111 - h
                )
                assert f[: through + 1] == u[: through + 1]
    for mode in ("ordinary", "immediate"):
        assert histories["10", "before229", mode] == histories["11", "before229", mode]
        origin = [out[m]["original"][mode] for m in ("10", "11")]
        assert [b - a for (a, b) in [v["caller"] for v in origin]] == (
            [2, 4] if mode == "ordinary" else [1, 1]
        )
        end = [out[m]["after96"][mode] for m in ("10", "11")]
        assert all(
            v["caller"] == [1974, 1978 if mode == "ordinary" else 1975] for v in end
        )
        assert all(
            v["responder"] == [1991, 1993 if mode == "ordinary" else 1991] for v in end
        )
        a, b = [histories[m, "after96", mode][45] for m in ("10", "11")]
        j = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y)
        assert (j, a[j]["credit"], b[j]["credit"], a[j]["peer"], b[j]["peer"]) == (
            40,
            1973,
            1973,
            26,
            66,
        )
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    with gzip.open(HERE / "range-books.json.gz", "rt") as f:
        result = assess(json.load(f))
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Verified the bilateral eighth request and return on all twelve probe arms and six silent controls."
    )
