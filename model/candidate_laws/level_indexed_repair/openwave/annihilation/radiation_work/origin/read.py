"""Independently account for work, compare the masked counters, and read relay 1299."""

import argparse
from collections import Counter
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
W = runpy.run_path(str(HERE.parent / "read.py"))
GROUPS = (
    ("primary/42/A", 1301, 1679),
    ("held/42/A", 1301, 1679),
    ("primary/2/B", 1311, 1689),
)
MUX, RELAY, STOP = 1676, 1299, 1302


def suffix(before, after):
    assert all(after[u].startswith(tape) for u, tape in before.items())
    return {
        u: tape[len(before.get(u, "")) :]
        for u, tape in after.items()
        if len(tape) > len(before.get(u, ""))
    }


def inspect():
    data = W["load"](HERE / "books.json.gz")
    work = W["load"](HERE.parent / "books.json.gz")
    flights = W["load"](W["EXCHANGE"] / "number/books.json.gz")
    doors = {int(k): v for k, v in {**work["doors"], **data["doors"]}.items()}

    def decode(frame):
        return W["decode"](frame, doors)[0]

    def count_sinks(traffic):
        return sum(n for (u, v), n in traffic.items() if v // 2 == 653)

    def diagnostic(science, closed, ending):
        # The run of four consecutive paid credits from STOP is detected on
        # 1299's own local book; its pre-marker run never contains such a word.
        pr = sorted(v for v in doors[RELAY] if v // 2 % 257 != 139)
        earlier = bytes.fromhex(closed.get(str(RELAY), ""))
        later = bytes.fromhex(ending.get(str(RELAY), ""))
        mark = bytes([3 + pr.index(STOP)]) * 4
        assert mark not in earlier and later == mark
        sequence = earlier + later
        window = sequence[: sequence.index(mark)]
        assert sum(w < 3 for w in window) == sum(w < 3 for w in earlier)
        counted = sum(w >= 3 and pr[w - 3] == MUX for w in window)
        assert counted == sum(
            w >= 3 and pr[w - 3] == MUX
            for w in bytes.fromhex(science.get(str(RELAY), ""))
        )
        return counted, sum(w < 3 for w in window)

    observations = {}
    count = 0
    prices = Counter()
    for key, gate, source in GROUPS:
        donors = (1302, 1394) if gate == 1301 else (1308, 1304)
        reference = flights["cases"][key + "/2"]
        honest = reference["closed"][str(gate)]
        expected = {}
        for dose in (0, 2):
            old = flights["cases"][f"{key}/{dose}"]
            if dose == 0:
                assert old["science"] == old["before"] == {}
            orig_calls = work["cases"][f"number/{key}/{dose}"]
            for k in range(3) if dose else (0,):
                case = data["cases"][f"{key}/{dose}/{k}"]
                assert case["gate"] == gate and case["before"] == old["before"]
                first = decode(case["before"])
                assert first[source, MUX] == dose
                assert all(u == source for u, v in first)
                cut = case["cut"]
                remote = decode(suffix(case["before"], cut))
                assert count_sinks(remote) == k
                assert all(
                    old["science"][u].startswith(tape) for u, tape in cut.items()
                )
                if k == 2:
                    assert cut == old["science"]
                remote_cuts = [
                    a
                    for a in orig_calls
                    if a["entry"] <= len(bytes.fromhex(cut.get(str(gate), "")))
                ]
                assert len(remote_cuts) == k and all(
                    c["gate"] == gate for c in remote_cuts
                )
                for mode, row in case["branches"].items():
                    masked = int(mode[-1]) if mode.startswith("pilot") else 0
                    pilot = decode(suffix(cut, row["pilot"]))
                    assert pilot == Counter({(MUX, v): masked for v in doors[MUX]})
                    if masked:
                        assert (
                            not k
                            and gate not in doors[MUX]
                            and pilot[MUX, RELAY] == masked
                        )
                    contacts = decode(suffix(row["pilot"], row["science"]))
                    stops = len(row["attempts"])
                    active = mode not in ("unfunded", "park")
                    paid = stops if active else 0
                    assert row["attempts"] == [0 if active else 8] * stops
                    local_payers = (
                        (donors * 2)[{0: 0, 1: 1, 2: 4}[k] :] if mode != "park" else ()
                    )
                    assert stops == 4 * len(local_payers)
                    assert all(u in (*donors, gate) for u, v in contacts)
                    for u in donors:
                        assert all(
                            contacts[u, v] == int(active) * local_payers.count(u)
                            for v in doors[u]
                        )
                    assert paid == sum(contacts.values())
                    science = row["science"]
                    closed = row["closed"]
                    received = decode(science)
                    assert received[gate, 1306] == k + (2 - k) * active
                    assert count_sinks(received) == received[gate, 1306]
                    assert count_sinks(contacts) == (2 - k) * active
                    if active:
                        assert closed[str(gate)] == honest
                    closure = decode(suffix(science, closed))
                    assert closure == Counter(
                        {(u, v): 1 for u in (1394, 1308) for v in doors[u]}
                    )
                    assert decode(row["stopMarker"]) == Counter(
                        {(STOP, v): 4 for v in doors[STOP]}
                    )
                    trials, dates = W["audit"](
                        remote_cuts + row["prices"], science, doors
                    )
                    assert (
                        trials == {(5, 6, 5): received[gate, 1306]}
                        if received[gate, 1306]
                        else not trials
                    )
                    assert sorted(dates.values()) == [1, 4][: received[gate, 1306]]
                    prices.update(trials)
                    mux_in, relay_out = diagnostic(science, closed, row["stopMarker"])
                    if masked:
                        assert mux_in == masked and relay_out == 0
                    else:
                        assert min(2, mux_in) == k and min(2, relay_out) == k
                    if dose == 2 and mode == "local":
                        expected[str(k)] = [mux_in, relay_out]
                    count += 1
        # Remove the entire external source preparation under identical local
        # service. All books of both detectors and 1299 through their own
        # registered closes are preserved, even with the paid mixer decoy.
        on = data["cases"][f"{key}/2/0"]["branches"]
        off = data["cases"][f"{key}/0/0"]["branches"]
        for mode in on:
            for site in (1301, 1311, RELAY):
                for field in ("closed", "stopMarker"):
                    assert on[mode][field].get(str(site), "") == off[mode][field].get(
                        str(site), ""
                    )
        assert len(expected) == 3
        observations[key] = expected
    assert count == 54
    assert set(prices) == {(5, 6, 5)}
    return dict(
        trialsPerCollar=count,
        pricedDisposals=sum(prices.values()),
        relayReceiptsAndIssues=observations,
        localCounts=[2, 1, 0],
        remoteCounts=[0, 1, 2],
        darkTailCounts=[0, 1, 2],
        stoppedWitnessReceipts=[1, 2, 3],
        stoppedWitnessIssues=[0, 0, 0],
    )


def replay_card(data):
    return dict(
        label="Which of two discharges needs the remote source?",
        substrate="On each of the three illuminated doubles, stop the remote flight after zero, one, or both disposals. Try the remaining side donors unfunded and funded. Each remote preparation made the same two payments into 1676.",
        observer="1301 or 1311 records two collector payments on its unchanged bright book. Relay 1299 counts receipts from 1676 and its own onward issues up to a four-receipt local mark.",
        clock="On every matched bright book the two disposals fall at credits 1 and 4. Each working witness prices its two-delivery task between its own closing receipts.",
        reading="With the local funding off every attempted tail payment refused. With it on, the complete double was restored for every remote contribution. Funding the upstream mixer also counterfeited the relay receive-count while the relay made no onward payment.",
        values=[
            dict(
                label="Remote contributions possible behind the same bright book",
                value=", ".join(map(str, data["remoteCounts"])),
            ),
            dict(
                label="Local work required for their complements",
                value=", ".join(map(str, data["localCounts"])),
            ),
            dict(
                label="Real mixer receipts possible at held 1299; no causal remote output",
                value=", ".join(map(str, data["stoppedWitnessReceipts"])),
            ),
        ],
        evidence="origin/README.md",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    answer = inspect()
    record = parser.parse_args().record
    for name, payload in (
        ("readings.json", answer),
        ("card.json", replay_card(answer)),
    ):
        path = HERE / name
        raw = json.dumps(payload, indent=2) + "\n"
        if record and not path.exists():
            with path.open("x") as stream:
                stream.write(raw)
        assert path.read_text() == raw
    print(answer)
