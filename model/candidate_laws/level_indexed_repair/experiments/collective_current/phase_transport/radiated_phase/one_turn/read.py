"""Read named payments on the one-turn source and the original two-path collision."""
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCKS = {64157: 64132, 62751: 62748, 62737: 63112, 63159: 63156, 63161: 63148}


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def traffic(row, u):
    out, inc = row["doors"][str(u)]
    for op in bytes.fromhex(row["books"][str(u)]):
        code = op % 8
        assert code < 6
        incoming = code >= 3
        yield incoming, (inc if incoming else out)[code % 3], op // 8


def readings(row, u):
    events = list(traffic(row, u))
    for peer in row["doors"][str(u)][0]:
        peer_book = list(traffic(row, peer))
        for direction in (False, True):
            assert [w for d, v, w in events if d == direction and v == peer] == [
                w for d, v, w in peer_book if d != direction and v == u]
    intake = []
    result = []
    for incoming, peer, _ in events:
        if incoming:
            intake.append(peer)
        else:
            if CLOCKS[u] in intake:
                assert len(intake) == len(set(intake))
                result.append(len(intake) - 2)
            intake.clear()
    return result


def pulses(station):
    return {i + 1 for i in range(len(station) - 1) if station[i:i+2] == [1, -1]}


def common(stations):
    starts = [pulses(z) for z in stations]
    return sorted(i for i in starts[0] if all(i + 2*j in s for j, s in enumerate(starts)))


def original():
    old = run_path(str(HERE.parent / "read.py"))
    layout = old["RIG"]
    for key, arms in load(HERE.parent / "wider.json.gz").items():
        _, _, mounting, delay = map(int, key.split("/"))
        for arm, row in arms.items():
            books = old["books"](202, row, layout["PATHS"])
            z = []
            for p in layout["STATIONS"]:
                intakes = [group for group in old["READ"]["groups"](books[p]) if "2" in group]
                assert all(len(group) == len(set(group)) for group in intakes)
                z.append([len(group) - 2 for group in intakes])
            n = min(len(s) - 1 - 2*j for j, s in enumerate(z))
            visible = arm in ("both", "swapped")
            assert n == (245 if mounting else 230)
            assert common(z) == ([2 + delay] if visible else [])
            if visible:
                assert pulses(z[0]) == {2 + delay}
    print("Original collision: exactly one signed passage at 64157 on each joint release.")


def main():
    data = load(HERE / "books.json.gz")
    assert len(data) == 12
    for radius in (44, 68):
        for mounting in (0, 1):
            for arm in ("collect", "keep", "sham"):
                row = data[f"{radius}/{mounting}/{arm}"]
                assert row["detectors"] == list(CLOCKS)
                ticket = row["ticket"]
                if arm == "sham":
                    assert ticket is None
                else:
                    assert ticket[:2] == ["65171", "65180"] and ticket[-2:] == [1, 1]
                    payer = next(traffic(row, 65171))
                    recipient = next(traffic(row, 65180))
                    assert payer == (False, 65180, ticket[2] // 8)
                    assert recipient == (True, 65171, ticket[3] // 8)
                    assert payer[2] == recipient[2]
                withdrawal = row["withdrawal"]
                if arm == "keep":
                    assert withdrawal is None
                else:
                    u, before, after = withdrawal
                    assert u == (65171 if arm == "sham" else 65180) and before == after + 1
                z = [readings(row, u) for u in CLOCKS]
                signed = [1, -1] if arm == "collect" else [1, 0] if arm == "keep" else [0, 0]
                for j, s in enumerate(z):
                    expected = signed if radius == 68 or j < 3 else [0, 0]
                    assert s[4+2*j:6+2*j] == expected
                assert common(z[:3]) == ([5] if arm == "collect" else [])
                assert common(z) == ([5] if radius == 68 and arm == "collect" else [])
                if arm == "collect":
                    counts = [len(pulses(s)) for s in z[:3]]
                    assert min(counts) == 1
                    n = min(len(s) - 1 - 2*j for j, s in enumerate(z[:3]))
                    print(radius, mounting, "eligible starts", n, "local signed pairs", counts)
    original()


if __name__ == "__main__":
    main()
