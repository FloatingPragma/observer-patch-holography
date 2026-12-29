"""Recover the inlet, closed target and exterior work using bilateral paid books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GRAV = (
    HERE.parents[4] / "source_cone_geometry/free_release/recoil_target/optical_return"
)
G = run_path(str(GRAV / "read.py"))
REF = G["REF"]
load, peers, inbound = (REF[k] for k in ("load", "peers", "inbound"))
X, R, L, D = G["SITES"]
PORTS = (R, L, D)
RIM = {v for i in PORTS for v in peers(i) if v != X}
SITES = {X, *PORTS, *RIM}


def panels(data, credit, debit):
    assert set(map(int, data)) == SITES
    prices, first = {}, {}
    for key, v in data.items():
        u = int(key)
        prices[u] = G["price"](u, v, credit, debit)
        first[u] = next(
            bytes.fromhex(frame[key])[0] for frame in v["bids"] if key in frame
        )
    return prices, first


def verify(studies):
    gravity = load(GRAV / "books.json.gz")
    optics = HERE.parents[3] / "photon/charged_target/converted_pair"
    states = load(optics / "paired_star.json.gz")["trials"]
    captured = load(optics / "opened_x.json.gz")["flights"]
    for sense in (-1, 1):
        _, _, arrivals = REF["catch_books"](sense, "flight", X, states, captured)
        for name in ("optical", "direct", "vacant"):
            study = studies[f"{sense}/{name}"]
            prior = gravity[f"{sense}/{R}/{name}"]
            src = Counter(arrivals) if name == "optical" else Counter()
            sent = src.copy()
            if name == "optical":
                sent[1940] += 1
                sent[X] -= 1
            past = {int(k): bytes.fromhex(v) for k, v in study["past"].items()}
            assert all(len(past[u]) == src[u] + sent[u] for u in SITES)
            assert all(study["past"][key] == v for key, v in prior["past"].items())
            opening, door = panels(study["opening"], src, sent)
            assert {u: study["opening"][str(u)] for u in (X, *PORTS)} == {
                int(k): v for k, v in prior["cuts"][0].items()
            }
            restored = None
            for i in PORTS:
                row = study["rows"][str(i)]
                credit, debit = src.copy(), sent.copy()
                books = {u: bytearray(past[u]) for u in SITES}
                ins, outs = [], []
                assert len(row["steps"]) == 9
                prior_pair = []
                for frame, (send, answer) in enumerate(row["steps"]):
                    assert send[0] == i
                    assert not answer or (send[1] == X and answer[0] == X)
                    for event in (send, answer):
                        if event is None:
                            continue
                        u, v, op, got, local_issue, local_receipt = event
                        assert (
                            peers(u)[op] == v
                            and 0 <= op <= 2
                            and got == 3 + inbound(v).index(u)
                        )
                        debit[u] += 1
                        credit[v] += 1
                        assert (local_issue, local_receipt) == (debit[u], credit[v])
                        books[u].append(op)
                        books[v].append(got)
                        if v == X:
                            ins.append(u)
                        if u == X:
                            outs.append(v)
                        if frame == 0:
                            prior_pair.append([u, v, op, got, credit[u], credit[v]])
                if i == R:
                    assert prior_pair == prior["events"]
                assert ins == [i] * 3
                assert (
                    outs
                    == list(PORTS[j] for j in (0, 1, 2))[: 2 if name == "vacant" else 3]
                )
                assert row["books"] == {str(u): b.hex() for u, b in books.items()}
                end, after_door = panels(row["end"], credit, debit)
                matched, comp_door = panels(row["matched"], credit, debit)
                assert all(end[u] == opening[u] - outs.count(u) for u in PORTS)
                assert end[X] == 3 and opening[X] == (4 if name == "vacant" else 3)
                assert all(after_door[u] == door[u] for u in SITES - {X})
                assert after_door[X] == (door[X] + len(outs)) % 3
                touched = {u for u in RIM if end[u] < opening[u]}
                assert len(touched) == 2 and touched == set(peers(i)) - {X}
                assert all(opening[u] - end[u] == 3 * int(u in touched) for u in RIM)
                assert set(row["compensation"]) == RIM - touched
                assert comp_door == after_door and all(
                    matched[u] == opening[u] - 3 for u in RIM
                )
                assert all(end[u] == matched[u] for u in (X, *PORTS))
                for width, free in row["free"].items():
                    assert width in ("3", "4") and free["writers"] == len(
                        free["journals"]
                    )
                    codes = [
                        op
                        for raw in free["journals"].values()
                        for op in bytes.fromhex(raw)
                    ]
                    assert codes and max(codes) < 6
                    issues = sum(op < 3 for op in codes)
                    assert (
                        issues == free["issues"]
                        and 2 * issues - len(codes) == free["collector"]
                    )
                result = (matched, comp_door, row["free"])
                if restored is None:
                    restored = result
                assert result == restored
    assert set(studies) == {
        f"{s}/{name}" for s in (-1, 1) for name in ("optical", "direct", "vacant")
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    studies = load(HERE / "books.json.gz")
    verify(studies)
    print(
        "All three inlet trains give three receipts at X. Its three occupied exits restore its door and price."
    )
    print(
        "Two guide outlets each buy a three-grant saving. Compensation equalizes all ten surveyed jobs."
    )
