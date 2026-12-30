"""Recover command, acknowledgement and final arrival dates from bilateral local words."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "guides.py"))
W, V, K, B, J = G["PILOT"]
S, H, GEAR = 32670721, 32670723, 32670742
SCIENCE = run_path(str(HERE.parent.parent / "routes.py"))["SCIENCE"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(pages, charts):
    records = {}
    issued, heard = Counter(), Counter()
    for site, raw in pages.items():
        home = int(site)
        near, incoming = charts[site]
        events = []
        for n in bytes.fromhex(raw):
            assert 0 <= n < 6
            if n < 3:
                pair = home, near[n]
                issued[pair] += 1
            else:
                pair = incoming[n - 3], home
                heard[pair] += 1
            events.append(pair)
        records[home] = events
    assert issued == heard
    return records


def original(row):
    pages = {
        site: "".join(raw for visit, raw in groups)
        for site, groups in row["words"].items()
    }
    return decode(pages, row["charts"])


def read_one(row, bare, source, wait, command, priority):
    records = decode(row["pages"], row["charts"])
    motor = (H, GEAR)
    augmented = bool(row["grants"])
    science = {}
    for home, events in records.items():
        clean = []
        sent_to_v = 0
        for payer, receiver in events:
            if payer in motor:
                continue
            if (payer, receiver) == (W, V):
                sent_to_v += 1
                if sent_to_v == 2:
                    continue
            if (payer, receiver) in ((W, S), (W, H), (V, W)):
                continue
            clean.append((payer, receiver))
        if clean:
            science[home] = clean
    forced_blank = source == "miss" and command == 2
    if forced_blank:
        expected = {site: list(word) for site, word in bare.items()}
        coast = SCIENCE[SCIENCE.index(V) :]
        for edge in zip(coast, coast[1:]):
            for home in edge:
                expected.setdefault(home, []).append(edge)
        assert science == expected
    elif source == "miss" or command:
        assert science == bare
    else:
        for site, events in science.items():
            assert events == bare[site][: len(events)]
    assert augmented == (forced_blank or bool(command and source != "miss"))
    # The register withdraws every clock tick before the next service of its payee.
    for m in motor:
        transfers = Counter(u for p, u in records[m] if p == m)
        assert len(transfers) == 3 and len(set(transfers.values())) == 1
        for u, n in transfers.items():
            assert row["retired"][f"{m}/{u}"] == n

    def dated(site, ticker):
        count = 0
        result = defaultdict(list)
        for pair in records[site]:
            if pair == (ticker, site):
                count += 1
            else:
                result[pair].append(count)
        return result

    w = dated(W, H)
    b = dated(B, GEAR)
    if not augmented:
        assert w[V, W] == w[S, W] == [] and len(w[W, V]) == 1
        return None
    assert row["grants"] == [[W, 3, 8 + wait]]
    assert len(w[W, V]) == 2 and len(w[S, W]) == 1
    if forced_blank:
        assert w[V, W] == [] and "hold" not in row["phases"]
        return (w[W, V][-1], None, w[S, W][0], b[B, J][0], None)
    assert len(w[V, W]) == 1
    assert len(w[W, S]) == len(w[W, H]) == 1
    assert row["phases"]["hold"][0] < row["grants"][0][-1]
    # The acknowledgement and the science are two separate paid issues in V's book.
    v = records[V]
    j = max(i for i, pair in enumerate(v) if pair == (W, V))
    assert v[j + 1 : j + 3] == [(V, SCIENCE[SCIENCE.index(V) + 1]), (V, W)]
    assert row["charts"][str(W)][1] == ([V, H, S] if priority == 0 else [V, S, H])
    return (w[W, V][-1], w[V, W][0], w[S, W][0], b[B, J][0], b[J, B][0])


def main():
    rows, archive = load(HERE / "books.json.gz"), load(HERE.parent / "books.json.gz")
    samples = {}
    for key, row in rows.items():
        sense, source, priority, wait, command = key.split("/")
        bare = original(archive[f"{sense}/16/{source}/pilot/0"])
        samples[key] = read_one(
            row, bare, source, int(wait), int(command), int(priority)
        )
    assert len(samples) == 20
    for sense in ("-1", "1"):
        for source, expected in (
            ("direct", (2, 3)),
            ("mirror", (2, 4)),
            ("side", (3, 4)),
        ):
            for priority, final in ((0, 13), (1, 12)):
                assert samples[f"{sense}/{source}/{priority}/0/1"] == (
                    8,
                    8,
                    final,
                    *expected,
                )
        assert samples[f"{sense}/mirror/0/1/1"] == (9, 9, 14, 2, 4)
        assert samples[f"{sense}/mirror/0/0/0"] is None
        assert samples[f"{sense}/miss/0/0/1"] is None
        assert samples[f"{sense}/miss/0/0/2"] == (8, None, 13, 2, None)
    direct = samples["1/direct/0/0/1"]
    reflected = samples["1/mirror/1/0/1"]
    lower = direct[2] - (direct[1] + 1)
    upper = (reflected[2] + 1) - reflected[0]
    bound = Fraction(upper, lower)
    assert bound == Fraction(5, 4) and bound**2 < Fraction(15, 7)
    f = Fraction(1, 3)
    assert f**2 * (bound**2 - 1) / (bound**2 - f**2) == Fraction(9, 209)
    assert f * (bound + 1) / (bound - f) == Fraction(9, 11)
    first_priority = Fraction(14 - 8, 13 - 9)
    assert first_priority == Fraction(3, 2)
    assert f**2 * (first_priority**2 - 1) / (first_priority**2 - f**2) == Fraction(
        5, 77
    )
    print("20 source, receiver and command preparations on both native collars.")
    print(
        "W command 8, acknowledgement 8, science 13 or 12. Forced blank has no acknowledgement."
    )
    print(
        "Complementary detector order: guided return/direct duration below 5/4 on one common W period."
    )
    return samples


if __name__ == "__main__":
    assert __debug__
    main()
