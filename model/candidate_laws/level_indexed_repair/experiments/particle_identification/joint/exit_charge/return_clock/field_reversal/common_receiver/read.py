"""Score the shared contact, its two distinct historic baselines and the field-only controls."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "read.py"))
RETURN, CAL, tickets, face_value = (
    FIELD[k] for k in ("RETURN", "CAL", "tickets", "face_value")
)
EXISTING = HERE.parents[1] / "common_passage"


def audit(data, prime):
    ring, rim, roster = (data[k] for k in ("ring", "rim", "roster"))
    a, b = ring[2:4]
    y, x = data["field"]
    lead = data["lead"]
    q = dict(zip(ring + rim, RETURN["effective_meter"](ring + rim), strict=True))
    offsets = {}
    for u in (a, b):
        sums = [0]
        for v in roster[str(u)][0]:
            sums.append(sums[-1] + q[u] - q[v])
        assert sums.pop() == 0
        offsets[u] = sums

    def inventory(panel, base):
        return {
            u: (panel[u][0] - base[u][0]) * q[u]
            + offsets[u][panel[u][1]]
            - offsets[u][base[u][1]]
            for u in (a, b)
        }

    old = CAL["load"](EXISTING / "books.json.gz")
    expected = {
        f"{s}/{m}/{arm}"
        for s in ("positive", "negative")
        for m in ("out", "in", "sham_out", "sham_in", "quiet")
        for arm in ("loaded", "vacant")
    }
    assert data["cases"].keys() == expected
    matched, holding, replay = {}, {}, {}
    contrast = {}
    price_pairs = {}
    for key, row in data["cases"].items():
        side, mode, arm = key.split("/")
        active = arm == "loaded"
        sign = (1 if side == "positive" else -1) * F(1, 3)
        original = "advanced/0" if side == "positive" else "common/5"
        prefix = (
            [ring[0], ring[1], a] if side == "positive" else [ring[5], ring[4], b, a]
        )
        source = prefix[0]
        prior = old["cases"][original]
        assert [e["books"] for e in row["events"][: len(prefix) - 1]] == [
            c["entries"] for c in prior["cuts"][: len(prefix) - 1]
        ]
        entries, samples = [], {}
        traffic, credits = Counter(), Counter()
        sites = set(int(u) for u in row["panels"]["opening"]["prices"])
        assert set(ring + rim + lead + [x]) <= sites
        received = Counter()
        stocks = None
        for j in range(len(row["events"]) + 1):
            if j:
                ev = row["events"][j - 1]
                paid = tickets(ev["books"], roster)
                assert len(paid) <= 1 and all(n == 1 for n in paid.values())
                holdings_before = stocks.copy()
                stocks.update(ev["grants"])
                for u, v in paid:
                    assert stocks[u] >= 2
                    # The payer is the sole ready station outside held A.
                    if (
                        row["panels"]["field"]["at"]
                        < j
                        <= row["panels"]["cleared"]["at"]
                    ):
                        assert [
                            t for t in sorted(sites) if stocks[t] > 1 and t != a
                        ] == [u]
                    stocks[u] -= 1
                    stocks[v] += 1
                    credits[v] += 1
                if j > row["panels"]["cleared"]["at"] and not active:
                    assert all(v <= 1 for v in holdings_before.values())
                traffic.update(paid)
                entries.append(list(paid))
            for stage, record in row["panels"].items():
                if record["at"] != j:
                    continue
                reading = CAL["PRICES"](record["prices"], roster, traffic, credits)
                assert reading.keys() == sites
                n = {u: pair[0] for u, pair in reading.items()}
                if stage == "opening":
                    assert j == 0
                    stocks = Counter(n)
                    assert all(
                        stocks[u] == int(active or u != a) for u in ring
                    ) and all(stocks[u] == 0 for u in rim)
                else:
                    assert stocks == n
                samples[stage] = reading
                if stage == "free1":
                    received = credits.copy()

        def between(one, two):
            return entries[row["panels"][one]["at"] : row["panels"][two]["at"]]

        def edges(nodes):
            return [[(u, v)] for u, v in zip(nodes, nodes[1:])]

        assert between("opening", "loaded") == edges(prefix)
        assert between("loaded", "primed") == (
            edges([b, ring[4], ring[5], ring[0], rim[0]]) if prime else []
        )
        assert [e["grants"] for e in row["events"][: len(prefix) - 1]] == [[source]] + [
            []
        ] * (len(prefix) - 2)
        start, end = (row["panels"][cut]["at"] for cut in ("loaded", "primed"))
        assert [e["grants"] for e in row["events"][start:end]] == (
            [[b], [], [], []] if prime else []
        )
        fieldleg = row["panels"]["field"]["at"] - 1
        assert row["events"][fieldleg]["grants"] == (
            [y, y] if mode == "out" else [x, x] if mode == "in" else [x, y]
        )
        assert between("primed", "field") == (
            [[(y, x)]] if mode == "out" else [[(x, y)]] if mode == "in" else [[]]
        )
        polarity = 1 if mode == "in" else -1 if mode == "out" else 0
        h = [
            {u: door for u, (_, door) in samples[cut].items()}
            for cut in ("primed", "field")
        ]
        assert [
            face_value(f, h[1], roster) - face_value(f, h[0], roster)
            for f in data["faces"]
        ] == [-polarity, polarity]

        pilot = between("field", "cleared")
        # Path reconstructed from each bilateral ticket, including the quiet
        # contact that sends the pilot back along the actual Y-X-Y route.
        assert all(len(p) == 1 for p in pilot)
        path = [pilot[0][0][0]] + [p[0][1] for p in pilot]
        assert pilot == edges(path)
        visits = mode in ("out", "sham_out", "quiet")
        assert path[0] == y and path.count(b) == int(visits)
        assert path[-1] == (lead[-1] if prime else rim[0])
        if prime:
            proper = [y, b, y, *lead] if visits else [y, x, lead[-1]]
            assert path == ([y, x] + proper if mode == "quiet" else proper)
        elif visits:
            proper = [y, b, ring[4], ring[5], ring[0], rim[0]]
            assert path == ([y, x] + proper if mode == "quiet" else proper)
        else:
            assert path[:3] == [y, x, lead[-1]] and not set(ring) & set(path)
        assert [e["grants"] for e in row["events"][fieldleg + 1 :]] == [[y]] + [[]] * (
            len(row["events"]) - fieldleg - 2
        )
        site_after = (a if visits else y) if prime else (y if visits else ring[4])
        assert roster[str(b)][0][samples["cleared"][b][1]] == site_after
        assert between("cleared", "free2") == (
            edges([a, b, site_after]) if active else [[], []]
        )
        assert received[b] == int(side == "negative") + int(visits) + int(active)
        # Absolute paid holdings of every station coincide across all 5 settings
        # at the resumed passage, with only A holding the surplus.
        pre = {u: n for u, (n, h) in samples["cleared"].items()}
        assert holding.setdefault(arm, pre) == pre
        assert [u for u in pre if pre[u] > 1] == ([a] if active else [])
        assert matched.setdefault((mode, arm), samples["loaded"]) == samples["loaded"]
        for stage in ("primed", "field", "cleared", "free1", "free2"):
            assert (
                matched.setdefault((mode, arm, stage), samples[stage]) == samples[stage]
            )

        if active:
            # Price each physical door independently of the historical
            # opening, source label, local receipt number or task weighting.
            pair = []
            for cut in ("cleared", "free1"):
                tasks = row["panels"][cut]["prices"][str(b)]
                by_door = {k: funds for funds, k, *_ in tasks[:3]}
                pair.append(tuple(by_door[k] for k in range(3)))
            before, after = pair
            assert samples["cleared"][b][0] == 1 and samples["free1"][b][0] == 2
            assert tuple(v - w for v, w in zip(before, after, strict=True)) == (1, 1, 1)
            assert price_pairs.setdefault(mode, pair) == pair
            raw = [
                inventory(samples[cut], samples["opening"])
                for cut in ("loaded", "cleared", "free1")
            ]
            assert raw[0] == {a: F(1, 3), b: sign - F(1, 3)}
            pilot_offset = F(2, 3) if prime and visits else 0
            assert raw[1] == {a: F(1, 3), b: sign - F(1, 3) + pilot_offset}
            assert raw[2] == {a: F(2, 3), b: sign - F(2, 3) + pilot_offset}
            assert raw[2][b] - raw[1][b] == -F(1, 3)
            contrast[side, mode] = int(site_after == a)
        replay[side, mode, arm] = samples
    for arm in ("loaded", "vacant"):
        for side in ("positive", "negative"):
            for mode in ("in", "out"):
                for cut in ("field", "cleared", "free1", "free2"):
                    assert (
                        replay[side, mode, arm][cut]
                        == replay[side, "sham_" + mode, arm][cut]
                    )
    for side in ("positive", "negative"):
        for mode in ("out", "in", "quiet", "sham_out", "sham_in"):
            loaded, vacant = (replay[side, mode, arm] for arm in ("loaded", "vacant"))
            for cut in ("loaded", "primed", "field", "cleared"):
                assert all(
                    loaded[cut][u] == (n + int(u == a), h)
                    for u, (n, h) in vacant[cut].items()
                )
            pilot = inventory(vacant["cleared"], vacant["loaded"])
            assert pilot == inventory(loaded["cleared"], loaded["loaded"])
    assert [
        contrast[s, "out"] - contrast[s, "in"] for s in ("positive", "negative")
    ] == ([1, 1] if prime else [0, 0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for prime, name in ((True, "books.json.gz"), (False, "carriage.json.gz")):
        audit(CAL["load"](HERE / name), prime)
    print(
        "40 runs: A→B carries −1/3 in both opposite regional preparations. All post-load task prices match between histories."
    )
    print(
        "At equal-offset doors, opposite raw regional signs persist. Both move from the same next ring neighbour to the same exterior."
    )
    print(
        "With one priming pulse, reversal returns both to A. The returning pilot adds +2/3 to the regional baseline before A pays."
    )
