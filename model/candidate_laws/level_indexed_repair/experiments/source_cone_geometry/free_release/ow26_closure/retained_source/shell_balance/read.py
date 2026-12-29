"""Read shell balances, then decode the source using only the 21 sealed outside books."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCATE = run_path(str(HERE / "locate.py"))
CROSS = run_path(str(HERE / "crossing.py"))
load = CROSS["load"]


def flow(words, roster, group, other, *, outside):
    result = Counter()
    for home in group:
        row = roster[str(home)]
        for w in bytes.fromhex(words.get(str(home), "")):
            port = w % 8
            assert port < 6
            receipt = port >= 3
            peer = row["incoming" if receipt else "doors"][port % 3]
            if peer in other:
                direction = "out" if receipt == outside else "in"
                payer, recipient = (peer, home) if receipt else (home, peer)
                result[direction, payer, recipient, w >> 3] += 1
    return result


def counts(tickets):
    return tuple(
        sum(n for (d, *_), n in tickets.items() if d == direction)
        for direction in ("out", "in")
    )


def check_sweeps(data):
    groups = data["layers"]
    roster = data["rosters"]
    rows = data["cases"]
    assert len(rows) == 9 and data["rounds"] == 5 and data["homes"] == groups[1]
    r = set(groups[0])
    for i in range(1, 6):
        r.update(groups[i])
        fringe = set(groups[i + 1])
        cut = {(v, u) for v in r for u in roster[str(v)]["doors"] if u not in r}
        assert cut and {u for _, u in cut} == fringe
        assert len(cut) == (6, 12, 15, 21, 27)[i - 1]
        for arm, row in rows.items():
            n = 3 if arm == "paid" else 0 if arm == "blank" else len(arm)

            def read_cut(words):
                seen = flow(words, roster, fringe, r, outside=True)
                assert seen == flow(words, roster, r, fringe, outside=False)
                out, inward = counts(seen)
                return out - inward

            assert read_cut(row["first"]) == n and read_cut(row["second"]) == 3
            sweep = list(
                accumulate(read_cut(row["exterior"][str(k)]) for k in range(1, 6))
            )
            assert sweep == [0, 0, n - 3, n - 3, n - 3]
            assert row["collected"] == [0, 0]
            for stage, prices in row["prices"].items():
                amount = []
                for h, (cost, books) in zip(data["homes"], prices, strict=True):
                    (outword,) = bytes.fromhex(books[str(h)])
                    assert cost in (1, 2) and outword % 8 < 3
                    peer = roster[str(h)]["doors"][outword % 8]
                    (receipt,) = bytes.fromhex(books[str(peer)])
                    assert len(books) == 2 and 3 <= receipt % 8 < 6
                    assert (
                        roster[str(peer)]["incoming"][receipt % 8 - 3] == h
                        and receipt >> 3 == outword >> 3
                    )
                    amount.append(2 - cost)
                assert sum(amount) == (n if stage == "start" else 3)
    print(
        "5 complete cuts: every source subset recovered after exterior sweep 3; no net contrast on sweep 4 alone."
    )


def check_single_contact(data):
    profile = load("profile.json.gz")
    hits = Counter()
    for name, shots in profile["training"].items():
        for i, shot in enumerate(shots):
            trail = {int(h): list(bytes.fromhex(raw)) for h, raw in shot.items()}
            home = int(name)
            while trail.get(home):
                w = trail[home].pop(0)
                assert w % 8 < 3
                peer = profile["rosters"][str(home)]["doors"][w % 8]
                if peer not in trail:
                    assert peer // 2 % 257 == 139
                    break
                rc = trail[peer].pop(0)
                assert (
                    3 <= rc % 8 < 6
                    and profile["rosters"][str(peer)]["incoming"][rc % 8 - 3] == home
                )
                assert rc >> 3 == w >> 3
                home = peer
            assert not any(trail.values())
            touched = tuple(j for j, v in enumerate(data["homes"]) if str(v) in shot)
            if i + 1 < len(shots):
                assert not touched
            else:
                hits[touched] += 1
    assert hits == {(1, 2): 9, (0, 1, 2): 12} and profile["probes"] == {}
    print(
        "Single-contact proposal: 9 outer callers reach two candidate homes, 12 reach three; none gives a selective clearing."
    )


def check_address(data):
    pred = load("forecast.json.gz")
    other = load("crossing-forecast.json.gz")
    observed = load("address.json.gz")
    second = load("crossing.json.gz")
    seals = load("sealed.json.gz")
    fringe, inside = data["layers"][-1], set(sum(data["layers"][:-1], []))
    roster = data["rosters"]
    enroll = {u: CROSS["station"](pred, int(u)) for u in pred["calibration"]}
    collectors = set(pred["collectors"])
    assert all(h // 2 % 257 == 139 for h in collectors)
    for u, codes in pred["codes"].items():
        for arm, trace in codes.items():
            filled = {h for i, h in enumerate(data["homes"]) if str(i) in arm}
            assert trace == LOCATE["forecast"](
                int(u),
                filled,
                inside,
                lambda h: enroll[str(h)],
                collectors.__contains__,
                len(trace),
            )
    assert CROSS["predict"]() == other
    origin, k = pred["selected"][0]
    alt, n = other["selected"][0]
    candidates = pred["codes"][str(origin)]
    chosen, tied = LOCATE["signatures"](pred["codes"], sorted(candidates))
    assert chosen == pred["selected"] and tied == [("01", "02")] and k == 23 and n == 18
    expected = {}
    thresholds = (9, 12, 18, 23)
    for arm, ticks in candidates.items():
        prefix = list(accumulate(ticks))
        expected[arm] = tuple(prefix[j - 1] for j in thresholds) + (
            other["forecasts"][arm][-1],
        )
    assert len(set(expected.values())) == len(candidates) == 8
    # Each constituent was separately assayed. The reporter is sensitive to a
    # joint presence at A and C, while changing B leaves this reading fixed.
    for arm, code in expected.items():
        assert code[-1] == 3 + 2 * int("0" in arm and "2" in arm)
    values = {arm: code[-1] for arm, code in expected.items()}
    assert values["02"] - values["0"] - values["2"] + values["blank"] == 2
    for label, panels in seals["arms"].items():
        arm = "012" if label == "paid" else label
        rows = {}
        for key, book in panels.items():
            before = {}
            for u in fringe:
                tape = bytes.fromhex(book["words"][str(u)])
                at = next(i for i, w in enumerate(tape) if (w >> 3) & 16)
                for w in tape[at:]:
                    assert w >> 3 & 16 and 3 <= w % 8 < 6
                    payer = roster[str(u)]["incoming"][w % 8 - 3]
                    debits = bytes.fromhex(book["markers"][str(payer)])
                    assert any(
                        b >> 3 == w >> 3
                        and seals["marker_ports"][str(payer)][b % 8] == u
                        for b in debits
                    )
                before[str(u)] = tape[:at].hex()
            rows[key] = counts(flow(before, roster, fringe, inside, outside=True))

        def net_at(j):
            out, pay = rows[f"{origin}/{j}"]
            return pay - out

        assert net_at(0) == 0
        signed = tuple(net_at(j) for j in thresholds)
        gross = rows[f"{alt}/{n}"][1] - rows[f"{alt}/{n - 1}"][1]
        decoded = [name for name, code in expected.items() if code == signed + (gross,)]
        assert decoded == [arm]
        for shots, forecast, outward_only in (
            (observed[label][0], candidates[arm][:k], False),
            (second[label][0], other["forecasts"][arm], True),
        ):
            pairs = [
                counts(flow(w, roster, fringe, inside, outside=True))
                for w in shots["pulses"]
            ]
            assert [p if outward_only else p - q for q, p in pairs] == forecast
            assert shots["collected"] == 0
        print(
            f"{label:5} -> {decoded[0]:5} from net counts {signed} and {gross} inward crossings."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for path, digest in (
        ("PLAN.md", "f3064352a0db3696548f81becc8990061f19678d28499ec1f969953ac9627f30"),
        (
            "PROFILE_PLAN.md",
            "848cdb093274985f3cfe60dc4d754d1c40614663cd690e842917655d0a24ac5a",
        ),
        (
            "ADDRESS_PLAN.md",
            "3e007d78c325c231c094f94c41b0b3fccb3546fa33c70748769f86d50f79fff5",
        ),
    ):
        assert sha256((HERE / path).read_bytes()).hexdigest() == digest
    panel = load("books.json.gz")
    check_sweeps(panel)
    check_single_contact(panel)
    check_address(panel)
