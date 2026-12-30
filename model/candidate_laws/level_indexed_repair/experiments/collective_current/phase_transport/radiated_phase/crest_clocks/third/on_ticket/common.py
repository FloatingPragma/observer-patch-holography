"""Read the same contact as a timing transfer, a work payment and a shared record."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "read.py"))
C = run_path(str(HERE / "chronology.py"))
BUYER = run_path(str(HERE.parent / "buyer/read.py"))
WORK = run_path(
    str(
        HERE.parents[5]
        / "source_cone_geometry/free_release/natural_probe/source_memory/endpoints/held_motion/live_ruler/read.py"
    )
)
F, R, P, B = 62737, 62742, 63112, 62832
SITES = (64157, 62751, F, R)
load = T["load"]


def strip(books):
    return {u: bytes(w % 8 for w in bytes.fromhex(z)).hex() for u, z in books.items()}


def decode(row, books):
    return {
        int(u): T["decode"](row["chart"], int(u), bytes.fromhex(z))
        for u, z in books.items()
    }


def directions(ev):
    return {u: [d for d, i in z] for u, z in ev.items()}


def anchors(ev, delta):
    # All times in eighths of F's period. Fix each identified two-way
    # transmission duration, leave all untagged exchanges free.
    out = {}
    for i in range(2):
        for a, b, mask in [(F, R, 1 << i), (R, F, 4 << i)]:

            def event(u, v):
                return next(
                    (n for n, (d, ink) in enumerate(ev[u]) if d == v and ink & mask),
                    None,
                )

            j, k = event(a, b), event(b, -a)
            assert (j is None) == (k is None)
            if j is not None:
                if a == F:
                    n = sum(d == -F for d, z in ev[R][: k + 1])
                    t = 8 * n + 4 - delta
                else:
                    n = sum(d == -F for d, z in ev[R][:j])
                    t = 8 * n + 5
                for e, value in [((a, j), t), ((b, k), t + delta)]:
                    assert out.setdefault(e, value) == value
    return out


def sharp_bound(ev, marks, short_prompt):
    """Check the forced bracketing and the anchor phases of the open triangle proof."""
    f, r = directions(ev)[F], directions(ev)[R]

    def tagged(u, peer, bit):
        return next(j for j, (d, z) in enumerate(ev[u]) if d == peer and z & bit)

    # With both durations 1/8 the only marked phases are 3,4,5,6 eighths.
    # A strictly increasing regrading within each F period preserves the order
    # for all positive outward x, return y with x+y<1. See the proof.
    phases = {(F, R): 3, (R, -F): 4, (R, F): 5, (F, -R): 6}
    for (u, j), v in marks.items():
        assert v % 8 == phases[u, ev[u][j][0]]
    if short_prompt:
        ft = [j for j, d in enumerate(f) if d == -P]
        rt = [j for j, d in enumerate(r) if d == -F]
        for bit, n in ((1, 8), (2, 10)):
            assert ft[n - 1] < tagged(F, R, bit)
            assert rt[n - 1] == tagged(R, -F, bit)
        assert rt[8] < tagged(R, F, 4)
        assert tagged(F, -R, 4) < ft[9]


def blind(row, wait):
    """Determine the writers from the books without a launch time or source gap."""
    ev = decode(row, row["books"])
    words = directions(ev)
    f, r = words[F], words[R]
    for u in (F, R):
        for v in row["chart"][str(u)][1]:
            for sign in (1, -1):
                assert [ink for d, ink in ev[u] if d == sign * v] == [
                    ink for d, ink in ev[v] if d == -sign * u
                ]
    intakes = []
    pilot = 0
    payer = []
    for j, d in enumerate(f):
        if d < 0:
            pilot += int(d == -P)
            payer.append(-d)
            if pilot >= 8 and len(set(payer)) == 3:
                intakes.append((j, pilot))
        else:
            payer = []
    replies = []
    writers = []
    count = {"prompt": 1, "period": 2, "third": 3, "fourth": 4}[wait]
    for i in range(2):
        req, ack = 1 << i, 4 << i
        readings = [
            next((j for j, (d, z) in enumerate(ev[u]) if d == v and z & mask), None)
            for u, v, mask in ((F, R, req), (R, -F, req), (R, F, ack), (F, -R, ack))
        ]
        if i >= len(intakes):
            assert readings == [None] * 4
            continue
        trigger, tick = intakes[i]
        paid, received, issued, back = readings
        assert paid == f.index(R, trigger + 1)
        assert received == T["reflector_receipt"](f, paid, r)
        gate = received
        if wait != "prompt":
            for _ in range(count):
                gate = r.index(-62741, gate + 1)
        assert issued == r.index(F, gate + 1)
        writers.extend([(F, req, trigger + 1), (R, ack, gate + 1)])
        k = f[: paid + 1].count(R)
        assert k == tick and r[: received + 1].count(-F) == k
        assert r[: issued + 1].count(F) == f[: back + 1].count(-R) == k + count
        replies.append((k, k + count, f[: back + 1].count(-P)))
    assert sorted(writers) == sorted(map(tuple, row["authored"]))
    return replies


def transfer():
    records = load(HERE / "transfer.json.gz")
    tally = Counter()
    assert len(records) == 216
    for rad in (48, 56, 60):
        for rev in (0, 1):
            for gap in (2, 4, 6):
                for arm in ("three", "first_two", "blank"):
                    controls = []
                    for wait in ("prompt", "period", "third", "fourth"):
                        row = records[f"{rad}/{rev}/{gap}/{arm}/{wait}"]
                        responses = blind(row, wait)
                        controls.append((row["early"], strip(row["books"])))
                        expected = [] if arm == "blank" else [8]
                        if arm == "three" and (rad, gap) != (48, 6):
                            expected.append(8 + gap)
                        assert [z[0] for z in responses] == expected
                        tally[wait] += len(responses)
                    assert all(c == controls[0] for c in controls)
    assert list(tally.values()) == [52] * 4
    print(
        "216 blinded histories, 208 returns. Missing final crest at radius 48, gap 6 on both windows."
    )


def check():
    cases = load(HERE / "survey.json.gz")
    assert len(cases) == 36
    BUYER["check"]()
    prices = load(HERE.parent / "buyer/books.json.gz")
    costs = {}
    order = set()
    panel = {F: P, R: F}
    for rev in (0, 1):
        for gap in (2, 4):
            for arm in ("three", "first_two", "blank"):
                base = f"{rev}/{gap}/{arm}/"
                plain = cases[base + "plain"]
                untouched = plain["cuts"]["zero"]
                assert not plain["authored"] and strip(untouched) == untouched
                price = prices[f"52/{gap}/{rev}/{arm}"]
                assert price["early"] == plain["early"]
                for u, raw in price["before"].items():
                    assert plain["chart"][u] == price["chart"][u]
                    assert plain["books"][u].startswith(
                        raw + price["branches"]["free"]["contacts"][u]
                    )
                shared = {}
                for wait in ("prompt", "period"):
                    row = cases[base + wait]
                    assert (
                        row["early"] == plain["early"]
                        and row["chart"] == plain["chart"]
                    )
                    assert strip(row["books"]) == plain["books"]
                    assert strip(row["cuts"]["zero"]) == untouched
                    assert all(
                        book[u].startswith(x)
                        for book in row["cuts"].values()
                        for u, x in row["books"].items()
                    )
                    measured = blind(row, wait)
                    assert [v[0] for v in measured] == {
                        "three": [8, 8 + gap],
                        "first_two": [8],
                        "blank": [],
                    }[arm]
                    if arm == "three":
                        dates = [v[2] for v in measured]
                        assert dates == (
                            [9, 9 + gap]
                            if wait == "prompt"
                            else [9 if gap == 2 else 10, 10 + gap]
                        )
                    if arm != "blank":
                        ev = decode(row, row["cuts"]["zero"])
                        for t in (1, 2):
                            marks = anchors(ev, t)
                            assert len(marks) == 4 * len(measured)
                            if t == 1:
                                for e, date in marks.items():
                                    # The slower answer may use the next issue
                                    # in the same R tick. Separate both pins.
                                    if wait == "period" and date % 8 in (5, 6):
                                        date += Q(1, 2)
                                    assert shared.setdefault(e, date) == date
                                sharp_bound(
                                    ev,
                                    marks,
                                    (gap, arm, wait) == (2, "three", "prompt"),
                                )
                            assert C["precedences"](directions(ev), panel, marks)[1] > 0
                if arm != "blank":
                    assert (
                        C["precedences"](
                            directions(decode(plain, untouched)), panel, shared
                        )[1]
                        > 0
                    )
                # Both outer windows finish with source-independent
                # work geometry at a fixed dose within each window.
                chart = {int(u): c for u, c in row["chart"].items()}
                for n in (48, 96):
                    ds = WORK["table"]({"books": row["cuts"]}, SITES, chart, -1, n)
                    WORK["gram_check"](ds, SITES)
                    assert costs.setdefault((rev, n), ds) == ds
                    if n == 96:
                        assert ds[F, R] == Q(193, 288)
                words = directions(decode(plain, untouched))
                assert len(words) == 17
                cond, slack = C["precedences"](words, panel)
                assert slack > 0
                order.update(cond)
                # A single settled training copy selects the pair of pilots.
                if (rev, gap, arm) == (0, 2, "three"):
                    fits = {}
                    for f in chart[F][1]:
                        for r in chart[R][1]:
                            allowed = C["interval"](
                                C["precedences"](words, {F: f, R: r})[0]
                            )
                            if allowed:
                                fits[f, r] = allowed
                    assert fits == {(P, F): (Q(271, 272), Q(272, 271))}
                    active = directions(decode(row, row["cuts"][f"{F}/48"]))
                    assert C["interval"](C["precedences"](active, panel)[0]) is None
                # A constant issue-to-receipt time for ALL payments would make
                # the dispatch dates affine. Subtract n and check the signs.
                w = words[F]
                dates = [w[:j].count(-P) for j, d in enumerate(w) if d == R]
                n = 92 if rev == 0 else 108
                assert dates[n - 2 : n + 1] == [n - 1, n - 1, n + 1]
        for arm in ("three", "first_two", "blank"):
            x, y = [cases[f"{rev}/{g}/{arm}/plain"]["books"] for g in (2, 4)]
            for u, index in [(F, 55), (R, 54)]:
                a, b = (bytes.fromhex(row[str(u)]) for row in (x, y))
                if arm == "three":
                    assert (
                        a[: index - 1] == b[: index - 1]
                        and a[index - 1] != b[index - 1]
                    )
                else:
                    assert a == b
    assert C["interval"](order) == (Q(272, 273), Q(282, 281))
    # A positive control for a changed measured shape with the survey dose fixed.
    assert costs[0, 96] != costs[1, 96]
    apertures = load(HERE / "aperture.json.gz")
    assert set(apertures) == {
        k for k in cases if "/three/" in k and not k.endswith("/plain")
    }
    for pair in apertures.values():
        for name, expected in (
            ("pair", [Q(1, 2)] * 2),
            ("collar", [Q(19, 32), Q(77, 128)]),
        ):
            side = pair[name]
            wiring = {int(u): c for u, c in side["chart"].items()}
            assert [
                WORK["table"](side, (F, R), wiring, -1, n)[F, R] for n in (96, 384)
            ] == expected
    print(
        "One of nine clock pairs fits the whole training record. Common R period in (272/273,282/281)."
    )
    print(
        "Tagged legs of 1/8 and 1/4 both fit. Equal latency for every F to R transfer fails."
    )
    print("Squared lengths at 96 grants: pair 1/2, collar 19/32, complete 193/288.")
    print(
        "The gap bit is read at F entry 55 and R entry 54, with no change in any of the six ranges."
    )
    transfer()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
