"""Read target, one-unit forwarder, two shutter controls and both paid quadratures."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
OLD = PI / "joint/recurring_charge"
base = runpy.run_path(str(OLD / "read.py"))
read_books, meter, assay, signed = (
    base[k] for k in ("read_books", "meter", "assay", "signed")
)
moment = runpy.run_path(str(PI / "photon/resonance/read.py"))["moment"]
U, S, T, P, N, R, D, W, M = (
    32676887,
    32676884,
    32676880,
    32676882,
    32674317,
    32676893,
    32676894,
    32676868,
    32674307,
)
CUTS = tuple(
    map(
        F,
        (
            ".001",
            ".05",
            ".065",
            ".99",
            "1.01",
            "1.99",
            "2.01",
            "2.20",
            "2.21",
            "2.26",
            "2.27",
            "3.999",
            "4.001",
        ),
    )
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def target(prefix, roster, q, offsets):
    side = assay(prefix["cut"]["doors"], roster, offsets)
    stock = {}
    for raw, work in prefix["cut"]["work"].items():
        z = int(raw)
        _, paid = read_books(work["words"], roster)
        assert (
            all(u == z for u, _, _ in paid) and sum(paid.values()) == work["free"] + 1
        )
        stock[z] = 2 + work["free"] - work["cost"]
    return {
        v: signed(h + q.get(v, 0) * stock.get(v, 0)) for v, h in side.items()
    }, stock


def checked_report(words, roster, predicted):
    local, paid = read_books(words, roster)
    assert Counter({(z, v): 1 for z in (R, M) for v in roster[str(z)][0]}) == Counter(
        (u, v) for (u, v, tag), n in paid.items() for _ in range(n)
    )
    order = [u for kind, u, _ in local[W] if kind == "in"]
    assert order == ([R, M] if predicted else [M, R])
    return order[0] == R


def score(row, roster, q, offsets, stock, x, mode, sig, ref):
    assert stock[P] == 1
    local, paid = read_books(row["prime"], roster)
    assert paid == {(P, U, 2): 1, (P, N, 2): 1} and local[P] == [
        ("out", U, 2),
        ("out", N, 2),
    ]
    # Reconstruct exact science holdings, including the separately posted two
    # probe grants before this prime, and the three later reference grants.
    bank = Counter(stock)
    bank[P] += 2
    bank[D] += 61
    bank[P] -= 2
    bank.update((N, U))
    door = {U: (S, T, P)[1 - x], P: R, D: roster[str(D)][0][0]}
    tags = {U: 3, P: 2, D: 0}
    clocks = []
    receiver = []
    aperture = None
    duration = {"late": 20, "matched17": 17}.get(mode, 14)
    assert len(row["slots"]) == duration
    for tick, slot in enumerate(row["slots"], 1):
        anticipated = []
        expected = Counter()

        def issue(u):
            if bank[u] < 2:
                return 8
            v = door[u]
            peers = roster[str(u)][0]
            door[u] = peers[(peers.index(v) + 1) % 3]
            bank[u] -= 1
            bank[v] += 1
            expected[u, v, tags[u]] += 1
            if v in tags:
                tags[v] |= tags[u]
            return 0

        if tick in (1, 4, 7) and mode != "blocked":
            anticipated.append([U, issue(U)])
            if (U, P, 3) in expected:
                panel = row["aperture"]
                assert panel["tick"] == tick and aperture is None
                sides = assay(panel["doors"], roster, offsets)
                aperture = {
                    z: signed(sides[z] + q.get(z, 0) * bank[z]) for z in offsets
                }
                work = panel["price"]
                local, paid = read_books(work["words"], roster)
                assert (
                    sum(paid.values()) == work["free"] + 1
                    and 2 + work["free"] - work["cost"] == bank[U]
                )
                assert (
                    local[U][0] == ("out", S, 3)
                    and sides[U] == offsets[U][roster[str(U)][0].index(S)]
                )
                if stock[U] == 3 + x:
                    assert bank[U] == 2
        delivered = False
        if sig and tick in (1, 4, 7) and (not mode.startswith("matched") or tick == 7):
            result = issue(P)
            anticipated.append([P, result])
            delivered = result == 0
        if tick == duration and ref:
            bank[P] += 3
            for _ in range(3):
                assert issue(P) == 0
            delivered = True
        if not delivered:
            for _ in range(3):
                assert issue(D) == 0
        local, paid = read_books(slot["words"], roster)
        assert paid == expected and slot["attempts"] == anticipated
        (receipt,) = local[R]
        assert receipt[:2] == ("in", P if delivered else D)
        if delivered:
            clocks.append(tick)
        receiver.append(slot["words"][str(R)])
    assert "".join(receiver) == row["receiver"]
    signal_credit = 7 if mode.startswith("matched") else (7, 4, 1)[1 - x]
    assert clocks == ([signal_credit] if sig and mode != "blocked" else []) + (
        [duration] if ref else []
    )
    center, err = F(len(clocks)), F(0)
    if len(clocks) == 2:
        re, _, rad = moment(4, clocks[1] - clocks[0])
        center += 2 * re
        err = 2 * rad
    brackets = []
    for bits, value, error in zip(
        row["reports"], (center, F(len(clocks))), (err, 0), strict=True
    ):
        affirmative = []
        for cut, observation in zip(CUTS, bits, strict=True):
            assert abs(value - cut) > error
            affirmative.append(checked_report(observation, roster, value > cut))
        brackets.append(
            (
                max([0] + [t for t, on in zip(CUTS, affirmative) if on]),
                min(t for t, on in zip(CUTS, affirmative) if not on),
            )
        )
    assert (row["aperture"] is None) == (mode == "blocked")
    return brackets, aperture


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    prefix = load(HERE.parent / "books.json.gz")
    old = load(OLD / "books.json.gz")
    assert len(data) == 168

    def arm(pr, src, x, mode, sig, ref):
        return data[f"{pr}/{src}/{x}/{mode}/{sig}{ref}"]

    rows = {}
    profiles = {}
    for pr in (0, 1):
        (roster,) = [
            p["roster"] for p in old["panels"] if p["priority"] == pr and not p["gap"]
        ]
        q, off = meter(roster, old["support"], old["reporters"])
        zero, _ = target(prefix[f"{pr}/live/0"], roster, q, off)
        for x in (-1, 0, 1):
            for src in ("live", "local", "turn"):
                inv, stock = target(prefix[f"{pr}/{src}/{x}"], roster, q, off)
                assert {
                    v: signed(inv[v] - zero[v]) for v in inv if inv[v] != zero[v]
                } == ({U: x} if x else {})
                assert stock[U] == (3 if src == "turn" else 3 + x)
                for mode in (
                    ("normal", "late", "matched", "matched17", "blocked")
                    if src == "live"
                    else ("normal",)
                ):
                    powers = {}
                    for sig in (0, 1):
                        for ref in (0, 1):
                            c = arm(pr, src, x, mode, sig, ref)
                            brackets, aperture = score(
                                c, roster, q, off, stock, x, mode, sig, ref
                            )
                            powers[sig, ref] = brackets[0]
                            if aperture is not None and src == "live":
                                assert (
                                    profiles.setdefault((pr, x), aperture) == aperture
                                )
                            if src == "local":
                                assert c == arm(pr, "live", x, mode, sig, ref)
                            if src == "turn":
                                assert (
                                    c["receiver"]
                                    == arm(pr, "live", x, mode, sig, ref)["receiver"]
                                )
                            if mode.startswith("matched"):
                                assert (
                                    c["receiver"]
                                    == arm(pr, src, 0, mode, sig, ref)["receiver"]
                                )

                    def lo(a, b):
                        return powers[a, b][0]

                    def hi(a, b):
                        return powers[a, b][1]

                    rows[pr, src, x, mode] = (
                        lo(1, 1) - hi(1, 0) - hi(0, 1) + lo(0, 0),
                        hi(1, 1) - lo(1, 0) - lo(0, 1) + hi(0, 0),
                    )
        assert (
            rows[pr, "live", -1, "normal"][0] > 1
            and rows[pr, "live", 1, "normal"][1] < -1
        )
        assert (
            rows[pr, "live", -1, "late"][1] < -1 and rows[pr, "live", 1, "late"][0] > 1
        )
        for x in (-1, 1):
            live, unit = profiles[pr, x], profiles[pr, 0]
            assert {
                z: signed(live[z] - unit[z]) for z in live if live[z] != unit[z]
            } == {S if x == 1 else T: x}
        for mode in ("matched", "matched17"):
            assert len({rows[pr, "live", x, mode] for x in (-1, 0, 1)}) == 1
    re, _, rad = moment(4, 3)
    assert abs(re) + rad < F(".118")
    widths = []
    for mode in ("matched", "matched17"):
        low, high = rows[0, "live", 0, mode]
        widths.append(high - low)
    assert widths == [F(".056"), F(".051")]
    # Singular-value bound for the two unit reference directions in one complex mode.
    bound = sum(w * w for w in widths) / (4 * F(".989") * (1 - F(".118")))
    assert bound < F(".041") ** 2
    print(
        "168 shutters, 4368 paid reports on the two priorities. Target signs were measured at the same second receipt."
    )
    print(
        "Normal sign order reverses at delayed reference. Matching the actual signal credit removes the contrast at both quadratures."
    )
    print(
        "Conditional magnitude of the matched signal difference is below 0.041 in the calibrated single-input amplitude unit."
    )
    print(
        "At the actual U→P contact, U is already locally identical in the live arms and the full signed differences are back at S/T."
    )


if __name__ == "__main__":
    main()
