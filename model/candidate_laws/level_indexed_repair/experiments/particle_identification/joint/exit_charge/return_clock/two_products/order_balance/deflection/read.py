"""Reconstruct both paid outlet readings and the mass-shell constraints."""

from collections import Counter
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
SPEED = run_path(str(HERE.parent / "speeds.py"))
load, decode, prices = OLD["BASE"]["load"], OLD["decode"], OLD["PRICES"]


def compare():
    data = load(HERE / "books.json.gz")
    orig = load(HERE.parent / "books.json.gz")
    ring, rim = orig["ring"], orig["rim"]
    local_words = OLD["PAIR"]["local_words"]
    for group, previous in zip(data, orig["groups"], strict=True):
        roster = group["roster"]
        seen = {}
        assert set(group["rows"]) == {
            f"{i}/{o}/{s}/{n}"
            for i in (3, 4)
            for o in ("first", "second")
            for s in ("early", "late", "quiet", "preset")
            for n in (0, 1)
        }
        for key, row in group["rows"].items():
            ix, order, mode, source = key.split("/")
            i, on = int(ix), int(source)
            a, d = ring[i], rim[i]
            left, right, back = roster[str(d)][0]
            assert back == a
            stage = int(order == "second")
            program = "AB" if (i == 3) == (order == "first") else "BA"
            original = previous["cases"][program]
            assert row["previous"] == (local_words(original[0]) if stage else {})
            native = local_words(original[stage])
            ref = rim[1 if stage else 2]
            picked = right if mode in ("early", "preset") else left
            traffic, credits = Counter(), Counter()

            def observe(raw):
                f, c = decode(raw, roster)
                traffic.update(f)
                credits.update(c)
                return f

            observe(row["previous"])
            prep = observe(row["prep"])
            assert prep == (Counter({(d, left): 1}) if mode == "early" else Counter())
            ready = prices(row["admission"], roster, traffic, credits)
            assert ready[d] == (1, roster[str(d)][0].index(picked))
            assert ready[left][0] == int(mode in ("early", "preset"))
            assert ready[right][0] == ready[ref][0] == 0
            f = observe(row["flight"])
            expected = (
                decode(native, roster)[0] + Counter({(d, picked): 1})
                if on
                else Counter()
            )
            assert f == expected
            if on:
                assert all(
                    row["flight"][u] == word
                    for u, word in native.items()
                    if int(u) != d
                )
                assert (
                    row["flight"][str(d)]
                    == native[str(d)] + f"{roster[str(d)][0].index(picked):02x}"
                )
            after = prices(row["outcome"], roster, traffic, credits)
            assert {
                u: after[u][0] - n for u, (n, _) in ready.items() if after[u][0] != n
            } == ({picked: 1, ref: 1} if on else {})
            assert after[d] == (1, (ready[d][1] + on) % 3)
            before_after = OLD["BASE"]["terminal_savings"](
                row["admission"], row["outcome"], [ref, left, right]
            )
            assert before_after == [
                (int(on and u in (ref, picked)),) * 3 for u in (ref, left, right)
            ]
            last = observe(row["late"])
            assert last == (
                Counter({(d, right if on else left): 1})
                if mode == "late"
                else Counter()
            )
            if on and mode in ("early", "late"):
                assert (traffic[d, left], traffic[d, right]) == (1, 1)
            # Compare the complete local notebooks of direct catcher and both
            # outside monitors across the two possible reference partners.
            signature = tuple(
                tuple(
                    row[ph].get(str(u), "")
                    for ph in ("previous", "prep", "flight", "late")
                )
                for u in (d, left, right)
            )
            # Enroll locally at the direct catcher's receipt from its emitter.
            # It can identify its next outward issue without stage labels.
            local = bytes.fromhex("".join(signature[0]))
            emitter = 3 + roster[str(d)][1].index(a)
            assert local.count(emitter) == on
            if on:
                after_arrival = local[local.index(emitter) + 1 :]
                assert (
                    roster[str(d)][0][next(w for w in after_arrival if w < 3)] == picked
                )
            measured = tuple((ready[u], after[u]) for u in (d, left, right))
            assert seen.setdefault((i, mode, on), (signature, measured)) == (
                signature,
                measured,
            )
        print(
            "Both direct catchers: early and preset point right, late and quiet point left; no current grant gives no new paired hit. Each hit saves one on all its three local tasks."
        )


def bound():
    k = F(3, 2)
    assert k + 1 - 1 / k == F(11, 6)

    # Let u=R/L. The lightest candidate has nonnegative rest energy iff
    # u≥(k²−1)/2; squared reference momentum ratio decreases from that point.
    def rho2(k, u):
        return k * (k + 2 * u) / (1 + 2 * u)

    for ratio in (k, F(2), F(15)):
        u0 = (ratio**2 - 1) / 2
        assert rho2(ratio, u0) == ratio + 1 - 1 / ratio
        for u in (u0, u0 + 1, 10 * u0):
            r = rho2(ratio, u)
            assert (ratio**2 - r) / (2 * (r - ratio)) == u
            assert ratio < r <= ratio + 1 - 1 / ratio
    e, m, t = map(F, ("0.51099895069", "105.6583755", "1776.93"))
    lo, hi = SPEED["scales"](e, m, t)
    rho = rho2(hi / lo, 1 / lo)
    # Midpoint of two magnitudes minimizes absolute error. The geometric
    # mean minimizes max |p-q|/(p+q) when one decoder returns the same q.
    assert F("4.09") ** 2 < rho < F("4.10") ** 2
    beta = F(338, 1000)
    assert ((1 + beta) / (1 - beta)) ** 4 < rho
    print("Nominal p_high/p_low bounds:", sqrt(float(k)), sqrt(F(11, 6)))
    print(
        "Terrestrial hypothesis p_high/p_low:",
        sqrt(rho),
        "same-reading minimum residual fraction:",
        (float(rho) ** 0.25 - 1) / (float(rho) ** 0.25 + 1),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
    bound()
