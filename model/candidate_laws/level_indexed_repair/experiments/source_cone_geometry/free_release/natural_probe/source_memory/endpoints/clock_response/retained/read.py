"""Read the clock profile of a held vacancy and the effect of reopening the escrow."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
LAB, counts, doors = R["LAB"], R["counts"], R["DOORS"]


def check(level):
    row, chart, sites = LAB["panel"](level)
    cal = LAB["load"](HERE.parent / "columns.json.gz")[str(level)]
    model = {y: R["certificate"](chart, row["sink"], y, cal[str(y)]) for y in sites}
    before = doors(row["survey"][0], chart, row["sink"])
    for n, file in ((24, "books.json.gz"), (384, "held.json.gz")):
        tests = LAB["load"](HERE / file)[str(level)]
        assert set(tests) == {f"{p}/{q}" for p in sites[:2] for q in sites[2:4]}
        for pair, test in tests.items():
            p, q = map(int, pair.split("/"))
            full, held = (doors(s, chart, row["sink"]) for s in test["surveys"])
            uq, sq, rq, bq = model[q]
            residual = R["remainder"](rq, before, held)
            predicted = Q(n * uq[p] + residual, uq[q])
            assert predicted.denominator == 1 and predicted >= 0
            measured = len(test["triggers"])
            assert measured == predicted
            assert bytes.fromhex(test["held"][str(q)]) == bytes(
                v for _, _, v in test["triggers"]
            )
            assert [date for _, date, _ in test["triggers"]] == list(
                range(
                    row["opening"][str(q)][1] + 1,
                    row["opening"][str(q)][1] + measured + 1,
                )
            )
            gates = [gate for gate, _, _ in test["triggers"]]
            assert gates == sorted(set(gates)) and all(1 <= g <= n for g in gates)
            assert abs(Q(measured, n) - Q(uq[p], uq[q])) <= Q(bq, uq[q] * n)
            ticks, normalized = {}, {}
            for y in sites:
                u, s, r, bound = model[y]
                corrected = R["remainder"](r, held, full)
                ticks[y] = Q(measured * (u[q] - s * (q == y)) + corrected, s)
                all_pay, held_pay, refund = (
                    counts(test[k], y) for k in ("full", "held", "refund")
                )
                assert all_pay == tuple(a + b for a, b in zip(held_pay, refund))
                assert ticks[y] == sum(all_pay[3:]) - sum(held_pay[3:])
                assert abs(corrected) <= bound and measured > 0
                normalized[y] = Q(ticks[y], measured)
                assert abs(normalized[y] - (Q(u[q], s) - (q == y))) <= Q(
                    bound, s * measured
                )
                weight = Q(u[q], s) - (q == y)
                forecast = n * Q(uq[p], uq[q]) * weight
                uncertainty = Q(bound, s) + Q(bq, uq[q]) * abs(weight)
                assert abs(ticks[y] - forecast) <= uncertainty
                if n == 384 and y in sites[-2:]:
                    print(
                        "prior clock band",
                        level,
                        p,
                        q,
                        y,
                        float(forecast - uncertainty),
                        float(forecast + uncertainty),
                    )
            # Seal the storage address and the capture tally as a separate inverse test.
            # Compare only the first two donors' clocks and the final direction purchases.
            corrected_ticks = {}
            for y in sites[:2]:
                _, s, r, _ = model[y]
                corrected_ticks[y] = s * ticks[y] - R["remainder"](r, held, full)
            candidates = []
            for home in chart:
                amounts = {
                    Q(t, model[y][0][home] - model[y][1] * (home == y))
                    for y, t in corrected_ticks.items()
                }
                if len(amounts) == 1:
                    k = amounts.pop()
                    if k.denominator == 1 and 0 < k <= n:
                        candidates.append((home, int(k)))
            assert candidates == [(q, measured)]
            print(
                level,
                n,
                "emitter/trap",
                p,
                q,
                "caught",
                measured,
                "large-train forecast",
                round(float(Q(uq[p], uq[q])), 5),
                "two outer tick deficits",
                *[int(ticks[y]) for y in sites[-2:]],
                "two-clock source alternatives",
                len(candidates),
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        check(level)
