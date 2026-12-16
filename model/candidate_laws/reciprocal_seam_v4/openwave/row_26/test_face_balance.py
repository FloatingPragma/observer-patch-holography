"""Check every incident face and compare with the independently priced swaps."""

from fractions import Fraction as F
import json

from . import face_balance as fb


def test_five_stops_local_signs_and_weights():
    for panel in fb.pw.LOOPS:
        rail, faces, trace = fb.history(panel)
        assert rail.area[faces[6]] == 2
        for i in faces.values():
            bd = rail.boundary[i]
            a = rail.area[i]
            assert len(bd) <= 6 * a
            for e, z in trace:
                assert (
                    fb.density(rail, i, (e, z))
                    == (
                        sum((e[d] - z[i]) ** 2 for d in bd) / 2
                        + (9 * a - F(len(bd), 2)) * z[i] ** 2
                    )
                    >= 0
                )
            for n in (0, 2):
                before, middle, after = trace[n : n + 3]
                total = F(0)
                for d in bd:
                    k = rail.index[d[::-1]]
                    assert d[::-1] in rail.boundary[k]
                    out = fb.outward(d, i, k, before, middle)
                    assert out == -fb.outward(d[::-1], k, i, before, middle)
                    total += out
                assert (
                    fb.density(rail, i, middle) - fb.density(rail, i, before) == -total
                )
                e, z = middle
                jumps = {d: after[0][d] - e[d] for d in bd}
                assert fb.density(rail, i, after) - fb.density(rail, i, middle) == sum(
                    j * (e[d] + j / 2 - z[i]) for d, j in jumps.items()
                )


def test_cuts_and_single_link_recovery():
    report = fb.report()
    assert report == json.loads(fb.OUT.read_text())
    for name, row in report["panels"].items():
        reads, work = fb.pw.run(name, True)
        for pair, j in zip(fb.pw.PAIRS, [3, -3], strict=True):
            i = fb.pw.PAIRS.index(pair)
            assert F(row["by_link"][pair]) == j * (reads[0][i] - reads[2][i])
        total = sum(work) / fb.pw.CHI
        for key in ("core", "extended"):
            storage, a, b, w = map(F, row["cuts"][key])
            assert storage < 0
            assert storage + a + b == w == total
        assert F(row["relative"]) > 0
        assert F(row["relative"]) - F(row["bias"]) == total
        assert F(row["pulse"]) == 6


def test_stable_zero_offsets_and_drift():
    rail, faces, trace = fb.history("I")
    seen = [(e.copy(), z) for e, z in trace]
    edge = rail.boundary[faces[3]][0]
    for e, _ in seen:
        fb.add(e, edge, 7)
    core = set(faces.values())
    correction = fb.repair(rail, core, seen)
    assert correction
    assert fb.cut(rail, core, seen)[-1] - correction == -3
    fb.add(seen[-1][0], edge, 1)
    assert fb.cut(rail, core, seen)[-1] - correction != -3
