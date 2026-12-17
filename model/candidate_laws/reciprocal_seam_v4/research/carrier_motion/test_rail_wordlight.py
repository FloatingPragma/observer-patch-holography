"""Two independent combinations on the same preparations."""

from fractions import Fraction as F

from . import rail_wordlight as wl


def test_all_closures():
    r = wl.make()
    assert r == wl.read("rail_wordlight")
    assert r["identical_odd_responses_checked"] == 4 * 2 * 11 * 14
    assert r["calibrated"] == {
        "AD": ["0", "1"],
        "AC": ["1", "0"],
        "BD": ["-1", "0"],
        "BC": ["0", "-1"],
    }


def test_no_pulse_baseline():
    c = wl.read("rail_extension")
    g, edges, _ = wl.region(wl.read("rail_caps"), {i: r for i, *r in c["registration"]})
    report = wl.read("rail_wordlight")
    _, h, p, ids = wl.qr.apparatus()
    for word, i in zip(wl.qr.NAMES, ids, strict=True):
        e = wl.qr.sharp(h, p, i, False)
        b, _ = wl.qr.fb.step(g, (e, [F()] * len(g.area)))
        assert [str(b[edges[t]]) for t in (11, 7)] == [
            report["first_even_means"][word][k] for k in ("Q", "BK")
        ]
