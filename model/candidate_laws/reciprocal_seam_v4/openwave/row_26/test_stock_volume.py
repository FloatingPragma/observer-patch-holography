"""Compare independent all-word propagation with the finite tree calculation."""

from fractions import Fraction as F
import json

import numpy as np

from . import stock_volume as v

INP = json.loads(v.mc.OUT.read_bytes())["inputs"]["examples"]
OUT = json.loads(v.OUT.read_bytes())


def test_all_schedules():
    assert OUT == v.report()
    for label, n in (("fork", 24), ("path", 16)):
        c = OUT["determinant_increase"][label]
        assert c["orders"] == n and c["comparisons"] == 624 * n
        assert v.arb(c["minimum"]) > v.arb("3.80e-18")
        assert v.arb(c["maximum"]) < v.arb(".293")


def test_stock_readings_from_complex_amplitudes():
    for x in INP:
        ab = np.array(x["strict"])
        assert ab.tolist() == [[0, 1], [2, 4], [3, 5]]
        for f in (0, -1):
            orig = v.mc.guide(x, f)
            trials = OUT["samples"][f"{x['group']}/{f}"]
            assert trials["intact"] == trials["all"]
            for key, stops in trials.items():
                w = v.replace(orig.initial, int(key) if key.isdigit() else key)
                s = v.mc.Sector(orig.edges, dict(enumerate(w)), orig.fluxes[0])
                words = np.asarray(s.words)
                assert s.exterior == orig.exterior
                vectors = np.eye(6)[words]
                dif = (vectors[:, ab[:, 0]] - vectors[:, ab[:, 1]]) / np.sqrt(2)
                for n, record in zip((1, len(orig.layers)), stops, strict=True):
                    probs = abs(s.evolve(n)) ** 2
                    gram = np.einsum("n,nai,nbi->ab", probs, dif, dif)
                    assert abs(np.linalg.det(gram) - record["volume"] ** 2) < 2e-10
                    for (a, b), bits in zip(ab, record["bits"], strict=True):
                        labels = np.sort(words[:, [a, b]], axis=1)
                        _, which = np.unique(labels, axis=0, return_inverse=True)
                        q = np.bincount(which.ravel(), weights=probs)
                        q = q[q > 0]
                        assert abs(q @ np.log2(q) + bits) < 1e-9
                    lower = np.packbits(words == 5, axis=1)[:, 0]
                    base = np.packbits(np.asarray(orig.words) == 5, axis=1)[:, 0]
                    np.testing.assert_allclose(
                        np.bincount(lower, weights=probs, minlength=256),
                        np.bincount(
                            base, weights=abs(orig.evolve(n)) ** 2, minlength=256
                        ),
                        atol=1e-13,
                        rtol=0,
                    )


def test_first_layer_and_late_loss_of_resolution():
    # The first bridge swaps U and V with probability exactly 1/2.
    for f in (0, -1):
        q = OUT["samples"][f"4077605815/{f}"]
        for i in ("0", "2"):
            early, late = q[i]
            assert early["bits"] == late["bits"] == [1, 1, 0]
            assert abs(early["volume"] ** 2 - 3 / 16) < 1e-10
            b = 1 - 2 * v.transfer(f, 3)
            delta = F(13, 8) * float(b) ** 4 - F(23, 16) * float(b) ** 6
            assert abs(delta / late["det_increase"] - 1) < 1e-8
        assert q["3"][1]["bits"] == [0, 0, 0] and q["3"][1]["det_increase"] > 0
