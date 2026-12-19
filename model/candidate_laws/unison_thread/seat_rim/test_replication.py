"""Check the fresh 512 comparison directly from delivered contacts and manifest."""

from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from math import erf, sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.stats import hypergeom

from model.candidate_laws.unison_thread.seat_range.test_range import reverse
from model.candidate_laws.unison_thread.seat_rim import test_trials as ref

HERE = Path(__file__).parent
VIEW = HERE / "repeat_view"


def distance(neighbors, start):
    known = {start}
    k = 0
    while len(known) < len(neighbors):
        more = {j for h in known for j in neighbors[h]} - known
        assert more
        known |= more
        k += 1
    return k


def records():
    manifest = json.loads((VIEW / "manifest.json").read_bytes())
    for name in ("repeat", "rim", "convention"):
        doc = {"repeat": "REPEAT_PLAN", "rim": "PLAN", "convention": "CONVENTION"}[name]
        assert manifest[name] == sha256((HERE / (doc + ".md")).read_bytes()).hexdigest()
    homes = [0, 319, 294, 258, 295]
    delays = {h: distance(ref.original()[0]["neighbors"], h) for h in homes}
    expected = [f"{i:03}" for i in range(512)]
    assert list(manifest["cases"]) == expected
    with ZipFile(VIEW / "recordings.zip") as pack:
        assert pack.namelist() == [h + ".npz" for h in expected]
        for key, row in manifest["cases"].items():
            i = int(key)
            # The old test includes a third axis. Skip it for each pair.
            old = 192 * (i // 128) + i % 128
            assert row["setting"] == ref.specification(old)
            n, seals = row["writes"], row["seals"]
            assert row["strict"] == 41
            assert [s["receiver"] for s in seals] == homes
            assert len({s["active_sha256"] for s in seals}) == 1
            for s in seals:
                assert s["first"] == 0 and s["last_repair"] == n
                assert n + delays[s["receiver"]] == s["last_receipt"] == s["seal"] - 1
                for col in ("active_sha256", "local_sha256"):
                    assert len(bytes.fromhex(s[col])) == 32
            raw = pack.read(key + ".npz")
            assert sha256(raw).hexdigest() == row["file"]
            with np.load(BytesIO(raw)) as data:
                yield i, old, n, dict(data)


def check(i, old, n, p):
    info, addr, baseline, _, tape, mean = ref.original()
    w = p["word"]
    assert w.shape == (n, 320, 3) and n >= 6 and w.max() <= 80
    assert np.array_equal(p["neighbors"], np.sort(info["neighbors"]))
    assert p["slots"].min() >= 0 and p["slots"].max() <= 5
    homes = np.arange(320)[None, :, None]
    lab = p["neighbors"][homes, ref.ORDERS[p["slots"]]]
    assert np.array_equal(lab[:5], tape["lab"][:5])
    assert np.array_equal(w[:4], baseline[:4])
    address = addr[homes, lab]
    win = np.unpackbits(p["winner"], axis=1)
    stream = np.random.default_rng([1552002, 183, i])
    injected = ref.settings(old, stream.normal(size=(2, 13)))
    noise = stream.normal(size=1128)[-480:]
    fresh = stream.normal(size=(n - 5, 2088))[:, :960].reshape(-1, 2, 480)
    expected = tape["lo"][:5] > tape["hi"][:5]
    expected[4, ref.EDGES] = injected[0] > injected[1]
    assert np.array_equal(win[:5], expected)
    assert np.array_equal(win[5:], fresh[:, 0] > fresh[:, 1])

    # Both openings have one common centre. Recover it for every contact.
    def gain(word):
        gains = np.empty(480)
        low = lab[4] > homes[0]
        readings = word[4][low].astype(int)
        gains[address[4][low]] = readings // 3 % 3 - readings // 27
        return gains

    centre = mean[5] + gain(w) - gain(baseline)
    assert np.max(abs(p["close"] - centre - np.sqrt(3) * noise)) < 1e-12
    for j, col in enumerate(("lo", "hi")):
        at5 = mean[4, ref.EDGES] + np.sqrt(6) * injected[j]
        at6 = (centre + np.sqrt(6) * fresh[0, j])[ref.EDGES]
        np.testing.assert_allclose(p[col], [at5, at6], atol=1e-12, rtol=0)

    a, b, x, y = (w // m % 3 for m in (27, 9, 3, 1))
    assert np.array_equal(a[0, :, 0], info["initial_loads"])
    assert np.array_equal(a[1:, :, 0], x[:-1, :, -1])
    assert np.array_equal(a[:, :, 1:], x[:, :, :2])
    t = np.arange(n)[:, None, None]
    takes = win[t, address] == (homes < lab)
    assert np.array_equal((a + b + takes) // 2, x) and np.array_equal(a + b, x + y)
    assert np.count_nonzero((a == 0) & (b == 2)) == 41
    mirrored = np.empty((n, 480, 2), dtype=np.uint8)
    mirrored[t, address, (homes > lab).astype(int)] = w
    assert np.array_equal(
        mirrored[t, address, (homes < lab).astype(int)], 27 * b + 9 * a + 3 * y + x
    )
    assert np.all(x[:-1, :, -1].max(1) == 2) and x[-1, :, -1].max() == 1
    assert np.array_equal(abs(p["hand"]), ((a != x).any(2) & (x[:, :, -1] == 1)))
    # Derive eligibility from 294's pre-contact words. Check 295 independently.
    last = x[4, :, -1].astype(int)
    delta = (last[:, None] - last[lab[0]]) * np.where(lab[0] > homes[0], 1, -1)
    cost = abs(delta) / 2 - delta * p["close"][address[0]]
    order = np.take_along_axis(lab[0], np.argsort(cost, kind="stable"), axis=1)
    assert np.array_equal(order, lab[5])
    gate = w[4, 294, 0] == 52
    assert gate == (w[4, 295, 0] == 68)
    word = int(w[5, 294, order[294] == 295].item())
    eligible = gate and word // 9 == 7
    mark = gate and word == 68
    wins = int(fresh[0, 0, 342] < fresh[0, 1, 342])
    assert mark == (eligible and wins)
    assert mark == bool(gate and w[5, 295, order[295] == 294].item() == 52)
    seat = ref.observed294(w[4, 294], order[294, 1])
    if gate:
        assert seat in ref.DOUBLE and last[seat] == 2
        assert (last[list(ref.DOUBLE)] == 2).sum() == 1
    else:
        assert seat is None
    if seat == 221:
        assert not eligible
    kind = None
    if mark:
        source = reverse(dict(word=w, lab=lab), 1)
        assert source in (None, seat)
        kind = "like" if source is None else "identified"
    if not gate:
        (seat,) = (h for h in (295, 292, 293, 212) if last[h] == 2)
    return seat, int(eligible), int(mark), wins, kind or "none"


def audit():
    writes = 0
    trials = []
    for i, old, n, p in records():
        seat, eligible, mark, wins, kind = check(i, old, n, p)
        m, g, axis, sign, _ = ref.specification(old)
        trials.append(
            dict(
                key=f"{i:03}",
                size=m,
                volume=g,
                axis=axis,
                sign=sign,
                seat=seat,
                eligible=eligible,
                win=wins,
                mark=mark,
                identity=kind,
            )
        )
        writes += n
    return writes, trials


def test_replication():
    writes, trials = audit()
    report = json.loads((HERE / "replication.json").read_bytes())
    assert writes == report["writes"] and trials == report["trials"]
    # Pilot estimated A = 9/36 and D = 0. Combining both axes removes B and C.
    forecast = sum(
        32 * q * erf(k / sqrt(2)) * (9 / 36)
        for q, k in (ref.width(m, g) for m in range(2) for g in range(2))
    )
    assert abs(forecast - report["pilot_difference"]) < 1e-12
    assert Counter(x["identity"] for x in trials if x["mark"]) == report["identity"]

    def verify(rows, result):
        assert (
            len(rows),
            sum(x["eligible"] for x in rows),
            sum(x["win"] for x in rows),
            sum(x["mark"] for x in rows),
        ) == tuple(result[k] for k in ("count", "eligible", "hi_wins", "marks"))

    for seat in ref.DOUBLE:
        verify(
            [x for x in trials if x["seat"] == seat],
            report["seat_conditions"][str(seat)],
        )
    for sign, name in ((-1, "minus"), (1, "plus")):
        verify([x for x in trials if x["sign"] == sign], report[name])
        for m in range(8):
            verify(
                [x for x in trials[m * 64 : (m + 1) * 64] if x["sign"] == sign],
                report["cells"][m][name],
            )
    for field, test in (("mark", "primary"), ("eligible", "eligibility")):
        pairs = np.array([x[field] for x in trials]).reshape(8, 2, 32).sum(2)
        prob = np.array([1.0])
        for k in pairs.sum(1):
            prob = np.convolve(prob, hypergeom.pmf(np.arange(k + 1), 64, 32, k))
        p = prob[pairs[:, 0].sum() :].sum()
        assert abs(p - report[test]["upper_tail"]) < 1e-12
        assert bool(p < 0.05) == report[test]["passes"]
    e, f = (report[k]["eligible"] for k in ("minus", "plus"))
    u, v = (report[k]["marks"] for k in ("minus", "plus"))
    assert (
        abs(hypergeom.sf(u - 1, e + f, e, u + v) - report["last_choice_one_sided"])
        < 1e-12
    )
