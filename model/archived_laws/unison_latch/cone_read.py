"""Compare second local records before a remote journal can be imported."""

import json
import sys
import numpy as np
from ..unison_reply import front, packet
from . import cone_runs as C, chart


def same_active(r, ref):
    i, t, h = r
    j, u, g = ref
    if i != j:
        raise ValueError("load history changed")
    np.testing.assert_array_equal(h, g)
    for k in t:
        np.testing.assert_array_equal(t[k], u[k])


def local(r, home):
    i, t, _ = r
    partners = t["lab"][1, home]
    words = front._words(i)[1, home]
    return partners.tolist(), words.tolist(), words[np.argsort(partners)].tolist()


def compare(seed, q, phase, rows):
    ref = C.originals()[seed]
    info, t, h = ref
    d = chart.lags(chart.parents(info))[q]
    variants = []
    for pol in (1, -1):
        probe, r = rows[phase, seed, q, pol]
        i, u, g = r
        if len(g) < 2:
            raise ValueError("no second write")
        np.testing.assert_array_equal(front._words(i)[0], front._words(info)[0])
        for key in ("lo", "hi", "lab", "rate", "close"):
            np.testing.assert_array_equal(u[key][0], t[key][0])
        np.testing.assert_array_equal(np.delete(g[0], q), np.delete(h[0], q))
        want = t["view"][0].copy()
        if phase == "axis":
            want[q] = C.aligned(info, t, q)[int(pol < 0)]
            if probe is not None:
                raise ValueError("forced detector")
        elif probe != (2**-30 if pol > 0 else 1 - 2**-30):
            raise ValueError("wrong draw")
        np.testing.assert_allclose(u["view"][0], want, atol=1e-11, rtol=0)
        if phase == "draw" and h[0, q] == pol:
            same_active(r, ref)
        variants.append(r)
    hit = [int(r[2][0, q]) for r in variants] == [1, -1]
    changed = []
    for home in range(20):
        a, b = [local(r, home) for r in variants]
        if a != b:
            changed.append(
                dict(
                    home=home,
                    lag=int(d[home]),
                    visit=a[0] != b[0],
                    word=a[2] != b[2],
                    plus=list(a[:2]),
                    minus=list(b[:2]),
                )
            )
    outside = [x["home"] for x in changed if x["lag"] > 1]
    return dict(seed=seed, site=q, reachable=hit, changed=changed, outside=outside)


def report(phase):
    rows = {arm: (probe, r) for arm, probe, r in C.load(phase)}
    pairs = [compare(seed, q, phase, rows) for _, seed, q, pol in rows if pol == 1]
    book = C.paths(phase)[0]
    if phase == "axis":
        old = json.loads((C.HERE / "draw_read.json").read_bytes())
        if pairs != [r for r in old["pairs"] if r["outside"]]:
            raise ValueError("analyser did not replicate the outcome contrast")
    return dict(
        receipt=packet.digest(book),
        chart=packet.digest(C.HERE / "chart.py"),
        total=len(pairs),
        reachable=sum(r["reachable"] for r in pairs),
        response=sum(bool(r["changed"]) for r in pairs),
        beyond=sum(bool(r["outside"]) for r in pairs),
        word_beyond=sum(
            any(x["lag"] > 1 and x["word"] for x in r["changed"]) for r in pairs
        ),
        pairs=pairs,
    )


if __name__ == "__main__":
    phase = sys.argv[1]
    result = report(phase)
    path = C.HERE / (phase + "_read.json")
    if path.exists() and result != json.loads(path.read_text()):
        raise ValueError("changed results")
    path.write_text(json.dumps(result, indent=2) + "\n")
    print({k: v for k, v in result.items() if k != "pairs"})
