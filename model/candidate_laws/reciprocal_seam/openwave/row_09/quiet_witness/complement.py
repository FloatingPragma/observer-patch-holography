"""A lower bound and an attaining set of binary comparisons on the compatible class."""

import json
import sys
import subprocess

if __package__:
    from .infer import HERE, F, acquire, infer, LSS, PATCH
    from .later import signals
else:
    from infer import HERE, F, acquire, infer, LSS, PATCH
    from later import signals


def complete():
    patches, raw, _ = acquire()
    waiting = json.loads((HERE / "later.json").read_text())
    names = {r["pair"] for r in waiting if len(r["later"]) > 1}
    checked = set()
    plan = []
    replay = json.loads(
        subprocess.check_output(
            ["node", HERE / "receive.mjs", LSS / "sphere-field.js", PATCH, "later"]
        )
    )
    for p, read, z in zip(patches, raw, replay, strict=True):
        name = "-".join(map(str, p["ids"][:2]))
        if name not in names:
            continue
        public = {k: v for k, v in p.items() if k != "e"}
        inv = infer(public, {int(i): F(v) for i, v in read.items()}, True)
        src = inv["sources"]
        targets = [t["i"] for t in inv["targets"] if len(t["possible"]) > 1]
        assert len(targets) == 2
        keys = [p["taps"][i][:6] for i in targets]
        owners = {t[n] for t in keys for n in (0, 3)}
        assert len(owners) == 4 and checked.isdisjoint(owners)
        checked.update(owners)
        outcomes = sorted(
            {
                tuple(w[src.index(i)] for i in targets)
                for w, x in inv["menus"][inv["observed"]]
                for forecast in [signals(public, src, w)[1]]
                if all(forecast[int(i)] == F(v) for i, v in z["later"].items())
            }
        )
        assert len(outcomes) == 2 and all(a != b for a, b in zip(*outcomes))
        delta = [0] * len(p["ids"])
        for i, m, n in zip(targets, *outcomes, strict=True):
            u, v = p["left"][i], p["right"][i]
            assert v >= 0
            delta[u] += m - n
            delta[v] -= m - n
        assert not any(delta)
        # Distinct charges, indistinguishable increments. Only use the first local
        # branch to predict the second, leaving the latter for verification.
        a, b = targets
        local = p["e"][a] + p["before"][a]
        prediction = dict(outcomes)[local]
        assert prediction == p["e"][b] + p["before"][b]
        initial = tuple(p["before"][i] + p["e"][i] for i in src)
        alternative = tuple(-3 - w if k in targets else w for k, w in zip(src, initial))
        assert signals(public, src, initial) == signals(public, src, alternative)
        plan.append(
            dict(
                pair=name,
                addresses=keys,
                possible=outcomes,
                added=local,
                predicted=prediction,
            )
        )
    assert len(plan) == len(names) == 9
    return plan


if __name__ == "__main__":
    text = json.dumps(complete(), indent=2) + "\n"
    path = HERE / "complement.json"
    if "--write" in sys.argv:
        path.write_text(text)
    assert path.read_text() == text
    print("Verified nine independent binary comparisons.")
