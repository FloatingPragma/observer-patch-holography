"""Second wait on the same aperture and a wider class of reporters."""

from fractions import Fraction as F
from pathlib import Path
import json
import subprocess
import sys

if __package__:
    from .infer import acquire, infer, HERE, LSS, PATCH
else:
    from infer import acquire, infer, HERE, LSS, PATCH


def signals(p, src, words):
    edges = list(zip(p["left"], p["right"]))
    inner = {0, 1} | {v for u, v in edges if u < 2}
    turns = [0] * len(p["ids"])
    for i, w in zip(src, words, strict=True):
        a, b = edges[i]
        delta = w - p["before"][i]
        turns[a] += delta
        if b >= 0:
            turns[b] -= delta
    slopes = [F(-2 * t, 3 * k) for t, k in zip(turns, p["corners"])]
    middle = [0] * len(turns)
    first = {}
    for i, (u, v) in enumerate(edges):
        if v < 0:
            assert u not in inner
            continue
        first[i] = slopes[u] - slopes[v]
        middle[u] += first[i]
        middle[v] -= first[i]
    echo = {u: F(-2 * middle[u], 3 * p["corners"][u]) for u in inner}
    second = {
        i: 2 * first[i] + echo[u] - echo[v]
        for i, (u, v) in enumerate(edges)
        if u in inner and v in inner
    }
    return first, second


def resolve():
    patches, raw, d = acquire()
    recorded = json.loads(
        subprocess.check_output(
            ["node", HERE / "receive.mjs", LSS / "sphere-field.js", PATCH, "later"]
        )
    )
    report = []
    for p, r, z in zip(patches, raw, recorded, strict=True):
        name = "-".join(map(str, p["ids"][:2]))
        if not any(t[8] and i < 2 for i, t in zip(p["left"], p["taps"])):
            continue
        obs = {int(i): F(v) for i, v in r.items()}
        public = {k: v for k, v in p.items() if k != "e"}
        inv = infer(public, obs, True)
        candidates = [w for w, x in inv["menus"][inv["observed"]]]
        unresolved = [t for t in inv["targets"] if len(t["possible"]) > 1]
        if not unresolved:
            continue
        answers = [signals(public, inv["sources"], w) for w in candidates]
        for target in unresolved:
            idx = target["i"]
            j = inv["sources"].index(idx)
            case = {"pair": name, "target": p["taps"][idx][:6]}
            for scope, bank in enumerate(["peer", "later"]):
                measures = {int(i): F(v) for i, v in z[bank].items()}
                values = {
                    w[j]
                    for w, a in zip(candidates, answers)
                    if all(a[scope][i] == v for i, v in measures.items())
                }
                assert p["before"][idx] + p["e"][idx] in values
                best = None
                if len(values) == 1:
                    (charge,) = values
                    rivals = [
                        a[scope] for w, a in zip(candidates, answers) if w[j] != charge
                    ]
                    best = max(
                        (min(abs(v - alt[i]) for alt in rivals) / 2, i)
                        for i, v in measures.items()
                    )
                    if best[0]:
                        margin, i = best
                        case[bank + "_meter"] = [
                            i,
                            p["taps"][i][:6],
                            str(measures[i]),
                            str(margin),
                        ]
                case[bank] = sorted(values)
            report.append(case)
    return report


if __name__ == "__main__":
    output = resolve()
    text = json.dumps(output, indent=2) + "\n"
    file = Path(__file__).with_name("later.json")
    if "--write" in sys.argv:
        file.write_text(text)
    assert file.read_text() == text
    print(
        len(output),
        [
            (r["pair"], r["later"], r["peer"])
            for r in output
            if len(r["later"]) == 1 or len(r["peer"]) == 1
        ],
    )
