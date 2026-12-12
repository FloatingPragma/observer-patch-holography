"""Can two signed listeners predict the entire changing pulse?"""

import json
import sys
from pathlib import Path

import numpy as np
import sympy as sy

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from modes import archive, field, launch, need


def main():
    _, m, read = field.load(field.MOUNT)
    edges, faces, opening, c = field.incidence(m)
    old, pair, *_ = field.listeners(m, edges, c)
    C = sy.Matrix(c.tolist())
    S = C.T * C
    # A single contact always misses at least one of two actual lines.
    blind = []
    for value in (6, 7):
        v = (S - value * sy.eye(27)).nullspace()[0]
        blind.append({i for i, x in enumerate(C * v) if x})
    need(blind[0].isdisjoint(blind[1]), "Common listener")
    need(all(i not in blind[0] | blind[1] for i in old), "Old pair")
    need(edges[71] == (1597173417, 1597173422), "Source")
    tests = {str(i): c[:, i] - opening for i in range(27)}
    isolated = np.zeros_like(opening)
    isolated[71] = -3
    tests.update(parked=isolated * 0, isolated=isolated - opening)
    digest, records = launch(field.COLLIDER, edges, faces, opening, tests, 32)
    w = {k: field.increments(v) for k, v in records.items()}

    def panel(y):
        return sy.Matrix(y[:26, pair].flatten().tolist())

    bank = sy.Matrix.hstack(*(panel(w[str(i)]) for i in range(27)))
    rows = list(bank.T.rref()[1])
    need(len(rows) == 27, "Pair incomplete")
    # Certify the delay across all pairs that cover both exceptional lines.
    need(all((C[i, :] * S == 6 * C[i, :]) for i in blind[0]), "Mixed line")
    hidden = bank[:50, :].nullspace()[0]
    hidden *= sy.ilcm(*(a.q for a in hidden))
    offset = np.array(list(map(int, C * hidden)), dtype=object)
    _, control = launch(
        field.COLLIDER, edges, faces, opening, {"hidden": offset.astype(str)}, 26
    )
    delta = field.increments(control["hidden"]) - w["parked"][:26]
    need(not delta[:25, pair].any() and delta[25, pair].any(), "Delay control")
    need(delta[0].any(), "Null preparation")
    inverse = bank[rows, :].inv()
    # Independent recurrence check against all measured calibration columns.
    last, now = sy.zeros(27), -S
    for t in range(32):
        observed = np.column_stack([w[str(i)][t] for i in range(27)])
        need(C * now == sy.Matrix(observed.tolist()), "Panel mismatch")
        last, now = now, (18 * sy.eye(27) - S) * now - 81 * last
    _, traces, _ = archive(m, read)
    for name in ("parked", "isolated"):
        weights = inverse * panel(w[name])[rows, :]
        scale = int(sy.ilcm(*(a.q for a in weights)))
        prediction = sum(int(scale * x) * w[str(i)] for i, x in enumerate(weights))
        need(np.array_equal(prediction, scale * w[name]), "Held prediction")
        if name == "parked":
            need(
                all(list(w[name][:, i]) == y[:32] for i, y in zip(old, traces)),
                "Archive mismatch",
            )
    # Synthetic second input at Far only, reciprocal on its peer.
    need(old[1] not in pair, "Far must be held out")
    mixed = w["isolated"].copy()
    mixed[:, old[1]] += w["isolated"][:, old[1]]
    need(panel(mixed) == panel(w["isolated"]), "Changed calibration")
    extra = scale * mixed[26:, old[1]] - prediction[26:, old[1]]
    detected = int(np.count_nonzero(extra))
    need(detected > 0, "Blind residual check")
    print(
        json.dumps(
            dict(
                release=field.RELEASE,
                run=field.RUN,
                manifest_sha256=field.MANIFEST,
                collider_sha256=digest,
                listeners=[edges[i] for i in pair],
                indices=pair,
                line_supports=list(map(len, blind)),
                common_contacts=0,
                rank_14=bank[:28, :].rank(),
                rank_25=bank[:50, :].rank(),
                rank_26=len(rows),
                trials=["parked", "isolated"],
                held_per_trial=6 * len(edges),
                held_errors=0,
                injected_far_residuals=detected,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
