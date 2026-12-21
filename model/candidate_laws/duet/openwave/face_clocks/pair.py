"""Compare the sum of transported clock angles to the bill for two signs."""

from copy import deepcopy
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave import return_calibration
from model.candidate_laws.duet.openwave.face_clocks import phase, settle
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


def price(sign, source, delta):
    # Before launch selection, condition only on a first face-5 question
    # touching 0 or 6. These three bits precede any joint update.
    sim = settle.opening(sign, source)[0]
    _, bits = sim.compare(phase.FACE, Branch((1,) * 5))
    probs = {a["home"]: a["probabilities"][0] for a in bits}
    g, d, f = (probs[h] for h in (0, 6, 15))
    return dict(
        ground=g,
        upper=d,
        floor=f,
        slope=2 * log(f / d),
        blank_angle=delta,
        conversion=delta / log(d / g),
    )


def act(sim, op, outcome):
    # One positive, unsteered continuation among the free proposals.
    mask = Branch((0,) * len(sim.actors(op)))
    rec, answers = sim.compare(op, mask)
    assert rec["outcome"] == outcome
    assert all(
        a["probabilities"][i] > 0 for a, i in zip(answers, mask.indices, strict=True)
    )
    return {k: rec[k] for k in ("before", "after")}


def bills(sign, arm):
    # Same two markers, same previously blank 6-15 seam and signed writing.
    sim = phase.launch(sign, arm)
    for _ in range(2):
        act(sim, phase.FACE, "stable")
    contact = event(sim, (6, 15), int(sign < 0))
    direct = deepcopy(sim)
    strict = act(direct, contact, "strict")
    refund = act(sim, event(sim, (0, 6), int(sign > 0)), "odd")

    def pay():
        for pair in ((0, 6), (6, 15)):
            act(sim, event(sim, pair, 0, "reserve"), "transferred")

    pay()
    wait = deepcopy(sim)
    hold = act(wait, event(wait, (6, 15), int(sign > 0)), "odd")
    assert hold["before"] == hold["after"]
    transfer = act(sim, contact, "odd")
    assert transfer["after"]["load"] == [1 - sign, 1]
    # Complete the detour on the other seam, with the same final accounts.
    act(sim, event(sim, (0, 6), int(sign < 0)), "strict")
    pay()
    assert settle.key(direct) == settle.key(sim)
    for step in (strict, transfer):
        assert step["before"]["electric"] == [0]
        assert step["after"]["electric"] == [-sign]

    def gain(step):
        return (sum(step["after"]["reserve2"]) - sum(step["before"]["reserve2"])) / 2

    assert gain(refund) == 1 and gain(hold) == 0
    return dict(
        strict=strict,
        transfer=transfer,
        hold=hold,
        gain=gain(strict),
        debit=gain(transfer),
        pair=gain(strict) - gain(transfer),
    )


def angles(data):
    # Each sign has a separate detector basis. No comparison of phase
    # between signs and no assumption of equal angular steps is required.
    k = {key: phase.transfer(np.array(x))[0] for key, x in data.items()}
    result = []
    for prefix in ("double", "vacancy"):
        delta = k[prefix + "_far"] - k[prefix + "_near"]
        roots = np.linalg.eigvals(delta)
        assert (roots.real > 0).all()
        result.append(round(float(np.max(abs(np.angle(roots)))), 9))
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    paths = {}
    blank = return_calibration.verify()["panels"][0]["blank"]
    delta = return_calibration.infer(blank["contrasts"][:4])[1]
    for sign in phase.SIGNS:
        for arm in phase.ARMS:
            cal = price(sign, 16 if arm == "near" else 12, delta)
            record = bills(sign, arm)
            paths[phase.name((sign, arm))] = dict(calibration=cal, work=record)
    standard = cal["slope"] * cal["conversion"]
    predicted = standard * record["pair"]
    assert all(
        same(p["calibration"], cal) and p["work"]["pair"] == record["pair"]
        for p in paths.values()
    )
    native = json.loads(phase.OUT.read_text())["scores"]
    measured = angles(native)
    shifted = {}
    differences = []
    for sign in phase.SIGNS:
        for arm in phase.ARMS:
            sim = phase.launch(sign, arm)
            y = phase.matrix(
                sim, sign, arm, phase.operators(sim), offset=sign * standard / 4
            )
            name = phase.name((sign, arm))
            shifted[name] = y
            differences.append(float(np.max(abs(y - native[name]))))
    alternate = angles(shifted)
    np.testing.assert_allclose(sum(measured), predicted, rtol=0, atol=1e-8)
    np.testing.assert_allclose(sum(alternate), predicted, rtol=0, atol=1e-8)
    assert min(differences) > 1e-7
    return dict(
        paths=paths,
        predicted_sum=predicted,
        steps=measured,
        shifted=alternate,
        shifted_maximum_changes=differences,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["steps"], data["predicted_sum"], data["shifted"])
