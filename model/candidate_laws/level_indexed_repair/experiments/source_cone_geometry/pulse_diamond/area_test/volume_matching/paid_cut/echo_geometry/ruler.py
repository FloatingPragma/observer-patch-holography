"""Try a common, positive clock calibration on the six verified local echo books."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
A, B, C = 312, 444, 724
EDGES = ((A, B), (B, A), (B, C), (C, B), (C, A), (A, C))


def contrast(x, y, z):
    return 2 * (x * y + y * z + z * x) - x * x - y * y - z * z


def calibrate(rows):
    # t is the caller's wait from the chosen issue to the first echoed receipt.
    # w is the addressed responder's wait from its receipt to the chosen issue.
    (tab, wb), (tba, wa), (tbc, wc), (tcb, wb2), (tca, wa2), (tac, wc2) = rows
    ab, ba, bc, cb, ca, ac = (
        tab + wa,
        tba + wb,
        tbc + wb2,
        tcb + wc,
        tca + wc2,
        tac + wa2,
    )
    if min(ab, ba, bc, cb, ca, ac) <= 0:
        return None, None
    closure = F(ab * bc * ca, ba * cb * ac)
    kb, kc = F(ab, ba), F(ac, ca)
    if closure != 1:
        return closure, None
    # Units of length are c times the duration of one tick at A divided by two.
    sides = (tab - kb * wb, kb * tbc - kc * wc, kc * tca - wa2)
    assert sides == (kb * tba - wa, kc * tcb - kb * wb2, tac - kc * wc2)
    area16 = contrast(*(side**2 for side in sides))
    if min(sides) <= 0 or area16 <= 0:
        return closure, None
    return closure, (kb, kc, *sides, area16)


def options(row, origins):
    end = row["firstIncomingEcho"]["credit"]
    if not origins:
        return [(end - row["start"]["credit"], row["firstReplyWait"][1])]
    launches = {end - e["credit"] for e in row["requestOrigins"]}
    waits = {w[1] for w in row["returnOriginWaits"]}
    assert launches and waits and min(launches) >= 0 and min(waits) >= 0
    return sorted(product(launches, waits))


def assess(data, setting, origins):
    choices = [options(data[f"{setting}/{i}/{j}"], origins) for i, j in EDGES]
    ratios, shapes = set(), set()
    tried = 0
    reciprocal = 0
    for row in product(*choices):
        tried += 1
        ratio, valid = calibrate(row)
        if ratio is not None:
            ratios.add(ratio)
            reciprocal += ratio == 1
        if valid is not None:
            shapes.add(valid)
    return shapes, dict(
        perEdge=[len(c) for c in choices],
        tried=tried,
        reciprocal=reciprocal,
        distinctTemplates=len(shapes),
        closures=list(map(str, sorted(ratios))),
        fits=[list(map(str, f)) for f in sorted(shapes)],
    )


def run():
    # Clock scales 1,2,3 and corrected sides 6,8,10. Vary every local zero
    # independently: differences on each clock survive this check.
    synthetic = [(8, 1), (4, 2), (7, 2), (4, 2), (4, 2), (13, 1)]
    assert calibrate(synthetic) == (1, (2, 3, 6, 8, 10, 9216))
    broken = synthetic.copy()
    broken[3] = (5, 2)
    assert calibrate(broken)[0] != 1
    assert calibrate([(1, 0), (1, 0), (1, 0), (1, 0), (2, 0), (2, 0)]) == (1, None)
    data = json.loads((HERE.parent / "echo_survey/triangle/records.json").read_text())
    output = {}
    assert set(data) == {f"{m}/{i}/{j}" for m in (10, 11) for i, j in EDGES}
    for i, j in EDGES:
        assert options(data[f"10/{i}/{j}"], True) == options(data[f"11/{i}/{j}"], True)
    for m in (10, 11):
        choices = [options(data[f"{m}/{i}/{j}"], True) for i, j in EDGES]
        selection = {}
        for launch, time in (("earliest", max), ("latest", min)):
            for response, wait in (("earliest", min), ("latest", max)):
                fixed = [
                    (time(t for t, w in row), wait(w for t, w in row))
                    for row in choices
                ]
                selection[f"{launch}/{response}"] = str(calibrate(fixed)[0])
        simple = [options(data[f"{m}/{i}/{j}"], False)[0] for i, j in EDGES]
        assert all(w == 0 for _, w in simple)
        (ab, ba, bc, cb, ca, ac) = [t for t, _ in simple]
        before = F(ab, ba) * bc / F(ac, ca)
        output[f"{m}/heldReverse"] = dict(
            caller=C,
            responder=B,
            expectedCredits=str(before),
            measuredCredits=cb,
            fixedChoiceClosures=selection,
        )
    for origins, label in (
        (False, "armingAndFirstReply"),
        (True, "eligibleDoorCredits"),
    ):
        shaped = {}
        for setting in (10, 11):
            shaped[setting], output[f"{setting}/{label}"] = assess(
                data, setting, origins
            )
        assert shaped[10] == shaped[11]
        by_rate = defaultdict(set)
        for kb, kc, *_, area in shaped[10]:
            by_rate[kb, kc].add(area)
        ratios = {
            area / other for kb, kc, *_, area in shaped[11] for other in by_rate[kb, kc]
        }
        output[f"commonRateSquaredAreaRatios/{label}"] = list(map(str, sorted(ratios)))
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    payload = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "ruler.json"
    if args.record:
        path.write_text(payload)
    assert payload == path.read_text()
