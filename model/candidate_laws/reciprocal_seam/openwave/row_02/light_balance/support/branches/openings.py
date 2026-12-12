"""Compare the two ordinary openings selected by moving a vacancy."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import sympy as sp

from .. import measure as support
from ....coherent_reference import measure as native

OUT = Path(__file__).with_name("openings.json")
A, H, B, STORE = support.A, support.H, support.B, 1553752968


def run(collider=None):
    raw = support.OUT.read_bytes()
    receipt = json.loads(raw)
    source, chart = receipt["source"], receipt["charts"][0]
    rows = sorted(native.columns())
    if collider is not None:
        assert support.archive(collider) == source
        wasm = subprocess.check_output(["node", native.HERE / "columns.mjs", collider])
        assert sorted(json.loads(wasm)) == rows
    repair = {}
    for op, a, b, *out in rows:
        if op == "repair":
            repair.setdefault((a, b), []).append(out)

    links = [(x, y) for x, y, _ in chart["links"]]
    initial = sp.Matrix([sp.Rational(f) for _, _, f in chart["links"]])
    faces = [set(support.walk(face)) for face in source["faces"]]
    M = sp.Matrix(
        [[int((x, y) in f) - int((y, x) in f) for f in faces] for x, y in links]
    )
    assert M.T * M == 7 * sp.eye(3) - sp.ones(3) and M.T * initial == sp.zeros(3, 1)
    sites = sorted(set(sum(source["faces"], [])))
    code = {(0, 0): 0, (1, 1): 1, (1, 0): 4, (1, -3): 5}
    start = {x: code[tuple(source["load_and_thirds"][str(x)])] for x in sites}
    charge = [native.Q[start[x]] for x in sites]
    D = sp.Matrix([[int(z == x) - int(z == y) for x, y in links] for z in sites])
    assert D * initial == sp.Matrix(charge)

    def openings(word):
        assert sum(native.N[s] for s in word.values()) == 10
        active = []
        for x, y in links:
            a, b = word[x], word[y]
            if repair[a, b] != [[a, b, 0, None, None, 2]]:
                active.append((x, y))
        return active

    assert not openings(start)
    arms = []
    for vacant, upper in ((H, B), (B, H)):
        word = {**start, A: 6, STORE: 0, vacant: 0, upper: 4}
        assert [native.Q[word[x]] for x in sites] == charge
        assert openings(word) == [(A, vacant)]
        index = links.index((A, vacant))
        cases = repair[word[A], word[vacant]]
        assert sum(t[-1] ** 2 for t in cases) == 4
        outcomes = []
        for shift in sorted({t[2] for t in cases}):
            terms = [t for t in cases if t[2] == shift]
            for left, right, _, _, _, _ in terms:
                assert not openings({**word, A: left, vacant: right})
            w = sp.zeros(len(links), 1)
            w[index] = shift
            first = -M.T * w / 3
            wave = M * (M.T * M).inv() * M.T * w
            final = initial + w - wave
            assert M.T * final == sp.zeros(3, 1) and D * wave == sp.zeros(13, 1)
            total = ((initial + w).dot(initial + w) - initial.dot(initial)) / 36
            static = (final.dot(final) - initial.dot(initial)) / 36
            radiation = wave.dot(wave) / 36
            assert total == static + radiation
            outcomes.append(
                dict(
                    change_thirds=shift,
                    probability=str(sp.Rational(sum(t[-1] ** 2 for t in terms), 4)),
                    first_magnetic=list(map(str, first)),
                    field_change=str(total),
                    stationary_change=str(static),
                    radiation=str(radiation),
                )
            )
        arms.append(
            dict(
                vacant=vacant,
                upper=upper,
                prior=str(initial[index]),
                signed_terms=cases,
                outcomes=outcomes,
            )
        )
    return dict(
        release=receipt["release"],
        run=receipt["run"],
        lead=receipt["lead"],
        manifest_sha256=receipt["manifest_sha256"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Fresh static preparations. Field work in squared thirds divided by 36.",
        sites=sites,
        source=A,
        emptied=STORE,
        load=10,
        links=len(links),
        initial_work=str(initial.dot(initial) / 36),
        arms=arms,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == text
    else:
        OUT.write_text(text)
