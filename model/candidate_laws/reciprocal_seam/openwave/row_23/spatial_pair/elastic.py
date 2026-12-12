"""Same-column return and the inferred signed-work intensities, with every outcome."""

import argparse
import cmath
from itertools import product
import json
from pathlib import Path

import numpy as np

from acquire import DIV, HERE, Run, counts, measure
from spatial import profiles, read


def operator(run, w, x, i, controls, modes):
    """Subtract spectators by their measured words. No target readout."""
    remainder = np.sum(modes[controls[i]], axis=0)
    for k in run.active:
        if k != i:
            other = run.inst.pairs[k]["owners"][w[k]]
            remainder += np.sum(modes[controls[k]], axis=0) - 3 * modes[other]
    return (remainder - run.electrics[w] @ x) / 3


def c1(gram, weights, marked):
    """All three c1 channels, at the unturned and quarter-turned detector."""
    if marked:
        gram = gram * np.eye(2)
    outputs = []
    for phase in (1, 1j):
        transition = measure.J[:, 1:] * np.array([1, phase]) / np.sqrt(2)
        # Each side of each outcome amplitude has the corresponding work factor.
        block = transition[:, :, None] * weights[None, :, :]
        y = np.einsum("qil,ij,qjl->ql", block.conjugate(), gram, block)
        assert np.max(abs(y.imag)) < 1e-12 and np.min(y.real) > -1e-12
        assert np.max(abs(y.sum(axis=0) - np.mean(weights**2, axis=0))) < 1e-12
        outputs.append(y.real)
    return np.array(outputs)


def collect(data, source, ldc, manifest):
    f, pairs, provenance = measure.preparation(ldc, manifest)
    assert all(source[k] == v for k, v in json.loads(json.dumps(provenance)).items())
    inst = measure.Instrument(f, pairs)
    D, modes, _, groups = profiles(data["seams"])
    assert np.max(abs(f.Gm - D)) < 1e-12
    assert np.max(abs(f.C.T @ D)) < 1e-12
    rows = []
    for k, bank in enumerate(data["banks"]):
        controls = bank["compensators"]
        run = Run(inst, controls)
        for i, site in enumerate(pairs):
            for bits in product((0, 1), repeat=2):
                words = [bits[:i] + (a,) + bits[i:] for a in (0, 1)]
                branches = [run.states[w] for w in words]
                gram = np.array(
                    [[inst.inner(a, b) for b in branches] for a in branches]
                )
                work = np.array(
                    [operator(run, w, D @ modes, i, controls, modes) for w in words]
                )
                assert np.max(abs(work - modes[list(site["owners"])])) < 1e-11
                weights = np.column_stack([np.ones(2), work])
                row = dict(bank=k, receiver=i, outside_words=list(bits))
                for label in ("coherent", "marked"):
                    y = c1(gram, weights, label == "marked")
                    totals = np.stack(
                        [y[:, :, 1:][:, :, g].sum(axis=2) for g in groups], axis=2
                    )
                    row[label] = dict(
                        probabilities=counts(y[:, :, 0]), work_by_band=counts(totals)
                    )
                rows.append(row)
    return dict(
        design_sha256=measure.sha(HERE / "ELASTIC_DESIGN.md"),
        initial_sha256=measure.sha(HERE / "records.json"),
        exterior_weight=DIV // 4,
        divisions=DIV,
        trials=rows,
    )


def check(data, source, record, verbose=True):
    assert record["design_sha256"] == measure.sha(HERE / "ELASTIC_DESIGN.md")
    assert record["initial_sha256"] == measure.sha(HERE / "records.json")
    assert record["divisions"] == DIV == 4 * record["exterior_weight"]
    D, modes, _, groups = profiles(data["seams"])
    responses = source["one_source_field_by_tick_receiver_source"][: data["wait"]]
    trials = record["trials"]
    assert len(trials) == 24
    worst, held, gap = 0, 0, 1

    def contrast(row):
        return complex(*(2 * x / DIV - 1 for x in row))

    for k, bank in enumerate(data["banks"]):
        pooled = np.zeros((2, 3, 4))
        for i, target in enumerate(bank["targets"]):
            rows = [r for r in trials if r["bank"] == k and r["receiver"] == i]
            assert [tuple(r["outside_words"]) for r in rows] == list(
                product((0, 1), repeat=2)
            )
            measured = np.array([r["coherent"]["probabilities"] for r in rows])
            z = [contrast(c[:, 0]) for c in measured]
            assert abs(np.mean(z) - contrast(target["target_hit"])) < 3e-12
            gain = 2 * cmath.phase(contrast(source["first_tick_isolated"][i])) / 3
            delta = [
                gain * sum(t[i][j] for t in responses) / DIV for j in range(3) if i != j
            ]
            assert min(map(abs, delta)) > 0.06
            for r, hit in zip(rows, z, strict=True):
                expected = z[0] * cmath.exp(1j * np.dot(delta, r["outside_words"]))
                held = max(held, abs(hit - expected))
                gap = min(gap, hit.real / 2)
            # Independent signed sharp work from the prior measurements.
            ref = np.sum(modes[bank["compensators"][i]], axis=0)
            zero = np.asarray(target["removed"]["signed"])
            lft, rgt = [
                (ref - ((s["signed"] - zero) / DIV) @ D @ modes) / 3
                for s in target["sharp"]
            ]
            inclusive = (lft**2 + rgt**2) / 2
            den = np.array([sum(inclusive[g]) for g in groups])
            for name in ("coherent", "marked"):
                raw = np.array([r[name]["probabilities"] for r in rows]) / DIV
                bands = np.array([r[name]["work_by_band"] for r in rows]) / DIV
                assert np.max(abs(raw.sum(axis=2) - 1)) < 2e-12
                assert np.max(abs(raw[:, :, 1] - raw[:, :, 2])) < 2e-12
                assert np.max(abs(bands.sum(axis=2) - den)) < 5e-12
                assert np.max(abs(bands[:, :, 1] - bands[:, :, 2])) < 2e-12
                signal = 2 * raw[:, :, 0] - 1
                prediction = np.array([sum(lft[g] * rgt[g]) for g in groups])
                error = bands[:, :, 0] - (den + signal[:, :, None] * prediction) / 2
                worst = max(worst, np.max(abs(error)))
                fraction = bands.mean(axis=0)[:, 0] / den
                if name == "marked":
                    assert np.max(abs(signal)) == 0
                    assert np.max(abs(fraction - 0.5)) < 2e-11
                else:
                    assert (
                        max(np.diff(fraction[0])) < 0
                        and fraction[0, 1] > 0.5 > fraction[0, 2]
                    )
                    pooled += bands.mean(axis=0)
                    if verbose:
                        print(
                            k,
                            i,
                            "blank",
                            raw[:, 0, 0].mean(),
                            "return share",
                            np.round(fraction, 7),
                        )
        if verbose:
            print("pooled", k, pooled[:, 0] / pooled.sum(axis=1))
    if verbose:
        print(
            "max prediction error", held, "min return gap", gap, "max work error", worst
        )
    assert held < 1e-11 and gap > 0.2 and worst < 3e-12
    return held, gap, worst


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--read-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data, source = read()
    path = HERE / "elastic.json"
    if args.read_only:
        check(data, source, json.loads(path.read_text()))
    else:
        record = collect(
            data,
            source,
            args.ldc.resolve(),
            None if args.archive_only else args.manifest,
        )
        check(data, source, record)
        if args.write:
            with path.open("x") as f:
                json.dump(record, f, separators=(",", ":"))
                f.write("\n")
        elif json.loads(path.read_text()) != record:
            raise SystemExit("Elastic observations differ")
