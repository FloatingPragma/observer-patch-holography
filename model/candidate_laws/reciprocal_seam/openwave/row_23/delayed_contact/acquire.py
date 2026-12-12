"""Three c1 comparisons on a coherent incident wave. Direct propagation of every word."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "pair_response"
sys.path.insert(0, str(PAIR))
import measure  # noqa: E402
import modes  # noqa: E402

sys.path.pop(0)

DIV = 10**12
COUNT = 256
WITNESSES = [0, 17, 53, 160]
J = measure.J
BITS = np.array([0, 0, 1])
CHARGE = np.array([0, 1, 0, 1])
PHASES = np.array([1, -1, -1j, 1j])


def counts(a):
    return np.rint(a * DIV).astype(np.int64).tolist()


def start(f, v):
    return (
        f.mode_kick(v)
        / f.w
        * (f.Om - 0.5j * f.h * f.w)
        / np.sqrt(2 * measure.KAPPA * f.Om)
    )


def advance(inst, i, phases, waves, charges, steps):
    """In the dressed basis free evolution is W(-d) R W(d) and the static phase."""
    f = inst.f
    shift = np.asarray(charges)[..., None] * inst.alpha[:, i]
    duration = np.asarray(steps)[..., None]
    rotation = np.exp(-1j * duration * f.phi)
    phase = np.sum((waves.conj() * shift).imag, axis=-1)
    out = rotation * (waves + shift)
    phase = phase - np.sum((out.conj() * shift).imag, axis=-1)
    static = f.h * (inst.coulomb[:, i] @ inst.coulomb[:, i]) / (2 * measure.KAPPA)
    coeff = phases * np.exp(1j * (phase - steps * charges**2 * static))
    return coeff, out - shift


def gram(phases, waves):
    x, y = waves[..., :, None, :], waves[..., None, :, :]
    values = np.exp(
        -(abs(x - y) ** 2).sum(axis=-1) / 2 + 1j * (x.conj() * y).sum(axis=-1).imag
    )
    return phases[..., :, None].conj() * phases[..., None, :] * values


def remote(inst, i, receiver, coeff, phase, waves):
    """One more free step. Trace every output word in the actual electric quadrature."""
    f = inst.f
    lift = (f.C @ (f.U / f.sA[:, None])) * np.sqrt(measure.KAPPA / (2 * f.Om))
    result = np.zeros(len(phase), dtype=complex)
    for b, q in enumerate(BITS):
        c, out = advance(inst, i, phase, waves, np.array([q] * 4), 1)
        entries = gram(c, out)
        v = out @ lift[receiver]
        matrix = entries * (
            v.conj()[..., :, None] + v[..., None, :] + q * inst.kicks[receiver, i]
        )
        result += np.einsum("i,nij,j->n", coeff[b].conj(), matrix, coeff[b])
    assert np.max(abs(result.imag)) < 1e-11
    return counts(result.real)


def run(inst, i, signal, width, receiver):
    # A recorded unchanged word is the initial input. Coalesce histories only
    # if both free intervals had identical electric and magnetic displacement.
    coeff = np.zeros((3, 4), complex)
    for u in range(3):
        for v in range(3):
            coeff[v, 2 * BITS[u] + BITS[v]] += J[v, u] * J[u, 1]
    initial = start(inst.f, signal)
    c, out = advance(inst, i, 1, initial, np.array([0, 0, 1, 1]), width)
    c, out = advance(inst, i, c, out, CHARGE, np.arange(COUNT)[:, None])
    grams = gram(c, out)
    copied = grams * (CHARGE[:, None] == CHARGE[None, :])

    def pop(coeff, entries):
        p = np.einsum("fi,nij,fj->fn", coeff.conj(), entries, coeff)
        assert np.max(abs(p.imag)) < 1e-12
        assert np.min(p.real) >= -1e-12 and np.max(p.real) <= 1 + 1e-12
        assert np.max(abs(p.sum(axis=0) - 1)) < 1e-11
        return p[2].real

    before = pop(coeff, grams)
    assert np.ptp(before) < 1e-11
    hit, witness = [], []
    if receiver is not None:
        witness.append(remote(inst, i, receiver, coeff, c[WITNESSES], out[WITNESSES]))
    for turn in PHASES:
        after = J @ np.diag([1, 1, turn]) @ coeff
        hit.append(pop(after, grams))
        marked = pop(after, copied)
        assert np.ptp(marked) < 1e-11
        if receiver is not None:
            witness.append(
                remote(inst, i, receiver, after, c[WITNESSES], out[WITNESSES])
            )
    return dict(
        no_last=counts(before[0]),
        marked=counts(marked[0]),
        final=counts(np.array(hit).T),
        next_seam=witness,
    )


def collect(ldc, manifest):
    f, pairs, source = measure.preparation(ldc, manifest)
    main = json.loads((PAIR / "readings.json").read_text())
    assert all(main[k] == v for k, v in json.loads(json.dumps(source)).items())
    inst = measure.Instrument(f, pairs)
    templates, check = modes.templates(inst)
    optics = json.loads((PAIR / "modes.json").read_text())
    assert optics["modes"] == check
    data = dict(
        inputs={x: measure.sha(PAIR / x) for x in ("readings.json", "modes.json")},
        design_sha256=measure.sha(HERE / "DESIGN.md"),
        manifest_sha256=source["manifest_sha256"],
        divisions=DIV,
        signs=[-1, 1],
        final_turns=["0", "pi", "pi/2", "-pi/2"],
        witness_delays=WITNESSES,
        pairs=[],
    )
    for i, p in enumerate(pairs):
        pulse = f.classical(inst.kicks[:, i], 2, watch=np.arange(f.chart.S))[0][1]
        watch = min(
            (k for k, r in enumerate(pulse) if k != p["seam"] and abs(r) > 1e-9),
            key=lambda k: optics["seams"][k],
        )
        item = dict(
            owners=list(p["owners"]),
            seam=p["seam"],
            receiver=optics["seams"][watch],
            pulse=counts(pulse[watch]),
            drives=[],
        )
        for mode in (0, 1):
            incident = templates[:, mode]
            assert np.max(abs(inst.f.Gm.T @ incident)) < 1e-12
            track = f.classical(incident, COUNT + 1, watch=[p["seam"]])[0][:, 0]
            rows = []
            for width in (1, 2):
                rows.append(
                    dict(
                        width=width,
                        signs=[
                            run(
                                inst,
                                i,
                                s * incident,
                                width,
                                watch if mode == 0 else None,
                            )
                            for s in (-1, 1)
                        ],
                    )
                )
            item["drives"].append(dict(mode=mode, track=counts(track), runs=rows))
        data["pairs"].append(item)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = collect(args.ldc.resolve(), None if args.archive_only else args.manifest)
    path = HERE / "records.json"
    if args.write:
        with path.open("x") as f:
            json.dump(data, f, separators=(",", ":"))
            f.write("\n")
    elif data != json.loads(path.read_text()):
        raise SystemExit("Delayed response records differ")
    print(
        "Replayed three pairs, two waves, two pulse widths, both signs and four final settings."
    )
