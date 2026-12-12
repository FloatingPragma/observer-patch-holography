"""Weak phase directions inferred from return probabilities on a three-owner aperture."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RER = LAW.parents[2]
sys.path.insert(0, str(RER))
from model.experiments.joined_seam.current_epoch import oriented_cell_frames  # noqa: E402

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
I2 = np.eye(2)
ANGLES = np.array([1.0, np.sqrt(2.0)])


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def saved(x):
    a = np.round(np.asarray(x).real, 11)
    return np.where(np.abs(a) < 1e-11, 0.0, a).tolist()


def pulses():
    """The signed *material* port operation. No electric weighting of the ports."""
    _, fast = oriented_cell_frames()
    w = np.asarray(fast.evalf(), dtype=float).T
    w /= np.linalg.norm(w, axis=1)[:, None]
    close(w.sum(axis=0), 0)
    close(w.T @ w, 4 * np.eye(3))
    generators = -(I2 + np.einsum("pa,aij->pij", w, SIGMA)) / 2
    close(generators @ generators, -generators)
    # Vacuum is unchanged. Negative and positive exposures, interleaved by port.
    signs = np.tile([-1, 1], 12)
    gates = I2 + (1 - np.exp(-1j * signs * np.pi / 6))[:, None, None] * np.repeat(
        generators, 2, axis=0
    )
    close((gates[1::2] - gates[::2]) / 1j, generators)
    words = gates[:, None].conj().swapaxes(-1, -2) @ gates[None, :]
    return generators, gates, words


def branches(source):
    """Keep the two partner reports. The coin and original writing are orthogonal records."""
    groups = defaultdict(list)
    away, back = {}, {}
    for record in source["trials"]:
        b = record["birth"]
        i, h = b["left"] - 4, b["right"]
        require(i in (0, 1) and h in (4, 5) and i + 4 != h, "weak herald")
        a, r = record["away"], record["back"]
        require(
            (a["left"], a["right"], r["left"], r["right"]) == (0, i + 4, i + 4, 0),
            "exchange changes the stock",
        )
        require(a["amplitudeHalves"] == r["amplitudeHalves"] == 2, "full swap")
        for lookup, t in [(away, a), (back, r)]:
            require(
                lookup.setdefault(i, t["changeThirds"]) == t["changeThirds"],
                "inconsistent shift",
            )
        groups[h].append((b["coin"], i, b["amplitudeHalves"] / 2))
    require(sorted(groups) == [4, 5], "incomplete pair")
    for group in groups.values():
        require(sorted(k for k, _, _ in group) == [0, 1], "missing or duplicate coin")
        close(sum(a * a for _, _, a in group), 0.5)
    fw = np.array([away[0], away[1]], float)
    bw = np.array([back[0], back[1]], float)
    close(fw + bw, 0)
    return groups, fw, bw


def instrument(x, bookings, fw, bw, phase=0.0, marker=False):
    """Two paths of each split and inverse, retaining the occupied end, stock and flux.

    At mid-programme a turn acts at A only, hence acts trivially on A vacant.
    The other probe acts on the A-C link relative to its opening.
    """
    dims = np.broadcast_shapes(bookings.shape[:-2], np.shape(phase))
    records = defaultdict(complex)
    for i, amplitude in enumerate(x):
        for j in range(2):
            # B: idle, turn i through j. B†: stay or exchange.
            stay = amplitude * bookings[..., j, i] / 2
            records["A", j, 0, 0] += stay
            records["C", j, fw[j], 0] += 1j * stay
        # B: exchange. B†: stay or exchange back using the actual reverse shift.
        via = amplitude * np.exp(1j * phase * fw[i]) / 2
        records["C", i, fw[i], int(marker)] -= 1j * via
        records["A", i, fw[i] + bw[i], int(marker)] += via
    occupied = {end: np.zeros(dims) for end in ("A", "C")}
    for (end, _, _, _), amplitude in records.items():
        occupied[end] += np.abs(amplitude) ** 2
    close(occupied["A"] + occupied["C"], 1)
    return occupied["A"]


def read(group, settings, fw, bw, *, initial=I2, marker=False, phase=0.0):
    return sum(
        2 * a * a * instrument(initial[:, i], settings, fw, bw, phase, marker)
        for _, i, a in group
    )


def gram(probability):
    """The only arguments to the decoder are the 24 by 24 occupied-port frequencies."""
    require(probability.shape == (24, 24), "missing exposure")
    s = (2 * probability - 1).reshape(12, 2, 12, 2)
    return np.einsum("psqt,s,t->pq", s, [-1, 1], [-1, 1])


def infer(pair):
    a, b = map(gram, pair)
    pooled = (a + b) / 2
    vals, v = np.linalg.eigh(pooled)
    close(vals, [0] * 8 + [1, 1, 1, 3])
    basis = v[:, -4:] / np.sqrt(vals[-4:])
    output = []
    for g in [a, b, pooled]:
        close(g, g.T)
        roots, modes = np.linalg.eigh(basis.T @ g @ basis)
        direction = basis @ modes[:, 0]
        # Normalize the nonzero eigenvalue of a rank-one null direction to −1.
        if direction.sum() < 0:
            direction *= -1
        close(roots, [0, 1, 1, 2] if g is not pooled else [1, 1, 1, 1])
        output.append((roots, direction / np.sqrt(2)))
    return output


def panel(groups, settings, fw, bw, initial, generators):
    pair = [read(groups[h], settings, fw, bw, initial=initial) for h in (4, 5)]
    observed = infer(pair)
    result = {}
    lines = []
    for h, p, (roots, direction) in zip((4, 5), pair, observed[:2], strict=True):
        # Use the material pulse calibration only after locating the null.
        turn = np.einsum("p,pij->ij", direction, generators)
        close(np.linalg.eigvalsh(turn), [-1, 0])
        lines.append(turn)
        x = initial[:, groups[h][0][1]]
        close(turn @ x, 0)
        # All four-dimensional Hermitian directions, checked against the raw decoder.
        response = generators @ x
        close(gram(p), (response.conj() @ response.T).real)
        result[str(h)] = dict(
            return_law=saved(p),
            gram_spectrum=saved(roots),
            null_weights=saved(direction),
            matrix_real=saved(turn),
            matrix_imag=saved(turn.imag),
        )
    close(lines[0] + lines[1], -I2)
    result["pooled_spectrum"] = saved(observed[2][0])
    return result, pair


def measure(source):
    groups, fw, bw = branches(source)
    generators, gates, settings = pulses()
    main, pair = panel(groups, settings, fw, bw, I2, generators)
    # Pre-rotate by the positive exposure on A's actual gate to C.
    port = source["gates"][1]["ports"][0]
    tilt = gates[2 * port + 1]
    tilted, _ = panel(groups, settings, fw, bw, tilt, generators)
    marker = [read(groups[h], settings, fw, bw, marker=True) for h in (4, 5)]
    close(np.asarray(marker), 0.5)
    controls = {}
    # A's outward increments from sending its two stocks to C, in raw thirds.
    for name, delta in dict(
        registered=fw,
        swapped=fw[::-1],
        equal_halves=[1.5, 1.5],
        unequal_quarters=[1.5, 4.5],
        opposite=[-1.5, 1.5],
        zero=[0, 0],
    ).items():
        delta = np.array(delta)
        held = {}
        for h, before in zip((4, 5), pair, strict=True):
            after = read(groups[h], settings, delta, -delta)
            close(before, after)
            # Keep the material plate idle, then apply the link phase alone.
            held[str(h)] = saved(read(groups[h], I2, delta, -delta, phase=ANGLES))
        controls[name] = dict(outward=delta.tolist(), phase_returns=held)
    tilted_link = {
        str(h): saved(read(groups[h], I2, fw, bw, initial=tilt, phase=ANGLES))
        for h in (4, 5)
    }
    return dict(
        herald=main,
        tilt=dict(port=port, phase_returns=tilted_link, **tilted),
        path_copy_return=0.5,
        link_angles=saved(ANGLES),
        changed_writes=controls,
    )


def replay(ldc):
    manifest = sha256((LAW / "runs/manifest.json").read_bytes()).hexdigest()
    require(
        manifest == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "release manifest",
    )
    source = json.loads(subprocess.check_output(["node", HERE / "source.mjs", ldc]))
    return dict(manifest_sha256=manifest, source=source, **measure(source))


if __name__ == "__main__":
    args = ArgumentParser()
    args.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    args.add_argument("--write", action="store_true")
    options = args.parse_args()
    result = replay(options.ldc)
    file = HERE / "readings.json"
    data = json.dumps(result, separators=(",", ":")) + "\n"
    if options.write:
        file.write_text(data)
    else:
        require(data == file.read_text(), "new receipt differs")
    print("Pooled", result["herald"]["pooled_spectrum"])
    for h in ("4", "5"):
        row = result["herald"][h]
        print("Partner", h, row["gram_spectrum"], row["matrix_real"])
    print("Held link phase", result["changed_writes"]["registered"])
