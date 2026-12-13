"""Check the incident field in the independent Collider. No joint kernel assumed."""

from pathlib import Path
import subprocess
import sys

import numpy as np

from .vacuum import H, modes


def main():
    ldc = (
        Path(__file__).resolve().parents[6]
        / "large-defect-collider/science/sphere_light"
    )
    sys.path.insert(0, str(ldc))
    import chart
    import light

    data = chart.load_wiring(
        subprocess.check_output(["node", str(ldc / "export_wiring.mjs"), "1"])
    )
    c = chart.build(data)
    native, support, wires, areas, _, _, lift, rot, base = modes()
    assert int(c.seed) == 2026120113 and c.S == len(native.seams) == 105
    raw = [(int(a), int(b)) for a, b in zip(c.seam_a, c.seam_b, strict=True)]
    ordered = [tuple(sorted(e)) for e in raw]
    idx = [ordered.index(e) for e in native.seams]
    signs = np.array([1 if raw[i] == ordered[i] else -1 for i in idx])
    # Put LDC's face operator in the research chart's seam orientations.
    curl = signs[:, None] * c.C.toarray()[idx]
    hcurl = H * curl
    k = H**2 * (wires / areas) @ wires.T
    np.testing.assert_allclose((hcurl / c.area()) @ hcurl.T, k, atol=1e-13, rtol=0)
    fields = np.column_stack([base, lift.real, np.zeros_like(lift)])
    delta = lift * (1 - 1 / rot)
    target = np.column_stack([np.zeros_like(base), delta.real, delta.imag])
    b = np.linalg.lstsq(hcurl, target, rcond=None)[0]
    np.testing.assert_allclose(hcurl @ b, target, atol=1e-13, rtol=0)
    e = np.empty_like(fields)
    e[idx] = signs[:, None] * fields
    stepper = light.Stepper(c)
    prev = base
    current = base - k @ base
    errors = []
    for t in range(1, 9):
        stepper.step(e, b)
        z = lift * rot**t
        expected = np.column_stack([current, z.real, z.imag])
        errors.append(float(np.max(abs(signs[:, None] * e[idx] - expected))))
        prev, current = current, 2 * current - k @ current - prev
    assert max(errors) < 1e-12 and len(support) == 3
    print(
        "Eight counts on 105 seams, mean and 26 complex input columns. Max error",
        max(errors),
    )


if __name__ == "__main__":
    main()
