"""Cross-check observer conclusions under local gauges and deliberate omissions."""

from pathlib import Path
import sys, json
import numpy as np
from .forecast import read, WIDTH, FINE, Z
from .rigid import rigidity, separation
from ..replay import load, observer, require


def align(lab, neighbors):
    # Rotate each home independently by a multiple of pi/2. Keep the
    # rotations exactly on the same measurement grid.
    n = len(neighbors)
    a = 1j ** ((np.arange(n) * 19 + 3) % 4)
    link = a[:, None] / a[neighbors]
    factors = np.column_stack([a, np.tile(a[:, None], (1, 3)), link, link])
    copy = lab.copy()
    c = copy[:, :, -20:-10] + 1j * copy[:, :, -10:]
    c *= factors
    copy[:, :, -20:-10] = c.real
    copy[:, :, -10:] = c.imag
    raw = copy[:, :, : -WIDTH + 1]
    change = 1 + np.arange(n) % 5
    raw[:] = np.where(raw, raw * change[:, None] + (13 * change)[:, None], 0)
    return copy


def check_derivative():
    rng = np.random.default_rng(4031)
    left, right = rng.normal(size=(2, 2, 500)) + 1j * rng.normal(size=(2, 2, 500))
    z = np.exp(1j * rng.normal(size=(2, 500)))

    def transport(e):
        v = z * np.exp(1j * e)
        return np.stack([right * v.conj(), left * v])

    h = 1e-5
    y = transport(0.0)
    deriv = (transport(h) - transport(-h)) / (2 * h)
    pred = (abs(right) ** 2 - abs(left) ** 2) / 5
    obs = (1j * (deriv * y.conj()).sum(0)).real / 5
    require(np.max(abs(pred - obs)) < 1e-8, "variation")


def obstruction(lab, near):
    # A stable zero of the covariant spatial difference must be consistent
    # even around each closed walk. Grow a tree and test every cotree edge.
    n = len(near)
    stamp = lab[:, :, -WIDTH]
    arr = lab[stamp.argsort(axis=0)[1:], np.arange(n), -20:] / FINE
    z = arr[:, :, 7:10] + 1j * arr[:, :, 17:20]
    path = np.ones((len(arr), n), complex)
    dist = np.zeros(n, int)
    tree = [0]
    for i in tree:
        for k, j in enumerate(near[i]):
            if j in tree:
                continue
            tree.append(j)
            path[:, j] = path[:, i] * z[:, i, k].conj()
            dist[j] = dist[i] + 1
    require(len(tree) == n, "components")
    # Each path has at most 2*max(dist)+1 measured links. Use the same
    # absolute error bound including each shared prefix twice.
    length = int(2 * dist.max() + 1)
    tol = (1 + Z) ** length - 1 + 1e-9
    loop = path[:, near] * z * path[:, :, None].conj()
    per = np.max(abs(loop - 1), axis=(1, 2))
    bound = np.maximum(per - tol, 0.0)
    return dict(
        rows=len(arr),
        nontrivial=int(sum(bound > 0)),
        least=float(bound.min()),
        # Conservative squared spatial difference for arbitrary unit vectors
        # by walking from their maximum amplitude to this loop and back.
        spatial_floor=float(((bound.min() / (length + 2 * dist.max())) ** 2) / n),
    )


def runcheck(folder):
    check_derivative()
    data = {}
    for name in ("spindle", "loom"):
        d = Path(folder) / name
        for f in sorted(d.glob("*_linked")):
            sample = load(f)
            n = len(sample[0]["faces"])
            info, tape, *_ = observer.delivered(*sample, who=0, corner_bundle=True)
            a, _ = read(info, tape, name, "linked")
            if not a["available"]:
                continue
            lab = tape["lab"]
            near = np.asarray(info["neighbors"])
            alt = align(lab, near)
            a2, _ = read(info, dict(tape, lab=alt), name, "linked")
            require(a.keys() == a2.keys(), "missing")
            for k, v in a.items():
                require(np.allclose(v, a2[k], atol=1e-10, rtol=0), "rotation " + k)
            # Failure must be visible if the last wave readout is changed.
            broken = lab.copy()
            stamp = lab[:, 0, -WIDTH]
            broken[stamp.argmax(), 0, -20] += FINE
            try:
                read(info, dict(tape, lab=broken), name, "linked")
            except ArithmeticError as e:
                require(str(e) == "wave equation", "wrong failure")
            else:
                raise ValueError("missed alteration")
            if a["joint"]:
                score = obstruction(lab, near)
                profile = rigidity(lab, near)
                rotated = rigidity(alt, near)
                for key in profile:
                    require(abs(profile[key] - rotated[key]) < 1e-13, "profile")
                score["fixed_profile"] = profile
                score["stationary"] = separation(lab, near)
                require(
                    score["stationary"] == separation(alt, near), "phase differences"
                )
                print(name, f.name, score, flush=True)
                data[name + f.name] = score
    (Path(folder) / "gauge.json").write_text(
        json.dumps(data, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    for panel in sys.argv[1:]:
        runcheck(panel)
