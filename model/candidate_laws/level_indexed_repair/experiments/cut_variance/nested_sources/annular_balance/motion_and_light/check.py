"""Independent source, motion, and light calculations on known profiles."""

from argparse import ArgumentParser
import json
from math import asin, isclose, pi, sin
from pathlib import Path

HERE = Path(__file__).resolve().parent


def integrate(f, x, y, steps):
    """Composite Simpson rule, including both endpoints."""
    assert steps > 0 and steps % 2 == 0
    h = (y - x) / steps
    value = f(x) + f(y)
    for i in range(1, steps):
        value += (4 if i % 2 else 2) * f(x + i * h)
    return h * value / 3


def check(spatial, temporal, steps):
    # Control units fix G and the source-to-entropy gain at one.
    point, components = spatial
    a, b, c = 1., 2., 4.
    u = a * (c*c - b*b) / (b * (c*c - a*a))
    v = c * (b*b - a*a) / (b * (c*c - a*a))
    peak = (b*b - a*a) * (c*c - b*b) / (2*b*(c*c-a*a))
    max_r = 3*c

    def source_reading(radius):
        def weighted_density(r):
            density = sum(3*m*s*s*r*r/(r*r+s*s)**2.5 for m, s in components)
            return (radius*radius-r*r)/(2*radius) * density
        return point*radius/2 + integrate(weighted_density, 0., radius, steps)

    def enclosed(profile, r):
        central, plummer = profile
        return central + sum(m*r**3/(r*r+s*s)**1.5 for m, s in plummer)

    # Project the Weyl potential from the specified components. The deprojection
    # sees only its analytic excess surface density, with no enclosed-mass input.
    optical_point = (point + temporal[0])/2
    optical_masses = {}
    for mass, scale in (*components, *temporal[1]):
        optical_masses[scale] = optical_masses.get(scale, 0.) + mass/2

    def optical_enclosed(r, limited=False):
        # sin(theta)=0 corresponds to infinite projected radius.
        def shear(theta):
            z = sin(theta)**2
            return optical_point*z/(pi*r*r) + sum(
                m*r*r*z/(pi*(r*r+s*s*z)**2) for s, m in optical_masses.items()
            )
        start = asin(r/max_r) if limited else 0.
        return 4*r*r*integrate(shear, start, pi/2, steps)

    # Integrate each motion and shear band separately. Their independent
    # source prediction uses only the B readings at this band's two endpoints.
    balance = {r: source_reading(r) for r in (a, b, c)}
    mass_bound = abs(optical_point) + sum(abs(m) for m in optical_masses.values())
    bands = {}
    for name, lo, hi in (("inner", a, b), ("outer", b, c)):
        def mean(reader):
            return integrate(lambda r: 2*r*reader(r), lo, hi, steps)/(hi*hi-lo*lo)

        source_band = 2*(hi*balance[hi] - lo*balance[lo])/(hi*hi-lo*lo)
        motion_band = mean(lambda r: enclosed(temporal, r))
        optical_band = mean(optical_enclosed)
        truncated_band = mean(lambda r: optical_enclosed(r, limited=True))
        angle = asin(hi/max_r)
        # The missing angular integral of |shear| is bounded at the largest
        # radius in this band by the integral of the point-mass envelope.
        band_tail = mass_bound*(2*angle - sin(2*angle))/pi
        predicted_optical = (source_band + motion_band)/2
        assert isclose(optical_band, predicted_optical, rel_tol=0., abs_tol=2.e-7)
        assert abs(optical_band-truncated_band) <= band_tail + 1.e-9
        assert abs(2*truncated_band-motion_band-source_band) <= 2*band_tail + 2.e-7
        bands[name] = dict(sourceFromEndpointBalances=source_band, motion=motion_band,
                           predictedOptical=predicted_optical, optical=optical_band,
                           truncatedOptical=truncated_band, opticalTailBound=band_tail)

    def contrast(key):
        return bands["inner"][key] - bands["outer"][key]

    entropy = balance[b] - u*balance[a] - v*balance[c]
    motion, optical, truncated = map(contrast, ("motion", "optical", "truncatedOptical"))
    # Retain the published conservative contrast allowance.
    tail = 2*bands["outer"]["opticalTailBound"]
    assert abs(optical-truncated) <= tail + 1.e-9
    predicted = entropy / peak
    assert isclose(predicted, contrast("sourceFromEndpointBalances"), rel_tol=0., abs_tol=2.e-7)
    assert isclose(predicted, 2*optical-motion, abs_tol=2.e-7)
    result = dict(entropy=entropy, predicted=predicted, motion=motion, optical=optical,
                  truncatedOptical=truncated, opticalTailBound=tail, bands=bands,
                  endpointBalances={str(int(r)): value for r, value in balance.items()})
    if spatial == temporal:
        assert isclose(motion, optical, abs_tol=2.e-7)
    else:
        # Forecast the optical contrast without using a shear data point.
        result["predictedOptical"] = (predicted + motion)/2
        assert isclose(result["predictedOptical"], optical, abs_tol=2.e-7)
        # An additional pointwise optical check at a radius away from all three edges.
        held = 1.5
        result["heldRadius"] = held
        result["heldOptical"] = optical_enclosed(held)
        result["heldPredictedOptical"] = (enclosed(temporal, held) + enclosed(spatial, held))/2
        assert isclose(result["heldPredictedOptical"], result["heldOptical"], abs_tol=2.e-7)
        assert abs(2*truncated-motion-predicted) <= 2*tail + 2.e-7
    return result


def checked(spatial, temporal):
    coarse = check(spatial, temporal, 128)
    fine = check(spatial, temporal, 256)
    def converged(x, y):
        if isinstance(y, dict):
            assert x.keys() == y.keys()
            return {k: converged(x[k], v) for k, v in y.items()}
        assert abs(x-y) < 2.e-7
        return round(y, 8)

    return converged(coarse, fine)


def main():
    inputs = {
        "compactMassOnly": (1., ()),
        "extendedGain": (0., ((1., 2.),)),
        "extendedLoss": (0., ((-1., 2.),)),
        "redistribution": (0., ((1., 1.), (-1., 3.))),
        "sameRedistributionWithCentralMass": (7., ((1., 1.), (-1., 3.))),
    }
    out = {name: checked(profile, profile) for name, profile in inputs.items()}
    assert out["compactMassOnly"]["motion"] == 0
    # The central source is fully visible in BOTH bands, despite a zero contrast.
    for band in ("inner", "outer"):
        for key in ("sourceFromEndpointBalances", "motion", "optical"):
            assert out["compactMassOnly"]["bands"][band][key] == 1.
            assert out["extendedGain"]["bands"][band][key] == -out["extendedLoss"]["bands"][band][key]
            shifted = out["sameRedistributionWithCentralMass"]["bands"][band][key]
            assert abs(shifted-out["redistribution"]["bands"][band][key]-7.) < 2.e-7
    assert out["extendedGain"]["motion"] < 0 < out["extendedLoss"]["motion"]
    for k in ("entropy", "predicted", "motion", "optical"):
        assert abs(out["redistribution"][k] - out["sameRedistributionWithCentralMass"][k]) < 2.e-7
    assert abs(1.1*out["extendedLoss"]["optical"] - out["extendedLoss"]["predicted"]) > .01
    # Same spatial potential, opposite and redistributed temporal sources.
    # Exchanging their optical measurements must visibly fail the held prediction.
    spatial = inputs["extendedLoss"]
    slip = {name: checked(spatial, inputs[name]) for name in ("extendedGain", "redistribution")}
    first, second = slip.values()
    assert first["predicted"] == second["predicted"] == out["extendedLoss"]["predicted"]
    assert first["optical"] == first["heldOptical"] == 0
    assert abs(first["motion"]-second["motion"]) > .3
    for observed, swapped in ((first, second), (second, first)):
        assert abs(observed["optical"]-swapped["predictedOptical"]) > .1
        assert abs(observed["heldOptical"]-swapped["heldPredictedOptical"]) > .1
    for band in ("inner", "outer"):
        f, s = first["bands"][band], second["bands"][band]
        assert f["sourceFromEndpointBalances"] == s["sourceFromEndpointBalances"]
        assert f["optical"] == 0.
        assert abs(f["predictedOptical"]-s["optical"]) > .01
        assert abs(s["predictedOptical"]-f["optical"]) > .01
    out["fixedSpatialLossWithSlip"] = slip
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    out = main()
    path = HERE / "controls.json"
    if args.record:
        path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n")
    assert out == json.loads(path.read_text())
    print("Verified both shell means and their contrast against independent motion, shear and source controls.")
