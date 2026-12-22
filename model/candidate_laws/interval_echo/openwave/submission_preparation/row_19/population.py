"""Independent reductions of the clock-source population and its SPARC comparison."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, log, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
BASE = runpy.run_path(str(HERE / "replay.py"))


def read(path):
    return json.loads(path.read_bytes())


def source_probabilities(data):
    assert data["schedule"] == [8, 1, 2, 4, 16, 2] and data["width"] == 3
    p = []
    for q in data["schedule"]:
        if q == 1:
            suppression = Q(1)
        elif q > 7:
            suppression = 0
        else:
            space = 2 ** (q - 1).bit_length()
            continuation = (1 - (1 - Q(q, space)) ** 12) / q
            suppression = sum(
                Q(comb(2 * k, k), (2 * k - 1) * 4**k) * continuation ** (2 * k - 1)
                for k in range(1, 7)
            )
        p.extend([Q(1, 2)] * (q - 1))
        p.append((1 - Q(suppression)) / 2)
    assert list(map(str, p)) == data["traveller_probability"]
    # One polynomial gives unconditional total action directly.
    law = Counter({0: Q(1)})
    for rate in p:
        following = Counter()
        for i, mass in law.items():
            for step, prob in enumerate((1 - rate, rate / 2, rate / 2)):
                if prob:
                    following[i + step] += mass * prob
        law = following
    assert (
        sum(law.values()) == 1 and sum(i * w for i, w in law.items()) == 3 * sum(p) / 2
    )
    central = [
        min(i for i in law if sum(v for n, v in law.items() if n <= i) >= a)
        for a in (Q(1, 40), Q(39, 40))
    ]
    assert data["predicted"] == {
        "mean_ordinary": str(sum(p)),
        "mean_coincidence": str(sum(p) / 2),
        "mean_total": str(3 * sum(p) / 2),
        "total_central_95": central,
    }
    return law


def panel_counts(panel, law, level, native):
    rows = panel["raw"]
    assert len(rows) == 96
    def cb(n):
        return sqrt(log(2400) / (2 * n))
    n = c = flips = 0
    masses = Counter()
    for j, row in enumerate(rows):
        assert row["seed"] == 19040000 + 1000 * level + j
        t, h = row["traveller"], row["home"]
        assert len(t) == len(h) == 33 and set(t + h) <= {"0", "1"}
        ni = t.count("1")
        ci = sum(x == y == "1" for x, y in zip(t, h, strict=True))
        n += ni
        c += ci
        masses[ni + ci] += 1
        flips += sum(x != y for x, y in zip("0" + h[:-1], h, strict=True))
    s = panel["summary"]
    assert (n, c, flips, len(rows) * 33) == (
        s["ordinary"],
        s["coincidences"],
        s["home_flips"],
        s["home_services"],
    )
    assert abs(flips / s["home_services"] - (0.5 if native else 0.25)) <= cb(
        s["home_services"]
    )
    if native:
        assert abs(c / n - 0.5) <= cb(n)
        discrepancy = max(
            abs(
                sum(k for j, k in masses.items() if j <= i) / len(rows)
                - float(sum(v for j, v in law.items() if j <= i))
            )
            for i in set(law) | set(masses)
        )
        assert (
            discrepancy <= cb(len(rows))
            and abs(discrepancy - s["cdf_distance"]) < 1e-14
        )
    return n, c


def mass(tickets):
    return BASE["mass_lengths"](
        tickets["emission"],
        tickets["reception"],
        tickets["release_radius"],
        Q(2),
        Q(4),
        Q(1, 2**44),
    )


def exterior(data, law):
    ext = data["exterior"]
    gains = [q / Q(ext["ordinary_mass"]) for q in mass(ext["calibration"])]
    assert list(map(str, gains)) == ext["gains"]
    assert [s["count"] for s in ext["records"]] == sorted(law)
    errors = [Q(0), Q(0)]
    for row in ext["records"]:
        n = row["count"]
        assert Q(row["probability"]) == law[n]
        for i, val in enumerate(mass(row["read"])):
            errors[i] = max(errors[i], abs(val - gains[i] * n / 33))
    assert list(map(float, errors)) == ext["max_errors"] and max(errors) < Q(1, 10**8)
    arm = ext["blind"]
    assert (arm["ordinary"], arm["coincidence"]) == (16, 8)
    for g, stock, measured in zip(gains, (16, 24), mass(arm["read"]), strict=True):
        assert abs(g * stock / 33 - measured) < Q(1, 10**8)
    return gains


def correlation(packet, data, gains):
    assert (
        packet["source_receipt_sha256"]
        == sha256((DATA / "source_population.json").read_bytes()).hexdigest()
    )
    # Number of ways to place the traveller's n successes against k home
    # posts. The forward convolution instead places k home successes.
    pgf = [1]
    normal = 1
    centre = Q(0)
    observed = services = 0
    for p in data["panels"]:
        for row in p["native"]["raw"]:
            t, h = row["traveller"], row["home"]
            n, k = t.count("1"), h.count("1")
            normal *= comb(33, n)
            observed += sum(x == y == "1" for x, y in zip(t, h, strict=True))
            services += 33
            centre += Q(n * k, 33)
            terms = [
                (i, comb(k, i) * comb(33 - k, n - i))
                for i in range(max(0, n + k - 33), min(n, k) + 1)
            ]
            after = [0] * (len(pgf) + terms[-1][0])
            for i, w in terms:
                for j, old in enumerate(pgf):
                    after[i + j] += w * old
            pgf = after
    assert sum(pgf) == normal
    d = packet["conditional"]
    assert (
        observed == d["observed"]
        and centre == Q(d["mean"])
        and services == d["services"]
        and (observed - centre) / services == Q(d["observed_connected_rate"])
    )
    assert Q(sum(i * i * w for i, w in enumerate(pgf)), normal) - centre**2 == Q(
        d["variance"]
    )
    tail = Q(
        sum(w for i, w in enumerate(pgf) if abs(i - centre) >= abs(observed - centre)),
        normal,
    )
    assert abs(float(tail) - d["two_sided_tail"]) < 1e-14
    cum = 0
    cut = []
    for i, w in enumerate(pgf):
        cum += w
        if len(cut) == 0 and cum * 200 >= normal:
            cut.append(i)
        if len(cut) == 1 and cum * 200 >= 199 * normal:
            cut.append(i)
    assert cut == d["central_99"]
    p = packet["matched"]
    words = p["words"]
    assert Counter(words) == {"00": 12, "01": 10, "10": 3, "11": 8}
    self_post, home = [Q(sum(w[i] == "1" for w in words), 33) for i in (0, 1)]
    assert list(map(str, (self_post, home))) == p["singles"]
    weights = list(map(Q, p["product_address_weights"]))
    for word, count in Counter(words).items():
        w = (self_post if word[0] == "1" else 1 - self_post) * (
            home if word[1] == "1" else 1 - home
        )
        assert all(
            x == w / count for x, y in zip(weights, words, strict=True) if y == word
        )
    extra = Q(words.count("11"), 33) - self_post * home
    assert extra == Q(2, 33) and Q(p["excess_fraction_of_native_coincidence"]) == Q(
        1, 4
    )
    assert (
        abs(
            float(extra) * log(5 / 16) - p["modular_contrasts_reference_and_product"][0]
        )
        < 1e-13
    )
    assert abs(p["modular_contrasts_reference_and_product"][1]) < 1e-13
    for arm in ("coupled", "optically_blind"):
        for role, c in (
            ("product", self_post * home),
            ("native", Q(words.count("11"), 33)),
        ):
            for i, x in enumerate(mass(p["readings"][role][arm])):
                amount = (
                    self_post if i == 0 and arm == "optically_blind" else self_post + c
                )
                assert abs(x - gains[i] * amount) < Q(1, 10**8)
        x, y = [mass(p["readings"][k][arm]) for k in ("product", "native")]
        assert [float(b - a) for a, b in zip(x, y, strict=True)] == p[
            "mass_length_difference"
        ][arm]
    return observed, centre, cut


def apertures(data):
    left = (Q(2), Q(1, 3), 0, Q(1))
    right = (0, Q(3, 4), Q(5), Q(1, 2))
    scores = {}
    for b in product((0, 1), repeat=4):
        weighted = [
            sum(w * s for w, s in zip(weights, b, strict=True)) - sum(weights) / 2
            for weights in (left, right)
        ]
        scores["".join(map(str, b))] = weighted[0] * weighted[1]
    a = data["apertures"]
    assert set(a["counts"]) == scores.keys() and sum(a["counts"].values()) == 32768
    exact = sum(scores.values()) / 16
    measured = sum(a["counts"][k] * v for k, v in scores.items()) / 32768
    assert exact == Q(a["exact"]["covariance"]) == Q(3, 16) and measured == Q(
        a["centered_mean"]
    )
    radius = float(max(scores.values()) - min(scores.values())) * sqrt(
        log(200) / (2 * 32768)
    )
    assert (
        abs(float(measured - exact)) < radius and abs(a["halfwidth"] - radius) < 1e-13
    )


def galaxy_test(packet):
    galaxies, geo = BASE["read_catalogue"]()
    assert Q(packet["total_multiplier"]) == Q(3, 2) and Q(
        packet["source_to_ordinary_by_expectation"]
    ) == Q(1, 2)
    assert set(galaxies) == set(packet["galaxies"])
    for fn in ("table1.dat", "table2.dat"):
        assert (
            sha256((DATA / fn).read_bytes()).hexdigest() == packet["table_sha256"][fn]
        )
    counts = Counter()
    excluded = Counter()
    for name, rings in galaxies.items():
        row = packet["galaxies"][name]
        assert row["rings"] == [r.line for r in rings]
        for err in (2, 5):
            passing = []
            for r in rings:
                pred = Q(3, 2) * BASE["dot"](r.template, (Q(1), Q(1, 2), Q(7, 10)))
                if (
                    max(0, r.speed - err * r.error) ** 2
                    <= pred
                    <= (r.speed + err * r.error) ** 2
                ):
                    passing.append(r.line)
            assert row["nominal_passing"][str(err)] == passing
            counts[f"rings_at_{err}"] += len(passing)
            counts[f"galaxies_at_{err}"] += len(passing) == len(rings)
        for extra in (0, 10):
            constraints = BASE["constraints"](
                rings, "counted_collar", 5, extra, geo[name], Q(3, 2)
            )
            excluded[str(extra)] += (
                BASE["validate"](constraints, row["envelope"][str(extra)]) == "excluded"
            )
    result = {
        "galaxies": len(galaxies),
        "rings": sum(map(len, galaxies.values())),
        "nominal_passing": dict(counts),
        "envelope_excluded": dict(excluded),
    }
    assert result == packet["counts"]
    return result


def main():
    packet = read(DATA / "source_population.json")
    law = source_probabilities(packet)
    total_n = total_c = 0
    assert [p["cells"] for p in packet["panels"]] == [20, 80, 320]
    for level, panel in enumerate(packet["panels"]):
        n, c = panel_counts(panel["native"], law, level, True)
        total_n += n
        total_c += c
        panel_counts(panel["changed"], law, level, False)
    gains = exterior(packet, law)
    apertures(packet)
    obs, mean, limits = correlation(
        read(DATA / "publication_correlation.json"), packet, gains
    )
    assert total_c == obs
    print(
        f"Independent home posts: {total_c} double posts on {total_n} ordinary posts. Matched-singles null gives {float(mean):.4f}, exact central 99% {limits}."
    )
    print(
        f"Prepared source: 2 of 8 coincidences above the same-marginal baseline; excess exterior mass length 1/66. Verified all {len(law)} supported total action counts."
    )
    print(
        json.dumps(
            galaxy_test(read(DATA / "publication_galaxies.json")), sort_keys=True
        )
    )


if __name__ == "__main__":
    main()
