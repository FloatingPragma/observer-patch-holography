"""Rebuild the erasure reader from the native faces and the published totals."""

from collections import Counter
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import pytest

from ...archived_laws.fold import frames
from ..janus import network
from . import decode, erasure, law, menu, proof, residuals as study
from .exact import Q, ROOT

DIRECTORY = Path(__file__).parent
AXES = (0, 1, 4, 5, 8, 9)


def face_gram():
    directed = set()
    for face in frames.faces:
        p, q, r = (frames.lean.index(port) for port in face)
        directed.update(((p, q), (q, r), (r, p)))
    assert len(directed) == 60 and all((q, p) in directed for p, q in directed)
    rings = {p: {q for a, q in directed if a == p} for p in range(12)}
    assert all(len(ring) == 5 for ring in rings.values())
    opposite = {}
    for p, ring in rings.items():
        (opposite[p],) = set(range(12)) - {p} - ring - set.union(*(rings[q] for q in ring))
    assert tuple(p for p, q in opposite.items() if p < q) == AXES
    return tuple(
        tuple(Q(1) if p == q else Q(-1) if q == opposite[p]
              else ROOT / 5 if q in rings[p] else -ROOT / 5 for q in range(12))
        for p in range(12)
    )


def det(matrix):
    a, b, c = matrix
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def oracle_settings(gram):
    axes_gram = tuple(tuple(gram[p][q] for q in AXES) for p in AXES)
    for i, j in combinations(range(6), 2):
        assert sum(axes_gram[i][k] * axes_gram[k][j] for k in range(6)) == 2 * axes_gram[i][j]
    for i in range(6):
        assert sum(x * x for x in axes_gram[i]) == 2

    settings = {}
    for size in (3, 5):
        for keep in combinations(AXES, size):
            def weights(t):
                if size == 5:
                    if t in keep:
                        return tuple(Q(int(p == t)) for p in keep)
                    if t not in AXES:
                        # Here port 2 is opposite port 1, including its response on itself.
                        assert gram[t][1] == -1
                        return tuple(-w for w in weights(1))
                    return tuple(gram[t][p] for p in keep)
                minor = tuple(tuple(gram[p][q] for q in keep) for p in keep)
                denominator = det(minor)
                assert denominator > 0
                return tuple(
                    det(tuple(
                        tuple(gram[p][t] if j == c else gram[p][q] for j, q in enumerate(keep))
                        for p in keep
                    )) / denominator
                    for c in range(3)
                )

            a = tuple(5 * w / 16 for w in weights(0))
            b = tuple(5 * w / 16 for w in weights(2))
            c = tuple(-(x + y) for x, y in zip(a, b, strict=True))
            settings[keep] = (
                {p: (Q(), weights(p)) for p in AXES if p not in keep},
                dict(enumerate(((Q(5) / 16, a), (Q(5) / 16, b), (Q(3) / 8, c)))),
            )
    return settings


def decimal(q):
    def ratio(f):
        return Decimal(f.numerator) / Decimal(f.denominator)

    return ratio(q.a) + Decimal(5).sqrt() * ratio(q.b)


@pytest.fixture(scope="module")
def geometry():
    gram = face_gram()
    return gram, oracle_settings(gram)


@pytest.fixture(scope="module")
def totals():
    return study.load_totals(DIRECTORY)


@pytest.fixture(scope="module")
def oracle(geometry):
    _, settings = geometry
    expected = {}
    with localcontext() as ctx:
        ctx.prec = 80
        cutoffs = tuple(Decimal(k).ln() for k in (34560, 720, 1440))
        for campaign in ("erasure", "strong"):
            blocks = json.loads((DIRECTORY / f"{campaign}.json").read_bytes())["blocks"]
            for source, target in ((0, 0), (1, 1), (0, 1)):
                training = {
                    p: Q(2 * blocks[7 * source + i]["counts"][0] - 1280) / 1280
                    for i, p in enumerate(AXES)
                }
                for keep, outputs in settings.items():
                    for kind, by_output in zip(("sharp", "joint"), outputs, strict=True):
                        for index, (offset, weights) in by_output.items():
                            prediction = offset + sum(training[p] * w for p, w in zip(keep, weights, strict=True))
                            if kind == "sharp":
                                a, b = blocks[7 * target + AXES.index(index)]["counts"]
                                held = Q(a - b) / 1280
                                h = 2
                            else:
                                held = Q(blocks[7 * target + 6]["counts"][index]) / 1280
                                h = 1
                            r = prediction - held
                            # Each term comes from an individual outcome mapped over its full range.
                            ranges = [abs(2 * w) for w in weights] + [Q(h)]
                            squared = sum(w * w for w in ranges)
                            total = sum(ranges)
                            propagated = total * total
                            t = r * r * 2560 / squared
                            t_propagated = r * r * 2560 / propagated
                            distances = tuple(
                                decimal(value) - cutoff
                                for value, cutoff in zip((t, t_propagated, t_propagated), cutoffs, strict=True)
                            )
                            assert min(map(abs, distances)) > Decimal("1e-60")
                            key = campaign, (source, target), keep, kind, index
                            expected[key] = (offset, weights, prediction, held, h, r, squared, propagated,
                                             t, t_propagated, tuple(d > 0 for d in distances))
    assert len(expected) == 864
    return expected


def reading_key(row):
    estimate = row.prediction
    output = AXES[estimate.index] if estimate.kind == "sharp" else estimate.index
    return (*row.key[:2], tuple(AXES[i] for i in row.keep), estimate.kind, output)


def verify_rows(rows, oracle):
    assert Counter(map(reading_key, rows)) == Counter(oracle.keys())
    for row in rows:
        key = reading_key(row)
        p = row.prediction
        assert (p.offset, p.weights, p.value, row.observed, row.h, row.residual, row.squared_range,
                row.propagated, row.statistic, row.propagated_statistic,
                tuple(row.decision(m) for m in ("direct", "historical", "equal_budget"))
                ) == oracle[key], f"oracle mismatch on {key}"


def test_all_residuals(totals, oracle, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Residual analysis called a book generator")

    monkeypatch.setattr(law, "settle", forbidden)
    monkeypatch.setattr(erasure, "survey", forbidden)
    monkeypatch.setattr(law, "ticket", forbidden)
    rows, history = study.reconstruct(totals)
    verify_rows(rows, oracle)
    assert sum(row.batches[0] == row.batches[1] for row in rows) == 576
    for method, argument in study.LOG_ARGUMENTS.items():
        lower, upper = study.log_bounds(argument, 16)
        for row in rows:
            statistic = row.statistic if method == "direct" else row.propagated_statistic
            assert statistic > upper or statistic <= lower
    for campaign, counts in totals.items():
        published = tuple(map(decode.values, counts))
        for source, target in ((0, 0), (1, 1), (0, 1)):
            for size in (3, 5):
                group = [r for r in rows if r.campaign == campaign and r.batches == (source, target)
                         and len(r.keep) == size]
                old = {(kind, keep, index): err > bound for kind, keep, index, err, bound in
                       decode.residuals(published[source][0], published[target], size)}
                assert old == {(r.prediction.kind, r.keep, r.prediction.index): r.decision("historical")
                               for r in group}
        assert history[campaign]["untouched"] == [list(range(6))] * 2
        expected_second = [0] if campaign == "erasure" else list(range(6))
        assert history[campaign]["damaged"] == [[0], expected_second]
    assert study.receipt(rows, history) == json.loads((DIRECTORY / "residuals.json").read_bytes())


def test_directions_and_atlas(geometry):
    gram, settings = geometry
    assert network.levels()[0][1].mesh[0]["native_sha256"] == study.ATLAS
    joint_menu = menu.joint()
    assert tuple(outlet.tag for outlet in joint_menu.outlets) == ((0, 1), (2, 1), (0, -1))
    for p in range(12):
        sharp = {}
        for q in AXES:
            plus, minus = proof.probabilities(menu.sharp(q), p)
            sharp[q] = plus - minus
            assert sharp[q] == gram[p][q]
        joint = proof.probabilities(joint_menu, p)
        assert tuple(joint[:2]) == tuple(5 * (1 + gram[p][q]) / 16 for q in (0, 2))
        assert sum(joint) == 1
        for keep, (sharp_rows, joint_rows) in settings.items():
            given = {AXES.index(q): sharp[q] for q in keep}
            for estimate in study.predict(given):
                is_sharp = estimate.kind == "sharp"
                index = AXES[estimate.index] if is_sharp else estimate.index
                offset, weights = (sharp_rows if is_sharp else joint_rows)[index]
                assert (estimate.offset, estimate.weights) == (offset, weights)
                assert estimate.value == (sharp[index] if is_sharp else joint[index])


@pytest.mark.parametrize("argument", (34560, 720, 1440))
def test_cutoff(argument):
    lower, upper = study.log_bounds(argument, 16)
    finer_lower, finer_upper = study.log_bounds(argument, 32)
    assert lower < finer_lower < finer_upper < upper
    with localcontext() as ctx:
        ctx.prec = 80
        reference = Decimal(argument).ln()
        assert decimal(Q(finer_lower)) < reference < decimal(Q(finer_upper))
    assert study.rejects(Q(lower), argument) is False
    assert study.rejects(Q(upper), argument) is True
    assert study.rejects(Q(finer_lower), argument) is False
    assert study.rejects(Q(finer_upper), argument) is True


@pytest.mark.parametrize("bad_keys", ((0, 1), (0, 1, 6), (-1, 0, 1), (True, 2, 3), (0, 1, "2"), tuple(range(6))))
def test_invalid_detector_sets(bad_keys):
    with pytest.raises(ValueError, match="detector positions"):
        list(study.predict(dict.fromkeys(bad_keys, Q())))


def test_prediction_uses_available_totals_only(totals):
    # A missing contrast is changed in the source batch, then the held batch is swapped.
    a, b = (decode.values(x) for x in totals["erasure"])
    keep = (0, 1, 2)
    original = list(study.compare("erasure", (0, 0), a[0], a))
    modified = a[0][:3] + [Q(1)] * 3
    swapped = list(study.compare("erasure", (0, 1), modified, b))
    for own, other in zip(original, swapped, strict=True):
        if own.keep == keep:
            assert own.prediction == other.prediction
            assert own.observed != other.observed

    # A valid set of input means can produce a value outside the target range.
    weights = decode.weights(keep)[3]
    given = {i: Q(1 if w >= 0 else -1) for i, w in zip(keep, weights, strict=True)}
    estimate = next(p for p in study.predict(given) if p.kind == "sharp" and p.index == 3)
    assert estimate.value == sum(map(abs, weights)) > 1


@pytest.mark.parametrize(
    ("mutation", "message"),
    (("missing", "14 detector blocks"), ("order", "out-of-order request"),
     ("duplicate", "out-of-order request"), ("seed", "invalid seed"),
     ("atlas", "native atlas"), ("digest", "digest"), ("books", "books"),
     ("fraction", "opening totals"), ("negative", "opening totals"),
     ("length", "opening totals"), ("sum", "opening totals")),
)
def test_block_mutations(mutation, message):
    original = json.loads((DIRECTORY / "erasure.json").read_bytes())
    changed = deepcopy(original)
    blocks = changed["blocks"]
    if mutation == "missing":
        blocks.pop()
    elif mutation == "order":
        requests = blocks[0]["request"], blocks[1]["request"]
        blocks[0]["request"], blocks[1]["request"] = reversed(requests)
    elif mutation == "duplicate":
        blocks[1]["request"] = blocks[0]["request"]
    elif mutation == "atlas":
        changed["atlas"] = "0" * 64
    elif mutation == "digest":
        blocks[1]["sha256"] = blocks[0]["sha256"]
    elif mutation == "seed":
        blocks[1]["seed"] = blocks[0]["seed"]
    elif mutation == "books":
        blocks[0]["books"] *= 2
    else:
        blocks[0]["counts"] = {
            "fraction": [640.0, 640], "negative": [-1, 1281],
            "length": [1280], "sum": [639, 640],
        }[mutation]
    with pytest.raises(ValueError, match=message):
        study.validate_blocks("erasure", changed)


def test_source_bytes(tmp_path):
    for campaign in ("erasure", "strong"):
        name = f"{campaign}.json"
        (tmp_path / name).write_bytes((DIRECTORY / name).read_bytes() + b"\n")
    with pytest.raises(ValueError, match="source SHA-256 mismatch"):
        study.load_totals(tmp_path)


@pytest.mark.parametrize("mutation", ("second sign", "omit prediction", "omit target", "wrong h", "two witnesses"))
def test_oracle_spots_mutated_readings(mutation, totals, oracle, monkeypatch):
    if mutation == "second sign":
        original = decode.joint_weights

        def flip(rows):
            a, b, _ = original(rows)
            return a, tuple(-w for w in b), tuple(y - x for x, y in zip(a, b, strict=True))

        monkeypatch.setattr(decode, "joint_weights", flip)
    elif mutation == "two witnesses":
        monkeypatch.setattr(study, "N", 2560)
    else:
        original = study.scales

        def changed_scales(weights, h):
            v, propagated = original(weights, h)
            if mutation == "omit prediction":
                return Q(h * h), propagated
            if mutation == "omit target":
                return v - h * h, propagated
            return original(weights, 3 - h)

        monkeypatch.setattr(study, "scales", changed_scales)
    rows, _ = study.reconstruct(totals)
    with pytest.raises(AssertionError, match="oracle mismatch"):
        verify_rows(rows, oracle)


def test_duplicate_group(totals):
    rows, _ = study.reconstruct(totals)
    assert rows[0].keep != rows[6].keep
    with pytest.raises(ValueError, match="duplicated residual family"):
        study.validate_family(rows[:6] + rows[:6] + rows[12:])
