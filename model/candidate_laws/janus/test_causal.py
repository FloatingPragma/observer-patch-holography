"""Check the Janus causal order against native deliveries and both kinds of cone error."""

from copy import deepcopy
import json

import pytest

from .fields import causal
from .fields.geometry import embedding
from .law import RECORDS


def archived(n):
    cases = json.loads((RECORDS / "books.json").read_text())["runs"]
    return next(c for c in cases if c["n"] == n and c["seed"] == 321)


@pytest.mark.parametrize(
    "n,counts",
    [
        (20, [(80, 240, 2920), (130, 3090, 5295), (180, 8400, 7710)]),
        (80, [(320, 960, 50080), (760, 82617, 205803), (1200, 313620, 405780)]),
    ],
)
def test_book_to_causal_set(n, counts):
    case = archived(n)
    home = case["receiver"]
    T = 3 + len(case["arrivals"][home])
    result = causal.reconstruct(case["seals"], home, T)
    assert result["arrivals"] == case["arrivals"]
    assert [tuple(v.values()) for v in result["scopes"].values()] == counts
    assert result["witness"]["smooth_gap_lower_bound"] == [1, 2 * (T + 2)]
    a, c, b = result["witness"]["short_tube_control"]["path"]
    assert [a, c] in result["dependencies"] and [b, c] in result["dependencies"]
    # There is no cross-home reply-to-reply path.
    assert a // T != b // T and a % T == 0 and b % T == 2
    assert (c % T - a % T) + (c % T - b % T) == 4


def test_invalid_inputs():
    case = archived(20)
    seals = case["seals"]
    with pytest.raises(ValueError, match="Hand"):
        causal.reconstruct(seals, 19, 8)
    bad = deepcopy(seals)
    bad[0][1][0] = []
    with pytest.raises(ValueError, match="prefix"):
        causal.reconstruct(bad, 19, 9)
    bad = deepcopy(seals)
    bad[0][0][0][3] *= -1
    with pytest.raises(ValueError, match="signed page"):
        causal.reconstruct(bad, 19, 9)
    bad = deepcopy(seals)
    bad[0][1][0][0][1] = 42
    with pytest.raises(ValueError, match="reciprocal"):
        causal.reconstruct(bad, 19, 9)
    # Keep the clock lengths and exchange two delivery records.
    case["arrivals"][0][1:3] = reversed(case["arrivals"][0][1:3])
    with pytest.raises(AssertionError):
        embedding(case)


def test_native_export(tmp_path, capsys):
    target = tmp_path / "causal.json"
    causal.main(["--homes", "20", "--seed", "1044", "--order", "2", "--export", str(target)])
    brief = json.loads(capsys.readouterr().out)
    data = json.loads(target.read_text())
    result = causal.reconstruct(data["seals"], data["receiver"], data["last_version"])
    assert all(data[k] == v for k, v in result.items())
    assert brief["arcs"] == len(result["dependencies"]) == 520
    assert data["digest"] == "89bc5f41f0757bc5e8c0a0edf2171f8464143786009469d553f87152470a1f79"
