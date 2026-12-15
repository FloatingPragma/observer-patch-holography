"""Single-ray phase reply and the two invariant sector weights on a triple."""

from fractions import Fraction as F
import json
from pathlib import Path

from ..row_26 import nested_screen as source

OUT = Path(__file__).with_suffix(".json")
# Include any disjoint gates preceding the first useful contact.
PATHS = {"DGH": (0, 2), "HGI": (1, 3), "FBA": (4, 8)}


def at_cut(both, scale, prefix):
    a, b = both
    for edge in source.VISITS[:prefix]:
        x = source.swap(edge)
        a, b = a + x @ a @ x - x @ b + b @ x, b + x @ b @ x + x @ a - a @ x
        scale *= 2
    return a, scale


def reply(word, prefix, both, scale):
    a, n = at_cut(both, 42 * scale, prefix)
    x, y, z = [source.swap(edge) for edge in (word[:2], word[1:], word[::2])]
    trace = F(int(a.trace()), n)
    pair = F(int((a @ (x + y + z)).trace()), n)
    cycle = F(int((a @ x @ y).trace()), n)
    hit = 11 * trace / 30 - pair / 20 + 3 * cycle / 20
    return dict(pair_sum=pair, cycle_real=cycle, hit=hit)


def report():
    reg = source.reg
    reg.verify(json.loads(reg.OUT.read_bytes()))
    base, drive, scale = source.preparation()
    records = {}
    for word, (prefix, stop) in PATHS.items():
        ref = reply(word, prefix, base, scale)
        slope = reply(word, prefix, drive, scale)
        contrast = slope["hit"] / 4
        records[word] = dict(
            stop=2 if word == "DGH" else 3 if word == "HGI" else 5,
            reference={key: float(val) for key, val in ref.items()},
            derivative=slope,
            high_minus_low=contrast,
            low=float(ref["hit"] - contrast / 2),
            high=float(ref["hit"] + contrast / 2),
        )
    return dict(
        manifest_sha256=reg.DIGEST,
        scope="One sender phase flip and one local pass. No proper clock or area identification.",
        records=records,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
