"""A signed comparison, plus one unresolved pair when the signal goes unread."""

from contextlib import contextmanager
from functools import cache
from pathlib import Path

import numpy as np

from .. import kernel, law, return_net
from . import search

signed = return_net.signed


@cache
def odd(p, v):
    if v in (p, law.network.opp[p]):
        return tuple(law.SIGN[v])
    return tuple(search.sign(p, v, j, 1) for j in range(15))


@cache
def ends(p, response):
    """Recover both equally preferred directions from the comparison alone."""
    coefficients = search.projections() @ np.array(response)
    # The maxima have (3 + 5 phi) / (5 + 5 phi) or 1. No tie at the cutoff.
    high = [q for q, pair in enumerate(coefficients.T) if tuple(pair) == (5, 5)]
    if high:
        q, = high
        assert q in (p, law.network.opp[p])
        return q, q
    a, b = [q for q, pair in enumerate(coefficients.T) if tuple(pair) == (3, 5)]
    if law.V[b] @ np.cross(law.V[a], law.V[p]) < 0:
        a, b = b, a
    return a, b


def service(own, incoming, origin, q, pole, hand, *, align=False):
    if hand != 1:
        raise ValueError("This service uses one fixed orientation")
    if not own:
        return law.reports(origin, q, pole, hand, None)
    p = signed(own[0])
    if incoming is None:
        if len(own) == 1:
            return law.reports(p, q, pole, hand, None)
        response = odd(p, signed(own[1]))
    else:
        v = signed(incoming)
        saved = p
        if align and law.network.side(v, p) < 0:
            p = law.network.opp[p]
        switches = incoming.y, own[0].y
        if len(own) == 1:
            if switches != (1, 1):
                return law.reports(saved, q, pole, hand, None)
            response = odd(p, v)
        elif switches == (1, 1):
            response = odd(p, signed(own[1]))
        elif switches == (-1, -1):
            response = odd(p, v)
        else:
            # Recompute the unread table from the committed first answers.
            trailing, leading = ends(p, odd(p, v))
            current = leading if switches == (-1, 1) else trailing
            return law.reports(current, q, pole, hand, None)
    j, bits = pole
    side = response[j] or (1 if bits & 2 else -1)
    orientation = 1 if bits & 1 else -1
    return orientation*side, orientation*law.SIGN[q][j]


@contextmanager
def install(root, *, align=False, change_reference=False):
    """Change only the reply choice in the temporary return kernel."""
    with kernel.install(root, 1, paired=True, use_return=True) as script:
        dest = script.parent
        module = dest/"janus.js"
        text = module.read_text()
        start = text.index("    const prev = k === 2 ||")
        stop = text.index("    const y = sideNormal", start)
        if align and change_reference:
            raise ValueError("Both comparisons selected")
        call = ("changing(k, p, u[k], reader, RNG, S.seed, index)" if change_reference
                else f"service(k, p, u[k], reader, {int(align)})")
        text = text[:start] + f"    const x = {call};\n" + text[stop:]
        before = "  let pulses = 0;\n  for (let k = start;"
        if text.count(before) != 1:
            raise ValueError("Missing service entry")
        text = text.replace(before, """  const reader = start ? prepare(pageOf(own[0]),
    takesReturn ? pageOf(B.inbox[9*h+6]) : null) : null;
  let pulses = 0;
  for (let k = start;""")
        module.write_text('import {prepare,service} from "./service.mjs";\n' + text)
        (dest/"service.mjs").write_bytes(Path(__file__).with_name("service.mjs").read_bytes())
        with (dest/"operation.mjs").open("a") as out:
            out.write(Path(__file__).with_name("odd.mjs").read_text())
        yield script
