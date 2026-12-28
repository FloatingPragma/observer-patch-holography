"""Two records of one private comparison, on the retained Normals service."""

from contextlib import contextmanager
from functools import cache, partial
from pathlib import Path
from random import Random

import numpy as np

from .. import kernel, law, return_net
from ..rotor import retain, service

HERE = Path(__file__).parent
CAP = 512


def compare(rng, u, b):
    x, y = law.reports(u, b, law.draw(rng, b), 1, None)
    return x == y, y > 0


def grants(acute, opposite, left, right, stage, split):
    """Stop, record a latch opportunity, turn, or do nothing."""
    if acute and opposite and not left and not right:
        return "stop"
    if left == right:
        return None
    if split:
        allow = (opposite and not acute) if stage == 0 else (acute and not opposite)
    else:
        allow = stage == 1 and not (acute and opposite)
    if allow:
        return "latch" if left else "turn"
    return None


def poll(rng, u, split, thin):
    b = next(t for t in law.PORTS if t != u and law.network.side(u, t) > 0)
    other = law.network.opp[b]
    turns = caps = polls = 0
    clear = True
    for stage in range(2):
        for _ in range(CAP):
            polls += 1
            a, left = compare(rng, u, b)
            d, right = compare(rng, u, other)
            gate = rng.getrandbits(2)
            result = grants(a, d, left, right, stage, split)
            if result == "stop":
                break
            if result == "turn":
                turns += 1
            if result == "latch" and (not thin or gate == 0):
                clear = False
        else:
            caps += 1
    return turns % 10, clear, caps, polls


@cache
def advance(axis, r):
    """Two turns. Use the oriented port chart, with no time input."""
    a, v = law.V[axis], law.V[r]
    if abs(a @ v) > .9:
        return r
    target = np.cross(v, a)
    t, = [j for j, w in enumerate(law.V)
          if abs(w @ a - v @ a) < 1e-8 and w @ v > 0 and w @ target > 1e-8]
    return t


def answer(axis, r, turns, clear, q, pole):
    for _ in range(turns // 2):
        r = advance(axis, r)
    i, bits = pole
    sign = service.odd(axis, r)[i] if turns % 2 else law.SIGN[r][i]
    y = 1 if clear else -1
    sense = law.SIGN[q][i] * y
    x = sense * (sign or (1 if bits & 2 else -1))
    return x, y, (i, (bits & 2) + int(sense > 0))


def replay(job):
    level, seed = job
    audit = {}

    def terminal(h, own, incoming, q, pole):
        axis = return_net.signed(incoming or own[0])
        r = return_net.signed(own[1])
        rng = Random(f"held/{seed}/{h}")
        k, clear, caps, polls = poll(rng, axis, own[0].y > 0, own[1].y < 0)
        audit[h] = [caps, polls]
        return answer(axis, r, k, clear, q, pole)

    pages, books, _ = return_net.settle(
        level, seed, 1, seed % 3, service=partial(retain.answer, control=False),
        terminal=terminal)
    seal = books[0][-1]
    if seal != books[-1][-1]:
        raise ValueError("Collector mismatch")
    rows = [[[p.q, p.w, p.x, p.y] for p in seal[h][0]] for h in range(len(seal))]
    return [seed, law.network.digest(pages, books), rows,
            [audit[h] for h in range(len(seal))]]


@contextmanager
def install(root):
    """Change only the last private operation on the retained service."""
    with kernel.install(root, 1, paired=True, use_return=True) as script:
        dest = script.parent
        module = dest/"janus.js"
        source = module.read_text()
        start = source.index("    const prev = k === 2 ||")
        end = source.index("    const first = pulse(", start)
        source = source[:start]+"""
    let x, y;
    if (k < 2) {
      x = answerNormal(p, u[k], -1, 1, 0);
      y = sideNormal(rq, u[k]);
    } else {
      const first = pageOf(own[0]), middle = pageOf(own[1]);
      let caps, polls;
      [x,y,u[k],caps,polls] = held(axisHeld,p,rq,u[k],first[2]>0,middle[2]<0,RNG,S.seed,index);
      audit[h] = [caps,polls];
    }
""" + source[end:]
        anchor = "  let pulses = 0;\n  for (let k = start;"
        if source.count(anchor) != 1:
            raise ValueError("Missing local reply")
        source = source.replace(anchor, "  const axisHeld = p;\n" + anchor)
        module.write_text('import {held} from "./operation.mjs";\nexport const audit = [];\n'+source)
        with (dest/"operation.mjs").open("a") as out:
            for file in (HERE.parent/"rotor"/"odd.mjs", HERE/"held.mjs"):
                out.write("\n"+file.read_text())
        driver = script.read_text()
        if driver.count(",book]") != 1:
            raise ValueError("Missing book output")
        script.write_text('import {audit} from "./janus.js";\n'+driver.replace(",book]", ",book,audit]"))
        yield script
