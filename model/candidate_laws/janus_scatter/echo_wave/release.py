"""Run both implementations before exposing any readings to the detector."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import Popen, PIPE

from .law import SURVEY, settle


def encode(word):
    if word is None:
        return None
    return [word[0], *(8*p.q + 4*(p.w > 0) + 2*(p.y > 0) + (p.x > 0)
                       for p in word[1:])]


def record(entry):
    return [encode(entry.reply), [encode(word) for _, word in entry.received],
            [[i, encode(word)] for i, word in entry.new]]


def paired(root, level, first, count, *, literal=False, survey=False):
    if survey and literal:
        raise ValueError("Cannot survey literal service")
    mode = 2 if survey else int(literal)
    settings = [(True, arm) for arm in SURVEY] if survey else [(True, None), (False, None)]
    driver = Path(__file__).with_name("collider.mjs")
    cmd = ["node", str(driver), str(root), str(level), str(first), str(count), str(mode)]
    with Popen(cmd, stdout=PIPE) as child:
        for seed in range(first, first+count):
            arms = []
            digest = sha256()
            for reverse, arm in settings:
                line = child.stdout.readline()
                if not line:
                    raise RuntimeError(f"No Collider book at {seed}, reversal {reverse}")
                py = settle(level, seed, reverse, seed % 3, literal=literal, arm=arm)
                for i, (book, rows) in enumerate(zip(py, json.loads(line), strict=True)):
                    for t, (entry, row) in enumerate(zip(book, rows, strict=True)):
                        if record(entry) != row:
                            raise ValueError(f"Different journal at {seed}/{i}/{t}: "
                                             f"{record(entry)[:2]} vs {row[:2]}")
                digest.update(line)
                arms.append(py)
            yield seed, digest.digest(), arms
        if child.stdout.read(1) or child.wait():
            raise RuntimeError("Unexpected Collider exit")
