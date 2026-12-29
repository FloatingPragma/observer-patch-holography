"""Install a local operation in a temporary copy of the exact Janus Collider kernel."""

from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).parent
FILES = {
    "janus.js": "c704656c971ab0d8644de8c73f561490156d547dad3c127a3d780d65a488d690",
    "janus-tables.js": "7504a9cccfa87ec1d8b12d1415e15e4edd4d8c2ddbed47b585fab2fc1fcd00db",
    "sha256.js": "ef4767078c3ed843526094d4fc6799e400c84baeeee7c618ce22ce87ad2e5654",
}


def extend(text, hand, paired=False):
    if hand not in (0, 1, -1):
        raise ValueError("Invalid hand")
    start = text.index("    RNG.seed(`shared probe/")
    end = text.index("  return p0;", start)
    text = text[:start] + """    RNG.seed(`normal/${seed}/${index}/${k}`);
    u[k] = drawNormal(RNG, q[k]);
  }
  if (prepared) fail('No prepared tapes in this experiment');
""" + text[end:]
    for old, new in [
        ("const x = SIDE[p][u[k]];", """const prev = k === 2 ? pageOf(own[0]) : null;
    const prior = prev ? (prev[3] > 0 ? prev[1] : OPP[prev[1]]) : -1;
    const x = answerNormal(p, u[k], prior, HAND, PAIRED);"""),
        ("const y = SIDE[rq][u[k]];", "const y = sideNormal(rq, u[k]);"),
        ("if (SIDE[p][u[k]] !== a)", "if (sideNormal(p, u[k]) !== a)"),
    ]:
        if text.count(old) != 1:
            raise ValueError(old)
        text = text.replace(old, new)
    return ('import {drawNormal, answerNormal, sideNormal} from "./operation.mjs";\n'
            f'const HAND = {hand}, PAIRED = {int(paired)};\n' + text)


def returning(text):
    """First replies are all enabled. Then answer slots one and two from receipts."""
    changes = [
        ("function replies(S, h, index, tape) {", "function replies(S, h, index, tape, start, stop) {"),
        ("  let p = p0;\n  let pulses = 0;\n  for (let k = 0; k < 3; k++) {",
         """  const takesReturn = S.back[3*h+2] === 0;
  let p = p0;
  if (start) {
    own[0] = B.pages[3*h];
    const delivered = takesReturn ? B.inbox[9*h+6] : own[0];
    if (delivered === NOPAGE || own[0] === NOPAGE) fail('missing first delivery');
    const [, axis, , outcome] = pageOf(delivered);
    p = outcome > 0 ? axis : OPP[axis];
  }
  let pulses = 0;
  for (let k = start; k < stop; k++) {"""),
        ("const prev = k === 2 ?", "const prev = k === 2 || (takesReturn && k === 1) ?"),
        ("""      pulses += replies(S, h, offset ? String(offset + BigInt(h)) : String(h), null);
      authors++;""",
         """      if (offset || face || need) fail('complete sphere required');
      pulses += replies(S, h, String(h), null, 0, 1);
      authors++;
    }
    for (let h=0; h<n; h++) {
      pulses += replies(S, h, String(h), null, 1, 3);"""),
    ]
    for old, new in changes:
        if text.count(old) != 1:
            raise ValueError(old)
        text = text.replace(old, new)
    return text


@contextmanager
def install(kernel, hand, paired=False, use_return=False):
    with TemporaryDirectory(prefix="janus-normals-") as name:
        dest = Path(name)
        for file, digest in FILES.items():
            text = (Path(kernel)/file).read_text(encoding="utf-8")
            if sha256(text.encode()).hexdigest() != digest:
                raise ValueError(f"Unpinned input: {file}")
            if file == "janus.js":
                text = extend(text, hand, paired)
                if use_return:
                    text = returning(text)
            (dest/file).write_text(text, encoding="utf-8")
        for file in ("operation.mjs", "books.mjs"):
            (dest/file).write_bytes((HERE/file).read_bytes())
        (dest/"package.json").write_text('{"type":"module"}')
        yield dest/"books.mjs"
