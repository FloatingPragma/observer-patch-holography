"""Reissue every signed transaction and compare its logical post to the two authors."""

from hashlib import sha256
import gzip
import json
from pathlib import Path

from . import bell
from .signed_service import Service, block, decode

HERE = Path(__file__).parent
DIGESTS = {
    321: "19f52acdd69b79e0d231a623878153b62c93575447df46460a345738b9331d54",
    881: "a6b2177d4f0c70963315f9a703979a62e30490d6182b8e2847c3977e06c21976",
}


def run(seed):
    raw = gzip.decompress((HERE / "issued/signed_20.json.gz").read_bytes())
    if sha256(raw).hexdigest() != bell.ARCHIVE:
        raise ValueError("Unknown archive")
    data = json.loads(raw)
    case = data["cases"][f"{seed}/signed"]
    home = json.loads((HERE / "records/reference_20.json").read_text())[
        "home_of_screen"
    ]
    commands = [cmd for t in range(384) for cmd in block(t)]
    service = Service(commands, 360034 + seed)
    digest = sha256()
    assert case["prefix"] == 4061
    for i, (a, b, port, w) in enumerate(service.run(), 1):
        entry = data["entries"][case["pages"][4060 + i]]
        if ([home[a], home[b]], [[port, w]]) != (entry[1], entry[-1]):
            raise ValueError(f"Different delivery at signed post {i}")
        digest.update(bytes((home[a], home[b], port, int(w > 0))))
    assert i == len(case["pages"]) - 4061 == 266496
    a, b = service.books
    assert a.done == b.done == len(commands) == 196608
    assert a.pending is b.pending is None and a.state == b.state
    assert digest.hexdigest() == DIGESTS[seed]
    readings = list(decode(service.journals[0]))
    assert readings == list(decode(service.journals[1]))
    assert [q for q, w in readings] == commands
    return dict(
        seed=seed,
        posts=i,
        commands=a.done,
        sha256=digest.hexdigest(),
        clocks={home[h]: len(v) for h, v in service.journals.items()},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    for seed in DIGESTS:
        print(json.dumps(run(seed)), flush=True)
