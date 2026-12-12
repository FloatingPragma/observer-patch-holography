"""Bounded, opt-in shot-zero reread. The default replay uses the frozen sample."""

from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast import (
    stock,
)

HERE = Path(__file__).resolve().parent
FORMATS = {**stock.FORMATS, "core-mask.u8": "<B"}
# All locally enabled peers, including those that decline the reverse connection.
ORDINALS = (
    141213,
    141217,
    141218,
    141219,
    141221,
    141222,
    141223,
    141224,
    141225,
    141226,
    141227,
    141349,
    275358,
    275359,
    275364,
    275365,
    275367,
    275370,
    275668,
    275693,
    275695,
    275696,
    275697,
    275698,
    275699,
    275704,
    275705,
    275707,
    275716,
    275717,
    275718,
    275719,
)
DIGEST = "7ad054e59d5328f11ff2b693651d9f2bfa079d5c9ab44f685385b529c8d847b0"


def mounted():
    stock.verify(full=True)  # Includes the manifest, seed, kernel and shot calibration.
    folder = stock.m.ARCHIVE / stock.m.RUN
    meta = json.loads((folder / "manifest.json").read_bytes())
    raw = {str(i): "" for i in ORDINALS}
    for name, fmt in FORMATS.items():
        width = Struct(fmt).size
        path = folder / "material" / name
        entry = meta["files"][f"{stock.m.RUN}/material/{name}"]
        assert entry["bytes"] == path.stat().st_size == meta["owners"] * width
        with path.open("rb", buffering=0) as f:
            for i in ORDINALS:
                f.seek(i * width)
                raw[str(i)] += f.read(width).hex()
    return raw


def decode(raw):
    assert tuple(map(int, raw)) == ORDINALS
    parts = [bytes.fromhex(line) for line in raw.values()]
    assert sha256(b"".join(parts)).hexdigest() == DIGEST
    data = {}
    for i, block in zip(ORDINALS, parts, strict=True):
        cursor, row = 0, {}
        for name, fmt in FORMATS.items():
            parser = Struct(fmt)
            row[name] = parser.unpack_from(block, cursor)
            cursor += parser.size
        assert cursor == len(block) and row["core-mask.u8"] == (1,)
        assert row["rows.u8"][47] == 1
        data[i] = row
    return data


def sample(full=False):
    stock.verify()
    saved = json.loads((HERE / "sample.json").read_bytes())
    if full:
        assert saved == mounted()
    return decode(saved)


def links(data, inside):
    """Resolve every active gateway inside, separately checking the peer mask."""
    key = {i: row["keys.u64"][0] for i, row in data.items()}
    index = {x: i for i, x in key.items()}
    assert len(key) == len(index) and inside <= index.keys()
    addresses, declined = {}, []
    for i, row in data.items():
        x = key[i]
        for s, j in enumerate(row["neighbors.u32"]):
            if not row["rows.u8"][7] & (1 << s):
                continue
            if j not in data:
                assert x not in inside
                continue
            other, y = data[j], key[j]
            t = row["reverse.u8"][s]
            assert t < 3 and other["neighbors.u32"][t] == i
            assert other["reverse.u8"][t] == s
            address = [x, s, row["ports.u8"][s], y, t, other["ports.u8"][t]]
            assert address[2] < 12 and address[5] < 12
            if not other["rows.u8"][7] & (1 << t):
                if x in inside:
                    declined.append(address)
                continue
            assert row["electric.i8"][s] == -other["electric.i8"][t]
            assert row["rows.u8"][4 + s] >> 4 == other["rows.u8"][4 + t] >> 4
            addresses[x, y] = address
    return {x: data[i] for x, i in index.items()}, addresses, declined


def label(x, row):
    """Only settled participants need a stock assignment."""
    load = row["rows.u8"][1]
    q = row["electric.i8"][6]
    if load == 1 and row["rows.u8"][0] == 1:
        draw = stock.draw(b"reciprocal-seam-electric-stock", x, 0)
        assert draw < 255
        z = 1 + draw % 5
    elif load == 1:
        z = {0: 4, -3: 5}[q]
    else:
        z = {0: 0, 2: 6}[load]
    assert CHARGE_THIRDS[z] == q
    return z
