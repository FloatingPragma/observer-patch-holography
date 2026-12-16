"""The settled P seam and a four-booking transfer through it."""

import json
from pathlib import Path
import sys

from ....reciprocal_seam import electric

OUT = Path(__file__).with_suffix(".json")
RAIL = OUT.parent.parent / "row_27"
NAMES = "GXYK"
EDGES = ("GX", "XY", "YK")
ROUTE = ("YK", "XY", "GX", "YK")


def extract(paths, survey, homes):
    """Use the verified eleven-row reader, retaining just these four homes."""
    from . import settled_bc as s

    # The reader selects eleven keys by name. Use its A,B slots for X,Y.
    meta = dict(survey, homes={**survey["homes"], "A": homes[1], "B": homes[2]})
    take = [s.rail.NAMES.index(k) for k in "GABK"]
    runs, bank = {}, None
    for path in paths:
        run, src, raw = s.extract(path, meta)
        src["indices"] = [src["indices"][i] for i in take]
        runs[run] = src
        keys = ("primary", "electric", "terminal", "neighbours", "ports", "reverse")
        fresh = {k: [raw[k][i] for i in take] for k in keys}
        assert bank is None or bank == fresh
        bank = fresh
    return runs, bank


def apply(word, sequence, flux=(0, 0, 0)):
    """Full swaps with the field parked between bookings."""
    word, flux, changes = list(word), list(flux), []
    for name in sequence:
        i = EDGES.index(name)
        term = electric.swap_term(word[i], word[i + 1], flux[i])
        changes.append(term.flux - flux[i])
        word[i], word[i + 1], flux[i] = term.left, term.right, term.flux
    return dict(stocks=word, flux=flux, jumps=changes)


def report(paths=()):
    survey = json.loads((RAIL / "eleven_faces.json").read_text())
    rail = json.loads((RAIL / "rail_match.json").read_text())
    assert survey["rail_sha256"] == rail["rail_sha256"]
    homes = [survey["homes"]["G"], *rail["panels"]["P"]["tap"], survey["homes"]["K"]]
    if paths:
        runs, bank = extract(paths, survey, homes)
    else:
        data = json.loads(OUT.read_text())
        runs, bank = data["runs"], data["bank"]
    assert {k: v["manifest"] for k, v in runs.items()} == survey["runs"]
    rows, e = bank["primary"], bank["electric"]
    q = [x[6] for x in e]
    load = [x[1] for x in rows]
    assert load == [0, 0, 1, 1] and q == [0, 0, -3, 1]
    types = [0, 0, 5, 1]  # 1 represents any of the three colour labels.
    assert [electric.CHARGE_THIRDS[t] for t in types] == q
    chart = dict((i, r) for i, *r in rail["local_rows"])
    for i, home in enumerate(homes):
        assert bank["neighbours"][i] + bank["ports"][i] == chart[home]
        assert rows[i][0] == load[i] and e[i][5] == q[i]
        assert e[i][3:5] == [-128, -128] and e[i][7] == -128
    edges = []
    for i, name in enumerate(EDGES):
        j = i + 1
        a = bank["neighbours"][i].index(homes[j])
        b = bank["neighbours"][j].index(homes[i])
        assert [homes[i], a] in survey["apertures"][3]
        h = rows[i][8 + 2 * a] + 256 * rows[i][9 + 2 * a]
        for k, s, t in ((i, a, b), (j, b, a)):
            assert bank["reverse"][k][s] == t and rows[k][7] & (1 << s)
            assert rows[k][8 + 2 * s] + 256 * rows[k][9 + 2 * s] == h
            assert e[k][s] == 0
        edges.append(dict(name=name, slots=[a, b], priority=h, jump=q[j] - q[i]))
    return dict(
        release=survey["release"],
        seed=survey["seed"],
        shot=survey["shot"],
        chart=rail["chart_sha256"],
        rail=rail["rail_sha256"],
        order=NAMES,
        homes=homes,
        load=load,
        charge=q,
        types=types,
        edges=edges,
        direct=apply(types, ["XY"]),
        route=list(ROUTE),
        transfer=apply(types, ROUTE),
        runs=runs,
        bank=bank,
    )


if __name__ == "__main__":
    answer = report([Path(s) for s in sys.argv[1:]])
    if OUT.exists():
        assert answer == json.loads(OUT.read_text())
    else:
        OUT.write_text(json.dumps(answer, indent=1) + "\n")
