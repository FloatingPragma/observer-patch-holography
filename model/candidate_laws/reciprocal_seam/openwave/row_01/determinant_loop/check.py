"""Does the signed weak framing detect a primitive electric winding?"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled.gauge.pointed_chart import (
    choose_frame,
    inv,
    mul,
)
from model.candidate_laws.reciprocal_seam.openwave.row_01.port_reference import (
    chart as ch,
)

HERE = Path(__file__).resolve().parent
require = ch.require
REGISTERED = (1, 0, -3)
EXAMPLES = {
    "registered": REGISTERED,
    "thirds": (1, -1, -2),
    "equal_halves": (2, -3, -3),
    "distinct_signed_halves": (2, 3, -9),
    "quarters": (4, -3, -9),
    "integers_no_zero": (1, 6, -9),
    "same_finite_samples": (61, -180, -3),
}


def circle(c, u, lower):
    """Primitive full weights. Divide out the kernel of the weak projection."""
    require(
        3 * c + u + lower == 0 and gcd(c, u, lower) == 1, "primitive and trace-balanced"
    )
    require(u + lower != 0, "double is dark")
    m = gcd(u, lower)
    p, q = u // m, lower // m
    d = p + q
    a, b = Fraction(p, d), Fraction(q, d)
    require(gcd(p, q) == 1 and m in (1, 3), "effective circle")
    require(a.denominator == b.denominator == abs(d), "weak period")
    ray = (a - b).denominator
    require(ray == abs(d) // gcd(d, 2), "relative period")
    # Matched raw *group parameter*, before any calibration by a double.
    same = all(
        (w - r) % k == 0 for w, r in zip((c, u, lower), REGISTERED) for k in (5, 12)
    )
    return dict(
        full=[c, u, lower],
        colour_intersection=m,
        weak=[p, q],
        degree=d,
        shares=[str(a), str(b)],
        turns_to_close=abs(d),
        turns_to_close_on_rays=ray,
        half_in_signed_span=d % 2 == 0,
        same_raw_fifth_and_twelfth_samples=same,
    )


def signed_menu(cert):
    """Two lifts per proper map. Likewise compute the ordered compiler menu."""
    turns = ch.frames()
    rows = cert[ch.WORDS]
    for p, opposite in cert["two_pulse_vertex_generators"]:
        require(turns[opposite] == ch.inverse(turns[p]), "vertex pair")
    coverage = ch.classify(turns, rows)  # both signs, all 12 port images
    menu = []
    for row in rows:
        words = row["vertex_generator_words"]
        for word in words:
            x = ch.rotate(turns, word)
            require(sum((v * v for v in x), ch.ZERO) == ch.Ztau(4, 0), "determinant")
        y = ch.rotate(turns, min(words, key=lambda w: (len(w), w)))
        menu.extend((y, ch.inverse(y)))
    require(
        len(menu) == 120 and len(set(menu)) == coverage["compiler"]["distinct"],
        "compiled cover",
    )
    identity = next(r for r in rows if r["map"] == list(range(12)))
    a, b = identity["vertex_generator_words"]
    require(
        ch.rotate(turns, a) == ch.IDENTITY
        and ch.rotate(turns, b) == tuple(-x for x in ch.IDENTITY),
        "sign control",
    )
    return menu, dict(
        proper_maps=len(rows),
        signed_lifts=coverage["lifts"]["distinct"],
        compiler_entries=len(menu),
        distinct_compiled=len(set(menu)),
        determinants=[1],
        identity_words=[a, b],
    )


def routes(rows, peers, reverse, mouths, proper, menu):
    """Recompute the signed chart ID from each completed pair of pointed frames."""
    records = []
    for a in np.flatnonzero(rows[:, 22] == 1).tolist():
        r = rows[a]
        s = int(r[23])
        b, t = int(peers[a, s]), int(reverse[a, s])
        require(peers[b, t] == a and reverse[b, t] == s, "backlink")
        require(
            r[47] == 1 and int(r[7]) & (1 << s) and int(rows[b, 7]) & (1 << t),
            "clean enrolled pair",
        )
        ma, mb = mouths[a].tolist(), mouths[b].tolist()
        fa = choose_frame(proper, ma, ma[s])
        fb = choose_frame(proper, mb, mb[t])
        g = mul(inv(fb), fa)
        i = 2 * proper.index(g) if a < b else 2 * proper.index(inv(g)) + 1
        require(
            g[ma[s]] == mb[t] and r[24:29].tolist() == [i, ma[s], mb[t], ma[s], mb[t]],
            "signed chart or mouth",
        )
        x = menu[i]
        require(sum((v * v for v in x), ch.ZERO) == ch.Ztau(4, 0), "used determinant")
        records.append([a, b, i])
    return records


def run():
    manifest = ch.receipt(
        ch.MANIFEST, "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    certificate = ch.receipt(
        ch.CERT, "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5"
    )
    cert = json.loads(ch.CERT.read_bytes())
    info = json.loads(ch.MANIFEST.read_bytes())
    run1 = next(r for r in info["runs"] if r["level"] == 1)
    archive = ch.receipt(ch.SPHERE, run1["archive_sha256"])
    menu, coverage = signed_menu(cert)
    proper = [tuple(r["map"]) for r in cert[ch.WORDS]]
    with np.load(ch.SPHERE, allow_pickle=False) as data:
        rows = data["primary_rows"]
        digest = sha256(rows.tobytes()).hexdigest()
        require(digest == run1["primary_rows_sha256"], "released rows")
        records = routes(
            rows, data["neighbors"], data["reverse"], data["mouths"], proper, menu
        )
    counts = np.bincount([i for _, _, i in records], minlength=120)
    require(
        counts.tolist() == run1["material_summary"]["core_signed_chart_counts"],
        "signed usage",
    )
    return dict(
        release=info["release"],
        run_manifest_sha256=manifest,
        level1_archive_sha256=archive,
        primary_rows_sha256=digest,
        chart_certificate_sha256=certificate,
        charts=coverage,
        level1_sender_receiver_chart=records,
        circles={k: circle(*v) for k, v in EXAMPLES.items()},
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace result.json")
    args = parser.parse_args()
    content = json.dumps(run(), indent=2) + "\n"
    if args.write:
        (HERE / "result.json").write_text(content)
    else:
        print(content, end="")
