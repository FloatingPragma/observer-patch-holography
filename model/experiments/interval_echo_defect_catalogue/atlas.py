"""Draw the complete finite cell census and the measured excitation spectrum."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from html import escape
import json
import math
import os
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
W, H = 1480, 1500
COLS, ROWS = 7, 12
PLATE_H, PAD = 1042, 24
PAPER, WHITE, INK = "#f6f3eb", "#fffdf7", "#152e30"
TEAL, GOLD, RED, MUTED, LINE = "#006b65", "#ab570c", "#9b4143", "#4a5f60", "#c6d1c7"
CSS = """
text{fill:#152e30;font-family:Inter,'Helvetica Neue',Arial,sans-serif}
.title{font-family:'STIX Two Text',Georgia,serif;font-size:62px;font-weight:600}
.sub{font-family:'STIX Two Text',Georgia,serif;font-size:34px;font-weight:600}
.num{font-family:'STIX Two Text',Georgia,serif;font-size:43px;font-weight:600}
.body{font-size:22px}.small{font-size:18px}.tiny{font-size:15px}
.label{font-size:15px;font-weight:700;letter-spacing:1.6px;fill:#006b65}
.head{font-size:22px;font-weight:700}.muted{fill:#4a5f60}
.mono,.word,.stat{font-family:'IBM Plex Mono',Menlo,Consolas,monospace}
.mono{font-size:18px}.word{font-size:13px;font-weight:700}.stat{font-size:11.8px}
.tile:hover .hit{fill:#deeee4}.tile:target .hit{stroke:#9b4143;stroke-width:2}
"""
PATHS = {
    "catalogue": "model/experiments/interval_echo_defect_catalogue",
    "mass": "model/experiments/interval_echo_lepton_register/pole_meter",
    "bands": "model/candidate_laws/interval_echo/openwave/row_11_spectrum/mobile_bound",
    "colour": "model/candidate_laws/interval_echo/openwave/row_13_baryon",
    "confined": "model/candidate_laws/interval_echo/openwave/row_04_compact",
    "gauge": "code/defect_particle_classes",
    "spin": "model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain",
    "polar": "model/experiments/material_inertia/pair_spectrum/neutral_guide/polar_ring",
    "sphere": "model/candidate_laws/interval_echo_published_records/spherical_dust/source_population",
    "records": "model/candidate_laws/interval_echo/SCORECARD.md",
}


def read(path):
    return json.loads(path.read_bytes())


def text(x, y, value, cls="body", color=None):
    fill = f' style="fill:{color}"' if color else ""
    return f'<text x="{x}" y="{y}" class="{cls}"{fill}>{escape(str(value))}</text>'


def rect(x, y, width, height, color, more=""):
    return f'<rect x="{x}" y="{y}" width="{width}" height="{height}" fill="{color}" {more}/>'


def rule(x, y, width):
    return f'<path d="M{x} {y}h{width}" stroke="{LINE}"/>'


def link(x, y, label, path):
    target = ROOT / path
    if target.is_dir():
        target = target / "README.md"
    assert target.is_file(), target
    url = escape(os.path.relpath(target, HERE))
    return f'<a href="{url}" xlink:href="{url}">{text(x, y, label, "tiny", TEAL)}</a>'


def top(kicker, title, subtitle):
    return [
        rect(0, 0, W, H, PAPER),
        rect(0, 0, W, 10, TEAL),
        text(45, 60, kicker, "label"),
        text(42, 137, title, "title"),
        text(45, 182, subtitle, "body", MUTED),
        rule(45, 211, W - 90),
    ]


def document(width, height, body, title, description, metadata=""):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="doc-title doc-desc">\n'
        f'<title id="doc-title">{escape(title)}</title><desc id="doc-desc">{escape(description)}</desc>\n'
        f"<metadata>{escape(metadata)}</metadata><style>{CSS}</style>\n"
        + "\n".join(body)
        + "\n</svg>\n"
    )


def group(x, y, content):
    return f'<g transform="translate({x} {y})">{"".join(content)}</g>'


def energy(row):
    return 8 * row[2] + Fraction(row[3], 2)


def number(x):
    return f"{float(x):g}"


def mass_overview(catalogue):
    case = catalogue["candidate_comparisons"]
    bands = case["moving_patterns"]
    r = top(
        "INTERVAL ECHO   /   OBSERVER RECORDS",
        "The measurable defect spectrum",
        "Rest, recoil and transport on a 15-port guide. Energies use its exchange clock.",
    )
    r += [
        text(45, 263, "Three mobile bands at the same signed material load", "sub"),
        text(
            45,
            306,
            "Each preparation carries −1 relative to the filled host. Receivers count intact arrivals at different owners.",
            "small",
        ),
    ]
    x0, width = 338, 702
    for value in (0, 40, 80, 120, 160):
        x = x0 + value / 160 * width
        r += [
            f'<path d="M{x:.1f} 350v218" stroke="{LINE}" stroke-dasharray="4 5"/>',
            text(round(x - 8), 598, value, "small", MUTED),
        ]
    for i, (band, tone) in enumerate(zip(bands, (TEAL, GOLD, RED), strict=True)):
        y = 375 + 81 * i
        ex = x0 + width * band["rest"] / 160
        r += [
            text(
                45, y + 7, f"{band['defects']} defect" + ("" if i == 0 else "s"), "head"
            ),
            f'<path d="M{x0} {y}H{ex:.3f}" stroke="{tone}" stroke-width="10"/>',
            f'<circle cx="{ex:.3f}" cy="{y}" r="9" fill="{tone}"/>',
            text(1075, y + 7, f"{band['rest']:.5f}", "mono"),
            text(
                1238,
                y + 7,
                f"{100 * band['intact_at_other_owners'] / band['enrolled']:.2f}%",
                "mono",
            ),
        ]
    r += [
        text(1075, 337, "REST LINE", "label"),
        text(1238, 337, "ARRIVED INTACT", "label"),
        text(550, 637, "Rest energy above the common guide reference", "small", MUTED),
        rule(45, 676, W - 90),
        text(45, 730, "What the receivers can distinguish", "sub"),
    ]
    heads = [
        (45, "BAND"),
        (226, "FIRST RECOIL  ΔE"),
        (582, "INERTIA AT FIRST KICK"),
        (947, "EXPOSURE"),
        (1180, "AT OTHER OWNERS"),
    ]
    r.extend(text(x, 778, t, "label") for x, t in heads)
    numerator = 1 - math.cos(2 * math.pi / 15)
    for i, b in enumerate(bands):
        y = 833 + i * 58
        inertia = numerator / b["first_recoil"]
        r.extend(
            [
                text(45, y, f"d = {b['defects']}", "mono"),
                text(226, y, f"{b['first_recoil']:.6g}", "mono"),
                text(582, y, f"{inertia:,.3f}", "mono"),
                text(947, y, f"{b['flight_time']:,}", "mono"),
                text(1180, y, f"{b['intact_at_other_owners']:,}", "mono"),
                rule(45, y + 14, W - 90),
            ]
        )
    r += [
        text(
            45,
            1007,
            "All three count banks enrolled 67,108,864 starts. The exposures differ and use native exchange time.",
            "small",
        ),
        text(
            45,
            1041,
            "Inertia here is p₁²/(2ΔE), with p₁ = 2 sin(π/15). Composite values describe this first finite kick.",
            "small",
        ),
    ]
    r += [
        rect(45, 1090, W - 90, 190, "#e2eee7"),
        text(70, 1135, "How the charged-lepton comparison fares", "sub"),
    ]
    gap = case["heavy_minus_light_over_middle_minus_light"]
    r += [
        text(
            70,
            1186,
            f"Material gap ratio   {gap['material']:.5f}     •     Measured charged leptons   {gap['measured_leptons']:.5f}",
            "head",
        ),
        text(
            70,
            1230,
            "(Heavy − light)/(middle − light) removes a common mass unit and zero point. The tested family fails this comparison.",
            "small",
        ),
    ]
    r += [
        text(45, 1341, "A moving vacancy is co-observable", "head"),
        text(
            45,
            1375,
            "Two charts measure current and later position. The vacancy and its positive partner have a guided exchange phase +1.",
            "small",
        ),
        text(
            45,
            1406,
            "Intrinsic spin, electric charge in physical units and gravitational mass need independent readings on that excitation.",
            "small",
        ),
        link(45, 1462, "Guide and clocks", PATHS["mass"]),
        link(325, 1462, "Mobile bands and flight", PATHS["bands"]),
        link(675, 1462, "Position and velocity", PATHS["catalogue"] + "/motion"),
        link(990, 1462, "Two-copy exchange", PATHS["catalogue"] + "/guide_exchange"),
    ]
    return r


def objects(catalogue):
    c = catalogue["candidate_comparisons"]
    v = c["compact_filled_host_vacancy"]
    r = top(
        "MATERIAL PREPARATIONS   /   INSTRUMENTS",
        "What each object carries",
        "A rest line, a recoil response and an active gravitational mass use different instruments.",
    )
    rows = [
        (
            "One vacancy and one excess, measured separately",
            "Rest transfer 2κ = 16 and longitudinal inertia 1 in route units.",
            "Four rest readings span 15.99783–16.00315. Each sign has a positive guided exchange phase.",
            "The local current predicts mean velocities +½, 0 or −½ guide steps per exchange time.",
            PATHS["mass"],
        ),
        (
            "Three- and five-defect negative clusters",
            "Their own store reads the rest lines and recoil on the facing sheet.",
            "The intact bound bands travel to distant owners. The sizes label the enrolled internal populations.",
            "Electric charge, intrinsic spin, exchange statistics and active gravitational mass are open on these bands.",
            PATHS["bands"],
        ),
        (
            "A compact vacancy in a filled federation",
            f"Six-contact repair/store forecast {v['predicted']:.5f}. The held line is {v['observed']:.5f} ± {v['observed_fit_se']:.5f} (fit SE).",
            "The 35-unit component stays inside its launch cell. Its calibrated energy is host- and reference-specific.",
            "Recoil and an independent physical mass unit are required for a free-particle assignment.",
            PATHS["mass"],
        ),
        (
            "One added load confined to a cell",
            "Confined subspace dimensions are 40 on 20 cells, 232 on 80 cells and 952 on 320 cells.",
            "Every chart has a confined line at 51. Five-dimensional charts also admit (101 ± √5)/2.",
            "These counts are dimensions of source modes. A detector verifies the absence of escape on this sector.",
            PATHS["confined"],
        ),
        (
            "Three loads on a cell face",
            "Selected line 100.44847. The one-plus-two separation threshold is 129.76437. Binding gap 29.31590.",
            "On the energy-filtered sharp-face preparation the orbital SU(3) singlet fraction is 44.985% conditional on",
            "three admitted triplets. A physical quark charge, baryon spin and centre-of-mass rest mass remain open.",
            PATHS["colour"],
        ),
        (
            "Local sharp words on one cell",
            "The resting gap of a moving object cannot be read off a single terminal word.",
            "Each atlas tile reports mean formation energy, variance, local repair load, rotational multiplicity",
            "and shape-changing exchanges. Spin, gauge colour, recoil, velocity and active mass are unmeasured here.",
            PATHS["catalogue"],
        ),
    ]
    for i, (name, a, b, d, url) in enumerate(rows):
        y = 263 + 196 * i
        r.extend(
            [
                text(45, y, name, "sub"),
                text(45, y + 43, a, "small"),
                text(45, y + 72, b, "small"),
                text(45, y + 101, d, "small"),
                link(45, y + 133, "Preparation and detector records ↗", url),
                rule(45, y + 151, W - 90),
            ]
        )
    r += [
        text(
            45,
            1473,
            "Physical gravitational mass requires a common calibrated response in independent exterior clocks or free trajectories.",
            "small",
            MUTED,
        )
    ]
    return r


def gauge(code):
    r = top(
        "ATTACHED FIVE-LEVEL FIELD CODE   /   32 OCCUPATIONS",
        "Field labels in their own construction",
        "Electric Q, hypercharge Y, weak T₃ and centre k below are exact assignments in this code.",
    )
    r.extend(
        [
            text(45, 263, "Six centre-flux classes", "sub"),
            text(45, 309, "k", "label"),
            text(150, 309, "COLOUR TRIALITY", "label"),
            text(430, 309, "WEAK PARITY", "label"),
            text(680, 309, "FERMION MULTIPLETS", "label"),
            text(1150, 309, "BOSONS", "label"),
        ]
    )
    for i in range(6):
        z = code["class_table"][str(i)]
        y = 351 + i * 45
        r.extend(
            [
                text(45, y, i, "mono"),
                text(150, y, z["colour_triality"], "mono"),
                text(430, y, z["weak_centre_parity"], "mono"),
                text(680, y, ", ".join(z["fermion_multiplets"]), "small"),
                text(1150, y, ", ".join(z["bosons"]) or "—", "small"),
                rule(45, y + 9, W - 90),
            ]
        )
    r.extend(
        [
            text(45, 664, "Every occupation pattern", "sub"),
            text(
                45,
                707,
                "Bit order from right: v1, v2, v3, s1, s2. Antiparticles use the same field dictionary.",
                "small",
                MUTED,
            ),
        ]
    )
    for col in range(2):
        off = 45 + col * 700
        for x, k in [
            (0, "BITS"),
            (107, "FIELD"),
            (320, "Q"),
            (420, "Y"),
            (525, "T₃"),
            (622, "k"),
        ]:
            r.append(text(off + x, 750, k, "label"))
    for p in code["patterns"]:
        i = p["mask"]
        y = 787 + (i % 16) * 34
        off = 45 + (i // 16) * 700
        r.append(f'<g id="field-{i}">')
        for x, value in [
            (0, format(i, "05b")),
            (107, p["name"]),
            (320, p["Q"]),
            (420, p["Y"]),
            (525, p["T3"]),
            (622, p["k"]),
        ]:
            r.append(text(off + x, y, value, "mono"))
        r.append("</g>")
    r.extend(
        [
            text(
                45,
                1381,
                "Different generations share these centre labels. Transferring a label to a mobile native defect needs a same-source gauge read.",
                "small",
            ),
            link(
                45,
                1462,
                "Five-level model, flux operator and exact checks ↗",
                PATHS["gauge"],
            ),
        ]
    )
    return r


def census_guide(catalogue, particle_rows, resolution):
    s = catalogue["sharp_cell"]
    widths = ", ".join(f"{row['record_classes']:,}" for row in resolution["by_width"])
    r = top(
        "FINITE CENSUS   /   READING THE ATLAS",
        "The legend and identifications",
        "Two calibrated charts compare load words up to proper rotations of a twelve-port cell.",
    )
    r.extend(
        [
            text(45, 282, f"{s['orbits']:,} shapes", "num"),
            text(535, 282, "91 inventories", "num"),
            text(1050, 282, "9 protected", "num"),
            text(45, 329, "531,441 terminal words in all orientations.", "small"),
            text(535, 329, "Counts (n₀,n₁,n₂) survive exchange.", "small"),
            text(1050, 329, "3 uniform + 6 one-exception.", "small"),
            text(45, 399, "How to read a tile", "sub"),
            text(
                45,
                446,
                "The 4 × 3 readout runs left to right from port 0 to port 11. It indexes addresses. It carries no spatial length unit.",
                "small",
            ),
            text(
                45,
                479,
                "Open ring = load 0. Teal filled disc = load 1. Ochre diamond = load 2. The colours encode the port reading.",
                "small",
            ),
            text(
                45,
                512,
                "C = Σ nᵢ² + Σseams(nᵢ−nⱼ)². B counts unequal seams. E = 8C + B/2. The energy variance on a sharp word is B/4.",
                "small",
            ),
            text(
                45,
                545,
                "X counts single exchanges that change the shape. R is the number of proper orientations. A teal edge marks X = 0.",
                "small",
            ),
            text(
                45,
                578,
                "Each tile’s amplitude, intrinsic spin, gauge colour, velocity, kinetic mass and active mass need separate preparations.",
                "small",
            ),
            text(
                45,
                611,
                f"With hidden source orientation, full histograms on 1, 2, 3 and 4 ports resolve {widths} classes respectively.",
                "small",
            ),
            text(45, 651, "What can share one energy?", "sub"),
            text(
                45,
                695,
                "452 distinct mean energies span all 9,099 shapes. Exactly 78 energies identify a single shape. At E = 523 there are 128.",
                "small",
            ),
            text(
                45,
                728,
                "At E = 101, the two shapes have port separations two and three. Both charts resolved them in every time-zero trial.",
                "small",
            ),
            text(45, 801, "Particle register across the program", "sub"),
            text(
                45,
                844,
                "Grades apply to the named entry in the research register. A grade includes evidence from its stated construction.",
                "small",
            ),
        ]
    )
    for i, item in enumerate(particle_rows):
        col = i // 7
        y = 902 + (i % 7) * 49
        off = 45 + col * 463
        name = item["name"].split(" (")[0].split(" and ")[0]
        r.extend(
            [
                text(off, y, name, "small"),
                text(
                    off + 292,
                    y,
                    item["status"],
                    "small",
                    TEAL if item["status"] != "Open" else RED,
                ),
            ]
        )
    r.extend(
        [
            text(
                45,
                1325,
                "The register supplies the instruments and grades. The last three panels give the closest candidates for all 17 elementary types.",
                "small",
            ),
            text(
                45,
                1370,
                "The plates below contain one labelled tile for every rotation class. Search an exact twelve-digit word in the SVG.",
                "small",
            ),
            link(45, 1462, "Particle identifications ↗", PATHS["records"]),
        ]
    )
    return r


def additional_measurements(catalogue):
    def heading(k, title):
        return [
            rect(0, 0, W, 740, WHITE),
            rect(0, 0, W, 7, TEAL),
            text(40, 51, k, "label"),
            text(40, 117, title, "sub"),
            rule(40, 144, W - 80),
        ]

    counts = Counter(energy(row) for row in catalogue["shapes"])
    protected = [row for row in catalogue["shapes"] if row[4] == 0]
    assert len(protected) == 9 and all(counts[energy(row)] == 1 for row in protected)
    a = heading(
        "PROTECTION   /   COMPLETE SHARP-WORD TEST",
        "All nine exchange-protected shapes",
    )
    fields = [
        (40, "CANONICAL PORT WORD"),
        (410, "LOADS (0, 1, 2)"),
        (780, "MEAN ENERGY"),
        (1030, "VARIANCE"),
        (1235, "ORIENTATIONS"),
    ]
    a.extend(text(x, 184, t, "label") for x, t in fields)
    for i, row in enumerate(sorted(protected, key=energy)):
        word, r, c, b, _ = row
        y = 226 + 42 * i
        vals = [
            word,
            tuple(word.count(str(k)) for k in range(3)),
            number(energy(row)),
            number(Fraction(b, 4)),
            r,
        ]
        a.extend(text(x, y, v, "mono") for (x, _), v in zip(fields, vals, strict=True))
    a += [
        text(
            40,
            627,
            "At the native cost each of these nine means picks out exactly one shape across the full 9,099-shape census.",
            "small",
        ),
        text(
            40,
            666,
            "The three uniform words have zero variance. The six exceptional ports can move while retaining their shape.",
            "small",
        ),
    ]
    b = heading(
        "SPIN AND COLOUR   /   NAMED INSTRUMENTS",
        "Where positive quantum-number readings occur",
    )
    b += [
        text(
            40,
            207,
            "Signed spin-bearing excitation on a periodic interacting ring",
            "head",
        ),
        text(
            40,
            250,
            "An eight-site Weyl contact ring supplies fermionic spinors. A local pump changes the material sign by ±1.",
            "small",
        ),
        text(
            40,
            285,
            "Two regional gates pass on about 0.099872% of original starts. On each pass the remote sign is definite.",
            "small",
        ),
        text(
            40,
            320,
            "The untouched spin reference and a neighbouring receiver give Bell overlap 0.73487–0.73498, above ½.",
            "small",
        ),
        link(
            40,
            360,
            "Spin, source instrument and conditional reception ↗",
            PATHS["spin"],
        ),
        rule(40, 391, W - 80),
        text(40, 459, "Colour readout of a three-load face", "head"),
        text(
            40,
            503,
            "Three admitted orbital triplets have a measured determinant (singlet) component. The physical constituents",
            "small",
        ),
        text(
            40,
            537,
            "still need a quark identification. The five-level gauge dictionary gives separate algebraic assignments.",
            "small",
        ),
        link(40, 577, "Native colour preparation and ports ↗", PATHS["colour"]),
        text(
            40,
            675,
            "Attaching either readout to the three negative guide bands requires the same preparation and detectors.",
            "small",
            MUTED,
        ),
    ]
    d = heading(
        "CONFINEMENT   /   NAMED REFINEMENTS", "All one-load cell gateway classes"
    )
    for x, h in [
        (40, "BOARD"),
        (205, "GATEWAYS"),
        (470, "CELLS"),
        (663, "DIMENSIONS / CELL"),
        (1030, "ENERGIES, MULTIPLICITY"),
    ]:
        d.append(text(x, 195, h, "label"))
    for idx, (board, case) in enumerate(catalogue["confined_one_load"].items()):
        for j, row in enumerate(case["cell_charts"]):
            y = 252 + 62 * (2 * idx + j)
            simple = row["dimension"] == 2
            entries = (
                (40, board),
                (205, ", ".join(map(str, row["gateways"]))),
                (470, row["cells"]),
                (663, row["dimension"]),
                (1030, "51 × 2" if simple else "51 × 3, E₋ × 1, E₊ × 1"),
            )
            d.extend(text(x, y, v, "mono") for x, v in entries)
    d += [
        text(
            40,
            647,
            "The two side lines have energies E₋ = (101 − √5)/2 and E₊ = (101 + √5)/2.",
            "small",
        ),
        link(
            40,
            695,
            "Gateway confinement certificates and home detector ↗",
            PATHS["confined"],
        ),
    ]
    e = heading(
        "MASS MEASUREMENTS   /   DIFFERENT PREPARATIONS",
        "Which meaning of mass was tested?",
    )
    e += [
        text(40, 211, "Rest and inertia", "head"),
        text(
            40,
            254,
            "A store and clock read the rest transfer. A known momentum change and its energy increment give inertia.",
            "small",
        ),
        text(
            40,
            293,
            "On the one-exception guide, halving the native mismatch cost halves the rest energy and preserves inertia 1.",
            "small",
        ),
        text(40, 358, "Neutral polar-ring dimer", "head"),
        text(
            40,
            401,
            "A separately prepared polar ring gives an internal-neutral reversal, rest cost 39.91317 and positive recoil.",
            "small",
        ),
        text(
            40,
            438,
            "At exposure 64 the reversal travels to a different owner on 81.03–81.12% of starts across five preparations.",
            "small",
        ),
        link(40, 475, "Neutrality, resting fringe and mobility ↗", PATHS["polar"]),
        text(40, 538, "Active gravitational mass", "head"),
        text(
            40,
            581,
            "The pressureless sphere weighs a counted source with light and free release at ordinary coupling.",
            "small",
        ),
        text(
            40,
            619,
            "For the matched spherical sources the extra mass length is 1/66. Each catalogue defect needs its own stress link.",
            "small",
        ),
        link(
            40,
            674,
            "Regional preparation and independent exterior instruments ↗",
            PATHS["sphere"],
        ),
    ]
    return a, b, d, e


def elementary_sections(shortlist):
    rows = shortlist["candidates"]
    assert len(rows) == 17
    conjugates = {
        channel["family"]: channel
        for channel in shortlist["charge_channels"]
        if channel["family"] != "W"
    }
    labels = [
        (
            "Quarks and antiquarks",
            "Observers resolve +⅔ and −⅓ of a material unit. Three flavours share each reading.",
        ),
        (
            "Charged leptons and neutrinos",
            "A family guess needs a signed production and detection channel that observers can compare in the same material.",
        ),
        (
            "Gauge bosons and the Higgs",
            "The best leads range from a transferred field quantum to a current algebra or a measured scalar interaction.",
        ),
    ]
    panels = []
    for i, (title, description) in enumerate(labels):
        section = rows[:6] if i == 0 else rows[6:12] if i == 1 else rows[12:]
        t = [
            rect(0, 0, W, PLATE_H, PAPER),
            rect(0, 0, W, 8, TEAL),
            text(
                40,
                48,
                "STANDARD MODEL CANDIDATES   /   INTERVAL ECHO RESEARCH",
                "label",
            ),
            text(40, 119, title, "title"),
            text(40, 170, description, "small"),
            rule(40, 203, W - 80),
        ]
        for j, z in enumerate(section):
            y = 254 + j * 117
            name = z["particle"]
            if z["id"] == "W":
                name = "W⁺ and W⁻"
            particle_charge = z["SM_target_charge_in_e"]
            t.extend(
                [
                    text(40, y, name, "head"),
                    text(
                        40,
                        y + 36,
                        f"SM target   Q/e {particle_charge}   J {z['SM_target_spin']}",
                        "mono",
                        MUTED,
                    ),
                    text(470, y, z["brief_guess"], "head"),
                    text(470, y + 37, z["brief_measurement"], "tiny"),
                    text(470, y + 62, z["apparatus"], "tiny", MUTED),
                    rule(40, y + 73, W - 80),
                ]
            )
            conjugate = conjugates.get(z["id"])
            if conjugate:
                label = f"{conjugate['label']} · target Q/e {conjugate['charge']}"
                t.append(text(40, y + 62, label, "tiny", MUTED))
        if i == 0:
            footer = "Moving one whole material unit between the ends interconverts the two fractional wall preparations."
        elif i == 1:
            footer = "One mass unit fits at most one charged lepton on the eight-site spin ring. The neutral guide resolves harmonics."
        else:
            footer = "Gell-Mann basis: g1/g2 red–green, g4/g5 red–blue, g6/g7 green–blue, g3 and g8 diagonal. Each off-diagonal pair has two phases."
            t.append(
                text(
                    40,
                    880,
                    "The eight gluon components label current directions in a chosen colour frame.",
                    "small",
                )
            )
        t.extend(
            [
                text(40, 948, footer, "small", MUTED),
                link(
                    40,
                    1004,
                    "Full observer records, conjugates, controls and source links ↗",
                    PATHS["catalogue"] + "/particle_search",
                ),
            ]
        )
        panels.append(t)
    return panels


def board_defs():
    parts = ["<defs>"]
    for start in range(3):
        for word_int in range(81):
            n = word_int
            word = ""
            for _ in range(4):
                word = str(n % 3) + word
                n //= 3
            marks = []
            for i, c in enumerate(word):
                x = 5 + 10 * i
                y = 5 + start * 10
                if c == "0":
                    marks.append(
                        f'<circle cx="{x}" cy="{y}" r="3" fill="none" stroke="#82989a"/>'
                    )
                elif c == "1":
                    marks.append(f'<circle cx="{x}" cy="{y}" r="3.6" fill="{TEAL}"/>')
                else:
                    marks.append(
                        f'<path d="M{x} {y - 4.2}l4.2 4.2 -4.2 4.2 -4.2 -4.2z" fill="{GOLD}"/>'
                    )
            parts.append(f'<g id="loads-{start}-{word}">{"".join(marks)}</g>')
    parts.append("</defs>")
    return "".join(parts)


def tile(x, y, row):
    word, rot, c, b, ex = row
    e = number(energy(row))
    v = number(Fraction(b, 4))
    vals = f"E {e} · V {v}"
    title = f"Ports {word}. Inventory ({word.count('0')},{word.count('1')},{word.count('2')}). Mean formation energy {e}, variance {v}, cost C {c}, unequal seams {b}, shape-changing swaps {ex}, orientations {rot}."
    hits = rect(0, 0, 195, 71, WHITE, 'class="hit"')
    if ex == 0:
        hits += rect(0, 0, 3, 71, TEAL)
    chart = "".join(
        f'<use href="#loads-{k}-{word[4 * k : 4 * k + 4]}" xlink:href="#loads-{k}-{word[4 * k : 4 * k + 4]}"/>'
        for k in range(3)
    )
    return (
        f'<g id="shape-{word}" class="tile" transform="translate({x} {y})"><title>{title}</title>'
        + hits
        + f'<g transform="translate(8 10)">{chart}</g>'
        + text(55, 19, word, "word")
        + text(55, 37, vals, "stat")
        + text(55, 54, f"C {c}  B {b}", "stat")
        + text(7, 66, f"X {ex}", "stat")
        + text(139, 54, f"R {rot}", "stat")
        + "</g>"
    )


def draw():
    catalogue = read(HERE / "catalogue.json")
    code = read(ROOT / "code/defect_particle_classes/results.json")
    ledger = read(ROOT / "docs/registers/OBSERVABLES.json")
    particle_rows = [
        {key: row[key] for key in ("id", "name", "status")}
        for row in ledger["rows"]
        if row["category"] == "Particle Catalogue"
        and row["id"] not in {"pc-proton", "pc-neutron", "pc-pions", "pc-hadrons"}
    ]
    for key, value in catalogue["candidate_comparisons"]["source_sha256"].items():
        assert sha256((ROOT / key).read_bytes()).hexdigest() == value, key
    rows = sorted(
        catalogue["shapes"], key=lambda row: (energy(row), row[0].count("2"), row[0])
    )
    assert (
        len(set(r[0] for r in rows)) == len(rows) == 9099
        and sum(r[1] for r in rows) == 531441
    )
    overview = mass_overview(catalogue)
    face_file = ROOT / PATHS["colour"] / "frames.json"
    polar_file = ROOT / PATHS["polar"] / "records.json"
    spin_file = ROOT / PATHS["spin"] / "independent/records.json"
    face = read(face_file)
    assert round(face["energy"], 5) == 100.44847
    assert (
        round(100 * face["sharp_energy_filtered"]["singlet_given_three"], 3) == 44.985
    )
    polar = read(polar_file)
    assert len(polar["panels"][::2]) == 5 and all(
        round(p["rest_gap"], 5) == 39.91317 for p in polar["panels"][::2]
    )
    spin = read(spin_file)
    for branch in spin["signed_branches"]:
        gates = branch["free_readouts"]["half_beat"][
            "simultaneous_signed_charge_and_neighbor_spin"
        ]
        for gate in gates:
            low, high = gate["reference_channel_without_global_terminal_drain"][
                "Bell_overlap_interval"
            ]
            assert low > 0.73487 and high < 0.73498
    shorts = HERE / "particle_search/elementary_candidates.json"
    resolution = HERE / "particle_search/port_resolution.json"
    sources = [
        HERE / "catalogue.json",
        shorts,
        resolution,
        face_file,
        polar_file,
        spin_file,
        ROOT / "code/defect_particle_classes/results.json",
    ]
    facts = json.dumps(
        {
            "sha256": {
                str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
                for p in sources
            },
            "particle_register_projection": {
                "source": "docs/registers/OBSERVABLES.json",
                "fields": ["id", "name", "status"],
                "sha256": sha256(json.dumps(particle_rows, sort_keys=True).encode()).hexdigest(),
            },
            "words": 531441,
            "rotation_classes": 9099,
            "units": "native exchange clock and guide steps",
        }
    )
    compact = document(
        W,
        H,
        overview,
        "Interval Echo | Moving defects",
        "Three native masses, recoil and transport. Includes a unit-independent charged-lepton comparison.",
        facts,
    )
    per = COLS * ROWS
    plates = math.ceil(len(rows) / per)
    width = 4 * (W + PAD) + PAD
    start = H + 3 * PAD + 740
    height = start + math.ceil(plates / 4) * (PLATE_H + PAD) + PAD
    contents = [rect(0, 0, width, height, "#d7e1d9"), board_defs()]
    for i, section in enumerate(
        (overview, objects(catalogue), gauge(code), census_guide(catalogue, particle_rows, read(resolution)))
    ):
        contents.append(group(PAD + i * (W + PAD), PAD, section))
    for i, section in enumerate(additional_measurements(catalogue)):
        contents.append(group(PAD + i * (W + PAD), H + 2 * PAD, section))
    for n in range(plates):
        chunk = rows[n * per : (n + 1) * per]
        p = [
            rect(0, 0, W, PLATE_H, PAPER),
            rect(0, 0, W, 6, TEAL),
            text(24, 39, f"LOCAL SHAPES  /  PLATE {n + 1:03d} OF {plates}", "label"),
            text(
                24,
                90,
                f"Mean formation energy   {number(energy(chunk[0]))} – {number(energy(chunk[-1]))}",
                "sub",
            ),
            text(
                24,
                125,
                "Port order 0–11   •   E mean energy   V variance   C squared mismatch   B unequal seams   X shape-changing swaps   R orientations",
                "small",
                MUTED,
            ),
        ]
        for k, row in enumerate(chunk):
            p.append(tile(24 + (k % COLS) * 205, 147 + (k // COLS) * 73, row))
        px, py = PAD + n % 4 * (W + PAD), start + (n // 4) * (PLATE_H + PAD)
        contents.append(
            f'<view id="plate-{n + 1:03d}" viewBox="{px} {py} {W} {PLATE_H}"/>'
        )
        contents.append(group(px, py, p))
    elementary = elementary_sections(read(shorts))
    for i, panel in enumerate(elementary):
        place = plates + i
        px, py = PAD + place % 4 * (W + PAD), start + (place // 4) * (PLATE_H + PAD)
        assert py + PLATE_H <= height
        contents.append(
            f'<view id="elementary-{i + 1}" viewBox="{px} {py} {W} {PLATE_H}"/>'
        )
        contents.append(group(px, py, panel))
    chart = document(
        W,
        len(elementary) * PLATE_H,
        [group(0, i * PLATE_H, panel) for i, panel in enumerate(elementary)],
        "Elementary particle candidates",
        "One observer-grounded guess for every elementary Standard Model particle type.",
        sha256(shorts.read_bytes()).hexdigest(),
    )
    full = document(
        width,
        height,
        contents,
        "Interval Echo | Complete finite defect atlas",
        "All 9,099 isolated-cell rotation classes, plus the catalogued confined and moving preparations, measured quantities and the separate field-code dictionary.",
        facts,
    )
    return {
        "moving_spectrum.svg": compact,
        "defect_atlas.svg": full,
        "elementary_candidates.svg": chart,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="regenerate the SVG figures"
    )
    args = parser.parse_args()
    for name, content in draw().items():
        path = HERE / name
        if args.write:
            path.write_text(content)
        else:
            assert path.read_text() == content, name
        print(f"{name}  {len(content.encode()):,} bytes")


if __name__ == "__main__":
    main()
