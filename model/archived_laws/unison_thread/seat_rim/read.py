"""Read the two local trials before comparing them and scoring the third fork."""

from collections import Counter
from io import BytesIO
import json
from math import erf, log, log1p, pi, sin, sqrt
from zipfile import ZipFile

import numpy as np
from scipy.stats import binomtest

from ..seat_stock import eight, refresh
from . import run as r

check = eight.check
EXTERIOR = (294, 213, 300, 221)
FIRST = (0, 3, 64, 2)
PAYLOAD = (258, 259, 270, 257)


def packets(view=r.VIEW, experiment=r):
    book = json.loads((view / "manifest.json").read_bytes())
    check(
        list(book["cases"]) == list(experiment.BOOK)
        and all(
            book[k] == v
            for k, v in json.loads(json.dumps(experiment.pin())).items()
            if k != "numpy"
        ),
        "preparations",
    )
    with ZipFile(view / "recordings.zip") as pack:
        check(pack.namelist() == [k + ".npz" for k in experiment.BOOK], "receipts")
        for key, setting in experiment.BOOK.items():
            line = book["cases"][key]
            seals = line["seals"]
            raw = pack.read(key + ".npz")
            check(
                tuple(line["setting"]) == setting
                and r.s.sha256(raw).hexdigest() == line["file"]
                and len(line["full"]) == 64
                and [s["receiver"] for s in seals]
                == getattr(experiment, "RECEIVERS", [0, 319, 294, 258])
                and len({s["active_sha256"] for s in seals}) == 1
                and all(s["last_repair"] == line["writes"] < s["seal"] for s in seals),
                "wrong history",
            )
            with np.load(BytesIO(raw)) as data:
                a = dict(data)
            check(len(a["word"]) == line["writes"] >= 6, "unavailable")
            yield key, setting, a


def at_zero(word, order):
    """Only the local words on 5 and the position of 3 on 6."""
    if word[1] == 12:
        return 2 if order[1] == 3 else 3
    check(word[1] == 10 and word[2] in (10, 12), "vacancy")
    return 0 if word[2] == 10 else 64


def at_258(word, order):
    """Read the independent answer on the other vacancy fork."""
    if word[1] == 30:
        return 257 if order[1] == 259 else 259
    check(word[1] == 28 and word[2] in (10, 12), "payload vacancy")
    return 258 if word[2] == 10 else 270


def polarity(seats, seat, axis):
    i = seats.index(seat)
    first, last = i % 2, i // 2
    return 2 * (first, last, first ^ last)[axis] - 1


def score(u, v, fallback, a, b):
    if v == 0:
        return fallback
    return polarity(FIRST, u, a) * polarity(EXTERIOR, v, b)


def decode(a, axis):
    """Separate endpoint readings. Do not hand either reader the setting sign."""
    word = a["word"][4]
    visits = np.take_along_axis(
        a["neighbors"][None, :, :], np.argsort(r.PERM[a["slots"][:6]], axis=2), axis=2
    )
    lab = visits[4:6]
    u = at_zero(word[0], lab[1, 0])
    v = refresh.at294(word[294], lab[1, 294])
    payload = at_258(word[258], lab[1, 258])
    fallback = 1 if a["lo"][1, 0] > a["hi"][1, 0] else -1
    y = score(u, v, fallback, axis, axis)
    control = score(u, v, fallback, (axis + 1) % 3, axis)

    # Contact and calibration audit after fixing the two local answers.
    def vacancy(homes):
        loads = word[list(homes), 2] // 3 % 3
        check(sorted(loads) == [0, 1, 1, 1], "loss")
        return homes[int(loads.argmin())]

    check(u == vacancy(FIRST), "local 0")
    for h, c, i, j in ((0, 3, 64, 2), (258, 259, 270, 257)):
        check(
            lab[0, h, 1:].tolist() == [c, i]
            and lab[0, c, 1:].tolist() == [h, j]
            and lab[0, i, 2] == h
            and lab[0, j, 2] == c,
            "missing terminal slots",
        )
        check(
            word[h, 1] // 27 + word[c, 1] // 27 == 1
            and word[i, 2] // 27 == word[j, 2] // 27 == 1,
            "inputs",
        )
    packet = {"word": a["word"], "lab": visits}
    site = eight.SITES[eight.labels(packet)[0]]
    check(v == (site if site in EXTERIOR else 0), "local 294")
    check(payload == vacancy(PAYLOAD), "local 258")
    check(
        np.array_equal(abs(a["hand"]), r.s.law.trigger(a["word"])),
        "read mask",
    )
    margins = []
    for active, edge in ((u == 3, 244), (v == 213, 204), (payload == 259, 283)):
        if active:
            diff = float(a["close"][edge] - 0.5)
            check(diff != 0, "priority tie")
            margins.append(abs(diff))
    hidden_0 = at_zero(word[0], (16, 3, 64))
    hidden_258 = at_258(word[258], (121, 259, 270))
    hidden_294 = refresh.at294(word[294], (295, 213, 300))
    return dict(
        zero=u,
        other=v,
        answer=payload,
        score=y,
        control=control,
        hidden258=int(hidden_258 != payload),
        hidden0=int(hidden_0 != u),
        hidden294=int(hidden_294 != v),
        margins=margins,
    )


def stat(m, g):
    q, k = r.setting(m, g)
    chi = r.angle(k)
    d = erf(k / sqrt(2))
    b = q * d * d
    check(chi < pi / 6, "rim outside chart")
    return dict(
        q=q,
        width=k,
        d=d,
        angle=chi,
        b=b,
        area=16 * pi * b,
        volume=16 * pi * r.stock(q, k),
    )


def signed(groups, *, homogeneous=False):
    n = len(groups)
    yes = sum(t > 0 for t in groups)
    out = dict(
        count=n,
        positive=yes,
        mean=2 * yes / n - 1,
    )
    if homogeneous and n:
        interval = binomtest(yes, n).proportion_ci()
        out["interval95"] = [2 * interval.low - 1, 2 * interval.high - 1]
    return out


def strata(rows):
    def summary(values):
        return signed(values, homogeneous=len({(t["m"], t["g"]) for t in rows}) == 1)

    a = [t["polarity"] * polarity(FIRST, t["zero"], t["axis"]) for t in rows]
    b = [
        t["polarity"] * polarity(EXTERIOR, t["other"], t["axis"])
        for t in rows
        if t["other"]
    ]
    return dict(
        gate=len(b),
        zero=summary(a),
        exterior=summary(b),
        same=summary([t["score"] for t in rows]),
        crossed=summary([t["control"] for t in rows]),
        seats_at_zero=[sum(t["zero"] == h for t in rows) for h in FIRST],
        exterior_seats=[sum(t["other"] == h for t in rows) for h in EXTERIOR],
    )


def evidence(rows, field):
    return sum(log1p(t[field] * stat(t["m"], t["g"])["b"]) for t in rows)


def flag_report(rows):
    counts = Counter((t["flag"], t["answer"]) for t in rows)
    return {
        key: [counts[f, h] for h in PAYLOAD]
        for f, key in enumerate(("revealed", "withheld"))
    }


def comparison(rows, m):
    ref, test = (stat(m, i) for i in range(2))
    check(abs(test["volume"] - ref["volume"]) < 1e-12, "not held")
    diff = test["b"] - ref["b"]
    f = 0.5 + diff / 4
    n = len(rows) // 2
    empirical = signed([2 * t["flag"] - 1 for t in rows])
    # Difference of score means equals 4 times the centred flag frequency.
    # The known per-trial variances here use the two calibrated sampling laws.
    se = sqrt((2 - ref["b"] ** 2 - test["b"] ** 2) / n)
    return dict(
        reference=ref,
        test=test,
        expected_difference=diff,
        expected_se=se,
        empirical_difference=2 * empirical["mean"],
        wrong_fixed_angle=(test["q"] - ref["q"]) * sin(ref["angle"]) ** 2,
        expected_flag=f,
        observed_flag=(empirical["mean"] + 1) / 2,
        eta=log(4) / (64 * pi),
        delta_k=(f - 0.5) * log(4),
        entropy=-f * log(f) - (1 - f) * log((1 - f) / 4),
        counts=flag_report(rows),
    )


def report(view=r.VIEW):
    rows = []
    for key, (m, g, axis, p, j), a in packets(view):
        local = decode(a, axis)
        rows.append(
            dict(
                key=key,
                m=m,
                g=g,
                axis=axis,
                polarity=p,
                replicate=j,
                writes=len(a["word"]),
                **local,
                flag=int(local["score"] == (1 if g else -1)) if m < 2 else None,
            )
        )
    primary = [t for t in rows if t["m"] < 2]
    ordinary = [t for t in rows if t["m"] == 2]
    log_e = evidence(primary, "score")
    cells = {}
    for m, g in ((0, 0), (0, 1), (1, 0), (1, 1), (2, 0)):
        sub = [t for t in rows if (t["m"], t["g"]) == (m, g)]
        cells[f"{m},{g}"] = dict(
            parameters=stat(m, g),
            all=strata(sub),
            axes=[
                dict(
                    axis=a,
                    polarity=p,
                    **strata([t for t in sub if (t["axis"], t["polarity"]) == (a, p)]),
                )
                for a in range(3)
                for p in (-1, 1)
            ],
        )
    return dict(
        n=len(rows),
        writes=sum(t["writes"] for t in rows),
        hidden_order_errors=[
            sum(t[k] for t in rows) for k in ("hidden0", "hidden294", "hidden258")
        ],
        minimum_absolute_margin=min(x for t in rows for x in t["margins"]),
        primary=strata(primary),
        log_e=log_e,
        threshold=log(20),
        success=log_e >= log(20),
        wrong_axis_log_e=evidence(primary, "control"),
        ordinary=strata(ordinary),
        comparisons=[
            comparison([t for t in primary if t["m"] == m], m) for m in range(2)
        ],
        cells=cells,
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
