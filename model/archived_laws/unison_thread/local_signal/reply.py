"""Score a response at A from its own first and second contact records."""

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import sys
import json
import numpy as np
from scipy.special import logsumexp
from . import feedback, packet, read, settle as s

BETS = (0.01, 0.025, 0.05, 0.1, 0.15, 0.2)


def verified(view):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(feedback.BOOK) or any(
        meta[k] != v for k, v in feedback.pin().items() if k != "numpy"
    ):
        raise ValueError("changed run")
    homes = s.rings(1)[0]
    with ZipFile(view / "recordings.zip") as archive:
        if archive.namelist() != [k + ".npz" for k in feedback.BOOK]:
            raise ValueError("different trials")
        for name, (arm, _) in feedback.BOOK.items():
            info = meta["cases"][name]
            a, b = info["seals"]
            t = info["writes"]
            raw = archive.read(name + ".npz")
            if (
                s.sha256(raw).hexdigest() != info["file"]
                or len(info["full"]) != 64
                or a["active_sha256"] != b["active_sha256"]
                or [a["receiver"], b["receiver"]] != [0, 79]
                or a["last_repair"] != t
                or b["last_repair"] != t
            ):
                raise ValueError("delivery")
            with np.load(BytesIO(raw)) as z:
                p = dict(z)
            if (
                p["word"].shape != (min(t, 2), 12, 5, 3)
                or p["offer"].shape != (min(t, 2), 12, 5, 2)
                or p["rate"].shape != (min(t, 1), 12, 4)
                or not np.isfinite(p["rate"]).all()
                or p["swapped"].shape != (12,)
                or p["swapped"].dtype != bool
                or ((arm == "control" or t < 2) and p["swapped"].any())
            ):
                raise ValueError("window")
            packet.verify(homes, p["word"], p["lab"], p["offer"])
            yield arm, info, p


def at_a(own_ad, first_at_m, second_at_m, m):
    """Inputs per station: A's incident pair and two local slot lists."""
    x = read.bit(own_ad)
    early = read.incoming(*first_at_m, m)
    q = read.incoming(*second_at_m, m) if second_at_m is not None else np.zeros_like(x)
    return x, early, q


def station(arm, p):
    homes, _, rev, port = s.rings(1)
    lab, w, o = p["lab"], p["word"], p["offer"]
    if not len(w):
        return np.zeros((10, 12), int)
    x, early, q = at_a(
        o[0, :, 2],
        (lab[0, :, 2], w[0, :, 2]),
        (lab[1, :, 2], w[1, :, 2]) if len(w) == 2 else None,
        homes[:, 1],
    )
    local = o[0][:, [0, 4]]
    h = np.where(read.local_score(port, rev, local, p["rate"][0], 2) >= 0, 1, -1)
    k = np.sign(local[:, 0].sum(-1)).astype(int)
    if not k.all():
        raise ValueError("key tie")
    y, before, odd, direct = np.zeros((4, 12), int)
    if len(w) == 2:
        y = -read.bit(o[1, :, 0])
        if arm == "live":
            np.testing.assert_array_equal(y, k * h)
        i, c = packet.contact(lab[1, :, 1], w[1, :, 1], homes[:, 0])
        j, _ = packet.contact(lab[1, :, 1], w[1, :, 1], homes[:, 2])
        before = i < j
        total = c // 27 + c // 9 % 3
        odd = (total % 2) == 1
        direct = (i + 1 == j) & odd
        np.testing.assert_array_equal(
            q[direct] + 1, total[direct] // 2 + (y[direct] > 0)
        )
    return np.stack([x, early, q, h, k, y, before, odd, direct, p["swapped"]])


def score(product):
    if product.ndim != 2 or (np.abs(product) > 1).any():
        raise ValueError("expected signed hits by sphere and corner")
    z = product.mean(axis=1)
    log_e = logsumexp([np.log1p(b * product).sum() for b in BETS]) - np.log(len(BETS))
    return dict(
        guesses=int(np.count_nonzero(product)),
        right=int((product > 0).sum()),
        mean=float(z.mean()),
        se=float(z.std(ddof=1) / np.sqrt(len(z))),
        log_e=float(log_e),
    )


def report(rows):
    data = np.stack([station(tag, p) for tag, _, p in rows], axis=1)
    x, early, q, h, k, y, before, odd, direct, swapped = data
    hit = x * q * k
    z = hit.mean(axis=1)
    return dict(
        spheres=len(rows),
        writes=sum(r["writes"] for _, r, _ in rows),
        strict=sum(r["strict"] for _, r, _ in rows),
        no_source=sum(r["writes"] == 0 for _, r, _ in rows),
        no_return=sum(r["writes"] < 2 for _, r, _ in rows),
        swaps=int(swapped.sum()),
        opportunities=int(np.count_nonzero(y)),
        before=int(before.sum()),
        odd=int(odd.sum()),
        consecutive_odd=int(direct.sum()),
        reply=score(hit),
        sphere_log_e=float(np.log1p(z).sum()) if z.min() > -1 else "-Infinity",
        early=score(x * early * k),
        blind=score(q * k),
        other=score(x * q * np.roll(k, -1, axis=1)),
        first=score(h * x),
        second=score(q * y),
        corner0=dict(
            reply=score(hit[:, :1]),
            first=score((h * x)[:, :1]),
            second=score((q * y)[:, :1]),
        ),
    )


def audit(view=feedback.VIEW):
    rows = list(verified(view))
    return dict(
        source=s.digest(view / "manifest.json"),
        **{a: report([r for r in rows if r[0] == a]) for a in ("live", "control")},
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        packet.pack(Path(sys.argv[1]), feedback.VIEW, feedback.BOOK)
    print(json.dumps(audit(), indent=1, allow_nan=False))
