"""Transfer the star calibration to the first reconnected visit of the signed nines."""

from hashlib import sha256
import json
from math import cos, hypot, sin
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
CALIBRATION = OUT.parent.parent / "row_26" / "contact_transfer.json"
PINS = {
    "../row_26/contact_transfer_input.json": "9b45e404cdba3a1af0eea6464ae83aefdec58042e23c680a3a85f0f5505783be",
    "nine_native.json": "aa2f184554708f1323a5423d52e184a4373f93b678081fa16e9d53ebfe754382",
    "nine_balance.json": "423593e9f55718a2c12258749b3b36b4f9fa30aabe6b714ab21641a73f59ce42",
}


def inputs():
    for name, pin in PINS.items():
        raw = (OUT.parent / name).read_bytes()
        assert sha256(raw).hexdigest() == pin
        yield json.loads(raw)


def predict(g, k, mean, cut, companion):
    """Use pre-visit marginal measurements only. mean in e, cut in thirds squared."""
    mu = 3 * mean
    nu = cut - companion**2 - 2 * companion * mu
    weights = {1: (nu + 3 * mu) / 4, -3: (nu - mu) / 12}
    weights[0] = 1 - sum(weights.values())
    assert min(weights.values()) > 0
    changed = []
    for x, f in weights.items():
        if x == companion:
            continue
        d = k * (x * x - companion**2) / 8
        w = hypot(g, d)
        moved = f * (g * sin(w) / w) ** 2
        changed.append(
            dict(
                charge=x,
                pair_sum=x + companion,
                frequency=f,
                hop=moved,
                odd=f / 2 - moved * d / g,
                marked_odd=f / 2,
                field=2 * d * moved,
            )
        )
    return dict(channels=changed, net=sum(z["field"] for z in changed))


def signed_control(native, g, k):
    """Use only the measured plus/minus final lower contrast, fixing its phase."""
    plus, minus, *_ = native["terminal_L"][0]
    m = (plus - minus) / (2 * native["unit"])
    d = -9 * k / 8
    w = hypot(g, d)
    f = sin(w) / w
    x = m / (g * f * (d * f - 1j * cos(w)))
    return dict(
        lower_overlap=m,
        plus_i_minus_i=x.imag,
        plus_minus_before=-x.real,
        plus_minus_after=-x.real + 2 * d * m / g,
    )


def report():
    source, native, balance = inputs()
    transfer = json.loads(CALIBRATION.read_text())
    assert transfer["source"] == source["source_digest"]
    g, k = transfer["exchange"], transfer["work_unit"]
    assert balance["nine_sha256"] == native["meter_sha256"]
    assert balance["layers"][2] == [4, 8, 0] and balance["launches"][:2] == ["N", "P"]
    assert balance["manifest"] == native["manifest"]
    scale = native["unit"]
    assert scale == balance["unit"]
    pre = native["stops"][2]
    trials = {}
    for index, side in enumerate(("N", "P")):
        row = predict(
            g,
            k,
            pre["profile"][index][8] / scale,
            pre["square"][index][7] / scale,
            -3 * index,
        )
        before, after = balance["delayed"][0][2:4]
        row["held_positive"] = pre["restored"][0][index] / scale
        row["held_square_change"] = (
            after["square"][8][index] - before["square"][8][index]
        ) / scale
        trials[side] = row
    return dict(
        inputs=PINS,
        exchange=g,
        work_unit=k,
        holders=balance["holders"][8:],
        trials=trials,
        signed=signed_control(native, g, k),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
