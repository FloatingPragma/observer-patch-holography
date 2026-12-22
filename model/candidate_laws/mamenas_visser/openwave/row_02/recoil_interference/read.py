"""Independent standard-library decoder for the admitted Ramsey outcomes."""

import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def analyze(data):
    sources = data["sources"]
    arms = ("parked", "native", "weak", "plate")
    tags = ("matched", "plus", "minus")
    settings = {
        f"{arm}/{tag}/{q}/{xy}"
        for arm in arms
        for tag in tags
        for q in (-2, -1, 1, 2)
        for xy in ("x", "y")
    }
    family = 2 * len(sources) * len(settings)
    assert len(sources) == 18
    details = {}
    refusals = 0
    for source, panels in sources.items():
        assert set(panels) == settings
        signed = {}
        for key, labs in panels.items():
            assert len(labs) == 2
            for lab, row in enumerate(labs):
                assert len(row) == 4 and all(isinstance(n, int) and n >= 0 for n in row)
                refused, plus, minus, outside = row
                n = plus + minus + outside
                assert n + refused == data["starts_per_lab_setting"] and n > 0
                radius = math.sqrt(2 * math.log(2 * family / 0.01) / n)
                signed[key, lab] = ((plus - minus) / n, radius)
                refusals += refused
        record = {}
        for arm in arms:
            for tag in tags:
                for q in (1, 2):
                    for lab in (0, 1):
                        values = []
                        for xy in ("x", "y"):
                            left = signed[f"{arm}/{tag}/{-q}/{xy}", lab]
                            right = signed[f"{arm}/{tag}/{q}/{xy}", lab]
                            values.extend([(left[i] + right[i]) / 2 for i in (0, 1)])
                        record[f"{arm}/{tag}/{q}/{lab}"] = values
        details[source] = record

    def collect(arm, tag):
        return [
            values
            for row in details.values()
            for key, values in row.items()
            if key.startswith(f"{arm}/{tag}/")
        ]

    matched = collect("native", "matched")
    assert all(x - rx > 0 for x, rx, y, ry in matched)
    summary = {
        "sources": len(sources),
        "station_settings": family,
        "original_starts": family * data["starts_per_lab_setting"],
        "aperture_refusals": refusals,
        "native_matched_max_abs_even_sine": max(abs(y) for x, rx, y, ry in matched),
        "native_matched_min_even_cosine_lower": min(x - rx for x, rx, y, ry in matched),
        "native_matched_max_even_phase_bound_rad": max(
            math.atan2(abs(y) + ry, x - rx) for x, rx, y, ry in matched
        ),
        "quarter_turn_min_matched_negative_sine_lower": min(
            -y - ry for x, rx, y, ry in collect("plate", "matched")
        ),
        "even_sine_radius_max": max(
            values[3] for row in details.values() for values in row.values()
        ),
    }
    for tag in tags:
        hits = [
            key
            for key, row in details.items()
            for q in (1, 2)
            if all(
                abs(row[f"native/{tag}/{q}/{lab}"][2])
                > row[f"native/{tag}/{q}/{lab}"][3]
                for lab in (0, 1)
            )
            and row[f"native/{tag}/{q}/0"][2] * row[f"native/{tag}/{q}/1"][2] > 0
        ]
        summary[f"native_{tag}_two_station_even_sine_resolutions_of_36"] = len(hits)
        summary[f"native_{tag}_max_abs_even_sine"] = max(
            abs(y) for x, rx, y, ry in collect("native", tag)
        )
    resolved_weak = []
    weak_resolved = []
    circular_odd = []
    for source, row in details.items():
        for q in (1, 2):
            weak_diffs = []
            handed_diffs = []
            differences = []
            for lab in (0, 1):
                x, rx, y, ry = row[f"native/matched/{q}/{lab}"]
                wx, wrx, _, _ = row[f"weak/matched/{q}/{lab}"]
                weak_diffs.append(wx - x - wrx - rx)
                differences.append((wx - x, wrx + rx))
                _, _, yp, rp = row[f"native/plus/{q}/{lab}"]
                _, _, ym, rm = row[f"native/minus/{q}/{lab}"]
                handed_diffs.append((yp - ym, rp + rm))
            resolved_weak.append(min(weak_diffs))
            weak_resolved.append(
                all(abs(v) > r for v, r in differences)
                and differences[0][0] * differences[1][0] > 0
            )
            circular_odd.append(
                all(abs(v) > r for v, r in handed_diffs)
                and handed_diffs[0][0] * handed_diffs[1][0] > 0
            )
    summary["weak_minus_native_matched_cos_max_two_lab_lower"] = max(resolved_weak)
    summary["weak_matched_cos_difference_two_station_resolutions_of_36"] = sum(
        weak_resolved
    )
    summary["circular_difference_two_station_resolutions_of_36"] = sum(circular_odd)
    return {
        "summary": summary,
        "detail_order": ["even cosine", "cosine radius", "even sine", "sine radius"],
        "details": details,
    }


if __name__ == "__main__":
    result = analyze(
        json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    )
    print(json.dumps(result["summary"], indent=2))
