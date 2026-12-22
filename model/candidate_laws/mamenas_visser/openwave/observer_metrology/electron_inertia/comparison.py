"""Physical comparison applied after both motion records and their scale are fixed."""

import json
from pathlib import Path

ME = 0.51099895069
ME_UNCERTAINTY = 0.00000000016


def contained(band, target):
    if band[1] < target[0]:
        return "below"
    if band[0] > target[1]:
        return "above"
    if band[0] <= target[0] and target[1] <= band[1]:
        return "covers"
    return "overlaps"


def compare(report, roles, receipt_hash):
    standard = report["physical_standard"]
    mu, mu_unc = standard["middle_role_mass_MeV_c2"], standard["standard_uncertainty"]
    target = [ME - ME_UNCERTAINTY, ME + ME_UNCERTAINTY]
    ratio_target = [target[0] / (mu + mu_unc), target[1] / (mu - mu_unc)]
    table = {}
    for lab, data in report["motion"].items():
        entries = {}
        for source, methods in data.items():
            if not source.endswith("/terminal"):
                continue
            chart, _, _ = source.split("/")
            for name, pair in methods.items():
                reading = pair["selected"]
                mid = data[source.replace("/terminal", "/middle")][name]["selected"]
                ratio = reading["rest_gap"] / mid["rest_gap"]
                lo, hi = reading["gap_interval"]
                ml, mh = mid["gap_interval"]
                interval = [lo / mh, hi / ml]
                row = {
                    "terminal_to_middle": ratio,
                    "ratio_interval": interval,
                    "physical_ratio_comparison": contained(interval, ratio_target),
                }
                for kick in ("selected", "held"):
                    band = pair[kick]["physical"]["with_one_anchor_uncertainty"]
                    row[kick + "_physical_comparison"] = contained(band, target)
                if "/64/" in source:
                    recoil = roles[chart][lab]["recoil_counting_interval"]
                    band = reading["physical"]["counting_interval"]
                    row["recoil_counting_interval"] = recoil
                    row["overlap_with_recoil"] = (
                        band[0] <= recoil[1] and recoil[0] <= band[1]
                    )
                entries[f"{source}/{name}"] = row
        table[lab] = entries
    return {
        "scope": "Post-acquisition comparison; within-chart ratio is a separate diagnostic.",
        "motion_sha256": receipt_hash,
        "physical_electron_MeV_c2": [ME, ME_UNCERTAINTY],
        "physical_electron_to_muon": ME / mu,
        "physical_ratio_input_band": ratio_target,
        "labs": table,
    }


def replay(result, role_path, digest, clean, check):
    path = Path(__file__).with_name("comparison.json")
    frozen = Path(__file__).with_name("results.json")
    after = json.loads(role_path.read_bytes())["after_decoding"]
    out = compare(result, after, digest(frozen))
    text = json.dumps(clean(out), indent=2, allow_nan=False) + "\n"
    if check and path.read_text() != text:
        raise SystemExit("Post-acquisition electron comparison differs")
    if not check:
        path.write_text(text)
