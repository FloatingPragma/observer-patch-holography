"""Derive the release table from the campaign and its manifest digests."""

import argparse
from hashlib import sha256

from .archive import HERE, HOST, INPUTS, ORDER, RECEIPTS, SLICE, check, read_verified
from .records import receipt


def render(root=RECEIPTS):
    plan = read_verified("inputs.json", INPUTS, root)
    digest = sha256((root / "campaign.json").read_bytes()).hexdigest()
    report = read_verified("campaign.json", digest, root)
    assert list(report["runs"]) == ORDER
    lines = [
        "# One recorded pass on six spheres and one slice",
        "",
        "[Law](../SPEC.md) · [Run guide](README.md) · [Collider](https://ldc.floatingpragma.ai/v5/catalogue.html) · [Simulation data](https://floatingpragma.ai/experiments/lss202-data.html?law=v5)",
        "",
        f"[Campaign]({HOST}campaign.json) SHA-256 `{digest}`.",
        "",
        "The table counts reporting owners and unordered comparisons with both ends reporting, including abstentions. A pair that becomes strict after its last enrolled visit remains in the final column. Seed 2026120113 on whole spheres and 2026120202 on the cut, sharp shot 0 throughout.",
        "",
        "| Level | Owners | Pairs | Abstentions | Equal | Ties, stayed | Ties, exchanged | Strict repairs | Strict at end |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    more = [
        "## First records and held formations",
        "",
        "Each formation groups strict visits across shared native faces. Only groups with a complete neighbourhood count as complete. Held means that both original members of every visit in that group remain at their birth homes with the required reference. This tests custody through the end of this pass. Particle identity in a reconstructed space requires further comparisons.",
        "",
        "| Level | Origins received by observer 0 | Last exact local version | Complete groups | Held groups | Rim groups | Granted appointments |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    appointments = [
        "## Terminal detector",
        "",
        "Every reporting owner receives a disposition. A grant authorizes a reversible comparison on a copy. A moved single cannot reuse the original stationary reference. Home and formed grants add to the full grant count above. The signed field price is the zero-reference sum on enrolled internal links only.",
        "",
        "| Level | Home grants | Formed grants | Home stock moved | Formed stock moved | Partner moved | Field price × 18 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    hashes = [
        "## Run manifests",
        "",
        "The file and byte columns count the files under each run manifest. Each manifest is an additional file. The inputs and campaign complete the inventory.",
        "",
        "| Run | Files | Bytes | Manifest SHA-256 |",
        "|---|---:|---:|---|",
    ]

    def row(label, *numbers):
        return "| " + label + " | " + " | ".join(f"{n:,}" for n in numbers) + " |"

    files = 0
    size = 0
    for key in ORDER:
        x = report["runs"][key]
        doc = read_verified(x["manifest"], x["sha256"], root)
        fs = check(key, doc, plan)
        assert (
            len(fs) == x["files"]
            and sum(v["bytes"] for v in fs.values()) == x["data_bytes"]
        )
        files += x["files"]
        size += x["data_bytes"]
        s, j = doc["summary"], doc["journal"]
        g = s["group_counts"]
        label = "202 cut" if key == SLICE else str(doc["level"])
        primary, _ = receipt(key, doc, root)
        appointments.append(
            row(
                label,
                *primary["core_acquisitions_by_reference"][1:3],
                *primary["core_reference_counts"][3:6],
                s["price_times_18"],
            )
        )
        lines.append(
            row(
                label,
                s["core"],
                s["offers"],
                s["abstained"],
                s["quiet"],
                g["tie_stay"],
                g["tie_exchange"],
                s["strict"],
                s["residual_strict"],
            )
        )
        more.append(
            row(
                label,
                j["origin_count"],
                j["last_exact_version"],
                s["complete_footprints"],
                s["all_members_retained"],
                s["rim_footprints"],
                s["booked"],
            )
        )
        hashes.append(
            f"| [{key}](receipts/{x['manifest']}) | {x['files']} | {x['data_bytes']:,} | `{x['sha256']}` |"
        )
    assert key == SLICE
    lines.extend(
        [
            "",
            f"On the cut {s['crossing']:,} additional contacts cross the core boundary. The degree check gives $2P+C=3N$, with $P$ internal pairs, $C$ crossings and $N$ reporting owners. The {s['residual_strict']:,} final strict comparisons count enrolled internal pairs only. Neither a dependency depth nor a pass measures elapsed proper time.",
            "",
        ]
    )
    more.extend(
        [
            "",
            f"On the cut {s['complete_with_unread_field']:,} complete groups have at least one unread field. Completeness of the footprint and completeness of the field measurement are separate checks. Observer 0 has a first possible halo receipt at its own version {j['first_halo_version']:,}. For the other six observers use their [individual stops]({HOST}{SLICE}/journals/histories.json).",
            "",
        ]
    )
    hashes.extend(
        [
            "",
            f"The seven runs contain {files} measurement files and {size:,} bytes before manifests. The [input hashes](receipts/inputs.json) bind the source files and geometry.",
            "",
        ]
    )
    return "\n".join(lines + more + appointments + [""] + hashes)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    text = render()
    path = HERE / "RESULTS.md"
    if args.check:
        assert path.read_text() == text
    else:
        path.write_text(text)
