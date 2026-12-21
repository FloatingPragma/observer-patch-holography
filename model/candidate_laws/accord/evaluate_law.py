"""Score the controlled Accord preparation using the shared candidate rubric."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

from model.evaluation import evaluate as ev
from . import evaluation_checks, history, runner
from .openwave import onward, tracks

ROOT = ev.ROOT
LAW = Path(__file__).resolve().parent
ASSESSMENT = LAW / "assessment.json"
PARAMETERS = {
    "targets": dict(
        value=4, quantity="memory targets per central hand", provenance="designed"
    ),
    "bridge": dict(
        value=runner.BRIDGE, quantity="probe coupling", provenance="designed"
    ),
    "duration": dict(
        value=runner.LENGTH,
        quantity="pulse area in exchange units",
        provenance="designed",
    ),
    "odd": dict(
        value=0.5,
        quantity="probability of awarding the odd remainder to the first endpoint",
        provenance="designed",
    ),
    "axes": dict(
        value=12,
        quantity="equally likely probe orientations per endpoint",
        provenance="designed",
    ),
    "opening": dict(
        value=[10, 10], quantity="vacancies and doubles on L0", provenance="designed"
    ),
    "labels": dict(
        value=[5, 5, 5, 5],
        quantity="copies of each initial spin and cost label",
        provenance="designed",
    ),
}


def _link(source):
    path, marker, fragment = source.partition("#")
    if source.startswith("https://"):
        return source
    return Path(os.path.relpath(ROOT / path, LAW)).as_posix() + marker + fragment


def evaluate():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data = json.loads(ASSESSMENT.read_text(encoding="utf-8"))
    rows = []
    for group in data["groups"]:
        for row in group["criteria"]:
            ev.check_row(group["id"], row)
            rows.append(row["id"])
            if (
                group["id"] == "openwave"
                and row["id"] != f"OW-{row['upstream_number']:02d}"
            ):
                ev.fail("OpenWave row number differs from its identifier")
    if len(set(rows)) != len(rows) or [k for k in rows if k.startswith("OW-")] != [
        f"OW-{n:02d}" for n in range(1, 32)
    ]:
        ev.fail(
            "Row identifiers must be unique and cover all 31 OpenWave criteria in order"
        )
    versions = history.verify()
    motion = tracks.verify()
    track = motion["tracks"][motion["longest"]]
    departure = onward.verify()

    def result(source, detail):
        return dict(
            status="pass", source="model/candidate_laws/accord/" + source, detail=detail
        )

    checks = {
        "parameters": ev.parameter_check(sys.modules[__name__]),
        **evaluation_checks.checks(),
        "order": result(
            "HISTORY.md",
            f"The shared order leaves {versions['unordered']:,} contact pairs unordered. All {versions['paired_pages']} two-home page comparisons agree.",
        ),
        "tracks": result(
            "openwave/TRACKS.md",
            f"The longest track has {track['moves']} moves in {track['questions']} holder questions. All {motion['counts']['openings']} opening signs disappear.",
        ),
        "onward": result(
            "openwave/ONWARD.md",
            f"Across {departure['comparisons']} comparisons the next move has probability {departure['same_or_opposite'][2]:.6f} or {departure['other'][2]:.6f} according to probe axis. Both load signs agree.",
        ),
    }
    checks["parameters"]["scorecard_summary"] = (
        "All declared inputs pass the provenance and forbidden-input checks."
    )
    if set(checks) != set(data["checks"]):
        ev.fail("assessment must describe every live check")
    for key, check in checks.items():
        if check["status"] != "pass":
            ev.fail(check["detail"])
        if "source" in check:
            ev.check_source(check["source"])
        checks[key] = {**data["checks"][key], **check}
    return dict(
        schema="oph.law_evaluation.v2",
        candidate="accord",
        title=data["title"],
        summary=data["summary"],
        parameters=PARAMETERS,
        checks=checks,
        requirements=data["groups"],
    )


def scorecard(result: dict) -> str:
    out = [
        f"# Scorecard of {result['title']}",
        "",
        "[The law](README.md) · [Experiments](openwave/README.md) · [Evaluation data](EVALUATION.json) · [Assessment](assessment.json)",
        "",
        result["summary"],
        "",
        "## Checks on the executable and records",
        "",
        "A passing check reproduces the result, including any null finding.",
        "",
        "| What is checked | Why OPH needs it | Result |",
        "| --- | --- | --- |",
    ]
    for c in result["checks"].values():
        detail = c.get("scorecard_summary", c["detail"])
        source = f" [Evidence]({_link(c['source'])})" if "source" in c else ""
        out.append(
            f"| {c['title']} | {c['why']} | {c['status'].capitalize()}. {detail}{source} |"
        )
    for group in result["requirements"]:
        out += ["", f"## {group['title']}", "", group["intro"], ""]
        rows = group["criteria"]
        if group["id"] == "openwave":
            count = {s: sum(r["status"] == s for r in rows) for s in ev.STATUS}
            out += [
                f"{count['demonstrated']} demonstrated, {count['partial']} partial and {count['open']} open of 31. "
                "Only the OpenWave maintainers award marks.",
                "",
                "| Row | Criterion | Assessment | Expected |",
                "| --- | --- | --- | --- |",
            ]
            for r in rows:
                review = r["row_review"]
                detail, mark = "", "—"
                if review["assessed"]:
                    detail = f" {review['reading']} {review['limit']} [Evidence]({_link(review['source'])})"
                    mark = review["expected_mark"]
                out.append(
                    f"| {r['id']} | {r['title']} | **{ev.STATUS[r['status']]}**{detail} | {mark} |"
                )
            continue
        out += [
            "| Row | Requirement | Why OPH needs it | Assessment |",
            "| --- | --- | --- | --- |",
        ]
        for r in rows:
            refs = [f"[Evidence]({_link(r['evidence'][0])})"] if r["evidence"] else []
            refs += [f"[Collider]({r['collider']})"] if "collider" in r else []
            out.append(
                f"| {r['id']} | {r['title']} | {r['why']} | "
                f"**{ev.STATUS[r['status']]}** {r['note']} {' · '.join(refs)} |"
            )
    out += [
        "",
        "`python -m model.candidate_laws.accord.evaluate_law --criterion ID` "
        "prints the requirement and the evidence of one row.",
    ]
    return "\n".join(out) + "\n"


def outputs(result: dict) -> dict[Path, str]:
    return {
        LAW / "EVALUATION.json": json.dumps(result, indent=1, ensure_ascii=False)
        + "\n",
        LAW / "SCORECARD.md": scorecard(result),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--criterion",
        metavar="ID",
        help="print the requirement, grade and evidence of one row",
    )
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument(
        "--write",
        action="store_true",
        help="regenerate EVALUATION.json and SCORECARD.md",
    )
    mode.add_argument(
        "--check", action="store_true", help="verify EVALUATION.json and SCORECARD.md"
    )
    args = ap.parse_args(argv)
    if args.criterion and (args.write or args.check):
        ap.error(
            "--criterion prints one row; --write and --check cover the whole scorecard"
        )
    result = evaluate()
    if args.write or args.check:
        stale = []
        for path, text in outputs(result).items():
            if args.write:
                path.write_text(text, encoding="utf-8")
                print("wrote", path.relative_to(ROOT))
            elif not path.is_file() or path.read_text(encoding="utf-8") != text:
                stale.append(str(path.relative_to(ROOT)))
        if stale:
            print(
                "stale evaluation files: "
                + ", ".join(stale)
                + "; run python -m model.candidate_laws.accord.evaluate_law --write"
            )
            return 1
        if args.check:
            print("evaluation files are current")
        return 0
    if args.criterion:
        rows = {
            r["id"].casefold(): r for g in result["requirements"] for r in g["criteria"]
        }
        rows.update(
            {
                k.casefold(): {
                    **c,
                    "id": k,
                    "requires": c["why"],
                    "note": c["detail"],
                    "evidence": [c.get("source", "")],
                }
                for k, c in result["checks"].items()
            }
        )
        row = rows.get(args.criterion.casefold()) or ap.error(
            f"unknown criterion {args.criterion!r}"
        )
        print(
            row["id"],
            row["title"],
            row["requires"],
            f"{ev.STATUS.get(row['status'], row['status'].capitalize())} · {row['note']}",
            *(f"  {source}" for source in row["evidence"] if source),
            sep="\n",
        )
        return 0
    print(scorecard(result), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
