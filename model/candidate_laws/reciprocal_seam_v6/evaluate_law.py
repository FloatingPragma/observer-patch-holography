"""Score the reciprocal seam v6 candidate law with the shared evaluation checks."""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from model.evaluation import evaluate as ev

from . import candidate as cand

ROOT = Path(__file__).resolve().parents[3]
LAW = Path(__file__).resolve().parent
ASSESSMENT = LAW / "assessment.json"


def _link(source: str) -> str:
    path, marker, fragment = source.partition("#")
    if source.startswith("https://"):
        return source
    return Path(os.path.relpath(ROOT / path, LAW)).as_posix() + marker + fragment


def evaluate():
    data = json.loads(ASSESSMENT.read_text(encoding="utf-8"))
    ids = [row["id"] for group in data["groups"] for row in group["criteria"]]
    if len(ids) != len(set(ids)):
        ev.fail("row ids repeat")
    for group in data["groups"]:
        for row in group["criteria"]:
            ev.check_row(group["id"], row)
    openwave = next(g for g in data["groups"] if g["id"] == "openwave")["criteria"]
    if [r["upstream_number"] for r in openwave] != list(range(1, 32)):
        ev.fail("the OpenWave group lists the 31 criteria in order")
    checks = ev.carrier_checks(cand)
    checks["parameters"] = ev.parameter_check(cand)
    if set(checks) != set(data["checks"]):
        ev.fail("assessment.json names a title and a reason for each live check")
    for key, result in checks.items():
        summary, source = cand.CARRIER_SCOPE.get(key, ("", ""))
        if result["status"] == "pass" and "scorecard_summary" not in result and summary:
            ev.check_source(f"model/candidate_laws/{cand.NAME}/{source}")
            result.update(scorecard_summary=summary, source=f"model/candidate_laws/{cand.NAME}/{source}")
        checks[key] = {**data["checks"][key], **result}
    return {
        "schema": "oph.law_evaluation.v2",
        "candidate": cand.NAME,
        "title": data["title"],
        "summary": data["summary"],
        "parameters": cand.PARAMETERS,
        "checks": checks,
        "requirements": data["groups"],
    }


def scorecard(result: dict) -> str:
    out = [
        f"# Scorecard of {result['title']}",
        "",
        "[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · "
        "[Research](research/README.md) · [OpenWave](openwave/README.md)",
        "",
        result["summary"],
        "",
        "## The cell and the seam rule",
        "",
        "These checks run on every evaluation.",
        "",
        "| What is checked | Why OPH needs it | Result |",
        "| --- | --- | --- |",
    ]
    for c in result["checks"].values():
        detail = c.get("scorecard_summary", c["detail"])
        source = f" [Evidence]({_link(c['source'])})" if "source" in c else ""
        out.append(f"| {c['title']} | {c['why']} | {c['status'].capitalize()}. {detail}{source} |")
    for group in result["requirements"]:
        out += ["", f"## {group['title']}", "", group["intro"], ""]
        rows = group["criteria"]
        if group["id"] == "openwave":
            count = {s: sum(r["status"] == s for r in rows) for s in ev.STATUS}
            marks = {m: sum(r["row_review"]["expected_mark"] == m for r in rows) for m in ev.MARKS}
            out += [
                f"{count['demonstrated']} demonstrated, {count['partial']} partial and {count['open']} open of 31. "
                "Forecast: "
                + ", ".join(f"{n} {ev.MARKS[m]} ({m})" for m, n in marks.items() if n)
                + ". Only the OpenWave maintainers award marks.",
                "",
                "| Row | Criterion | Assessment | Expected |",
                "| --- | --- | --- | --- |",
            ]
            for r in rows:
                review = r["row_review"]
                extra = (
                    f" · [{review['ldc_experiment']['label']}]({review['ldc_experiment']['url']})"
                    if "ldc_experiment" in review
                    else ""
                )
                out.append(
                    f"| {r['id']} | {r['title']} | **{ev.STATUS[r['status']]}.** "
                    f"{review['reading']} {review['limit']} "
                    f"[Evidence]({_link(review['source'])}){extra} | {review['expected_mark']} |"
                )
            continue
        out += ["| Row | Requirement | Why OPH needs it | Assessment |", "| --- | --- | --- | --- |"]
        for r in rows:
            refs = [f"[Evidence]({_link(r['evidence'][0])})"] if r["evidence"] else []
            refs += [f"[Collider]({r['collider']})"] if "collider" in r else []
            out.append(
                f"| {r['id']} | {r['title']} | {r['why']} | "
                f"**{ev.STATUS[r['status']]}.** {r['note']} {' · '.join(refs)} |"
            )
    out += [
        "",
        "`python -m model.candidate_laws.reciprocal_seam_v6.evaluate_law --criterion ID` "
        "prints the requirement and the evidence of one row.",
    ]
    return "\n".join(out) + "\n"


def outputs(result: dict) -> dict[Path, str]:
    return {
        LAW / "EVALUATION.json": json.dumps(result, indent=1, ensure_ascii=False) + "\n",
        LAW / "SCORECARD.md": scorecard(result),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--criterion", metavar="ID", help="print the requirement, grade and evidence of one row")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate EVALUATION.json and SCORECARD.md")
    mode.add_argument("--check", action="store_true", help="verify EVALUATION.json and SCORECARD.md")
    args = ap.parse_args(argv)
    if args.criterion and (args.write or args.check):
        ap.error("--criterion prints one row; --write and --check cover the whole scorecard")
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
                + "; run python -m model.candidate_laws.reciprocal_seam_v6.evaluate_law --write"
            )
            return 1
        if args.check:
            print("evaluation files are current")
        return 0
    if args.criterion:
        rows = {r["id"].casefold(): r for g in result["requirements"] for r in g["criteria"]}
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
        row = rows.get(args.criterion.casefold()) or ap.error(f"unknown criterion {args.criterion!r}")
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
