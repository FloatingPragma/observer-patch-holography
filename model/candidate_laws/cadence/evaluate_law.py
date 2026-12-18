"""Score the Cadence Law candidate with the shared evaluation checks."""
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
        "[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · [Receipt](receipt.json)",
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
                out.append(
                    f"| {r['id']} | {r['title']} | **{ev.STATUS[r['status']]}.** "
                    f"{review['reading']} {review['limit']} "
                    f"[Evidence]({_link(review['source'])}) | {review['expected_mark']} |"
                )
            continue
        out += ["| Row | Requirement | Why OPH needs it | Assessment |", "| --- | --- | --- | --- |"]
        for r in rows:
            refs = [f"[Evidence]({_link(r['evidence'][0])})"] if r["evidence"] else []
            out.append(
                f"| {r['id']} | {r['title']} | {r['why']} | "
                f"**{ev.STATUS[r['status']]}.** {r['note']} {' · '.join(refs)} |"
            )
    out += [
        "",
        "`python -m model.candidate_laws.cadence.evaluate_law --criterion ID` "
        "prints the requirement and the evidence of one row.",
    ]
    return "\n".join(out) + "\n"


def _write_or_check(result: dict, check: bool) -> int:
    targets = {
        LAW / "EVALUATION.json": json.dumps(result, indent=2) + "\n",
        LAW / "SCORECARD.md": scorecard(result),
    }
    if check:
        stale = [p for p, text in targets.items() if not p.exists() or p.read_text(encoding="utf-8") != text]
        if stale:
            for p in stale:
                print(f"stale: {p.relative_to(ROOT)}", file=sys.stderr)
            return 1
        print("evaluation files are current")
        return 0
    for p, text in targets.items():
        p.write_text(text, encoding="utf-8")
        print(f"wrote {p.relative_to(ROOT)}")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate the Cadence Law candidate.")
    parser.add_argument("--write", action="store_true", help="Write EVALUATION.json and SCORECARD.md")
    parser.add_argument("--check", action="store_true", help="Verify EVALUATION.json and SCORECARD.md are current")
    parser.add_argument("--criterion", help="Print one criterion by id")
    args = parser.parse_args(argv)
    result = evaluate()
    if args.criterion:
        for group in result["requirements"]:
            for row in group["criteria"]:
                if row["id"] == args.criterion:
                    print(json.dumps(row, indent=2))
                    return 0
        print(f"unknown criterion: {args.criterion}", file=sys.stderr)
        return 2
    if args.write:
        return _write_or_check(result, check=False)
    if args.check:
        return _write_or_check(result, check=True)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
