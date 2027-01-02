"""Create or check candidate scorecards and replay the archived checklist."""

import argparse
from itertools import groupby
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

LAWS = Path(__file__).resolve().parents[1] / "candidate_laws"
ARCHIVED_GUIDE = Path(__file__).with_name("requirements_e3639d1446.txt")
HEADING = "## Common scorecard"
FULL_HEADER = "| ID | What the law must establish | Status | Evidence or first open premise |"
COMPACT_HEADER = "| ID | Criterion | Status | Evidence or first open premise |"
DIVIDER = "|---|---|---|---|"
REFERENCE_LAW = "level_indexed_repair"
STATES = ("Open", "Conditional", "Partial", "Closed")
OPH = ("A1", "A2", "A3") + tuple(f"OPH-{i:02}" for i in range(1, 21))
OPENWAVE = tuple(f"OW-{i:02}" for i in range(1, 32))


def requirements():
    """Read the current titles, order and exact wording from REQUIREMENTS.md."""
    return _parse_requirements((LAWS / "REQUIREMENTS.md").read_text(encoding="utf-8"))


def _parse_requirements(text):
    lines = [line for line in text.splitlines() if line.startswith("|")]
    if lines[:2] != ["| ID | What the law must establish | Sources and hypotheses |", "|---|---|---|"]:
        raise ValueError("Expected the requirements table")
    rows = []
    for line in lines[2:]:
        row = re.fullmatch(r"\| (A[123]|(?:OPH|OW)-\d+|\*\*\d+\*\*) \| ([^|]+) \| ([^|]*) \|", line)
        if not row:
            raise ValueError(f"Unexpected requirement or extra table: {line}")
        key, _, sources = row.groups()
        if key in OPH and not all(f".{ext}#L" in sources for ext in ("tex", "lean")):
            raise ValueError(f"{key} needs paper and Lean references")
        if key in OPENWAVE and "MODELS.md" not in sources:
            raise ValueError(f"{key} needs the published test")
        rows.append(row.groups())
    if tuple(k for k, _, _ in rows if not k.startswith("*")) != OPH + OPENWAVE:
        raise ValueError("Expected the OPH requirements followed by all 31 OpenWave criteria in order")
    return rows


def section(assessments=None, *, template=False, archived=False, reference_law=False):
    """Repeat the canonical rows. An absent assessment never earns credit."""
    assessments = {} if assessments is None else assessments
    unknown = set(assessments).difference(OPH, OPENWAVE)
    if unknown:
        raise ValueError(f"Unknown requirements: {sorted(unknown)}")
    ready = reference_law or all(assessments.get(key, ["Open"])[0] == "Closed" for key in OPH)
    # Duet, Rays and Return Vote replay the proof map and rows from their assessment.
    guide_file = ARCHIVED_GUIDE if archived else LAWS / "REQUIREMENTS.md"
    source = guide_file.read_text(encoding="utf-8")
    proof_map = re.search(r"\[OPH proof map\]\(([^)]+)\)", source)
    if not proof_map:
        raise ValueError("Missing OPH proof map in REQUIREMENTS.md")
    prefix = "" if template else "../"
    guide = "../../candidate_laws/" if archived else prefix
    decision = ("Assess all 31 OpenWave readings on this same law." if ready else
                "OpenWave is deferred until every OPH row closes on this law.")
    if reference_law:
        decision = "Assess all 31 OpenWave readings locally on the official OPH reference law."
    lines = [
        HEADING, "",
        f"[Requirements and evidence guide]({guide}REQUIREMENTS.md) · {decision}",
        "",
        f"**Start with [A1–A3]({prefix}../../docs/BASIS.md#the-three-premises).** "
        f"Read the [paper’s proof map]({prefix}{proof_map[1]}) "
        f"and the [Lean hypotheses]({prefix}../../Lean/README.md#what-a-law-has-to-establish) for the intended prediction. "
        "Work back from the observer’s prediction to the first unproved hypotheses. "
        "Identify which of them the same primitive repair can establish together. "
        "In the last column cite a proof about the actual repair or a named observer’s delivered records on a settled sphere. "
        "Mark a result conditional when it relies on a supplied input the law must derive, including quantum probabilities and updates.",
        "",
        FULL_HEADER,
        DIVIDER,
    ]
    for key, statement, sources in _parse_requirements(source):
        if key.startswith("*"):
            if reference_law and key == "**7**":
                statement = "**OpenWave · local results on the OPH reference law**"
            lines.append(f"| {key} | {statement} | | |")
            continue
        deferred = key in OPENWAVE and not ready
        default = "Deferred" if deferred else "Open"
        status, note = assessments.get(key, (default, ""))
        allowed = ("Deferred",) if deferred else STATES
        if reference_law and key in OPENWAVE:
            # Preserve past evidence when a formerly deferred review becomes active.
            status = {"Deferred": "Open", "Closed": "Solved"}.get(status, status)
            allowed = ("Open", "Conditional", "Partial", "Solved")
        if status not in allowed:
            raise ValueError(f"{key} has an invalid or premature status: {status}")
        if "|" in note or "\n" in note:
            raise ValueError(f"{key} needs a single line of evidence")
        if status not in ("Open", "Deferred") and not re.search(r"\[[^]]+\]\([^)]+\)", note):
            raise ValueError(f"{key} needs an evidence link")
        sources = sources.replace("](../../", f"]({prefix}../../")
        lines.append(f"| {key} | {statement}<br>{sources} | {status} | {note} |")
    return "\n".join(lines)


def research_premise():
    """Use the same research instruction in new compact and expanded cards."""
    text = (LAWS / "REQUIREMENTS.md").read_text(encoding="utf-8")
    heading = "**OPH research premise**"
    start = text.index(heading + "\n\n")
    return text[start:text.index("\n\n", start + len(heading) + 2)]


def compact_template(name):
    lines = [
        f"# {name} scorecard", "",
        "**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE "
        "AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**", "",
        research_premise(), "",
        HEADING, "",
        "The [requirements and evidence guide](../REQUIREMENTS.md) gives each full criterion. "
        "Use Open, Partial or Conditional on any row. A proof from the supplied simulator architecture "
        "that establishes the complete reading earns Demonstrated on an OPH requirement and Solved on an "
        "OpenWave row. Link local records or proof for each non-Open assessment.",
    ]
    for key, statement, _ in requirements():
        if key.startswith("*"):
            continue
        if key in ("A1", "OW-01"):
            title = "OPH" if key == "A1" else "OpenWave"
            lines.extend(["", f"### {title}", "", COMPACT_HEADER, DIVIDER])
        title = statement.removeprefix("**").partition("**")[0].removesuffix(".")
        lines.append(f"| {key} | {title} | Open |  |")
    return "\n".join(lines) + "\n"


def local_evidence(note):
    home = LAWS / REFERENCE_LAW
    for target in re.findall(r"(?<!!)\[[^\]]+\]\(([^)\s]+)\)", note):
        url = urlsplit(target)
        path = Path(unquote(url.path))
        if not url.scheme and not url.netloc and not url.query and url.path and not path.is_absolute():
            resolved = (home / path).resolve()
            if resolved.is_relative_to(LAWS.parents[1]) and resolved.is_file():
                return True
    return False


def check_compact(block):
    if not re.search(r"\[[^\]]+\]\(\.\./REQUIREMENTS\.md(?:#[^)]+)?\)", block):
        raise ValueError("The compact scorecard needs a link to ../REQUIREMENTS.md")
    ids = []
    for table, lines in groupby(block.splitlines(), key=lambda line: line.startswith("|")):
        if not table:
            continue
        header = next(lines)
        if header != COMPACT_HEADER or next(lines, None) != DIVIDER:
            raise ValueError("Unexpected compact scorecard table or header")
        start = len(ids)
        for line in lines:
            cells = line.split("|")
            if len(cells) != 6 or cells[-1]:
                raise ValueError(f"Malformed compact scorecard row: {line}")
            key, title, status, note = (v.strip() for v in cells[1:-1])
            full = "Solved" if key in OPENWAVE else "Demonstrated"
            if not title or status not in {"Open", "Partial", "Conditional", full}:
                raise ValueError(f"{key} needs a criterion and one of Open, Partial, Conditional or {full}")
            if status != "Open" and not local_evidence(note):
                raise ValueError(f"{key} needs a local evidence link to a repository file")
            ids.append(key)
        if len(ids) == start:
            raise ValueError("Empty compact scorecard table")
    canonical = [key for key, _, _ in requirements() if not key.startswith("*")]
    if ids != canonical:
        raise ValueError("Review missing, duplicate or changed IDs before syncing")


def template(name=None, *, reference_law=False):
    if reference_law:
        return compact_template(name or "Level-indexed repair")
    title = f"# {name} scorecard" if name else "# Default candidate scorecard"
    root = "../../.." if name else "../.."
    return f"""{title}

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

{research_premise()}

Record the measurement alongside the exact premise it closes. When every premise in the finite chain is discharged on the same law and domain, record the predicted reading even below detector resolution. [Premise closure]({root}/AGENTS.md#closing-a-physical-premise)

Record one law and version. Link its executable and memory rule. Name the preparation, legal schedules, observers, clocks, received records and domain.

**First decision.** Which operation supplies the complete A1 current? Which comparison checks A2 under a turn and across an overlap? What selects the A3 minimum? Give the cheapest counterexample test and the observation that would justify a larger run.

{section(template=name is None, reference_law=reference_law)}

## How to fill in a row

**Open** means the result remains unproved. **Conditional** means a needed input is supplied. **Partial** records an established part with an open implication. **Closed** requires every premise on the same construction and domain. **Deferred** keeps OpenWave for the second stage. These are local assessments. Only OpenWave awards official marks.

Give the named observer’s prediction, the paper theorem and Lean declaration where available, the repair proof or delivered run receipt, control, uncertainty and first missing premise. Identify what is proved, measured, calibrated, supplied, declared or open. Link longer evidence below the table. A complete finite implication earns its predicted reading even below direct resolution.
"""


def refreshed_card(text, *, archived=False, reference_law=False):
    """Keep the assessments and supporting material when requirement wording changes."""
    if text.count(HEADING + "\n") != 1:
        raise ValueError("Expected one common scorecard")
    before, rest = text.split(HEADING + "\n", 1)
    block, sep, after = rest.partition("\n## ")
    if COMPACT_HEADER in block.splitlines():
        if not reference_law:
            raise ValueError("The compact scorecard is for the official reference law")
        check_compact(block)
        return text
    if reference_law and FULL_HEADER not in block.splitlines():
        raise ValueError("Expected an expanded or compact reference-law scorecard header")
    entries = re.findall(r"^\| (A[123]|(?:OPH|OW)-\d+) \| [^|]+ \| ([^|]+) \| ([^|]*) \|$", block, re.M)
    if tuple(k for k, _, _ in entries) != OPH + OPENWAVE:
        raise ValueError("Review missing, duplicate or changed IDs before syncing")
    expected = section({k: (s, n) for k, s, n in entries}, archived=archived, reference_law=reference_law)
    newline = "\n" if block.endswith("\n") else ""
    return before + expected + newline + sep + after


def check_card(text, *, archived=False, reference_law=False):
    if refreshed_card(text, archived=archived, reference_law=reference_law) != text:
        raise ValueError("Stale or missing requirement, order or OpenWave decision")


def cards():
    """Require a card for each candidate law. Archived cards keep their original wording."""
    for law in sorted(LAWS.iterdir()):
        if law.is_dir() and any((law / f).exists() for f in ("README.md", "SCORECARD.md")):
            yield law / "SCORECARD.md"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--new", metavar="LAW", help="create a scorecard in an existing law directory")
    actions.add_argument("--sync", "--write", action="store_true", help="refresh common wording, preserving grades and evidence")
    actions.add_argument("--check", action="store_true", help="check the default and all retained scorecards")
    args = parser.parse_args()
    if args.new:
        law = LAWS / args.new
        if not re.fullmatch(r"[a-z][a-z0-9_]*", args.new) or law.is_symlink() or not law.is_dir():
            parser.error("Expected a law directory in model/candidate_laws")
        card = template(args.new.replace("_", " ").title(), reference_law=args.new == REFERENCE_LAW)
        with (law / "SCORECARD.md").open("x", encoding="utf-8") as f:
            f.write(card)
        return
    updates = {LAWS / "SCORECARD.md": template()}
    for card in cards():
        try:
            updates[card] = refreshed_card(
                card.read_text(encoding="utf-8"), archived=card.parent.parent != LAWS,
                reference_law=card == LAWS / REFERENCE_LAW / "SCORECARD.md",
            )
        except (OSError, ValueError) as exc:
            parser.error(f"{card.parent.name}: {exc}")
    for path, content in updates.items():
        if not path.exists() or path.read_text(encoding="utf-8") != content:
            if not args.sync:
                parser.error(f"{path.relative_to(LAWS.parent)} is stale")
            path.write_text(content, encoding="utf-8")
        print(f"{path.relative_to(LAWS.parent)} matches the OPH requirements")


if __name__ == "__main__":
    main()
