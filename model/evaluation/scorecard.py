"""Create or check candidate scorecards against the single requirements table."""

import argparse
from hashlib import sha256
from pathlib import Path
import re

LAWS = Path(__file__).resolve().parents[1] / "candidate_laws"
HEADING = "## Common scorecard"
STATES = ("Open", "Conditional", "Partial", "Closed")
OPH = ("A1", "A2", "A3") + tuple(f"OPH-{i:02}" for i in range(1, 21))
OPENWAVE = tuple(f"OW-{i:02}" for i in range(1, 32))


# d126cb7ef3 moved three reports from law_support into the archive. They
# predate this rubric. Preserve their entire assessments (with LF newlines)
# until an explicit migration. A changed file must pass the common schema.
HISTORICAL_REPORTS = {
    "contrast_memory_spherical_v1": "072eae0d616494c7eae1896d7cc3c4705b446e6131a44654a909609c46be25ef",
    "interval_echo_partition_repair": "fdbb100a5e017c5384ee83aa6f97761c461778b1f2765e9f31d96b8a60f4efd9",
    "interval_echo_published_records": "304a20ecfdeb489d6ee58eab858bf38448b2562535990b41efb7a425216ab173",
}


def requirements():
    """Read titles, order and exact wording from REQUIREMENTS.md only."""
    text = (LAWS / "REQUIREMENTS.md").read_text(encoding="utf-8")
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


def section(assessments=None, *, template=False, archived=False):
    """Repeat the canonical rows. An absent assessment never earns credit."""
    assessments = {} if assessments is None else assessments
    unknown = set(assessments).difference(OPH, OPENWAVE)
    if unknown:
        raise ValueError(f"Unknown requirements: {sorted(unknown)}")
    ready = all(assessments.get(key, ["Open"])[0] == "Closed" for key in OPH)
    prefix = "" if template else "../"
    guide = "../../candidate_laws/" if archived else prefix
    decision = ("Assess all 31 OpenWave readings on this same law." if ready else
                "OpenWave is deferred until every OPH row closes on this law.")
    lines = [
        HEADING, "",
        f"[Requirements and evidence guide]({guide}REQUIREMENTS.md) · {decision}",
        "",
        f"**Start with [A1–A3]({prefix}../../docs/BASIS.md#the-three-premises).** "
        f"Read the [paper’s proof map]({prefix}../../flagship/from_observer_consensus_to_standard_physics.tex#L2395) "
        f"and the [Lean hypotheses]({prefix}../../Lean/README.md#what-a-law-has-to-establish) for the intended prediction. "
        "Work back from the observer’s prediction to the first unproved hypotheses. "
        "Identify which of them the same primitive repair can establish together. "
        "In the last column cite a proof about the actual repair or a named observer’s delivered records on a settled sphere. "
        "Mark a result conditional when it relies on a supplied input the law must derive, including quantum probabilities and updates.",
        "",
        "| ID | What the law must establish | Status | Evidence or first open premise |",
        "|---|---|---|---|",
    ]
    for key, statement, sources in requirements():
        if key.startswith("*"):
            lines.append(f"| {key} | {statement} | | |")
            continue
        deferred = key in OPENWAVE and not ready
        default = "Deferred" if deferred else "Open"
        status, note = assessments.get(key, (default, ""))
        if status not in (("Deferred",) if deferred else STATES):
            raise ValueError(f"{key} has an invalid or premature status: {status}")
        if "|" in note or "\n" in note:
            raise ValueError(f"{key} needs a single line of evidence")
        if status not in ("Open", "Deferred") and not re.search(r"\[[^]]+\]\([^)]+\)", note):
            raise ValueError(f"{key} needs an evidence link")
        sources = sources.replace("](../../", f"]({prefix}../../")
        lines.append(f"| {key} | {statement}<br>{sources} | {status} | {note} |")
    return "\n".join(lines)


def template(name=None):
    title = f"# {name} scorecard" if name else "# Default candidate scorecard"
    return f"""{title}

Record one law and version. Link its executable and memory rule. Name the preparation, legal schedules, observers, clocks, received records and domain.

**First decision.** Which operation supplies the complete A1 current? Which comparison checks A2 under a turn and across an overlap? What selects the A3 minimum? Give the cheapest counterexample test and the observation that would justify a larger run.

{section(template=name is None)}

## How to fill in a row

**Open** means the result remains unproved. **Conditional** means a needed input is supplied. **Partial** records an established part with an open implication. **Closed** requires every premise on the same construction and domain. **Deferred** keeps OpenWave for the second stage. These are local assessments. Only OpenWave awards official marks.

Give the named observer’s prediction, the paper theorem and Lean declaration where available, the repair proof or delivered run receipt, control, uncertainty and first missing premise. Identify what is proved, measured, calibrated, supplied, declared or open. Link longer evidence below the table. A complete finite implication earns its predicted reading even below direct resolution.
"""


def refreshed_card(text, *, archived=False):
    """Keep the assessments and supporting material when requirement wording changes."""
    if text.count(HEADING + "\n") != 1:
        raise ValueError("Expected one common scorecard")
    before, rest = text.split(HEADING + "\n", 1)
    block, sep, after = rest.partition("\n## ")
    entries = re.findall(r"^\| (A[123]|(?:OPH|OW)-\d+) \| [^|]+ \| ([^|]+) \| ([^|]*) \|$", block, re.M)
    if tuple(k for k, _, _ in entries) != OPH + OPENWAVE:
        raise ValueError("Review missing, duplicate or changed IDs before syncing")
    expected = section({k: (s, n) for k, s, n in entries}, archived=archived)
    newline = "\n" if block.endswith("\n") else ""
    return before + expected + newline + sep + after


def check_card(text, *, archived=False):
    if refreshed_card(text, archived=archived) != text:
        raise ValueError("Stale or missing requirement, order or OpenWave decision")


def cards():
    """Require a card for each candidate and maintain existing archived cards."""
    for law in sorted(LAWS.iterdir()):
        if law.is_dir() and any((law / f).exists() for f in ("README.md", "SCORECARD.md")):
            yield law / "SCORECARD.md"
    for card in sorted((LAWS.parent / "archived_laws").glob("*/SCORECARD.md")):
        digest = HISTORICAL_REPORTS.get(card.parent.name)
        if digest and sha256(card.read_text(encoding="utf-8").encode()).hexdigest() == digest:
            continue
        yield card


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--new", metavar="LAW", help="create a scorecard in an existing law directory")
    actions.add_argument("--sync", action="store_true", help="refresh common wording, preserving grades and evidence")
    actions.add_argument("--check", action="store_true", help="check the default and all retained scorecards")
    args = parser.parse_args()
    if args.new:
        law = LAWS / args.new
        if not re.fullmatch(r"[a-z][a-z0-9_]*", args.new) or law.is_symlink() or not law.is_dir():
            parser.error("Expected a law directory in model/candidate_laws")
        card = template(args.new.replace("_", " ").title())
        with (law / "SCORECARD.md").open("x", encoding="utf-8") as f:
            f.write(card)
        return
    updates = {LAWS / "SCORECARD.md": template()}
    for card in cards():
        try:
            updates[card] = refreshed_card(
                card.read_text(encoding="utf-8"), archived=card.parent.parent != LAWS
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
