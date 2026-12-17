"""Render the scorecard template, law scorecards and evidence ledger."""
from __future__ import annotations

import os
from pathlib import Path

from model.executable_model.laws import package_name

from .assessment import ROOT, SHORT, STATUS, DECISIONS, EVIDENCE_KINDS, comparison_studies

HERE = Path(__file__).resolve().parent
CHECKS = {
    'native_cell': 'Native cell has the fixed 12-port, 30-seam incidence',
    'hermitian': 'Cell generator is Hermitian',
    'locality': 'Every cell coupling joins incident registers',
    'rotations': 'All 60 proper rotations preserve the generator',
    'rank_three_response': 'First distinct cell response level above the ground level has multiplicity three',
    'federation': 'The law acts on complete spheres of 20, 80 and 320 cells',
    'seam_cptp': 'Declared discrete seam channels have complete Kraus families on the cell',
    'parameters': 'Every input is declared, and none is a mass, gauge group or space dimension',
}
# The reason each automatic check is in the template. The criteria files give one for every other row.
WHY = {
    'native_cell': 'Twelve ports supply the twelve gauge currents of the Standard Model.',
    'hermitian': 'Quantum evolution needs real energies and conserved probability.',
    'locality': 'An observer acts on its neighbours only.',
    'rotations': 'The gauge and space theorems rest on this symmetry.',
    'rank_three_response': 'Space has three directions.',
    'federation': 'The screen is a sphere of many cells.',
    'seam_cptp': 'The probabilities of every repair add to one.',
    'parameters': 'These are results of OPH and never inputs.',
}
REASON = 'Why OPH needs it'
# Frozen receipts cite these identifiers. Each names one part of the requirement beside it.
COVERED = {
    'FT-PROJECTION': 'A3', 'FT-STRICT-WEDGE': 'FT-CONFLUENCE', 'OBS-05': 'PATCH-04', 'OBS-06': 'OBS-07',
    'PATCH-02': 'OBS-01', 'PATCH-07': 'OBS-02', 'PATCH-08': 'OBS-01', 'PATCH-09': 'OBS-01', 'GR-GRAVITON': 'GR-waves',
}
GRADES = {**STATUS, 'pass': 'Pass', 'fail': 'Fail', 'fulfilled': 'Demonstrated', 'fails': 'Counterexample'}


def local_link(source, directory=HERE):
    if source.startswith('https://'):
        return source
    path, marker, fragment = source.partition('#')
    return Path(os.path.relpath(ROOT / path, directory)).as_posix() + marker + fragment


def links(sources, directory=HERE):
    out = []
    for source in dict.fromkeys(sources):
        path, _, fragment = source.partition('#')
        name = Path(path).name
        label = name + (' ' + fragment if fragment.startswith('L') else '')
        out.append(f'[{label}]({local_link(source, directory)})')
    return ' · '.join(out)


def table_row(*cells):
    return '| ' + ' | '.join(str(c).replace('|', r'\|').replace('\n', ' ') for c in cells) + ' |'


def table(*columns):
    return [table_row(*columns), table_row(*['---' for _ in columns])]


def criterion_grade(case, directory=HERE):
    grade = STATUS[case['status']]
    if review := case.get('row_review'):
        source = local_link(review['source'], directory)
        references = f"[Evidence]({source})"
        if experiment := review.get('ldc_experiment'):
            references = f"[{experiment['label']}]({experiment['url']}) · {references}"
        return (f"**{grade}**. {review['reading']} {review['limit']} "
                f"{references} · Expected {review['expected_mark']}")
    measurement = case.get('demonstrated_measurement')
    if measurement is not None:
        source = local_link(measurement['source'], directory)
        link = f"[{measurement['label']}]({source})"
        kind = EVIDENCE_KINDS[measurement['kind']]
        grade = f"**{grade}**. {kind} · {link}"
    elif 'full_credit' in case:
        grade += ' · ' + EVIDENCE_KINDS[case['full_credit']['kind']]
    filing = case.get('filing')
    if filing:
        grade += (f". OpenWave · [{filing['official_status']}]({local_link(filing['decision'], directory)})"
                  f". {filing.get('stage_label', 'Resubmission')} · "
                  f"[{filing['resubmission']}]({local_link(filing['review'], directory)})")
    return grade


def comparison_link(comparison, directory=HERE):
    law = comparison['law']
    label = f"{law} · {comparison['label']}" if 'label' in comparison else law
    return f"[{label}]({local_link(comparison['source'], directory)})"


def collider(result, key):
    view = result.get('collider', {}).get(key)
    return f' · [Collider]({view})' if view else ''


def short(result):
    return SHORT.get(result['candidate'], result['title'])


def measured(result, directory):
    m = result['measurement']
    if m is None:
        return 'Awaiting a registered readout.'
    number = format(m['value'], '.6g')
    if m['standard_error'] is not None:
        number += ' ± ' + format(m['standard_error'], '.2g') + ' (SE)'
    return f"{m['label']} **{number}**. [Data]({local_link(m['source'], directory)})"


def openwave_tally(result, scope=None):
    rows = next(g['criteria'] for g in result['requirements'] if g['id'] == 'openwave')
    assessed = [row for row in rows if scope is None or row['id'] in scope]
    if not assessed:
        return f'0 of {len(rows)} assessed'
    counts = {grade: sum(row['status'] == grade for row in assessed) for grade in STATUS}
    summary = (f"{counts['demonstrated']} D · {counts['partial']} P · "
               f"{counts['open']} O · {counts['counterexample']} C")
    if len(assessed) < len(rows):
        summary += f' ({len(assessed)} of {len(rows)} assessed)'
    return summary


def candidate_table(results, directory, scopes=None):
    scopes = scopes or {}
    lines = table('Candidate', 'Role', 'Scorecard', 'Local OpenWave (D/P/O/C)',
                  'Example on its stated apparatus', 'Reason for its role')
    for r in results:
        folder = f"model/candidate_laws/{package_name(r['candidate'])}"
        name = f"[{short(r)}]({local_link(folder + '/README.md', directory)})"
        card = f"[Scorecard]({local_link(folder + '/SCORECARD.md', directory)})"
        tally = openwave_tally(r, scopes.get(r['candidate']))
        lines.append(table_row(name, r['role'], card, tally, measured(r, directory),
                               DECISIONS.get(r['candidate'], r['summary'])))
    return '\n'.join(lines)


def grouped(results):
    for i, group in enumerate(results[0]['requirements']):
        yield group, list(zip(*(r['requirements'][i]['criteria'] for r in results), strict=True))


def scorecard(results, directory=HERE, *, template=False, scopes=None):
    scopes = scopes or {}
    selected = [set() if template else scopes.get(r['candidate']) for r in results]
    comparison = len(results) > 1
    names = [short(r) for r in results] if comparison else ['Assessment']
    index = local_link('model/candidate_laws/CANDIDATE.md', directory)
    evidence = local_link('model/evaluation/EVIDENCE.md', directory)
    guidance = 'Select a criterion ID to read its acceptance test and the scope of the evidence.'
    coverage = 'Blank cells await an assessment.'
    if template:
        lines = ['# Candidate law scorecard template', '',
                 f'All candidate scorecards use these criteria. Select a law to see its card. [Candidate index]({index})', '']
    elif len(results) == 1:
        result = results[0]
        folder = f"model/candidate_laws/{package_name(result['candidate'])}"
        overview = local_link(folder + '/README.md', directory)
        common = local_link('model/evaluation/SCORECARD.md', directory)
        lines = [f"# {short(result)} scorecard", '',
                 f'[Law overview]({overview}) · [Shared template]({common}) · [Candidate index]({index})', '']
        if result['candidate'] == 'reciprocal_seam_v5':
            world = local_link(folder + '/openwave/world/README.md', directory)
            lines.extend([
                '**The observers’ holographic world.** The 3+1D field under study is the one observers '
                'reconstruct from records on the settled sphere. A detector reports what an observer can '
                'distinguish. Each clock follows that observer’s own records or calibrated modular flow. '
                'Shared spacetime describes the events and measurements observers can agree on.', '',
                f'[How the reconstruction works]({world}) · '
                '[LDC Holographic world](https://ldc.floatingpragma.ai/v5/?mode=world)', '',
                'The evidence distinguishes archived histories from fresh experiments at reconstructed '
                'locations. The cell checks below test the underlying rule. Physical claims require a '
                'prediction for the observers’ readings.', '',
            ])
        if selected[0] is None:
            lines.extend([measured(result, directory), ''])
        elif selected[0]:
            criteria = {case['id'] for group in result['requirements'] for case in group['criteria']}
            keys = set(CHECKS) | criteria | {'joint-' + key for key in result['joint']}
            if selected[0] == keys and all(result['checks'].get(key, {}).get('status') in GRADES for key in CHECKS):
                coverage = f'**All {len(keys)} criteria assessed.** Open rows still require evidence.'
    else:
        lines = ['# Candidate law comparison', '', candidate_table(results, directory, scopes), '']
    lines.extend([
             f'{guidance} {coverage}', '',
             '**Demonstrated** means the evidence meets the stated criterion on its declared domain. **Partial** identifies a measured or proved part and a remaining condition. **Open** means the available evidence leaves the question undecided. **Counterexample** identifies a tested construction or claim contradicted in its stated domain.', '',
             'Several criteria can use the same experiment at different scopes.', '',
             '## Common carrier and parameter checks', '',
             'The harness checks the exposed generator, native register basis and rotations, or the discrete seam channels on the cell. It checks parameter provenance for every candidate. Extra processes require separate tests. The multiplicity is a finite spectrum calculation. Uniform hopping on the icosahedron already has a triplet, and sharp port probabilities cannot distinguish H from −H*. Observer reconstruction is scored separately below.', '',
             *table('What is checked', REASON, *names)])
    for key, title in CHECKS.items():
        cells = []
        for result, scope in zip(results, selected, strict=True):
            check = result['checks'].get(key, {})
            grade = GRADES.get(check.get('status'), 'Unmeasured')
            if summary := check.get('scorecard_summary'):
                grade += f". {summary} [Evidence]({local_link(check['source'], directory)})" + collider(result, key)
            cells.append(grade if scope is None or key in scope else '')
        lines.append(table_row(title, WHY[key], *cells))
    for group, rows in grouped(results):
        purpose = ('Apply the 31 published OpenWave criteria to each declared candidate. '
                   'RER assessments describe the evidence on its stated domain.'
                   if group['id'] == 'openwave' else group['purpose'])
        lines.extend(['', '## ' + group['title'], '', purpose])
        if not template and group['id'] == 'openwave' and any(r['candidate'] == 'reciprocal_seam' for r in results):
            review = local_link('model/candidate_laws/reciprocal_seam/openwave/ROW_REVIEW.md', directory)
            lines.extend(['', 'The [official M10 column](https://github.com/openwave-labs/openwave/blob/'
                          '97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#oph-m10) scores Interval Echo '
                          'at `09f062f7`. Only OW-04 has ⚠️. The other 30 have 🚧. '
                          f'[Reciprocal Seam review]({review}) · All 31 filings are on HOLD. '
                          'Expected marks are our forecasts. 🚧 means the reading is missing or supplied by the '
                          'construction. ⚠️ means the process returns part of the reading with a qualification.'])
        historical = group['id'] == 'observer_benchmarks' and comparison
        if group.get('reference') and (group['id'] != 'observer_benchmarks' or historical):
            lines.extend(['', group['reference']])
        if group.get('sources'):
            lines.extend(['', 'Sources · ' + links(group['sources'], directory)])
        if group['id'] in {'sm-inventory', 'openwave'}:
            for i, (result, scope) in enumerate(zip(results, selected, strict=True)):
                graded = [cases[i] for cases in rows if scope is None or cases[i]['id'] in scope]
                if not graded:
                    continue
                counts = {key: sum(case['status'] == key for case in graded) for key in STATUS}
                nonzero = ', '.join(f"{count} {STATUS[key].lower()}" for key, count in counts.items() if count)
                summary = (f"{nonzero} of {len(rows)}" if len(graded) == len(rows)
                           else f"{len(graded)} of {len(rows)} assessed · {nonzero}")
                lines.extend(['', f"**{short(result)}** · {summary}."])
                if (not comparison and scope is not None and group['id'] == 'openwave' and len(graded) == len(rows)
                        and all(case.get('row_review') for case in graded)):
                    marks = [case['row_review']['expected_mark'] for case in graded]
                    lines.extend(['', f"Local forecast for OpenWave · {marks.count('✅')} full (✅), "
                                  f"{marks.count('⚠️')} partial (⚠️), {marks.count('🚧')} uncredited (🚧). "
                                  "Only OpenWave maintainers award marks."])
        domain = None
        reasons = any(cases[0].get('why') for cases in rows)
        for i, cases in enumerate(rows):
            row = cases[0]
            if row.get('domain') != domain or i == 0:
                domain = row.get('domain')
                if domain:
                    lines.extend(['', '### ' + domain])
                headings = ['Requirement', *([REASON] if reasons else []), *names]
                if historical:
                    headings.append('Historical apparatus and result')
                lines.extend(['', *table(*headings)])
            key = row['id']
            regime = ' (' + row['regime'] + ')' if row.get('regime') else ''
            cells = [f"[{key}]({evidence}#{key.lower()}) {row['title']}{regime}"]
            if reasons:
                cells.append(row['why'])
            for result, case, scope in zip(results, cases, selected, strict=True):
                grade = ''
                if scope is None or key in scope:
                    grade = criterion_grade(case, directory)
                    if case.get('show_evidence_on_scorecard'):
                        if 'row_review' in case:
                            grade += (' <details><summary>Measurements and controls</summary>'
                                      f"{case['note']} {links(case['evidence'], directory)}</details>")
                        elif summary := case.get('scorecard_summary'):
                            # Keep the full note and the complete source list in the evidence ledger.
                            source = local_link(case['evidence'][0], directory)
                            grade += f". {summary} [Evidence]({source})" + collider(result, key)
                        else:
                            cited = case.get('demonstrated_measurement', {}).get('source')
                            sources = [entry for entry in case['evidence'] if entry != cited]
                            grade += f". {case['note']} {links(sources, directory)}".rstrip()
                    for study in comparison_studies(case):
                        grade += f". Comparison · {comparison_link(study, directory)}"
                cells.append(grade)
            if historical:
                cells.append(row['context'])
            lines.append(table_row(*cells))
    lines.extend(['', '## Agreement across theorems and experiments', '',
                  'These requirements demand that the same physical system supply the quantities used in multiple arguments.', '',
                  *table('Joint requirement', REASON, *names)])
    for key, row in results[0]['joint'].items():
        lines.append(table_row(f"[{row['requirement']}]({evidence}#joint-{key})", row['why'],
                               *(GRADES[r['joint'][key]['status']] if scope is None or 'joint-' + key in scope else ''
                                 for r, scope in zip(results, selected, strict=True))))
    lines.extend(['', f'The [full premise register]({evidence}#full-premise-register) gives the role and evidence for each numbered premise.', ''])
    return '\n'.join(lines)


def evidence_ledger(results):
    lines = ['# Candidate evidence ledger', '',
             'Each entry gives the observation or construction required for full credit and the evidence on each candidate. '
             '[Shared scorecard template](SCORECARD.md) · [Candidate scorecards](../candidate_laws/CANDIDATE.md)', '']
    for group, rows in grouped(results):
        lines.extend(['## ' + group['title'], '', group['purpose'], ''])
        for cases in rows:
            row = cases[0]
            lines.extend([f"### {row['id']}", '', f"**{row['title']}.** {row['requires']}", ''])
            if row.get('why'):
                lines.extend([f"{REASON} · {row['why']}", ''])
            if row.get('premises'):
                lines.extend(['Register crosswalk · ' + ', '.join(row['premises']), ''])
            if row.get('context'):
                lines.extend([row['context'], ''])
            lines.extend(['Criterion · ' + links(row['sources']), ''])
            if all(c['status'] == 'open' and c['note'] == row['note'] and c['evidence'] == row['evidence']
                   and not comparison_studies(c) for c in cases):
                detail = links(row['evidence'])
                lines.extend([f"**All three candidates · Open.** {row['note']} {detail}".rstrip() if len(results) == 3
                              else f"**All listed candidates · Open.** {row['note']} {detail}".rstrip(), ''])
            else:
                for r, c in zip(results, cases, strict=True):
                    heading = f"**{short(r)} · {STATUS[c['status']]}.**"
                    if 'row_review' in c:
                        heading = f"**{short(r)}** · {criterion_grade(c)}."
                    elif 'demonstrated_measurement' in c:
                        heading = f"**{short(r)}** · {criterion_grade(c)}."
                    lines.append(f"- {heading} {c['note']} {links(c['evidence'])}".rstrip())
                    if 'full_credit' in c:
                        support = c['full_credit']
                        lines.append(f"  - {EVIDENCE_KINDS[support['kind']]} · {support['scope']} {links([support['source']])}")
                    for comparison in comparison_studies(c):
                        lines.append(f"  - **{comparison['law']}** · {comparison['finding']} "
                                     f"[Comparison study]({local_link(comparison['source'])})")
                lines.append('')
    known = {cases[0]['id'] for _, rows in grouped(results) for cases in rows}
    covered = [(old, row) for old, row in COVERED.items() if row in known]
    if covered:
        lines.extend(['## Identifiers covered by another row', '',
                      'Frozen receipts cite these identifiers. Each is a special case or one part of the row that holds its evidence.', '',
                      *table('Identifier', 'Row'),
                      *(table_row(f'<a id="{old.lower()}"></a>{old}', f'[{row}](#{row.lower()})') for old, row in covered), ''])
    lines.extend(['## Agreement across theorems and experiments', ''])
    for key, definition in results[0]['joint'].items():
        lines.extend(['### JOINT-' + key, '', definition['requirement'], '', f"{REASON} · {definition['why']}", ''])
        for r in results:
            case = r['joint'][key]
            sources = [os.path.normpath(f"model/candidate_laws/{package_name(r['candidate'])}/{s}") for s in case['evidence']]
            note = case['note'] or 'No joint realization is registered.'
            lines.append(f"- **{short(r)} · {GRADES[case['status']]}.** {note} {links(sources)}".rstrip())
        lines.append('')
    lines.extend(['## Full premise register', '',
                  'The register records each theorem assumption and its formal consumers. The role identifies who must supply it. Candidate declarations, including supplied apparatus and imports, are preserved in the individual JSON receipts. An open entry has no full discharge registered for that row.', '',
                  '[Premise rows of the observables register](../../docs/registers/OBSERVABLES.json) · [Role assignments](roles.json)', '',
                  *table('Premise', 'Role', *(short(r) for r in results))])
    for cases in zip(*(r['premises'] for r in results), strict=True):
        row = cases[0]
        lines.append(table_row(f"{row['id']} {row['name']}", row['role'], *(GRADES[c['status']] for c in cases)))
    return '\n'.join(lines) + '\n'
