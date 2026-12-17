"""Score the reciprocal seam law: live checks of the cell and the seam rule, then its assessment.

The checks run on every call. The assessment is the law's assessment.json; every evidence path must exist.
--write regenerates the law's EVALUATION.json and SCORECARD.md, --check verifies them, --criterion ID prints one row.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from urllib.parse import unquote, urlsplit

import numpy as np

from model.executable_model import laws

ROOT = Path(__file__).resolve().parents[2]
LAW = ROOT / 'model' / 'candidate_laws' / laws.NAME
ASSESSMENT = LAW / 'assessment.json'
STATUS = {'demonstrated': 'Demonstrated', 'partial': 'Partial', 'open': 'Open', 'counterexample': 'Counterexample'}
MARKS = {'✅': 'full', '⚠️': 'partial', '🚧': 'without credit', '❌': 'failed'}
PROVENANCE = ('designed', 'calibrated', 'derived')
FORBIDDEN = ('particle mass', 'mass ratio', 'mixing angle', 'spatial dimension', 'number of dimensions',
             'spacetime metric', 'lattice', 'gauge group')
SPECIES_ENERGY = re.compile(r'\b(?:electron|muon|tau|quark|neutrino|higgs)\s+(?:rest\s+)?(?:mass|energy)\b')
COLLIDER = re.compile(r'https://ldc\.floatingpragma\.ai/v\d+/[\w./-]*(?:[?#][\w&=%./#-]+)?')


def fail(message):
    raise SystemExit(f'evaluation error: {message}')


def dense(matrix):
    return matrix.toarray() if hasattr(matrix, 'toarray') else np.asarray(matrix)


def roundoff(value, floor=1e-12):
    """A defect for the receipt. Nonzero roundoff depends on the platform, so it is stated as a bound."""
    return f'below {floor:.1e}' if 0 < value < floor else f'{value:.1e}'


def normalized(matrix):
    """Remove the energy origin, then take the largest remaining entry as the unit."""
    centered = matrix - matrix[0, 0].real * np.eye(len(matrix))
    scale = float(np.abs(centered).max())
    return (centered / scale if scale else centered), scale


def seam_channel_check(cand):
    """Every directed seam write is a complete family of Kraus operators at five contrasts."""
    identity, cases = np.eye(cand.PORT_DIMENSION), 0
    for edge in (e for a, b in cand.LABELLING for e in ((a, b), (b, a))):
        for contrast in np.linspace(*cand.CONTRAST_RANGE, 5):
            family = [np.asarray(k) for k in cand.seam_kraus(edge, float(contrast))]
            if not family or not np.allclose(sum(k.conj().T @ k for k in family), identity, rtol=0, atol=1e-12):
                return {'status': 'fail', 'detail': f'incomplete Kraus family on {edge} at contrast {contrast:g}'}
            cases += 1
    return {'status': 'pass', 'detail': f'{cases} complete Kraus families on the directed cell seams'}


def rank_check(response, generator):
    matrix, (unit, scale) = dense(response), normalized(generator)
    if matrix.shape != generator.shape or np.max(np.abs(matrix - generator)) > 1e-12 * scale:
        return {'status': 'fail', 'detail': 'the declared response differs from the generator'}
    levels = np.sort(np.linalg.eigvalsh(unit))
    tolerance = 8 * len(levels) * np.finfo(float).eps * np.max(np.abs(levels))
    groups = []
    for x in levels:
        if groups and abs(x - groups[-1][0]) <= tolerance:
            groups[-1][1] += 1
        else:
            groups.append([float(x), 1])
    gaps = ', '.join(f'{scale * (x - groups[0][0]):.6f} x{m}' for x, m in groups[1:4])
    return {'status': 'pass' if len(groups) > 1 and groups[1][1] == 3 else 'fail',
            'detail': f'levels above the lowest: {gaps}'}


def sphere_write_check(cand, carrier):
    """Visit every gateway of the 20-, 80- and 320-cell spheres once with the law's own seam write."""
    from model.executable_model.validation import registered_seam_digest
    size = math.isqrt(cand.PORT_DIMENSION)
    family = [np.asarray(k) for k in cand.seam_kraus(cand.LABELLING[0], 0.0)]
    if size * size != cand.PORT_DIMENSION or any(
            len(other) != len(family) or any(not np.array_equal(a, np.asarray(b)) for a, b in zip(family, other))
            for other in (cand.seam_kraus(edge, 0.0) for edge in cand.LABELLING[1:])):
        return {'status': 'partial', 'detail': 'the seam write depends on the seam or acts on unequal stocks'}
    weight, covered = np.abs(np.stack(family)) ** 2, []
    for level in (0, 1, 2):
        sphere = carrier.federation(level)
        try:
            registered_seam_digest(sphere, level)
        except ValueError as exc:
            return {'status': 'fail', 'detail': str(exc)}
        rng = np.random.default_rng(level)
        stock, gateways = rng.integers(size, size=sphere.n // 12), [(a // 12, b // 12) for a, b in sphere.seams if a // 12 != b // 12]
        visits = np.zeros_like(stock)
        for k in rng.permutation(len(gateways)):
            pair = list(gateways[k])
            branch = weight[:, :, size * stock[pair[0]] + stock[pair[1]]].ravel()
            if abs(branch.sum() - 1) > 1e-12:
                return {'status': 'fail', 'detail': f'level {level}: a write loses probability'}
            stock[pair] = divmod(rng.choice(branch.size, p=branch / branch.sum()) % cand.PORT_DIMENSION, size)
            visits[pair] += 1
        if not (visits == 3).all():
            return {'status': 'fail', 'detail': f'level {level}: a cell misses one of its three gateways'}
        covered.append(len(gateways))
    counts = f'{covered[0]}, {covered[1]} and {covered[2]}'
    return {'status': 'pass', 'detail': f'one write on each of the {counts} gateways of the 20-, 80- and 320-cell spheres',
            'scorecard_summary': f'One local write per gateway covers all {counts} gateways of the three spheres.',
            'source': 'model/evaluation/evaluate.py'}


def carrier_checks(cand):
    """The cell, the seam writes and the booked port generator of the law."""
    from model.executable_model import carrier, rotations
    seams = {tuple(sorted(map(int, e))) for e in cand.LABELLING}
    iso = carrier.isomorphism(carrier.CELL_SEAMS, seams) if len(seams) == len(cand.LABELLING) == 30 else None
    out = {'native_cell': {'status': 'pass' if iso is not None else 'fail',
                           'detail': 'the labelling is the fixed cell' if iso is not None else 'the labelling is no 12-port, 30-seam cell'}}
    if iso is None:
        return out
    out['seam_cptp'] = seam_channel_check(cand)
    hand, cell = cand.BOOKED_CELL, carrier.cell()
    if tuple(hand.LABELLING) != tuple(cand.LABELLING):
        fail('the booked hand uses different port labels')
    H, labels = dense(hand.generator(cell)), list(hand.basis(cell))
    if sorted(labels) != [('port', p) for p in range(12)] or H.shape != (12, 12):
        out['locality'] = {'status': 'fail', 'detail': 'the basis is not the twelve ports of one cell'}
        return out
    unit, _ = normalized(H)
    asym = float(np.abs(unit - unit.conj().T).max())
    out['hermitian'] = {'status': 'pass' if asym < 1e-12 else 'fail', 'detail': f'largest asymmetry {roundoff(asym)}'}
    far = sum(1 for i, j in zip(*np.nonzero(np.abs(unit) > 1e-12))
              if i != j and tuple(sorted((labels[i][1], labels[j][1]))) not in seams)
    out['locality'] = {'status': 'pass' if far == 0 else 'fail',
                       'detail': f'{far} couplings between ports that share no seam' if far else 'every coupling joins ports that share a seam'}
    index, inverse = {label: k for k, label in enumerate(labels)}, {v: k for k, v in enumerate(iso)}
    worst, actions = 0.0, {}
    for g in rotations():
        moved = tuple(iso[g[inverse[p]]] for p in range(12))
        P = dense(hand.represent(moved, cell))
        targets = [index[('port', moved[p])] for _, p in labels]
        support = np.zeros(P.shape)
        support[targets, np.arange(12)] = 1
        worst = max(worst, float(np.abs(abs(P) - support).max()), float(np.abs(P @ unit @ P.conj().T - unit).max()))
        actions[moved] = (targets, P[targets, np.arange(12)])
    # One common phase cancels in every record; relative phases between ports survive.
    composition = max((float(np.max(np.abs(rel - rel[0]))) for right, (targets, rp) in actions.items()
                       for left, (_, lp) in actions.items()
                       for rel in [lp[targets] * rp * actions[tuple(left[p] for p in right)][1].conj()]), default=0.0)
    out['rotations'] = {'status': 'pass' if max(worst, composition) < 1e-10 else 'fail',
                        'detail': f'commutes with the sixty rotations of the cell (largest defect {roundoff(max(worst, composition))})'}
    out['rank_three_response'] = rank_check(hand.response(cell), H)
    out['federation'] = sphere_write_check(cand, carrier)
    return out


def parameter_check(cand):
    findings = []
    for name, p in cand.PARAMETERS.items():
        if not isinstance(p, dict) or 'value' not in p or not str(p.get('quantity', '')).strip():
            findings.append(f'{name}: missing parameter value or physical quantity')
            continue
        if p.get('provenance') not in PROVENANCE:
            findings.append(f'{name}: provenance must be one of {PROVENANCE}')
        if p.get('provenance') == 'calibrated' and not p.get('observation'):
            findings.append(f'{name}: a calibrated parameter names the observation it is calibrated on')
        text = re.sub(r'[_-]+', ' ', ' '.join(str(x) for x in (name, p['value'], p['quantity'], p.get('note', ''))).lower())
        findings += [f'{name}: declares a {word}' for word in FORBIDDEN if word in text]
        if SPECIES_ENERGY.search(text):
            findings.append(f'{name}: declares a species rest scale')
    return {'status': 'pass' if not findings else 'fail',
            'detail': '; '.join(findings) or 'declared parameter descriptions pass provenance and forbidden-input checks'}


def check_source(source):
    """An https link, or a repository file with a valid line range or Markdown heading."""
    parsed = urlsplit(source)
    if parsed.scheme == 'https' and parsed.hostname:
        return
    path = ROOT / parsed.path
    if parsed.scheme or parsed.netloc or parsed.query or not path.resolve().is_relative_to(ROOT) or not path.is_file():
        fail(f'unknown evidence {source}')
    if lines := re.fullmatch(r'L([0-9]+)(?:-L([0-9]+))?', parsed.fragment):
        with path.open('rb') as stream:
            if not 1 <= int(lines[1]) <= int(lines[2] or lines[1]) <= sum(1 for _ in stream):
                fail(f'line reference outside {source}')
    elif parsed.fragment and path.suffix == '.md':
        headings = re.findall(r'^#{1,6}\s+(.+?)\s*$', path.read_text(encoding='utf-8'), re.M)
        if unquote(parsed.fragment) not in {re.sub(r'[^\w -]', '', h.lower()).replace(' ', '-') for h in headings}:
            fail(f'unknown Markdown heading in {source}')


def check_row(group, row):
    key, evidence = row.get('id'), row.get('evidence', [])
    texts = ('title', 'requires', 'note') + (() if group == 'openwave' else ('why',))
    if row.get('status') not in STATUS or any(not str(row.get(k, '')).strip() for k in texts) or len(set(evidence)) != len(evidence):
        fail(f'{key}: a row needs a known status, {", ".join(texts)} and distinct evidence')
    for source in evidence:
        check_source(source)
    if row['status'] != 'open' and all(s.startswith('https://') for s in evidence):
        fail(f'{key}: a grade above open needs repository evidence')
    if 'collider' in row and not COLLIDER.fullmatch(row['collider']):
        fail(f'{key}: a Collider link opens a stored experiment')
    if group == 'openwave':
        review = row.get('row_review', {})
        if (review.get('expected_mark') not in MARKS or review.get('source') not in evidence
                or any(not str(review.get(k, '')).strip() for k in ('reading', 'limit'))
                or not COLLIDER.fullmatch(review.get('ldc_experiment', {}).get('url', 'https://ldc.floatingpragma.ai/v5/'))):
            fail(f'{key}: a row review needs a reading, a limit, an expected mark and listed evidence')
        if 'full_credit' in row and (row['status'] != 'demonstrated' or row['full_credit'].get('source') not in evidence):
            fail(f'{key}: full credit needs a demonstrated row and listed evidence')


def evaluate():
    cand, data = laws.load(), json.loads(ASSESSMENT.read_text(encoding='utf-8'))
    ids = [row['id'] for group in data['groups'] for row in group['criteria']]
    if len(ids) != len(set(ids)):
        fail('row ids repeat')
    for group in data['groups']:
        for row in group['criteria']:
            check_row(group['id'], row)
    openwave = next(g for g in data['groups'] if g['id'] == 'openwave')['criteria']
    if [r['upstream_number'] for r in openwave] != list(range(1, 32)):
        fail('the OpenWave group lists the 31 criteria in order')
    checks = carrier_checks(cand)
    checks['parameters'] = parameter_check(cand)
    if set(checks) != set(data['checks']):
        fail('assessment.json names a title and a reason for each live check')
    for key, result in checks.items():
        summary, source = cand.CARRIER_SCOPE.get(key, ('', ''))
        if result['status'] == 'pass' and 'scorecard_summary' not in result and summary:
            check_source(f'model/candidate_laws/{laws.NAME}/{source}')
            result.update(scorecard_summary=summary, source=f'model/candidate_laws/{laws.NAME}/{source}')
        checks[key] = {**data['checks'][key], **result}
    return {'schema': 'oph.law_evaluation.v2', 'candidate': cand.NAME, 'title': data['title'], 'summary': data['summary'],
            'parameters': cand.PARAMETERS, 'checks': checks, 'requirements': data['groups']}


def link(source):
    path, marker, fragment = source.partition('#')
    return source if source.startswith('https://') else Path(os.path.relpath(ROOT / path, LAW)).as_posix() + marker + fragment


def scorecard(result):
    out = [f"# Scorecard of {result['title']}", '', '[The law](README.md) · [Specification](SPEC.md) · '
           '[Evaluation data](EVALUATION.json) · [Collider](https://ldc.floatingpragma.ai/v5/)', '', result['summary'], '',
           '## The cell and the seam rule', '', 'These checks run on every evaluation.', '',
           '| What is checked | Why OPH needs it | Result |', '| --- | --- | --- |']
    for c in result['checks'].values():
        detail = c.get('scorecard_summary', c['detail'])
        source = f" [Evidence]({link(c['source'])})" if 'source' in c else ''
        out.append(f"| {c['title']} | {c['why']} | {c['status'].capitalize()}. {detail}{source} |")
    for group in result['requirements']:
        out += ['', f"## {group['title']}", '', group['intro'], '']
        rows = group['criteria']
        if group['id'] == 'openwave':
            count = {s: sum(r['status'] == s for r in rows) for s in STATUS}
            marks = {m: sum(r['row_review']['expected_mark'] == m for r in rows) for m in MARKS}
            out += [f"{count['demonstrated']} demonstrated, {count['partial']} partial and {count['open']} open of 31. "
                    'Forecast: ' + ', '.join(f'{n} {MARKS[m]} ({m})' for m, n in marks.items() if n) + '. '
                    'Only the OpenWave maintainers award marks.', '', '| Row | Criterion | Assessment | Expected |', '| --- | --- | --- | --- |']
            for r in rows:
                review = r['row_review']
                extra = f" · [{review['ldc_experiment']['label']}]({review['ldc_experiment']['url']})" if 'ldc_experiment' in review else ''
                out.append(f"| {r['id']} | {r['title']} | **{STATUS[r['status']]}.** {review['reading']} {review['limit']} "
                           f"[Evidence]({link(review['source'])}){extra} | {review['expected_mark']} |")
            continue
        out += ['| Row | Requirement | Why OPH needs it | Assessment |', '| --- | --- | --- | --- |']
        for r in rows:
            refs = [f'[Evidence]({link(r["evidence"][0])})'] if r['evidence'] else []
            refs += [f"[Collider]({r['collider']})"] if 'collider' in r else []
            out.append(f"| {r['id']} | {r['title']} | {r['why']} | **{STATUS[r['status']]}.** {r['note']} {' · '.join(refs)} |")
    out += ['', '`python -m model evaluate --criterion ID` prints the requirement and the evidence of one row.']
    return '\n'.join(out) + '\n'


def outputs(result):
    return {LAW / 'EVALUATION.json': json.dumps(result, indent=1, ensure_ascii=False) + '\n',
            LAW / 'SCORECARD.md': scorecard(result)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--criterion', metavar='ID', help='print the requirement, grade and evidence of one row')
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument('--write', action='store_true', help='regenerate EVALUATION.json and SCORECARD.md')
    mode.add_argument('--check', action='store_true', help='verify EVALUATION.json and SCORECARD.md')
    args = ap.parse_args(argv)
    if args.criterion and (args.write or args.check):
        ap.error('--criterion prints one row; --write and --check cover the whole scorecard')
    result = evaluate()
    if args.write or args.check:
        stale = []
        for path, text in outputs(result).items():
            if args.write:
                path.write_text(text, encoding='utf-8')
                print('wrote', path.relative_to(ROOT))
            elif not path.is_file() or path.read_text(encoding='utf-8') != text:
                stale.append(str(path.relative_to(ROOT)))
        if stale:
            print('stale evaluation files: ' + ', '.join(stale) + '; run python -m model evaluate --write')
            return 1
        if args.check:
            print('evaluation files are current')
        return 0
    if args.criterion:
        rows = {r['id'].casefold(): r for g in result['requirements'] for r in g['criteria']}
        rows.update({k.casefold(): {**c, 'id': k, 'requires': c['why'], 'note': c['detail'], 'evidence': [c.get('source', '')]}
                     for k, c in result['checks'].items()})
        row = rows.get(args.criterion.casefold()) or ap.error(f'unknown criterion {args.criterion!r}')
        print(row['id'], row['title'], row['requires'], f"{STATUS.get(row['status'], row['status'].capitalize())} · {row['note']}",
              *(f'  {source}' for source in row['evidence'] if source), sep='\n')
        return 0
    print(scorecard(result), end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
