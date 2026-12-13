# OW-13 · Test for a returned colour excursion under the discrete Reciprocal Seam v3 step

## Row

OW-13, Reciprocal Seam v3, Level 1, discrete area-weighted field step. The
comparison uses the signed visitor response from OW-23. The official M10
pin is Interval Echo at 09f062f7, with partial credit for row 04. This
research keeps OW-13 at its existing local Partial grade and on filing
HOLD. It supplies no running-coupling credit. [Official criterion and M10
score](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#oph-m10) ·
[Maintainer ruling on #783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) ·
[OPH package status](../../../../../../../openwave/README.md)

## Evidence

Teams on 44–48 and 40–56 compare phase coefficients from 32 masked,
dressed product means and an independent 36-mean setting grid. Seven
neighbours supply eight outward readings. At the endpoint each local
contact holds one upper and one lower without a recorded orientation and
the boundary sum is zero. Both arms use the common four-word opening on
observer 0's complete enrolled Level 1 component. The archive is from
release 20261203-electric-seams-v1, seed 2026120113. The public Level 1
manifest and the distinct bundled OPH run index both match their pinned
digests. The field step is magnetic flux first and electric second with
\(h=1/3\), \(\kappa=18\) and merged-face area in native corners over six.

One prescribed full exchange follows completed count \(s\) and its inverse
follows completed count \(r\), with \(0\le s<r\le131\). The inverse precedes
readout at equal count and leaves accumulated radiation and work phases
in place. Equal counts are taken from the readers' c3/c6 journals on a
supplied continuing programme. Among 69,168 histories, the count-133
minimum is \(1/14580\) on 41→61 at \((130,131)\). Contact shifts are
\(0,+1/14580\) and joint signs are \(+1/14580,-1/14580\).
The three-appointment maximum on matched fresh copies gives a worst case
of about 0.0011504485 rad on 46→64 at \((16,17)\). Absolute ratio
agreement in 200 chronological comparisons is within \(10^{-12}\);
\(10^{-10}\) is the rejection tolerance. Each of the eight departures
removes the original triple and leaves no admissible alternative
grouping on any opening word. The group assignment is an operational
finite label.

Integration base c55a7cd06910ad65ba393adc13cf6447b73e047e. Scientific pin
dfc128aa8560bb60f731b6cbb108ab54797087cd. The Arithmon fork and planning
review base is 51baa1866613a3a5659f5c5e4cba1618bf62f244. The input review
found no equivalent comparison in the open PRs or public branch heads.
The v4 extensions test electric readings with different active contacts.
Those numbers do not calibrate these terminal phases. [v4 geometry and timing
context](../../../../../reciprocal_seam_v4/openwave/joint_field/RANGE.md)

The [OW-27 charged hand](../../../row_27/phase_source/stationary/radiation/history/NOTE.md#what-a-charged-hand-retains)
integrates electric readings on a regular chart under a circulation
pulse, with one dressed order comparison. The
[OW-26 held loop](../../../row_26/vacuum_release/retarded/cold/region/disk/held/loop/NOTE.md#make-the-relative-phase-visible)
uses driven closed circulation and a retraced reference. The
[coherent exit](../../coherent_exit/README.md) bounds one round of
disjoint moves using a different preparation and a terminal comparison
on the split placement. The addition here is the signed two-contact
pair after return with the complete finite deadline census.

[Design](DESIGN.md) · [Derivation and budgets](README.md) · [Receipt](result.json) ·
[Independent exact reconstruction](verify.py)

## Replay

From a clean checkout of this research branch, with Python 3.12:

~~~sh
WORK=$(mktemp -d)
python3.12 -m venv "$WORK/model-env"
PY="$WORK/model-env/bin/python"
"$PY" -m pip install -r model/requirements-tests.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
M=model.candidate_laws.reciprocal_seam.openwave
PKG="$M.row_13.collective_charge.temporary_return"
P=model/candidate_laws/reciprocal_seam/openwave/row_13/collective_charge/temporary_return
"$PY" -B -W error -m "$PKG.measure" --check
"$PY" -B -W error -m "$PKG.verify"
"$PY" -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true \
  --pyargs "$PKG.test_return" "$M.row_13.collective_charge.private_cut.test_cut" \
  "$M.row_23.source_scale.test_source"
git clone https://github.com/muellerberndt/large-defect-collider.git "$WORK/collider"
LDC_ROOT="$WORK/collider"
git -C "$LDC_ROOT" switch --detach 2953f43850cf3ccc27a5a48e2ecbc9d5abbc2d49
node "$LDC_ROOT/tools/verify-private-cut.mjs"
cmp "$LDC_ROOT/docs/LSS/data/observer-readings/private-cut.json" "$P/../private_cut/result.json"
node "$LDC_ROOT/tools/sphere-field.mjs" --level 1 --out "$WORK/collider-level1.json"
"$PY" -B "$LDC_ROOT/tools/verify-quiet-meters.py" --research "$PWD"
~~~

The separate local Collider worktree holds the field driver
`temporary-return-field.mjs` and its saved output. Run from that worktree
with Node 22.22.3. The OPH replay used Python 3.12.13, NumPy 2.3.5
and SciPy 1.18.1. The Collider field receipt has SHA-256
053e9f35ffc070d7114496d3121808a4177382c21cd131c5325f326787f04d28.
The driver uses the supported exact SphereField path, including
the two commissioned signed writes, and reproduces all 200 cumulative
electric responses and zero returned boundary sums. The two opening
collars, private phase masks and four dressed terminal products have
calculated banks in OPH. The Collider field replay contains neither
detector trials nor a calibration of those terminal products.

## Falsifier

Arithmon explored the pilot on 12 December. The design commit records its
known targets and the rejection conditions before implementation. Any
in-domain double zero at 133 refutes the primary result. A sign, chart,
ordering, work-phase or terminal-ratio disagreement restricts the conclusion
to the verified layer. The independent census found no double zero at 133
and agreed on all 69,168 cases through count 394. The 200 chronological
comparisons met the ratio tolerance. Setting or output substitutions are
tested separately from the changed-law controls.

## What failed

At 131, 16 histories give the waiting phase readout, including 41→58 at
\((130,131)\). At 132 the same window is blind for 41→61, 43→42, 46→64
and 51→50. The equal 46→49/51→49 late mixture loses both phase shifts,
retaining cosine ratios 0.999901592659 and 0.999923330519. A complete
inverse that also undoes field evolution and work can hide the excursion
entirely. No alternative connected triple assignment survived any of the
eight departures. Settings disclosed before commitment let a setting-aware
replay pass the recovered-harmonic check.

## Checks

- [ ] `python -m model evaluate --check` passes. It reports stale
  v4 EVALUATION.json and the generated model/evaluation/EVIDENCE.md on
  both the untouched base and this branch.
- [x] `python tools/check_observables.py` passes.
- [x] No outcome is put in by hand, and every calibration has declared
  provenance.
- [x] Every status change follows from the evidence above. This research
  changes no status.
- [ ] Coding agent and model used. Codex, GPT-6 as identified by this session.
  The live OPH template lists GPT-6.2 Astra, the newest Claude Fable, and
  Gemini Carbon. GPT-6 is not eligible under that list. Owner review of
  contribution eligibility is required before an OPH research PR.

The two receipt writes were byte-identical. The read-only producer,
independent verifier and 18 targeted tests passed on the reviewed
implementation and follow-up controls. Observables, axiom consistency,
reader style, receipt portability, private-link and docs policy checks
passed. The Linux row 1–19 shard on implementation commit df23998f3
passed with the workflow-pinned Collider at ea5ed60b and the historical
OPH object available. It recorded 1,834 passed, nine skipped, 17 expected
failures and 172 passed subtests. The sandboxed development run's
Row 01 nested Node failure also occurred on untouched upstream and
passed outside the sandbox. The refreshed-digest mutation from
30a2ebf10 passed in the final targeted suite. The optional v4 context
replays were outside this run.

A minimum Collider acquisition would book the late 41→61 departure at
count 130 and return at count 131, with fresh matched waiting copies and
both dressed phase ratios at count 133. Retain all terminal rejections,
check the boundary and support on each arm, and calibrate combined
angular uncertainty below \(1/29160\) radian per sign. The result concerns
a returned disturbance under this schedule. The official stable
three-quark composite criterion requires separate evidence.
