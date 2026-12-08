# Row 12 draft on HOLD: fractional electric character of a native colour stock

**Standing:** local grade **Partial**, expected mark ⚠️, filing on **HOLD**. The [independent audit of 8 December 2026](../../../../../../openwave/12/AUDIT.md) records what holds, what fits, what is not yet shown and what would show it. The [source review](independent_review/REVIEW.md) is written by the session that produced the package; it is no independent review. This document is a research draft; the row's package is in [`openwave/12`](../../../../../../openwave/12/README.md). It is no filed pull request and no upstream award.

## Criterion and standing

The [original row](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) asks for “fractional charge as partial winding on a quark string.” The observation offered is a retained native colour source with one-third calibrated charge, a matching fractional enclosing field record and a coherent electric return of one third of a whole-charge cycle. The coherent return is computed on native source columns and read through the certified unified instrument. Clause by clause: the fractional value is the law's declared charge table (verdict `declared` of the [submission guidelines](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#6-the-form-of-every-test)), the partial winding is read as a closed-loop electric character on supplied apparatus, and a quark string is not yet shown. The records of this interface do not distinguish a localized string from ordinary electric dressing.

No spin, generation, confinement or string-tension claim is included. The reading concerns a static fractional colour source in the specified native process. It does not identify the source as a unique physical quark species.

## Cell text

> ⚠️ A closed-loop electric character at one third of the lower weak frequency, exp(2πi/3) at the whole-charge cycle, is read by the unified pointer on a prepared one-cell colour stock with commissioned coherent control and a retained field reference. The third follows from the law's declared trace-free three-plus-two response and weak calibration. A localized string is not distinguished from ordinary electric dressing.

The cell has 62 words, below the limit of 65. It names the supplied apparatus and the declared source of the third.

## What fixes the one third

Trace balance is declared for every port generator $H_p=P_p-Q_p$ ([specification](../../../SPEC.md#material-repair-and-booked-measurements), step 4). The [two-bank task](source_task/PROGRAM_TURN.md) of 1 December 2026, designed for determinant one, realizes it. The task asks for a complete, input-independent returned-code comparison at "the same total exposure in every armed and idle word". It specifies two orthonormal five-stock banks and ten contacts implemented as $\theta$ or $2\pi-\theta$, and it prescribes the five-and-five sign layout. Its record states its purpose, "a heralded realization of the Standard Model global form on the declared control".

For every sign layout, $T(\theta)=2\pi n_-+\theta\sum\varepsilon_j$. Exposure independent of the strength is the condition $\sum\varepsilon_j=0$. Native return determinants and complete-bank success normalization then give $\det U=e^{-2i\theta\sum\varepsilon_j}=1$. All 252 words with zero sign sum meet it, a count of $\binom{10}{5}$ that follows from the condition's own definition; the 772 others have strength-dependent exposure. The requirement of equal exposure at two unequal strengths, with "no extra strength-dependent successful-branch timing correction", is written in this package's task manifest on 8 December 2026 with the one-third result known. With an all-positive idle word as the clock reference the sign sum is 10. The clock argument is a second description of the declared trace balance. The exact computation is in the [source record](source-ancestry.json); the Lean lemma `colour_charge_from_bank_clock` takes the link from the bank programme to the electric charge as its hypothesis `native_trace`.

The general frame weights $\alpha+\beta w_{p,z}$ have weak readings $-6\alpha-2\beta$ and $-6\alpha+2\beta$, with colour reading $4\alpha$. Only the two weak reference readings, zero and $-e$, are fitted. They give $\alpha=e/12$, $\beta=-e/4$ and the colour reading $e/3$. No colour datum enters that calibration. The value turns on the declared trace balance and the number of colours: a response $P-2Q$ gives $1/6$, an $n$-plus-two code gives $1/n$, and adding $\lambda I$ to each generator gives $(-3\lambda-1)/(3(2\lambda-1))$. The native three-plus-two code, the trace-free equal-rank response, the frame-to-bank map and the electric identification are declared parts of the law. Under the [forced-or-chosen test](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test) both points hold: the response is a choice on which the value turns, and it answers to the Standard Model global form.

## Result and finite implication

The source reconstruction gives twelve traceless rank-one difference currents on the native three-plus-two code. Colour invariance, the upper weak null and the lower weak unit imply $Q=\operatorname{diag}(I_3/3,0,-1)$. The exact frame computation recovers this operator without fitting a one-third target. The electric implementation applies its termwise charge differences to native link records. On balanced preparations, cut cancellation makes each enclosing record the same charge. The endpoint theorem supplies deformation invariance and, for a two-end difference preparation, connecting fractional support. That connection holds for every field that satisfies Gauss's law, so it holds for ordinary electric dressing as well. [Source reconstruction](source-ancestry.json) · [Lean calibration theorem](ChargeCalibration.lean) · [Endpoint theorem](../StringEndpoint.lean)

On the absolute one-cell preparation, the connected compensator triangle ${2,3,4}$ is merged into one partner patch with charge $-e/3$. Source port 0 has $+e/3$, and every other quotient patch has zero charge. The receipt checks the quotient balance and a fractional-support connection for each circulation class modulo three. This supplies the two-endpoint theorem's premises on the prepared source without treating the three original fractional vertices as two.

The one-cell comparison retains a finite normalized field reference and propagates its sparse words through every native exchange. The source returns to its original port after $0\to1\to7\to0$. A canonical coherent lift lets the weak-pair pointer compare that path with parking. Its complete reference is retained throughout. The measured complex return is

\[
\frac{N-|s|}{N}e^{-is\theta},\qquad
s=-1\text{ for colour},\quad s=+3\text{ for the lower weak reference}.
\]

Calibration gives frequencies $+1,+1,+1,0,-3$ for the three colours, upper weak and lower weak sources. At the reserved whole-charge cycle $\theta=2\pi/3$, each colour has raw return $(-7/16,7\sqrt3/16)$, visibility $7/8$, and normalized character $(-1/2,\sqrt3/2)$. The weak reference has raw return $(5/8,0)$. The result includes 57 panels, 1,392 applications of native columns, 114 unified pointer reads and all 342 branch densities. The 1,392 applications are three column lookups repeated over the field words. The independent implementation agrees to $4.51\times10^{-17}$. [Acquisition](experiment.mjs) · [Complete receipt](receipt.json) · [Independent result](verification.json)

The loop readout reads back the registered charge table through the registered flux-shift rule. The receipt records `"sourceChargeTableInputToRuntime": true` and `"physicalObservation": false`. Given the registered columns the frequency cannot come out differently; the visibility depends on the reference.

## Premise map

| Premise | Status, evidence and role |
| --- | --- |
| The fractional value | **Declared.** The specification's calibrated table $(0,1,1,1,0,-3,-3)$ in $e/3$ equals the trace-free rank-one $P_p-Q_p$ response of commit `4f0dc084` with the weak calibration $(0,-e)$. The carrier-frame analyzer at `45e50136` reconstructs it, and the electric seam law at `161baf82` imports that calibrated spectrum. The Lean file proves the arithmetic implication. |
| The source belongs to the native colour code | All three native colour basis stocks are tested. Exact $Q=I_3/3$ on the colour sector extends the result to arbitrary colour superpositions and untouched references. |
| The source carries the fractional electric reading | Native WebAssembly exchange columns determine stock and field changes; every balanced Gauss reading is checked after every contact. The archived same-copy colour and enclosing-cut experiment supplies a separate retained-source witness. The loop readout reads back the registered charge table. |
| The partial winding is observable | Two quadratures are read from the complete unified instrument on a retained field reference with commissioned coherent control. The decoder sees settings and pointer outcomes, without the source-charge table. |
| The coherent phase has a defined source convention | Each native exchange column has real amplitude $+1$. The commissioned coherent lift shares one program-relative phase across cohorts; a neutral circuit calibrates it. An input-dependent added phase is a changed source matrix. |
| The field preparation is normalizable and compatible with a noncompact field | Orthogonal translated compact bumps realize the finite reference in a real circulation coordinate. There is no cyclic wrap or compact topological postulate. |
| The endpoint observation is independent of a chosen hidden path | `StringEndpoint.enclosing_turn`, `isolated_endpoint` and `endpoint_records_persist`, with balanced cut and face-step witnesses in the owning row. These statements hold for every field that satisfies Gauss's law. |
| A localized string | **Not yet shown.** All native primitive stock/field maps equal colour-labelled matter with Abelian translations, and equal maps imply equal complete instruments on arbitrary references and adaptive compositions. A tube and ordinary dressing give the same records on this interface. |
| Complete outcomes and source custody are retained | `branches.json.gz`, source hashes and journals; independently reconstructed Kraus maps; missing-outcome and changed-source mutations exit nonzero. |

## Candidate-specific controls

Reversing the circuit reverses the character. Following it by its inverse, withholding it, or using a neutral source gives the whole-cycle return. An initially incoherent field reference removes the interference while preserving the source population. Doubling the finite reference length changes visibility from $7/8$ to $15/16$ without changing the colour phase. Refusing admission returns probability one on refused and preserves the input. These comparisons are instrument and integrity checks. Changing colour to a full weak-unit electric coupling removes the fractional phase; this control changes the charge table. No control changes the dynamic rule while keeping the table; such a control returns one third. The mutation checks are custody mutations. [Control values](receipt.json) · [Mutation checks](mutation-checks.json)

## Why the grade is Partial

The primitive $P_p-Q_p$ response, electric current identification and coherent comparison are specified constructions. The gauge theorem consumes the port response; no claim here derives its equal rank-one normalizations from overlap consistency alone. The one third is declared: it holds in every state and under every changed dynamic rule that keeps the three-plus-two code, the trace balance and the weak calibration. The process contributes the transport.

The two-bank programme compiles $e^{i\theta P}e^{-i\theta Q}$ from actual native exchange and return Kraus operators, with state-independent success and every first refusal retained. Its record states its purpose as the Standard Model global form and its design reason as determinant one. The clock argument shows that trace balance holds on every sign layout with strength-independent exposure. The five-and-five layout and the no-pause scope select those layouts; both are chosen for determinant one.

The port response and weak calibration precede the electric seam installation (commits `4f0dc084`, `45e50136` and `161baf82` of 1, 2 and 3 December 2026). On that response the one-third number follows by linear arithmetic and has no independent adjustment. The experiment applies translations by the registered charge differences, infers a frequency ratio from all colour cohorts and resolves the reserved cycle through a complete reader. This shows a fractional loop character; the string clause remains open.

The apparatus is supplied, as is the finite preparation used to ask the question: the prepared source, the compensators at ports 2, 3 and 4, the balanced field, the coherent controller, the field reference and the pointer. The reference phase and window length determine sensitivity and visibility. The native primary booking history is not claimed to generate its quantum controller. A claim that the source supplies that controller autonomously would exceed this result.

Two steps would change the standing. For the one third: a theorem on the registered law, from a requirement written independently of the Standard Model charge pattern, that excludes a representable alternative such as $P-2Q$ or $P-Q+\lambda I$. For the string: experiment E12b of the [solution sheet](../../solutions/row_12.md#the-experiment), a transverse cut at three separations that counts the seams carrying fractional flux, so that a tube and a spreading field give different readings. Links 9 and 10 of that sheet, the absolute opening record on the release and confinement, stay open.

## Pins, replay and procedural gate

The native OPH source baseline is `b9a1a5f7feaaf03cb658448feadc738e427e72f1`. The shipped LDC core is `f83aeb4904beaea38672b5a3d8ba7ace2b48e734`. The row-specific acquisition and protocol are additions identified by their own SHA-256 values in `receipt.json`; they are not asserted to exist at the LDC core pin. The [method and replay instructions](README.md#reproduce-and-verify) name all inputs and verifiers. The existing [Atlas row](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html) supplies the public context, without claiming that its displayed grade includes this reading.

The scientific outcome was known during design. This is a theorem-backed known-model reproduction with a reserved instrument setting. The upstream prospective gate requires a pushed task, exact source manifest and prospective confirmatory run. None is implied by the local protocol hash. No upstream grade or top-level status register is changed by this draft.
