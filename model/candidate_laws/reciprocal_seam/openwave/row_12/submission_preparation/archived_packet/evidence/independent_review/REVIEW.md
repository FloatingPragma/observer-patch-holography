# Source review by the session that produced the package: fixed exposure and trace balance

**Standing.** This review is written by the session that produced the package. It is
no independent review. The standing of the row is in the independent audit of
8 December 2026, at `openwave/12/AUDIT.md`:
local grade Partial. The calculation below holds as mathematics, and the audit
reran its script (exit 0). It shows that the two-bank contact programme realizes
the declared trace balance on every sign menu with strength-independent
exposure. That the law forces trace balance is not yet shown: every port
generator `P − Q` is declared trace-free, and the programme is designed for
determinant one.

## Trace balance on the two-bank menu

The programme of 1 December 2026 uses the native single-stock contact

\[
H_{\rm contact}=(I-S)/2.
\]

Its contrast contribution vanishes for two single stocks. Prepare a programme
ray \(u\), expose the contact for a positive exposure \(s\), and read the complete
programme basis. The return Kraus is

\[
K_u(s)=e^{-is/2}\left[\cos(s/2)I+i\sin(s/2)|u\rangle\langle u|\right].
\]

In five dimensions it has one eigenvalue 1 and four eigenvalues
\(\cos(s/2)e^{-is/2}\). Implement a sign \(\epsilon=+1\) by the physical wait
\(\theta\), and \(\epsilon=-1\) by \(2\pi-\theta\), using the native period.
For \(0<\theta<\pi\), put \(c=\cos(\theta/2)>0\). Then

\[
\det K_u(\epsilon)=c^4e^{-2i\epsilon\theta}.
\]

The menu contains two complete orthonormal five-ray banks, each visited
once. Each complete bank has return modulus \(c^4\) for every input, independent
of its sign assignment and basis orientation. The whole successful word is
\(c^8U\), hence its success effect is \(c^{16}I\), including arbitrary retained
references. If \(E=\sum_{j=1}^{10}\epsilon_j\), the native phase gives

\[
\det U=e^{-2i\theta E},\qquad
T=2\pi n_-+\theta E.
\]

Exposure independent of the strength, with no extra strength-dependent wait or
phase or clock compensation on successful histories, is the condition \(E=0\),
so \(n_+=n_-=5\), \(T=10\pi\), and \(\det U=1\) for every strength. Its
infinitesimal generator is trace free. There are exactly
\(\binom{10}{5}=252\) such sign assignments; the count follows from the
condition's own definition. One complete five-ray bank cannot meet this
condition because its sign sum is odd; two complete banks are the smallest
nonempty menu in this declared class.

The programme record requires "the same total exposure in every armed and idle
word" and prescribes the five-and-five sign layout. The clause on a
strength-dependent wait is this package's formulation, written on 8 December
2026 with the one-third result known. With an all-positive idle word as the
clock reference, the matching words have \(E=10\). The implication covers every
sign assignment in the class. An independently adjustable successful-branch
pause, another pulse family or a different source architecture changes the
premise and needs its own source analysis.

## Calculation and complete outcomes

[row12_two_bank_review.py](row12_two_bank_review.py) constructs the **25 by 25
native Hamiltonian directly** and exponentiates it; it imports no
programme-return formula of the acquisition. It constructs two complete banks
containing the actual native-frame colour and weak rays. At each of the strengths
\(\theta=0.37\) and \(1.19\), it tests all 1,024 sign menus, all five programme
outcomes at every contact, all forty first-refusal leaves, and the success leaf.

For all 2,048 words, the complete leaf effects sum to the identity as matrices.
The successful effect is \(c^{16}I\), each leaf is positive, the exposure test
selects exactly 252 menus per strength, and the complete native phase agrees with
the determinant formula. The largest numerical discrepancy is below
\(2.1\times10^{-14}\). The analytic determinant and fixed-exposure identities are
also checked symbolically. The numerical acceptance threshold is
\(10^{-11}\); it is a reproduction tolerance.

[row12_two_bank_review.json](row12_two_bank_review.json) retains the source hashes,
versions, numerical residuals, and hashes of
[row12_two_bank_leaves.json.gz](row12_two_bank_leaves.json.gz). The latter retains
all **83,968** leaf weights and the total exposure and normalized determinant
for every word. The leaves enumerate the determinant and exposure identity
above. Matrix-effect completeness and positivity are recomputed by the script;
the compact archive stores weights. The successful matrix identity supplies the
arbitrary-input and arbitrary-reference implication.

From the OPH repository root, the default is a read-only verification:

```sh
python -B model/candidate_laws/reciprocal_seam/openwave/row_12/unified_character_check/independent_review/row12_two_bank_review.py
```

`--write` explicitly regenerates this review's receipt. The verifier rejects
Python optimization that would remove assertions. It binds the stored archive
by SHA-256 and compares every reproduced leaf, allowing numerical-library
rounding within the stated tolerance.

## The weak calibration and the declared response

The native source currents have the three-colour plus two-weak decomposition
\(H_p=P_p\oplus(-Q_p)\), with each projector rank one. The native frame identities
give, for the constant and weak-axis dipole combinations,

\[
\sum_pH_p=\operatorname{diag}(4,4,4,-6,-6),\quad
\sum_pw_{p,z}H_p=\operatorname{diag}(0,0,0,-2,2).
\]

Take the two-parameter electric reader \(\alpha+\beta w_{p,z}\). **Only** the
upper weak zero and lower weak \(-e\) are used to identify its offset and scale:

\[
-6\alpha-2\beta=0,\qquad -6\alpha+2\beta=-e.
\]

Thus \(\alpha=e/12\), \(\beta=-e/4\). The common colour response is then
\(4\alpha=e/3\). No colour datum enters those two calibration equations.
Equivalently, colour invariance, weak readings \(0,-e\) and trace balance imply
\(3q-e=0\). Rotating the weak calibration axis leaves the colour scalar
unchanged. A whole-unit colour replacement with the same weak readings has trace
\(2e\); it changes the charge table.

The value turns on the declared trace balance and the number of colours. With
the same frames and the same weak calibration, a response `P − 2Q` gives
\(1/6\), an \(n\)-plus-two code gives \(1/n\), and adding \(\lambda I\) to every
generator gives \((-3\lambda-1)/(3(2\lambda-1))\). The three-plus-two carried
code, the complete programme banks and the electric identification are declared
parts of the candidate's construction. The one third therefore carries the
verdict `declared` of section 6 of the submission guidelines.

## Source, winding and connecting support

The accompanying acquisition propagates the prepared native colour source
through the current-writing loop columns. A separate commissioned two-level
Ramsey pointer reads the resulting field character; it is not relabeled as a
colour source. The nine training phases, the held cycle, the complete
0/1/refused outcomes, the reversed and withheld loops and the coherence controls
are instrument and integrity checks. The whole-colour control changes the charge
table. No control changes the dynamic rule while keeping the table.

The absolute colour preparation has three initially separated fractional
compensator records, so a two-end theorem cannot be applied on the uncoarsened
vertices. The receipt contracts the **connected triangle {2,3,4}** to
one partner region. Its total fractional charge is opposite to the nominated
source, with all other coarse vertices integral. The explicit quotient cut and
mod-three support check establish the connecting fractional field component.
The coherent cycle shifts have zero divergence. The connection holds for every
field that satisfies Gauss's law, so it holds for ordinary electric dressing; a
localized string is not distinguished from it. The separate
transferred-minus-withheld source difference also has the valid two-end form.

## Provenance and limits

The programme record is public in
[PROGRAM_TURN.md at 4f0dc084](https://github.com/FloatingPragma/observer-patch-holography/blob/4f0dc0847d8df5ded7025698ce2cc5f6282ca6aa/model/experiments/joined_seam/PROGRAM_TURN.md),
dated 1 December 2026, before the electric seam law of 3 December 2026. Its
stated purpose is "a heralded realization of the Standard Model global form on
the declared control". The exact public document is also retained in
[source_task](../source_task/PROGRAM_TURN.md). The scientific baseline is OPH
`b9a1a5f7feaaf03cb658448feadc738e427e72f1`; the accompanying unified-instrument
acquisition is pinned to LDC
`f83aeb4904beaea38672b5a3d8ba7ace2b48e734`.

This is a mathematical and executable finite-model result, with a prepared
static native source and explicitly commissioned observer apparatus. It claims
no spontaneous quark production, spin, confinement of all coloured sources,
uniqueness of the source architecture, laboratory confirmation or completed
upstream filing.
