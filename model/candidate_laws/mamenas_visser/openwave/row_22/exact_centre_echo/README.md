# Exclude an exact cubic echo on independently stopped archived words

Neither primitive cubic phase occurs on the complementary two-copy zero-debit echo for any of the 526,338 archived prefix pairs tested. This covers independent stops at the moved and home endpoints, including the parked word. The exclusion uses directed enclosures of the defining rotations and exact integer arithmetic. New lamp counts on two close settings resolve the remaining detuning while retaining all four final work records. [Protocol](DESIGN.md) · [Complete counts and prefix enclosures](records.json.gz)

## Specify the compared word family

Reuse the original upper pair enrolled at sweep 48 in the archived level-202 slice and the complementary two-copy preparation. At each of the two keyed placements, the moved and home endpoints independently stop after any of the first 512 posted sweeps from the sweep-54 booking, or stay parked. Each forward rail replays its posted word. A supplied adjoint reference reverses the chosen word. The scope is this finite family of prefixes. It leaves other native schedules, longer words and adaptive booking open. [Enrolment and range](../ranged_extraction/README.md) · [Two-copy sharp-work echo](../work_compatible_centre/README.md)

An observer records terminal matter and work for both copies at each endpoint. Zero final debit fixes the diagonal transition at that endpoint. On the two logical limbs, the forwarded ready amplitude is the same product \(A=U_{00}U_{11}V_{00}V_{11}\), where \(U\) and \(V\) are the moved and home words. The adjoint contributes \(\overline A\), so the nonzero ready bin compares \(A/\overline A\). The original middle clock rung is real in the physical frame, as are the posted rotations. Thus the factors \(U_{11}\) and \(V_{11}\) are real. If either factor vanishes the bin carries no phase. Otherwise their product cancels from the comparison.

Write \(z=U_{00}V_{00}=x+iy\). Agreement with the signed primitive root requires \(y=\pm\sqrt3\,x\). Enclosing a nonzero signed residual therefore excludes that exact root independently of the observed amplitude size, probability of readiness or phase rounding. [Checked cubic residual implications](ExactCentreEcho.lean)

## Verify the word enclosures

For each posted sign mask the eight-shot setting is \(s=\sqrt{\min(2,\mathrm{popcount}/2)}\). In either orthogonal sector the law uses the real axis generator
\[
g=-\frac{s}{4}(v+w)-\frac{s^2}{8}(v\times w)
\]
from the two golden coordinate vectors in that sector. Its rotation is \(\exp((\pi/5)\widehat g)\). Directed Decimal arithmetic encloses its Rodrigues form. An alternating Machin series encloses \(\pi\) and alternating remainders enclose the sine and cosine. Each exact gate is orthogonal, so its product with the previous operator error has the same norm. Adding the new local rounding enclosure at each turn bounds the accumulated operator error. The largest such bound is below \(8.60\times10^{-50}\).

The original work clock defines a real axis \(n\). The trace against its positive circular projector \((I-nn^\top-i\widehat n)/2\) gives the circular diagonal return without diagonalizing an approximate word. The independently deposited grid enclosures use denominator \(10^{25}\). Neither signed residual interval contains zero for any pair. The smallest certified lower margins in absolute signed residual are \(5.1250\times10^{-9}\) at two offers and \(1.6085\times10^{-7}\) at three. A separate decoder checks every pair against the unsigned necessary equation \(y^2=3x^2\) using exact integers. The mathematical reduction is checked in Lean. The enclosure generation and certificate replay run in Python. [Directed rotation bounds](bounds.py) · [Independent integer decoder](verify.py)

## Observe the closest eligible comparisons

The two new lamp settings come from a retrospective numerical scan with at least four percent computed all-zero-debit weight. At two keyed offers, the selected moved and home stops are 405 and 463 sweeps. The forward phase is \(+2.094416836\) radians in the detector law, about \(2.1733\times10^{-5}\) radians above the positive target. The two stations record 80 and 88 target-dark clicks among about 662 billion all-zero records each. At three offers, the stops are 186 and 334. The phase is \(-2.094626408\) radians, about \(2.3131\times10^{-4}\) radians below the negative target. The two stations record 32,880 and 33,304 target-dark clicks among about 2.471 trillion all-zero records each.

Both installed-root banks give zero target-dark clicks. The 99% simultaneous count intervals for forward and protected echo phases are disjoint from the matched installed-root intervals on both stations. The clear words on the same postings read about \(+1.00226\) and \(-0.27392\) radians. Copying all four intermediate work words leaves conditional visibility about 0.6736 and 0.5977. Changing the half-order without making an adjoint changes the echo as well. The observers retain the complete terminal work and matter records and, in the copy arm, the complete midpoint words. The new counts are high-resolution seeded draws of the finite detector laws, with \(2^{62}\) starts per separately commissioned memory fill. The histories and stop selections themselves come from the existing archive. [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The common work-compatible phase of the two-copy construction survives the complete terminal zero-debit word. Exact cubic action is excluded for this archived independent-prefix family. A native source-selective cubic operation outside this family, independently protected references, and a separate native shared load and physical range remain open.

From the RER root, run the replay, certificate and count decoder, and finite identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.exact_centre_echo
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.exact_centre_echo.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/exact_centre_echo/ExactCentreEcho.lean)
~~~
