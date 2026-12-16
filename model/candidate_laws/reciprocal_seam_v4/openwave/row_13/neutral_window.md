# Does the isolated upper become more likely on the original lines?

**The direct gap probability rises by more than 20% in one more sweep.**
This holds for every coherent input and mixture of each low pair. Two
separate terminal instruments resolve the increase. An earlier readout
can reduce it even when all answers are kept.

[Four inputs per inventory](neutral_window.json) ·
[Reduced dynamics](neutral_window.py) · [Checks](test_neutral_window.py)

## 2a · Same question twice, on fresh releases

Keep the [456-holder preparation and clocks](neutral_decoder.md) on
Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The wiring is archived. These are calculated follow-ups with supplied
[low lines](free_pair_gap.md) on 446…455 before A, parked companion
and faces, zero exterior, all seven priority matchings and electric
writes including waits. Use the same input for each comparison.

Count through B9 or B16 on aligned continuing records. Require **one U
in 0…444 and no other stock in 0…445**. The eight remaining members
are on the original ten seats. Observer 1557806156 at 444 and 1557806145
at 445 compare with the outer prefix. At B9 the U can only be at 444.
Before B9 the direct gap rate is zero. A translation of an intact contiguous
nine always fails.

On separate copies take either the direct occupancy and charge frequency
D or the [random neutral matching score](neutral_decoder.md) S without
designated spares. Include the acceptance calibration in S. There is no
earlier readout in either run. Lower bounds in percentage points follow.

| Increase from B9 to B16 | N | P |
|---|---:|---:|
| Direct | .40 | .43 |
| Random signs | .32 | .17 |
| Direct increase minus sign increase | .06 | .23 |

The sign estimate exceeds the direct rate at both stops. Its bias
decreases, so the sign increase **understates** the direct increase.
The 20% relative bound applies only to direct occupancy.
The last line needs the original input restriction.

**Control.** On extra copies switch into C10 and ask 1557806156 whether
it has U. Keep both answers and pool the B16 results. The total direct
rate falls relative to unmonitored B16 by more than .0017 N and .00125 P.
Indeed the unread projection equals an equal mixture of leaving the
amplitudes alone and reversing the U amplitude there (`flip16`).
The phase reversal alone makes the change from B9 negative for some
inputs on each side. Sharp frequencies at the intervention agree.
The test supplies that extra apparatus. Neither control asserts equal
later switch expenditures.

## 1 · Exact calibration with spare seats already on this guide

Until write 753 inclusive on N or 752 on P, **every stock event** can
also be read exactly in expectation with just the terminal charges and
neutral signs. Pair each possibly live neutral seat with a different
causally empty seat. Use the same calibrated routing outside the flight.
An odd answer on a pair with a known vacancy has compressed effect
\(n_U/2\). Products on distinct pairs compress to products of these
effects since the references are separate. Thus m odd answers give
the exact U locations, at common success \(2^{-m}\) for m uppers.
This reads the incident layout distribution even with arbitrary
coherences. It does not track the outgoing positions after the tests.

The left frontier starts at 446. Move it one seat left only when its
outward link fires. At least 224 N or 225 P certain vacancies suffice
to pair the other neutral seats, from 448 N or 449 P in all. With
only m known vacancies, sample a uniform m-subset of the remaining
neutral candidates instead. Divide the success rate above by the number
of candidate subsets. This still works through write 1520 N or 1519 P
at reduced efficiency. These horizons concern support, without any
claim of optimality or detectable population at the first front.

## 1 · Why the five-place replay suffices

After B2 the original ten have the same local preparation as in
[the two-exposed-place reduction](delayed_gap.md). Pull the terminal
question back through the visits. The latest needed link to 446 is C10,
and to 447 is D4. Link 447–448 has no intervening visit between B2 and
D4. The question preserves the total prefix charge, so the boundary
electric cut and deeper turns outside the needed interval commute
with it. Retain both orders of the exposed pair coherently. If both
are positives, split their colour swap into its two signs.

For the sign estimate use the normalized kernel projection from
[the decoder proof](neutral_decoder.md) at B2. On each charged layout
the original U placements are uniform among m+1 slots. Let j of the
uppers be among 446 outer seats. The projected amplitude for each
placement is its common charged coefficient times
\[
\sqrt{(1-p)/(m+1)}\;(1,-2/446,6/(446·445))_j ,
\]
where p is the [recorded leakage](neutral_decoder.json). Permutation
symmetry leaves only j. Removal imposes
\((2+j)a_j+(446-j)a_{j+1}=0\), and overlap with the launch fixes
the first coefficient. Direct readout uses just j=0 with p=0.

Outer seats through 443 remain symmetric before B9, since the first
possible motion from 445 into 444 is B9. The 442–443 visit then acts
even. Its B16 visit is internal to the tested prefix. Thus keep only
443…447, counting h uppers in the omitted 443 outer seats and b in
the omitted original neutral seats. Sum over their placements with
binomial multiplicities. Only h=0 or 1 can pass. All local alternatives
remain coherent. The independent test also pulls B9 back over just
444…446 and compares direct B9 to the [shorter opening](open_tail.md).

The receipt stores trillionths on lines 1, 2 and equal sums with
relative phases 1 and i. For readings a,b,x,y on any contrast put
z=(a+b)/2. Its minimum is
\(z-\sqrt{((a-b)/2)^2+(x-z)^2+(y-z)^2}\).
Allow 10⁻⁸ numerical error per rate (4 times this on the form) plus
\(2δ+δ^2\) per form for the [launch norm allowance](free_pair_gap.md)
δ=10⁻⁵. Projection with common normalization is isometric on the
uniform-order input space. Arbitrary preparation drift outside this
space and detector or sampling errors need separate allowances.
The table leaves at least .00002 per contrast after those numerical
allowances. A measured test needs finer combined resolution to use
those rounded margins.

This is a net change of fragmentation probability over one sweep.
Long-time binding, permanent separation, the identity of individual
moving triples and their rest masses remain open.

Run from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.neutral_window`.
