# Do the three weak addresses answer jointly with the six colours?

**Yes on one resolved outcome of the ninth visit.** Six individual colour
letters and three weak locations require correlations across every division
of the nine registers. A simple pair of exchange readings also distinguishes
the release from an alternative with identical colour statistics, weak
statistics and address-copy cost.

[Results](packed_nine.json) · [Calculation](packed_nine.py) · [Checks](test_packed_nine.py)

## 2a · What the holders keep

Use placement B₁ only of [the packed colour experiment](packed_turn.md).
Level 202 radius 7,904, release `20261203-electric-seams-v1`, inherited
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Place CCUCCDCCD on N or CCDCCUCCU on P at slots 1…9 with colour determinants
on positive ranks 123 and 456. Leave 0,10,11 vacant, keep the companion,
faces and exterior fixed and all electric writes. Starting before A, count
ABCD ABCD A on matched continuing records, including waits. No intermediate
measurement. These are simulated follow-ups with supplied preparation and
terminal comparisons.

Use the twelve named holders in receipt order. Require positives at slots
0,1,4,5,6,11 including both observers 1557806156 and 1557806862. Each pair
(2,3), (7,8), (9,10) must contain one vacancy and one weak member, in order
U,D,D on N or D,U,U on P. Read just these local totals, preserving each
location bit **and its corresponding electric write**. There are eight
compatible words. The layout was selected by exploring the allowed outputs.
One hit in this test can still have many different earlier histories.

| Reading | N | P |
|---|---:|---:|
| Hit frequency p per admitted release | .00716447 | .00982560 |
| Left weak exchange X₁ times colour swap S₄₅ on hits | .442512 | .257177 |
| Same two signs on independent hits | .015300 | −.047140 |
| Additional B price from copying the other two addresses per release | .00452542 | .00236592 |

On a hit compare the [full exchange signs](../../SPEC.md#switching-contacts)
on disjoint links 2–3 and 5–6. Multiply their ±1 answers. A control pairs
the first sign with the second sign from another independently prepared hit.
Equivalently replace the hit ensemble by the product of its weak and colour
marginals. All separate readings survive. The joint mean changes by over
.30 on both guides, resolvable below .15 absolute error on each mean. This
contrast alone also permits classical correlations.

For a second control keep the same hit records, but on hits copy the exact
positions on 7–8 and 9–10 into unread pointers. All stock frequencies,
electric readings and the six-colour density survive. At the switch to
the next B both links are active. Only their full swap means are erased.
In the [address-copy convention](vacancy_record.md), the additional
generator mean per admitted release is

    p (π/4) ⟨X₂ + X₃⟩hit.

Keep all misses unchanged. The product control above preserves this
debit too. It measures the effect of an ideal copy on the active price.
The common filter can itself cost work. No complete instrument cost or
intrinsic breakup threshold follows.

## 1 · A stronger test of all nine registers

Let ψ be the normalized conditional amplitude in the receipt. Rows of
`columns` multiply the five normalized determinant products in the
[pinned basis](verify_packed_phase.py), columns order the weak bits
lexicographically, left member 0. Divide real and imaginary integers by
10¹⁴ before normalizing. On fresh copies estimate the mean F of the
projector onto this fixed pattern, giving zero on misses. Every mixture
of products across any nonempty division of the nine registers obeys

    F ≤ .987 p.

The ideal release gives F=p. The address-copy control gives F/p=.713595 N
or .457332 P by summing squares of the four copied-outcome probabilities.
The product control gives .718663 N or .828444 P by summing cubes of the
squared Schmidt coefficients across weak versus colour.

**Proof.** The maximum squared overlap of a product with ψ is the largest
eigenvalue of the reduced density on either side. For the seven nonempty
subsets of the three weak bits the purity is below .973, giving an upper
bound √.973 < .987. For a division splitting the colours, take the side
with one to three colours and any weak bits. Its reduced density is
invariant under common colour rotations. An eigenvalue above 1/2 would
give a one-dimensional invariant subspace, hence a singlet since SU(3)
has no nontrivial characters. One and two colours cannot supply it. For
three it requires their determinant, which forces the other determinant
on the opposite side. Each of the ten determinant-product weights is
below .59. Thus the inequality holds even for nonsinglet alternatives
and arbitrary mixing of cuts. The target is fixed in advance of testing
the alternative.

The calculation uses 144-bit ball arithmetic, recursing backwards from
the eight words along reachable stays and exchanges. It uses the exact
colour Gram matrix. Each reported component has error below 10⁻¹⁴.
Rounding all 40 coefficients costs less than 10⁻¹² in norm before division
by √p and less than 10⁻¹⁰ in projector norm after normalization. The
[checks](test_packed_nine.py) replay forwards, enumerate all 255 divisions
and verify the detector below on every local matrix unit.

## 2a · Estimating F from local answers

This stronger test requires new settings on copies. The original sharp
terminal stock record alone cannot distinguish the unread copy above.
Choose settings independently of each other and the source.

* At each positive use one of the [four bases](../row_26/three_bases.md)
  uniformly. For reported ray P use the matrix 4P−I.
* Each weak link chooses uniformly among location Z (left +1),
  full exchange X, and location after an isolated registered contact.
  This last operation is an extra terminal analyser. Put g=π/4, δ equal
  to the left minus right squared cut divided by 216, w=√(g²+δ²),
  s=sin(w)/w. The two-order generator up to a scalar is δZ−gX. The
  third observable is aZ+bX+cY with
  a=1−2g²s², b=−2gδs², c=−2gs cos(w). Here |c|>.99.
  For answer v=±1 use (I+3vD)/2 with D respectively
  Z−aY/c, X−bY/c, Y/c.

On each hit take the expectation in ψ of the tensor product of these nine
reported matrices. Average over all trials, scoring misses zero. Each
local mean map is the identity by the four-basis expansion or inversion
of the three Pauli means, so the product reconstructs F even for correlated
inputs. This is a signed estimator, potentially noisy. Absolute errors
below .00004 each on F and p suffice for the ideal separation. No trial
count or measured precision is assumed.

The nine factors are terminal observables after local filters. They do
not identify individual identical stocks through earlier exchanges.
Indeed the middle occupied triple here is CCC, so a claim of three intact
two-positive groups would fail. The result establishes a finite joint
response after spreading. It leaves long-time confinement, the OW-04
transfer, mass ordering and absolute rest energy open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.packed_nine"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packed_nine"
~~~
