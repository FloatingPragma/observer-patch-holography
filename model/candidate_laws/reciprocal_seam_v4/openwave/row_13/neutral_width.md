# How narrow can the released nine be?

**Every frequency lift has standard deviation above .751 radians per
seven writes on N and .772 on P.** A single opening frequency bounds
this width. An independent exchange sign tests the inference. No
energy zero or phase reference between stops enters.

[Bounds](neutral_width.json) · [Calculation](neutral_width.py) ·
[Direct checks](test_neutral_width.py)

## 2a · From one upper to all nine

Use the same [two low lines and original gap G](neutral_return.md)
on the 456 mobile seats, with the parked companion and faces, fixed
exterior and every electric write. Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
supplies the wiring. These are simulated follow-ups. Start before A
and count continuing local records including waits. Keep the same
preparation on fresh copies and read only at the assigned stop.

At B2 all nine are on 446…455. Before B9 only C3 crosses the boundary
445–446. Let p be the B9 probability of U at 444, reported by
1557806156. It takes two neutral half-probability transfers to get
there. Thus 1557806147 at 446 has U at B2 with probability 4p.
Inside the ten, the m uppers and one vacancy are in the equal
superposition of vacancy ranks for each charged layout, with m=1 on
N and 2 on P. This holds through B2 by [neutral symmetry](neutral_survival.md).
Hence the vacancy frequency there is 4p/m.

At B9 ask 1557806145 at 445 and 1557806156 at 444 if either seat
is occupied. This exhausts the outer arrivals. Each charged exchange
at C3 into the empty seat has [transfer amplitude above .705](neutral_return.md).
Different arriving labels are orthogonal. Thus the outer frequency obeys

    q ≥ 2p + .705² [1 − 4p(1+1/m)].

On other B9 copies with no outer arrival resolve the charges and
test a uniformly random pair of the m+1 neutral seats for odd exchange.
Keep U and vacancy coherent, supply the [terminal routing](neutral_decoder.md),
and count every original attempt. Call the joint odd frequency o.
The weight outside the equal vacancy order on this branch is m o,
by summing half the squared difference of vacancy amplitudes over pairs.

**Held sign prediction.** On a charged stay at C3 the vacancy order
is unchanged. On a neutral stay the vacant-at-446 amplitude is unchanged
while each other vacancy amplitude acquires h=(1−i)/2, relative to the
common electric phase. Subtracting the uniform projection gives

    m o = 4p(1+1/m) · m |1−h|²/(m+1)² = 2p/(m+1).

All other visits preserve this split within the no-arrival branch.
In the local neutral control, reversing the vacant-at-446 amplitude
before C3 leaves p and q unchanged and multiplies o by five.
The width inference uses the original equal-order preparation.

## 1 → 2a · A bound for every sweep logarithm

Let F take B2 to B9. The initial vector is in the all-inside,
equal-order subspace. Its probability outside this subspace a sweep
later is λ=q+m o. Thus |⟨F⟩|≤√(1−λ)=a by projection, including on
a purification. Both lower bounds for q and λ decrease with p.
The [four gap frequencies per inventory](neutral_return.json) give
p<.031351 on N and p<.031971 on P. Use the upper eigenvalue of the
[two-input form](neutral_window.md), adding 4×10⁻⁸ for numerical error
and 2δ+δ² for launch norm error δ=10⁻⁵. The result covers every
superposition and mixture of each pair. Detector drift, sampling
and symmetry-breaking preparation error need independent checks.

| Bound | N | P |
|---|---:|---:|
| q above | .435 | .465 |
| λ above | .466 | .486 |
| Weight outside any one frequency above | .134 | .141 |
| Weight outside any arc of radius .476 above | .083 | .091 |

For any Hermitian K with exp(−iK)=F, follow the normalized vector
under exp(−it(K−⟨K⟩)) from t=0 to 1. Its length is the standard
deviation of K and is at least the angle on the real unit sphere,
hence at least acos(a). This is a mathematical interpolation.
For any arc of half-width H<π/2, rotating its centre to zero bounds the
real first moment below by (1−w)cos H−w where w is the outside weight.
Thus w≥(cos H−a)/(1+cos H). The single-line test takes H=0.

**Clock comparison.** The four zero-transfer [pair beats](../row_23/transfer_edge.md)
on Level 202 radius 13,952, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`,
peak at .13562343 radians per two writes, below .136 with the stated
.000015 allowance. Equal elapsed time per write would give a comparison
radius H=7×.136/2 on the nine. The table excludes confinement to such
a narrow frequency interval even with an arbitrary centre. The pair
beat sets a benchmark only. Its preparation, clock transfer and
interpretation as a binding scale are separate hypotheses.

A moving bound packet can itself be broad. Neither q nor λ requires
permanent separation. These probabilities and the within-inventory
pair beats survive a common phase shift of each sweep. In particular
a rest accounting shift proportional to lower minus upper count
vanishes on the pair and on each complete nine plus companion. It
moves the two mobile assignments in opposite directions with compensating
companion shifts. The measured interaction and prices stay fixed.
An independent [companion reference](../row_15/companion_gap.md)
and a rest preparation remain necessary for that assignment.

Replay from the repository root with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.neutral_width`.
