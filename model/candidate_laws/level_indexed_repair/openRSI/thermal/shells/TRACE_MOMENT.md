# One more count gives the source's squared radius moment

**2a and 2b · OW-26 and OW-27 · Level 202 patch 1477.** Fifty rim observers and the interior door reports already give the [harmonic moments](MOMENTS.md). Pool one more integer from inside, the total number of complete turns. This fixes the missing quadratic moment of the admissions. The harmonic moments already distinguish the internal move. It is the family of 60 switches below that needs the extra count, pooled across 145 books. The signed books also tell the observers how far from the centre those stored jobs lie.

[Signed records](load.json.gz) · [Load experiment](WORK_LOAD.md) · [Exact comparison](trace_moment.py)

## What the observers read

Use placement zero and the same preparation as the load experiment. Every worker starts with one unit except the chosen exterior loads, which start empty. All source funding is inside the 145 stations I. The laboratory collects the signed reports at first clearance, before the top-up. Each observer counts its own receipts and the issues between them. The laboratory supplies the cut and comparison of books. We reanalyse the archive at both priorities without reading the grant list. No duration is assigned to a payment.

Let $m_u$ count issues at u. Every interior worker returns to one unit. Its admissions $q_u$ therefore equal issues minus receipts. This gives a check with all the interior books. For the shorter reading, each interior observer reports its first paid door and the next door in the cycle after its last issue. The 50 rim observers report their signed postings. Pool the additional number

$$
J=\sum_{u\in I}\lfloor m_u/3\rfloor.
$$

For any test f form W from the signed crossings and the last zero, one or two doors left over at each interior payer. Add $f_v$ for a payment from inside to v outside, subtract $f_u$ for a payment from outside to u inside, and add $f_u-f_v$ for each leftover issue from u to v, including crossings. These are exactly the terms in the [boundary measurement](MOMENTS.md#remove-every-unreported-complete-turn).

Use the [contact chart](contact_chart.py) with $x=(a/2,\sqrt3 b/2)$, centre 1338 and depth 22. For $f_u=|x_u|^2$ the three unit offsets at each interior worker sum to zero, so $3f_u-\sum_{v\sim u}f_v=-3$. When we sum issues minus receipts against f, every complete turn contributes this missing term. Thus

$$
Q=\sum_{u\in I}q_u |x_u|^2=W-3J.
$$

The other five moments use harmonic tests and need no such term. Together they determine every quadratic test in the contact chart. The formula uses the original crossing and door reports for W.

## Which distribution moved?

A load has stored one job if it has one more receipt than issue at first clearance. The other loads have zero net receipts. The replay checks this set against the loads that pay before receiving again after top-up, including the matching recipient postings. Here Q for stored work sums the squared radii of those loads. The array size is the maximum contact depth of a load from I.

| Array | Preparation | Admissions | J | W | Admission Q | Jobs | Stored Q |
|---:|---|---:|---:|---:|---:|---:|---:|
| 9 | Blank | 0 | 0 | 0 | 0 | 0 | 0 |
| 9 | Northern | 187 | 3,395 | 17,512 | 7,327 | 187 | 23,433 |
| 9 | Internal move | 187 | 3,400 | 17,493 | 7,293 | 187 | 23,433 |
| 9 | One removed | 186 | 3,391 | 17,457 | 7,284 | 186 | 23,286 |
| 7 | Northern | 187 | 3,562 | 18,013 | 7,327 | 183 | 22,404 |
| 7 | Internal move | 187 | 3,563 | 17,982 | 7,293 | 182 | 22,221 |

Given one move, the harmonic moments identify 1739 to 1574. The admission Q falls by $43-9=34$. On the larger array the filled set is unchanged. Removing the unit at 1739 instead lowers admission Q by 43. Observer 1350 loses its job and stored Q falls by 147. Changing the array also changes J and W separately. Their combination gives the same admission Q on the two arrays for the same source.

## Three equal apertures

Use closed disks of radius 13 centred on 1338, 1116 and 1580, with chart coordinates $(a,b)=(0,0),(0,2),(0,-2)$. Each contains 406 workers. Define $K_c=\sum_u n_u \max(0,169-|x_u-x_c|^2)/26$ for admissions or for stored jobs, and $D=K_0-(K_++K_-)/2$. The table gives integer multiples for exact comparison on the larger array.

| Distribution | Preparation | $26K_0$ | $26K_+$ | $26K_-$ | $52D$ |
|---|---|---:|---:|---:|---:|
| Admissions | Northern | 24,276 | 23,589 | 23,841 | 1,122 |
| Admissions | Internal move | 24,310 | 23,641 | 23,857 | 1,122 |
| Admissions | One removed | 24,150 | 23,484 | 23,700 | 1,116 |
| Stored jobs | Northern or internal move | 9,425 | 9,513 | 9,602 | −265 |
| Stored jobs | One removed | 9,403 | 9,488 | 9,589 | −271 |

All three disks contain I. For admissions of total N and $B=\sum b_u q_u$, the central numerator is $169N-Q$ and the other two add $-3N\pm3B$. The opposite shifts therefore give **$D=3N/26$** even without J. This is the cancellation in [the displaced-ball test](../../../experiments/tidal_shape/DISPLACED.md#strength-from-the-monopole) for this quadratic weight.

The support check matters. Respectively **50, 55 and 50** of the 187 stored jobs lie outside these disks. Their clipped contrast has the opposite sign. Yet removing the one unit changes both contrasts by the same $3/26$ because the lost job lies inside all three disks, at squared distances 147, 144 and 156. On the shorter array both stored contrasts give $52D=-300$ even though one preparation stores one fewer job.

## Why a single aperture needs more information

Apply the [60 switches](PROFILES.md) to the larger loaded preparation. Each of 60 even centres can receive three units or give way to one at each of its three odd neighbours. There are seven other units at 1739. All these sites are inside I. On the first even service each unsplit centre pays exactly once through every door, returning to its initial door. After that service every odd neighbour has the same funding plus receipts for every choice. The empty loads are unchanged. Thus subsequent issue counts agree, as do the crossing counts and leftover doors. The first service can be idle when every triple is split.

Each split removes one complete turn and increases Q by three. Northern has 29 splits. The all-unsplit and all-split preparations give $(J,Q)=(3424,7240)$ and $(3364,7420)$ with the same W and the same 50 harmonic weights. The 61 possible split counts require at least six bits in a fixed-length extra report to recover Q on this family. The split count suffices. This is a finite implication from the loaded northern records and cyclic service. Only the northern member of this family was acquired with these loads.

The apertures test a chosen spatial interpretation of observed admissions and stored work. Equal counts of workers do not establish equal proper volumes. A physical entropy response, a calibration of work as source energy, the proper geometry and the static exterior still need independent evidence before the [gravity implication](../../../experiments/tidal_shape/Displaced.lean) applies.

Run **python3 -IBS trace_moment.py** here.
