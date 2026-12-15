# A charged pair stays close by interference

**2a · Prediction.** In the [registered order](work_order.md), at any one chosen stop through 126 continuing writes, the two terminal charged places lie within ten links with probability above .91. This holds throughout a two-dimensional family of supplied launches, with both walls present. No intermediate reading, help or rejection is used. A launch phase change preserves the entire distribution of initial places, electric readings and each individual initial active odd mean, yet nearly half the pairs now exceed ten links at write 70.

[Receipt](locked_pair.json) · [Calculation](locked_pair.py) · [Independent checks](test_locked_pair.py)

## What the holders compare

Use the two [work_cycle](work_cycle.md) subpreparations on mobile places 4…449, holders 1557807086 through 1557804864 in the [Level 202 list](front_gap.json) after dropping its companion. Release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Either N or P supplies the stock. Keep its companion, parked stocks and faces fixed. Use the supplied alignment of continuing counts and all seven actual layers, including the electric waits. The ordered places x<y carry

* CL in the symmetric combination of the two orders, with incoming cut +1 in thirds, or
* CC of one colour with incoming cut −1.

In units of radians per record the electric part above the common 445/108 is b(y−x), with b=1/36 or −1/108 respectively. The placement includes the corresponding seam fields. The optional uniform upper of [work_order](work_order.md) preserves the CL calculation exactly if the detector reads just the two charges.

Write p and q for the normalized launches constructed below from even offsets 2 and 4. Release (p+q)/√2, or multiply the same amplitudes by (−1)ˣ. On fresh copies the holders compare x,y at the nominated stop. A second position test at write 28 accepts a layout when Im(conj(p) q) there exceeds 10⁻¹², a fixed mask computed before evolution.

| Stock | Probability beyond ten at 70 | With phase flip | Mask at 28 | Two-mode prediction | Reversing the relative phase advance |
|---|---:|---:|---:|---:|---:|
| CL | .00000403 | .475754 | .130611 | .130542 | .018078 |
| CC | .00000393 | .468785 | .007127 | .007138 | .032292 |

These are simulated means. Absolute errors below .01 per probability separate the beat templates for these launches. The reversed column uses the original shapes and opposite advance, a control on the template only. The predicted right-to-left coefficient ratio q:p after j sweeps is exp(−14ibj) for the equal sum. The layout bit checks this prediction at one delay. It cannot identify a frequency or its branch uniquely.

## 1 · The relative mode on the repeating guide

Extend the link calendar arbitrarily beyond the ends, keeping adjacent slots distinct. As in [the order proof](work_order.md#1--why-timing-changes-the-electric-slope-in-the-calculation), write T=7, slot tᵢ starting at zero, depth 2l+hᵢ for sweep l, h₀=0, hᵢ₊₁−hᵢ=sign(tᵢ₊₁−tᵢ), τᵢ=tᵢ−Thᵢ/2 and χᵢ₊₁−χᵢ=b(i+1)(τᵢ₊₁−τᵢ). For each x at cut n choose its first gate i at count t≥n. Its incoming depth is Lₓ. Convert the physical right leg to this virtual leg by multiplication by

    Gₓ = exp(i[χᵢ − (b(t−n+1/2)−β/2)x]),       β=Tb/2.

Use the conjugate gain on the left. A wait then leaves a virtual leg unchanged. At a visit the χ difference cancels the extra wait to the next gate. In depth units even and odd matchings alternate. A right move on a matched bond has matrix

    exp(−ig) D [[c,is],[is,conj(c)]] D,      Dₓₓ=exp(−iβx/2),
    g=π/4,  w²=g²+b²/4,  s=g sin(w)/w,  c=exp(−ib/2)(cos w+i b sin(w)/(2w)).

Use −b for the left. The physical generator has the same matrix exponential with β replaced by b.

At equal depth L the amplitude is (−1)ˣ ωᴸ on y=x+d and zero elsewhere, for d=2 or 4 and ω=exp(−2ig−iβd). On two matching bonds d apart the two mixed outcomes cancel. The diagonal outcomes keep their opposite signs because |c|²+s²=1. The two copies of D contribute exp(−iβd). Thus the next equal-depth amplitude has exactly the stated form. For unequal depths take the right leg at x+d from Lₓ to Lᵧ by those alternating gates, using the inverse when earlier. Multiply this matrix element by (−1)ˣ ω^(Lₓ) Gₓ conj(Gᵧ). Equal-depth evolution and unitarity make this prescription consistent on either leg. Each period increases both depths by two and restores the gains, giving phase −exp(−i7bd).

For a nonzero entry, |y−x−d|≤|Lᵧ−Lₓ|. Rotate the calendar to the cut. Each depth is the minimum of the two adjacent edge depths. Among every T increments there is at least one of either sign, so over a=|y−x| places the depth difference is at most a−2 floor(a/T). This excludes y≤x and forces a≤T(d/2+1)−1≤20. An active bond has equal incoming depths, so its two places never occur together. The physical interacting step therefore agrees on this mode with the two separate moves. Each right-leg column from a fixed depth has norm one on the stepped cut and distinct columns are orthogonal. Indeed advancing or retreating a gate changes two consecutive legs by a unitary. Only finitely many gates in the source cone meet the intervening slab, by the same depth bound. This also shows why a parity flip of the left place leaves each initial active odd mean unchanged. The two adjacent incoming left rows at that gate have the same depth and disjoint sets of right sources {x+2,x+4} and {x+3,x+5}. The crossed row sum vanishes. Right hops preserve the left place.

## Finite envelope and spectral test

Multiply each row by fₓ=√(2/425) sin(π(x−4)/425) on 4…429, zero elsewhere. Right-leg orthogonality gives two orthonormal launches. Both ends are clear of either exterior crossing. The [integer slot check](locked_pair.py) tightens the separation ceiling to ten for these rows by the same depth inequality. For any unit combination, the error of one evolution from the windowed template to the next template is exactly

    √2 s [Σ_active i (fᵢ₊₁−fᵢ)²]^(1/2).

Only left hops fail to commute with this window. Each affected row has unit norm before windowing, and the two outputs have distinct left places. The [interval check](test_locked_pair.py) bounds the sum for a sweep by ε=.01658 using √2 s≤1. All later collisions and wall returns act unitarily on the errors. Through 18 sweeps the probability outside ten at each stop is at most (18ε)²<.09. This is a marginal bound, with no assertion about first passage. On longer guides the same argument gives error at most 2√T sin(π/(2L)) per sweep for sine length L, with the general twenty-link ceiling.

For either pure mode the sweep residual at its stated phase is below ε. The spectral probability outside a .05-radian half-width about that phase is at most [ε/(2 sin(.025))]²<.111. The two arcs are disjoint in either sector. Their central separations are 7/18 and 7/54 radians per sweep. These are relative phases with a common electric baseline removed. The initial active-price equality compares means. It gives neither equality of all price fluctuations nor an accounting of preparation work or later switch expenditure.

### Predicting the beat from a different preparation

Use holder 2967's [four charge frequencies on Level 4](../row_23/idle_work.md#which-cost-is-recovered). A pulse of nine electric units on a cut with alternatives 0 and 3 gives θ=54χ on the supplied short branch, where χ prices a squared cut in radians per continuing write. Both launches resolve θ=.5. Transfer only χ under the [same electric rule](../../SPEC.md#the-local-comparison), including waits. In CL the interior square rises from 1 to 4, in CC it falls from 1 to 0. The signed gap Δ in exp(−iΔ) for two extra links over seven writes is therefore

    CL   14·3χ = 7θ/9,         CC   −14χ = −7θ/27.

An angle allowance of .00017 at 2967 contributes less than .000133 and .000045 radians per sweep respectively. At write 28 this changes any ideal equal-sum hit probability by at most sin(2|δΔ|), the trace distance after four sweeps with the prepared shapes fixed. The [test](test_locked_pair.py) uses both resolved rows of the [pulse receipt](../row_23/idle_work.json) to predict the two mask rates. This retrospective consistency check supplies no timing conversion between levels. Preparation, finite-envelope and reading errors are separate. The two charge settings do not measure running with physical momentum.

**Limit.** The infinite pattern extends over the centre coordinate. Finite relative support there and finite-time persistence here leave open localization of a normalizable moving body at arbitrary age. CC reverses the electric slope yet also stays close. These comparisons isolate a coherent preparation effect. They supply no intrinsic breakup work, rest mass, persistence of all nine mobile stocks or identification of the three tagged groups for OW-04 and OW-13–15.

From the repository root run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.locked_pair` and the adjacent test module.
