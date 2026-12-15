# Can a score flow translate the marker?

**On an even periodic continuation with six or more sites, no nonzero real linear combination of the two total scores generates a lattice translation at any nonzero time.** This is a finite obstruction, including at specially chosen times. Four sites give an exact exception.

[Projected generators and nonlinear recovery](work_translation.md) · [Local score and momentum](pair_pressure.md) · [Exact controls](test_work_shift.py)

## 1 · Periodic continuation of the marker equations

Use the equal-charge one-marker equations with the common electric phase removed, g=1/√2 and A₀ (physical B) acting to the right at even sites. This calculation continues the two alternating visits periodically to test a proposed identity of bulk operators. No loop was enrolled. Write S for the one-site shift reading the next site. A genuine translation acts on every launch column by the same Sʲ. For the open six-holder follow-up a wall interrupts such a translation.

Let Q and M be the Hermitian operators of total score and signed momentum at the A₀ origin. Absorb any factors of two, signs and elapsed parameters into real a,b. Consider

    U = exp(i[a M + b Q]).

In fact, if U has **finite order**, then a=b=0 for any even length L≥6. This suffices since every Sʲ has finite order. Allowing a common phase in the translation does not help. Both scores annihilate the uniform vector, so U fixes that vector just as Sʲ does.

## Proof

Use the [two-mode formulas](work_translation.md) on site pitches k and k+π, with c=cos k, s=sin k, R=√(1+s²). In the ordered Fourier basis put H=Z+sX with the usual Pauli matrices. Then H²=R²I and

    Q = 2(R²I−cH),       M = 2s(H−cI).

The joint eigenvalues on the branch σ=±1 are Qσ=2(R²−σcR), Mσ=2s(σR−c). At −k the same branch keeps Qσ and reverses Mσ.

Take k=2π/L. Now 0<k<π/2. The ratio c/R is irrational. Indeed if rational, c² would be rational since R²=2−c². Then 4c²−2=2cos(2k) would be a rational algebraic integer, hence an integer, being a root of unity plus its inverse. This allows c² only 1/4, 1/2 or 3/4. The corresponding squares of c/R are 1/7, 1/3 and 3/5, none a rational square.

* If U has finite order, comparing its eigenvalues at k and −k gives roots of unity exp(2ia Mσ) on both branches. For a≠0 this would make the ratio of the two nonzero momenta rational. But M₊/M₋=(c−R)/(c+R) would then make c/R rational. Thus a=0.
* At pitch zero the second branch has Q₋=4, so b/π is rational. If b≠0, both Qσ at k=2π/L must now be rational. Their sum gives rational R² and their difference gives rational cR. This again forces rational c/R. Thus b=0.

At L=4 the chosen pitch instead has c=0. The exact local calculation gives P=M/(2√2) with P³=P and I−2P²=S². Hence exp(iπP)=S², a nontrivial translation. The tests construct the operators from the individual site scores and check both the spatial stencil and the two-visit polynomial for lengths 4,6,8,10,12.

## 2a · Observable scope

A shift would take each measured marker impulse to its translated copy, including the relative phases between sites. No common linear score flow makes that prediction on the full periodic marker space for L≥6. A single selected pitch, a narrow packet approximation and the [nonlinear joint reconstruction](work_translation.md) are separate questions. The theorem does not exclude a different generator of translations, identify a physical unit of momentum or establish how the guide responds to a change of proper length.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_shift"
~~~
