# Two teams can agree while the joint price changes

**Even complete separate records can miss the change.** At the same
appointment the teams can resolve it with one extra coincidence. On a
specified pure family this gives the exact joint price.

[Results](silent_pair.json) · [Calculation](silent_pair.py) · [Exact checks](test_silent_pair.py)

## 2a · Two bits at sweep 360

Use the [E](single_stop.md) and [D](../action_probe/difference.md)
experiments with their aligned taps, real launch convention and 404-holder
windows. The two guides evolve separately under the same registered F.
These are prepared simulations. Count two continuing writes per sweep,
N=960 per label unit. At sweep 360 before A, let each team report whether
it finds colour 2 **outside** its original tap, 1542–1543 on E and
1542–1545 on D. Compare the two bits on the same launch. Count both yes
as C, scoring every blank zero.

Let eⱼ,dⱼ be the [two tap profiles](../row_28/guide_current.md) propagated
by F⁻ʲ at this appointment. Use the [signed launch](mark_limit.md)
(blank − iσ occupied)/√2, with hidden sign σ. Compare unit occupied arms

    X = 2(e₀d₀ − e₂d₂)/3,
    Y = 2 exp(−iπ/4)(e₂d₀ − i e₀d₂)/3.

Products denote separate paths. X uses real primitive coefficients
±2/(3√π) at 360 and 362. Y is a deliberately crossed preparation outside
that code. Its overall occupied phase is irrelevant to these counts,
marginals and price. Both teams separately infer M/N=2/3 on either arm.
But the [joint price](../action_probe/README.md) M/N, here the occupied
mean of −Im(F⊗F), is **2/3 versus 5/9**. C is **7/48 versus zero**.
Absolute error below 7/96 per arm suffices for the count contrast.

## 1 · What one extra coincidence determines

Write ρ for the E marginal of X on the occupied branch. On its two
dimensional support ρ has trace one and determinant 49/324. Direct
multiplication gives Y=[(2ρ−I)⊗I]X/(4√2/9). Thus Y flips one Schmidt
sign. Both separate marginals are identical, including their subsequent
evolution. Up to overall phase every pure occupied branch with these
marginals is cos(t) X + i sin(t) Y by nondegeneracy.

The lag matrices in the [exact test](test_silent_pair.py) give equal
cross entries ⟨X|F⊗F|Y⟩=⟨Y|F⊗F|X⟩. Thus M/N interpolates with weights
cos²(t), sin²(t). Only the e₂d₂ term contributes to both outside.
The individual outside probabilities for those columns are 7/8 and
3/4. Therefore C on occupied trials is (7/24) cos²(t), twice its value
on all trials. Including arbitrary mixtures of these phases,

    M/N = 5/9 + (16/21) C.

The statement assumes the specified marginals and blank weight.
Independent pairing of the occupied marginals gives C=7/108 and
M/N=49/81, which happens to satisfy it too. To see the limit, write each
occupied marginal in its two nonorthogonal tap columns as a coefficient
matrix. In a fair lottery add ±2(1−i)/9 to its E upper off-diagonal and
the conjugate below. On D add ±2(1+i)/9 and its conjugate using the same
or opposite sign. Each component has physical trace one and coefficient
determinant 2/27. Mix the corresponding products. The marginals and C
stay fixed since both outside accesses only the second diagonal.
The two joint prices divided by N are **47/81 and 51/81**.
Even every joint position frequency agrees at this appointment. Reflection
gives e₂=(1+i)e₀/4 on the original E tap. The E perturbation therefore
has zero position diagonal there and trivially elsewhere. Pairing E counts
with any D measurement cannot reveal the lottery correlation.

## 2a · Held smooth pulse

On the original centred width 1/80 launch flip the leading Schmidt sign
of the occupied branch. Both separate scores still give M=27.62439.
The actual joint M changes from 27.62439 to 27.51047 and C changes from
.07845355 to .07922658. Absolute errors below .00038 per rate resolve
the difference. The two-tap inversion does not apply here. Separate
agreement tests the source under the preparation premise. Inferring an
additional gravitating source from those marginals alone would miss this
freedom. Neither a mass profile nor a coupling follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.silent_pair"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_silent_pair"
~~~
