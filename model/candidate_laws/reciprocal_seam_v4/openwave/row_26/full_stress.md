# Does the third colour restore a common stress calibration?

**No positive Gibbs gain works for these two entropy readings on the full colour support.** Even with arbitrary fixed nonnegative weights on the instantaneous contact means, at least one strictly positive, the five-holder and middle-register entropy derivatives cannot both be positive multiples of the same weighted change for every stationary variation. Including the antisymmetric answer in the middle is important to this test.

[Integer proof](full_stress.py) · [Bounds](full_stress.json) · [Controls](test_full_stress.py) · [Full calibration](full_branches.md) · [Earlier two-region test](nested_stress.md)

## 2a · What the observers would need

Use the [same Level 4 path](shared_relays.md) 291–290–481–483–480 with the four contacts live and the same held exterior. The wiring comes from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calibrated comparisons on supplied stationary mixtures. The sign probabilities are from [colour repeats](live_source.md) at the active visits. On separate copies the middle holders measure the symmetric, low, high and antisymmetric branches S,L,H,A in their native right-first order.

Take 21 orthogonal stationary multiplets, resolving **both** lines in the repeated sweep phase −1 by the compressed middle score. Let dᵢ denote their ranks and pᵢ their positive probabilities, uniform within each multiplet. Every redistribution preserving normalization is admitted locally. The whole reading is the entropy of this resolved register. Its slope per weight is −log(pᵢ/dᵢ) up to a common constant. The middle reading resolves the branch and its multiplicity m = (10,8,8,1). Common rotation invariance makes the outcomes within each branch uniform. For branch probability matrix B and r = pB, the slope vector is B applied to −log(r/m). This uses the stated branch measurement. Coherences retained between distinct branches would require another entropy comparison.

The [calibration](full_branches.json) gives the four adjacent odd probabilities x,y,y,x and

    u = (0, (1−1/√7)/2, (1+1/√7)/2, 1),
    q = Bu = (x+6y)/7.

The fixed electric price drops out. The columns [B,x] have a minor of absolute determinant above .24, including a 600 × 10⁻⁹ error allowance by expanding the 120 products. Since B contains the constant in its span, the only contact combination in that span apart from constants is proportional to q. Thus the unweighted price proportional to x+y already fails. For a positive response to increasing q, even the best candidate requires

    pᵢ ∝ dᵢ exp(−t qᵢ),     rⱼ ∝ mⱼ exp(−v uⱼ),     t,v > 0.

This allows different gains. It also applies if one starts with the full stationary quantum entropy and demands the whole equality on **all** stationary variations. Project the contact observable into the sweep eigenspaces. The log of a faithful stationary reference already lies there. Equality against every traceless stationary variation forces that log to be an affine function of the projected observable. The calibrated contact compressions are diagonal in the chosen lines, including the two at −1. Hence the reference belongs to the mixture family just tested.

## Why the two Gibbs conditions cannot coincide

Put bᵢⱼ = dᵢBᵢⱼ/(9mⱼ) and Zⱼ(t) = Σᵢ bᵢⱼ exp(−t qᵢ). Each Z starts at one because the other two holders have nine colour outcomes. The second Gibbs condition requires simultaneous zeros of

    Fⱼ = log Zⱼ − (1−uⱼ) log Z_S − uⱼ log Z_A,    j = L,H.

**F_L is negative from t=6 onwards. F_H is negative up to and including 6 for t>0.** The following finite checks cover the continuum of gains.

1. Multiply Fⱼ′ by Z_S Zⱼ Z_A. Each triple of lines i,k,r contributes a exp(−Et), with E = qᵢ+qₖ+qᵣ and a = bᵢS bₖⱼ bᵣA [(1−uⱼ)qᵢ−qₖ+uⱼ qᵣ]. Multiply by exp(3t). The coefficient of (3t)ⁿ/n! is now Σ a(1−E/3)ⁿ.
2. Enclose each input probability within 10⁻⁹ and both irrational weights by integer square root. Exact zeros include A on the ten lines from two-colour planes and L,H on the completely symmetric line. The integer recurrence rounds each product outwards. For L the coefficients start positive and become negative at n=6. For H they start negative and become positive at n=9. At n=100 the single largest base exceeds every competing base and its term outweighs **all** opposite terms together by factors above 21 and 1.71 respectively. These signs persist for all higher orders.
3. Divide the series by t raised to the first changed index. For L the resulting function strictly decreases from positive to negative, and for H it strictly increases from negative to positive. Thus F_L has a single maximum and F_H a single minimum. Both start at zero.
4. At t=6 rational Taylor bounds of orders 35 and 34 for the exponentials give Z_A/Z_S > .067, Z_L/Z_S < .421 and Z_H/Z_S < .154. The last two upper limits raised to power 1000 are below .067 raised to 312 and 689 respectively. This proves both F values negative there.

At this control setting the L,H,A answers would separately infer gains 2.78678, 2.72278 and 2.69999 against S. At t=0 both derivatives vanish. That control supplies no positive calibration. The proof accounts for calculation errors. It gives no uniform experimental margin arbitrarily near zero.

## 2b · Limit on the implication

For the leading [G2 stress comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L283) a change of the two fixed radii would only change the positive gains. The present failure concerns a single local stress built from undisturbed instantaneous **means** on this register and domain. A restricted family of perturbations, a different bulk algebra, joint histories, stress gradients or finite-scale corrections require separate tests. There is no inference here of a measured curvature or a need to change the law.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.full_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_full_stress"
~~~
