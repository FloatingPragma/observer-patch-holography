# A positive generator for the measured colour sweep

**At observer 288 a prepared colour returns with probabilities 1/3, 1/6, 0, 1/6 and 1/3 at counts 0, 2, 4, 6 and 8.** The two interfering modes differ by π/2 radians per sweep in a continuous action built from the ordered exchanges. Their endpoint derivatives differ by 4 per unit of the interpolation. The derivative on general inputs is the independently measured sum Q of local energy scores.

[Receipt](action_probe.json) · [Finite proof by calculation](action_probe.py) · [Independent contraction and controls](test_action_probe.py) · [Six-holder intervention](six_radii.md) · [Local stress](stress_balance.md)

## 2a · A reading and a source comparison

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior fixed. The wiring is archived. The launches and expected readings are calculated follow-ups. Use three equal-charge colours, remove their common electric phase and count every continuing record including waits. Two records make one sweep F. On the five-holder comparison omit 288 and use the [original matching](shared_relays.md).

With a single marker of colour 2 among stocks of colour 1, write positions in the six-holder order above. Let b be the uniform vector and w proportional to (1,−1,−1,1,1,−1), both normalized with positive first entry. Prepare (b+w)/√2. At the agreed stop ask whether 288 holds colour 2. Use fresh copies with no earlier read. The actual sweep gives Fb=b, Fw=−iw. Thus the hit probability after k sweeps is (1+cos(kπ/2))/6. Erasing the relative phase gives 1/6 throughout. Replacing the half exchanges by whole swaps on the same alphabet, routing and matching gives 1/3, 0, 1/3, 0 and 1/3. Absolute probability error below 1/12 separates the three records at count four. These whole-count readings alone cannot resolve multiples of 2π.

On other copies measure each link's odd probability p by the [colour repeat](live_source.md), p=3−4 Pr(repeat). Write P for its odd projector. Give each end the score 2p of the adjoining pair. On each consecutive triple let a be the upcoming active link and b′ the idle link. Give the middle holder the score pₐ plus twice the odd rate of b′ after an isolated turn on a. The terminal analysers are supplied. Their sum Q has the [local balance](source_transport.md). On the two modes b,w the sums are 0 and 4.

On the independent [stationary preparations](six_radii.md) the six score changes are

    (2o, 2o+m, o+m+i, o+m+i, 2o+m, 2o).

Here o,m,i are the three odd-rate changes. This gives **ΔQ = 10o + 4m + 2i**. In the inner intervention relative to dephasing, only the central pair changes, by 1/6 at each holder. The action derivative changes by **1/3** and the sweep-mean pressure change vanishes. On the even control the sign reverses. With absolute error ε per repeat the two-arm error in Q is at most 128ε, counting all local terms. At ε=.001 the sign is resolved. This calibrates a dimensionless source comparison on the six-holder guide.

## 1 · Deriving a commuting path

Write S for a swap. The registered turn is (I+iS)/(1+i). To continue it, introduce an auxiliary three-colour index a solely for a contraction. Use the same ratio of swap to identity at argument one, with the swap separated out. For n=5 or 6 let a pass down the list j=0,…,n−1 with sign d=+1 and back in reverse with d=−1. At each pass apply

    Rₐⱼ = Sₐⱼ + i [u + d (−1)^(n+j)/2] I.

Trace the product over a, calling it T(u). This is a choice of interpolation in the action calculation. At u=1/2 each bracket is either zero or one. In the latter case Rₐⱼ is (1+i) times the swap followed by the registered turn. Let c be T's scalar on a common-colour word, D=T/c and V the unitary polar factor of D. There is no auxiliary participant in a detector trial. The [seven-angle exclusion](folded_action.md) concerns a different class of variations confined to the original slots.

The polynomial calculation in the permutation algebra verifies the following identities exactly. It represents an operator by its coefficients on all 120 or 720 permutations. Closing a free auxiliary loop multiplies by three. Otherwise the auxiliary is deleted from its cycle. Thus the identities act on all 243 or 729 colour words, including coherent superpositions.

* The coefficients in x=u−1/2 commute pairwise and with each other's adjoints.
* T(0)=c(0)I, T(1/2)=c(1/2)F. For the derivative with respect to u at 1/2, T′=c′F−icFQ. The right side is computed separately using each local projector and the two ordered matchings.
* Throughout 0≤u≤1/2, |c|²>80 in the unnormalized convention and T is invertible by the certificate below.

Consequently V(0)=I and V(1/2)=F. The derivative D′=−iFQ at the endpoint has zero first variation of D†D, so **iV†V′=Q** there. All V and all generators H=iV†V′ commute by simultaneous diagonalization. The integrated generator K=∫₀¹ᐟ² H du is positive semidefinite and exp(−iK)=F. For a normalized amplitude ψ the first-order action ∫(iψ†∂ᵤψ−ψ†Hψ)du gives this interpolation by varying ψ† with fixed endpoints. Its parameter u is dimensionless.

For the six-holder w the calculation checks each coefficient of T maps w to a scalar multiple of itself. Write t for that scalar polynomial. The real and imaginary parts of t times the conjugate of c have respectively nonnegative and nonpositive Bernstein coefficients throughout the interval. Thus its phase stays between −π/2 and zero, fixing the unwrapped K on w to π/2. Even on this mode integrating the endpoint value as a constant would give 2 radians and an incorrect count-four prediction.

## Why the path has positive generator throughout

Set G=T†T, E=i(T†T′−T′†T) and let e be E's scalar on the common-colour word. Form

    N = |c|² E − eG.

For each joint eigenvector, wherever T is nonzero, the derivative of minus the phase of T/c is N/(2|c|²G). A zero eigenvalue of T would give zero on N there. It therefore suffices to certify N strictly positive off the fully symmetric subspace and |c|² positive on it.

1. Use words with inventories (2,2,1) and (2,2,2). They suffice. From a more populated colour i to a less populated j with difference at least two, sum the one-site changes i→j into B. On that inventory B†B−BB†=(nᵢ−nⱼ)I, so B is injective. It commutes with every permutation and preserves orthogonality to the symmetric subspace. Any offending eigenvector would survive repeated balancing and relabelling.
2. In the variable 1−2u on [0,1], the degree-d Bernstein coefficient k of a polynomial Σ aⱼ xʲ equals Σ aⱼ(−1/2)ʲ binom(k,j)/binom(d,j). The Bernstein basis weights are nonnegative and sum to one. The script uses exact integer numerators for all 40 or 48 coefficients of N. It separately bounds |c|² the same way. Before conversion, complex array arithmetic acts on Gaussian integers. The component sums of absolute values for T, G and E are below 10⁵, 2×10⁷ and 1.2×10⁸. The convolution bound for N is below 4.8×10¹⁵, within exact integer range.
3. Round the real and imaginary permutation coefficients down to eighths and average with the adjoint. The resulting Hermitian matrix Z differs from the exact coefficient by at most 720×2/8=180 in operator norm. Write J for the all-ones matrix on the 30 or 90 balanced words. For each Z, Cholesky supplies only a proposal L on the grid 1/4096. The integer residual check gives ‖Z+100J−512I−LL†‖∞ < 256 by absolute row sums. On the complement of the symmetric line J vanishes, leaving a strict lower bound 512−256−180=76. Each exact coefficient vanishes on that line by permutation coefficient sum. Hence the claimed positivity and invertibility hold on the closed interval.

## 2b · Scope for gravity and mass

The endpoint source agrees with the independently surveyed longitudinal Q. The calculation supplies a positive interpolation of a specified discrete sweep. The observer clock counts whole records. The contraction, polar normalization and parameterization are choices. Even reparameterizing u can rescale the derivative while keeping every whole-sweep reading. Identifying that derivative with a calibrated lapse, establishing spatial strain on the same records and deriving a common metric stress for [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) need separate evidence. Neither a physical rest mass nor a gravitational coupling follows from this positive action alone. Charged motion with unequal electric writes lies outside this proof.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.action_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_probe"
~~~
