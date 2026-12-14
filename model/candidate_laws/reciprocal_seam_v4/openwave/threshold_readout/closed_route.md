# What survives a complete tour of the three charges?

**The relative amplitude is −.249864 + .249864 i on all six comparisons.**
Reversing the sign of the end exchange price flips only the imaginary part.
The individual tour probabilities cannot distinguish these two rules.

[Records](closed_route.json) · [Replay](closed_route.py) ·
[Independent two-site calculation](test_closed_route.py)

Use the [three preparations and calibrated opening](third_route.md) on the
same v4 ten from 1557806147 to 1557806862, Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups. Start before A on N or either P line.
On the N launch ask for M, P, N at counts 4, 8, 12 respectively. On P
ask for N, M, P. Repeat each trial interchanging the first two answers.
The questions concern only the companion charge. Keep coherence within
each answer and count all attempts. The final answer restores the initial
charge, without necessarily restoring the initial preparation.

## A comparison of operations

Use either registered end visits or the [booked reference](matched_return.md)
on **all three** C appointments. Keep the same electric terms, including
all waits. For a prescribed tour let X and Y be the two unnormalized
successful outputs, booked and active. The single-arm frequencies are
a=‖X‖² and t=‖Y‖². With a supplied coherent choice and common phase
reference, measure the joint bright frequencies b=‖X+Y‖²/4 and
c=‖X−iY‖²/4. Each includes tour success. Then

    L = ⟨X,Y⟩/a = [4(b+i c)−(1+i)(a+t)]/(2a).

This measures a closed transfer coefficient of the sweep action. Unlike
adding three line differences, it can resolve the exchange phase.

For each crossing let x,y denote the initial and final flux on 8 in
thirds, with values 0,−1,3 on N,M,P respectively. Put Eₓ=χx². In that
ordered block the booked amplitude is exp(−iEₓ). Exponentiating the
electric and exchange terms together gives the active to booked ratio

    i exp[−ig−i(Eᵧ−Eₓ)/2] g sin(h)/h,
    h² = g² + (Eᵧ−Eₓ)²/4.

The swap and its write are common, including when a colour changes
places with a non-colour. Other contacts are identical in the two
arms. Every accepted step requires a change of companion, so no
diagonal term contributes. Multiplying gives Y=L X with

    L = exp(3πi/4) √[p(1)p(8)p(9)].

Here g=π/4 is supplied and p is the crossing law calibrated on the
earlier N opening. The electric phase differences sum to zero, while
the exchange factors survive. The two directions give the same phase.
It is not an oriented magnetic flux.

This ratio cancels a change of phase convention at each charge end.
It also cancels arbitrary scalar companion phases applied at the
stops identically on the two arms. It does **not** cancel a change
in detuning during a joint visit or an unknown relative phase of the
schedule controller. In particular, interpreting it as an absolute
charged threshold or a rest energy would have no justification.

## Outcome and challenge

The booked frequencies range from .008517 to .023596. All six ratios
t/a equal .12486398 within 10⁻⁸. With absolute error 10⁻⁸ per rate
including rounding, the recovered real and imaginary parts each cost
less than .000004 since a>.0085 and their magnitudes are below .3.
The independent opening interval adds below .000002 to the modulus.

The control replaces g by −g only on contact 8, leaving all electric
and other exchange terms alone. Its L is the complex conjugate.
On N through M first, c drops from .00800057 to .00307859. Across the
six tests c changes by over .0021, whereas t and b agree. The phase
comparison is predictive even when every measured tour probability
agrees. The result isolates a fixed interaction on selected histories.
No frequency-dependent strength is inferred.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
python -B -m "$p.closed_route"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_closed_route"
~~~
