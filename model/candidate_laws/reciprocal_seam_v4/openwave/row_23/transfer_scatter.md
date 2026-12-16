# How often does the charge pass the neutral at a frequency match?

**At the same total pitch, the calculated transmitted fraction changes
from .00998 to .15346 with one fixed contact.** The eight registered
seats give a shorter test of the complex contact responsible. A phase
change invisible to the single flights and to the first crossing report
changes a reserved four-write probability from .01229 to .00072.

[Rates](transfer_scatter.json) · [Calculation](transfer_scatter.py) ·
[Full generator checks](test_transfer_scatter.py) · [Frequency matches](transfer_edge.md)

## 2a · Infer a shared turn using only terminal seat questions

Use the same Level 202 r13952 entry 1235, release
`20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [eight holders](../rest_reference/spatial_inputs.json) count
continuing writes from release, even links then odd, waits included.
Each word (x,y) puts lower 5 at x and neutral 4 at y, vacancies elsewhere.
With x=0 the seven fields alternate f and −3−f. Add 3 on links left of x.
The exterior is common to every word at fixed f. These are simulated
follow-ups with supplied coherent launches. All probabilities count
every attempt, with one terminal question per copy.

From the [single-lower hop and return rates](scale_action.md) recover
exchange g, common active diagonal g and odd-site excess d. In even,
odd parity order let

    L = exp(−i [[g,−g],[−g,g+d]]),     U = L at d=0.

Use the registered exchange also for neutral motion. Disjoint contacts
apply L and U independently. Let T be the unknown two-label turn on a
shared link, in lower parity order. The [rule](../../SPEC.md) predicts
T=L, since moving the neutral changes no field. A common electric phase
per write drops out. The control adds π/2 only on a shared active link,
so T=−iL. All single flights and all sharp one-write rates agree.

For i,j=0,1 take I₀=(2,3), I₁=(3,2), R₀=(0,4), R₁=(4,0).
Launch (Rᵢ+z Iⱼ)/√2 for z=1,i,−1,−i. Ask for Iᵢ after two writes.
The R path never meets. The I path must stay on the second matching.
Thus the four probabilities for each i,j determine a complex entry.

    r₀=L₁₀ L₀₁ U₀₀ U₁₀,      r₁=L₀₀ L₁₀ U₁₀ U₀₁,
    hᵢ=Lᵢᵢ U₁₋ᵢ,₁₋ᵢ,      p(z)=|rᵢ + z hᵢ Tᵢⱼ|²/2,
    Tᵢⱼ = Σ conjugate(z) p(z) / (2 conjugate(rᵢ) hᵢ).

The native replay recovers L to within 10⁻¹². This measures phase
relative to the disjoint histories in the **same** charge sector.
It assumes the declared disjoint evolution and stable launch phases.

## Reserve a different input and a different meeting

At each [zero beat](transfer_edge.json) take total pitch K=π−Q,
Q=6χn, and the recorded split k,K−k. The pulse here is the spatial
phase of the prepared wave. χ comes from the electric calibration.
There is no field switch during flight. Use the two free low-frequency
spinors below and restrict their product to the 28 words x<y, then
normalize once. No reflected or transmitted component enters this
launch. Holders 1370899719 and 1370899716 ask for (4,3) on fresh copies
at writes two and four. The first crossing here must be a swap on
the last link served, so its phase alone has no effect. The later
report combines different meeting histories.

| f | Line | n | Write 2, both | Write 4 | Write 4, control | Transmitted flux on repeat | Control flux |
|---:|---|---:|---:|---:|---:|---:|---:|
| −1 | low | 4 | .01314444 | .01229168 | .00072417 | .00997972 | .00055383 |
| −1 | high | 4 | .01447154 | .01468122 | .00063641 | .15346488 | .00943708 |
| 0 | low | 5 | .01481307 | .01630877 | .00059443 | .26704384 | .01705154 |
| 0 | high | 4 | .01473176 | .01643560 | .00059885 | .26419514 | .01813171 |

The first three probability columns use the finite guide. Propagating
the recovered turns, including the odd lower's end wait, agrees with
the 56-word generator to within 10⁻¹². The last two columns require
the additional uniform continuation. Control frequencies and launches
stay at the original settings. A shifted compact line in the changed
law need not remain resonant.

## 1 → 2a · Stationary scattering prediction on the repeat

Write h=exp(iK), z=exp(ik), w=h/z and λ=exp(−i(Ω+d)) using the
centred frequency Ω from the measured beat. A product wave at (x,y)
has amplitude

    z^floor(x/2) w^floor(y/2) a[x mod 2] b[y mod 2].

For gate G define M(G,z) by multiplying G₀₁ by 1/z and G₁₀ by z,
then multiplying this modified matrix on the right by G. The two
unit spinors a,b solve the eigenproblems for M(L,z), M(U,w) with
multipliers t,λ/t. If A,B are their traces and D,E their determinants,
the two characteristic equations give

    t = (λA − DB)/(λ − DE/λ),     t² − At + D = 0.

After multiplying by z² this is a quartic. Each panel has two propagating
roots, one root inside .3 and one outside 3 in modulus. Identify the
incident root by the measured k. For x<y use the incident wave with
unit amplitude, the reflected wave and the large root. For x>y use
the incident root with transmitted amplitude and the small root. The
last root on each side decays away from the meeting.

Match just two links. At (0,1),(1,0) the sum after T must equal the
product expressions with spinors La,Ub. At (0,−1),(−1,0) apply T
to these intermediate expressions and require λ times the original
sum. This gives four linear equations for the four unknown coefficients.
The disjoint equations hold by construction. A separate check solves
the 30 interior equations on the eight seats from the full sweep. Both
fits agree within 10⁻¹¹. Removing the decaying terms leaves a residual
norm above 10⁻⁵ in each case.

With unit cell normalization the relative current of a propagating
wave is the derivative of its frequency in k at fixed K. This follows
by differentiating the free unitary eigenvalue, or following a narrow
packet's mean relative cell displacement. The incoming and transmitted
roots coincide, so the transmitted fraction is the squared modulus of
the transmitted coefficient. Adding the reflected power weighted by
the absolute ratio of relative velocities gives one within 10⁻¹⁰.

**Resolution.** Hold the single turns, split, frequency and preparations
fixed. Since |rᵢ hᵢ|>2/17, absolute error ε per calibration probability
costs at most 17ε per T entry, or δ=34ε in operator norm. The probability
error after four writes is at most (1+δ)⁸−1 by telescoping. Each matching
column, including the incident one, changes by at most √2 δ since each
contact samples a product of modulus at most one. The inverse norm is
below 23 and the solution norm below two. Thus the coefficient error is
at most 23·5√2 δ/(1−46√2 δ) when the denominator is positive. At ε=10⁻⁸
the four-write error is below .000003 and the flux error below .00012.
These are conditional sensitivities. Uncertainties in the free modes
and proximity to a closing channel require separate bounds.

The flux changes at fixed contact. The measured object is an elastic
order exchange on the prepared pair. No compact-to-free decay, physical
momentum standard, lightest charged mass or intrinsic running of the
interaction follows.

Run from RER with
`.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.transfer_scatter`.
