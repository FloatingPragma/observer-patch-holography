# Can the holders measure the turn on each contact?

**All five turns are visible on the same six-holder preparation.** The detector recovers π/4 in all three arms on each contact. When only the selected angle is halved it reads π/8. It measures an angle modulo π in a specified exchange family. A further calibration is needed to infer elapsed time.

[Records](contact_angles.json) · [Simulation](contact_angles.py) · [Checks](test_contact_angles.py) · [Reference](ordered_reference.md) · [End experiment](exterior_balance.md) · [Price derivative](price_profile.md)

## Which records?

Use the Level 4 guide 288–291–290–481–483–480, indexed 0 through 5. Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated trials with supplied preparations and detectors. All colours have equal charge. Count continuing records after the matched release, including waits.

On the undisturbed reference, B serves 01,23,45 and the next A serves 12,34. The A input is the result of that B, equivalently the inverse of A applied to the periodic B input. On separate copies just before the **selected** visit, either leave the reference untouched or apply the joint sum or difference question at 291 and 481. Pool every pointer outcome. Use fresh copies for each reading just before or after that one visit. There is no intermediate measurement and no propagation of a previous pointer intervention to the next trial.

For a selected swap S on the ordered pair a,b choose witnesses j as below. Each entry in the last column is the calculated real part of the reference signal before the visit.

| Pair a,b | Witnesses | Visit | Re z |
|---|---|---|---:|
| 1,0 | 2,3 | B | −.03247763 |
| 1,2 | 0 | A | −.04597881 |
| 2,3 | 0,1 | B | −.09117132 |
| 4,3 | 5 | A | −.04597881 |
| 4,5 | 3,2 | B | −.03247763 |

For each j compare the colour of a with j and b with j. Let mₐ and m_b be match probabilities averaged over the [four common bases](boundary_read.md). Separately measure the three phases of the cycle W = S Swap(a,j), rightmost operation first. Write f₀,f₁,f₂ for the probabilities in order of phases 0, 2π/3, 4π/3. This is a supplied terminal three-colour comparison. Its projectors are the Fourier sums of I,W,W² divided by three. It can use controlled booked swaps or be reconstructed from complete colour measurements. It does not require knowing the free turn.

    z = Σⱼ [m_b − mₐ + i √3 (f₂ − f₁)/4]
    θ = −arg(z_after / z_before)/2   mod π.

The receipt gives the five rates per witness in that order, scaled by 10¹¹. A uniform uncorrelated colour input gives zero signal, so it cannot serve as the calibration.

## Why it isolates one angle

Set P=(I−Swap)/2, X=Σⱼ P(a,j), K=(X−SXS)/2 and L=iKS. The four-basis match effect is (I+Swap)/4. Also L=Σⱼ i(W−W†)/4. Thus z is the expectation of K+iL. Conjugating K by S reverses its sign. Every other simultaneous swap commutes with K and L since it either misses the support or interchanges the two witnesses. For T=cos θ I+i sin θ S,

    T†(K+iL)T = exp(−2iθ) (K+iL).

The checks verify the algebra on all 729 colour words. For the reference let p be the common interior odd rate, e the 01 rate, f the 02 rate and h the 03 rate. By reflection and reversal of the undisturbed visits the three independent real parts in the table are (2p−f−h)/2, (e−f)/2 and (f−h)/2. The [interval calculation](ordered_reference.py) bounds each magnitude above .03245. The imaginary parts agree with the real parts before the native visit.

**Controls and resolution.** In separate controls change only the selected turn to π/8, or only the other turn within the four retained sites to 3π/8. The latter leaves the selected π/4 estimate unchanged. In a three-site window the other pair is outside the detector, so that control simply repeats the native test. Every simulated input in the table and its two pointer variations gives |z| > .016. Even for an arbitrary lottery of the three inputs one component stays below −.0081, the imaginary part on 01 and 12 and the real part elsewhere. With absolute error ε on every raw rate, a two-witness signal has error at most √19 ε. If the true magnitudes before and after are at least r > √19 ε, the angular error is at most arcsin(√19 ε/r) modulo π. This is a precision requirement on probabilities.

## What about the clocks?

Suppose an independent experiment fixes the rate g, selects the angle branch and justifies θ = g(τₐ+τ_b)/2 for local durations. Unchanged angles then exclude a change of each active pair's mean duration. For a **static** change the five equations still allow (t,−t,t,−t,t,−t) on holders 0 through 5. An independent duration at one holder or independently established reflection symmetry removes that freedom. Time-dependent changes can cancel separately on every visit and the waits need their own readings. The [action variation](price_profile.md) uses signed changes of exposure. A phase measurement alone provides neither proper durations nor a redshift.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.contact_angles"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_contact_angles"
~~~
