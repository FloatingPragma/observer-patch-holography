# Which part of the action can a receiving home measure?

**Three phase settings and terminal stock and flux reports recover the active exchange price of every contact.** The same comparisons measure the response to a spatial pattern of phases. On the tested tree this response has both signs, ruling out its direct use as the positive spatial gradient term of a scalar wave.

[Readings](contact_transport.json) · [Calculation](contact_transport.py) · [Independent checks](test_contact_transport.py)

## 2a · A local pulse and a held reading

Use [Level 202 group 4077605815](member_duration.md), release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. A serves 02,45 and B serves 01,24,35. These are simulated follow-ups with supplied launches, phases, fixed exterior in each field panel, and matched continuing counts including waits. Apply a phase only before the selected contact. Use fresh copies without earlier probes and include all attempts.

After ABA home 2 (1359201950) applies +π/2 or −π/2 to its lower flag. After the next B, home 4 (1359201945) records its own lower bit. Take half the difference of its two frequencies. The [two opposite pilots](action_frame.md#the-lost-direction-and-a-local-check) have m=1 and the same five conserved contact prices. The finite delayed excesses agree within 3×10⁻⁸. Yet the response reverses.

| Incoming field | Twin A | Twin B |
|---|---:|---:|
| 0 | −.063033 | .009369 |
| −1 | −.042099 | .028344 |

Absolute error below .009 per frequency resolves all four signs. Home 4 sees no change before the last B or when only its 24 exchange is removed. Omitting the electric term in the last B changes the Twin A half-difference by more than .002 on both panels. The contrast detects a signal in one native contact. Identical recurring means do not fix a transient response.

## A different detector predicts that signal

For each active link assign phase labels 0,1,2 to vacancy, upper and lower. Apply phase θ times this label at the left endpoint, θ=0,+2π/3,−2π/3. At the end both endpoints report stocks and compare flux E. For each unordered unlike pair orient the two labels a,b so the phase label of a exceeds that of b by one modulo three. Record the joint frequency of final stocks (b,a) and tag F=E−q(left), where q is 0,0,−3 respectively. No division by the frequency of the tag is made.

F stays fixed through the turn. In the ordered alternatives (a,b),(b,a) write x,y for the unnormalized Pauli X,Y means in this tag. This sums over all spectators. Up to a scalar the [native generator](../../dynamics.py) is −gX+δZ with

    g = π/4,      δ = [(F+q(a))²−(F+q(b))²]/216,      h² = g²+δ².

Other active links are disjoint and preserve this field. The neutral 02 calibration puts the vacancy at 0 and sees it at 2 after A with probability sin²g=1/2, selecting g in (0,π/2) given that branch. The electric normalization is supplied by the law.

The phase rotates (x,y) to (x cos θ+y sin θ, y cos θ−x sin θ). Exponentiating the two by two turn gives the final frequency as a constant plus D cos θ+C sin θ. For joint rates p₀,p₊,p₋,

    D = (2p₀−p₊−p₋)/3 = A x+B y,        C = (p₊−p₋)/√3 = A y−B x,
    A = gδ (sin h/h)²,                    B = g sin(2h)/(2h).

Hence x=(A D−B C)/(A²+B²). The smallest √(A²+B²) exceeds .49999. With fixed phase and field calibration, error ε per raw probability costs below 3.54ε on each x. Summing C over the tags and pairs containing a lower predicts the separate ±π/2 reading above. If the lower is b, reversing both phase orientation and reported endpoint outcome cancels the two sign changes.

The active exchange contribution is g times the probability of unlike labels less g times the sum of x over all unlike blocks. This uses only terminal comparisons since each block preserves the unordered labels. Add the pre-turn electric price E²/108 measured on separate copies, including during waits. These recover the [local duration derivative](member_regions.md#why-these-are-derivatives-of-one-action) without an odd-sign detector. The code checks the identity on all 60 incoming columns, so it also applies under independent delay averaging and intact subtraction.

## 2b · Does this select a spatial metric?

For a lower phase tφᵢ at each holder, the second derivative at t=0 of the active price on link ij is

    κᵢⱼ (φᵢ−φⱼ)²,        κᵢⱼ = g Σ x   over blocks containing a lower.

This follows by differentiating the rotated x. Compare the two visits on separate copies pulsed only at the visit being tested. Sum these derivatives, one per active edge. With the [finite wait](member_duration.md) before A and the equally mixed sharp placements, the coefficients in order 02,45,01,24,35 are

| Field | 02 | 45 | 01 | 24 | 35 |
|---|---:|---:|---:|---:|---:|
| 0 | .04318 | .05279 | −.00442 | .02459 | −.01451 |
| −1 | .04552 | .05041 | −.05806 | .00801 | −.04999 |

These are absolute phase responses. The [common preparation tilt](member_regions.md) raises all five delayed duration prices with slopes above .03, while every κ falls with slope below −.05. Coefficient errors below .004 preserve the displayed signs.

On a tree the five differences are independent modulo a constant phase. The quadratic form therefore has three positive directions, two negative and one constant direction. No common nonzero factor makes it a positive spatial energy. This excludes a direct metric assignment to this phase response on these preparations. An excitation about a different reference, additional fields or a different effective action need their own comparison. No proper clock, mechanical strain or response of a common geometry has been established.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.contact_transport"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_contact_transport"
~~~
