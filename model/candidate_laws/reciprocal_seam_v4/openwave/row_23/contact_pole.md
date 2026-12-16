# Two contact poles and a pulse on three seats

**Single flights and the measured meeting turn predict two stationary
frequencies without a compact input profile.** Their splittings are
.01053975 and .03150236 radians per two-write sweep on two electric
settings. Changing one launch sign selects opposite lines near the stationary cell pitch π.
On the actual eight seats the first change in a sharp position report
comes on write three.

[Calculation](contact_pole.py) · [Rates](contact_pole.json) ·
[Interval checks](test_contact_pole.py) · [Contact calibration](transfer_scatter.md)

## 2a · A local test before any continuation

Use the [same eight seats](../rest_reference/spatial_inputs.json), entry
1235 on Level 202 r13952, release `20261203-electric-seams-v1`, shot
zero, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These simulated follow-ups keep the same alternating links, exterior
and field convention. Count local continuing writes from release.

Let A be the even layer, B the odd layer. Strip the common phase of
the starting field with the lower at zero. L,U are the single lower and
neutral turns. T is the common-link turn recovered from the separate
two-write fringes. Write (x,y) for lower and neutral with the corresponding
electric readings. Supply either normalized pulse

    p = |4,3⟩,     q = A†|4,5⟩,     ψₛ = (p + s exp(−iπ/6) q)/√2,    s=±1.

Here q just means the two launch coefficients conjugate to row zero
of T on (4,5),(5,4). No reverse time evolution is needed. The two
components have disjoint support on launch. After A, the upper from p
occupies 2 or 3, while the upper from q is at 5. After B their possible
upper seats still do not overlap. On fresh copies count all attempts.
At write three ask holder 1370899718 for the lower at 5 and 1370899719
for the neutral at 4. The two contributing paths pass through (5,3)
then (5,4), or (4,5) twice. Thus

    Pr(5,4) = |T₁₁ L₁₁ U₀₁ L₁₀ U₁₁ + s exp(−iπ/6) T₁₀ L₀₀ U₁₁|²/2.

| f | s=−1 | s=+1 | Lower at 5 alone, − then + |
|---:|---:|---:|---:|
| −1 | .02202850 | .13422360 | .28522392, .39741902 |
| 0 | .01884458 | .13742424 | .27590359, .39448325 |

The full 56-word calculation agrees with the path sum within 10⁻¹².
Erasing the relative phase gives the midpoint for both choices.
With fixed preparations, errors below .05 on each terminal rate
preserve the sign of each difference. This checks interference.
Assigning spectral weight also needs the repeated interior.

## 1 → 2a · The two stationary lines

Continue the calibrated turns uniformly in both directions. Move the
origin to seat 4. At cell pitch π, reflecting both positions about 0
preserves the phase convention. Call this reflection R. The odd lower
retains its electric excess d. Thus RAR=B and J=RA satisfies J²=BA.
J is a symmetry calculation, with no extra observer clock.

The [scattering equations](transfer_scatter.md) now require decay on
both sides of the meeting. For a trial centred frequency Ω write
ρ=±exp(−i(Ω+d)/2). Use the separated dispersion with
a=Re(L₀₀ conjugate(L₁₁)), p₀=|L₁₀|², c=cos Ω. For X=(z+1/z)/2,

    c² + c(a−p₀X)(1+X) + (a−p₀X)² + (1+X)²/4 = 1.

This follows by squaring the cosine addition formula. For each of the
two roots take |z|>1, w=−1/z and the two free spinors u,v with product
multiplier ρ². Use this product for x<y. Set h=Lu, k=Uv. For x>y take
the reflected product of h,k divided by ρ. The equation Jψ=ρψ leaves
two shared-link conditions. The column for each root is

    T (u₀v₁, h₁k₀/(zρ))ᵀ − (h₀k₁, ρu₁v₀/z)ᵀ.

Search for a singular two-column matrix in .88… .96 for each sign.
Only the trial vectors come from this search. At both fields the
[128-bit test](test_contact_pole.py) directly applies native RA to
the normalized trials cut at separation 80, including all exits. Its
residual is below 10⁻¹¹, giving sweep residual below 2·10⁻¹¹. The
[two-contact upper bound](../row_02/charged_pair/exchange.md#why-a-third-line-cannot-hide-in-this-window)
as [applied to this calendar](../rest_reference/branch_ratio.md)
allows at most two dimensions inside the centred arc ±.98. The two
disjoint residual disks therefore contain one simple line each.
Reflection makes their dispersions even about π, hence stationary.

| f | Ω low | Ω high | Low weight, − then + | High weight, − then + |
|---:|---:|---:|---:|---:|
| −1 | .92170659 | .93224634 | .206419, .000123 | .000097, .205080 |
| 0 | .90867726 | .94017962 | .219203, .000042 | .000008, .215387 |

For an independent consistency check subtract the two zero-transfer
[equal-split beats](transfer_edge.json). The free frequency cancels.
Both differences agree with the inferred splittings within 10⁻¹⁰ in
the calculation. Those earlier trials supply compact launch profiles.
They are held out of this inference, not blind searches for the lines.

## How much of a local pulse reaches a pole?

At π, q=J†p. For a line v the spectral weight is

    |⟨v,p⟩|² [1+s Re(exp(−iπ/6)/ρ)].

The sharp weight alone exceeds .1025 for both lines. Thus the local
return generating function Σ⟨p,(BA)ⁿp⟩tⁿ has a nonzero term
|⟨v,p⟩|²/(1−tρ²) at each isolated line. The pulse weights in the
table concern a single pitch. To address the whole local launch,
change pitch by at most .0005. The free lower hop in B changes the
sweep in norm by less than .000354, including shared hops. Both lines
persist by the same residual and rank bounds. Their original chord
gap exceeds .0105. Each trial's norm outside its line is bounded by
.000354/(.0105−.000354) < .035, allowing for the original residual.
This also bounds the norm difference of the two rank-one projectors.
The local pulse has the same vector at every pitch since both lower
positions belong to one cell. Its selected weight stays above .17
and the unwanted one below .0022 throughout that band. Integrating
with dK/(2π) gives **over .000027 of the entire launch** on the
selected line, counting only this band.

This is a bound on the specified uniform repeat with exact native
turns. The finite detector is sensitive to the pulse sign but does
not isolate a pole by itself. An added common price per inventory
shifts both absolute phases and preserves all the rates and their
splitting. No absolute rest scale, lightest charged identity or
onset of running follows.

Run from RER with
`.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.contact_pole`.
