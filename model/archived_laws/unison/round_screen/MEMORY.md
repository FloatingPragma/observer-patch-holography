# A finite budget for the Arc records

**1 and 2a.** Through settlement or 256 active passes, whichever comes first,
**44 qubits per corner** suffice for the [unit-gap instrument](law.py) on
levels 0–3, including both pin measurements and one optional initial 2¹⁸
momentum pulse. The trace norm error against the *same binned ideal record*
is below 2⁻³² for every load path. The finite probability of any reset or
tail is below 1.74 × 10⁻³². An active path at the cap reports timeout in both
models. There is no estimate here of timeout probability.

[Integer calculation and replay](arc_memory.py) · [Tests](test_arc_memory.py)
· [Projection argument](../capacity/README.md#photon-cutoff-and-journal-error)

## Instrument and cost

Keep d = 2⁴⁴ number levels and normalize the truncated thermal input. Use the
[integrated gates](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CUTOFF.md#what-is-finite) in edge then pin
order at opening, followed by nonzero load displacements, the pulse, rates
and closing edge then pin gates. Use increasing index within each group.
After each gate project its operated outputs onto the kept levels. Retain
the bin, flag any failure, replace failed local outputs by the ground block
and continue. Bin the opening mean and standardized contrast
√s(lo−hi)/2 separately, preserving the sign at zero. The independent split
sign keeps the load law and stop unchanged. The bound conditions on those
discrete choices, averaging over the other pointer outcomes.

Use width 2⁻¹² on [−2²⁰, 2²⁰) plus two tails, hence 34 bits per scalar.
With E edges and n corners each pass gives 3E+3n scalars and at most that
many gates, plus one gate for the entire pulse. At E = 1,920 and n = 642
the cap costs 69,030,914 bits for one copy of the bins, one flag per gate,
one binary drive entry per corner per pass and a timeout bit. Loads,
private hands, addresses, routing, duplicate copies and synthesis workspace
are separate.

## Why the pulse fits

For T ≤ 256 put F = 6T⌈√E⌉ + 2¹⁸ and U = 14+9T. Write B for the stacked
comparison matrix and k for an eigenvalue of BᵀB. By [the chart bound](SURFACE.md)
and the level cap, k < 26, ω² = k(1−k/36), 1/ω < 11 and √k/ω < 2.
In (ωx,p) units a full pass rotates. The sum of norms of the applied
momentum shifts is at most F. Thus at pass boundaries the mean norms of
x, Bx and p are bounded by 11F, 2F and F. A partial shear adds at most
√26 · 2F/6 to the momentum bound, including the closing step read backwards.
Partial opening drives fit within the same cumulative F. Hence use 3F
for any momentum or report mean.

The centered ideal covariance in these units has norm at most
1.5 max(1,ω²) + Tsk ≤ U per mode. The two kick noises contribute sk/4
each and the drift contributes sk/2 since ω² + (k/6)² = k. Consequently
position variance is at most Vₓ = 183+2T by dividing the mode bound by
ω². The Bx covariance norm is at most 4U. Partial momentum variance is
at most (1+√26/3)²U + 26/12 ≤ Vₚ = 8U by the shear and fresh recoil.
For a partial closing layer remove the remaining independent closing
recoils before undoing its remaining shear. Individual positions during
the rate layer are either old or new. Every report variance is at most Vₚ+3.

For C gates and M pointers the linked Gaussian number-tail and telescoping
proof now gives, with a = √(130) F,

    trace error ≤ 2n 2⁻ᵈ + 6C exp[−(√d−a)²/(4(Vₓ+Vₚ+1))],
    ideal tail probability ≤ 2M exp[−(2²⁰−3F)²/(2(Vₚ+3))].

Add half the trace error to the second bound. An optional implementation
tracks the noiseless displacement from previous drives in classical
control. Conjugate each gate by its input and output displacements and
translate its bin boundaries by the predicted report mean. This keeps the
same ideal reports with centered oscillator cutoffs. Setting a = 0 then
suffices at **22 qubits**, with reset-or-tail bound 3.91 × 10⁻¹⁷. The
controller may require a large finite table indexed by discrete histories.

## Check on delivered readings

Run `python -m model.candidate_laws.unison.round_screen.arc_memory`. The
six stops were 6, 61, 65, 220, 98 and 167. Binning the saved ideal readings
gave no tails, preserved every allocation sign and retained the same primary
[rate crest write](transit.py) at all 1,923 non-source station comparisons.
This checks those indices only. The large cutoff gates were not executed.
Unbinned statistics, arbitrary rare pointer histories and longer durations
require separate error bounds.
