# Weighing charge while the delivery link stays active

**A booked lower changes the electric cost as long as
it remains delivered. Four local field stops suffice to
remove this contribution from each tested phase.** Its
permanent part also depends on the unobserved surface.

[Reserved settings](HOLDING.md) · [Gate and field](load.py) ·
[Charge observations](hold.py) · [Tests](test_load.py) ·
[Scalar recurrence](Wake.lean) · [Stability criterion](EXTERIOR.md)

## 2a · What changes on passage?

Use the [same two homes, run, calibration and source
subtraction](README.md). Remove the controlled magnetic kick.
Instead insert one extra observed seam between the store
and the delivery apparatus. For addition the lower passes
from 1597177764 to 1597177784. For withdrawal the reverse
direction on 1597177413 to 1597177458 is used. Retain the
new field until the return. When both transfers are made
together, keep both records on the same field.

For each gate a lower 5 and a vacancy 0 start with zero
through flux. The [native sector](../../../../../../../../dynamics.py)
fixes the two reciprocal readings after an exchange at
+3 and −3 in thirds. The exterior balances the initial
lower. The change on the gate thus agrees with the loss
and gain at the two ends. We supply the coherent crossing,
zero mean on the active surface before delivery, compensation
of the initial charges, and connections to the store and
target. The native exchange is used to calculate the write.
The test does not infer a certain transfer from a finite
uncontrolled visit. The extra seam has no holding term
that cancels its price. The earlier fork balance is unchanged.

As in the [pulse experiment](THEORY.md), the target carries
the same prepared free addition or withdrawal. The gate
remains electrically active even though the propagating
charge inside the target has no additional field coupling.
The comparison uses a fixed reference for the two sectors.
An unmeasured extra cost per loaded sector would survive
the subtraction.

## The electric correction can be read locally

Use j equal to the signed seam list. Immediately after
delivery the difference field has E₀ = 3j and zero magnetic
coordinate. At each subsequent field appointment the
holders record their electric difference from parking.
On an eigenmode x of D the electric multiplier after n
writes obeys

    C₀ = 1,   C₁ = 1−x,   Cₙ₊₂ = (2−x) Cₙ₊₁ − Cₙ.

Let S₀ = 0, S₁ = 1 with the same recurrence. Taking
differences gives Cₙ = Sₙ₊₁−Sₙ, so the sum of the first
t readings gives Sₜ. This is sin(tω)/sin ω on an
oscillating mode and t on a static mode. The [Lean proof](Wake.lean)
checks the recurrence and sum for every stop.

In the notation of the [field calculation](THEORY.md)
let μ be the D measure on j, P the projection onto
the range of Cᵀ (here C denotes incidence), and
a = 9χ = 1/12. The electric jump changes the static
label by 3(I−P)j. Give that sector the unchanged electric
price. On the other modes the jump is a displacement of
the electric coordinate alone. Thus

    static work per write       U = a ‖(I−P)j‖²,
    mean occupation on x > 0    dν = a dμ / sin ω,
    principal work per write    U + ∫ ω dν.

Use the same direct identification of the oscillators
on both static labels and the inverse electric translation
on return. These choices fix the phase at the gates.
Each charged branch has joint correlation

    Z = exp(−i T E_charge − i t U) exp ∫ (exp(−itω)−1) dν.

The return outcome with analyser phase u has probability
(1+Re(u Z))/2. In particular

    arg Z = −T E_charge − 3χ Σ_{k=0}^{t−1} jᵀ Eₖ    modulo 2π.

The first charge factor uses T intervals at the target.
The second term uses only the corresponding t field
appointments. No surface extension or common absolute
clock enters the subtraction. Replacing U by a different
static energy leaves the electric histories invariant and
adds the corresponding phase. This is why the static
energy choice matters. The [work ledger](THEORY.md#what-does-the-switch-pay)
uses the new ν and adds U/2 at launch and U times the
final delivered probability to the total field cost.
The charge and field entries keep separate units.
The [switched account](STROKES.md) has different endpoint
work with the same complete-write interference.

## Independent observations

The direct field calculation diagonalizes the area-weighted
face matrix and obtains the two seam projections on each
mode. The reader uses the native reciprocal update and
rounded electric means. On independent copies with the
[AB and AC material preparation](../../../../../../../../openwave/row_26/q_action.md),
the AB flip probability p fixes g = asin √p on the short
branch. The AC hop h and odd probability o give
χ = g(½−o)/(4h). Propagate the three probability intervals
by opposite corners and retain the same 10⁻⁶ absolute
mean resolution. The controller transfers this χ to the
field. The sign of a vacancy reverses both its excitation
and the signed electric reader.

Apply the [count bounds](README.md#resolution-and-replay)
with stream 37 on 120 new frequencies, giving combined
risk at most .00024. Use two rim controls and two enlarged
networks. In the latter, attach a reflected copy of the
patch along each exposed link, either directly or with an
extra unit face between them. The 111 cancelled internal
links of merged faces have no incidence and are omitted.
Both enlarged networks satisfy signed reciprocity and the
face degree bound. Their role is to test the inference from
the measured region. No identification of either outside
with the rest of the archived sphere is assumed.

At (T,t) = (4,1) the uncorrected single readings are
about .04858 radians per charge interval. All corrected
intervals lie in **.02774784–.02775037**, and each overlaps
the earlier motion and work results. All 32 [reserved](https://github.com/FloatingPragma/observer-patch-holography/commit/702b065864b82ebbc75211f1b1a59d8ab02e3a1c)
phase comparisons passed. Errors were below .000004
radians with propagated radii below .000040. Measured
contrast exceeded .90. The field responses at both
holders agree through the three electric updates. The
contrast and long-time price can still distinguish
the two enlarged networks.

| Transfer | Static work on double | Static work with extra face | Principal work on double |
| --- | ---: | ---: | ---: |
| Addition | .059542 | .059527 | .086038 |
| Withdrawal | .056525 | .056507 | .087003 |
| Joint | .120219 | .120158 | .173137 |

The units in this table are radians per field write.
The lower bound of the delivered spectrum includes
static work in addition to the charge term. Subtracting
the entire pulse energy from every individual frequency
would also remove variable radiation energy. The phase
identity instead uses the observed first moments with
the specified Gaussian reference and reader.

Run `radiation.hold` using the [parent commands](../README.md).
