# Can a pair of coherent probes read the mixed phase directly?

**With an added interferometer, yes.** At sixteen sweeps the comparison predicts .451264 radians after removing the phase of a parked reference. A particular extra action that leaves every separate charge trial unchanged gives zero instead. A correlated circuit phase can reproduce every uncorrected probability. The parked control detects that imitation if the same circuit phase applies to both experiments.

[Probabilities](arms.json) · [Direct calculation](arms.py) · [Independent rotations](test_arms.py) · [Sharp prediction and scope](induced.md) · [Coherent exterior convention](../../CELL.md)

## The added apparatus

Use the same Level 1 path, count alignment and two disjoint outside loops as in the [sharp experiment](induced.md#what-holder-2-measures). Take probe u = (x,0,y) with x,y = ±1. The holders of the first loop coherently compare x = −1 and +1. Repeat at both choices of the second loop y. Each arm supplies its corresponding lowest stationary mode, including all electric writes. The forecast uses the calibrated four-position sweep to specify this preparation. Set each launch phase by a positive real amplitude at holder 2.

This requires coherent preparation of **different exterior readings**, a common phase convention through release, matched local counts, joint access to the first loop and erasure of the arm distinction. No uncontrolled copy can retain the sign of the first probe. This extends the apparatus in the spirit of the [cell test](../../CELL.md). The free visits in each arm remain the registered ones. The wiring archive and a set of independent sharp runs do not supply this interferometer.

The bypass circulations are (1+x,0,−1+y). The first and last loops have four and five exterior edges respectively. Pay the extra price χ[4(1+x)² + 5(y−1)²] per count in addition to every internal price. The exterior carries only these loop currents. Their differences are divergence-free when the active link is included. For fixed y and a common lower location the arm assignments differ by precisely two units around the first loop. Subtracting that circulation in the plus arm therefore aligns the electric records on every location alternative without inspecting the lower. Supply this calibrated controlled operation at readout.

## Two output probabilities

Write a and b for the aligned, normalized minus and plus vectors after n sweeps. With an equal split and relative phases 1 and −i, compare the probabilities of one port on separate copies,

    P = ‖a + b‖²/4,      Q = ‖a − ib‖²/4,
    Zᵧ(n) = (2P−1) + i(2Q−1) = ⟨a,b⟩.

For each stationary arm write Θₓᵧ for its phase per sweep including the exterior. Then Zᵧ(n)/Zᵧ(0) = exp[−in(Θ₊ᵧ − Θ₋ᵧ)]. Initial overlaps need not be real. Both moduli exceed .9 throughout. Divide this ratio for y positive by its counterpart for y negative. The result is exp(−inJ), where J is the mixed price. Every phase that depends on just one of the signs cancels. The registered exterior price has that property.

| Second loop | P at zero | Q at zero | P at 16 | Q at 16 |
|---|---:|---:|---:|---:|
| +1 | .990787 | .525598 | .895655 | .791520 |
| −1 | .991091 | .528997 | .983037 | .593201 |

The mixed ratio is .899896 + .436104 i. At one sweep it is .999602 + .028200 i. Both agree with the sharp prediction J = −.02820403 radians per sweep on its calibrated branch. The detector measures angles modulo full turns. The [test](test_arms.py) independently builds the two-word rotations including exterior phases and reproduces both port probabilities.

## Which phase can masquerade as an interaction?

Add a common price aₓᵧ = C(x,0,y) − C(0) per sweep **only during release**, using the [measured stationary differences](induced.md). This diagnostic rival preserves every previous sharp probability but gives J = 0. Now multiply the plus arm in the analyser by exp[−in(a₋ᵧ − a₊ᵧ)]. This restores both registered probabilities at every stop. A detector with this correlated phase would give the same apparent signal.

Repeat the entire readout with the lower parked sharply at 2 in both arms, electric prices still accruing for the same number of counts. This is a supplied reference. All its edge prices are separable in the two signs, so the mixed ratio is one. The correlated analyser instead gives it exactly the spurious mixed phase. Dividing the released ratio by the parked one cancels an arbitrary extra relative circuit phase at each sign and count **if it is the same in both experiments**. A phase that depends on the launch, on the lower's location during erasure or on enabling exchange need not cancel. A physical offset shared by the release and the reference would cancel too.

With independent absolute error bounds .008 per port probability, the complex error in each Z is at most 2√2 × .008. The angular error of each is at most asin(2√2 × .008/.9). Even adding eight such errors for the corrected comparison gives less than .21 radians, below half the sixteen-sweep separation. This is a required resolution for the probabilities, with phase alignment and preparation exact. It does not certify the apparatus or establish a physical onset for [OW-23](../row_23/README.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.arms"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_arms"
~~~
