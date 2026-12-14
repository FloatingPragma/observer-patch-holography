# Do the same nine answers also time the contact?

**The entropy slope recovers the exchange generator. The record by itself has no moving clock hand.** If 291 and 290 keep the two colours after the reading, each group of trials supplies a working pair clock. The two clocks disagree on the step size. A third visit tests the direction of the turn without dropping either group.

[Experiment and checks](word_clock.py) · [Joint rates](word_clock.json) · [Contact instruments](../row_26/contact_words.py) · [Earlier pair clock](../row_26/pair_clock.md)

## 2a · Three different generators

Use the [Level 4 path](../row_26/shared_relays.md) 291–290–481–483–480 with independent uniform colours at release. The receipt pins the contact data and run manifest. Start a fresh copy per setting. Retain the four live contacts, fixed exterior and aligned continuing counts including waits. These are simulated follow-ups.

At the first contact 291 reads x in a random one of four calibrated common bases. After the turn both holders report whether they see x. Given the setting, all nine allowed words are equally likely. The shorter register keeps x and whether 291 changed. Its probabilities for each x are 1/9 on change and 2/9 otherwise.

* With P the odd projector, the mean change effect is E = (I+P)/4. The independent checks verify this also for the across-pair instrument after averaging its two orientations. Pull back the shorter register's negative log probabilities to the pair. This gives K = log(9/2) I + log(2) E. The entropy derivative reads log(2)/(2π) times the change in mean contact action (π/2)P. At t = 2π/log(2), exp(−itK) gives the contact up to a scalar.
* On the shorter **labels**, even a coherent six-level register with the indicated diagonal weights completes a full period at that same t. Its gap is log(2). Exponentiating first and then pulling back gives only a scalar. A classical journal fixes every label at every modular time.
* On the **undisturbed pair**, the reference I/9 is tracial. Its restriction to any observable subalgebra remains tracial, so its modular flow is the identity. This applies equally to the independent five-holder blank. One can prescribe a new reference proportional to exp(−K), but its odd rate 1/(1+2·2^(1/4)) differs from the actual 1/3.

These distinctions use the [clock criterion](../../../../../paper/executable_observer_construction.tex#L1231-L1253). The probability derivative fixes a mean on every variation without making the measurement map multiplicative.

## A clock conditioned on what 291 saw

Supply ideal projective measurements leaving the colours available. Keep the full log for counting and use only the change bit to group the subsequent readings. Average over x and the setting. After the first visit the unnormalized pair operators on both seeing x, only 290 seeing x and only 291 seeing x are

    (I−P)/18,    (I+P)/36,    (I+P)/36.

Indeed, equal initial colours stay equal. On unlike colours either order is found with probability 1/2. The four bases give a sum of equal-colour projectors 2(I−P). These three contributions sum to I/9. Replacing the terminal colours by independent uniform ones would keep all nine frequencies and erase the conditional clocks.

During the next visit 291 waits. Mixing 290 with uniform 481 by the half exchange maps each normalized pair σ to (σ+I/9)/2, since its one-holder reductions are uniform. Write p for the conditional odd rate. For σ = (1−p)(I−P)/6 + pP/3, the odd gap of −log σ is s = log[(1−p)/(2p)]. The signed modular step on effects is −π/(2s) on the short branch.

| Group | Incidence | p after first | p before third | s before third | Step before third |
|---|---:|---:|---:|---:|---:|
| Changed | 1/3 | 1/2 | 5/12 | log(7/10) | +4.40400 |
| Unchanged | 2/3 | 1/4 | 7/24 | log(17/14) | −8.09038 |

There is **no common step even allowing extra turns**. It would require the ratio of the last two gaps to be rational, since each gap times the step must equal −π/2 modulo 2π. No nonzero integer powers of 7/10 and 17/14 coincide by the prime 17. The first gaps −log(2) and log(3/2) fail the same test by the prime 3. This concerns the two conditional references. A single independently chosen reference held fixed across inputs remains possible.

## A held sign comparison at count three

Before the third contact 290 applies the [signed π/6 pulse](port_pulse.md) to a fresh independent common ray. After the contact 291 tests the same ray. Use no feedback. For a turn exp(−iθP), the plus minus negative hit difference in each group is (3p−1) sin θ / 6, by expanding the identity and swap parts of σ. Multiply by the group incidence for rates per original trial.

The registered turn yields **+1/72 and −1/72**, in table order. Their sum vanishes. Reversing the turns preserves the first nine frequencies and both later odd rates but reverses the two signs. Using the entropy step magnitude t on the actual changed-group reference at the third contact would predict absolute difference |sin(t log(7/10))|/72 < .00128. Errors below .003 per joint hit retain the separation even allowing those errors on both predictions. These margins assume the stated preparations, instrument and phase calibration. Divide the receipt by 10¹⁰. Odd and hit frequencies include incidence. Steps include the calibrated turn direction.

**2b · Limit.** The trial checks contact phase and the consequences of reading the colours. It supplies no independent proper frequency, duration of a [wait](wait_loops.md), gravitational coupling or optical trajectory.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27.word_clock
.venv/bin/python -B -m "$m"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
~~~
