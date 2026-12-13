# Can loading imitate a changed exchange on the two transfer bands?

**The two specified gates are distinguishable even with the bridge load,
incoming label and first meter hidden.** At count 415 a quarter-turn
port gives more than .5050 on the registered exchange and less than
.4953 on the changed gate in either band. A second setting distinguishes
a loaded bridge from a balanced one at a known incoming pitch.

[Receipt](band_control.json) · [Calculation](band_control.py) · [Tests](test_band_control.py) · [Band calibration](transfer_scale.md)

## Same receiver, two rules

Keep the [mobile charge and probe](charge_detuning.md) on the same
200 holders, with both d = .48 and 25/24, the first meter present or
absent and bridge circulation u = 0, +1 or −1. Release
`20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`
supplies the wiring and timing. These are fresh simulated flights.

For a detector control change only the coefficient of I−S at direct
meetings of the two marks during flight, from π/4 to π/2. All isolated
propagation stays the same. The changed contact is a full swap at zero
detuning. When the marked pair meets on the live bridge, use the joint
exponential of the changed exchange and diag(0,8uχ) in lower-left,
lower-right order. A swap followed by a separate voltage phase would
give another experiment. Keep the original alignment apparatus.

## Detect the exchange without knowing the incident branch

Use the [same two Fourier registers](transfer_scale.md#two-reports-of-spatial-phase).
Keep both rays in each cell, both pitch signs and left index magnitude
at most 12. Read the two right bands separately, magnitudes 15–18 and
22–25. The net pitch-change bounds refer to the lower-right assignment
A with the incoming meter. Interference with lower-left B is a separate
question on other copies.

Within the selected modes apply the quarter-turn comparison to the
two assignments. Give every miss, including a failed first meter, a
fair coin. The binary frequency on the original attempts is

    Q = (‖A−iB‖² + 1−‖A‖²−‖B‖²)/2 = 1/2 + Im ⟨A,B⟩.

One simpler detector keeps all address pairs in spatial order and
omits the Fourier apertures entirely. Both require the coherent
interchange with its electric writes. A retained order record forces
Q to 1/2. A phase error of π reverses the verdict. With calibrated
relative phase the following intervals include arbitrary classical
mixtures of the listed preparations and loads at each stop.

| Count | Gate | Either band | All pairs |
|---:|---|---:|---:|
| 415 | Registered | .50500 to .58552 | .57375 to .99617 |
| 415 | Changed | .41409 to .49521 | .00818 to .41243 |
| 400 | Registered | .50405 to .58554 | .61264 to .99550 |
| 400 | Changed | .41405 to .49664 | .00996 to .40276 |

After the 415-count trials the comparison at 400 was reserved for this
detector with thresholds .502 and .498 in either band, .55 and .45
overall. It passes. The earlier [transfer study](transfer_scale.md)
had already examined this stop on a subset of settings.

## An exact control for exchange alone

On a balanced guide any common change to the angle of the marked
exchange on a given contact leaves the order-even amplitude A+B
unchanged. Away from meetings the two placements have identical
one-body propagation. At a meeting the sum has exchange eigenvalue +1,
so I−S annihilates it. Induct over the scheduled visits. Any shared
spatial filter on the sum preserves the equality. This includes
contact- and count-dependent angles, provided no other price or
record distinguishes the assignments.

Use d = 25/24 and the original **positive-pitch** right windows with
their [two ray selections](transfer_scale.md#calibrate-the-two-rays-at-each-pitch).
On separate copies record ‖A+B‖²/2 summed over the two bands, counting
misses as zero. On both gates and both stops the frequency stays below
.0463 for u = 0 and above .0481 for either unit load, even with the first
meter setting hidden. This loaded comparison is numerical. The electric
step breaks the symmetry used in the proof. A .047 threshold here and
.5 on Q tolerate .0006 total error per binary frequency, including the
coherent calibration.

These tests distinguish the stated alternatives. They cannot resolve
every changed coupling. For example changing u and χ together while
keeping uχ fixed leaves the complete flight unchanged up to a common
phase. A separate electric reading can distinguish the circulation.
The tests do not imply that the registered interaction runs with
scale or locate an onset at the lightest charged excitation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$p.band_control" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_band_control"
~~~

Omit `--mounted` for the deposited guide.
