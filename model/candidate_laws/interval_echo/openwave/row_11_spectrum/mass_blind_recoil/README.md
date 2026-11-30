# A local detector can miss a charged recoil line

On the prepared fifteen-port Interval Echo ring, a phase impulse resolves the
recoil of all three charged cores at all five held momenta. A local vacancy
flag resolves 14 of those 15 lines and agrees with the phase impulse wherever
both clocks resolve. The five-defect core at $q=2\pi/3$ has recoil
$1.6312784\times10^{-6}$ native exchange units. The computed probability of
accepting that line is **6.535%** under the phase ramp and
**$2.543\times10^{-9}$** under the flag, counting every source refusal.
These are two ways to disturb and detect the same rested charge.
[Protocol](PROTOCOL.md) · [Outcome probabilities and simulated count banks](results.json)

The three vacancies of the sharp five-defect word occupy sites 0, 2 and 4.
At $q=2\pi/3$ their contributions to the translated single-site flag sum to
zero. The dressed line has a small residual flag response. In one fixed
acceptance bank the sampler draws zero target lines from $2^{29}$ starts
under the flag and 35,089,655 under the ramp. The changed contrast-four law
also leaves that flag clock unresolved. Omitting the intervention forbids
every held momentum by translation symmetry. The phase ramp supplies a
momentum change through signed port loads. It does not set the resulting
energy or force the target filter to accept.

The three registered-law rest lines are 16.00000000, 82.04665460 and
147.05535129 in common native exchange units. At $q=2\pi/3$, the corresponding
values of $(E(q)^2-E(0)^2)/(4\sin^2(q/2))$ are 16.7500, 0.0855590 and 0.000159925.
The simulated clock intervals have empty intersection at all five held
momenta, including under the changed law. A single lattice mass shell using
these route lengths, clocks and formation lines would require the same
value for all three charges. A one-cosine forecast based on the first recoil
covers all 15 registered-law held intervals. At contrast four the three-defect
core’s last held step misses that forecast interval. This comparison used no
experimental mass input. The [finite binding proof](../mobile_bound/README.md#binding-and-energy-resolution)
identifies the isolated line used by both instruments. Connecting one of
these prepared material bands to a physical lepton still requires a
calibrated dispersion and shared spin, charge and decay records of the same
carrier.

The calculations use the registered native contact terms on an existing
five-owner guide in the 20-cell federation. The guide, coherent timing and
phase intervention are supplied. The source checkout was
`4b65ad89cbed0dd20d0fd7243616c269e29060f5`. The full-word test reconstructs each held
line with a separately assembled load Hamiltonian and checks the detector
probabilities directly on the uncompressed words. The largest composition
has 30,030 load words and 2,002 states per momentum. A fresh local replay
including imports and receipt serialization took 0.89 seconds and 118 MiB
peak resident memory with one numerical thread. The receipt is about 741 KiB.
This local benchmark covers the prepared guide. Larger unguided search
domains require a separate resource measurement.

From the RER root, run the replay and the unreduced checks.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -W error -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.mass_blind_recoil.measure
python -B -W error -m pytest -q model/candidate_laws/interval_echo/openwave/row_11_spectrum/mass_blind_recoil
```
