# A delayed change in charge separation before the acceptance rate can change

**Reversing a single electric pulse changes the relative charge distances while leaving the pass probability fixed.** On the prepared P launch at count 64 the difference in the squared-radius score is +.002609 link² per attempt. Two initially separated neutral fragments given the same time to evolve give −.0000284. Recording the central electric reading before the pulse erases either sign contrast exactly.

[Pair counts and rates](relative_pulse.json) · [Calculation](relative_pulse.py) · [Checks](test_relative_pulse.py) · [Charge pairs](relative_profile.md) · [Launch](../row_13/escape.md#one-launch-and-one-release)

## What the receivers do

Use the same twelve holders from 1557806156 to 1557806862 at Level 202, radius 7,904. Release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring and priorities for simulated follow-ups. Keep both ends live, faces parked and the same four matched continuing counts per sweep, including waits. Use the signed ten **P left** preparation with minority amplitudes (0,1,−1)/√2.

* After count 52, for count 53 alone, add s = +1 or −1 to the forward electric reading on cut 5 from holder 1557804864 to 1557804352. Close it along the five-edge exterior return in the [receipt](relative_pulse.json). The supplied pulse preserves divergence. Undo the circulation before count 54. No sign-dependent record of the charge position remains in the apparatus.
* On separate copies omit the pulse, or record only the central electric value before the pulse and leave the record unread. Use fresh attempts at each stop.
* Pass if positions 10 and 11 hold one lower and one vacancy, in either order. This leaves nine occupied positions in 0…9 with total charge +3 in thirds. Use **no colour filter** and infer no launch identity from this selection. The [two-age tag](two_ages.md) was calibrated without an intervention.
* As controls start two [minimum-price neutral fragments](../row_13/escape.md#the-price-that-the-observers-can-certify) in CCLCU00CCLCU, each with alternating colours. Start at 0 for the same age or supply them at 40 for a shorter free wait. The same fresh split supplied exactly at 52 would have definite central reading zero and no pulse contrast.

In each passing layout count positive pairs L_d and unlike pairs U_d at distance d. Score zero for every miss. The [relative profile](relative_profile.md) gives two event scores,

    R = Σ d² (5 U_d − 2 L_d)/42,
    B = (2/9) Σ [L_d − 3 U_d + (L_d + U_d)/7] [cos(πd/6) − 1].

R is the negative squared radius minus the mean positive squared radius about the seven-charge centroid. B compares the signed pair score to shuffling the negative among those seven locations. Both remove a common translation. The receipt gives the **per-attempt** means, including all pair counts for both signs. Each Δ subtracts the rate at −1 from the rate at +1.

| Start | Pass at 64 | ΔR at 56 | ΔR at 64 | ΔB at 64 | Δpass at 66 |
|---|---:|---:|---:|---:|---:|
| Signed P left, 0 | .148582 | +.001230 | +.002609 | +.000381 | +.000133 |
| Split, 0 | .053487 | −.000087 | −.000028 | −.000011 | −.000014 |
| Split, 40 | .065403 | −.000271 | −.001044 | −.000172 | −.000104 |

On P at count 64 the per-pass squared-radius difference is +.01756 link². The common rate makes the sign independent of that normalization. These results compare one known launch with two specific controls.

## Why the sign is invisible first

Let F be the electric value on cut 5 at count 52. Adding s changes its price by (2sF+1)/108. Exterior costs are common within each sign. Since the first matching (8,4,0) cannot change F, the only relative effect is exp(−isF/54). The opposite impulses preserve every sharp charge probability until cut 5 acts at 56. The calculation resolves the thirteen possible F values for propagation, then adds amplitudes before squaring. A distinguishing record of F instead adds probabilities. Each recorded sector receives only a scalar phase, so **all** later stock probabilities then agree between the signs. The marked control may differ from leaving the charge undisturbed.

The first visit that can carry a change across each cut 5 through 9 occurs in order at 56, 59, 62, 65 and 66. This follows by commuting the phase through the local gates. A gate touches only its two positions and its own electric write. Diagonal prices on untouched links cannot advance the support. A pass asks only about positions 10 and 11. Through 65 its projector commutes with the propagated pulse, even if the central value is recorded. This fixes the pass probability for every input and leaves the internal pattern free to change. At 66 the P pass rates are .14256424 and .14269699 for −1 and +1.

**Resolution.** Absolute error 10⁻⁶ on each pass probability costs at most .000002 on its difference, resolving even the smallest count-66 signal. The same error on the directly averaged event scores resolves the reported profile signs. If reconstructing from separately estimated pair means, allow 10⁻⁷ absolute per lag count instead. The R contrast then costs at most 2 × 285 × 7/42 × 10⁻⁷, and B costs less than 4 × 10⁻⁶. These are sensitivity requirements. The tests replay the no-pulse comparison against the earlier bank and check direct signed evolution independently of the sector sum.

The delayed signal establishes sensitivity to the phase between different central electric readings. The marked and unmarked launches agree on every initial charge profile. The split controls respond too. [Varying the compact input](pulse_range.md) reverses the early signs. [Another split](split_pulse.md) imitates all three signs of P left. The [absolute terminal probability](last_pair.md) distinguishes the two tested families. Neither response establishes persistent binding, a breakup price or a change of coupling with scale.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.relative_pulse" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_relative_pulse"
~~~

Omit `--mounted` to check against the deposited wiring alone.
