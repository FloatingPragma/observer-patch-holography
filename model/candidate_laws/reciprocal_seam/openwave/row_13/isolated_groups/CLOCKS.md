# Can a finite clock resolve the nearest split?

**In a calibrated simulation, yes.** The hardest comparison gives −5.2870 × 10⁻¹⁰ with a conservative radius of 1.990 × 10⁻¹⁰. The exact [stationary calculation](result.json) gives −5.2869 × 10⁻¹⁰. Both resolve a cheaper detached layout. This requires continuing local records up to **762,939,453,125**. The archived run provides the enrolment only.

[Local clock signals](clocks.json) · [Replay](resolve.py) · [Adverse phases](test_clocks.py) · [Preparation and manifest](README.md)

## One comparison at a time

For each of the eight closest stationary alternatives decompose the change of charge report into neighbouring exchanges. Match the lower sites first, then colours, using shortest paths of minimum total length in each matching. Swap along each path, then retrace all but the last edge. Skip equal-charge steps. This gives 33 to 62 nontrivial comparisons per alternative. The comparison path need not have low work along the way.

Use a **fresh stationary reference** for each step. Prepare the specified outward sums and the corresponding gradient with the common transverse ground. Neutral uppers can be represented by vacancies in this calibration because the electric reading is the same. The measured price is for the field alone. In one control arm do nothing, in the other coherently exchange the adjacent stocks, including the registered flux write. At n continuing records undo that exchange and compare the two signs of the control in each of two quadratures on separate copies. No field reversal is needed. The two endpoints can agree on the contact, write and wait. Keep every outcome. The circuit assumes coherent path control, stable readout and equal timing for the arms. These are supplied measurements. This procedure does not drive the released nine through the intermediate configurations.

Let Δ be the new stationary price minus the old one. With electric write d in thirds at the contact, the mean complex sign is

    exp(−inΔ/6) exp(Σⱼ pⱼ (exp(−inθⱼ) − 1)).

Here θⱼ is the free rotation angle and pⱼ the mean displaced occupation in line j. This is the [ordinary comparison](../../row_14/ordinary_mass/README.md) for one coherent switch. The terminal exchange subtracts the original displacement. Overlap with the blank gives the phase and magnitude of the second exponential. The signs in the download use high precision for the accumulated angles. The decoder needs neither the angles nor the exact target price.

## No phase choice can hide the sign at this resolution

One write has |d| ≤ 4. Its transverse displacement costs at most 16/18 by orthogonal projection. Each quantum costs more than two, so Σpⱼ ≤ 4/9. Hence the second exponential has phase magnitude ≤ 4/9 and visibility at least exp(−8/9). Require complex mean error ≤ 0.003 including timing and calibration. Its added angular error is at most arcsin(0.003 exp(8/9)), giving total below 0.46 radians. No observed laboratory tolerance is claimed.

The steady gradient on an edge has magnitude at most six. Cut between the two endpoint potentials. All crossing currents point down potential and their sum is at most the total positive charge. A unit change on that edge has gradient projection of squared norm at most one. Thus |Δ| ≤ (2 × 6 × 4 + 16)/18 = 32/9. At n = 1 the angle lies within the principal turn. Use waits 1, 5, 25 and so on to 5¹⁷. Multiply the previous unwrapped angle by five and take the nearest turn of the new observation. Error is below 6 × 0.46 radians, less than π, so every turn is unique. The decoder rejects low visibility and inconsistent turns. Multiply the final unwrapped angle by −6/n.

Summing these readings telescopes the stationary differences. For k comparisons the error is at most 6 × 0.46 × k / 5¹⁷. All eight intervals exclude zero. On the hardest reading, stopping one stage earlier gives a worst-case allowance greater than the difference. This test establishes resolution for the stated two-point comparisons under these hypotheses. It cannot establish conservation to arbitrary precision.
