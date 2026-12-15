# Two tagged returns on one Level 202 link

**H and P can separate two successive launches even though their responses overlap.** In the [two-clock comparison](../row_26/clock_balance.md), the four intervals are (1, 1, 1, 2) in continuing field writes. The GH preparation changes the electric background. The tagged times stay fixed.

[Live material comparison](live_tags.md) · [Calculation](paired_returns.py) · [Local marks](paired_returns.json) · [Independent leading coefficient and timing checks](test_paired_returns.py)

## 2a · Send, turn and receive

X is H **1549354375** and Y is P **1549354416**, both on port 8. Use the [registered Level 202 fork](fork_light.md), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the registration. All readings below are simulated follow-ups.

Repeat [DG, GH, HV twice](aperture_delay.md) with the same [exterior](early_pilot.md#enrolled-contacts-and-electrical-closure). D has a uniform colour, GH have distinct names with probability w and V starts lower. At six read the electric changes (HG, HV) in thirds. Retain (0,0), (0,−4) and (4,−4) with their full probabilities. Hold charges, hand the changes to the free field and start a separate local index at each observer. Use the supplied one field step per continuing write.

At H marks 0 and 1 add independent signs times the H8 flux vector. At P apply the [signed mirror](aperture_clock.md) after each step. The mirror adds its fixed sign times the gain times the local electric change along the P8 flux vector. For a one-write wait buffer each sample before applying it. The supplied controls can do work.

Replay all eight sign triples with **both pulses in each trial**. At P weight the electric record by the launch sign of interest. At H weight by that launch sign times the mirror sign. Average over all choices. Record the first nonzero coefficient for each tag. These are onsets across repeated signed trials. No single trial has to identify a pulse above an overlapping tail.

| Gain and wait | H sends | P receives | P turns | H receives | L, M, R, ℓ | H coefficient per tag |
|---|---|---|---|---|---|---|
| 1, prompt | 0, 1 | 2, 3 | 2, 3 | 4, 5 | 1, 1, 1, 2 | 1/2916 |
| ½, prompt | 0, 1 | 2, 3 | 2, 3 | 4, 5 | 1, 1, 1, 2 | 1/5832 |
| 1, wait one | 0, 1 | 2, 3 | 3, 4 | 5, 6 | 1, 1, 1, 2.5 | 1/2916 |

P's first coefficient for either sign tag is 1/54. The reverse leg has the same transfer. Their product times the gain predicts H's coefficient. No path involving additional turns arrives as early. Only these leading paths require chart coverage. Absolute errors below 1/11664 per signed mean distinguish the front from earlier zeros and separate the two gains. This is a resolution target.

At P's second mark after handoff the **unweighted** means for w=1/3, 2/3, 1 are .0185932002, .0184778375, .0183624747. Errors below .00005 each resolve the differences. With charges held, the field update and each fixed mirror setting are linear. Signing removes the background and the other launch exactly on every terminal branch. Hence these timings agree for any mixture of the three branches.

## 2b · What remains to calibrate

The local origins can shift independently. The log interval contrast z is zero here. A one-write wait raises the apparent half trip by 25% at unchanged propagation. The turn records identify that extra wait. The colour change tests emission before a **stopped** handoff. It cannot change this pilot's transfer.

Using these intervals for a radial acceleration still requires a calibrated source and reference with a common physical response of signals and free probes, independently surveyed neighbouring areal radii, and stable proper clock conversion with bounded delays and sufficient resolution. The write protocol supplies neither that identification nor a limit in radial separation. Combining this timing with a change from an independent geometry would leave the shared-source premise open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.paired_returns"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_paired_returns"
~~~
