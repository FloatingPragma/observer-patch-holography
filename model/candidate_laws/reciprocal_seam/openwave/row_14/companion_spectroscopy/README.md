# Can a material transition measure the energy difference inside a charged target?

On an eight-owner Level 202 path, observers compared a neutral target N with a target C carrying one positive charge. Both preparations have the same ten stocks when the exterior companion is included. A material detector read a transition between them. With zero circulation, C lay **0.10694–0.10919 exchange units below N** after accounting for the measured exterior field. Moving the companion one link further gave the same internal difference. With one extra electric third circulating around the closed rim, the same comparison placed C **0.42059–0.42428 exchange units above N**. The background changes the physical ordering on this apparatus. [Native readings](readings.json) · [Replay](measure.py) · [Original neutral profile and diagonal work ledger](../neutral_singlet_profile/README.md)

| Background in electric thirds | Companion distance in links | Whole C minus N, exchange units | Exterior difference from the seam counters | Internal C minus N, exchange units |
|---|---:|---:|---:|---:|
| 0 | 1 | +0.39081 to +0.39305 | +1/2 | −0.10919 to −0.10695 |
| 0 | 2, held | +0.89085 to +0.89306 | +1 | −0.10915 to −0.10694 |
| +1 | 1 | +1.25392 to +1.25685 | +5/6 | +0.42059 to +0.42351 |
| +1 | 2, held | +2.08746 to +2.09094 | +5/3 | +0.42079 to +0.42428 |

## The preparation and the clock

All ten gates lie on the enrolled cycle in release `20261203-electric-seams-v1`, Level 202, radius 7,904. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The replay checks the native port at each end, consent, service rank and original flux, including the closing gate. The material stocks, initial electric circulation, isolated controls, common exposure and endpoint filters are commissioned simulation preparations. The receipt lists the archived gate readings separately. [Enrolled circuit](../../row_02/charged_recoil_grating/closed-enrollment.json)

The target holds six colour stocks on the eight inner sites. In N, two negative lower stocks complete the target and the two exterior owners hold neutral uppers. In C, an upper replaces one target lower and an exterior owner holds that lower. Both arms contain two of each colour, two uppers and two lowers. Any constant energy per conserved stock cancels. The neighbouring reference dimer compares the exchange action to the probability of a neutral transfer. The field dwell uses that same supplied exposure ratio, checked by independent dimer banks. These readings set an energy difference in exchange units.

Seven nearest-neighbour exchanges and their seven internal electric energies act throughout the dwell. The three remaining electric links complete the rim. Face advances and other matter contacts are parked. The reference choice adds the measured background to every directed link around the cycle and preserves Gauss divergence. A colour circuit supplies one way to write this closed increment. The experiment supplies the two initial windings and retains their absolute counter readings. [Returning-colour circuit](../../row_12/flux_period/README.md)

The source passes an ideal internal-energy filter on the neutral singlet. The terminal material detector accepts a negative exterior companion and the charged target's lowest singlet. Separate preparation banks record both filter acceptance rates. Exact integer inertia counts a single singlet below each cutoff. The neutral cutoff is 2 in both backgrounds. The charged cutoffs are 1.7 and 2.4, respectively. A phase-calibrated laboratory implementation of these filters on freely formed targets is open.

## How two exchanges read a sign

The apparatus can partially swap the exterior stock with the target. The direct boundary pickup has transition probability about 0.00080 at zero winding and 0.0000081 at one third. To resolve both settings, full native exchanges route the stock at inner site 5 to the boundary at site 7. The boundary pulse acts there and the routing exchanges undo the route. A full pulse on this pickup transfers the two selected lines with probabilities about 0.23280 and 0.07864, respectively. The choice of pickup was informed by its simulated visibility. The timed count banks use fresh copies.

On each copy the observer applies one partial pulse before a dwell and a second after it. The two allowed exchange durations produce the two pulse signs. The observer measures only whether the charged line and its companion pass at the end. Every intermediate material word contributes to that probability. A full swap of the two exterior sites before the dwell and its inverse afterward move the companion for the held test.

Write a pulse, up to a common phase, as (I + iσS)/√2 for σ = ±1, where S is the dressed swap. The term with two identities has zero amplitude between different endpoints. The two one-swap amplitudes have the same material matrix element w. They accumulate their respective charged and neutral line phases. Multiplying each of the four terminal probabilities by the product of its pulse signs and averaging cancels the two-swap contribution and all its cross terms. This leaves

    Dφ(t) = |w|² cos[(E_C − E_N)t + φ] / 2.

The phase plate is an extra isolated electric dwell on the first exterior seam. A separate counter bank reads F_N = 0 and F_C = 3 at zero winding, or F_N = 1 and F_C = 4 at one third. The calibrated differential energy (F_C² − F_N²)/18 is 1/2 or 5/6 per exposed link. A dwell giving a quarter turn to this difference supplies the second quadrature. The two readings give the signed transition frequency. Positivity of the internal operator and the two filter passbands select a single phase branch. A control that records the intermediate spectator label removes the interference. Its two held contrasts enclosed zero. [Native dressed exchange and electric operator](../../../electric.py)

## What the held receiver found

Observers froze the zero-dwell amplitude and first-separation frequency before predicting two fresh quadratures at twice the dwell and at the second separation. Moving the companion adds exactly one link with the independently read difference (F_C² − F_N²)/18. The rest of the internal release is the same. All eight held contrasts fell inside their prospective finite-bank bands. At zero winding, the held two-link in-phase contrast was **+0.073088**, against **+0.072893 to +0.073277** predicted. With one background third, it was **−0.019479**, against **−0.019590 to −0.019334** predicted. The table uses both measured quadratures of the held material detector. The fringe is independent of the diagonal work meter used in the original preparation.

Each pulse-sign bank uses 536,870,912 simulated preparations, sampled by binomial counts. Two-sided Clopper–Pearson intervals, the dimer and phase-plate uncertainties, and the prospective four-bank Hoeffding errors share a simultaneous coverage budget of at least 99% under that sampling model. The replay retains each count and computes the phase from those counts. It evolves all 22,680 participating nine-site words, including intermediate states with a colour at the exterior owner. The tenth site's stock moves by the registered full exchange for the separation control. An independent reconstruction in the joint SU(3) raising-operator kernel gave the internal gaps −0.10808933 and +0.42221584. The independent boundary matrix elements and both quadrature signs agree.

These receivers can separate the energy stored on the connecting seam from the dressed target transition, even when the whole assembly has the opposite ordering. On this finite support the background is distinguished by a seam counter, and its change shifts the internal energies after that subtraction. This makes the measured quantity a binding and transition energy of the specified supported targets. An intrinsic neutron–proton rest-energy difference requires independently identified species and a physical reference or isolation limit that fixes the dressing. The experiment supplies no absolute mass or conversion to electronvolts.

From the RER root, run with the mounted archive to reauthenticate the enrolled gates, or omit `--archive` to use the deposited gate receipts.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_14.companion_spectroscopy.measure \
  --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904" --verify
```
