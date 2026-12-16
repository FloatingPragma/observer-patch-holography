# Signed odds before the charges move

**2a · Four possible stopping ages give a stationary contact comparison.**
The signed log odds of its two ordered energy modes recover the subsequent
field work. The two outer launches have identical contact entropy. A fixed
entropy derivative of the odd answer predicts work differences on this
three-setting menu. Retaining the entire contact changes that derivative.

[Rates](return_charge.json) · [Replay](return_charge.py) ·
[Independent spectral and timing checks](test_return_charge.py)

## One blind lottery on every setting

Use the three [BK and DL returns](free_return.md) on Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot zero,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
On separate copies **before the first field write**, hold the true exterior.
Release only BK (1597177784→1597177787) or DL (1597177739→1597177738).
At a random local visit count ask for a hop, or on fresh trials ask for
the odd exchange sign including its electric write. Keep all trials,
pooling probabilities without the age. Reserve the one-visit rates and
the field comparisons on undisturbed copies. These are simulated follow-ups.

In initial and exchanged order, let Z mark the initial order positive
and X exchange the two. The [registered generator](../../SPEC.md#the-local-comparison)
up to a scalar is −gX−dZ, with d=χj(e+j/2), r=d/g and ω²=g²+d².
Here e is the launch flux, j the jump in thirds. BK has d=t/27,
t=−1,0,1. DL has d=0. Use g from the separate [BC comparison](../row_23/blind_gap.md)
under its branch bound.

* Measure BK hop probabilities p₂ and p₄ at t=1. Put q=2−p₄/p₂.
  Since pₙ=(g sin(nω)/ω)², q=−2 cos(4ω) ≈ 1.99998781.
* Give ages 0,2,4,6 relative probabilities 1,1+q,1+q,1. The energy
  coherence multiplier is proportional to (1+z)(1+qz+z²), z=exp(4iω),
  or its conjugate. The first factor vanishes at resonance g=π/4.
  The second vanishes on either outer setting. This dephases exactly
  for the stated gaps and ideal calibration. One further visit leaves
  both pooled rates unchanged.

On the sharp initial order the probabilities of lower and higher energy
are (1±d/ω)/2. Their log ratio is **2 asinh r**, signed by the energy
ordering. The pooled hop and odd rates are p=1/[2(1+r²)], o=1/2−rp.
Thus r=(1/2−o)/p without measuring an energy basis. Even imperfect pooling
preserves this ratio for p>0 since it holds at each age in cross-multiplied
form. At absolute errors ≤.0001 per pooled rate the ratio error is
below .000211 and the log-odds error below .000422.

| t | BK pooled odd | Log odds | Predicted one-visit odd | Field work |
|---|---:|---:|---:|---:|
| −1 | .52352619 | −.09427912 | .52356726 | −1/27 |
| 0 | .50000000 | 0 | .50000000 | 0 |
| +1 | .47647381 | +.09427912 | .47643274 | +1/27 |

Use p₁=sin²(g√(1+r²))/(1+r²) and o₁=1/2−rp₁. The
[resonant return identity](ReturnWorkSign.lean) gives W=gr per
contact with matched price units. DL contributes zero. All held
answers agree. Reversing the odd detector leaves the predicted hop
unchanged and misses the outer odd reading by over .047. A fair
0-or-2 wait also recovers W, yet one further visit changes the
outer mean hop by more than .00086. That ratio alone cannot certify
stationarity.

## What a common entropy reference buys

Use the **same** BK plus reference throughout. Mix in a small fraction
of one other preparation, keeping only the odd bit. Its binary entropy
slope in nats is

    S′odd = log((1−o₊)/o₊) (o−o₊)
          = log((1−o₊)/o₊) (W₊−W)/(2g(1+r₊²)).

This works because r is zero or ±r₊. More generally it holds for
mixtures on this menu with mean work. The predicted slopes to the
middle and minus settings are .00221556 and .00443113.

Instead compare the **full** dephased two-order references by
identifying initial with initial and exchanged with exchanged.
This identification across different launch fluxes is supplied.
The plus modular operator up to a constant is
−asinh(r₊)(X+r₊Z)/√(1+r₊²). Pairing with the mixture tangent gives
slopes .00222049 and .00443113, in ratio (minus over middle)
2/(1+r₊²), strictly less than 2. No common multiplier works on both.
The difference of about 9.85 × 10⁻⁶ nat from exact doubling in the full
comparison is a calculated prediction. Resolving it experimentally
needs a separate error budget beyond the pooled-rate test.
At the central reference both slopes vanish. Exchanging the energy
populations also leaves full entropy unchanged.

**2b · Remaining premise.** The entropy derivative equals the fixed
reference modular pairing on each specified algebra. The [finite first
law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
also needs the physical split into 2π times the bulk pairing plus the
central contribution, and identification of that contribution with
the edge variation. The contact carries no independent proper-ball
or area calibration. Its signed odds reverse at fixed positive g,
so they cannot set one positive modular clock rate across these launches.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.return_charge` from RER.
