# A return phase can move at fixed front time

**At 2678 the first response to 2687 comes at write 11 on both launches. Its phase changes by −.002430 radians.** The one- and two-link readings, even allowing a new complex gain and transfer per link, fail to predict the four-link response on the pulse.

[All sign means](priority_phase.json) · [Replay](priority_phase.py) · [Independent word check](test_priority_phase.py) · [Sharp tag comparison](../row_26/priority_echo.md)

## 2a · A local reference for the first echo

Use the [wide preparation](../row_26/wide_push.md), d=22, even lower, width 1/80, N=960, and its blank on the same 200-holder path. Level 4, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. This is a simulated follow-up with supplied launch, matched clocks and local colour controls. Use the original five writes per sweep including waits. No alignment after launch.

At home just before write one map 1 to (1+3)/√2 in the colour basis, preserving 2. A distinct responder L links right gives colour 3 either phase +1 or −1 immediately after the first possible outward arrival. Six signed π/6 [exposures](port_pulse.md) implement the minus sign given local address and aligned colour frames. Use matched control slots. Leave no detector record of 3 there. On independent terminal trials home reads X or Y on 1,3 with Y taking 1 to i times 3. Score other answers zero. Let Z be the **half difference** of the two complex X+iY means in phase order +,−. Count every attempt.

The two senders use links first served at write one. Successive outward steps have priority gaps Δ from 1 to 4. The return steps use 5−Δ in reverse order. The turning link repeats after five writes. Thus the unique earliest round trip reaches home at **1+5L**, with one forced stay on the responder's outward link. The chosen responders are interior. Before this return, no term involving the changed phase can contribute to the home coherence. The no-3 branch is unaffected and the phase difference retains exactly the 3 paths through the responder.

On all 1s the reference is unchanged. Each forced hop contributes (1+i)/2 and the stay (1−i)/2 after the common electric phase cancels. Therefore

    Z_L = (1−i)/2 × (i/2)^L,       |Z_L|² = 2^(−2L−1).

The square agrees with the conditional sharp count. A sharp interrogation at the responder removes this phase comparison. In a general 1,2 background let p be the probability of 1 at home. The tagged and reference branches have squared norms p/2 and 1−p/2. Each forced hop or stay is a scaled isometry on spectators. Thus the live-to-blank ratio R satisfies |R|² ≤ p(2−p), but the overlap of spectator outputs can change its phase.

## 2b · A held responder

Home 4174 sees a clean patch even on the pulse. Its responders at L=1,2,4 are 4175,4173,4167. The same Z values occur on the blank at 2678, despite different individual means. On the pulse at 2678, p=.98376059. The local backward cones through write 21 miss the lower, which starts no farther left than slot 107. The replay retains the entire reduced colour preparation on each cone, including missed launches, stays and returns. These are the readings at 2678.

| Responder | Out, back | Blank Z | Pulse Z |
|---|---|---|---|
| 2684 | 1, 6 | .25+.25i | .24767160+.24761057i |
| 2687 | 2, 11 | −.125+.125i | −.12327772+.12387842i |
| 2682 | 4, 21 | .03125−.03125i | .03080159−.03101540i |

A common complex gain times a fixed complex factor per link gives R₄R₁²−R₂³=0. The measured prediction error on these simulated means is **.00425065+.00344947i**. Even just a constant extra phase per link and common phase offset would require R₄R₁²/R₂³ real, whereas its imaginary part is .003602. For absolute error ε=10⁻⁶ per signed mean, each ratio costs at most 64ε/(1−32ε), using |Z_blank|≥√2/32. With that bound δ, the cubic residual costs at most 6δ(1+δ)² <.00039. This is a precision target.

The phase is an additional comparison of the released colours. The pulse changes that comparison at fixed contact times, including the holder-dependent overlap with the reference. Neither a fraction of a proper tick nor a geometric length follows from the phase without additional calibration.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.priority_phase` from the repository root.
