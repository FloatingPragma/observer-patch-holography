# A clock test using only location reports

**2a · What the observers can exclude.** On the field-complete v5 tree, a source change on link 11 or 15 changes the registered motion in a way that no random choice of elapsed time for a common autonomous reference clock can reproduce. This statement concerns the 15-location sector with the same identification of sharp reports. A second comparison of opposite charges also excludes common changes of the individual pulse durations with the reference fields held fixed.

**2b · What follows for the rim.** The local 796→790 change predicts both decreases of the measured radius-two entrance flux. The registered electric action explains the clock test and the flux changes at fixed exposure. A simultaneous gravitational rate effect remains possible. Neither the flux nor the contact duration has been identified with a proper spacetime reading.

[Detector replay](clocks.py) · [Counts and bounds](witness.json) · [Lean path inequality](Clocks.lean) · [Controls](test_clocks.py)

## One launch and two location readings

Use [the v5 opening](../../consensus/README.md) and the [radius-two experiment](../../area/README.md), job `20261216-v5-r13952-02`, Level 202 shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to home numbers. Release the same tree with links 0 and 6 omitted, keeping the remaining 14 in priority order. The field words 347, 346, 341 and 340 are the $(J,B)=(00,01,10,11)$ alternatives of [the monitored primary](../../stationarity/README.md), with $E_{11}=-3J$ and $E_{15}=-4B$. Word 340 is the archive realization. The entire experiment below is a prepared follow-up.

Observer 0 at 1118 launches tag 5 among 1, then on different copies 1 among 5 and 2 among 1. These are contrasts $+4,-4,0$. Keep the opening fields of each panel. The all-single primary retains them. Ask all homes who holds the tag after three coherent contact lists. Keep the answers, then ask again after one further list. The control waits two further lists with no intervening question. A list ends at the observer's last visit to its own enrolled neighbours. Remaining disjoint contacts leave that answer unchanged. In the ordinary run 796 counts 3 and 4 visits, 790 counts 6 and 8, and observer 0 counts 9 and 12. The order and phase of the lists are supplied.

All 15 first outcomes have probability above 0.0017 on these settings. A positive outcome fixes the sharp position and all transported links within the same tree sector. Preparing a fresh tag there with the original link values would generally sample another sector. Each table has row equal to the second answer and column equal to the first answer. Normalize each column by its observed total. The test takes only these counts and the matched home names.

## Why random elapsed time cannot produce the readings

The [reference-clock proposition](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), `prop:reference-clock-witness`, uses commutation with the reference generator. [`ReferenceClockInvariant.lean`](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean) proves the conserved-expectation version. Here a sequence of different contact gates makes the energy of one contact unsuitable for an entire list. Apply the necessary commutation test directly to **returns**.

For one fixed contrast, suppose the reference and comparison returns apply $U=\exp(-itH)$ and $V=\exp(-isH)$ with the same autonomous generator in the common sharp basis. The two time laws can differ arbitrarily, including unbounded support. Within each preparation the law for the interval following the first observation must be common to its columns. Let $P_{ij}$ and $Q_{ij}$ be the probabilities of reading $i$ given $j$ on each preparation. Choose independent draws of $U,V$. Then $VU=UV$ for every pair and

$$
 \sum_k V_{zk}U_{kx}=\sum_k U_{zk}V_{kx}.
$$

Each summand on the left has $L^2$ norm $\sqrt{Q_{zk}P_{kx}}$ by independence, and similarly on the right. Isolate the term at $y$, subtract and apply both triangle inequalities. [`Clocks.separated`](Clocks.lean) proves the norm step. Every such clock must satisfy

$$
 \left|\sqrt{Q_{zy}P_{yx}}-\sqrt{P_{zy}Q_{yx}}\right|
 \le\sum_{k\ne y}\left(\sqrt{Q_{zk}P_{kx}}+\sqrt{P_{zk}Q_{kx}}\right).
$$

This comparison allows any cross-commuting families. It uses neither a spectral branch nor a timed phase measurement. It presumes the sharp rank-one question with the same home labels after a common interval. Intervals selected differently by the launch outcome, hidden unmeasured internal coordinates, or a change of detector can evade it.

### The recorded violations

Use reference 347. In one contact list every edge is used once, so each source and destination has at most one path. On the two displayed triples the only intermediate location shared by a path out of $x$ and one into $z$ is $y$. This gives zero on the right for the exact one-list model. The statistical test **does not impose those zeros**. It pays an upper bound for every other path.

| $x,y,z$ | Probe | Lower bound on left minus right, 347 to 340 |
|---|---:|---:|
| 796, 790, 1113 | −4 | 0.0024746 |
| 796, 790, 1113 | +4 | 0.0003520 |
| 1117, 1114, 1115 | +4 | 0.0026672 |

The same J comparison resolves 341, and the same B comparison resolves 346. The equal-charge controls pass the clock inequality. The extra-wait experiment also passes on both triples for all three probes. For example the J triple at +4 has a left side above 0.115 after the wait, but the other paths can account for it. Merely observing a rate change would miss that control.

The [98 primary pairs](../../loggate/README.md) agree on all fields except 11. On each pair the sharp one-turn transfer $y\to z$ is fixed and positive. Transfer $x\to y$ changes because the signed detuning changes at 11. The verified one-turn probability matrices give minimum model differences above 0.0024854 at −4 and 0.0003577 at +4. Only the four registered words received new simulated trials.

## Separate pulse durations and the signal carried by the field

Changing the duration of every pulse in a product of different generators need not preserve commutation of entire lists. The separate-pulse control in [the tests](test_clocks.py) shortens layers 3 and 5 by 10 percent. It fails the autonomous test but preserves the following equality.

For contrast $j$, link sign $s$ from the central launch and duration $t$, set

$$
 g=\pi/4,\qquad z^2=g^2+[j(j+2sE)/216]^2,\qquad
 p_j(E,t)=g^2\sin^2(zt)/z^2 .
$$

At zero opening field $p_4=p_{-4}$ for **every** duration. In reference 347 the 796→790 move uses link 11 alone. The 1117→1114 move requires retention on 12 then transfer on 15. All three links have zero opening field. Thus opposite charges have equal transfer probabilities path by path even if pulse durations vary and are correlated. This requires the same conditional duration law across the two charge probes at a given starting home, the same pulse order and the unaltered reference generators. This second test allows different clock laws at different starting homes.

The archived-field follow-up 340 violates these equalities by at least 0.005695 at 796 and 0.003790 at 1117. The declared electric shift accounts for both. On link 15, the −4 probe has equal absolute detuning on both B alternatives. Its one-turn probabilities are blind to B, while its two coherent turns can distinguish them.

For −4 the entire change of the [radius-two entrance flux](../../area/aperture.json) at fixed B is the change of 796→790 transfer. From the two sharp columns alone the predicted drop for 347→341 lies in [0.00498032, 0.00498662] and for 346→340 in [0.00498032, 0.00498663]. Separate entrance counts gave 0.00498338 and 0.00498369, each with allowance 0.00000841. This is a retrospective transfer check with independent samples. It does not turn these homes into proper clocks on [the candidate geometric rim](../../loggate/rim/README.md).

## Precision and replay

Each of 15 tables uses $2^{48}$ independent simulated trials. The conditional sample size $n$ is the observed number with that first answer. Conditional on these counts, use Hoeffding radius $\sqrt{16/n}$ per terminal frequency. For zero successes use the upper bound $32/n$, since $(1-p)^n\le e^{-np}$. Include a $10^{-12}$ numerical guard. The union risk for both bounds on all $15\cdot225$ entries is at most $3\cdot15\cdot225e^{-32}<1.3\,10^{-10}$ under the stated sampling model. A direct registered-sector replay checks the independently calculated probabilities from the gates. The finite-sampling bounds do not include uncertainty about the physical choice of instrument.

From RER run

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.lapse.witness
f=model/candidate_laws/reciprocal_seam_v5/research/holography/common/lapse/witness
python -B -W error -m "$p.clocks"
python -B -W error -m pytest -q -p no:cacheprovider "$f"
(cd Lean && lake env lean -DwarningAsError=true "../$f/Clocks.lean")
```
