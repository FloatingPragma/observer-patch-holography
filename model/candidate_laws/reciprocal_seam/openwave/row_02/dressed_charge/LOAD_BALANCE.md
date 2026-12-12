# Can adding one stock and removing four give an absolute charged line?

Observers 11 and 10 can compare two ways to put charge $-e$ on the first arm. The electric energies agree on each arm separately. In a coherent comparison with weights $4/5$ and $1/5$, even the **mean load** of each arm agrees with the blank. The measured joint frequency ranges from $1/4$ to $9/4$ as the arms move apart. At each separation the connecting links account for that whole frequency. A second arrangement gives an additional $5/6$.

The [replay](load_balance.py) uses a fresh apparatus on the [authenticated strict service](MEDIUM_SOURCE.md) at 10–11 in Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The two twelve-owner paths in that source are used without branches. Here A starts at 11 and B at 10. Close other seams. Use one field step per continuing comparison of 11 at $h=1/3$, matched at 10. The arm gates, stock placements, coherent controls, neutral hand and phase compensation are supplied. The units are those of the c4 electric factor at $\kappa=18$. Park all material interactions during the dwell.

## Two switches from one blank

Number the sites on each arm from zero at the bridge. Add $d=0,1,2,3,4$ to every slot below. Each triple holds the three colour labels in order. Other sites are vacant. A transfer uses the empty slots in the last two columns. The layouts were selected by matching the sums of squared cuts. They test identifiability on designed examples.

| Layout | Arm | Colours | Lower | Upper | Destination of colours | Destination of single |
|---|---|---|---|---|---|---|
| First | A | 1,6,7 | 2 | 3 | | 0 for lower |
| First | B | 0,2,5 | 4 | | 1,3,6 | 7 for upper |
| Second | A | 0,5,6 | 3 | 2 | | 1 for lower |
| Second | B | 1,4,6 | 3 | | 0,2,7 | 5 for upper |

To prepare the blank, first specify its input by transposing the listed upper to 11 and the B lower to 10, replacing these two by vacancy and double. Set every tree link by the downstream charge. The common seam is blank. Trigger the strict write, read the collar and both assignments, swap if 10 has upper and wait otherwise. Both collars and both assignments lead to the same sharp preparation. Undo the two positioning transpositions. This gives the table. The original journal reports the lower at 10. It supplied neither the extra stocks nor this comparison.

The add route sends the B lower into A. The hole route sends the A upper and then its three colours into B. Use full neighbour swaps along the path and retrace all except the last edge. Wait to equalize the lengths with the longer route. Record reciprocal cuts on calibration copies.

| Change on A | Load $N$ | Charge in units of $e$ | $T_3$ | $Y$ |
|---|---:|---:|---:|---:|
| Add | 1 | −1 | −1/2 | −1/2 |
| Hole | −4 | −1 | −1/2 | −1/2 |

The B changes are opposite. These are projections in the common weak frame. Sharp colours and projections alone do not establish a singlet and a lepton doublet.

## Reading the scale

At zero depth the A and B sums of squared field readings are $(18,11)$ for the first blank and both transfers. In the second layout they are $(12,8)$ on the blank and $(27,23)$ after either transfer. Sum from the free end of each arm, squaring each cumulative charge in thirds before crossing the next link. The bridge adds 9 only on transfer. Increasing $d$ by one adds two links carrying three thirds on transfer and zero on the blank. Thus the frequency is
$$
\omega_d=(2d+1)/4+2s/36,\qquad s=0\text{ or }15.
$$
The charged alternatives are degenerate even before adding the supplier energy. They have different local records.

Compare the blank route coherently with the normalized sum of twice the add route and once the hole route. Dwell for $n$ comparisons, reverse the gates and compensate the electric phase of each zero-delay round trip. A reverse swap keeps the sign of the electric dwell. At $d=0$ the first layout accumulates 4176, 5423 and 4067 squared units on the three zero-delay routes. An uncompensated comparison gives a phase of about one radian even at zero delay. The [independent replay](test_load_balance.py) runs the registered electric stepper and checks all three control outputs.

With optional local load turns $\exp(-iaN_A)$ and $\exp(-ibN_B)$ during the dwell, the returned complex hand is
$$
z=e^{-in\omega_d/3}\big(4e^{-i(a-b)}+e^{4i(a-b)}\big)/5.
$$
Read both quadratures by interference with the blank. Retain the output orthogonal to the prepared sum. It has probability $(1-|z|^2)/2$ in this equal-arm comparison and vanishes at the four tested settings. At $a-b=\pi/5$ its probability is $8/25$. Which-route readout during the dwell changes this experiment.

At $n=1$ test each subset of arms with a supplied $2\pi/5$ turn. Both arms together leave the hand unchanged. Either arm alone rotates it by a fifth turn with opposite signs. The one-arm pulse is a [selective drive](../../../../../experiments/joined_seam/GLOBAL_GROUP.md), with the action specified above. Each of the 40 settings uses 65,536 simulated binary trials per quadrature. By Hoeffding the simultaneous 99% complex radius is $2\sqrt{\log(4\cdot40/0.01)/65536}$. The angular radius is its arcsine. The displayed frequencies and pulses give angles inside the principal branch. Without a pulse the first layout at depths 0 and 4 gives 0.1877 to 0.3337 and 2.1702 to 2.3161, rounded out. The second at zero gives 0.9996 to 1.1456. These intervals test the detector on the calculated probabilities.

## Why the mean cannot fix a rest energy

For any finite support in this alphabet let $C$ count colour singles and $N$ all singles plus twice the determinants. Then $6Y=5C-3N$. For **every** tag and blank pair with sharp difference $\Delta Y=-1/2$, including holes, $\Delta C=3k$ and $\Delta N=1+5k$ for integer $k$. Thus $(\Delta N-1)(\Delta N+4)\ge0$. At zero mean the second moment is at least four. These two routes attain equality. [Integer proof](LoadBalance.lean)

There is also a coherent statement. Let $T$ map the blank to the tag with $[Y,T]=-T/2$. Every supported matrix element has that same difference. For $R=\exp(-2\pi iN/5)$ this gives $RTR^\dagger=e^{-2\pi i/5}T$, even for superpositions across $k$. Dressing by neutral field modes leaves the identity unchanged. If an isolated arm conserves its load, adding $2\pi N/(5h)$ to its energy rotates the proposed one-step correlation
$\langle T^\dagger e^{-ihH}T e^{ihH}\rangle$
by this factor. Hence even a mean-matched line has an ambiguous phase relative to its separate blank. At general shifts the components can split. A sharp difference is essential. A mean hypercharge alone does not give the identity.

The [native total-load shift](../native_mass_identifiability/README.md) is common to the **whole** apparatus. The other arm supplies the inverse factor exactly. No terminal reading resolves that shift. When weak and colour inventories are separately conserved with no relative phase reference, the [continuous ambiguity](../vacuum_reference/README.md) already permits a shift proportional to $-2Y$. The fifth-turn test needs only total-load conservation and equal exposures. It applies to this assignment of a single-arm rest phase. An independently calibrated recoil law or a proper-time comparison with measured coupling to the same tag could still fix a mass. [Reproduction](README.md#reproduction)

## Can an exactly equal load carry either charged lepton weight?

Compare the weak current of the whole tagged arm with its blank in the same calibrated weak frame. Count a double as one upper and one lower. In units of $e$, $Q=C/3-L$ with $L$ the lower count. For any finite replacement with $\Delta Q=-1$ and $\Delta N=0$, integrality gives $\Delta C=3k$. Hence

$$
\Delta Y=5k/2,\qquad t=\Delta T_3=\Delta Q-\Delta Y=-1-5k/2 .
$$

Every allowed $t$ lies outside $[-1/2,1/2]$. This excludes both the charged weak doublet weight and the weak singlet weight for the **replacement**. The outgoing lower alone can have $T_3=-1/2$. For example, replacing U with L in the [four-single comparison](TRANSFER.md) gives $t=-1$ at W. This test assumes the stated weak-current identification and says nothing about spatial spin.

Observers 11 and 10 can score one bit, $|t|\le1/2$, by comparing half the upper-minus-lower counts on the blank and delivered words. For a coherent transition use the output and a retained dual input reference. Every supported matrix element has the same exclusion on their difference. Weak-neutral field dressing preserves it. If the two sharp conditions hold jointly with probability at least $1-\epsilon$, the bit has probability at most $\epsilon$. Separate unpaired marginals do not establish that joint condition.

The [exact control](load_balance.py) uses the first blank at depth zero with three uppers at B slots 1, 3, 6, a double at 7 and three balancing colours at 8, 9, 10. These are supplied stocks on the Level 4 replica. Keep repairs parked. In all four booked comparisons the bridge reads three thirds outward at 10 and the inverse restores the blank.

| What A receives or exchanges | $\Delta N$ | $t$ | Bit |
|---|---:|---:|---:|
| Upper exchanged for B's lower | 0 | −1 | 0 |
| Three colours exchanged for B's three uppers | 0 | 3/2 | 0 |
| Lower into a vacancy | 1 | −1/2 | 1 |
| Double into a vacancy | 2 | 0 | 1 |

Mixing the first two with probabilities $4/5,1/5$ reproduces the single's mean. Using $3/5,2/5$ reproduces the double's mean. The bit distinguishes both mixtures exactly. Since $(t+1)(t-3/2)\ge0$, their variances 1 and $3/2$ are the respective minima among all equal-load replacements with those means. [Independent enumeration and controls](test_load_balance.py)
