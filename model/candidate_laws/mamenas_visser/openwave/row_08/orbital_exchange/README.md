# Where can the energy of a cold placement go?

On the Mamenas–Visser contact (0,1), keep one marked and one clear source stock in their orbital grounds. Hold the source end. The two orders have different energies on this apparatus. Denote the higher and lower orders by H and L and their energy difference by Δ. Give the receivers the two native three-rung spectra with clear and marked spacings A and B. These are separately clocked copies of the same generator. Count energy relative to each sector ground. Fix the total numbers of clear and marked receiver stocks so that their unknown sector offsets cancel. A change in one-end placement measures the work of that hold. A free pair has a different energy question.

The [source and shelf experiment](../../row_02/charge_sector_floor/README.md) fixes the two ground projectors, separate simulated clock counters for two sources at two stations, and one supplied resonant transfer between a marked first rung and a clear first rung. Its counts and transfer results are public. This retrospective search uses those clocks. It introduces no measured particle parameters. The scope is a closed local conversion acting on the two source placements and an additive orbital receiver, with zero work at the control. Energy carried off by any further degrees of freedom would enter a different balance.

## Test and controls

1. Compare Δ with every energy a receiver can gain from entirely cold stocks. Include arbitrarily many clear and marked helpers, coherent operations, either sign of the placement change and any rearrangement that preserves the sector counts. Test the positive separation from the nearest allowed sum with the native generator and the raw phase counts, including both one-end holds, the two-end hold and interrupted-phase controls. Reject the exclusion if any allowed sum equals Δ. Report the lower confidence margin or an unresolved margin. Bound the leakage when the interaction has a stated energy-commutator error.
2. With two receivers, enumerate both input placements, every sector word and all nine orbital enrollments at each word. Search all transitions conserving the placement plus the receivers' energy. Inspect both fixed sector words and rearrangements preserving their counts. Identify the minimum occupied receiver preparation that admits payment and give the outgoing rungs and directions. A positive cold conversion, a missing resonant pair or a missed complementary outcome rejects the classification.
3. Keep the two-level exchange pulse area π/2 from the shelf experiment. Extend the supplied exchange in two ways. A high-to-low source turn raises a clear rung and lowers a marked rung by one. Give that transition either a unit matrix element or the truncated harmonic-ladder element √((i+1)j), where i and j are the initial clear and marked rung numbers. Use the adjoint for the reverse transition. All inaccessible edges have zero matrix element. Compare the native signed contact, bypass and both exchange laws with identical preparations and terminal readers, including every no-transfer outcome. Check energy conservation, reversibility, and a coherent input across an allowed exchange. A difference on the commissioned first-rung experiment rejects compatibility with that calibration. Search the complete sector and rung menu for measurements that distinguish the extensions.

Each proposed exchange is a supplied local interaction on four stock registers, with a fixed exposure and an independently powered one-end hold. A claim that the two-port repair implements this interaction needs a compilation into that repair. The pulse conventions and the use of occupied receiver preparations are part of the law comparison.

## Which orbital receivers can take the measured work?

Let $\phi=(1+\sqrt5)/2$. The [two native rotation spectra](../../row_17/isotope_response/PROOF.md) give the triplet levels $(-g,0,g)$ at each end. At contrast $\sqrt2$, substitution in the rotation angle gives

$$
D=\pi\sqrt3/10,\qquad A=D\phi,\qquad B=D/\phi,\qquad \Delta=A-B=D .
$$

A mark at the held end occupies its ground at $-B$, while a clear stock there occupies its ground at $-A$. Their unheld partners contribute zero to this comparison. The receiver spacings are independently read in inverse native exposure. The executable checks the six eigenvectors in the registered generator and the two cold projectors against the actual signed source channel.

On a release that takes H to L, write $a,b$ for the changes in total clear and marked orbital rung number over **all** receivers and helpers. They are integers even when two stocks exchange positions. Fixing the receiver sector counts cancels any additive offset of each sector. Energy conservation requires $aA+bB=\Delta$, hence $(a-1)\phi^2+(b+1)=0$. Since $\phi^2=(3+\sqrt5)/2$ is irrational, **every** such release must raise the clear total by one and lower the marked total by one. Conversely, these changes give exactly the required energy. A receiver must supply at least one incident marked rung and a vacancy for the clear rise. Two receivers, one clear ground and one marked middle rung, suffice. The reverse transition refunds the marked rung. For $k$ net drops of identical held placements on this additive menu, the same equation gives $a=k$, $b=-k$.

This selection rule applies to every matrix element of a joint unitary commuting with total energy. It also applies to an energy-intertwining isometry with all energy-bearing records and helpers included. A coherent superposition within an allowed input eigenspace or a passive reference cannot introduce a forbidden output energy. With entirely cold receivers, the closest available energies to $\Delta$ in the union of all finite receiver banks are $B$ and $2B$. The minimum separation is $d=2B-\Delta=D/\phi^3=0.128454$ to six decimals. For an incoming H state $\psi$ with cold receivers and energy $E$, project onto returns with placement L using $Q$. Then

$$
d\,\|QU\psi\|\ \leq\ \|(H_{\rm tot}-E)QU\psi\|
 \ \leq\ \|[H_{\rm tot},U]\psi\|.
$$

An operator-norm error $\epsilon$ therefore bounds the cold conversion probability by $\min(1,(\epsilon/d)^2)$. A rotation from H with a marked ground to L with a marked upper rung attains the inequality for small rotations. Balancing the mean on one enrollment permits mixtures of the two wrong energies $B,2B$ with exactly the target mean. Such a counterexample is distinguished by reading each terminal rung. The positive margin $d$ concerns one drop. For $F_n$ simultaneous drops and $F_{n+1}$ outgoing marked rungs on sufficiently many cold receivers, the mismatch is $\lvert F_{n+1}B-F_n\Delta\rvert=\Delta/\phi^{n+1}$, with $F_1=F_2=1$. Exact conservation excludes every such conversion, while the error margin tends to zero.

On archived simulated counts the outward-rounded one-end gap interval covers 0.53664 to 0.55185. The clear spacing lies between 0.87071 and 0.88933 and the marked spacing between 0.32674 and 0.34518. Each range encloses every applicable sign, source and station interval. The simultaneous 99% lower bound on $d$ is **0.10164** in the clock unit. The counts bound the positive cold separation directly. The exact integer selection rule uses the specified generator. The two-end hold is compatible with zero and the intervening location read removes the fringe. These are separate simulated clock counters from the [two archived sphere preparations](../../row_02/charge_sector_floor/DESIGN.md).

## A distinguishing observer experiment

With two stock receivers there are 72 preparations, counting both placement orders. Eight high-to-low matrix elements are resonant when each receiver retains its sector. Allowing the two stocks to change addresses at fixed sector counts gives sixteen. Two clear stocks or two marked stocks alone give none. On a permitted fixed-sector pair, clear rung $i$ and marked rung $j$ couple to $i+1,j-1$. The slice of the exchange generator on this pair is $wX$, with $w=1$ for the flat shift and $w=\sqrt{(i+1)j}$ for the ladder. A pulse of area $\pi/2$ gives transfer probability $\sin^2(\pi w/2)$ and its complementary no-transfer probability. Each law acts as the identity on unused states. It extends by the identity on source modes outside the two cold placements, an invariant complement of the held energy. The native signed source control changes the placement with probability $1/2$ while leaving both receiver stocks alone. That contact need not conserve the one-end held energy. The disconnected control preserves all three readings.

| Incoming clear and marked rungs on H | Flat transfer | Ladder transfer |
| --- | ---: | ---: |
| Ground, middle | 1 | 1 |
| Ground, upper or middle, middle | 1 | $\sin^2(\pi/\sqrt2)$ |
| Middle, upper | 1 | 0 |

Both extensions reproduce all eight matched first-rung transfer banks (two stations, two sources and both directions, 1,048,576 starts per bank). Their pulse operators agree on a 60-dimensional invariant subspace spanned by the 56 idle words and four first-rung words. The two generators coincide throughout this subspace. Repeating the pulse or adding a passive quantum reference there cannot distinguish them. The other twelve words form six two-level blocks with different couplings.

Preparing H with a clear middle rung and a marked upper rung distinguishes the laws with total variation one. Reversing the placement and the corresponding receiver rungs gives the same discrimination. Either address order works. The archived detuned upper-clear switch connects a different pair of levels with a different drive. It supplies no observation selecting between the two extensions on this input. The supplied generators explicitly encode a four-stock interaction. Which interaction observers can execute without the supplied drive requires an independent test.

The pulse matrices use the interaction picture of the common additive held energy. Its free evolution cancels from the comparison. Two incident density matrices prepared identically give identical full outgoing states on the two laws exactly when the common input $\rho$ commutes with $U_{\rm flat}^{\dagger}U_{\rm ladder}$. On an allowed pair with ladder weight $w$, the symmetric and antisymmetric rays acquire relative phases $\mp\pi(w-1)/2$. The zero-phase block has dimension 60. The two phases for $w=\sqrt2$ have dimension four apiece and the two for $w=2$ have dimension two apiece. Thus $60^2+2(4^2+2^2)=3{,}640$ independent Hermitian directions out of $72^2$ give equal output operators. A symmetric ray in the middle–upper exchange gives the same outgoing density matrix under both laws. Combining it coherently with the antisymmetric ray can distinguish them perfectly at the same energy. A passive reference tensors the relative unitary with its identity.

Run the orbital exchange package with Python's module switch:

```sh
python -OB -m model.candidate_laws.mamenas_visser.openwave.row_08.orbital_exchange
```

The `--full` option emits every terminal placement, sector and rung probability, including both native signs and unchanged outputs. [Exchange generators and search](./__main__.py) · [Raw phase-count reader](clocks.py) · [Independent tensor and rejection tests](test_orbital_exchange.py)
