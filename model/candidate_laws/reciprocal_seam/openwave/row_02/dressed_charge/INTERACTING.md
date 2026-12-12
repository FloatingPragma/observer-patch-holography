# Can a stationary interacting arm set the band reference?

**The lowest four-lower preparation accepts another negative unit for 0.03903327 at unit gain.** A switch at its donor puts 65.08% of successful transfers on that line. A coherent insertion with the central band profile puts 3.54% there. The lowest energy over all parked settings occurs with three mobile lowers. From there the first addition costs 0.02345863.

The [calculation](interacting_arm.py) excludes a specific identification of $1/24$. Start in the lowest line of any one of the 32 parked settings below. Switch one branch and compare to any line of the resulting setting, even one the chosen probe cannot excite. At both tested exchange gains **every signed transition differs from both $+1/24$ and $-1/24$ by more than 0.00053**. This tests the work of moving one lower between the path and its existing suppliers, including all their electric changes. The single-lower band splitting, a different reservoir, a different reference offset and a freely dressed carrier are separate questions.

[Registered path and contact records](alternating_source.py) · [Independent full-word replay](test_interacting_arm.py) · [Independent-band control](FILLING.md)

## Which preparation can set the zero?

Use the terminated path $10,11,9,262,263,261,269,266,313$ on the Level 4 replica of `20261203-electric-seams-v1`, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The original 10–11 strict write recorded $L,U$. On replicas retain the other allowed assignment $U,L$, probability $1/2$ over the two collars. The branches, tree aperture, clocks, timing controls and all probabilities below describe the supplied apparatus. Count comparisons on 10's continuing clock with the [simultaneous release](RELEASE.md) calibration $1/3$ per comparison.

Number path sites from zero. Each even site has an adjacent parked lower at 57, 14, 260, 271 or 315 respectively. Select a subset $s$ of these five **indices** $0,2,4,6,8$. Transfer each selected lower to the path by exchanging it with the upper at the attached site. The path has $n=1+|s|$ lowers. The total stays six, the load on every site stays one and each exchange writes the reciprocal current. All branches stay parked during the dwell. Every internal path swap remains active.

The signed prefix support before subtracting path lowers is
$$
B_j=(-2,2,1,2,1,2,1,5)_j+3\#\{i\in s:i\le j\}.
$$
With $k_j$ lowers through site $j$, the forward reading is $F_j=B_j-3k_j$. The generator is $\sum_j J(I-S_j)/2$ on the eight path contacts plus $\sum_e F_e^2/36$ on **every** tree link, including the branches. Their downward readings are minus the total charge downstream. A switch on this tree changes the cost of the first supplier link by $-1/12$ on either end or $+1/12$ in the interior for an addition. Keep that work in the comparison. The half-gain control changes every exchange equally and preserves the electric law, symmetries and available routes.

| $n$ | Minimizing $s$ up to reflection | Lowest energy at $J=1$ | Lowest energy at $J=1/2$ |
|---:|:---|---:|---:|
| 1 | empty | 3.22858675 | 3.20857233 |
| 2 | 0 | 3.14940885 | 3.11379269 |
| 3 | 0,8 | 3.13299412 | 3.05998126 |
| 4 | 0,4,8 | 3.15645275 | 3.09147611 |
| 5 | 0,2,4,8 | 3.19548603 | 3.13159266 |
| 6 | 0,2,4,6,8 | 3.20476508 | 3.15456536 |

These energies use the stated generator. Differences are accessible by coherent switches. Reflection of the paths and support costs explains the ties. Stability here means the minimum across these particular shutter settings, with no assertion of spontaneous relaxation. For the minima $E_n$ the second difference $E_{n+1}+E_{n-1}-2E_n$ cancels any additive constant and linear term in $n$. At $n=3,4,5$ it gives $0.03987336,0.01557464,-0.02975422$ at unit gain and $0.08530628,0.00862170,-0.01714385$ at half gain. In particular no linear shift in mobile charge can make five the lowest among four, five and six. This curvature includes support rearrangements.

## Which insertion reaches the lowest line?

On the distinct starting settings $s=\{0,8\}$ and $\{0,4,8\}$ use suppliers $i=4$ and $2$ respectively. The local switch exchanges the supplier with site $i$. Check that the supplier returns an upper. The path then gained one negative unit. Let $A_j$ be the corresponding accepted map targeting site $j$ instead. Implement the endpoint transposition along the unique route, retracing every edge except the final one. The intermediate stocks return and all fields follow the cuts. Dwell is suspended during these phase-matched swaps.

For the orbital test take the alternating even-site profile of the open central mode. At unit gain the terminated one-lower operator has equal diagonal on the even sites. The opposite neighbour amplitudes cancel on each odd site. At half gain retain the same profile as a control. Prepare a uniform route register over the five even sites, apply sign $(-1)^{j/2}$ and reproject onto the uniform register. Thus $A=\sum_{j\ {\rm even}}(-1)^{j/2}A_j/5$. The parity variant also applies the phase $(-1)^{\#\text{ lowers before }j}$ on the input word. This is a separate supplied instrument. It presupposes no exchange statistics. Count both register and supplier failures.

For input ground vector $g$ and output ground vector $h$ the accepted fraction is $p=\|Ag\|^2$. The conditional fraction on the new lowest line is $Z=|\langle h,Ag\rangle|^2/p$. Each table entry gives $p$ followed by $Z$.

| Switch | $J$ | Lowest work | Local | Orbital | With parity |
|---|---:|---:|---:|---:|---:|
| $3\to4$ | 1 | 0.02345863 | 0.87889, 0.22657 | 0.08809, 0.01943 | 0.13505, 0 |
| $4\to5$ | 1 | 0.03903327 | 0.61490, 0.65078 | 0.05608, 0.03540 | 0.15460, 0.40375 |
| $3\to4$ | 1/2 | 0.03149485 | 0.89401, 0.17731 | 0.09407, 0.00735 | 0.12731, 0 |
| $4\to5$ | 1/2 | 0.04011655 | 0.62686, 0.64563 | 0.05856, 0.01575 | 0.13872, 0.33874 |

**Why zero?** In each fixed setting nearest exchanges connect every word. The lowest mode is unique and strictly positive by irreducibility of a sufficiently large scalar minus the generator. Both settings of the first switch are reflection symmetric, so their lowest vectors are even. Reflection preserves the route signs. For an accepted route it interchanges the counts before and after the target, whose sum is three. The parity phase changes sign. Its even-to-even matrix element vanishes.

## Reading the work

Select the initial stationary line from the sharp word. Use eight uniform duration registers of length 4096 with the parked-phase correction of the [stationary reader](MEDIUM.md). Tune to the certified initial energy. The sharp weight is above 0.00179 in every case. The gap exceeds 0.04 and all energies lie in $[0,16]$. Each unwanted amplitude is attenuated by a factor at most $1/27$ per register from the geometric sum below. The desired factor exceeds 0.99999 over eight registers since its tuning error is below $10^{-10}$. Thus preparation succeeds with probability above 0.0017 per retained sharp start and has conditional trace distance below $10^{-9}$ from the starting line.

Use a uniform register of $D=2^{21}$ delays. On delay $d$ dwell in the initial setting for $D-1-d$ comparisons, switch, then dwell for $d$. End all branches together and correct by the phase $d\omega/3$. Accept a successful insertion and a uniform register return. A final line of work $\Delta$ contributes its raw weight times
$$
\left|\frac{\sin(D(\Delta-\omega)/6)}{D\sin((\Delta-\omega)/6)}\right|^2.
$$
This operation needs no absolute energy zero. On the local $4\to5$ switch the work in the table gives return above 0.39 for either gain. At $\omega=\pm1/24$ the denominator uses $|\sin((\Delta-\omega)/6)|\ge\sin(0.00053/6)$ throughout the spectral range. Return is below 0.00003 even including preparation error. An allowance of 0.008 suffices simultaneously at 99% confidence for these six binary comparisons using 65,536 independent prepared inputs each. A reproducible excess beyond it would challenge the apparatus forecast.

## How every final line is bounded

The [integer checks](interacting_arm.py) cover 32 initial settings times five switches times two gains. At unit gain the closest positive work to $1/24$ occurs at the $4\to5$ ground switch within numerical resolution. At half gain an excited line in the removal $\{0,2\}\to\{0\}$ lies closer, about 0.00056 away.

For each real symmetric $H$, the integer matrix $36H$ has dimension at most 126 and row norm at most $36\cdot16$. Round a proposed eigenbasis $Q$ to denominator $2^{28}$ and the diagonal values $L$ to $10^7$. The replay bounds $\|Q^TQ-I\|_2\le2.5\cdot10^{-7}$ and $\|HQ-QL\|_2\le10^{-6}$ by maximum absolute row and column sums. For the orthogonal polar factor $V$, the singular values give $\|Q-V\|_2\le2.5\cdot10^{-7}$. Since $\|H\|,\|L\|\le16$, $\|H-VLV^T\|_2<10^{-5}$. The variational bound therefore encloses the **ordered** spectrum including all excited lines. The checked first separation is at least 0.041 before rounding allowances.

For the ground vector round the absolute entries to denominator $2^{50}$ and the value to $10^{12}$. Its norm exceeds $1/2$ and every residual component is at most $10^{-12}$. The normalized residual is below $2.4\cdot10^{-11}$. The first separation identifies the unique nearby line, giving energy error below $10^{-10}$ and vector error below $2\cdot10^{-9}$ by projecting off that line. All displayed insertion maps are contractions with trial $p>0.05$. Normalizing the image costs at most twice the vector error divided by $\sqrt{0.05}$, so both $p$ and $Z$ are within $10^{-7}$ before display rounding.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.interacting_arm
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_interacting_arm.py
```
