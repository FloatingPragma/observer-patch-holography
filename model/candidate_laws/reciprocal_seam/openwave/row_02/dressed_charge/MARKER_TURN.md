# Can a stationary charged line carry the turn signal?

**The lowest one-stock line of the [vacant receiver](STOCK_BALANCE.md) has only one direction.** Adding two neutral markers gives a different result. On the first excited line the observers recover the slow spin probabilities and the sign of exchanging two turns. They also read 0.3723 to 0.3746 neutral exchange units above the returning stock. A neutral upper driving the same contacts gives the same increment within resolution.

[Calculation and counters](marker_turn.py) · [Independent integer spectrum, two marker positions and all chart products](test_marker_turn.py)

## One measured change to the apparatus

Use A, H, B and the second receiver C from the [five disjoint bookings](../catalogue_balance/route.json) of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. C in [table order](STOCK_BALANCE.md#what-changes-between-the-two-alternatives) is 1360041108, 1553735748, 1553752665, 1610475690 or 1610482532. These are fresh replicas. Keep both collar outcomes and select the neutral upper at H. A delivers the lower to B's vacant gateway. B and A have no other stocks. Keep the electric write and park the bridge, the external contacts and the face dynamics during selection. Use the same neutral exchange calibration as the vacancy test. Every internal disagreement term on a cell with one stock contributes to the same constant $5g$. Both alternatives in the clock comparison have one such cell.

For ordinary internal exchanges the remaining one-stock generator is half the graph Laplacian. Zero odd probability on every bond makes neighbouring amplitudes equal. The graph is connected, so the ground line is uniform and simple at fixed charge. The detector cannot turn two orthogonal records within that line.

Supply two further upper stocks at C. Each moves by a cyclic permutation on a separate ring of ports, in orders $(0,1,5,11)$ and $(2,3,8,7,6)$. All these steps follow internal edges. Write $T$ for advancing both once. Since the lengths are coprime, the two positions agree on one of twenty readings. Start with both markers at their first port.

For a comparison with an extra control, let a B hop from $x$ to $y$ advance C by $s_{xy}$ steps and the reverse hop undo them. Other positions are fixed. Use the odd projector of this involution on every edge as the active contact. This requires a conditional operation between B and C. It is an added instrument on the replicas. The two markers have no independent dwell generator. No phase depending on the material charge is put into the hopping amplitude.

Orient the twenty triangles consistently using the registered twelve-port frame. Ask for the same marker advance after going round each triangle. The sum of advances must vanish modulo the counter period since each edge occurs in opposite directions. The calculation uses one step modulo twenty on each face. On a tree of adjacent triangles, start at the leaves. Set the shift on the edge to the parent so the oriented sum is one. The last face gets −19, also one modulo twenty. This uses the chosen marker period and contact rule. The unmodified control leaves C fixed on all hops.

## Which turns preserve these readings?

Let $p$ be a proper rotation from the [registered chart table](frame_turns.py). If B moves $x$ to $px$, C has to translate by some $c_p(x)$ for a hop followed by a turn to give the same reading as a turn followed by a hop. Thus

$$
c_p(y)-c_p(x)=s_{px,py}-s_{xy}\pmod{20}.
$$

The loop sums agree, so a traversal from one port determines every difference. Adding a common translation to a turn does not affect a comparison of the two orders. The test checks the complete products for all 120 signed labels. Labels for the same port map use the same representative. The measured distinction arises on composing the maps.

For the perpendicular half-turns 32 and 86, the final B ports agree in the two orders. The C positions differ by **ten** advances at every starting port. This result persists after changing the root of the tree and reversing all shifts. A single faulty edge breaks the turn equations. Comparing the two orders coherently measures the parity of $T^{10}$. That sign alone does not distinguish the slow and weak spin responses.

## Find the line without supplying a spin state

The full hopping matrix $M$ is an ordinary adjacency matrix on 240 configurations. Its vertices are the occupied port at B and the two marked ports at C. The exchange generator is $(5I-M)/2$. The [integer test](test_marker_turn.py) constructs this graph from the two separate rings. Its characteristic polynomial is

$$
\begin{aligned}
 &(x^2-25)(x^2-1)^5(x^2-5)^{34}\\
 &{}\times((x^2+5)^2-25x^2)^6((x^2+1)^2-9x^2)^{10}\\
 &{}\times(x^4-25x^2+125)^4(x^4-10x^2+5)^8(x^4-5x^2+5)^{12}.
\end{aligned}
$$

The largest root 5 is simple. The next one is $\sqrt{(25+\sqrt{125})/2}$ with multiplicity four. Its measured energy above the common contact cost should therefore be
$$
E_*=\frac{5-\sqrt{(25+\sqrt{125})/2}}{2}=0.3733729791\ldots
$$

For an independent calculation resolve $T$ into the twenty characters $\exp(2\pi i q/20)$. A sharp pair of positions contains them all with equal weights. No character is selected at launch. In a character the directed edge carries phase $\exp(2\pi i q s_{xy}/20)$. The two lowest directions for $q=1$ and their conjugates for $q=19$ exhaust this four-dimensional line.

One way to see the two directions is to assign normalized spinors to the twelve unit vectors of the slow port frame, for the purpose of calculating the projector. A spinor for direction $r$ has projector $(I+r\cdot\sigma)/2$. The squared overlap for neighbours is $(1+1/\sqrt5)/2$. The trace of the product of three consecutive projectors has argument $\pm\pi/10$ on an oriented triangular face. This follows by expanding the trace to get $(1+r\cdot s+s\cdot t+t\cdot r+i r\cdot(s\times t))/4$. Choose the sign matching the directed hopping. Edge phases with these loop sums differ only by port phases since the triangular faces generate the cycles. The five neighbouring directions around each vertex have transverse components summing to zero. Thus the two columns of the spinor overlaps are eigenvectors with adjacency eigenvalue $5\sqrt{(1+1/\sqrt5)/2}$. The conjugate character supplies the other two columns. The spinors describe the measured subspace. The 240-position calculation uses no spin input.

The observers keep the odd marker result and compare one exchange exposure with holding, retaining the plus result 256 times. Apply the same comparison to the even control. In a line of energy $E$ the amplitude factor is $[(1+\exp(-iE))/2]^{256}$, with the common $5g$ phase compensated or $g=0$. No estimated energy enters the filter. With the odd flag the first retained line has initial weight $4/240=1/60$. Its survival contribution is $\cos^{512}(E_*/2)/60$. The full calculation keeps all residual lines. The independent test evolves the untransformed graph and compares the selected norm and the final fringe directly.

## Can an ordinary excited line imitate the bearing?

Before any turn, B scores $+1$ at the receiving port and its five neighbours, $-1$ elsewhere. For [the lower heralded by 1553752688](../catalogue_balance/TERMINAL.md), B is 1553752667 and the positive ports are 0, 2, 6, 7, 10 and 11. The slow orientation law for a launch at $x$ gives $(1+r_x\cdot r_j)/12$ at $j$, hence mean sign $d=(1+\sqrt5)/6$. **On ordinary contacts this sign requires an energy standard deviation of at least $1/6$ exchange unit.**

Write $A_0$ for the twelve-port adjacency and $P$ for the permutation of antipodes. The [integer check](test_marker_turn.py) gives $10P=A_0^3-4A_0^2-5A_0+10I$ and characteristic polynomial $(x-5)(x+1)^5(x^2-5)^3$ for $A_0$. With the common offset removed, $(5I-A_0)/2$ has energies $0,3$ at even parity and $(5\pm\sqrt5)/2$ at odd parity. The two sets are separated by $\Delta=(\sqrt5-1)/2$.

The sign operator $D$ reverses parity. For parity probabilities $p_+,p_-$, Cauchy applied to the two parts of a purification gives $|d|\le 2\sqrt{p_+p_-}$. Half the mean squared energy difference of two independent copies is the energy variance. Keeping just opposite parities gives
$$
\sigma_E^2\ge p_+p_-\Delta^2\ge d^2\Delta^2/4 .
$$
This covers mixtures and untouched references. Every stationary line, including each degenerate line, gives zero imbalance. The bound is sharp for the single sign. Choose a unit vector $v$ in the three-dimensional $-\sqrt5$ adjacency space orthogonal to $D\mathbf1$. Then $Dv$ is even and orthogonal to the constant, hence has energy 3. Real normalized combinations of $v,Dv$ attain equality for every $d$. This construction makes no claim to fit the full port distribution.

On separate selected copies B compares one exchange exposure against holding, retaining every port and marker. Four pointer settings give the two quadratures of $z=\langle e^{-iK}\rangle$ by opposite probability differences. Both contact graphs have degree five, so the spectral width of $K$ is at most five. Averaging $1-\cos(E-E')$ over the two independent energy readings and using the decrease of $\sin u/u$ up to $u=2.5$ gives
$$
\sigma_E\le 2.5\sqrt{1-|z|^2}/\sin(2.5).
$$
Use the [counting radius below](#count-the-opposite-port-and-weigh-the-same-preparation) with seed 79044661258005. Subtract twice that radius from the measured absolute imbalance and $2\sqrt2$ times the radius from the measured modulus, flooring both at zero. At all five gateways the coupled odd counts require $\sigma_E>0.16665$ under ordinary exchange, while the actual dwell gives $\sigma_E<0.045$. Ordinary and coupled even counts admit zero imbalance. The changed contact therefore distinguishes the mechanisms on this detector. The bound concerns a single lower in the vacant chamber with parked external contacts. It does not exclude other spin readers.

## Count the opposite port and weigh the same preparation

For each receiving port choose the first registered 72° vertex turn that moves it. Read the port opposite the starting one after one turn or two. The projected sharp input in either selected character has a port probability proportional to the squared spinor overlap. The original and opposite ports have probabilities $1/6$ and zero. Turning once or twice gives opposite probabilities $(1\mp1/\sqrt5)/12$. The ratio is $(3+\sqrt5)/2$. The [test](test_marker_turn.py) also checks the alternative characters 7 and 13 against the independent weak frame. They reverse the ordering.

On separate copies compare waiting at B with returning to A for the same exposure. For the latter alternative swap across the bridge, require that A now has the lower, and project that lower onto the uniform line of A. Keep C coherent. If $v$ is the selected normalized input and $v_i$ its marker vector at the gateway $i$, the return selection has probability $\|v_i\|^2/12$. Attenuate the path staying at B to this probability and retain one common success flag. Undo the bridge swap on the returning path after the wait. Read the two alternatives against each other at the [four quadrature settings](STOCK_BALANCE.md#read-the-relative-phase). With $K=(5I-M)/2$ the complex overlap is
$$
e^{-it/4}\frac{\langle v_i,(\exp(-itK)v)_i\rangle}{\sqrt{12}\,\|v_i\|}.
$$
The phase includes the measured A to B field price. The return arm removes the write and restores it after the wait. The zero-wait visibility is $\|v_i\|/\sqrt{12}$. Use $t=1$ and subtract the field term. For two disjoint deliveries a single coherent choice returns both or neither. Multiply the overlaps, measure fresh counts and subtract $1/2$. Frequencies use the principal branch containing the selected line and its double. A common rest price cancels because the same stock spends the same exposure in each alternative.

| Contact and selection | Minus in order test | Opposite ratio | Corrected energy in exchange units |
|---|---:|---:|---:|
| Ordinary exchange, odd marker | 0 | 0.9994–1.0006 | −0.0016 to 0.0016 |
| Coupled, even marker | 0 | 0.9994–1.0006 | −0.0016 to 0.0016 |
| Coupled, odd marker | 1 | 2.616–2.620 | 0.3723–0.3746 |
| Two disjoint odd selections | | | 0.7382–0.7559 |
| Upper instead of lower, same odd selection | | | 0.3722–0.3745 |

The upper control uses the other strict outcome with the lower held at H. It makes no A to B field write. The controller responds to occupancy for either weak label.

Use seeds 79044661258003 and 79044661258004. Of $2^{32}$ simulated initial trials per setting the five coupled odd selections retain between 4,487 and 4,603 after the partner and all filters. The subsequent simulated measurements use **separate conditional banks** of $2^{34}$ retained copies per setting. They would require many more preparations. The clock reports rejected returns. The binary radius $\sqrt{\log(2048/0.01)/(2\cdot2^{34})}+10^{-8}$ covers up to 1,024 probabilities at simultaneous 99% confidence with a numerical allowance. Use endpoint division for the ratio and the [angular error rule](STOCK_BALANCE.md#checks-on-the-spectra-and-comparisons) for the energies. Order entries give the ideal probabilities. All counted order flags agree.

For reproducible conditional banks, round only the probability passed to the rejected-return sampler to ten decimal places in units of the ordinary return probability, $144^{-m}$ for $m$ deliveries. Last-bit changes in an eigensolver can otherwise change how many random numbers the sampler consumes before the next pair. This introduces at most $5\times10^{-11}/144^m$ absolute error there. The reported return probability, interference settings, energy decoder and acceptance intervals are unchanged.

**What has been established?** A spatial permutation of the measured ports and the correction required by the marker readings preserve the same stationary charged line. No pulse was chosen to implement a two-dimensional spin matrix. The result requires the added joint contact, the selected marker parity and the declared relation of ports to bearings. Ordinary exchange fails both the spin and the price comparison. The neutral control passes the price comparison. The experiment leaves open physical rotations calibrated by distant observers, fermionic exchange of two independently prepared carriers, the lepton family and a rest energy independent of the apparatus.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.marker_turn
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_marker_turn.py
~~~
