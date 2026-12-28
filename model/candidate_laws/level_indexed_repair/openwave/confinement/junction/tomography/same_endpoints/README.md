# Can four pairs cancel the energies of their endpoints?

On the same surveyed Level 0 opening, observer 32 can pay each working neighbour, 21 and 25, in one contact. Observer 5 reaches those same neighbours in four and two contacts. Taking the difference at 32 and subtracting the difference at 5 cancels a reproducible source cost and a reproducible sink cost, even when all four stations have different costs. The resulting comparison can distinguish two energy assignments that give the same price to **every simple closed circuit**. [Programme](PLAN.md) · [Closed-circuit comparison](../README.md)

## What the four observers can compare

At each of the six two-neighbour stations the apparatus funds four single-grant routes with those matched sources and sinks. A fifth route connects the first pair again by going the other way, costing seven transfers instead of one. Both directions, both intake priorities and a parked-grant comparison ran for every route. The 120 routed trials cost 384 travel payments. All 120 routed and 120 parked trials bought one further task and the local withdrawing and receiving books agreed within each matched comparison. The reader checks every intermediate station’s ordered entries. These are positive receipt counts on local clocks. A physical static energy measurement on the same pairs is open. [Native books](books.json.gz) · [Readings](readings.json)

## A ground-energy measurement can eliminate the endpoint costs

Suppose the energy of an identified static pair at source $i$ and sink $j$ has the form $E(i,j)=s_i+t_j+d(i,j)$, with $d$ the cheapest path price for positive, reciprocal, additive link energies. For a two-neighbour site $u$, call its neighbours $a,b$ and its two link costs $A,B$. The closed-circuit comparison determines their sum $S$ and all prices after contracting each two-link chain. It therefore determines $d(5,a)$, $d(5,b)$ and the cheapest $a$–$b$ bypass $L$ that avoids $u$. Every path between these three-valent sites which traverses another two-link chain uses both links.

Using the four independent pair energies, the observers form
$$
D=E(u,a)-E(u,b)-E(5,a)+E(5,b)+d(5,a)-d(5,b).
$$
The two source terms and both sink terms cancel exactly. To reach $a$ from $u$, either pay $A$ directly or pay $B+L$. The analogous choices for $b$ cost $B$ and $A+L$. Thus $D$ is $A-B$ clipped to $[-L,L]$. An interior $D$ gives $A=(S+D)/2$ and $B=(S-D)/2$. Positive links with $S\le L$ always give an interior value. With errors, require the intervals to certify the interior or this sum condition. Four energy errors of at most $\eta$ contribute at most $4\eta$ to $D$. Add the two core-distance uncertainties. Each inferred link then carries at most half the combined uncertainty in $D$ and $S$.

On the unit-price comparison all six sums are 2 and all bypasses cost 6. At 32, changing the two prices from $(1,1)$ to $(3/4,5/4)$ gives respective four-pair contrasts of $-2$ and $-5/2$. This alternative leaves all closed prices fixed. In a saturation control, $(17,3)$ and $(18,2)$ each give $S=20$, $D=6$ and the same four-pair contrast of 4. The larger link is too expensive to win the ground-path comparison. These numbers evaluate competing physical models on the measured contact graph. [Exact calculation and saturation check](read.py)

**An alternative in saturation.** Compare the one-contact and seven-contact preparations with exactly the same two endpoints. If the chosen path carries a persistent identifiable flux and its energy can be read before it relaxes, their price difference is $A-(B+L)$ for the selected bypass of price $L$. A selected longer path requires its own route price from the closed calibration. The two different receipt histories and their equal one-task withdrawals are observed. Protection of the excitation, its static energy, screening and the physical range still need independent measurements. [Two-stroke energy bounds](../../../STATIC_WORK.md)

From this directory run `python3 -IB read.py` to check the archive or `python3 -IB acquire.py` to repeat every funded exposure with the candidate's native dependencies.
