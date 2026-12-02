# Contrast memory with a transported matter register

Two observers can swap an original five-level stock entangled with a reference and compare a contrast record using a seven-level port and an eleven-level collar. The contact keeps all three Interval Echo load values. A supplied one-end central phase reverses the ordered return. On one free cell at coupling 8, a freshly prepared adjacent pair gives a pair record at its first reading with probability at least $65/81$. These are exact results on the declared prototype. [Replay](replay.py) · [Exact records](records.json)

## Port and collar

Use the five-level code $F=\mathbf{3}_{2}\oplus\mathbf{2}_{-3}$. Under colour $C$, weak rotation $U$ and central phase $z$, it acts as $\operatorname{diag}(z^2 C,z^{-3}U)$. The weak action is the Pauli doublet with Casimir $3/4$. The kernel consists of the six choices $z^6=1$, $C=z^{-2}I_3$, $U=z^3 I_2$. These actions are declared inputs. The collar is a gauge singlet. [Matter theorem premises](../../../code/defect_particle_classes/PROOF.md)

A gauge-invariant load within $F$ is a scalar on each irreducible summand and has at most two eigenvalues. A singlet vacuum and neutral singlet double would give three load values, but the neutral $0,2$ input could not write to two singly occupied ports with a singlet collar. The two output stocks have total central charge $4$, $-1$ or $-6$. The charged-double arm instead uses

$$
V_0=\mathbf{1}_0,\qquad V_1=\mathbf{3}_2\oplus\mathbf{2}_{-3},\qquad V_2=\mathbf{1}_{-6}.
$$

The double load carries the weak determinant character. Its matching two-port stock is $\omega=(|\uparrow,\downarrow\rangle-|\downarrow,\uparrow\rangle)/\sqrt{2}$, invariant under the common weak action and carrying charge $-6$. The same order-six kernel acts trivially on the added stocks.

## Write and transfer

Start with the original Interval Echo coin, signed contrast $d=a-b$ and balanced output load pair $y_c$. For equal input loads, keep the ordered payloads. For unequal loads with one code stock, move that stock to the balanced slot with load one. For $0,2$ and $2,0$, write the same weak determinant $\omega$ on the two load-one slots and preserve the input orientation in $d$. Each coin has amplitude $1/\sqrt{2}$. The signed contrast and balanced loads identify the input load pair. The checked write $W$ has disjoint supports on all 49 ordered basis columns. The written reversal $R'$ reverses $d$ and swaps the ordered stocks on the $d=0$ block. [Original write and native event](../../candidate_laws/contrast_memory_spherical_v1/law.py)

An independent-load control gives each port fifteen levels. It attaches the same five-level payload to every value of a separate ternary load. Its write is the original load and collar write tensored with the identity on the two payloads. Its written reversal is the original contrast reversal tensored with a payload swap at every $d$. Both writes commute with common gauge action. The replay checks isometry, total charge and reversal on the compact arm and checks all 225 blank columns on the independent-load arm.

Let $S$ swap the full endpoint stocks and $D$ multiply a written word by its signed contrast. Both arms obey $R'W=WS$ and $D^2W=W(n_a-n_b)^2$. The self-inverse echo with blocks $0,W^*,W,I-WW^*$ conjugates the written generator $(I-R')/2+\kappa D^2$ to a generator that preserves blank collars. On the blank subspace the result is

$$
H=\tfrac12(I-S)+\kappa(n_a-n_b)^2.
$$

The terms commute. At exposure $\pi$, the projector term gives $S$. At $\kappa=8$ the contrast phase is one for every input load pair. Prepare a maximally entangled code and conjugate reference, put the code at the launch end and a vacancy at the receiver, then read load at both ends. At reunion, compare the arriving stock and reference against the matched entangled-state projector and retain its complement. Full swap gives acceptance 1. An independent replacement gives the same load arrival record and acceptance $1/25$, for any replacement state on the code.

To read the input contrast, apply the write, copy $d$ into the shared record and undo the echo. Projection onto $d$ preserves both coins in the image of $W$. Unwriting returns the collar to blank and realizes the input-contrast projector with its payload and reference. A separate commit of the balanced load read gives the specified $y_c$ records. Confluence across overlapping seams is a separate premise.

## What the central phase changes in the shared records

Enroll one colour payload and one weak payload at load one in the ordered configuration $u$, with $v=Su$. Their total central charge is $-1$ in both configurations. A $\pi/2$ contact creates $(u+iv)/\sqrt{2}$ up to common phase. A supplied turn $e^{i\phi Q_a}$ on the first endpoint imposes relative phase $-5\phi$. An inverse contact followed by the two ordered endpoint reads gives return probability $(1+\cos 5\phi)/2$.

| Intervention at $\phi=\pi/5$ | Ordered return | Ordered swap |
| --- | ---: | ---: |
| Idle | 1 | 0 |
| Common turn on both ends | 1 | 0 |
| One-end turn | 0 | 1 |
| One-end turn after comparing the load contrast to a third vacant port | 0 | 1 |
| One-end turn after a copy of the endpoint sectors | 1/2 | 1/2 |

In the load-contrast arm the same signed result holds on both coherent histories. The observers' opposite orientations give $+1$ and $-1$, which translate to one shared oriented reading. A copy of the endpoint sectors instead tags the coherent histories. It retains both intermediate orderings and both terminal orderings, each joint outcome with weight $1/4$. An independent cohort ends in a supplied full-SWAP parity read. The even probability is $(1+\sin 5\phi)/2$. The $+\pi/10$ and $-\pi/10$ settings give opposite definite outcomes. Idle, common-turn and sector-copy arms are fair. These records establish sensitivity to an addressed relative phase on the specified apparatus. [Count-conditioned Mamenas–Visser comparison](../../candidate_laws/mamenas_visser/openwave/stock_transport/count_phase/README.md)

## One-cell binding for mobile payloads

On the 30-seam cell, enroll two distinct load-one ports on one seam with blank collars. Give each vacant port the same fixed vacuum stock. Under the sum of the free seam generators, stocks move with their loads. Empty-empty exchange acts trivially and the two occupied payloads may be arbitrary or reference-entangled. At the first occupancy reading report the shared occupied seam or quiet.

Let $P$ denote adjacent occupations and $Q=I-P$ separated occupations in this binary sector. The squared-contrast sums are 8 on $P$ and 10 on $Q$. Within $P$, the kinetic diagonal block contributes at most $4+1$. Four counts the eight occupied-vacant seams with weight $1/2$ and one bounds the occupied-occupied exchange projector. At most four off-diagonal moves stay in $P$, contributing norm at most 2. At most four moves leave any $P$ position for $Q$, and at most four enter any $Q$ position from $P$. Each hop has block norm $1/2$. The row and column Schur bounds give $\lVert QHP\rVert\le 2$. Positivity of the kinetic operator gives $PHP\le(8\kappa+7)P$ and $QHQ\ge 10\kappa Q$.

At $\kappa=8$ the gap is 9. The finite persistence theorem gives quiet probability at most $4\cdot2^2/9^2=16/81$ at every first read, including beside the untouched reference. This inference uses the free generator and its first occupancy instrument. The replay checks the move counts on the canonical cell. [Finite persistence theorem](../../candidate_laws/contrast_memory_spherical_v1/PROOF.md#3-persistence-at-every-value-of-the-evolution-parameter)

## Rank-three channel from the occupation records

Enroll one load-one stock in an otherwise vacant cell. On each seam compare the original address with the two addresses recorded after a fair write. On an occupied-vacant seam each address has probability $1/2$. On every other seam the occupied address stays fixed. These thirty recorded transition maps give the summed mean $-L/2$, where $L$ is the cell Laplacian. The blank all-open generator, compared through the same occupation effects, acts as $(L/2+40I)\otimes I_5$ on location times carried code. This also holds with an untouched reference to the code. Matching the location effects gives the rank-three spatial channel on the transported source. The full eigenspace counts the five carried code levels separately.

The replay obtains the slow eigenvalue $5-\sqrt5$ of $L$ and the exact rank-three projector $P_3=(I-J+(A-AJ)/\sqrt5)/4$, with adjacency $A$ and antipodal permutation $J$. All its entries are nonzero. For any bare addressed fibre generator with block $A_p$ at port $p$, its commutator with $P_3\otimes I_5$ has $(p,q)$ block $(P_3)_{pq}(A_p-A_q)$. Such a generator preserves the slow channel exactly only when all $A_p$ agree. A phase flip at one address sends $3/4$ of the normalized bright mode at that address outside the band. A control that routes the same turn to each of the twelve addresses and restores each route, without reading intermediate locations, gives a common code turn and zero leakage. The turn itself is supplied. This checks its coexistence with the channel on one-cell records.

## Consensus on two overlapping seams

On the wedge with seams $(0,1)$ and $(0,10)$, prepare a double at port 0 and park free flight. Commit only on a blank seam with absolute contrast two. Each accepted write lowers the sum of squared loads by two and keeps the signed collar and the pair address. If both strict requests are legal, serving $(0,1)$ first gives loads $(1,1,0)$ in port order $(0,1,10)$. Serving $(0,10)$ first gives $(1,0,1)$. Each result is terminal under strict writes and has probability one in its own arm. The two terminal record laws have total variation distance one. The payload on the committed pair is the weak determinant in both arms.

A fixed conflict-priority guard gives a separate repair construction on sharp load and collar records. Query absolute contrast with write and unwrite before a commit. Admit a ready seam only when no higher-priority ready seam shares a port. A write cannot create a fresh ready seam because its endpoints become one. Simultaneously admissible writes have disjoint supports, remain admissible after one another, and give the same addressed record in either order. This proves the local diamonds and, with strict descent, a unique terminal addressed record per sharp input and fixed priority. The replay checks all 27 sharp wedge words under both priorities and both request orders. The chronological tapes retain their deferred and quiet outcomes. The proof assumes parked free flight, signed commits, a fixed order and sharp readiness records. Coherent readiness and independently timed flight and repair need their own relation. [Interval Echo priority comparison and scope](../../candidate_laws/interval_echo/CONSENSUS.md)

## Complete response on the addressed menu

On the same one-load source, each independently timed addressed dwell and sharp occupation effect intertwines with the Interval Echo location control. Its exact 143-direction projective response therefore applies to these records on the joined source. The complete twelve-current premise fails on this menu, even though the all-open spatial channel has rank three.

A common turn is invisible to the two-port phase reader at fixed acted-on charge. Merely listing common turns also leaves a completeness issue. If a reversible booking permits parking the stock at one chosen port on an unturned vacuum rail and returning it, an inverse common turn, park, common turn and return implements the inverse turn on that stock alone. In the colour/weak comparison the rail returns to vacuum on both branches, and the compiled word at $\pi/5$ gives ordered swap with probability one. Common turns always give ordered return. A candidate using common current controls must account for all such bookings and the complete record law.

The two-bank programme already gives twelve independent, closed, observer-visible responses at matched clock and custody records on its successful-return interface. For the wider joined law, the deciding upper bound uses all the actual admitted port histories. The overlap test must produce the proper rechartings through the same response. [Exact one-cell current control](../interval_echo_gauge/one_cell_addressed/README.md) · [Finite A1 and A2 response premises](../../../paper/tex_fragments/PREMISE_BASIS.tex)

Within one cell, compose two independently armable rounds of the same balanced programme with a reversible custody handoff. The returned port and held-reference reads separate the response on each side. On this menu the conditional response has dimension 24. Retaining both armings and those readings excludes a complete twelve-dimensional response for the same quotient. [Matched-clock custody control](CUSTODY_RESPONSE.md)

## Twelve directions in the common write-symmetry comparison

The seven-level write provides a smaller algebra to test as a candidate for that response. A product frame change preserving a full seam swap must satisfy $U_a\otimes U_b=U_b\otimes U_a$. Fix both vacuum phases and apply this equality to a vacuum at $a$ and any stock at $b$. It gives $U_a=U_b$, hence a common frame on the connected cell. This class concerns symmetries of the operation and can be compared with the larger history menu.

Allow that common frame a general $U(5)$ action on load one and an independent phase on load two. The $0,2$ write constrains the action on $\omega$ to reproduce the phase of the double. The reduced density of $\omega$ has a two-dimensional support, so a symmetry preserves that support and its three-dimensional complement. On the support, action on the antisymmetric line takes the determinant. This derives the common write symmetry $U(3)\times U(2)$ of dimension thirteen. The replay obtains dimension thirteen by solving the linear equations for a general Hermitian five-level generator and a double-load phase.

The scalar subgroup $e^{itN}$ has phase $e^{it}$ on load one and $e^{2it}$ on load two. It is invisible on a fixed-total-load comparison. For the opposite inclusion, prepare an enrolled load-one code maximally entangled with a conjugate reference and turn the code alone. Supply a terminal comparison resolving the joint output law with that held reference. Two common symmetries give the same output ray exactly when their code matrices differ by a scalar. This follows from the full Schmidt rank. The complete common write-symmetry response on this comparison therefore has dimension twelve and Lie algebra $\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak{u}(1)$. The relative central phase is visible to the reference. The fixed-load projective response and the global kernel of the five-level lift are separate measurements.

This fixes the common symmetry class for the comparison. The two-bank service implements the twelve port directions using these symmetries and declared material banks. The one-load addressed histories and reversible parking word test completeness when the service is composed with a wider set of allowed operations. Proper overlap rechartings need an accepted path through the same port action. [Two-bank service](PROGRAM_TURN.md)

## Clocked current, chart and repair controls

The material-clock comparison uses the phase between two spatial modes of the same cell and holds the carried code reference. The declared port-turn panel reconstructs the complete twelve-dimensional common response at that matched clock, including the central direction. The overlap control compares identical address charts with different binary lift records. The coherent repair control fixes the placement of flight relative to a guarded write. [Clock and current record panel](CURRENT_EPOCH.md) · [Proper rechart and centre records](RECHART.md) · [Coherent guarded repair](REPAIR_EPOCH.md)

## Running hand and finite group checks

A carried neutral hand calibrated from a Mamenas–Visser seam advances through a joined gateway with unit arrival and code-reference agreement. A matched written-collar triangle produces the relative central turn with frame-neutral witnesses. Common-frame covariance bounds that native menu to one internal direction. Oriented programme banks and native exchange give twelve directions and exact determinant-one turns on the returned-stock histories. A balanced held rail distinguishes the finite scalar lift and recovers the usual Standard Model global form in this programme. The original finite Cayley control exposes a thirteenth direction in that mixed-load comparison. [Running hand and custody](RUNNING_CLOCK.md) · [Native central turn](NATIVE_WITNESS.md) · [Heralded programme and trace balance](PROGRAM_TURN.md) · [Global kernel and Cayley test](GLOBAL_GROUP.md)

## Intercell consensus and premise coverage

Complete repair maps agree under reversed arrivals on the actual internal/gateway wedge, with a held phase, code, and running hand through a shared downstream protocol. At matched custody and clock, interchanging which flight crosses the commit changes the protected seam address. A revalidation control catches a gateway-ready flag made stale by the other write. [Intercell comparison and finite implication](SAME_SOURCE_EPOCH.md) · [Audit of the twelve finite witness rows](PREMISE_AUDIT.md)

From the RER root replay the exact branch weights and compare the output with [records.json](records.json).

    python3 -B -m model.experiments.joined_seam.replay
