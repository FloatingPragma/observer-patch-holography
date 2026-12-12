# The joined prototype's twelve-current programme

Native exchange and a prepared two-bank program give twelve independent turns of the carried five-level code at a matched elapsed exposure. Each completed word preserves the carried code and its held reference and has determinant one. At the held setting $\theta=\pi/2$, all ten programme stocks return correctly with probability $1/256$ for every input. Every first refusal counts. This provides a heralded realization of the Standard Model global form on the declared control. [Exact replay](program_turn.py) · [Complete record laws](program_turn_records.json)

## Two banks at one elapsed exposure

Supply two independent orthonormal banks of five singly occupied programme stocks. The first basis contains a target ray $Q$, and the second contains a target ray $P$. Compare a programme stock to its prepared ray after each exchange, then retain the complete return or refusal record. Transfer stops at the first refusal, with its part of the tape retained. The clock comparison uses the same total exposure in every armed and idle word.

The blank joined contact on two load-one stocks is $(I-S)/2$. If the active code meets a programme vector $u$, the Kraus operator for returning the programme unchanged after a signed exposure $s$ is

$$
K_u(s)=e^{-is/2}\big[\cos(s/2)I+i\sin(s/2)|u\rangle\langle u|\big].
$$

Each other programme outcome $v\perp u$ gives $ie^{-is/2}\sin(s/2)|u\rangle\langle v|$. Their effects and the matched return sum to the identity. The active code on a refused leaf can be replaced by the programme stock, so its reference test has to keep those leaves once the input is enrolled.

Choose a positive $\theta<\pi$ and let $c=\cos(\theta/2)$. Apply $+\theta$ throughout the first bank except at $Q$, where the sign is minus. Apply $-\theta$ throughout the second bank except at $P$, where the sign is plus. Implement each negative turn by the positive wait $2\pi-\theta$, since the native swap and the integer contrast term have period $2\pi$ at coupling 8. Five waits of each kind give exposure $10\pi$. Idle uses the same two banks with one all positive and the other all negative. Each code component meets a matched ray once per bank. Multiplying the two returned-stock branches gives

$$
K_{\mathrm{yes}}=c^8 e^{i\theta P}e^{-i\theta Q}.
$$

Here $P,Q$ also denote the corresponding rank-one projectors. The branch weight $c^{16}$ is independent of the active state, including entanglement with its dual. The two exponentials have inverse determinants, so the successful code action has determinant one at every setting. At $\theta=\pi/2$ a held colour/weak superposition with $P$ on colour and $Q$ on weak gives the opposite ordered phase with certainty on the successful branch and raw weight $1/256$. The replay checks the complete first-refusal distribution and each two-stock instrument's effects. The unrecorded-branch channel can disturb the stock and does not give an unconditional reversible turn.

The companion running-clock construction adds an identical neutral hand to each stock. Its continuous hand term commutes with full exchange and the code effects. Synchronized hands thus factor from the programme comparison and give the same clock phase $(5+\sqrt5)\pi/2$ in the $10\pi$ words. The matched-phase requirement has a measurable control. Orthogonal hands lower the stock-order fringe. Both the programme ray preparations and the clock attachment are declared. [Running clock and stock-order control](RUNNING_CLOCK.md)

## Twelve booked directions and Lie closure

For each of the twelve oriented ports, prepare a circular colour stock about the unit slow Gram vector $n_p$ and a weak stock along the unit Galois vector $w_p$. These are the $P_p,Q_p$ of the two banks. The booked tangent on the returned code is $i(P_p-Q_p)$. A complete held-reference analyzer separates traceless changes on the five-level stock. To first order the raw first-refusal weights vanish, and the return records give the same tangent times the limiting success weight one.

The Hilbert–Schmidt Gram entry for the two Hermitian tangents is $(1+n_p\cdot n_q)^2/4+(1+w_p\cdot w_q)/2$. The two factors are the overlaps of the circular spin-one and weak two-level program rays. Their mutual blocks are orthogonal. The exact Gram has rank 12. Removing the mean $I_3/3\oplus(-I_2/2)$ gives rank 11. The tangents therefore exhaust the trace-balanced block algebra $\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak{u}(1)$ and it is closed under brackets.

This service uses the joined seam operation, two declared oriented material banks and their return instrument. The port-to-bank map is part of the prototype's architecture. On the declared successful-return menu, every word stays in the trace-balanced block group. Together with the Gram rank, this gives the exact upper and lower bounds of twelve on that menu. An expanded menu that admits a coherent colour/weak programme ray has a detectable off-block tangent. The neutral witness measures what is accessible with frame-neutral inputs. [Neutral native witness](NATIVE_WITNESS.md)

## Does the global group survive the record test?

The successful words are in $S(U(3)\times U(2))$. The twelve tangent directions give a neighborhood of the identity by taking one small adjustable turn of each type in sequence. Allow signed turns by exchanging the roles of $P,Q$. The connected group generated by these exact successful operations is the full $S(U(3)\times U(2))$. The lift

$$
(C,W,z)\longmapsto \operatorname{diag}(z^2 C,z^{-3} W)
$$

has kernel $\mathbb Z_6$ in $SU(3)\times SU(2)\times U(1)$. A fixed occupied input with a held dual reads the matrix only up to scalar. To distinguish the global lift, prepare a coherent split of one load between an active chamber and a held chamber, with the same code and held dual on both histories. Both histories keep the same total load and charge. In each word the active chamber applies the gated operation. The held chamber applies the ten-contact identity programme, with the same exposure and filters. All successful amplitudes balance because exactly one chamber is occupied. One word gives amplitude $c^8$ for the occupied chamber and $c^{10}$ for its vacuum partner. Without the held chamber's compensation these records reveal different return rates for occupied versus vacant histories.

Four diagonal programme words at $\theta=2\pi/5$ turn the first four code levels by $+\theta$ and the fifth by $-4\theta$. The active matrix is the same primitive fifth-root scalar on every level. The fixed occupied reference gives return one. The balanced split gives return $(3+\sqrt5)/8$ and the complementary output with the rest of the successful weight. The signed read distinguishes the two phase orientations. For this held setting, with $x=\cos^2(\pi/5)$, the raw completion weight is $x^{72}$ and every first refusal is included in the replay. The full fixed-load comparison distinguishes matrices up to scalar, and the split distinguishes the five remaining scalar lifts. This reads the usual $\mathbb Z_6$ Standard Model group action on the tested programme. [Global kernel and finite Cayley control](GLOBAL_GROUP.md)

This is the prototype's implemented twelve-current service, with declared oriented stocks, matched clocks and heralded returns. The remaining completeness obligation concerns the wider joined history interface. Verify which histories it admits when current bookings compose with flight, repair and custody, prove that their reversible port responses stay within this algebra on the claimed quotient, and exhibit the accepted overlap paths carrying the same port action. The earlier matched-clock Cayley control has a determinant defect at finite settings. The balanced programme words enforce determinant one by their two opposite rank-one phases.

Run from the RER root and compare the output with [program_turn_records.json](program_turn_records.json).

    python3 -B -m model.experiments.joined_seam.program_turn
