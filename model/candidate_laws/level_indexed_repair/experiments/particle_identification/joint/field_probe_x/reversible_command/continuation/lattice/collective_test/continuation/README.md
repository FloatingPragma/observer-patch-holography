# Two receivers predict the change around every loop

**2a and 2b · Level-indexed repair v0.1.** Compare P’s and D’s histories together. On the [two bounded Level 202 placements](../README.md), P and D need only their cumulative numbers of receipts from F to predict the change of circulation around **any internal closed walk**. F can give them the same two numbers using its own record. The common prediction excludes a decaying positive transfer for a family of collective measurements on this preparation.

## The shared comparison

Use all 256 [archived releases](../../same_clock/peer/two_returns/orbit/source/README.md) with Y registered. At P and D count one turn for each triple of issues and the intake following it. The start of the next triple delimits that intake. At F count receipts from P. Compare P 662994, D 663006 and F 663005, then P 1728332, D 1727676 and F 1727667.

At each turn $q$ take the union of the two [ordered pasts](../README.md#what-the-observers-compare) of P and D, closing under earlier entries and the matching issue of every receipt. This is a retrospective comparison. It assumes no equal elapsed time. In every case from 40 to 79 neither past extends the other receiver’s local prefix. For $q=16$ through 79 the two cumulative counts $p_q,d_q$ at P and D agree with F’s issues to each before its $(q+1)$st P receipt. Thus D can check P’s forecast directly and through F.

## Why a single difference suffices

At each cut count the debits in each direction along a walk and subtract the reverse count. Compare a release with the free copy of its opening. The [reader](check.py) finds that the total number of issues from **each sender outside F and Y** agrees on all 8,960 paired cuts. Each sender issues through doors in a fixed cycle starting at zero. Equal totals therefore give equal counts through each door. This includes senders whose receipts differ.

Y has just one internal neighbour, F. A closed walk uses that edge equally often in each direction. At F the only other neighbours are P and D. Thus if the walk traverses P to F a net $m$ times it must traverse F to D a net $m$ times. The F issues to these two receivers in the pooled past have counts $p_q,d_q$, checked separately against their receipts. Consequently the change in circulation is

$$
\Delta C_q=m\,\Delta(d_q-p_q).
$$

For example at the first placement, opening 00, turn 40, the free counts are $(29,30)$. With four extra units at F they are $(31,31)$. The change around P → F → D → 663003 → 662996 → 662999 → P is $-1$. On every closed walk avoiding F it is zero. The [earlier difference on the adjacent loop](../README.md#does-the-change-reach-the-other-loop) used P’s past alone.

## Transfer from the early readings

Take the free pair at turns 16–19. Extend it by adding three to each count after every four turns. For two, four, six or eight extra units at F after its 22nd P receipt, read the extended pair one, two, three or four turns ahead respectively. For two extra units at Y read three ahead and subtract two from each count. The free and `home` copies use the extension unchanged.

The [branch balance](../../same_clock/peer/two_returns/COUNTS.md#phase-response) gives two units of advance per ordinary turn and six for the two units at Y, modulo eight. The correction to **counts** follows if the branch returns to matching door positions and holdings. Compared with three extra ordinary turns, the Y grant replaces six F inputs by two Y inputs. The differences $a,b$ in complete triples of issues at F and Y then satisfy $3a=-6+b$ and $3b=2+a$. Hence $a=-2$ and $b=0$. The direct checks of the forecast avoid assuming that the residue alone selects an outcome.

This retrospective calculation gets both counts right on **8,960 cuts** over those seven settings, including the free copy. The two totals of 8,960 use different sets of pairs. The comparison to free above omits free itself and includes the eighth setting, `zero`. There the [controller](../../same_clock/peer/two_returns/orbit/source/meter.py) intervenes later. On all 32 such copies the first nonzero loop response for $m=1$ falls at turns 65–69, with counts 4, 8, 8, 8, 4. The early forecast of no change fails.

## What more loops and memory can establish

On the seven regular settings $\Delta(d_q-p_q)$ is nonzero on 2,880 cuts and repeats after four turns. So does **every fixed function of a fixed window of these signed changes on any collection of walks**. This includes mixed products, in particular summing squares after subtraction. Use only windows fitting the measured interval. No extrapolation beyond 79 is needed.

For a real scalar $Z_q$ so obtained, average over four consecutive starts equally, with any fixed weights on openings and settings. Use starts allowing lag four. For the centred correlation $C$,

$$
C(4)-C(1)=C(0)-C(1)
=\tfrac12\mathbb E[(Z_{q+1}-Z_q)^2].
$$

A reflection-even reading with a stationary transfer $0\le T\le I$ requires $C(4)\le C(1)$ since $T^4\le T$. Only a reading constant along each sampled path can pass. To rescue a varying reading, one of those two correlations must change by at least half the displayed difference. A classical four-turn cycle predicts the recurrence. This test gives no excitation energy. It leaves open raw circulations, products involving the free background, a clock using independent information and preparations that change the exterior traffic.

Run `python3 -IBS check.py` here. It verifies the [archive](../../same_clock/peer/two_returns/orbit/source/books.json.gz) digest, pairs the internal tickets and compares the local forecasts with the pooled histories. The [source replay](../../same_clock/peer/two_returns/orbit/source/verify.py) checks settlement and funding.
