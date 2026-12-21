# Reach the meeting without discarding any outcomes

**The 2–3 comparison can be prepared almost surely** with a supplied
sequence of offers and calibrated upper hands. Keep every wait, every
work answer and every tag. The two meeting observers obtain the same
joint detector distribution and the same prices as in the
[conditional preparation](FUNDED.md). Their earlier lists distinguish
the procedures.

[Protocol and finite checks](retry.py) · [Native rule](../../SPEC.md)

## 2a · Which controls are supplied?

Keep the positions, opening prices and inputs at 0 and 13 from the
[funded panels](FUNDED.md). Write $T_j$ for the positive turn on port
$j$ and $E=e_4$. Change the five initial singles met along the two
approaches. Use the same choices for all launch rays and all three
price placements within a panel.

| Home | Initial upper hand |
|---|---|
| 1 | $T_1^\dagger E$ for first digit zero, $E$ for one |
| 2 | $T_0^\dagger E$ for second digit zero, $E$ for one |
| 18 | $T_0 E$ |
| 8 | $T_1 E$ |
| 3 | $T_0 E$ |

Other singles start in $E$. Use setting zero to move 0→1→2.
A panel digit one adds a hold on that contact using setting one
immediately before moving. Move 13→18→8→3 with settings 1, 0, 0.
Finish at 2–3 with setting zero. At each stage repeat **the same
contact and setting** until both homes approve. One ready reply adds
a local tick even when the other home waits. Both participants keep
that question. A funding refusal would fail the protocol.

The function `run` takes a hand, panel, spare placement and random
generator. It returns every question and answer together with the
simulation at cancellation. No subsequent proposal is prescribed.
This apparatus controls offers during preparation. It does not give
the frequency of such arrivals in the unrestricted lottery.

## 1 · Why it finishes

All hands remain in the upper doublet until the terminal detectors.
Each local ready or wait filter acts by a scalar there. A failed
attempt preserves the rays, prices and contacts, while changing the
participants' records. Each required offer is funded. For the two
prices $Q_a,Q_b$ in whole units the success probability is

$$
p_{ab}=\exp[(2\gamma-Q_a-Q_b)/16]\ge
\exp[(2\gamma-8)/16]=0.8413515\ldots .
$$

The chance of needing more than $n$ attempts at one stage is
$(1-p_{ab})^n$. The six to eight approved stages finish almost
surely. No common clock or deadline is required.

Each crossing acts on its incoming single with the inverse of the
rotation used to prepare that single. When there is a hold, its
rotation and the moving rotation cancel. All crossed contacts were
blank. Consequently each new single before cancellation receives
$E$. Work answers 0, 1 and 3 occur with probabilities $2/15,2/15,11/15$
and preserve the upper ray. The following tag is always 4. As a
control, omitting the correction at 1 on panel 00 reduces that first
tag 4 probability at 0 to .933013.

At cancellation both work analysers still act by scalars. Observer
2 obtains tag 4. Observer 3 sees probabilities
$((1-q)/2,0,0,(1-q)/2,q)$ for tags 0 through 4 with the same $q$
as in the [funded receipt](funded.json). The resulting hands are
fixed by those tags. The agreed seam readings, prices and starting
hands for a subsequent experiment are therefore reproduced. An
analysis that also uses the earlier ticks must keep the extra tries.

## Finite check

For eight inputs, four panels and three budgets the checker inserts
each of the three possible failed reply pairs before **every** step.
It checks the rays and ledgers after all 2,016 failures. Across 672
approved steps it enumerates all work choices and compares the phase
probabilities. Before continuing along one representative work branch,
it verifies that all alternatives leave the same rays. At strict it
checks all nine work pairs and the entire final tag distribution.
The largest difference from the conditional calculation was below
$2\times10^{-12}$. These are instrument calculations.

Run `python -B -m model.candidate_laws.duet.openwave.flight.retry`
from the repository root.
