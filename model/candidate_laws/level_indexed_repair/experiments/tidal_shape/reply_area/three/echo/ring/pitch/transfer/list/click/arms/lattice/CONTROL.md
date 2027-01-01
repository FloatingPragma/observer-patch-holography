# When an exact exponential gives the wrong prediction

**2a · Bounded Level 202, seed 1486.** On six windows of the [two sponsor experiment](README.md), the observed period contrast can have stationary and reversible word frequencies with a single exponential decay at **every available lag**. A reversible two-state diffusion fitted to that decay still predicts an absent three-window event. The weights here are deliberate controls chosen after reading the table.

[Records](pairs.json.gz) · [Checker and all 16 weights](control.py) · [Weight-independent test](MIDPOINT.md)

## What 19 and 40 compare

At each of the seven 64-turn windows let $Z$ be one when the two sponsors record different periods and zero otherwise. Use both six-window excerpts of each selected record equally often. Before looking at the results the experimenter can specify a recipe with four digits. The first digit names the opening. Each adjacent pair names a command by the bitwise exclusive-or of its digits. The [checker](control.py) uses 64 counts across 16 such recipes and checks the readings at both priorities. These frequencies describe that laboratory menu. No random mechanism in the repair is assumed.

The first five and last five positions have identical word counts. Reversing each six-bit word preserves its weight. For $B=1-2Z$ the mean is zero and the correlations are

$$
C(0),\ldots,C(5)=1,\ 1/2,\ 1/4,\ 1/8,\ 1/16,\ 1/32.
$$

A symmetric two-state Markov process changing with probability $1/4$ each step gives exactly this sequence. A single harmonic of random phase matching lag one would give $2C(1)^2-1=-1/2$ at lag two. This excludes that harmonic. It leaves mixtures of oscillations open.

**A direct failure.** The Markov prediction for 101 is $1/32$. The measured weight is zero. In fact every stationary model with site reflection positivity must give at least $(1/8)^2/(1/2)=1/32$ here. Use the [reflection comparison](MIDPOINT.md#one-shared-yes-or-no) with $a=1,b=-3$. Its mean is $+1/32$ in the Markov model and $-1/4$ on the records. Exponential decay of the two-point function does not certify the required physical transfer.

## Withhold the last lag

Change just four recipe counts.

| Recipe | 0223 | 0222 | 2223 | 2222 |
|---|---:|---:|---:|---:|
| First menu | 1 | 7 | 7 | 5 |
| Second menu | 8 | 0 | 0 | 12 |

Both menus are stationary and reversible on the six-bit window. They agree on **every** contrast word of length five or less. Yet $C(5)$ rises from $1/32$ to $1/4$. This is a test of what the shorter contrast data determine. The laboratory can distinguish the recipes from its commands, and a sponsor keeping more than this contrast can have additional information. Neither fit establishes a physical energy.

Run `python3 -IBS control.py` here.
