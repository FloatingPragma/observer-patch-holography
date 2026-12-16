# Can a single propagation law predict both end readings?

**The two end receivers reject independent propagation at
four local counts.** The largest discrepancy in probability
is .121461 at each end. This concerns the zero-bias path,
the 66 sharp launches and the occupation reader below.

[Design](CUT_PLAN.md) · [Calculation](cut.py) ·
[Independent rotations and minors](test_cut.py) ·
[Registered pair](../../../../../openwave/row_23/pair_kick.md)

## Which observer sees the change?

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Use the registered twelve holders in order, labels 0 through
11, with the same held colours and frozen exterior. Prepare
two lowers at x < y. These are calculations on the booked
sector with a supplied coherent controller. The pulses are
additional interventions on fresh copies.

Begin just before matching B. Both end links wait during B.
The receiver at 2967 uses the first loop and the receiver at
2986 uses the second. Close each route back to its start.

    2967 2964 3048 3051 3049 2966 2967
    2989 2986 2997 3005 3002 2981 2989

Superpose circulations +18 and −18 during B and remove them
after B. Exchange the signs on the B visit after n full BA
sweeps. Each receiver counts two continuing records per sweep,
including waits. Measure the antisymmetric visitor outcome.
The oriented end flux E divided by three is 1−n₀ on the left
and n₁₁−1 on the right, with n the local lower occupation.
The electric price changes by a constant and ±E/3, since
2 × 18/108 = 1/3. The exterior phases cancel between arms.
The end occupation commutes with B. Given a sharp initial
occupation the dark probability therefore equals sin²(1)
times the probability that the occupation changes. The sharp
end reader on independent unpulsed copies agrees to 10⁻¹².

## A necessary equality and two controls

A fixed independent one-body propagator gives a probability
P(x,y) = u(x)+u(y) for occupation at either end. Every pairing
of the same four distinct launch labels gives the same sum of
two P values. Compare all three pairings of every four labels
at each of eight delays. At two counts the transfer of unequal
neighbours depends only on the squared detuning (1/24)².
Equal neighbours retain their occupation. Consequently the
first end measurement is additive. At four counts the following
differences both exceed .12146.

    Left    P(0,5)  + P(1,2)  − P(0,2)  − P(1,5)
    Right   P(0,11) + P(9,10) − P(0,10) − P(9,11)

The maximum spread reaches .32461 at sixteen counts. For an
independent check, construct disjoint two-seat rotations
directly from ordered positions. The electric price is
(11+x−y)/12 and moving one lower changes it by ±1/12.
The resulting rotations agree with the full matching matrices.

Keep the visitor and routes fixed. For the electric control
replace E² by E²+9−wrap(E)² with the wrap in [−9,9) modulo
18. This flattens the ordinary link prices while retaining
the probe phase. For the collision control add 2g times joint
occupation on each active pair, g = π/4. The four-count
discrepancies are .25000 and .09945 respectively. Together
the changes give zero spread within 10⁻¹² at all eight delays.
In this joint control a doubly occupied link receives the
trace of the one-body generator and a single occupant follows
the one-body rotation. Thus the two-body motion is its
antisymmetric square up to a common phase. The test compares
all matrix entries with the two-by-two minors.

The discrepancy excludes the additive end forecast for this
preparation. It permits interacting charges and other readers.
The [single-charge inference](RELEASE.md) on the filled guide
requires a separate map to the native v4 observer records.
