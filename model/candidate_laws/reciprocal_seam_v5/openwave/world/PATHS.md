# Which fields can affect the second visit to 796?

Use the [registered main tree](STRESS.md) and its all-single follow-up,
with tag 5 among 4s at observer 0 (1118). Match primary field words
identical except on link 11, where the outgoing readings are 0 and −3.
Use fresh copies and ask 796 for the tag at its second active contact
with 790. Read no intermediate position or field.

Of 432 possible field words, 98 pairs match. The counts below refer to
distinct pairs, without weighting them by primary frequency. The
[interval check](test_detector_interval.py) verifies both signatures to
$10^{-14}$ in the specified law.

| Link 10 | Pairs | Rate for link 11 at 0 | Rate for link 11 at −3 |
|---:|---:|---:|---:|
| 0 | 70 | .312142700262408 | .137755138027170 |
| 4 | 28 | .314607993737612 | .140063025671173 |

**Why only two signatures?** The three forward contacts from 1118
through 1113 and 790 to 796 are 3, 4, 11. For arrival by 796's second
visit they must be taken in order. No detour can return before the next
required forward contact. Each path thus spends its six extra layers at exactly
one of these four homes. Its stay amplitudes involve the three route
contacts and only three others, 8 and 10 at 1118 and 0 at 1113.
All other included fields contribute only a common phase.

In every pair $(E_0,E_3,E_4,E_8)=(0,0,3,0)$. Link 10 to 1119 can
still affect staying at 1118. In the [four terms](STRESS.md#a-clock-comparison-with-a-control)
replace the first by $A(0,1)^2 A(0,1+2E_{10}/3)$. The new second
argument is $[(E_{10}+3)^2-E_{10}^2]/9$ in twelfths of generator units.
In each $A(x,y)$ use $w^2=(\pi/4)^2+(y-x)^2/576$. The three shared
hops retain their original magnitudes. Recording the full position
between lists erases the within-pair contrast, since the two last-link
detunings differ only in sign.

The sign is common for matched pairs. A rate comparison requires repeated
preparations. One binary reading cannot identify the field, and an
unknown mixture can change the link-10 weights. No physical area or
time conversion follows from this detector alone.
