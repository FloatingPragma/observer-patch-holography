# Hinge on larger screens

[Hinge](README.md) · [Scorecard](SCORECARD.md) · [Exact run](run.py) · [Check](verify.py) · [Wave analysis](analysis.py) · [Frequencies](spectrum.py) · [Band top](edge.py)

**What this tests.** Substrate: does the repair settle every corner on a refined screen, and which marks does it leave. Observer readings: what a cell reads in the wave that follows, and whether any reading stays in one place. The signed check is not part of these runs. No geometry, clock or particle identity is claimed here.

**Runs.** Opening seed 321, repair tree from corner 0. Level L has 20·4^L cells. Computed on one AWS machine on 23 December 2026.

**How each number was obtained.** Two kinds of results stand on this page, and each is marked.

- **Exact.** The settlement table. The repair was executed one corner at a time, every vote read from the signs as they stood ([`settle_one_by_one`](law.py)). A second computation, from the number of missed votes below each corner, gave the same signs, the same reversed links in the same order and the same counts at every level ([check](verify.py)). Lane parity was checked in integers.
- **Analysis.** Every other statement about the wave. These come from a floating-point calculation of the wave rule on the settled signs, with every word divided by three each round ([analysis.py](analysis.py), [spectrum.py](spectrum.py), [edge.py](edge.py)). They are calculations on the law. They are no records of an observer.

[run.py](run.py) writes the records of a run: the repair corner by corner and the wave cell by cell in integers of unlimited size, with no floating-point number. A first set of files that stored the wave as floating-point numbers was withdrawn before publication. The data release of exact records is in preparation.

## A choice the 20-cell law does not make

On 20 cells every corner has five cells. From Level 1 on, all but twelve corners have six. The rule "every corner vote is +1" then has two readings that differ in the wave they produce.

- **Hinge rule (literal).** Every vote is +1. A wave that circles a six-cell corner returns with its sign reversed.
- **Flat rule (control).** Six-cell corners vote −1, the twelve five-cell corners +1. A wave that circles a six-cell corner returns unchanged.

Both settle. They give different physics, shown below. Which one the law means has to be decided by a requirement of OPH. That decision is open.

## Settlement (exact)

Every corner reaches its target at every level, under both rules. About half of all corners start off target, and the repair reverses about half of the tree's links.

| Level | Cells | Corners | Off target at the opening | After repair | Reversed links | Cells touching an odd number of repairs |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 20 | 12 | 4 | 0 | 7 | 40.0 % |
| 1 | 80 | 42 | 18 | 0 | 21 | 42.5 % |
| 2 | 320 | 162 | 82 | 0 | 82 | 45.6 % |
| 3 | 1,280 | 642 | 332 | 0 | 324 | 48.8 % |
| 4 | 5,120 | 2,562 | 1,284 | 0 | 1,248 | 47.9 % |
| 5 | 20,480 | 10,242 | 5,150 | 0 | 5,096 | 49.4 % |
| 6 | 81,920 | 40,962 | 20,364 | 0 | 20,547 | 49.9 % |
| 7 | 327,680 | 163,842 | 81,654 | 0 | 81,944 | 49.9 % |
| 8 | 1,310,720 | 655,362 | 327,996 | 0 | 327,960 | 50.0 % |

Hinge rule. The flat rule gives the same picture (Level 8: 327,360 off target, 327,882 reversed links, 50.0 %).

**The repair is a global sweep.** The tree is 3·2^L corners deep (768 at Level 8) and the sweep runs from its leaves to its root. No cell can carry it out from what it sees.

**The repair mark is everywhere.** On 20 cells a cell that touched an odd number of repairs was read as a charge at the end of a chain of repairs. After a random opening half of all cells carry it, at every level. A single charge needs an opening that is settled except at chosen links.

## The wave

- **Reversible.** In integers the rule is three times a reflection, so the sum of squares of all words grows by exactly nine a round, and the step can be undone ([test](test_hinge.py)). Analysis: with every word divided by three, the sum stays constant to 2 parts in 10^15 through 2,048 rounds at Level 8.
- **Lane parity (exact).** At every even round, every integer a cell receives has the parity of that cell's count. Checked in integers at every cell through round 32 at Levels 2 to 8, round 16 at Level 1 and round 8 at Level 0. It holds on any screen because the wave rule returns each word to its sender modulo 2. It reads the repair mark without the 20-cell detector, which relies on a spectrum of two frequencies that only the 20-cell screen has.
- **No mass gap (analysis).** The lowest frequency falls with the size of the screen under both rules. On the flat rule the lowest value of the wave operator times 2^L is 0.83, 0.90, 0.83, 0.86, 0.84 for Levels 1 to 5.
- **A fixed speed (analysis).** One count placed at one cell spreads at a constant rate that does not depend on the level: the mean distance of its power from the source grows by 0.39 cells per round under the Hinge rule and 0.51 under the flat rule (Levels 7 and 8 agree to 1 %).

## Twelve bound waves under the Hinge rule (analysis)

The [exact return calculation and proof](packet_clock/FIELD_MODES.md) give the count above the band at all levels. The [ordinary patch test](packet_clock/FIELD.md) derives the regular band and checks the response on delivered words. The numerical estimates below concern the shapes and frequencies of the modes.

A regular screen of six-cell corners has no frequency above a fixed band top (operator value √6 ≈ 2.4495, a turn of 54.74° per round). Under the Hinge rule exactly twelve modes sit above it, at 2.4879 (56.02° per round), one beside each five-cell corner.

| Level | Modes above the band top | Their values | Cells one mode spans | Share within 4 hops of a five-cell corner |
|---:|---:|---|---:|---:|
| 2 | 12 | 2.4852 to 2.4912 | 76 to 122 | (96 % within 2 hops) |
| 3 | 12 | 2.4867 to 2.4886 | 84 to 129 | 92 to 95 % |
| 4 | 12 | 2.4879 | 92 to 124 | 93 % |

The twelve arrive as groups of 3, 4 and 5 equal values, the groups in which the rotations of the icosahedron mix twelve places. The next modes down are spread over the whole screen.

**What a cell reads.** Put one count at a cell beside a five-cell corner and watch the power of the means in the second half of the run.

| Level | Rounds | Hinge rule: share within 16 hops | Flat rule: share within 16 hops | Share if spread evenly |
|---:|---:|---:|---:|---:|
| 5 | 256 | 24.2 % | 0.29 % | 1.7 % |
| 6 | 512 | 23.1 % | 0.06 % | 0.43 % |
| 7 | 1,024 | 23.0 % | 0.02 % | 0.11 % |
| 8 | 2,048 | 22.9 % | below 0.01 % | 0.03 % |

Under the Hinge rule about 23 % stays for good, 16 % within two hops, at every size. Under the flat rule the pulse leaves. A count placed far from the five-cell corners leaves under both rules (Hinge rule at Level 8: 0.12 % within 16 hops).

**Reading.** These are twelve places where a wave stays, fixed to the screen's twelve five-cell corners. They persist and can be read by the cells around them. They do not move, so they are no particles in the sense of the scorecard's OPH-18 or OpenWave's stability row.

## Is there a sign of the Standard Model? (analysis)

Looked for in the wave of the settled screen at Levels 0 to 8:

- **Groups of equal frequencies.** Hinge rule: 1, 3, 4 and 5. Flat rule: 2, 4 and 6. These are the two families of representations of the icosahedron's rotations, the ordinary one and the one in which a full turn gives −1. The flat rule's wave therefore turns like a spin-1/2 field: its lowest groups hold 6, then 6 and 4, then 14 and 18 modes. That is a property of rotations of the screen. No group of 3 × 2 with an internal meaning was found.
- **Masses.** One band with no gap, and under the Hinge rule one extra frequency for the twelve bound waves. No ladder of rest frequencies, no three repeated families.
- **Charge.** The repair mark is a two-valued label of a cell. It is not quantized in units that add, and no wave carries it.
- **Gauge structure.** None arises in this wave. The algebra u(1) ⊕ su(2) ⊕ su(3) of the scorecard belongs to the actuator that delivers the signs.

Result: no Standard Model spectrum in the settlement and wave. The spin-1/2 behaviour under the flat rule and the twelve bound waves under the Hinge rule are the two structures found.

## Limits

One opening seed. One tree. The statements marked analysis await confirmation on the exact records of named cells. The pulse experiments place one count by hand on settled signs, which is a preparation of the calculation and no run of the repair. The wave runs on frozen signs: no repair happens after the settlement, so nothing here tests whether a mark or a bound wave survives further repair. The signed check has not been run on a refined screen. The frequencies of Levels 5 to 7 are the 160 nearest zero.
