# What two observers can read from one passage

On a bounded Level 202 flight, observer **32676864** recorded one source distinction before the operator selected either plate. On the same flight, **33360898** recorded a second distinction after the plates. At a fixed plate setting their two notebooks gave **six different joint answers** across eight individual preparations. Complete Level 1 observers **9** and **55** reproduced all six. This constrains what information an effective polarization model must carry. [Paid flight records](../books.json.gz) · [Original late choices](../README.md) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=polarization-on-one-flight)

## Two local instruments

The early observer uses its first incoming payment from the launch station, at local credit 1. It answers yes when A and B together form a majority of the ink marks on that payment. The far observer receives the science payment on local credit 2 after its independent reference. Two marks on the incoming payment mean plus, four mean minus, and all other counts mean unresolved. The plates are funded after the early event. Both clocks and both ends of every transfer are checked in the archived books. Comparing the answers pairs the same trial across observers. These are retrospective readings of identified local entries (2a, 2b).

Each of six source preparations enrolls four individual donor combinations with equal weight. For example, the AB preparation offers the four combinations with a majority of marks from A and B. CD offers the complementary four. The AC preparation and its complement BD work the same way. With the **physical AC plate** fixed, the comparison gives the following counts.

| Four equally weighted launches | Early yes | Far plus | Far minus | Far unresolved |
|---|---:|---:|---:|---:|
| AB | 4 | 1 | 1 | 2 |
| CD | 0 | 1 | 1 | 2 |
| AC | 2 | 2 | 0 | 2 |
| BD | 2 | 0 | 2 | 2 |

The complementary BD setting exchanges the far plus and minus counts on the last two rows. Two different terminal references give the same table. With both plate purchases blank, the early distinction survives and all eight transmitted payments are unresolved at the far observer. Withholding the first plate purchase preserves the early reading and stops the science payment before the far observer. Suppressing the launch removes both readings. [Local reader and all controls](read.py)

## A held prediction for a fixed qubit description

Suppose one qubit carries all preparation information accessible to the two instruments, with fixed preparations and a fixed joint measurement on the incoming qubit. The two local records can be outcomes of a sequential measurement, with the first allowed to affect the second. Such a sequence still defines a joint positive-operator-valued measure on its input.

The AB and CD calibrations force the early yes effect to have eigenvalues 1 and 0. Write it as the rank-one projector P. Every joint effect with an early yes is bounded by P; every joint effect with an early no is bounded by I−P. The far plus effect therefore has the form aP + b(I−P). On **either** AC or BD the early yes probability is ½, so the far plus probability must be (a+b)/2 on both. The measured values are ½ and zero. Any such model matching the early calibration misses at least one far probability by **¼**. This inference uses only the four pooled rows and does not assume optical angles or a particular disturbance rule.

A common prior record changes the prediction. Choose uniformly one of four pairs of complementary individual marks (A and BCD, B and ACD, C and ABD, or D and ABC), and give its identity to sender and detector before preparation. Every offered pole selects exactly one member of each pair. One transmitted bit now selects that member, reproducing every joint distribution from the pooled preparations for all six plate settings. The raw books distinguish the individual preparations as well. At fixed AC, donors A, B and ABD give early yes with far plus, unresolved and minus respectively. Donors C, D and BCD give early no with those same three far outcomes. For one incoming quantum system without entanglement assistance, distinguishing those six messages with certainty requires six orthogonal supports. Prior classical randomness independent of the chosen message leaves that bound unchanged because perfect decoding for six messages implies perfect decoding for all six at almost every value of the shared random variable. These are bounds on the information accessible to both devices. The paid route and its marked packets provide a concrete way to distribute it.

For OW-29, the two measurements establish that more preparation information can reach the instruments than a lone polarization qubit describes. The benchmark still needs two physically identified transverse current responses on a common direction, calibrated propagation speed and the electromagnetic evolution connecting the readings. A photon's polarization degree of freedom can coexist with other information carried by the apparatus. [Earlier single-catcher test](../COMPATIBILITY.md) · [Incidence controls](../incidence/README.md)

Run `python3 -IBS read.py` in this directory to verify the 240 recorded trials, six joint outcomes on one setting, held predictions and prior-record construction.
