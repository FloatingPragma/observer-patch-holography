# Can separate contacts prepare a longer chain?

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a proposed joint reference for OPH-04 and OPH-09. It does not test autonomous evolution or assume a duration. The [four-home control](FOUR.md) showed why the quiet reference matters. We now ask what preparation it costs to join four contacts.

## 1 · Substrate

Use 15 disjoint shortest paths of length four on 80 homes. In increasing order of the starting home, last home and full path, accept a row if it uses no previously selected home. The first is 0, 4, 12, 15, 13. Use the complete service and settle every home. The path is part of the preparation. The 20-home service closes before the last required report.

Give the signed products in path order the names
$P=Z_1X_2$, $Q=Y_2X_3$, $R=Y_3Y_4$, $S=X_4Z_5$.
Multiply each by its own opening parity. The end axes are port 0. The interior axes use the native rectangles of the [earlier construction](FOUR_PROOF.md). Test the log $h(P+Q+R+S)$ up to a scalar with $g=1/\sqrt5$ and $h=\operatorname{atanh}g$. Independent sources on individual contacts force zero covariance of the two outer comparisons given the public openings if the resets depend only on their incident sources. Check the log prediction analytically before claiming such a preparation.

Supply one further paired opening on each interior contact. The centre chooses two correlated rectangle flags and sends each multiplied by the corresponding fresh private sign. The adjacent home can recover that sign using the two public masks and its private sign. In **cut** it ignores this correction and uses the reported flag as is. The centre and all earlier messages follow the same rule. No detector choice enters the preparation. The reset probabilities below are designed using the proposed log. Agreement with them tests the implementation.

Write $b=\tanh(\sqrt3 h)/\sqrt3$, $a=(g+b)/2$, $e=(g-b)/2$, $d=gb$. Put $s=(1+g)/2$, $U=\sqrt s$, $V=\sqrt{1-s}$, $D=(U-a)/s$ and $x=U-D$. Give flags 00, 01, 10, 11 probabilities $p=s^2-e^2/D^2$, $q=s-p$, $q$, $1-p-2q$. Before applying the private signs, the two flanks use mean vectors $(x,U,0)$ and $(U,0,V)$ for flags 0 and 1. Put $t=(bU-d)/(D p U)$, $y=(d-bx)/(D q U)$, $z=e/(q U V)$. The centre uses $(t,t,0),(y,0,-z),(0,y,z),0$ respectively. At each interior site multiply its components on the two contact axes by the local signs of those openings and the remaining component by their product.

## 2a · Observer measurements and effective fields

Ask at both ends on port 0 and use five settings at the three interior homes, in the order below. Use 75 full releases for each setting per arm. Start at seeds 22,500,000 and 22,510,000 for ordinary and cut. Use consecutive seeds, cycling settings every five and order by seed modulo three. Replay the first seed of each arm under all orders. Keep all runs and check every page and copy independently.

The score for a word is the product of the measured signs and its contact parities, including the Pauli signs. Use $A=(x+U)/2$. The cut forecasts average over both reported flags.

| Setting | Scores | Ordinary means | Cut means |
| --- | --- | --- | --- |
| XXX | $P,S,PS$ | $a,a,d$ | $A,A,A^2$ |
| YXX | $Q,QS$ | $b,d$ | $b/2,Ab/2$ |
| XYY | $R,PR$ | $b,d$ | $b/2,Ab/2$ |
| ZZY | $-PQR$ | $e$ | $0$ |
| YZZ | $-QRS$ | $e$ | $0$ |

For the 18 signed means take a simultaneous 95 percent Hoeffding radius $\sqrt{2\log(720)/1125}$ assuming independent ideal tickets across paths and releases. Keep the two inner readings separate. Test whether each distinguishes the two forecasts. The end covariance $-e^2$ is smaller than the planned resolution. Its sign needs a proof from the preparation.

## 2b · Shared readings

Each flank forwards the parity times the end answer. The centre combines these direct reports with the local and neighbouring sharp signs and its two interior parities. It forwards the first score, then the second if needed and then the third if needed. Both flanks must recover the same report. Check it independently against the five local records. Matching the two copies only tests delivery. These are local page indices without a physical time calibration.
