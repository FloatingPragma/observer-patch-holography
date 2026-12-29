# What if the writers guide the same fraction of surveys?

The two mean work measurements identify the date-11 fraction when the observer also knows how often writer 25 was paid early. This holds even when the observers choose their guide timing according to the date. It resolves the ambiguity in the [one-writer experiment](../README.md) for this more tightly controlled family.

[The large-dose comparison](limit/README.md) proves that increasing the survey budget sends all dates and guide settings on a fixed collar to the same tetrahedron.

Use the same four W landmarks, fifth landmark Z, six source histories, 32 reporting grants and dose 96. After Z decodes the ordinary date, pay one grant at each of the original source writers (25 and …576089) in every trial. The three preselected settings place both grants after the survey, the left grant early, or the right grant early. Each setting ends with the same balances, door counts and hands for a given funded landmark. Moving the right grant early changes all five signed survey columns on both collars, although every one of the six W tetrahedron distances stays exactly the same. On the wide collar at date 11 it also reduces the squared distance from W’s third neighbour (…364114) to Z by $1/288$. The other nine squared distances agree.

| Collar | Both late, 11 minus 12 $(\Delta A,\Delta V)$ | Left early | Right early |
|---|---:|---:|---:|
| 3 | (+.003384,+.0003290) | (+.002802,+.0002402) | (+.003384,+.0003290) |
| 5 | (−.011800,−.0010547) | (−.000474,−.0001370) | (−.011800,−.0010547) |

With a common guide distribution selected independently of the date, all three area differences have the same strict sign on each collar. Every such distribution therefore keeps a nonzero difference in mean area between the dates.

For guides chosen in correlation with the date, let $p=P(11)$, $q=P(\mathrm{left\ early})$ and $u=P(11,\mathrm{left\ early})$. Let $D_0$ and $D_L$ be the two distinct columns of date differences, $M_{12,0}$ the late reading at date 12 and $g_{12}$ its change with the left guide early. Since the right guide gives the exact late tetrahedron, the observed mean pair is

$$\bar M=M_{12,0}+qg_{12}+pD_0+u(D_L-D_0).$$

The determinants $\det(D_0,D_L-D_0)$ lie in $(-1.092,-1.090)\,10^{-7}$ and $(1.116,1.118)\,10^{-6}$ on collars 3 and 5. At fixed $q$, a measured mean area and volume thus determine both $p$ and $u$. No change in correlations can hide a change of the date fraction from both means in this experiment. The inverse uses the six calibrated readings at one dose, and describes the two measured work-survey means at arbitrary precision. Identification on noisy finite samples would also require propagating the survey errors through that inverse.

Independence alone still allows $q$ to drift between samples. With $u=pq$, the [reader](read.py) constructs two independent narrow-collar mixtures with identical means at $(p,q)$ approximately (.51004925,.47033955) and (.53004925,.52966045), and a second such pair on the wide collar.

The supplied writer grants, paid work ruler and the chosen six-history region define the scope. Identifying the record distribution this way does not establish a proper-area response or an acceleration. Run `python3 -ISB read.py` to audit the [tapes](books.json.gz) and rational enclosures. Run `python3 -IB acquire.py` in the simulator environment for native reacquisition.

With the guide frequency and mean work volume fixed, the two collars give positive area slopes at dose 96 and different required entropy gains. [Held calibration](volume_slice/README.md)
