# Portable replay of the exposed prism comparison

The standard-library reader recomputes the finite lattice, ordinary common-speed and parabolic comparisons from the reduced line intervals and independent calibration counts. The input is 37,900 bytes. It retains all 134 massive and changed-contact lines and two independent critical-reference lines from the exposed 45- and 180-dimer prism runs. Both critical time banks, all clock, contact-angle and handoff counts, and each ruler contact's open and shuttered arrival counts come directly from the original exports. [Input](counts_and_intervals.json) · [Complete development receipt](../confirmation/development.json)

The reader calculates the critical speed, local gaps and material coefficients before comparing the massive line intervals. At scales 1 and 2, the 5 and 10 low native lines meet the finite common-speed bound and reject the uncorrected shell and the parabolic tangent. The 3 and 6 outer native lines retain the exact lattice match and reject the uncorrected common-speed shell. The same-calendar changed contact still moves and misses the native forecast on all 15 low and 9 outer comparisons. It passes its own independent finite lattice forecast.

The raw time and spatial example is the central low rank on the longer native guide, rank 10. The held time bank supplies its two four-outcome reads. The raw even and odd stencils use the first receiver quadrature at every 28th eligible site and source columns 4 and 11, counting from zero. Each stencil retains center, nearest-neighbor and eight-dimer-neighbor four-outcome counts. Nearest neighbors resolve the alias. Independent even and odd intervals agree. The raw phase line also passes the finite comparison and rejects the calibrated tangent. The example reuses the original scout tag to locate the raw records. The complete scout and the other spatial reductions are covered by the full development replay.

Run these from the packet source. `read.check(directory)` accepts the directory containing `counts_and_intervals.json`, prints a short headline and returns the line counts, independently decoded example and reference intervals.

~~~sh
python3 -I -B -W error openwave/row_30/development_headline/read.py
python3 -I -B -W error openwave/row_30/development_headline/read.py --negative
python3 -I -B -W error openwave/row_30/development_headline/pack.py /path/to/exposed/export
~~~

The negative mode changes an otherwise valid low frequency interval, then separately changes a raw time record within its original scout tag while preserving four outcomes and original denominator. Both fail the appropriate scientific comparison. The packer derives the exact excerpt from a complete local development export and compares it byte for byte to the frozen input. It records the SHA-256 of each source file. The larger raw acquisition and full detector replay have their own entry point. [Full observer instrument](../confirmation/README.md)
