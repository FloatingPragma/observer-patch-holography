# Independent checks on the observer census

The checks use the registered Level 202 cut of radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Run from this directory using Python 3.11 or later, NumPy and a C++17 compiler on a little-endian macOS or Linux host. Linux also needs the OpenSSL development library. The input directory is the [observations archive](../../../RUNS.md#local-data-and-collider). To use a fast local copy of the native material directory, pass `--material PATH`. All inputs used are checked against the registered hashes.

```sh
python3 -B audit.py
```

The [C++ check](counts.cpp) takes a different path through the records. A change of home load marks a formation and a change of home charge marks a primary transfer. Count both reporting ends and divide by two. Keep contacts with only one reporting end separate. Select each booked issuer by the presence of its electric reservation and the absence of an incoming material copy at the booked slot. Verify the issuer and the recipient’s return entry. Use the difference of the two settled charges for the exchange and the recipient’s return minus its outward reading as a check.

The check classifies each booking by whether the two home loads changed and by the recipient’s settled load. At the 16,913,758 bookings with both participants in the reporting core, it reads the issued sharp charges at shot 0 and independently regenerates the charges for shots 1 and 2. It uses the sealed seed, native keys, sampling domains and calibration from the [released electric rule](../../../coupled/electric_run.cpp). The Python check compares every observed ordered charge pair, its frequency, and the recurrence counts by class with the [three-shot report](../repeats.json). Each shot covers all 27 allowed ordered pairs counted separately across the seven classes. This is coverage across the population. A single booking supplies only three sharp readings.

The checks share an input archive and a declared draw rule. They test counting and event matching. Neither independent physical trials nor new preparations enter the census through this replay. The station index itself is checked by the [main reader](../census.py). This alternative reader verifies the agreement of the reported unindexed counts with the numbers of bookings having no formed participant.

## Reverse the directory export

Generate the browser directory in an empty scratch location and supply that directory to the [Python check](audit.py). Set `archive` to another copy of the observations folder if needed.

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
work=$(mktemp -d)
python3 -B ../address.py --archive "$archive" --scratch "$work" --directory "$work/directory" --verify
python3 -B audit.py --archive "$archive" --directory "$work/directory" --journal-only
```

The check verifies every published native block digest and decodes each compact arrival block by accumulating unsigned differences modulo 65,536. It rejoins the original offsets and initial loads. Re-encoding the results in native order reproduces every byte of all three original journal arrays, including the version differences and the packed arrival slots and loads, for 91,149,110 origins. This is a check of observer 0’s certified prefix through version 7,904. No closure of that history is inferred.
