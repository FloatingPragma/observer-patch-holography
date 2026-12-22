# A timed LSS 202 run on EC2

The one-hour job runs 48 sweeps in the registered Mamenas–Visser formation
experiment. A pilot measures the local topology and booking rates. The job
uses those rates and the available memory and disk to choose the largest
projected radius, with time and capacity margins. Each simulation compares
both observers’ readings in the archived 409-owner overlap. The first
successful pilot supplies a complete fallback dataset. [LSS 202 and its
benchmark](../LSS202.md)

## Pack the verified inputs

Run from the RER checkout. The bundle includes the protocol, level-202
geometry certificates’ inputs, the executable and the archived overlap. The
job checks their recorded digests after extraction.

```sh
PKG=model.experiments.mamenas_visser_formation.lss202_aws
DATA='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
python3 -m "$PKG" bundle "$DATA/protocol.json" /tmp/lss202-bundle.tar.gz
```

## Execute on one EC2 instance

Graviton5 `c9g.48xlarge` has 192 cores and 384 GiB RAM. Use a 256 GiB
encrypted gp3 scratch volume or the corresponding local-NVMe family with a
private S3 results prefix. An AWS instance role can give the job access to
that prefix. The bundle uses Python 3.11 or later, binary NumPy and SciPy,
and a C++20 compiler. The optional S3 path uses the AWS CLI. The example
uses Amazon Linux 2023. [EC2 compute instance
specifications](https://docs.aws.amazon.com/ec2/latest/instancetypes/co.html) ·
[Amazon Linux Python](https://docs.aws.amazon.com/linux/al2023/ug/python.html)

```sh
sudo dnf install -y gcc-c++ python3.11 python3.11-pip awscli-2
mkdir lss202-src
tar -xzf lss202-bundle.tar.gz -C lss202-src
cd lss202-src
python3.11 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: numpy scipy

PKG=model.experiments.mamenas_visser_formation.lss202_aws
CPUS=$(.venv/bin/python -c 'import os; print(len(os.sched_getaffinity(0)))')
.venv/bin/python -m "$PKG" run /mnt/lss/run-001 \
  --workers "$CPUS" --threads "$CPUS" --budget-seconds 3600 \
  --calibration-radius 816 --reserve-seconds 300 \
  --upload s3://EXAMPLE-PRIVATE-BUCKET/lss202/run-001
```

`--budget-seconds` starts when the job command begins. It covers the
compiler, pilots, larger simulation and optional publication. To count
provisioning and setup in the hour, pass the remaining seconds at startup.
The affinity count gives the CPUs available to the process, independent of
the BLAS and OpenMP thread settings used inside the workers.
For a short replay, `--pilot-radius 16 --max-radius 16` checks the archived
core. A larger default pilot of radius 258 measures a region with 100,234
reporting owners. The optional radius-816 calibration gives a larger basis
when the first forecast fits twice that radius. `--memory-gib` caps the
memory forecast on a shared machine. The largest forecast assumes the regular
local patch and uses the observed rates for this machine and workload.

With a unique private S3 prefix, the job uploads each artifact and checks
its remote byte count. The final `complete.json` names the saved dataset.
Pilot observer records and their receipts are available before the extension.
With local storage alone, omit `--upload` and keep the EBS volume for later
queries. EBS-backed EC2 can stop between experiments while the volume
persists. [Amazon EC2 instance lifecycle](https://docs.aws.amazon.com/ec2/latest/UserGuide/ec2-instance-lifecycle.html)
