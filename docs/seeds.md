# Random seeds and verification

We fix the random-number generator, seed and draw order for each design. No manual call to `rng` is needed. Each pilot has 3,000 observations and is separate from the 2,000 estimation samples.

| Design | Generator | Pilot seed | Replications |
|---|---|---:|---:|
| ATT-DID | MATLAB Threefry | 10252025 | Master seed 8262022 |
| LATE | MATLAB Threefry | 10252025 | Same 2,000 seeds as ATT-DID |
| PLM, both values of γ | NumPy PCG64 | 2812202609 | Stream 2812202608 |
| PLIVM | NumPy PCG64 | 28122027 | Stream 28122026 |

## ATT-DID and LATE

For each replication, we start a new Threefry stream using the corresponding entry in the [seed list](../src/late_seeds.csv). In MATLAB, the following commands recover the list.

```matlab
master = RandStream('Threefry','Seed',8262022);
seeds = randi(master,2^32-1,2000,1);
assert(isequal(seeds,readmatrix('src/late_seeds.csv')))
```

[att_run.m](../src/att_run.m) generates these seeds and [late_run.m](../src/late_run.m) reads them from disk. The 2,000 entries are distinct and exclude the pilot seed. For the LATE, we restart the stream at the same replication seed for each sample size. The samples at the three sizes need not be nested. We do not assume independence across designs or sample sizes when interpreting the simulations.

## PLM and PLIVM

[make_inputs.py](../tools/make_inputs.py) uses `Generator(PCG64(seed))`. The first column contains the pilot. The following 2,000 columns contain the estimation samples. We draw $X$, $V$, $U$ and, for PLIVM, the random sign $T$ in that order within each sample. The two PLM designs share the same draws. The full MATLAB run integrates out $U$ when computing the PLM moments after bandwidth selection.

The script writes two uncompressed MAT v4 files in `inputs/`. The checks below are for the complete files generated with NumPy 2.3.5. The files contain random inputs only. They can be regenerated locally, so the repository excludes them.

| File | SHA-256 |
|---|---|
| `plm.mat` | `5f7eb3e2054b417087af7ce620bc7de9513f83d7a1764227e45147333635a457` |
| `plivm.mat` | `3ef497987da0a29dae2dc24609fcb4917d2ce34f00de987d81170ea41e9fdd81` |

Using the same integers with MATLAB’s Mersenne Twister gives different samples. The optional `native` and `smoke` modes use that alternative. For a replication of the reported results, run `python tools/make_inputs.py` followed by `run_section6('paper')` in MATLAB.

## Partitions and bandwidths

Within a design and a sample size, each replication uses the same observations at all values of $K$. Since the observations are i.i.d., we split the original draw order into $K$ consecutive blocks of equal size. Sorting for computation preserves each observation’s original fold assignment. The pilots use five-fold cross-validation. We select the bandwidth constants once, hold them fixed, and recompute the bandwidth using the training sample size at each $K$.

## Checks

| Command | What it verifies |
|---|---|
| `python tools/make_inputs.py` | Both complete PCG64 input files against their SHA-256 digests |
| `check_seeds` in MATLAB | Both complete Threefry seed vectors and the first five new replications in every design, including all three LATE sample sizes |
| `demo_section6` in MATLAB | Statistics, pilot constants and regularization counts based on all stored replications |
| `run_section6('paper')` in MATLAB | The full simulation from the original streams against the saved numerical benchmarks |
| `python tools/check_predictions.py` | Analytical predictions against the CSVs, independently of the simulation code |

The files in [reference](../reference/) store replication statistics, not the simulated observations. The numerical comparisons use the tolerances in [s6_verify.m](../src/s6_verify.m). Tiny differences in floating-point arithmetic and PDF metadata can occur across systems.
