# Debiased Machine Learning with Many Cross-Fitting Folds

**Amilcar Velez · Replication files for the simulation study**

These files reproduce Figures 1 and 2, Table I, and the additional coverage comparisons for the LATE and the partially linear instrumental variables model. All observations are simulated. The paper uses 2,000 replications per design. We fix the random seeds and reuse each sample across the choices of $K$.

[Analytical predictions and derivations](docs/calculations.md) · [Random seeds and verification](docs/seeds.md) · [Results](output/)

## Reproduce the figures and table

Open the repository folder in MATLAB and run

```matlab
demo_section6
```

The demo uses base MATLAB. It computes the statistics from the saved replications, checks them against the reference values and writes the figures, table and CSV files to a new folder under `runs/`. Look for `PASS` and the output path in the Command Window. No additional data download is required.

## Replicate the simulations from the fixed seeds

Tested on Windows with MATLAB R2025a, Python 3.12 and NumPy 2.3.5. The full simulation uses Statistics and Machine Learning Toolbox for the LATE design. Parallel Computing Toolbox is optional. The default parallel run uses up to six workers.

**1. Generate the original random inputs for the two partially linear models.** From a terminal in the repository folder, run the following in a Python environment.

```sh
python -m pip install -r tools/requirements.txt
python tools/make_inputs.py
```

The script generates the pilot and 2,000 samples for each model using PCG64. It checks the two files against their original SHA-256 digests. When the files already exist, it checks them without overwriting them. MATLAB generates the ATT-DID and LATE samples directly.

**2. Verify the seeds and rerun the study.** In MATLAB, from the repository folder, run

```matlab
check_seeds
[results, out] = run_section6('paper');
disp(out)
```

The first command checks all 2,000 treatment-effect seeds and reruns the first five replications of every design, including the larger LATE samples. The second command runs all 2,000 replications. It repeats the pilot selection for each design and holds the selected bandwidth constants fixed across samples and values of $K$. All first steps, parameter estimates, intervals and summary statistics are computed in MATLAB. The code compares the new results with the stored benchmarks after estimation.

**3. Check the analytical predictions independently.** This optional check uses only the Python standard library. It computes the population constants, predicted medians and coverage, leading bias and MSE, and predicted changes in Table I. It compares them with the archived CSVs. To check a new full run, append `--compare` followed by the folder printed by MATLAB.

```sh
python tools/check_predictions.py
```

## Find a result

| Paper | Files |
|---|---|
| Figure 1 | [ATT-DID](output/s6_att.pdf) · [LATE](output/s6_late.pdf) · [Medians and coverage](output/inference.csv) |
| Additional first-order comparisons | [LATE oracle, larger samples and PLIVM](output/inference.csv) |
| Figure 2 | [PLM with curvature −20](output/s6_plm20.pdf) · [PLM with curvature −150](output/s6_plm150.pdf) · [Bias and MSE](output/accuracy.csv) |
| Table I | [LaTeX](output/s6_table1.tex) · [CSV](output/table1.csv) · [MSE decomposition and paired standard errors](output/gains.csv) |
| Appendix C | [Bandwidth constants selected by cross-validation](output/bandwidths.csv) |

For example, with 3,000 observations and 30 folds, the predicted coverage for DML1 in the LATE design is 93.23%. The simulated coverage is 86.50% for DML1, 86.60% for oracle DML1 and 95.35% for DML2. In both PLM designs, increasing $K$ from five to ten reduces absolute bias by 8.71% in the simulations and 8.99% in the approximation. Table I reports the reductions in scaled MSE in levels.

## Files and other ways to run the code

- [run_section6.m](run_section6.m) runs the study. The filename refers to the simulation section in the December 31, 2026 draft.
- [ATT-DID](src/att_run.m), [LATE](src/late_run.m) and [PLM and PLIVM](src/pl_run.m) implement the four designs. [s6_results.m](src/s6_results.m) computes the statistics. [s6_verify.m](src/s6_verify.m) specifies the numerical tolerances.
- `reference/` contains saved replication statistics and the CSV benchmarks. `output/` contains the paper results. Each new run has its own folder. A full run saves replication statistics in its `draws/` subfolder.
- `run_section6('smoke',5)` checks the MATLAB installation on a small sample. `run_section6('native')` uses MATLAB for every random draw. These two modes use different streams for PLM and PLIVM. Use `'paper'` for the original draws.

OpenAI’s Codex assisted with implementation, numerical checks, and preparation of the figures and table.
