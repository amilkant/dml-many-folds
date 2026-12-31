"""Independent check of the paper's analytical predictions. Python standard library only.

Run python tools/check_predictions.py from a checkout. With --compare DIR,
check the CSVs of a full MATLAB run instead of the archived output.
"""
import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist

NORMAL = NormalDist()
Z = NORMAL.inv_cdf(0.975)
FOLDS = (2, 5, 10, 15, 20, 25, 30)
COMPARISONS = ((2, 5), (5, 10), (10, 30))
CH = 33 / 95  # selected on the independent PLM pilot


def late_population(steps=4096):
    """Composite Simpson integration over [0,1]."""
    if steps <= 0 or steps % 2:
        raise ValueError("Use a positive even number of panels.")
    g, var, cross = [], [], []
    for i in range(steps + 1):
        x = i / steps
        w = (1 if i in (0, steps) else 4 if i % 2 else 2) / (3 * steps)
        a, b = NORMAL.cdf(x - 0.5), NORMAL.cdf(-x - 0.5)
        mu = 2 * a + b
        v = math.exp(x / 2) + 6 * a + 2 * b - mu**2
        g.append(w * (1 - a - b))
        var.append(w * v / (a * (1 - a)))
        cross.append(w * ((2 * a - (1 - b) * mu) / a + (2 * a - a * mu) / (1 - a)))
    G = math.fsum(g)
    scale = 0.2832
    return G, -scale * math.fsum(cross) / G**2, scale**2 * math.fsum(var) / G**2


def first_order(n, k, lam, sigma):
    """DML1 prediction for scaled median error and coverage in percent."""
    shift = k * lam / math.sqrt(n)
    t = shift / math.sqrt(sigma) if lam != 0 else 0.0
    return shift, 100 * (NORMAL.cdf(Z - t) - NORMAL.cdf(-Z - t))


def second_order(gamma, k, n=3000, ch=CH):
    """Leading signed bias and second moment on the root-n scale."""
    h = ch * (n * (1 - 1 / k)) ** (-0.2)
    b = math.sqrt(n) * 85 * gamma * h**4 / 100
    return b, 1 + b**2


def gains(gamma, low, high):
    b0, m0 = second_order(gamma, low)
    b1, m1 = second_order(gamma, high)
    return 100 * (1 - abs(b1 / b0)), m0 - m1


def read_rows(directory, filename, fields):
    rows = {}
    with (directory / filename).open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            key = tuple(row[f] if f == "model" else int(row[f]) for f in fields)
            if key in rows:
                raise ValueError(f"Duplicate row {key} in {filename}")
            rows[key] = row
    return rows


def check(row, col, value):
    actual = float(row[col])
    if not math.isclose(actual, value, rel_tol=0, abs_tol=1e-9):
        raise ValueError(f"{col} should equal {value}, found {actual} in {row}")


def main(directory):
    g, lam, sigma = late_population()
    print(f"LATE    G = {g:.10f}   Lambda = {lam:.10f}   Sigma = {sigma:.10f}")
    inference = read_rows(directory, "inference.csv", ("model", "n", "K"))
    accuracy = read_rows(directory, "accuracy.csv", ("gamma", "K"))
    changes = read_rows(directory, "gains.csv", ("gamma", "K1", "K2"))
    table = read_rows(directory, "table1.csv", ("from", "to"))
    constants = {"ATT-DID": (0, None), "LATE": (lam, sigma), "PLIVM": (-1.2, 1)}
    for model, (location, variance) in constants.items():
        pairs = [(3000, k) for k in FOLDS]
        if model == "LATE":
            pairs += [(12000, 60), (48000, 120)]
        for n, k in pairs:
            m, cp = first_order(n, k, location, variance)
            row = inference[model, n, k]
            check(row, "shift", m)
            check(row, "coverage_prediction", cp)
            if k == 30:
                print(f"{model:8} K=30   scaled center = {m:.6f}   coverage = {cp:.5f}%")
    for gamma in (-20, -150):
        for k in FOLDS:
            b, mse = second_order(gamma, k)
            check(accuracy[gamma, k], "abs_bias_pred", abs(b))
            check(accuracy[gamma, k], "mse_pred", mse)
        for low, high in COMPARISONS:
            bias_pct, mse_diff = gains(gamma, low, high)
            row = changes[gamma, low, high]
            check(row, "pred_pct_bias", bias_pct)
            check(row, "pred_mse", mse_diff)
            check(table[low, high], "bias_pct_pred", bias_pct)
            check(table[low, high], f"mse{-gamma}_pred", mse_diff)
            print(f"PLM {gamma:4}  {low:2} to {high:2}   absolute bias: {bias_pct:.5f}%   n*MSE: {mse_diff:.9f}")
    print("PASS. 23 first-order pairs, 14 PLM pairs and all six Table I comparisons.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, default=Path(__file__).resolve().parents[1] / "output")
    main(parser.parse_args().compare)
