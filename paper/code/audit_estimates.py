"""Independent replication of the annual estimates from the original files.

Use an SVD, residualized magnitudes and a single weighted sum of leads.
No output of the R estimators enters a calculation before the comparisons.
"""
import csv
from datetime import datetime
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

BASE = Path(__file__).resolve().parents[1]
TARGETS = ("monetary", "fiscal", "technology", "oil")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def residual(y, x):
    """Project using a least-squares SVD rather than normal equations."""
    coeff, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    require(rank == x.shape[1], "Regressors are linearly dependent")
    return y - x @ coeff


def panel():
    with (BASE / "cache/fredqd.csv").open(encoding="utf-8", newline="") as source:
        rows = csv.reader(source)
        names = np.array(next(rows)[1:])
        pool = np.array(next(rows)[1:], dtype=int).astype(bool)
        codes = np.array(next(rows)[1:], dtype=int)
        dates, values = [], []
        for date, *x in rows:
            dates.append(datetime.strptime(date, "%m/%d/%Y"))
            values.append([float(v) if v else np.nan for v in x])
    data = np.array(values)
    require(data.shape == (271, 245), "Wrong FRED-QD vintage")
    require(all(d.year == 1959 + i // 4 and d.month == 3 * (1 + i % 4)
                for i, d in enumerate(dates)), "Irregular FRED-QD calendar")
    x = data.copy()
    for j, code in enumerate(codes):
        v = data[:, j]
        if code == 1:
            continue
        if code == 2:
            v = np.diff(v)
        elif code in (5, 6):
            v = 100 * np.diff(np.log(v), n=code - 4)
        elif code == 7:
            v = 100 * np.diff(v[1:] / v[:-1])
        else:
            raise ValueError(f"Unexpected transformation {code}")
        x[-len(v):, j] = v
    x = x[4:244]
    keep = np.isfinite(x).all(axis=0)
    require(keep.sum() == 209 and pool[keep].sum() == 101, "Balanced panel mismatch")
    gdplag = data[3:243, list(names).index("GDPC1")]
    pricelag = data[3:243, list(names).index("GDPCTPI")]
    nominal = gdplag * pricelag / 100
    return x[:, keep], names[keep], codes[keep], pool[keep], nominal


def measures(nominal):
    book = load_workbook(BASE / "cache/instruments.xlsx", read_only=True, data_only=True)
    try:
        m = book["Monthly_Instruments"].values
        fields = next(m)
        positions = [fields.index("money_romerromer"), fields.index("oil_kanzig21")]
        values = {(r[0].year, r[0].month): [r[k] for k in positions] for r in m}
        by_month = np.array([values[(y, m)] for y in range(1960, 2020)
                             for m in range(1, 13)], dtype=float)
        monetary, oil = by_month.reshape(240, 3, 2).sum(axis=1).T
        q = book["Quarterly_Instruments"].values
        fields = next(q)
        idx = [fields.index("govs_ramey_news"), fields.index("tech_fernald")]
        rows = [[r[k] for k in idx] for r in q if 1959 <= r[0].year <= 2019]
        news, tfp = np.array(rows, dtype=float).T
        require(tfp.shape == (244,), "Incomplete quarterly instrument calendar")
        fiscal = news[4:] * 100 / nominal
        controls = np.column_stack([np.ones(240)] + [tfp[i:i + 240] for i in range(4)])
        technology = residual(tfp[4:], controls)
    finally:
        book.close()
    z = np.column_stack((monetary, fiscal, technology, oil))
    require(np.isfinite(z).sum(axis=0).tolist() == [155, 216, 240, 180], "Support mismatch")
    require((fiscal == 0).sum() == 165, "Dropped a no-news quarter")
    return z / np.nanstd(z, axis=0, ddof=1)


def coefficients():
    y, names, codes, pool, nominal = panel()
    z = measures(nominal)
    standardized = (y[:, pool] - y[:, pool].mean(axis=0)) / y[:, pool].std(axis=0)
    u, _, _ = np.linalg.svd(standardized, full_matrices=False)
    f = u[:, :5]
    projected = f @ (f.T @ y)
    # An orthonormal basis constructed from the lag functions, separately from impact.
    grids = np.arange(1, 9)[:, None] - np.array([1, 4.5, 8])
    q, _ = np.linalg.qr(np.exp(-.25 * grids**2))
    smooth = np.zeros((9, 9))
    smooth[0, 0] = 1
    smooth[1:, 1:] = q @ q.T
    summed = smooth[:4].sum(axis=0)
    weights = np.where((codes == 1)[None, :], smooth[3, :, None], summed[:, None])
    annual = sum(projected[h:h + 232] * weights[h] for h in range(9))
    estimates, timing = {}, {}
    for j, target in enumerate(TARGETS):
        obs = np.flatnonzero(np.isfinite(z[:, j]))
        obs = obs[(obs >= 4) & (obs < 232)]
        x = z[obs, j]
        intercept = np.ones(len(x))
        for spec in ("plain", "lagged"):
            W = np.column_stack((intercept, x))
            if spec == "lagged":
                W = np.column_stack((W, f[obs - 1]))
            mag = residual(abs(x) / 2, W)
            operator = mag / np.dot(mag, mag)
            for series, value in zip(names, operator @ annual[obs]):
                estimates[(spec, target, series)] = value
            if spec == "plain":
                for key, start in (("prior", -4), ("after", 0)):
                    block = sum(y[obs + h] for h in range(start, start + 4))
                    for series, value in zip(names, operator @ block):
                        timing[(key, target, series)] = value
    return estimates, timing


def records(basename):
    path = BASE / "results" / (basename + ".csv")
    with path.open(encoding="utf-8", newline="") as source:
        yield from csv.DictReader(source)


def main():
    estimates, timing = coefficients()
    discrepancies = []
    keys = set()
    for spec in ("plain", "lagged"):
        for row in records(spec + "_panel"):
            key = (spec, row["target"], row["series"])
            value = float(row["estimate"])
            require(key not in keys and key in estimates, f"Unexpected row {key}")
            keys.add(key)
            err = abs(estimates[key] - value) / (1 + abs(value))
            require(err < 1e-8, f"Failed independent SVD check {key}: {err}")
            discrepancies.append(err)
    require(len(keys) == len(estimates) == 1672, "Incomplete response table")
    verified = 0
    for row in records("timing"):
        key = (row["design"], row["target"], row["series"])
        if key in timing:
            np.testing.assert_allclose(float(row["estimate"]), timing[key], atol=1e-10, rtol=0)
            verified += 1
    require(verified == 16, "Before/after audit incomplete")
    print(f"Independent SVD verified {len(keys):,} sign gaps and {verified} timing estimates")
    print(f"Maximum error divided by 1 + absolute estimate: {max(discrepancies):.3g}")


if __name__ == "__main__":
    main()
