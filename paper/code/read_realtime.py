"""Match Philadelphia Fed survey medians to one vintage for both endpoints.

A shock in quarter t uses the survey conducted in t-1 and the real-time
data vintage of t+4. Read only public output and employment fields. The
analysis uses original cells, rounded only at the workbooks' published
precision. Blank forecasts and missing actuals stay missing.
"""
import csv
import math
from pathlib import Path

from openpyxl import load_workbook


def quarter(key: int) -> str:
    return f"{key // 4}Q{key % 4 + 1}"


def survey(path: Path) -> dict:
    book = load_workbook(path, read_only=True, data_only=True)
    forecasts = {}
    try:
        for name in ("RGDP", "UNEMP"):
            rows = book[name].values
            header = next(rows)
            if header[:8] != ("YEAR", "QUARTER", *(name + str(i) for i in range(1, 7))):
                raise ValueError(f"Unrecognized SPF headers for {name}")
            for row in rows:
                year, q = row[:2]
                if year > 2017:
                    break
                k = int(4 * year + q - 1)
                if (name, k) in forecasts or q not in (1, 2, 3, 4):
                    raise ValueError(f"Unexpected date in {name}")
                forecasts[name, k] = (row[3], row[7])  # current and four quarters ahead
    finally:
        book.close()
    return forecasts


def vintage(path: Path, sheet: str) -> tuple:
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        stream = book[sheet].values
        header = next(stream)
        if header[0] != "DATE" or len(set(header)) != len(header):
            raise ValueError(f"Unexpected vintage labels in {sheet}")
        by_date = {}
        for row in stream:
            if row[0] in by_date:
                raise ValueError(f"Duplicate observation in {sheet}")
            by_date[row[0]] = row
        return {key: i for i, key in enumerate(header)}, by_date
    finally:
        book.close()


def clean(value):
    if value is None or value == "#N/A":
        return None
    if not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"Unexpected data cell {value!r}")
    return f"{value:.12g}"


def assemble(cache: Path) -> None:
    forecasts = survey(cache / "medianLevel.xlsx")
    gh, g = vintage(cache / "ROUTPUTQvQd.xlsx", "ROUTPUT")
    uh, u = vintage(cache / "rucQvMd.xlsx", "ruc")
    with (cache / "realtime.csv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["shock", "survey", "vintage", "g2", "g6", "u2", "u6",
                         "g_start", "g_end", "u_start", "u_end"])
        for t in range(4 * 1969, 4 * 2018):
            s, v = t - 1, t + 4
            name = quarter(v)[2:]
            col_g, col_u = gh["ROUTPUT" + name], uh["RUC" + name]

            def levels(k):
                rgdp = g[quarter(k).replace("Q", ":Q")][col_g]
                months = [u[f"{k // 4}:{3 * (k % 4) + m:02d}"][col_u] for m in (1, 2, 3)]
                if not all(clean(m) is not None for m in months):
                    raise ValueError(f"Missing unemployment in {quarter(k)} for {name}")
                return rgdp, sum(months) / 3

            g0, u0 = levels(s)
            g1, u1 = levels(t + 3)
            cells = (*forecasts["RGDP", s], *forecasts["UNEMP", s], g0, g1, u0, u1)
            writer.writerow([quarter(t), quarter(s), quarter(v), *map(clean, cells)])


if __name__ == "__main__":
    assemble(Path(__file__).resolve().parents[1] / "cache")
