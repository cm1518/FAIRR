"""Preserve dates, blank cells and reported zeros in Adams v04.10."""
import csv
from datetime import datetime
from pathlib import Path

from openpyxl import load_workbook


def extract_sheet(workbook: Path, frequency: str, output: Path) -> None:
    """Stream a sheet and validate its dates, including the sparse 2025-26 tail."""
    step, nrows = {"Monthly": (1, 974), "Quarterly": (3, 360)}[frequency]
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        rows = book[f"{frequency}_Instruments"].values
        header = next(rows)
        if header[0] != {"Monthly": "month", "Quarterly": "quarter"}[frequency]:
            raise ValueError("Unexpected date column in the workbook")
        if None in header or len(set(header)) != len(header):
            raise ValueError("Empty or duplicate instrument names")
        first = 1945 if step == 1 else 1935
        omitted = {(2025, 8), (2025, 11), (2026, 2), (2026, 5)}
        calendar = [datetime(year, month, 1)
                    for year in range(first, 2027)
                    for month in range(1, 13, step)
                    if step == 3 or (year, month) not in omitted]
        with output.open("w", encoding="utf-8", newline="") as dest:
            writer = csv.writer(dest)
            writer.writerow(header)
            count = 0
            for i, (date, *values) in enumerate(rows):
                if i >= nrows or date != calendar[i]:
                    raise ValueError(f"Unexpected date {date} in {frequency} at row {i + 2}")
                if not all(x is None or isinstance(x, (float, int)) for x in values):
                    raise ValueError(f"Nonnumeric observation in {frequency} on {date}")
                writer.writerow([date.date().isoformat(), *values])
                count += 1
            if count != nrows:
                raise ValueError(f"Expected {nrows} observations, read {count}")
    finally:
        book.close()


def verify_oil(workbook: Path, monthly: Path, output: Path) -> None:
    """Verify the series against Känzig's release and retain the distinct instrument."""
    with monthly.open(encoding="utf-8", newline="") as source:
        adams = {row["month"][:7].replace("-", "M"): float(row["oil_kanzig21"])
                 for row in csv.DictReader(source) if row["oil_kanzig21"]}
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        monthly_series = book["Monthly"].values
        if next(monthly_series) != ("Date", "Oil supply surprise series", "Oil supply news shock"):
            raise ValueError("Unexpected Känzig vintage")
        pre = {date: (instrument, shock)
               for date, instrument, shock in list(book["Monthly (pre-Covid)"].values)[1:]}
        dates = []
        with output.open("w", encoding="utf-8", newline="") as dest:
            writer = csv.writer(dest)
            writer.writerow(["month", "surprise", "shock", "pre_surprise", "pre_shock"])
            for date, instrument, shock in monthly_series:
                if adams.get(date) != shock:
                    raise ValueError(f"Adams and Känzig series differ in {date}")
                dates.append(date)
                writer.writerow([date.replace("M", "-") + "-01", instrument, shock,
                                 *pre.get(date, (None, None))])
            if len(adams) != 582 or dates != list(adams) or len(pre) != 540:
                raise ValueError("Unexpected oil sample")
    finally:
        book.close()


if __name__ == "__main__":
    cache = Path(__file__).resolve().parents[1] / "cache"
    for freq in ("Quarterly", "Monthly"):
        extract_sheet(cache / "instruments.xlsx", freq, cache / f"{freq.lower()}.csv")
    verify_oil(cache / "oil.xlsx", cache / "monthly.csv", cache / "oil.csv")
