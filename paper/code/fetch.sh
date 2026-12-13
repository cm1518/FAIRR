#!/usr/bin/env bash
# Retrieve the published vintages. Never update the sample implicitly.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p cache
fetch_public_data() {
    if [[ ! -e "cache/$1" ]]; then
        curl --fail --location --silent --show-error --retry 3 -o "cache/$1.part" "$2"
        mv "cache/$1.part" "cache/$1"
    fi
}
fetch_public_data instruments.xlsx 'https://raw.githubusercontent.com/jonathanjadams/structuralshocks/968f235acabaf461e1654bb03146e39004f1d564/harmonized_instruments.xlsx'
fetch_public_data fredqd.csv 'https://www.stlouisfed.org/-/media/project/frbstl/stlouisfed/research/fred-md/quarterly/2026-10-qd.csv'
fetch_public_data oil.xlsx 'https://raw.githubusercontent.com/dkaenzig/oilsupplynews/3496b6e848ba760d4be25289fc68c1e989998790/oilSupplyNewsShocks_2023M06.xlsx'
(cd cache && shasum -a 256 -c ../data/inputs.sha256)
"${PYTHON:-python3}" code/read_workbook.py

# Philadelphia Fed workbooks append new quarters in place. Pin the analysis
# window independently of those new vintages and refuse revised historical data.
fetch_public_data medianLevel.xlsx 'https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/survey-of-professional-forecasters/historical-data/medianLevel.xlsx'
fetch_public_data ROUTPUTQvQd.xlsx 'https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/real-time-data/data-files/xlsx/ROUTPUTQvQd.xlsx'
fetch_public_data rucQvMd.xlsx 'https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/real-time-data/data-files/xlsx/rucQvMd.xlsx'
if ! (cd cache && shasum -a 256 -c ../data/philadelphia-vintages.sha256); then
    echo "The Philadelphia files changed. Checking the exact historical cells used." >&2
fi
"${PYTHON:-python3}" code/read_realtime.py
(cd cache && shasum -a 256 -c ../data/realtime.sha256)
