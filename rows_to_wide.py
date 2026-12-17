"""Rebuild counts_and_fluxes.csv from the row file counts_and_fluxes.rows.csv.

During a run every simulated second is appended as a row to
counts_and_fluxes.rows.csv, while the wide file that the scripts in analysis/
read is rebuilt every wide_counts_every_s seconds and at the end of the run. If
the run was interrupted between rebuilds, the wide file is restored from here:

    python3 rows_to_wide.py <run directory>
"""

import os
import sys

import pandas as pd


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2

    folder = sys.argv[1]
    if not folder.endswith(os.sep):
        folder += os.sep

    rowsFile = folder + 'counts_and_fluxes.rows.csv'
    if not os.path.isfile(rowsFile):
        print('no file %s' % rowsFile)
        return 1

    table = pd.read_csv(rowsFile)
    wide = pd.DataFrame(table.iloc[:, 1:].to_numpy().T,
                        columns=table['Time'].to_numpy())
    wide.insert(0, 'Time', list(table.columns[1:]))

    outFile = folder + 'counts_and_fluxes.csv'
    wide.to_csv(outFile, index=False)

    print('%s: %d rows, %d simulated seconds' % (outFile, len(wide), len(table)))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
