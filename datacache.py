"""Cache for reading the cell's data files.

The metabolic model and the global CME are rebuilt every simulated second, and
every rebuild used to re-read seven sheets of kinetic_params.xlsx and the SBML.
The files themselves do not change during a run, so they are read once and then
taken from memory. If a file on disk changes it is read again: the cache key
includes the modification time.

Sheets are returned as a copy, so that calling code can do whatever it likes
with the table without touching the cache. The SBML document is read-only and
is returned as it is.
"""

import os

import pandas as pd

import libsbml


_sheets = {}
_sbml = {}


def _key(path):
    path = os.path.abspath(path)
    try:
        stamp = os.path.getmtime(path)
    except OSError:
        stamp = None
    return path, stamp


def excel_sheet(path, sheet_name):
    """A sheet of an Excel workbook; read from disk once, then from memory."""
    key = _key(path) + (sheet_name,)
    if key not in _sheets:
        _sheets[key] = pd.read_excel(path, sheet_name=sheet_name)
    return _sheets[key].copy()


def sbml_model(path):
    """The model from an SBML file. The document is kept in the cache: without
    a reference to it libsbml frees the model."""
    key = _key(path)
    if key not in _sbml:
        document = libsbml.readSBMLFromFile(path)
        _sbml[key] = (document, document.getModel())
    return _sbml[key][1]


def clear():
    """Forget everything read so far. Needed in tests and when the cell changes."""
    _sheets.clear()
    _sbml.clear()


def stats():
    return {"sheets": len(_sheets), "sbml": len(_sbml)}
