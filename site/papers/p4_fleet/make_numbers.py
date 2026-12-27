"""Numbers and tables for note 4 (fleet of four inverters on one feeder).

  python make_numbers.py && pdflatex main.tex && pdflatex main.tex
"""
import pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import paperlib

paperlib.write(HERE, ["fleetBase", "fleetWeak", "fleetH", "fleetUniBase", "fleetUniWeak", "fleetLure", "fleetCct"])
