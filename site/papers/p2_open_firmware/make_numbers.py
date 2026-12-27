"""Numbers and tables for note 2 (the guard in OpenIBR's EMT loop, set-membership SCR estimator).

  python make_numbers.py && pdflatex main.tex && pdflatex main.tex
"""
import pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import paperlib

paperlib.write(HERE, ["silTotals", "estimator", "smAcc", "smClosed", "guardsize"])
