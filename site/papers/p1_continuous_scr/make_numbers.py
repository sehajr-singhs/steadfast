"""Numbers and tables for note 1 (continuous SCR proofs, the guard, the power ceiling).

  python make_numbers.py && pdflatex main.tex && pdflatex main.tex
"""
import pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import paperlib

paperlib.write(HERE, ["rated", "ceiling", "soundness", "guardtime", "guardsize", "sweep", "bench", "learned"])
