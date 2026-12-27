"""Numbers and tables for note 3 (joint sag, phase jump and frequency ramp certificate; voltage loop).

  python make_numbers.py && pdflatex main.tex && pdflatex main.tex
"""
import pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import paperlib

paperlib.write(HERE, ["joint", "jointSound", "vloopSound", "ieee"])
