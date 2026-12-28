"""Moved: every figure (site PNG, whitepaper and paper PDF) is now written by site2/make_figures.py, in grayscale.
This stub runs it so old instructions still work: python site/make_figs.py
"""
import pathlib, runpy
runpy.run_path(str(pathlib.Path(__file__).resolve().parents[1] / "site2" / "make_figures.py"), run_name="__main__")
