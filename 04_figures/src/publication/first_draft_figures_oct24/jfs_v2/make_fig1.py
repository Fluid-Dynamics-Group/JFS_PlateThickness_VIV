"""Fig. 1 of the paper.

The Fig. 1 used in the manuscript (fig1_schematic_mesh_vorticity_tip.pdf, 13.22 x 5.40 in)
is built by ../make_fig1_composite.py; this wrapper runs it so that make_fig1..6.py
build every figure. Output: ../fig1_schematic_mesh_vorticity_tip.{png,pdf}.
(make_fig1_restyled_20261108_not_in_paper.py is a later restyle that the paper does not use.)
"""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(HERE, "..", "make_fig1_composite.py")
os.chdir(os.path.dirname(src)); sys.path.insert(0, os.path.dirname(src))
runpy.run_path(src, run_name="__main__")
