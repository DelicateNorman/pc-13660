# PC-13660 · Necessary conditions for drift near Euler shears

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Log](log.md) · [Recorded checks](check_output.txt)

The main results concern transverse gradients of smooth escaping trajectories, separation of particles for bounded-vorticity solutions, and a quantitative obstruction to traveling waves. A prescribed-velocity example reaches the transport scales while conserving scalar energy and distribution. General individual stability at a shear remains open here.

## Checks

Use Python with assertions enabled. The reference installation used Python 3.12.3, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
python3 -I submission/check.py
OPENBLAS_NUM_THREADS=1 python3 -I submission/replay.py
~~~

The first script tests algebra and inequalities exactly. The second tests independent geometric examples and quadrature. These checks supplement the proofs. The problem has no official machine checker.

To rebuild the manuscript with Pandoc and pdfLaTeX, use

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
