# Periodic disks in the elliptic sawtooth map

Run `python -B verify.py` from the directory containing this file. Leave assertions enabled. Tested with Python 3.14.2, python-flint 0.9.0 and SymPy 1.14.0. No network access is required.

The parity check derives the even Euler factor, checks 1,024 coefficients and evaluates the real residue symbolically. The 312-cell bound, first residue, adaptive satellite box and 440 by 440 area sum use enclosing arithmetic. The grid uses even subdivisions to keep the two formulas separate at b/N = 1/2. If the offset denominator may vanish, the cell contributes zero to the integral. In the separate existence test an inconclusive cell is subdivided. The final assertion requires a contribution above 0.00035148. The separate 67-word test includes the boundary case N = 2, b = 1, where the right extreme starts block B. The optional, separate margin experiment uses NumPy 2.5.5 and CuPy 14.2.0 with CUDA 12. Run python -B census.py --gpu --count 131072 --steps 10000000 to reproduce the recorded double precision experiment on a suitable GPU. Its output can vary with hardware. A small CPU pilot runs with python -B census.py. Neither simulation enters the proof.

Open inequalities pass only when the enclosing balls separate. Reported margins and estimated roots in the console are rounded for display. The program exits with an error on a failed check.
