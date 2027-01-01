# Earlier network experiments

Reproducible calculations for *Sharp bounds on hidden storage in complex networks with nonlinear flow* by Ibrahim Arnous.

How much storage could remain hidden in a network when the pump and reservoir almost balance? The experiment measures the fluid released from storage, swaps the two ports after a reset, and measures again.

![Two opposite pump experiments and the range of possible storage fractions](reference/graphical-abstract.png)

The two runs give a combined volume $S$, a larger terminal pressure drop $M$, and a combined residual release rate $r$. A known upper bound $B$ on resistance from either port to every junction gives two summaries

$$L=S/M, \qquad \theta=Br/M.$$

For fixed pump rate and resistance bound, when only these two summaries are kept and the observation time may vary, the possible total storage coefficients are exactly $[L,L/(1-\theta))$ for $0<\theta<1$ and $[L,\infty)$ for $\theta\geq1$. Exact balance gives $C=L$. Individual readings or a known observation time can carry additional information.

## Reproduce the paper

Use Python 3.12 in a fresh virtual environment. From the repository root, run

```bash
python -m pip install -r requirements.txt
python reproduce.py
```

The runner integrates the two experiments independently, regenerates the figures, checks the bounds and compares all ten CSV files against [the numerical reference data](reference). It prints Table 1 at the end. The generated files go to `build/`, leaving the reference files unchanged. The results are numerical simulations in dimensionless units.

## Table 1

The nine-junction network has total storage 20. Each stopping time is the first sampled time when the upper bound is at most 1.05 times the lower bound. Accounting for parallel paths lowers the resistance bound and allows an earlier stop in all three examples.

| Flow law | Stop using paths | Stop using effective resistance | Lower at 60 | Upper using paths at 60 | Upper using effective resistance at 60 |
|---|---:|---:|---:|---:|---:|
| Linear | 94.00 | 75.25 | 19.435 | 26.709 | 21.695 |
| Quadratic blend | 83.00 | 67.75 | 19.763 | 24.797 | 21.427 |
| Cubic blend | 57.50 | 48.33 | 19.982 | 20.724 | 20.260 |

The runner rounds the lower endpoint down and the upper endpoints up to three decimal places. See [Table 1](reference/table1.csv) and [the unrounded comparisons](reference/comparison.csv).

## Where to look

| Question | Code | Numerical output |
|---|---|---|
| How are the pump experiments simulated? | [experiment.py](src/experiment.py) | [Summary](reference/summary.csv) |
| Can different networks give the same two summaries? | [sharpness.py](src/sharpness.py) | [Matched examples](reference/matched.csv) and [715 parameter pairs](reference/family.csv) |
| How does a weakly connected store affect the estimate? | [plots.py](src/plots.py) | [Weak branch](reference/leaf.csv) |
| Do the inequalities hold on other sample networks? | [check.py](src/check.py) | [24 additional graphs](reference/additional_checks.csv) |
| How are the plots made? | [plots.py](src/plots.py) and [graphical_abstract.py](src/graphical_abstract.py) | PDF and SVG files in `build/figures/` |

See the [data guide](reference/README.md) for columns, units and solver checks. The tests support reproducibility. The exact interval follows from the analytical construction in the paper.

## Citation

Ibrahim Arnous. *Hidden Storage Bounds*. Version 1.0.0. Research software. [GitHub](https://github.com/IARNOUS/hidden-storage-bounds).

The [version 1.0.0 citation metadata](https://github.com/IARNOUS/hidden-storage-bounds/blob/46f3b351e49cead562223a1822e1a58ff54ebda2/CITATION.cff) accompanies the original network calculations. Include the commit identifier when citing a particular computation.
