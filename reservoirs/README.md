# An area formula for hidden storage in nonlinear reservoirs

Ibrahim Arnous · Hidden Storage Bounds 1.1.0

## Run the example

Use Python 3.12 in a fresh environment. From the folder containing this file, run

```bash
python -m pip install -r requirements.txt
python check.py
python figure.py
```

The scripts use the formulas in the note. They require no observations or external data. Run Python with assertions enabled. The file [reference-output.txt](reference-output.txt) gives the expected console output. The last few digits of floating-point values can vary by platform.

![The area above each threshold determines the reduction in the upper limit](reservoirs.svg)

[Figure 1 (PDF)](reservoirs.pdf) · [Text description](figure-description.txt) · [Checks](check.py) · [Plotting script](figure.py)

## Reading Figure 1

The combined rate decreases linearly from 3 to 0.5 in one minute. The collected volume is 1.75. Each full reservoir supplies at least one unit per minute. With two reservoirs, neither can supply more than two. With three, none can supply more than one. This determines the two horizontal lines in the figure.

| Observations and assumptions | Area above the threshold | Possible total initial volume |
| --- | ---: | --- |
| Final readings alone | — | 1.75 < C < 3.50 |
| Full record, two reservoirs | 0.2 | 1.75 < C < 3.30 |
| Full record, three reservoirs | 0.8 | 1.75 < C < 2.70 |
| Two reservoirs with at least one volume unit each, either observation | 0.2 for the full record | 2.00 ≤ C ≤ 2.50 |

The last row adds a minimum initial volume. When only a lower bound of two on the count is known, the two-reservoir interval is exact because the intervals shrink as the count rises.

## What the checks cover

- Exact rational arithmetic checks the example and the closed interval when each of two reservoirs starts with at least one volume unit.
- For two unit linear reservoirs the total flow is 2 exp(−t). At time log 4, the upper limit changes from 3 to 2 + log 2. A separate inverse-time example shows why the final-time inequality can be loose outside the log-concave class.
- The program samples 1,728 full-record constructions below the unit rate, 243 constructions for the final readings and 384 constructions at or above the unit rate, including 96 at equality. It also checks 156 upper limits across different counts.

These computations test particular constructions on time grids. The proof in the note establishes the continuous-time result.

## Citation

Ibrahim Arnous (2027). *Hidden Storage Bounds*, version 1.1.0. [Source repository](https://github.com/IARNOUS/hidden-storage-bounds/tree/main/reservoirs).
