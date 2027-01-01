# An area formula for hidden storage in nonlinear reservoirs

Ibrahim Arnous · Hidden Storage Bounds 1.3.0

## Run the example

Use Python 3.12 in a fresh environment. From the folder containing this file, run

```bash
python -m pip install -r requirements.txt
python check.py
python figure.py
```

The scripts use the formulas in the note. They require no observations or external data. Run Python with assertions enabled. The file [reference-output.txt](reference-output.txt) gives the expected console output. The last few digits of floating-point values can vary by platform.

![The area of 0.8 above the single-reservoir rate limit moves the start of the line. The two lines intersect the volume axis at 3.5 and 2.7.](reservoirs.svg)

[Figure 1 (PDF)](reservoirs.pdf) · [Figure 2 (PDF)](two-records.pdf) · [Text descriptions](figure-description.txt) · [Checks](check.py) · [Plotting script](figure.py)

## Reading Figure 1

**Panel (a).** Three full reservoirs drain through one meter. Each reservoir's rate is at least the fraction of its initial volume still inside, in calibrated units. Each rate starts at one or higher. The total starts at three, so each rate starts at one and can only fall. Any flow above one must include a contribution from the other two reservoirs, whichever one we pick. The measured rate is q(t) = 3 − 5t/2 for one minute. The shaded triangle has area 0.8.

**Panel (b).** The same rate plotted against the volume released is q = √(9 − 5z). The final reading is (A, θ) = (1.75, 0.5). Draw a line through that point and (s, 1). Its horizontal intercept is

$$
U(s)=s+\frac{A-s}{1-\theta}.
$$

With the final readings alone, set s = 0. With the full record, set s = 0.8. The open circles show strict upper limits on initial volume. The measured rate starts at three. The lines start at one because of the calibration.

| Observations and assumptions | Area above the threshold | Possible total initial volume |
| --- | ---: | --- |
| Final readings alone | — | 1.75 < C < 3.50 |
| Full record, two reservoirs | 0.2 | 1.75 < C < 3.30 |
| Full record, three reservoirs | 0.8 | 1.75 < C < 2.70 |
| Two reservoirs with at least one volume unit each, either observation | 0.2 for the full record | 2.00 ≤ C ≤ 2.50 |

The two-reservoir rows use the same observed curve. One reservoir can then start as high as two, leaving a smaller area of 0.2 above this threshold. The last row adds a minimum initial volume. When only a lower bound of two on the count is known, the two-reservoir interval is exact because the intervals shrink as the count rises.

## What the intermediate rates tell us

Two records for three reservoirs start at 5.5, cross the same threshold of 3.5 at time 4 and end at 0.5 at time 8. Both release 27 units. Connect each record's start, bend and end with straight segments. Both curves are positive, decreasing and concave, so they satisfy the log-concavity hypothesis.

![Record I has an extra unit of area above the threshold, although both records have the same total area](two-records.svg)

| Record | Bend (time, rate) | Area above 3.5 | Exact range of initial volume |
| --- | --- | ---: | --- |
| I | (2, 5) | 5 | 27 < C < 49 |
| II | (6, 2.5) | 4 | 27 < C < 50 |

The final rate and volume alone give the same upper limit of 54 for both records. With the full record, the upper limit is 54 minus the area above 3.5. At 49.5 units, the first record is impossible. For the second, start two reservoirs with 2.25 units each and give each the rate h(t) = max(1 − 2t/9, 0). Both empty at time 4.5. Their remaining fractions are h(t)².

Start the third reservoir with 45 units. Its rate q(t) − 2h(t) has slopes −1/18, −1/2 and −1 on the intervals separated by times 4.5 and 6. It releases 22.5 units and ends half full at rate 0.5. Its rate is concave, strictly decreasing and satisfies the endpoint test. The three initial volumes sum to 49.5. Run the following command to check the arithmetic with exact fractions.

    python paired.py

## Connection with classical mixture bounds

Divide each rate by its initial value and view the result as a survival curve. The combined rate divided by Q is a mixture of these curves with weights equal to the individual shares of the initial flow. To maximize the contribution of a component of weight Kₙ/Q, the classical trimming bound assigns that component the longest durations. In flow units its contribution at time t is min(q(t), Kₙ). The other reservoirs must therefore release at least the area above Kₙ.

This argument gives the bound for a mixture. A draining reservoir with a strictly increasing law cannot sustain the flat beginning of that extremal rate. Equation (7) replaces the constant ceiling with a gently declining one and keeps the observed sum unchanged. The proof checks that the individual rates obey the calibration and realizes every interior total.

See J. L. Horowitz and C. F. Manski, [Identification and Robustness with Contaminated and Corrupted Data](https://doi.org/10.2307/2951627), *Econometrica* 63 (1995), 281–302, Corollary 4.1.

## Why the endpoints suffice

For a reservoir of initial volume a, let u be the volume it has released. Its remaining fraction is the straight line 1 − u/a. If its rate h is log-concave in time while positive, the slope of h against u is the time derivative of log h. That slope cannot increase, so the rate curve is concave. The gap above the straight line takes its minimum at an endpoint. This test uses each reservoir's own release.

Plotting rate against cumulative volume goes back at least to [Arps (1945), equation (4)](https://doi.org/10.2118/945228-G). Exponential decline gives a straight measured line. Here the comparison lines use the calibration and the area forced by the other reservoirs. For the concavity criterion see [Bobkov (1996)](https://doi.org/10.1214/aop/1042644706) and [Saumard and Wellner (2014), Proposition 2.22(c)](https://doi.org/10.1214/14-SS107).

## What the checks cover

- [The two records](paired.py) are checked by exact integration on each line segment, including the area above the threshold and the three individual rates for record II.
- Exact rational arithmetic checks the area, the relation between flow and volume, both intercepts and the closed interval when each of two reservoirs starts with at least one volume unit.
- Four examples check the slope and endpoint argument, including a curve with a corner and one that reaches zero. An inverse-time decline checks that the curvature can reverse outside the hypothesis.
- For two unit linear reservoirs the total flow is 2 exp(−t). At time log 4, the upper limit changes from 3 to 2 + log 2. A separate inverse-time example shows why the final-time inequality can be loose outside the log-concave class.
- The program samples 1,728 full-record constructions below the unit rate, 243 constructions for the final readings and 384 constructions at or above the unit rate, including 96 at equality. It also checks 156 upper limits across different counts.

These computations test particular constructions on time grids. The proof in the note establishes the continuous-time result.

## Citation

Ibrahim Arnous (2027). *Hidden Storage Bounds*, version 1.3.0. [Source repository](https://github.com/IARNOUS/hidden-storage-bounds/tree/main/reservoirs).
