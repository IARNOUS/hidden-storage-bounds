# Hidden Storage Bounds

Reproducible calculations for *An area formula for hidden storage in nonlinear reservoirs* by Ibrahim Arnous.

A single meter records the combined outflow of several reservoirs. How much does keeping the whole curve tell us about their initial volume? In the example below, the last rate and collected volume give an upper limit of 3.5. For three reservoirs the shaded area moves the start of the line from 0 to 0.8. Its intercept falls to 2.7. Every initial volume strictly between 1.75 and 2.7 can produce the observed curve under the stated calibration.

![A shaded area of 0.8 on the time plot moves the starting point of the rate against volume line, reducing the upper limit from 3.5 to 2.7](reservoirs/reservoirs.svg)

[Download the reservoir code (ZIP)](https://github.com/IARNOUS/hidden-storage-bounds/raw/main/reservoirs/Nonlinear_Reservoirs_Code.zip) · [Read the code and examples](reservoirs/) · [Figure 1 (PDF)](reservoirs/reservoirs.pdf)

## Can identical readings hide different amounts?

The next two records agree on the starting rate, final rate, elapsed time and volume released. Both cross 3.5 at time 4. The area above 3.5 is one unit larger for record I. That difference rules out an initial volume of 49.5 for I, while the three volumes 45, 2.25 and 2.25 produce record II with the rates given in the [worked example](reservoirs/#what-the-intermediate-rates-tell-us).

![Two three-reservoir records with strict upper limits of 49 and 50](reservoirs/two-records.svg)

[Figure 2 (PDF)](reservoirs/two-records.pdf) · [Exact calculation](reservoirs/paired.py) · [Classical mixture bounds](reservoirs/#connection-with-classical-mixture-bounds)

## Reproduce the note

From a clone of this repository, run the following commands in a fresh Python 3.12 environment. If you downloaded the ZIP, open its extracted folder and skip the first line.

```bash
cd reservoirs
python -m pip install -r requirements.txt
python check.py
python figure.py
```

The checks use exact fractions for the areas and limits in both examples. They also test when checking the endpoints suffices and sample the general constructions on time grids. Compare the output with the [reference run](reservoirs/reference-output.txt). The plotting script writes the PDF and SVG versions of both figures. No external dataset is required.

## Citation

Ibrahim Arnous (2027). *Hidden Storage Bounds*, version 1.3.0. Research software for *An area formula for hidden storage in nonlinear reservoirs*. [GitHub](https://github.com/IARNOUS/hidden-storage-bounds/tree/main/reservoirs) · [Citation metadata](CITATION.cff)

## Earlier network experiments

Version 1.0.0 studies a different measurement protocol involving a pump and a pressure reservoir. The [network guide](NETWORKS.md) documents the original commands, simulations and reference data. The root-level `reproduce.py` and `requirements.txt` belong to those experiments.
