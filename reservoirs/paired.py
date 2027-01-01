"""Exact calculations for Figure 2. Run with Python 3 only, no third-party imports."""
from fractions import Fraction as F

Q, THETA = F(11, 2), F(1, 2)
N, T = 3, F(8)
K = Q - N + 1
CURVES = (
    ((F(0), Q), (F(2), F(5)), (T, THETA)),
    ((F(0), Q), (F(6), F(5, 2)), (T, THETA)),
)


def at(curve, t):
    """Value on a line segment, using exact rational interpolation."""
    for (a, x), (b, y) in zip(curve, curve[1:]):
        if a <= t <= b:
            return x + (y - x) * (t - a) / (b - a)
    raise ValueError("Time is outside the record")


def slopes(curve):
    return tuple((y - x) / (b - a)
                 for (a, x), (b, y) in zip(curve, curve[1:]))


def area(curve, floor=F(0)):
    """Integrate the positive part of rate minus floor segment by segment."""
    total = F(0)
    for (a, x), (b, y) in zip(curve, curve[1:]):
        lo, hi = sorted((x - floor, y - floor))
        if hi <= 0:
            continue
        if lo >= 0:
            total += (b - a) * (hi + lo) / 2
        else:
            total += (b - a) * hi**2 / (2 * (hi - lo))
    return total


def check_curves():
    limits = []
    for name, curve, expected in zip(("I", "II"), CURVES, (5, 4)):
        # Positive concave rates are log-concave. Both corners bend down.
        first, last = slopes(curve)
        assert 0 > first > last and at(curve, T) == THETA > 0
        assert at(curve, 0) == Q and at(curve, F(4)) == K == F(7, 2)
        A, L = area(curve), area(curve, K)
        assert (A, L) == (27, expected)
        upper = L + (A - L) / (1 - THETA)
        limits.append(upper)
        print(f"Record {name}. Release {A}, area {L}, strict upper limit {upper}.")

    # Two equal reservoirs each drain at rate h = max(1 - 2t/9, 0).
    # The first reservoir supplies the remaining rate g. Include every
    # change of slope so equality at the knots implies equality throughout.
    t0 = F(9, 2)
    times = sorted({t0, *(t for t, _ in CURVES[1])})
    small = tuple((t, max(0, 1 - t / t0)) for t in times)
    large = tuple((t, at(CURVES[1], t) - 2 * h) for t, h in small)
    assert slopes(large) == (F(-1, 18), F(-1, 2), F(-1))
    assert slopes(small) == (F(-2, 9), 0, 0)
    assert all(at(large, t) + 2 * at(small, t) == at(CURVES[1], t)
               for t in times)
    a, b = F(45), F(9, 4)
    assert area(small) == b and area(large) == a/2
    assert at(large, 0) == K and at(large, T) == 1 - area(large)/a == THETA
    # h^2 is the remaining fraction of each small reservoir. The rate g
    # is positive, concave and strictly decreasing. Its two endpoint
    # checks certify g >= fraction remaining by (6) on the whole interval.
    assert at(small, 0) == 1 and at(small, t0) == at(small, T) == 0
    total = a + 2*b
    assert limits == [49, 50] and limits[0] < total == F(99, 2) < limits[1]
    print("Total 49.5 excluded for I. Exact split for II passed (45, 2.25, 2.25).")


if __name__ == "__main__":
    check_curves()
