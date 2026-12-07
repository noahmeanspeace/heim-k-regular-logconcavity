"""Exact rational checks for the Fourier estimates in manuscript.tex.

Run with Python 3.8+ and no packages. Output is deterministic JSON.
All square-root comparisons below are between nonnegative quantities.
"""
from fractions import Fraction as Q
from math import factorial
import json


def exp_upper_negative(x):
    """For x >= 0, upper-bound exp(-x) by a reciprocal Taylor sum."""
    return 1 / sum(x**j / factorial(j) for j in range(25))


def gaussian_tail(c, b):
    """An upper bound for the integral of y^2 exp(-c*y^2) from b to infinity."""
    return exp_upper_negative(c*b*b) * (b/(2*c) + 1/(4*c*c*b))


def check(condition, description):
    if not condition:
        raise ArithmeticError(description)


def verify():
    t0, a0 = Q(1, 54), Q(5, 3)
    u, v = Q(5, 4), Q(19, 10)
    small, large = Q(99, 100), Q(101, 100)
    check(a0 / 4860 == t0*t0, "entry into the analytic range")
    check(a0*a0*t0*v**6 < Q(157, 100)**2, "phase through y=1.9")
    check(1 - a0*a0*t0*u**6/2 >= Q(8, 9), "cosine through y=1.25")
    check(v*v*t0 <= Q(1, 4), "core ends before theta=t/2")
    check(1 - (2*t0)**2 / 12 >= small, "small-angle cosine")
    check(1 / (1 - t0*t0/12) <= large, "small-argument hyperbolic cosine")

    first_c, second_c = Q(3, 4), Q(9, 20)
    third_d, fourth_d = Q(21, 50), Q(18, 25)
    check(small/(large+Q(1, 4))-Q(1, 30) >= first_c, "loss through t/2")
    check(small/(large+1)-Q(1, 30) >= second_c, "loss through t")
    check(small/(large+1)-Q(2, 30) >= third_d, "loss after t")
    check(4*small/(large+4)-Q(2, 30) >= fourth_d, "loss after 2t")

    central = small * Q(8, 9) * sum(
        (-a0)**j * u**(2*j+3) / (factorial(j)*(2*j+3))
        for j in range(8)
    )
    b2 = Q(18, 5)
    check(b2*b2 <= Q(54, 4), "second Gaussian lower limit")
    check(third_d*54 > Q(3, 2) and fourth_d*54 > Q(9, 2),
          "decrease of s^alpha exp(-d*s) for s>=54")
    upper = [
        gaussian_tail(first_c, v),
        gaussian_tail(second_c, b2),
        Q(8, 3)*54**2*exp_upper_negative(54*third_d),
        11*54**5*exp_upper_negative(54*fourth_d),
    ]
    lower_target = Q(14, 100)
    limits = [Q(102, 1000), Q(15, 1000), Q(1, 1000), Q(1, 1000)]
    check(central > lower_target, "central positive contribution")
    for i, (bound, limit) in enumerate(zip(upper, limits), 1):
        check(bound < limit, "outer arc " + str(i))
    margin = lower_target - sum(limits)
    check(margin > 0, "strict positivity")
    return {
        "analytic_n_min": 4860,
        "arithmetic": "exact fractions",
        "normalized_half_integral": "2*t^(-9/2) times integral_0^pi (1-cos(theta))*Re(phi) dtheta",
        "core_lower_fraction": str(central),
        "tail_upper_fractions": [str(x) for x in upper],
        "reported_core_lower": str(lower_target),
        "reported_tail_upper": [str(x) for x in limits],
        "reported_margin_lower": str(margin),
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
