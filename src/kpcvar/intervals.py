"""MIC measurements as intervals, because most of them are not point values.

A panel only reports what it can see. ">64" means the true MIC is somewhere
above 64, and "<=0.06" that it is somewhere below 0.06; treating either as the
number printed is a measurement that was never made. Every value here is kept
as the interval it actually asserts, in log2 mg/L.
"""

from __future__ import annotations

import math
import re

BOUND = re.compile(r"^\s*([><≥≤=]{0,2})\s*([\d.,]+)")


def parse_interval(raw: str) -> tuple[float, float] | None:
    """Return (low, high) in log2 mg/L, with infinities for an open end."""
    text = raw.replace(" ", "").replace(",", ".")
    # A combination is printed as "4/4": the first number is the active agent.
    text = text.split("/")[0]
    match = BOUND.match(text)
    if not match:
        return None
    sign, number = match.group(1), match.group(2)
    try:
        value = math.log2(float(number))
    except (ValueError, OverflowError):
        return None
    if sign in (">", "≥", ">="):
        # ">" is strictly greater and "≥" is at least; the difference is less
        # than the width of one dilution, so both become a lower bound.
        return (value, math.inf)
    if sign in ("<", "≤", "<="):
        return (-math.inf, value)
    return (value, value)


def is_censored(interval: tuple[float, float]) -> bool:
    return math.isinf(interval[0]) or math.isinf(interval[1])


def combine(intervals: list[tuple[float, float]]) -> tuple[float, float] | None:
    """One interval per variant, from everything the papers report about it.

    The intersection is used when the reports are compatible, because that is
    the strongest statement they jointly support. When they contradict each
    other the intersection is empty, and the median of each end is used
    instead, which keeps the disagreement visible as a wide interval rather
    than resolving it by fiat.
    """
    if not intervals:
        return None
    low = max(i[0] for i in intervals)
    high = min(i[1] for i in intervals)
    if low <= high:
        return (low, high)
    lows = sorted(i[0] for i in intervals)
    highs = sorted(i[1] for i in intervals)
    middle = len(intervals) // 2
    low, high = lows[middle], highs[middle]
    return (min(low, high), max(low, high))


def interval_error(prediction: float, interval: tuple[float, float]) -> float:
    """Distance from the prediction to the interval, zero if it falls inside.

    A prediction of 9 against a measurement of ">8" is not an error of any
    size: the measurement is consistent with 9.
    """
    low, high = interval
    if low <= prediction <= high:
        return 0.0
    return low - prediction if prediction < low else prediction - high
