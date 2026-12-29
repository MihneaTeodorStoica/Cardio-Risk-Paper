# SPDX-License-Identifier: MIT
"""Raw reference versus a possibly rounded approximation, in percentage points."""

from decimal import Decimal, ROUND_CEILING


def effective_cut(cut, step):
    """The first raw score which displays at or above the cut (decimal half up)."""
    if not step:
        return cut
    return ((cut / step).to_integral_value(rounding=ROUND_CEILING) - Decimal('0.5')) * step


def guard(cut, step, error):
    """The two sides agree below left (strict) or at or above right (inclusive)."""
    boundary = effective_cut(cut, step)
    return min(cut, boundary - error), max(cut, boundary + error)
