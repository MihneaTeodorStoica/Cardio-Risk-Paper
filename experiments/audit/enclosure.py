# SPDX-License-Identifier: MIT
"""Closed interval arithmetic for the real-equation certificates."""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from functools import lru_cache

# Decimal ln and exp are correctly rounded to nearest, not directed.
# The two adjacent representable values enclose the real answer.
NEAREST = Context(prec=38)
DOWN = Context(prec=38, rounding=ROUND_FLOOR)
UP = Context(prec=38, rounding=ROUND_CEILING)
UNIT = Decimal('1e-14')


def lower(x):
    return DOWN.quantize(x, UNIT)


def upper(x):
    return UP.quantize(x, UNIT)


@lru_cache(maxsize=1024)
def _ln(x):
    return NEAREST.ln(x)


@lru_cache(maxsize=1024)
def _exp(x):
    return NEAREST.exp(x)


@dataclass(frozen=True, slots=True)
class Interval:
    lo: Decimal
    hi: Decimal

    def __post_init__(self):
        if not self.lo.is_finite() or not self.hi.is_finite() or self.lo > self.hi:
            raise ValueError('invalid interval endpoints')

    def __add__(self, other):
        b = enclose(other)
        return Interval(DOWN.add(self.lo, b.lo), UP.add(self.hi, b.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other):
        return self + (-enclose(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = enclose(other)
        if self.lo >= 0 and b.lo >= 0:
            return Interval(DOWN.multiply(self.lo, b.lo), UP.multiply(self.hi, b.hi))
        ends = ((self.lo, b.lo), (self.lo, b.hi), (self.hi, b.lo), (self.hi, b.hi))
        return Interval(min(DOWN.multiply(x, y) for x, y in ends), max(UP.multiply(x, y) for x, y in ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = enclose(other)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError('interval contains zero')
        return self * Interval(DOWN.divide(1, b.hi), UP.divide(1, b.lo))

    def ln(self):
        if self.lo <= 0:
            raise ValueError('logarithm needs positive bounds')
        return Interval(NEAREST.next_minus(_ln(self.lo)), NEAREST.next_plus(_ln(self.hi)))

    def exp(self):
        return Interval(NEAREST.next_minus(_exp(self.lo)), NEAREST.next_plus(_exp(self.hi)))

    def abs_min(self):
        return max(Decimal(0), self.lo, self.hi.copy_negate())

    def abs_max(self):
        return max(self.lo.copy_abs(), self.hi.copy_abs())


def enclose(value):
    if isinstance(value, Interval):
        return value
    x = Decimal(value)
    return Interval(x, x)
