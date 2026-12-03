"""Base-B digits of positive powers using outward-rounded integer intervals."""

from functools import cache


def ceil_div(n: int, d: int) -> int:
    return -(-n // d)


@cache
def decimal_scale(places: int) -> int:
    return 10**places


def series_bounds(p: int, q: int, scale: int) -> tuple[int, int]:
    """Bound scale * 2 * atanh(p/q), for 0 <= p/q <= 1/3."""
    if p == 0:
        return 0, 0
    lower_power = scale * p // q
    upper_power = ceil_div(scale * p, q)
    lower_sum = upper_sum = 0
    p_squared, q_squared = p * p, q * q
    term = 1
    while upper_power > 2:
        lower_sum += 2 * lower_power // term
        upper_sum += ceil_div(2 * upper_power, term)
        lower_power = lower_power * p_squared // q_squared
        upper_power = ceil_div(upper_power * p_squared, q_squared)
        term += 2
    # The omitted positive terms are dominated by a geometric series.
    remainder = ceil_div(2 * upper_power * q_squared, term * (q_squared - p_squared))
    return lower_sum, upper_sum + remainder


@cache
def ln_bounds(n: int, places: int) -> tuple[int, int]:
    """Return integers enclosing 10**places * ln(n), with n >= 1."""
    exponent = n.bit_length() - 1
    power_of_two = 1 << exponent
    scale = decimal_scale(places)
    if n == 2:
        return series_bounds(1, 3, scale)
    lower, upper = series_bounds(n - power_of_two, n + power_of_two, scale)
    if exponent:
        ln2_lower, ln2_upper = ln_bounds(2, places)
        lower += exponent * ln2_lower
        upper += exponent * ln2_upper
    return lower, upper


@cache
def prime_exponents(n: int) -> dict[int, int]:
    """Factor the small power bases, never the potentially large prefix."""
    exponents = {}
    prime = 2
    while prime * prime <= n:
        while n % prime == 0:
            exponents[prime] = exponents.get(prime, 0) + 1
            n //= prime
        prime += 1
    if n > 1:
        exponents[n] = 1
    return exponents


def equal_power_boundary(a: int, e: int, q: int, base: int, shift: int) -> bool:
    """Decide a**e == q * base**shift without constructing either side."""
    left = prime_exponents(a)
    base_exponents = prime_exponents(base)
    for prime in left.keys() | base_exponents.keys():
        exponent = 0
        while q % prime == 0:
            q //= prime
            exponent += 1
        if e * left.get(prime, 0) != exponent + shift * base_exponents.get(prime, 0):
            return False
    return q == 1


class PowerDigits:
    """Certified positional digits of a**e, without expanding large powers."""

    def __init__(self, a: int, e: int, base: int) -> None:
        self.a, self.e, self.base = a, e, base
        self.guard_places = len(str(e)) + 8
        self.mantissa_intervals: dict[int, tuple[int, int]] = {}
        self.length = self._length()

    def _length(self) -> int:
        places = 32 + self.guard_places
        while True:
            a_lower, a_upper = ln_bounds(self.a, places)
            b_lower, b_upper = ln_bounds(self.base, places)
            lower = self.e * a_lower // b_upper
            upper = self.e * a_upper // b_lower
            if lower == upper:
                return lower + 1
            if upper == lower + 1 and equal_power_boundary(self.a, self.e, 1, self.base, upper):
                return upper + 1
            places *= 2

    def _log_mantissa(self, places: int) -> tuple[int, int]:
        if places not in self.mantissa_intervals:
            working_places = places + self.guard_places
            a_lower, a_upper = ln_bounds(self.a, working_places)
            b_lower, b_upper = ln_bounds(self.base, working_places)
            shift = self.length - 1
            scale = decimal_scale(self.guard_places)
            lower = (self.e * a_lower - shift * b_upper) // scale
            upper = ceil_div(self.e * a_upper - shift * b_lower, scale)
            self.mantissa_intervals[places] = lower, upper
        return self.mantissa_intervals[places]

    def compare_prefix_boundary(self, coefficient: int, width: int) -> int:
        """Compare a**e with coefficient * base**(length-width)."""
        places = 28 + len(str(coefficient))
        while True:
            mantissa_lower, mantissa_upper = self._log_mantissa(places)
            q_lower, q_upper = ln_bounds(coefficient, places)
            b_lower, b_upper = ln_bounds(self.base, places)
            boundary_lower = q_lower - (width - 1) * b_upper
            boundary_upper = q_upper - (width - 1) * b_lower
            if mantissa_upper < boundary_lower:
                return -1
            if mantissa_lower > boundary_upper:
                return 1
            if equal_power_boundary(self.a, self.e, coefficient, self.base, self.length - width):
                return 0
            places *= 2

    def has_prefix(self, prefix: int, width: int) -> bool:
        return (
            self.compare_prefix_boundary(prefix, width) >= 0
            and self.compare_prefix_boundary(prefix + 1, width) < 0
        )

    def leading(self, width: int) -> int:
        """Return the integer represented by the first width digits."""
        lower = self.base ** (width - 1)
        upper = lower * self.base
        while upper - lower > 1:
            middle = (lower + upper) // 2
            if self.compare_prefix_boundary(middle, width) >= 0:
                lower = middle
            else:
                upper = middle
        return lower
