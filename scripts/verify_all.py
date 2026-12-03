#!/usr/bin/env python3
"""Reproduce the finite computations and Table 1 using Python's standard library."""

from collections.abc import Iterator
from math import comb, isqrt, log10

from certified_digits import PowerDigits, ceil_div, ln_bounds


Digits = tuple[int, ...]
Candidate = tuple[Digits, int, int]

PURE_SMALL = [(6, (2, 4), 16), (8, (3, 3), 27)]
DECIMAL_EXPONENT = 2**64
DECIMAL_LENGTH = 12_893_720_785_186_194_484
DECIMAL_LEADING_50 = "52439099532280914772702834850158397883780589087094"
DECIMAL_TRAILING_20 = 92_256_259_918_212_890_625
DECIMAL_HIT = ((5, 2, 4, 3), DECIMAL_EXPONENT, DECIMAL_LENGTH)

# Base: enumerated tuples (r=2, 3, 4, 5), Table 1 r=3 length, and
# the guaranteed bound coefficient in hundredths of 10**499.
TABLE = {
    2: ((0, 0, 0, 0), "0", None),
    3: ((1, 1, 1, 1), "3", 630),
    4: ((4, 8, 16, 16), "22", 500),
    5: ((9, 27, 81, 45), "221", 430),
    6: ((16, 64, 232, 96), "2,808", 386),
    7: ((25, 125, 455, 155), "42,961", 356),
    8: ((36, 216, 750, 216), "770,660", 333),
    9: ((49, 343, 1155, 287), "1.59e7", 315),
    10: ((64, 512, 1648, 368), "3.70e8", 301),
    11: ((81, 729, 2169, 450), "9.60e9", 289),
    12: ((100, 1000, 2750, 540), "2.75e11", 278),
    13: ((121, 1331, 3410, 638), "8.64e12", 270),
    14: ((144, 1728, 4164, 744), "2.94e14", 262),
    15: ((169, 2197, 5018, 858), "1.08e16", 255),
    16: ((196, 2744, 5978, 980), "4.28e17", 250),
}


def positional_value(digits: Digits, base: int) -> int:
    value = 0
    for digit in digits:
        value = value * base + digit
    return value


def capped_power(base: int, exponent: int, limit: int) -> int | None:
    """Return base**exponent if it is at most limit, for base >= 2."""
    if exponent >= limit.bit_length():
        return None
    value = base**exponent
    return value if value <= limit else None


def pure_towers(digits: range, height: int, limit: int) -> Iterator[tuple[Digits, int]]:
    """Enumerate pure towers of a fixed height by prepending digits."""
    if height == 1:
        for digit in digits:
            if digit > limit:
                break
            yield (digit,), digit
        return
    for suffix, exponent in pure_towers(digits, height - 1, limit):
        for digit in digits:
            value = capped_power(digit, exponent, limit)
            if value is None:
                break
            yield (digit,) + suffix, value


def verify_pure() -> None:
    base = 2**4095 - 1
    assert base.bit_length() == 4095 and len(str(base)) == 1233
    assert 4 * base**2 + 8 * base + 4 == 4 ** (8**4)
    # The height-four example is verified through its polynomial identity.
    assert tuple(8 * comb(3, j) for j in range(4)) == (8, 24, 24, 8)
    for leading, multiplier, expected_base, expected_value in (
        (2, 2, 6, 16), (3, 1, 8, 27), (2, 3, 29, 64), (4, 1, 63, 256)
    ):
        second = leading * multiplier
        base = leading ** (second - 1) - multiplier
        assert base == expected_base and base > max(leading, second)
        assert leading**second == positional_value((leading, second), base) == expected_value

    # Together with 2**(B**k) >= B**(k+1) at B=16 and 36 for
    # these k and larger, the initial comparisons exclude higher heights.
    assert 2**16 == 16**4 and 16**4 >= 4 * 5
    assert 2**65536 > 36**5 and 36**5 >= 6 * 6
    solutions = []
    survivor_counts = []
    for base in range(3, 37):
        for height in (2, 3, 4):
            survivors = 0
            for digits, value in pure_towers(range(2, base), height, base**height - 1):
                survivors += 1
                if value == positional_value(digits, base):
                    solutions.append((base, digits, value))
            if base == 16 and height <= 3:
                survivor_counts.append(survivors)
    assert solutions == PURE_SMALL + [(29, (2, 6), 64)], solutions
    all_tuples = 14**2 + 14**3
    assert (all_tuples, survivor_counts) == (2940, [25, 8])
    assert f"{100 * (all_tuples - sum(survivor_counts)) / all_tuples:.2f}" == "98.88"
    print("Case A: 24_6 and 33_8 through base 16; 33 of 2,940 tuples survive at B=16 (98.88% pruned).")
    print("Case A: no pure solutions of length >= 3 through base 36.")


def integer_cube_root(n: int) -> int:
    estimate = 1 << ((n.bit_length() + 2) // 3)
    while True:
        next_estimate = (2 * estimate + n // estimate**2) // 3
        if next_estimate >= estimate:
            return estimate
        estimate = next_estimate


def verify_reverse_searches() -> None:
    for height, expected_count in ((3, 49_950), (4, 5_994)):
        count = 0
        for tail, exponent in pure_towers(range(2, 1001), height - 1, 1000):
            for leading in range(2, 1001):
                count += 1
                value = leading**exponent
                # Valid lower digits force B**(k-1) <= N/d1 < (B+1)**(k-1).
                quotient = value // leading
                base = isqrt(quotient) if height == 3 else integer_cube_root(quotient)
                digits = (leading,) + tail
                assert base <= max(digits) or positional_value(digits, base) != value, (base, digits)
        assert count == expected_count, (height, count)
        print(f"Reverse search k={height}: {count:,} tuples, no solutions.")


def tails_below_cutoff(base: int, cutoff: int) -> Iterator[tuple[Digits, int]]:
    def extend(suffix: Digits, exponent: int) -> Iterator[tuple[Digits, int]]:
        yield suffix, exponent
        for digit in range(2, base):
            value = capped_power(digit, exponent, cutoff)
            if value is None:
                break
            yield from extend((digit,) + suffix, value)

    for digit in range(2, min(base, cutoff + 1)):
        yield from extend((digit,), digit)


def tail_is_one(power: PowerDigits, prefix_length: int) -> bool:
    first = prefix_length + 1
    if power.leading(first) % power.base == 1:
        return True
    # A nonempty tower is zero exactly when its initial run of zeros is odd.
    width = first + 1
    while width <= power.length and power.leading(width) % power.base == 0:
        width += 1
    return (width - first - 1) % 2 == 1


def search_absorptive(
    base: int, cutoff: int
) -> tuple[tuple[int, ...], int, list[Candidate], list[Candidate]]:
    counts = [0] * 4
    max_length_at_three = 0
    matches = []
    solutions = []
    for suffix, exponent in tails_below_cutoff(base, cutoff):
        height = len(suffix) + 1
        assert 2 <= height <= 5, height
        for first in range(2, base):
            counts[height - 2] += 1
            digits = (first,) + suffix
            power = PowerDigits(first, exponent, base)
            if height == 3:
                max_length_at_three = max(max_length_at_three, power.length)
            if power.length <= height or not power.has_prefix(positional_value(digits, base), height):
                continue
            match = (digits, exponent, power.length)
            matches.append(match)
            if tail_is_one(power, height):
                solutions.append(match)
    return tuple(counts), max_length_at_three, matches, solutions


def table_length(value: int) -> str:
    if value < 10_000_000:
        return f"{value:,}"
    exponent = len(str(value)) - 1
    scale = 10 ** (exponent - 2)
    rounded = (2 * value + scale) // (2 * scale)
    if rounded == 1000:
        rounded, exponent = 100, exponent + 1
    return f"{rounded // 100}.{rounded % 100:02}e{exponent}"


def guaranteed_coefficient(base: int) -> int:
    """Floor 1000 log_B(2), i.e. the manuscript's downward rounding."""
    if base & (base - 1) == 0:
        return 1000 // (base.bit_length() - 1)
    a_lower, a_upper = ln_bounds(2, 50)
    b_lower, b_upper = ln_bounds(base, 50)
    lower, upper = 1000 * a_lower // b_upper, 1000 * a_upper // b_lower
    assert lower == upper
    return lower


def verify_table_and_decimal() -> None:
    assert 2**65536 > 10**1000
    print("\nTable 1 (E2 <= 10^500):")
    print(" B | pure k bound | pure solutions | max k (r=3) | guaranteed k | Case B | candidates")
    for base, (expected_counts, expected_max, expected_guarantee) in TABLE.items():
        counts, max_length, _, solutions = search_absorptive(base, 10**500)
        assert counts == expected_counts, (base, counts)
        assert table_length(max_length) == expected_max, (base, max_length)
        if expected_guarantee is None:
            guaranteed = "all k"
        else:
            coefficient = guaranteed_coefficient(base)
            assert coefficient == expected_guarantee, base
            guaranteed = f"{coefficient // 100}.{coefficient % 100:02}e499"
            assert max_length == PowerDigits(base - 1, (base - 1) ** (base - 1), base).length
        assert solutions == ([DECIMAL_HIT] if base == 10 else []), (base, solutions)
        pure = {6: "24_6", 8: "33_8"}.get(base, "0")
        absorptive = "1 (5^(2^64))" if solutions else "0"
        print(f"{base:2} | {0 if base == 2 else 3:12} | {pure:14} | {expected_max:11} | "
              f"{guaranteed:12} | {absorptive:12} | {sum(counts):,}")

    counts, _, matches, solutions = search_absorptive(10, 10**1000)
    assert counts == (64, 512, 1848, 424) and sum(counts) == 2848 and sum(counts[2:]) == 2272
    assert sorted(matches) == [((3, 4, 3), 64, 31), DECIMAL_HIT], matches
    assert solutions == [DECIMAL_HIT]
    assert DECIMAL_EXPONENT == 18_446_744_073_709_551_616

    power = PowerDigits(5, DECIMAL_EXPONENT, 10)
    assert power.length == DECIMAL_LENGTH
    leading_50 = power.leading(50)
    assert str(leading_50) == DECIMAL_LEADING_50
    leading_91 = str(power.leading(91))
    assert leading_91[:7] == "5243909" and leading_91[88:91] == "006"
    assert pow(5, DECIMAL_EXPONENT, 10**20) == DECIMAL_TRAILING_20
    a_lower, a_upper = ln_bounds(2, 1000)
    b_lower, b_upper = ln_bounds(10, 1000)
    complement_lower = DECIMAL_EXPONENT - ceil_div(DECIMAL_EXPONENT * a_upper, b_lower)
    complement_upper = DECIMAL_EXPONENT - ceil_div(DECIMAL_EXPONENT * a_lower, b_upper)
    assert complement_lower == complement_upper == DECIMAL_LENGTH - 1
    complement_shift = DECIMAL_EXPONENT - (DECIMAL_LENGTH - 50)
    scaled_lower = complement_shift * b_lower - DECIMAL_EXPONENT * a_upper
    scaled_upper = complement_shift * b_upper - DECIMAL_EXPONENT * a_lower
    assert ln_bounds(leading_50, 1000)[1] <= scaled_lower
    assert scaled_upper < ln_bounds(leading_50 + 1, 1000)[0]
    print("\nBase 10 (E2 <= 10^1000): 2,848 tuples; only 5^(2^64) is a solution.")
    print(f"Digit count: {power.length:,}. Leading 50: {DECIMAL_LEADING_50}.")
    print(f"Trailing 20: {DECIMAL_TRAILING_20:020}; digits 89-91: {leading_91[88:91]}.")


def verify_boundary_cases() -> None:
    power = PowerDigits(2, 65536, 4)
    assert power.length == 32769 and power.leading(3) == 4**2
    power = PowerDigits(4, 4, 8)
    assert power.length == 3 and power.leading(2) == 32
    assert power.has_prefix(32, 2) and not power.has_prefix(31, 2)


def verify_model_values() -> None:
    # These are numerical evaluations of model bounds, not digit certificates.
    upper = (8 / 11) * (1 - log10(2))
    heights_five_up = upper * (8 / 10) ** 3
    assert (f"{upper:.3f}", f"{heights_five_up:.2f}") == ("0.508", "0.26")
    print(f"Stationary model bounds for B=10: {upper:.3f} overall; {heights_five_up:.2f} for r >= 5.")


def main() -> None:
    if not __debug__:
        raise SystemExit("Run Python without -O so the verification assertions are enabled.")
    verify_pure()
    verify_reverse_searches()
    verify_boundary_cases()
    verify_table_and_decimal()
    verify_model_values()
    print("All assertions passed.")


if __name__ == "__main__":
    main()
