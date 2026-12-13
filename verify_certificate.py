"""Replay the rational Schur bounds in Proof.md, section 4."""

import json
from fractions import Fraction
from math import isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


POLE = Fraction(19, 50)
SCALE = 10**9
GRID = 600
HAT_INTERVALS = 48
LAST_ORDER = 120
PI_LOWER = Fraction(314159, 100000)
ENDPOINTS = tuple(map(Fraction, range(1, 10))) + (
    Fraction(19, 2), Fraction(49, 5), Fraction(10), Fraction(101, 10), Fraction(51, 5)
)
CAP = Fraction(996042405325051, 10**15)
THRESHOLD = Fraction(997, 1000)


def reject_number(token):
    raise ValueError(f"expected an integer, got {token}")


def unique_fields(pairs):
    record = dict(pairs)
    if len(record) != len(pairs):
        raise ValueError("duplicate field in a band")
    return record


def load_witnesses(path):
    records = json.loads(
        path.read_text(encoding="utf-8"), parse_float=reject_number,
        parse_constant=reject_number, object_pairs_hook=unique_fields,
    )
    if not isinstance(records, list) or len(records) != len(ENDPOINTS) - 1:
        raise ValueError("expected all 13 mass bands")
    for start, end, record in zip(ENDPOINTS, ENDPOINTS[1:], records):
        if not isinstance(record, dict) or set(record) != {"start", "end", "heavy", "light"}:
            raise ValueError(f"invalid fields for [{start}, {end}]")
        if (record["start"], record["end"]) != (str(start), str(end)):
            raise ValueError(f"expected mass band [{start}, {end}]")
        for species in ("heavy", "light"):
            weights = record[species]
            label = f"[{start}, {end}] {species}"
            if not isinstance(weights, list) or len(weights) != 2 * GRID:
                raise ValueError(f"{label}: expected {2 * GRID} weights")
            if any(type(unit) is not int or unit <= 0 for unit in weights):
                raise ValueError(f"{label}: weights must be positive integers")
            if any(before > after for before, after in zip(weights, weights[1:])):
                raise ValueError(f"{label}: weights must be nondecreasing")
    return records


def ceiling(value):
    return -(-value.numerator // value.denominator)


def root_upper(value):
    scaled = value.numerator * SCALE**2 // value.denominator
    return Fraction(isqrt(scaled) + 1, SCALE)


def arctan_series(inverse, terms):
    return sum(Fraction((-1)**index, (2 * index + 1) * inverse**(2 * index + 1))
               for index in range(terms))


def hat_moment(node, degree):
    """Integrate z**degree times a single piecewise linear nodal hat."""
    count = HAT_INTERVALS
    center = Fraction(node, count)
    moment = Fraction(0)
    for side in (-1, 1):
        if 0 <= node + side <= count:
            end = Fraction(node + side, count)
            constant = (end**(degree + 1) - center**(degree + 1)) / (degree + 1)
            linear = (end**(degree + 2) - center**(degree + 2)) / (degree + 2)
            moment += side * ((1 + side * node) * constant - side * count * linear)
    return moment


def hats():
    table = []
    for node in range(HAT_INTERVALS + 1):
        one, first, second, third, fourth = (hat_moment(node, degree) for degree in range(5))
        coefficients = (one - 4 * first + 4 * second,
                        4 * (first - 3 * second + 2 * third),
                        4 * (second - 2 * third + fourth))
        table.append(tuple(ceiling(3 * SCALE * entry) for entry in coefficients))
    return table


def angular(index, energy, table):
    """Chord majorant at the grid point index / GRID, with common integer scales."""
    scaled_energy = ceiling(energy * SCALE) * GRID * HAT_INTERVALS
    total = 0
    for node, (base, linear, square) in enumerate(table):
        distance = (GRID * HAT_INTERVALS + index * (2 * node - HAT_INTERVALS)) * SCALE
        numerator = 2500 * scaled_energy + 950 * distance
        denominator = 950 * scaled_energy + 4639 * distance
        moment = base * GRID**2 + linear * index * GRID + square * index**2
        if moment < 0:
            raise ValueError("negative integrated hat weight")
        total += (moment * numerator + denominator - 1) // denominator
    return Fraction(total, SCALE * GRID**2)


def pole_weight(energy, distance):
    return (energy + POLE * distance) / (distance * (POLE * energy + (2 - POLE**2) * distance))


def bounds(low, high, heavy, table):
    """Return increasing y-edges and row bounds, the lower c and the heavy higher-order bound."""
    coeff = 2 * low * (1 + low)
    origin = 1 + 1 / low
    offset = 2 * (1 + high) / (1 - high)
    rows = []
    higher = Fraction(0)
    for index in range(1, GRID + 1):
        right = Fraction(index, GRID)
        energy = root_upper(offset + origin * right**2)
        gram = angular(index, energy, table)
        rows.append((right**2, gram * right**3 / (right**2 + coeff)))

    for index in range(GRID, 0, -1):
        left, right = Fraction(index - 1, GRID), Fraction(index, GRID)
        energy = root_upper(origin + offset * right**2)
        gram = angular(index, energy, table)
        edge = 1 / left**2 if left else None
        rows.append((edge, gram / (1 + coeff * left**2)))
        if heavy and right <= Fraction(4, 5):
            poles = pole_weight(energy, 1 - right) + pole_weight(energy, 1 + right)
            higher = max(higher, poles / (2 * (1 + coeff * left**2)**2))

    if heavy:
        if coeff < Fraction(3, 2) or GRID % 5:
            raise ValueError("invalid higher-order split at 4/5")
        outer = Fraction(7, 3) / POLE / (1 + coeff * Fraction(16, 25))**2
        higher = max(higher, outer)
    return rows, coeff, higher


def schur(rows, coeff, weights):
    """Bound every step-weight expectation by rounding each positive jump up."""
    jumps = [(edge.numerator, edge.denominator, after - before)
             for (edge, _), before, after in zip(rows, weights, weights[1:])
             if after > before]
    worst = Fraction(0)
    for (edge, row), unit in zip(rows, weights):
        if edge is None:
            expected = weights[-1]
        else:
            shifted = edge + coeff
            top, bottom = shifted.numerator, shifted.denominator
            expected = weights[0] + sum(
                -(-jump * top * den // (top * den + bottom * num))
                for num, den, jump in jumps
            )
        worst = max(worst, row * expected / unit)
    return worst


def single_bound(small, large, heavy, weights, table):
    low, high = small / (1 + small), large / (1 + large)
    rows, coeff, higher = bounds(low, high, heavy, table)
    first = schur(rows, coeff, weights)
    factor = 2 * root_upper(large) / (3 * PI_LOWER)
    subtotal = first * factor
    ratio = high**2
    for order in range(1, LAST_ORDER + 1):
        factor *= ratio * Fraction(2 * order, 2 * order + 3)
        term = factor * (higher if heavy else (2 * order + 3) / POLE)
        subtotal += term
    return subtotal + term * ratio / (1 - ratio)


def decimal_upper(value):
    whole, digits = divmod(ceiling(value * 10**15), 10**15)
    return f"{whole}.{digits:015d}"


def main():
    if not PI_LOWER < 16 * arctan_series(5, 6) - 4 * arctan_series(239, 3):
        raise ValueError("invalid lower bound for pi")
    records = load_witnesses(Path(__file__).with_name("witnesses.json"))
    table = hats()
    maximum = Fraction(0)
    for start, end, record in zip(ENDPOINTS, ENDPOINTS[1:], records):
        heavy = single_bound(start, end, True, record["heavy"], table)
        light = single_bound(1 / end, 1 / start, False, record["light"], table)
        total = heavy + light
        if total > CAP:
            raise ValueError(f"[{start}, {end}]: sum exceeds {decimal_upper(CAP)}")
        maximum = max(maximum, total)
        print(f"M in [{start}, {end}]: sum <= {decimal_upper(total)}")
    if not maximum <= CAP < THRESHOLD < 1:
        raise ValueError("invalid global bound")
    print(f"Maximum sum <= {decimal_upper(maximum)} < {THRESHOLD} < 1")
    print(f"PASS: {len(records)} bands; chargeForm >= (3/1000) I for 5/51 <= m <= 51/5")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(f"FAIL: {error}") from error
