import argparse
from fractions import Fraction
from functools import cache
import json
from math import comb, gcd
from pathlib import Path
from itertools import combinations, product


def choose(upper, lower):
    return comb(upper, lower) if 0 <= lower <= upper else 0


def coefficients(first, second, third):
    pairs = first * second + first * third + second * third
    tails = (first * second + first * third,
             first * second + second * third,
             first * third + second * third)
    stars = tuple(size + tail for size, tail in zip((first, second, third), tails))
    degree = max(pairs, stars[2])
    return [choose(pairs, rank) + sum(choose(star, rank) - choose(tail, rank)
            for star, tail in zip(stars, tails)) for rank in range(degree + 1)]


class Polynomial:
    def __init__(self, terms):
        self.terms = {powers: value for powers, value in terms.items() if value}

    @staticmethod
    def convert(value):
        return value if isinstance(value, Polynomial) else Polynomial({(0, 0, 0): value})

    def __add__(self, other):
        terms = dict(self.terms)
        for powers, value in self.convert(other).terms.items():
            terms[powers] = terms.get(powers, 0) + value
        return Polynomial(terms)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({powers: -value for powers, value in self.terms.items()})

    def __sub__(self, other):
        return self + -self.convert(other)

    def __rsub__(self, other):
        return self.convert(other) + -self

    def __mul__(self, other):
        terms = {}
        for powers, value in self.terms.items():
            for other_powers, other_value in self.convert(other).terms.items():
                product = tuple(left + right for left, right in zip(powers, other_powers))
                terms[product] = terms.get(product, 0) + value * other_value
        return Polynomial(terms)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        result = Polynomial.convert(1)
        for _ in range(exponent):
            result = result * self
        return result


def density_identity():
    first = Polynomial({(1, 0, 0): 1})
    second = Polynomial({(0, 1, 0): 1})
    third = Polynomial({(0, 0, 1): 1})
    size_first, size_second, size_third = first + 1, second + 2, third + 4
    pairs = size_first * size_second + size_first * size_third + size_second * size_third
    vertices = pairs + size_first + size_second + size_third
    edges = pairs + 3 * size_first * size_second * size_third
    expanded = (2 + 49 * (first**2 - first) + 6 * first + 36 * second**2 + 59 * second
                + 16 * third**2 + 65 * third + 14 * (first**2 - first) * second
                + 12 * first * (second**2 - second) + 8 * first * second
                + 20 * first * third + 45 * second * third + 14 * first**2 * third
                + 12 * second**2 * third + 8 * first * third**2 + 8 * second * third**2
                + first * second * third + (first * second + first * third + second * third)**2)
    assert (vertices * (vertices - 1) - 11 * edges - expanded).terms == {}


def residue_polynomial(modulus):
    vertices = [value for value in range(1, modulus) if gcd(value, modulus) > 1]
    neighbors = [sum(1 << target for target, other in enumerate(vertices)
                    if source != target and value * other % modulus == 0)
                 for source, value in enumerate(vertices)]

    return independence_from_neighbors(neighbors)


def product_field_polynomial(primes):
    vertices = [values for values in product(*(range(prime) for prime in primes))
                if any(values) and not all(values)]
    neighbors = [sum(1 << target for target, other in enumerate(vertices)
                    if source != target and all(left * right % prime == 0
                    for left, right, prime in zip(values, other, primes)))
                 for source, values in enumerate(vertices)]
    return independence_from_neighbors(neighbors)


def independence_from_neighbors(neighbors):
    @cache
    def solve(mask):
        if not mask:
            return (1,)
        active = [index for index in range(len(neighbors)) if mask & (1 << index)]
        isolated = [index for index in active if not neighbors[index] & mask]
        if isolated:
            reduced = mask
            for index in isolated:
                reduced &= ~(1 << index)
            smaller = solve(reduced)
            result = [0] * (len(smaller) + len(isolated))
            for rank, value in enumerate(smaller):
                for added in range(len(isolated) + 1):
                    result[rank + added] += value * comb(len(isolated), added)
            return tuple(result)
        selected = max(active, key=lambda index: (neighbors[index] & mask).bit_count())
        without = mask & ~(1 << selected)
        excluded = solve(without)
        included = solve(without & ~neighbors[selected])
        result = list(excluded) + [0] * max(0, len(included) + 1 - len(excluded))
        for rank, value in enumerate(included):
            result[rank + 1] += value
        return tuple(result)

    result = list(solve((1 << len(neighbors)) - 1))
    return result, len(neighbors), solve.cache_info().currsize


def boundary_certificate():
    small_expected = {
        (1, 1, 1): [1, 6, 9, 4],
        (1, 1, 2): [1, 9, 25, 32, 21, 7, 1],
        (1, 2, 2): [1, 13, 58, 134, 184, 157, 82, 24, 3],
    }
    low_expected = {
        (1, 1, 3): (94, 1168), (1, 1, 4): (141, 3036),
        (1, 2, 3): (182, 5074), (2, 2, 2): (207, 6273),
        (2, 2, 3): (328, 17516), (1, 3, 3): (295, 15041),
        (2, 3, 3): (510, 45877), (3, 3, 3): (774, 111672),
    }
    small_cases = []
    for sizes, expected in small_expected.items():
        values = coefficients(*sizes)
        assert values == expected
        differences = [values[rank]**2 - values[rank - 1] * values[rank + 1]
                       for rank in range(1, len(values) - 1)]
        assert all(value > 0 for value in differences)
        small_cases.append({'parameters': sizes, 'coefficients': values,
                            'strict_differences': differences})
    low_cases = []
    for sizes, expected in low_expected.items():
        values = coefficients(*sizes)
        differences = (values[1]**2 - values[2], values[2]**2 - values[1] * values[3])
        assert differences == expected and all(value > 0 for value in differences)
        low_cases.append({'parameters': sizes, 'first_coefficients': values[:4],
                          'strict_differences': differences})
    for third in range(1, 20):
        for second in range(1, third + 1):
            for first in range(1, second + 1):
                if second >= 2 and third >= 4 or second == 1 and third >= 5:
                    continue
                assert (first, second, third) in small_expected or (first, second, third) in low_expected
    variable = Polynomial({(0, 0, 1): 1})
    assert (9 * variable**2 - 40 * variable - 5
            - (20 + 50 * (variable - 5) + 9 * (variable - 5)**2)).terms == {}
    return {'degree_below_nine': small_cases, 'remaining_low_indices': low_cases,
            'one_one_large_parameter_identity': '9c^2-40c-5 = 20+50(c-5)+9(c-5)^2'}


def maximal_support_families():
    supports = [1, 2, 4, 3, 5, 6]
    independent = [mask for mask in range(1 << len(supports))
                   if all(supports[left] & supports[right]
                   for left, right in combinations(range(len(supports)), 2)
                   if mask & (1 << left) and mask & (1 << right))]
    maximal = [mask for mask in independent
               if all(mask | (1 << index) not in independent
                      for index in range(len(supports)) if not mask & (1 << index))]
    families = [sorted(supports[index] for index in range(len(supports))
                       if mask & (1 << index)) for mask in maximal]
    assert sorted(families) == sorted([[3, 5, 6], [1, 3, 5], [2, 3, 6], [4, 5, 6]])
    return families


def check():
    density_identity()
    boundary = boundary_certificate()
    maximal_families = maximal_support_families()
    table = {}
    for rank in (3, 4, 5):
        values = [Fraction(choose(marked, rank - 1) * choose(9 - marked, 2),
                           comb(9, rank + 1) * comb(rank + 1, 2))
                  for marked in range(10)]
        expected = {3: Fraction(5, 63), 4: Fraction(1, 21), 5: Fraction(1, 28)}[rank]
        assert max(values) == expected <= Fraction(1, 3 * (rank + 1))
        table[str(rank)] = {'values': list(map(str, values)), 'maximum': str(expected),
                            'maximizers': [marked for marked in range(10) if values[marked] == expected]}
    curvature_cases = 0
    restriction_cases = 0
    for degree in range(9, 51):
        for marked in range(degree + 1):
            normalized = [Fraction(choose(marked, rank), comb(degree, rank))
                          for rank in range(degree + 1)]
            for rank in range(1, degree):
                difference = normalized[rank - 1] - 2 * normalized[rank] + normalized[rank + 1]
                formula = Fraction(choose(marked, rank - 1) * choose(degree - marked, 2),
                                   comb(degree, rank + 1) * comb(rank + 1, 2))
                assert difference == formula >= 0
                if rank >= 3:
                    assert difference <= Fraction(1, 3 * (rank + 1))
                curvature_cases += 1
                if rank in (3, 4, 5):
                    restricted = sum(Fraction(choose(marked, sample) * choose(degree - marked, 9 - sample),
                                              comb(degree, 9))
                                     * Fraction(choose(sample, rank - 1) * choose(9 - sample, 2),
                                                comb(9, rank + 1) * comb(rank + 1, 2))
                                     for sample in range(10))
                    assert restricted == difference
                    restriction_cases += 1
    coefficient_cases = 0
    coefficient_inequalities = 0
    for third in range(1, 13):
        for second in range(1, third + 1):
            for first in range(1, second + 1):
                values = coefficients(first, second, third)
                degree = len(values) - 1
                assert values[0] == 1 and all(value > 0 for value in values)
                assert all(values[rank] >= comb(degree, rank) for rank in range(degree + 1))
                assert all(values[rank]**2 > values[rank - 1] * values[rank + 1]
                           for rank in range(1, degree))
                pairs = first * second + first * third + second * third
                tails = [first * second + first * third,
                         first * second + second * third,
                         first * third + second * third]
                stars = [size + tail for size, tail in zip((first, second, third), tails)]
                shifted = {}
                for exponent, coefficient in [(pairs, 1)] + [(star, 1) for star in stars] + [(tail, -1) for tail in tails]:
                    shifted[exponent] = shifted.get(exponent, 0) + coefficient
                shifted = {exponent: coefficient for exponent, coefficient in shifted.items() if coefficient}
                assert min(shifted) == first * (second + third)
                assert shifted[min(shifted)] == -tails.count(min(tails))
                coefficient_cases += 1
                coefficient_inequalities += degree - 1
    prime_endpoint_cases = []
    for primes in combinations([2, 3, 5, 7, 11, 13, 17, 19, 23], 3):
        first, second, third = (prime - 1 for prime in primes)
        values = coefficients(first, second, third)
        degree = len(values) - 1
        leading = 2 if third == first * second else 1
        assert values[-1] == leading and values[-2] == degree * leading
        ratios = [Fraction(values[rank], values[rank + 1]) for rank in range(degree)]
        assert min(ratios) == Fraction(1, values[1]) and max(ratios) == degree
        tails = [first * second + first * third,
                 first * second + second * third,
                 first * third + second * third]
        assert tails[0] < tails[1] < tails[2]
        exponents = [first * second + first * third + second * third,
                     first + tails[0], second + tails[1], third + tails[2]]
        domination = [exponents.count(rank) for rank in range(degree + 1)]
        is_log_concave = all(domination[rank]**2 >= domination[rank - 1] * domination[rank + 1]
                             for rank in range(1, degree))
        assert is_log_concave == (abs(third - first * second) != 2)
        assert any(domination[earlier] > domination[middle] < domination[later]
                   for earlier, middle, later in [(min(exponents), min(exponents) + 1,
                                                   sorted(set(exponents))[1])])
        prime_endpoint_cases.append({'primes': primes, 'degree': degree, 'leading': leading,
                                      'penultimate': values[-2], 'minus_one_multiplicity': tails[0]})
    product_cases = []
    for primes in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3), (2, 2, 5)]:
        direct, vertices, states = product_field_polynomial(primes)
        assert direct == coefficients(*(prime - 1 for prime in primes))
        product_cases.append({'field_cardinalities': primes, 'vertices': vertices,
                              'coefficients': direct, 'recurrence_states': states})
    residue_cases = []
    for primes in [(2, 3, 5), (2, 3, 7), (2, 5, 7), (3, 5, 7)]:
        first, second, third = primes
        modulus = first * second * third
        direct, vertices, states = residue_polynomial(modulus)
        assert direct == coefficients(first - 1, second - 1, third - 1)
        residue_cases.append({'primes': primes, 'modulus': modulus, 'vertices': vertices,
                              'degree': len(direct) - 1, 'coefficients': direct,
                              'recurrence_states': states})
    return {'status': 'pass', 'arithmetic': 'unbounded integers and exact rational numbers',
            'nine_point_table': table,
            'density_identity': 'coefficientwise equality of polynomials in three indeterminates',
            'boundary_certificate': boundary,
            'maximal_support_families_as_bitmasks': maximal_families,
            'independent_domination_criterion': {'prime_triples': len(prime_endpoint_cases),
                                                'criterion': 'weakly log-concave iff abs(c-ab) != 2; never unimodal'},
            'normalized_curvature': {'degree_min': 9, 'degree_max': 50,
                                      'marked_range': '0 through degree',
                                      'rank_range': '1 through degree-1', 'cases': curvature_cases},
            'nine_point_restriction_cases': restriction_cases,
            'coefficient_family': {'first': '1 through second', 'second': '1 through third',
                                    'third': '1 through 12', 'triples': coefficient_cases,
                                    'strict_inequalities': coefficient_inequalities,
                                    'shifted_multiplicity_cases': coefficient_cases},
            'prime_endpoint_cases': prime_endpoint_cases,
            'direct_product_field_graphs': product_cases,
            'direct_residue_graphs': residue_cases}


def main():
    parser = argparse.ArgumentParser(description='Exact finite checks for the coefficient proof.')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rendered = json.dumps(check(), indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    else:
        print(rendered, end='')


if __name__ == '__main__':
    main()
