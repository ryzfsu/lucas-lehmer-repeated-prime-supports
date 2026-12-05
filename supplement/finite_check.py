#!/usr/bin/env python3
"""Finite calculations for A complete classification of repeated prime
supports in Lucas and Lehmer sequences.

Run with Python 3.9 or later using only the standard library.
The script checks the paper's witness and multiplicity tables, the finite
enumerations in the proof, and examples of the multiplier criteria.
Voutier, Math. Comp. 64 (1995), Theorem 1(ii) and Table 2 supply the defective
inputs for the witness table. The proof in the paper supplies the reduction
to those inputs and to the finite enumerations below.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod

INDEX_LIMIT = 30
TORSION = {0, 1, 2, 3, 4}
MULTIPLIERS = (2, 3, 4, 5, 7, 9, 13)
SEVENTH_STEP = ((1, 2), (1, 5), (3, 2), (5, 3), (13, 4), (14, 9))

# Each tuple gives n, A, B, and the witness primes in order of p | n.
HIGH_INDEX_WITNESSES = (
    (14, 3, 4, (3, 71)),
    (14, 5, 2, (5, 13)),
    (14, 7, 2, (7, 13)),
    (14, 7, 3, (7, 41)),
    (14, 19, 5, (19, 13)),
    (14, 22, 9, (11, 167)),
    (15, 7, 2, (5, 11)),
    (15, 10, 3, (7, 19)),
    (18, 1, 2, (5, 17)),
    (18, 3, 2, (3, 19)),
    (18, 5, 3, (2, 53)),
    (24, 3, 2, (7, 11)),
    (24, 5, 2, (7, 11)),
    (26, 7, 2, (7, 181)),
    (30, 1, 2, (5, 5, 11)),
    (30, 2, 3, (7, 7, 19)),
)

# Distinct parameters in Voutier's table after normalization.
PUBLISHED_ROWS = {
    (1, 2): ((1, 2, 3, 5, 7, 13), (4, 8)),
    (1, 5): ((1, 2, 7),),
    (3, 2): ((1, 3, 5, 7), (2, 4, 6, 10)),
    (5, 3): ((1, 3, 7), (2, 4)),
    (13, 4): ((1, 3, 7), (2, 6)),
    (14, 9): ((1, 7),),
    (5, 2): ((1, 3, 5, 9), (2, 4, 6, 10)),
    (7, 2): ((3, 9), (4, 8)),
    (7, 3): ((1, 5), (2, 4), (3, 9)),
    (3, 4): ((1, 3), (2, 6)),
    (19, 5): (),
    (22, 9): (),
    (10, 3): ((4, 8),),
    (2, 3): ((1, 2, 3, 5), (4, 8)),
}
# Additional parameters in the paper's multiplicity and example tables.
EXAMPLE_ROWS = {
    (4, 3): ((1, 2, 3, 4), (5, 10)),
    (1, -1): ((1, 2, 3, 5),),
    (1, -8): ((1, 2, 3),),
    (29, 11): ((1, 3, 5),),
    (11, 29): ((1, 3, 5),),
    (1, 3): ((1, 2, 3, 5),),
    (1, 4): ((1, 2, 3, 5),),
    (2, 5): ((1, 2, 3, 5),),
    (4, 11): ((1, 2, 5),),
}
ROWS = PUBLISHED_ROWS | EXAMPLE_ROWS


def check(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: got {actual!r}, expected {expected!r}")


def primitive(A, B):
    return A > 0 and B != 0 and gcd(A, B) == 1


def admissible(A, B):
    return primitive(A, B) and Fraction(A, B) not in TORSION


def power_invariants(trace, norm):
    previous, current = 2, trace
    values = [Fraction(4)]
    for n in range(1, INDEX_LIMIT + 1):
        values.append(Fraction(current**2) / norm**n)
        previous, current = current, trace * current - norm * previous
    return values


def reduced_numerators(invariants):
    return [abs((1 - w / 4).numerator) for w in invariants]


def numerators(A, B):
    # The roots of X^2 - A X + AB realize the invariant A/B.
    values = reduced_numerators(power_invariants(A, A * B))
    check((A, B, "nonzero numerators"), all(values[1:]), True)
    return values


def supported_by(value, basis):
    divisor = gcd(value, basis)
    while divisor > 1:
        value //= divisor
        divisor = gcd(value, basis)
    return value == 1


def same_support(first, second):
    return supported_by(first, second) and supported_by(second, first)


def all_index_pairs():
    return combinations(range(1, INDEX_LIMIT + 1), 2)


def fiber_pairs(fibers):
    return {pair for fiber in fibers for pair in combinations(fiber, 2)}


def measured_pairs(values):
    return {(i, j) for i, j in all_index_pairs() if same_support(values[i], values[j])}


def prime_divisors(value):
    divisors = []
    for divisor in range(2, isqrt(value) + 1):
        if value % divisor == 0:
            divisors.append(divisor)
            while value % divisor == 0:
                value //= divisor
    if value > 1:
        divisors.append(value)
    return divisors


def lehmer_numbers(A, B, limit):
    # Strip the factor sqrt(A) from the even Lucas difference quotients.
    terms = [0, 1]
    for n in range(limit - 1):
        next_term = (A if n % 2 else 1) * terms[n + 1] - B * terms[n]
        terms.append(next_term)
    return terms


def check_high_index_witnesses():
    count = 0
    check("witness-table row count", len(HIGH_INDEX_WITNESSES), 16)
    for n, A, B, witnesses in HIGH_INDEX_WITNESSES:
        primes = prime_divisors(n)
        check((n, A, B, "witness count"), len(witnesses), len(primes))
        terms = lehmer_numbers(A, B, n)
        forbidden = abs(A * (A - 4 * B) * prod(terms[1:n]))
        check((n, A, B, "defective"), supported_by(abs(terms[n]), forbidden), True)

        # Use both the integer recurrence in the paper and the Lucas trace above.
        T = [2, A - 2 * B]
        for j in range(n - 1):
            T.append((A - 2 * B) * T[j + 1] - B**2 * T[j])
        H = [2 * B**j - T[j] for j in range(n + 1)]
        values = numerators(A, B)
        comparisons = []
        for p, witness in zip(primes, witnesses):
            label = (n, A, B, p, witness)
            check((label, "prime witness"), prime_divisors(witness), [witness])
            check((label, "prime to B"), gcd(witness, B), 1)
            modulus = 8 if witness == 2 else witness
            small, large = n // p, n
            residues = (H[small] % modulus, H[large] % modulus)
            check((label, "distinguishing residues"), residues[0] != 0 and residues[1] == 0, True)
            check((label, "reduced numerators"), (values[small] % witness != 0, values[large] % witness == 0),
                  (True, True))
            comparisons.append((p, witness, residues))
            count += 1
        print(f"Witness row {(n, A, B)} has (p, q, (H[n/p], H[n]) modulo q or 8) {comparisons}.")
    check("number of witness comparisons", count, 34)
    print("All 34 witnesses in the 16 high-index rows pass both calculations.")


def check_rows():
    expected_radicals = (
        ((1, 2, 3, 5, 7, 13), {(1, 2): 7}),
        ((1, 2, 3, 5), {(1, -1): 5, (1, 3): 11, (1, 4): 15, (2, 5): 3, (2, 3): 5}),
        ((1, 2, 3, 4), {(4, 3): 2}),
        ((1, 3, 5, 7), {(3, 2): 5}),
        ((1, 3, 5, 9), {(5, 2): 3}),
        ((2, 4, 6, 10), {(3, 2): 15, (5, 2): 15}),
        ((1, 2, 3), {(1, -8): 33}),
        ((1, 2, 5), {(4, 11): 10}),
        ((1, 3, 5), {(11, 29): 105, (29, 11): 15}),
        ((1, 2, 7), {(1, 5): 19}),
        ((1, 3, 7), {(5, 3): 7, (13, 4): 3}),
    )
    check("literature and example row counts", (len(PUBLISHED_ROWS), len(EXAMPLE_ROWS), len(ROWS)),
          (14, 9, 23))
    largest_index = 0
    for row, fibers in ROWS.items():
        values = numerators(*row)
        pairs = measured_pairs(values)
        check((row, "index pairs"), pairs, fiber_pairs(fibers))
        for i, j in all_index_pairs():
            common = gcd(values[i], values[j])
            check((row, i, j, "support gcd"), same_support(common, values[gcd(i, j)]), True)
        largest_index = max(largest_index, max((j for _, j in pairs), default=0))
        for indices, radicals in expected_radicals:
            if row in radicals:
                check((row, indices, "listed fiber"), indices in fibers, True)
                check((row, indices, "radical"), same_support(values[indices[0]], radicals[row]), True)
        print(f"Row {row} has repeated fibers {fibers}.")
    check("largest later index among listed rows", largest_index, 13)
    check("number of four-member fibers", sum(len(f) == 4 for fs in ROWS.values() for f in fs), 10)
    check("number of six-member fibers", sum(len(f) == 6 for fs in ROWS.values() for f in fs), 1)
    print(f"The fiber declarations and support gcd law agree with all {len(ROWS) * len(list(all_index_pairs())):,} index pairs.")


def power_of_three(value):
    if value <= 0:
        return False
    while value % 3 == 0:
        value //= 3
    return value == 1


def tripling_test(h):
    h = abs(h)
    return power_of_three(h if h % 2 else h // 2)


def multiplier_tests(w):
    A, B = abs(w.numerator), w.denominator if w > 0 else -w.denominator
    return {
        2: A in (1, 2, 4),
        3: tripling_test(A - B),
        4: (A, B) == (4, 3),
        5: abs(A**2 - 3 * A * B + B**2) in (1, 5),
        7: (A, B) in SEVENTH_STEP,
        9: (A, B) == (5, 2),
        13: (A, B) == (1, 2),
    }


def check_multiplier_tests():
    exceptional = {
        (4, 3): (2, 3, 4),
        (1, 2): (2, 3, 5, 7, 13),
        (1, 5): (2, 7),
        (3, 2): (3, 5, 7),
        (5, 3): (3, 7),
        (13, 4): (3, 7),
        (14, 9): (7,),
        (5, 2): (3, 5, 9),
    }
    for row, expected in exceptional.items():
        check((row, "exceptional multiplier tests"),
              tuple(k for k, holds in multiplier_tests(Fraction(*row)).items() if holds), expected)
    actual_seventh_terms = tuple(lehmer_numbers(A, B, 7)[7] for A, B in SEVENTH_STEP)
    check("the six seventh Lehmer terms", actual_seventh_terms, (7, 1, 1, -7, 1, -1))
    check("the thirteenth Lehmer term at (1, 2)", lehmer_numbers(1, 2, 13)[13], -1)
    for A, B, expected in ((5, 2, (3, -3)), (7, 2, (5, -1)), (7, 3, (4, 1))):
        differences = (A - B, A * (A - 3 * B)**2 - B**3)
        check(((A, B), "successive tripling differences"), differences, expected)
        check(((A, B), "two successive triplings"),
              all(tripling_test(value) for value in differences), (A, B) == (5, 2))

    examples = ((10, 1), (1, 10), (1, 28), (1, 82), (1, 244), (2, 9), (4, -9), (8, 3), (5, -13))
    counts = dict.fromkeys(MULTIPLIERS, 0)
    seen = set()
    for A, B in (*ROWS, *examples):
        invariants = power_invariants(A, A * B)
        values = reduced_numerators(invariants)
        for g in range(1, INDEX_LIMIT + 1):
            tests = multiplier_tests(invariants[g])
            for k in MULTIPLIERS:
                if g * k <= INDEX_LIMIT:
                    equal = same_support(values[g], values[g * k])
                    check(((A, B), g, k, "multiplier test"), equal, tests[k])
                    counts[k] += 1
                    if equal:
                        seen.add(k)
    check("multipliers attained", seen, set(MULTIPLIERS))
    print(f"All seven multiplier tests agree with direct comparisons at positive sources. Counts by multiplier {counts}.")

    for e in range(2, 6):
        B = 1 + 3**e
        values = numerators(1, B)
        check((e, "infinite-family sample"), measured_pairs(values), fiber_pairs(((1, 2, 3),)))
        check((e, "common reduced numerator"), values[1], 3 * (1 + 4 * 3**(e - 1)))
    print("The family B = 1 + 3**e has the stated triple and reduced numerator at e = 2, 3, 4, 5.")


def check_small_even_multipliers():
    double_numerators = (1, 2, 4)
    candidates = {}
    for A in double_numerators:
        for difference in (-2, -1, 1, 2):
            if (A - difference) % 2 == 0 and primitive(A, (A - difference) // 2):
                candidates[A, (A - difference) // 2] = difference**2
    remaining = {row for row, numerator in candidates.items()
                 if numerator in double_numerators and admissible(*row)}
    check("relative 4", remaining, {(4, 3)})
    invariants = power_invariants(4, 12)
    check("fourth powered numerator at (4, 3)", invariants[4].numerator, 196)
    check("fifth invariant at (4, 3)", invariants[5], Fraction(4, 243))
    values = reduced_numerators(invariants)
    check("radical 22 at absolute indices 5 and 10",
          (same_support(values[5], 22), same_support(values[10], 22)), (True, True))
    check("relative 10 at (4, 3)", same_support(values[1], values[10]), False)

    first_excluded_denominator = {1: 2, 2: 3, 4: 5}
    for A, B, expected in ((1, 2, 11), (2, 3, 19), (4, 5, 41)):
        check((A, B, "fifth polynomial at monotone threshold"), A**2 - 5 * A * B + 5 * B**2, expected)
    fifth_candidates = {(A, B) for A, limit in first_excluded_denominator.items() for B in range(1, limit)
                        if primitive(A, B) and A * (A**2 - 5 * A * B + 5 * B**2)**2 in double_numerators}
    check("relative 10 candidates before torsion and the fifth step", fifth_candidates, {(1, 1), (2, 1), (4, 1), (4, 3)})
    check("fifth Lehmer term at (4, 3)", lehmer_numbers(4, 3, 5)[5], -11)
    print("The reduced even-multiplier cases give relative step 4 only at (4, 3).")


def square_roots(value):
    if value < 0:
        return set()
    root = isqrt(value)
    return {root, -root} if root**2 == value else set()


def check_joint_two_and_five():
    rows = set()
    for A, s in product((1, 2, 4), (-5, -1, 1, 5)):
        for root in square_roots(5 * A**2 + 4 * s):
            if (3 * A + root) % 2 == 0:
                B = (3 * A + root) // 2
                if primitive(A, B):
                    rows.add((A, B))
    check("joint 2 and 5, before torsion exclusions", rows,
          {(1, -1), (1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (2, 3), (2, 5), (4, 1), (4, 11)})
    active = {row for row in rows if admissible(*row)}
    check("joint 2, 3 and 5", {row for row in active if tripling_test(row[0] - row[1])},
          {(1, -1), (1, 2), (1, 3), (1, 4), (2, 3), (2, 5)})
    check("joint 2 and 5 without 3", {row for row in active if not tripling_test(row[0] - row[1])}, {(4, 11)})
    print(f"Joint 2 and 5 gives ten primitive rows in twelve square tests: {sorted(rows)}.")
    print("Only (4, 11) fails step 3 after torsion exclusions.")


def smooth_values(initial, modulus, period, trigger, forced, expected_hits):
    first, second = initial
    hits = []
    for n in range(period):
        if first % trigger == 0:
            hits.append(n)
            check((initial, n, "forced divisor"), first % forced, 0)
        first, second = second, (first + second) % modulus
    check((initial, "period return"), (first, second), initial)
    check((initial, "divisibility positions"), tuple(hits), expected_hits)
    # The period check excludes the trigger for the required smooth shapes.
    # The first value above 18 occurs in the strictly increasing tail.
    first, second = initial
    values = set()
    while first <= 18:
        if tripling_test(first):
            values.add(first)
        first, second = second, first + second
    return values


def check_joint_three_and_five():
    fibonacci = smooth_values((0, 1), 144, 24, 9, 16, (0, 12))
    lucas = smooth_values((2, 1), 2889, 72, 27, 107, (18, 54))
    check("smooth Fibonacci values", fibonacci, {1, 2, 3})
    check("smooth Lucas values", lucas, {1, 2, 3, 18})
    by_magnitude = {1: set(), 2: set(), 3: set(), 18: set()}
    for magnitude, sign, s in product(fibonacci | lucas, (-1, 1), (-5, -1, 1, 5)):
        h = sign * magnitude
        for y in square_roots(5 * h**2 - 4 * s):
            if (y + h) % 2 == 0:
                A, B = (y + h) // 2, (y - h) // 2
                if admissible(A, B):
                    by_magnitude[magnitude].add((A, B))
    check("joint 3 and 5 by |A-B|", by_magnitude,
          {1: {(1, 2), (2, 3), (3, 2)}, 2: {(1, -1), (1, 3)}, 3: {(1, 4), (2, 5), (5, 2)},
           18: {(11, 29), (29, 11)}})
    rows = set().union(*by_magnitude.values())
    check("exact 1, 3, 5", {row for row in rows if (1, 3, 5) in ROWS[row]}, {(11, 29), (29, 11)})
    print("The Fibonacci and Lucas states return after 24 and 72 steps with the declared divisibility positions.")
    print(f"The 32 Pell square tests give ten admissible joint 3 and 5 rows: {sorted(rows)}.")
    print("Only (11, 29) and (29, 11) have exact fiber (1, 3, 5).")


def check_pullbacks():
    # For even g the target must be a rational square.
    sporadic = [(row, f) for row, fs in ROWS.items() for f in fs if len(f) == 3 and f != (1, 2, 3)]
    check("number of sporadic triple targets", len(sporadic), 6)
    check("largest possible generic triple source", 13 // 3, 4)
    for (A, B), fiber in sporadic:
        check(((A, B), "only even g could fit under 13"), 13 // max(fiber) <= 2, True)
        check(((A, B), "rational square target"), bool(square_roots(A) and square_roots(B)), False)

    # The paper excludes v>1 of the same parity as u. For opposite parity
    # and v>1, coprimality of v-u and v+u forces v=u+1.
    square_targets = {(u**2, v**2) for u in (1, 2) for v in (1, u + 1)
                      if admissible(u**2, v**2) and tripling_test(u**2 - v**2)}
    check("even-g generic triple targets", square_targets, {(1, 4)})
    check("the sole square target has four members", ROWS[1, 4], ((1, 2, 3, 5),))

    cubic_preimages = set()
    for A, difference in product((1, 2, 4), range(-2, 3)):
        if (A - difference) % 3 == 0:
            B = (A - difference) // 3
            if primitive(A, B) and A * difference**2 in (1, 2, 4):
                cubic_preimages.add((A, B))
    check("cubic double-test preimages", cubic_preimages, {(1, 1), (2, 1), (4, 1)})
    check("admissible cubic double-test preimages", {row for row in cubic_preimages if admissible(*row)}, set())

    four_member_sources = {(A, B) for (A, B), fibers in ROWS.items()
                           if any(len(f) == 4 and f[0] == 1 for f in fibers)}
    square_sources = {(A, B) for A, B in four_member_sources if square_roots(A) and square_roots(B)}
    check("square four-member targets", square_sources, {(1, 4)})
    cubic_sources = {(A, B) for A, B in four_member_sources
                     if any(3 * max(f) <= 13 for f in ROWS[A, B] if len(f) == 4)}
    check("four-member targets that fit g=3", cubic_sources, {(4, 3)})
    check("target denominator 3 lies between consecutive cubes", 1**3 < 3 < 2**3, True)
    for root in square_roots(1):
        w = 2 + Fraction(root, 2)
        check((str(w), "four-member pullback"), (2, 4, 6, 10) in ROWS[w.numerator, w.denominator], True)
    print("No sporadic triple has a viable powered preimage.")
    print("The generic even-g target 1/4 has four members and all cubic double-test preimages are torsion.")
    print("The two four-member pullbacks are 3/2 and 5/2 at least index 2.")


def check_double_tripling():
    rows = set()
    for magnitude, sign in product((1, 2, 3, 6), (-1, 1)):
        h = sign * magnitude
        for B in range(1 - 2 * magnitude, 2 * magnitude):
            A = h + B
            second = A * (A - 3 * B)**2 - B**3
            if primitive(A, B) and abs(second) == (3 if h % 3 == 0 else 1):
                rows.add((A, B, h, second))
    check("double tripling within the reduced range", rows,
          {(2, 1, 1, 1), (3, 1, 2, -1), (4, 1, 3, 3), (5, 2, 3, -3)})
    check("admissible double-tripling row", {(A, B) for A, B, _, _ in rows if admissible(A, B)}, {(5, 2)})
    print("There is one admissible double-tripling row (5, 2).")


def square_source_steps(s):
    ratio = (2 - s) / (2 + s)
    a, b = ratio.numerator, ratio.denominator
    steps = {1}
    if b - a in (1, 2):
        steps.add(2)
    if 3 * a != b:
        cubic = Fraction(3 * b - a, abs(3 * a - b))
        if cubic.denominator == 1 and cubic >= 3 and power_of_three(cubic.numerator):
            steps.add(3)
    if (a, b) == (3, 5):
        steps.add(5)
    return steps


def check_real_and_square_examples():
    real = {
        (10, 1): (1, 3), (6, 1): (1,), (25, 4): (1,), (1, -1): (1, 2, 3, 5),
        (1, -8): (1, 2, 3), (2, -7): (1, 2, 3), (4, -9): (1, 2), (5, -13): (1, 3),
    }
    for (A, B), fiber in real.items():
        predicted = (1,) + tuple(i for i, passes in (
            (2, B < 0 and A in (1, 2, 4)), (3, tripling_test(A - B)), (5, (A, B) == (1, -1))
        ) if passes)
        check(((A, B), "real test"), predicted, fiber)
        check(((A, B), "real index pairs"), measured_pairs(numerators(A, B)), fiber_pairs((fiber,)))
    print(f"Real tests match all pairs in {len(real)} examples, including the split roots 2 and 1/2.")

    circular = {Fraction(1, 2): ((1, 2, 3, 5),), Fraction(1, 3): ((1, 2),),
                Fraction(4, 3): ((2, 4),)}
    for y, fibers in circular.items():
        w = y**2
        measured = measured_pairs(numerators(w.numerator, w.denominator))
        previous, current = Fraction(2), y
        steps = {}
        for g in range(1, INDEX_LIMIT + 1):
            steps[g] = square_source_steps(abs(current))
            previous, current = current, y * current - previous
        prediction = {(i, j) for i, j in all_index_pairs()
                      if i // gcd(i, j) in steps[gcd(i, j)] and j // gcd(i, j) in steps[gcd(i, j)]}
        check((str(w), "circular square-invariant test"), prediction, measured)
        check((str(w), "circular fibers"), measured, fiber_pairs(fibers))
    print(f"Circular square-invariant tests match all pairs in {len(circular)} examples.")


def check_signed_unit_examples():
    examples = (
        ("norm-one circular pair", Fraction(1, 2), 1, ((1, 2, 3, 5),), 15),
        ("norm-one split pair", Fraction(5, 2), 1, (), 3),
        ("Fibonacci pair", 1, -1, ((1, 2, 3, 5),), 5),
        ("Pell pair", 2, -1, ((1, 2),), 2),
    )
    for label, trace, norm, fibers, radical in examples:
        values = reduced_numerators(power_invariants(trace, norm))
        check((label, "repeated index pairs"), measured_pairs(values), fiber_pairs(fibers))
        check((label, "radical at first index"), same_support(values[1], radical), True)

    trace = Fraction(1, 2)
    values = reduced_numerators(power_invariants(trace, 1))
    golden_ratio_values = reduced_numerators(power_invariants(1, -1))
    expected_ratios = {1: (3, 5), 2: (1, 15), 3: (5, 27), 5: (3, 125)}
    check("norm-one exceptional numerators", tuple(values[j] for j in expected_ratios), (15, 15, 135, 375))
    check("norm-minus-one exceptional numerators", tuple(golden_ratio_values[j] for j in expected_ratios), (5, 5, 5, 125))
    previous, current = Fraction(2), trace
    for j in range(1, INDEX_LIMIT + 1):
        ratio = (2 - abs(current)) / (2 + abs(current))
        a, b = ratio.numerator, ratio.denominator
        check((j, "normalized ratio support"), same_support(a * b, values[j]), True)
        if j in expected_ratios:
            check((j, "normalized ratio"), (a, b), expected_ratios[j])
        previous, current = current, trace * current - previous
    print(f"Four norm +1 or -1 examples pass. The circular ratio pairs at 1, 2, 3 and 5 are {list(expected_ratios.values())}.")


def main():
    check_high_index_witnesses()
    check_rows()
    check_multiplier_tests()
    check_small_even_multipliers()
    check_joint_two_and_five()
    check_joint_three_and_five()
    check_pullbacks()
    check_double_tripling()
    check_real_and_square_examples()
    check_signed_unit_examples()
    print("PASS. All stated finite checks agree with their expected outputs.")


if __name__ == "__main__":
    main()
