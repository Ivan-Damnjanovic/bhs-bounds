import numpy as np
from sage.all import *
from sage.rings.polynomial.real_roots import real_roots


# This dictionary contains the right-hand side expressions defining the 12 candidate upper bounds
# that we aim to refute.
LAPLACIAN_EXPRESSIONS = {
    11: lambda d, m: 2 * m**3 / d**2,
    13: lambda d, m: 2 * m**4 / d**3,
    18: lambda d, m: sqrt(2 * m**3 / d + 2 * d**2),
    19: lambda d, m: sqrt(sqrt(4 * d**4 + 12 * d * m**3)),
    20: lambda d, m: sqrt(7 * d**2 + 9 * m**2) / 2,
    21: lambda d, m: sqrt(d**3 / m + 3 * m**2),
    22: lambda d, m: sqrt(sqrt(2 * d**4 + 14 * d**2 * m**2)),
    24: lambda d, m: sqrt(sqrt(6 * d**4 + 10 * m**4)),
    30: lambda d, m: m**3 / d**2 + d**2 / m,
    40: lambda di, mi, dj, mj: 2
    + sqrt(2 * ((mi - 1) ** 2 + (mj - 1) ** 2) + (di**2 + dj**2) - (di * mi + dj * mj)),
    47: lambda di, mi, dj, mj: (2 * (di**2 + dj**2) - (mi - mj) ** 2) / (di + dj),
    56: lambda di, mi, dj, mj: ((di**2 + dj**2) * (mi + mj)) / (2 * di * dj),
}


def verify_realizability(cell_sizes, quotient_matrix):
    # Make sure that the number of cells is positive and that the quotient matrix size is
    # consistent with the number of cells.
    k = len(cell_sizes)
    assert k >= 1
    assert quotient_matrix.dimensions() == (k, k)

    # Verify that the diagonal entries are nonnegative and condition (1) from Lemma 2.3.
    for i in range(k):
        assert quotient_matrix[i, i] >= 0 and quotient_matrix[i, i] <= cell_sizes[i] - 1
        assert quotient_matrix[i, i] % 2 == 0 or cell_sizes[i] % 2 == 0

    # Verify that the off-diagonal entries are nonnegative and condition (2) from Lemma 2.3.
    for i in range(k - 1):
        for j in range(i + 1, k):
            assert quotient_matrix[i, j] >= 0 and quotient_matrix[i, j] <= cell_sizes[j]
            assert quotient_matrix[j, i] >= 0 and quotient_matrix[j, i] <= cell_sizes[i]
            assert cell_sizes[i] * quotient_matrix[i, j] == cell_sizes[j] * quotient_matrix[j, i]


def verify_counterexample(cell_sizes, quotient_matrix, expression_index):
    # The quotient matrix needs to be realizable with respect to the provided cell sizes.
    verify_realizability(cell_sizes, quotient_matrix)

    # Compute the vertex degrees, make sure that there are no isolated vertices, and then compute
    # the average degrees of neighbors.
    d_values = quotient_matrix * vector(ZZ, [1] * quotient_matrix.ncols())
    assert min(d_values) >= 1
    temp = quotient_matrix * d_values
    m_values = vector([first / second for first, second in zip(temp, d_values)])

    # Compute the right-hand side expressions for the vertex-type candidate bounds.
    if expression_index <= 32:
        right_hand_expressions = [
            LAPLACIAN_EXPRESSIONS[expression_index](d, m) for d, m in zip(d_values, m_values)
        ]
    # Compute the right-hand side expressions for the edge-type candidate bounds.
    else:
        right_hand_expressions = []
        for i in range(len(cell_sizes) - 1):
            for j in range(i, len(cell_sizes)):
                if quotient_matrix[i, j] < 1:
                    continue

                right_hand_expressions.append(
                    LAPLACIAN_EXPRESSIONS[expression_index](
                        d_values[i], m_values[i], d_values[j], m_values[j]
                    )
                )

    # Find a good enough lower bound on the Laplacian spectral radius using the built-in real root
    # isolation algorithm.
    quotient_laplacian = diagonal_matrix(ZZ, d_values) - quotient_matrix
    roots = real_roots(quotient_laplacian.charpoly(), max_diameter=0.000001)
    mu_lower_bound = roots[-1][0][0]

    # Verify that the computed lower bound on the Laplacian spectral radius is greater than all the
    # right-hand side expressions.
    for right_hand_expression in right_hand_expressions:
        if expression_index != 40:
            diff = QQ(mu_lower_bound**4 - right_hand_expression**4)
        else:
            assert mu_lower_bound > 3
            diff = QQ((mu_lower_bound - 2) ** 2 - (right_hand_expression - 2) ** 2)

        assert diff > 1
    
    # Print out the expression index, the cell sizes, the computed lower bound on the Laplacian
    # spectral radius, and the greatest right-hand side expression.
    print(f"Bound: {expression_index}")
    print(f"\tCell sizes:    {cell_sizes}")
    print(f"\t\\mu(G) \\ge:    {float(mu_lower_bound):.8f}")
    print(f"\tBound value:   {float(max(right_hand_expressions)):.8f}")


def refute_bound_11():
    cell_sizes = vector(ZZ, [1, 7, 21])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 7, 0],
            [1, 0, 3],
            [0, 1, 2],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 11)


def refute_bound_13():
    cell_sizes = vector(ZZ, [1, 9, 36])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 9, 0],
            [1, 0, 4],
            [0, 1, 3],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 13)


def refute_bound_18():
    cell_sizes = vector(ZZ, [48, 12, 42, 56])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 1, 0, 42],
            [4, 0, 14, 0],
            [0, 4, 0, 4],
            [36, 0, 3, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 18)


def refute_bound_19():
    cell_sizes = vector(ZZ, [5, 5, 5, 5])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 5, 1, 0],
            [5, 0, 0, 1],
            [1, 0, 0, 0],
            [0, 1, 0, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 19)


def refute_bound_20():
    cell_sizes = vector(ZZ, [5, 5, 5, 5])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 5, 1, 0],
            [5, 0, 0, 1],
            [1, 0, 0, 0],
            [0, 1, 0, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 20)


def refute_bound_21():
    cell_sizes = vector(ZZ, [69, 19, 76])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 0, 76],
            [0, 0, 8],
            [69, 2, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 21)


def refute_bound_22():
    cell_sizes = vector(ZZ, [7, 9, 14])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 9, 2],
            [7, 0, 0],
            [1, 0, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 22)


def refute_bound_24():
    cell_sizes = vector(ZZ, [69, 19, 76])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 0, 76],
            [0, 0, 8],
            [69, 2, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 24)


def refute_bound_30():
    cell_sizes = vector(ZZ, [83, 38, 44, 88])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 0, 0, 88],
            [0, 0, 22, 0],
            [0, 19, 0, 6],
            [83, 0, 3, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 30)


def refute_bound_40():
    cell_sizes = vector(ZZ, [1, 39, 39 * 8])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 39, 0],
            [1, 0, 8],
            [0, 1, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 40)

    cell_sizes = vector(ZZ, [1, 49, 49 * 9])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 49, 0],
            [1, 0, 9],
            [0, 1, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 40)


def refute_bound_47():
    cell_sizes = vector(ZZ, [28, 2, 22, 7])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 2, 0, 1],
            [28, 0, 0, 0],
            [0, 0, 0, 7],
            [4, 0, 22, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 47)


def refute_bound_56():
    cell_sizes = vector(ZZ, [1, 5, 15, 15])
    quotient_matrix = matrix(
        ZZ,
        [
            [0, 5, 0, 0],
            [1, 0, 3, 0],
            [0, 1, 0, 1],
            [0, 0, 1, 0],
        ],
    )

    verify_counterexample(cell_sizes, quotient_matrix, 56)


if __name__ == "__main__":
    refute_bound_11()
    refute_bound_13()
    refute_bound_18()
    refute_bound_19()
    refute_bound_20()
    refute_bound_21()
    refute_bound_22()
    refute_bound_24()
    refute_bound_30()
    refute_bound_40()
    refute_bound_47()
    refute_bound_56()
    print("Done!")
