"""Slow all-row verifier, deliberately independent of the orbit builder."""


def quotient(weights, partition):
    """Check equitability and return the quotient matrix and site-to-row map.

    This direct verification takes quadratic time. It is deliberately
    independent of the linear-time refinement step.
    """
    p = len(weights)
    if len(partition) != p:
        raise ValueError("one group label is required per site")
    index = {}
    groups = [index.setdefault(key, len(index)) for key in partition]
    matrix = [None] * len(index)
    for x, group in enumerate(groups):
        row = [0] * len(matrix)
        for a, weight in enumerate(weights):
            row[groups[(x + a) % p]] += weight
        if matrix[group] is None:
            matrix[group] = row
        elif matrix[group] != row:
            raise ValueError("partition is not equitable")
    return matrix, groups
