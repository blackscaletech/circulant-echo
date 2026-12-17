"""Equitable refinement of weighted circulants with a prime number of sites."""


def _offsets(p, generator):
    """List the nonzero residues in multiplicative order and validate the input."""
    if p < 2 or not isinstance(generator, int):
        raise ValueError("expected at least two sites and an integer generator")
    g = generator % p
    a = 1
    order = []
    for j in range(p - 1):
        if a == 0 or (j and a == 1):
            raise ValueError("expected a prime length and a primitive root")
        order.append(a)
        a = (a * g) % p
    # An element of order p-1 can exist only when the modulus p is prime.
    if a != 1:
        raise ValueError("expected a prime length and a primitive root")
    return order


def _period(word):
    """Find the shortest block whose exact copies form a nonempty word."""
    prefix = [0] * len(word)
    for i in range(1, len(word)):
        j = prefix[i - 1]
        while j and word[i] != word[j]:
            j = prefix[j - 1]
        if word[i] == word[j]:
            j += 1
        prefix[i] = j
    length = len(word) - prefix[-1]
    return length if len(word) % length == 0 else len(word)


def refine(weights, labels, generator):
    """Return the coarsest equitable partition refining the given labels.

    Sites are indexed from 0 to p-1 in known cyclic order. weights[a] is
    the weight from x to x+a modulo p. Both sequences must have the same
    prime length p. Supply a primitive root modulo p as generator.

    Use exact weights (e.g. integers or fractions) and labels with exact
    equality. Output labels identify groups by equality only. Renaming them
    does not change the partition. See docs/partitions.md for the argument and costs.
    """
    p = len(weights)
    if len(labels) != p:
        raise ValueError("weights and labels must have the same length")
    offsets = _offsets(p, generator)
    if all(weights[a] == weights[1] for a in offsets):
        return tuple(labels)

    # Every nonsingleton orbit has the same mean in the prime field.
    # Any proper initial class must have that mean if such a grouping exists.
    block = [i for i, label in enumerate(labels) if label == labels[0]]
    if len(block) == p:
        return tuple(labels)
    center = sum(block) * pow(len(block), -1, p) % p

    # A rotation of this word is a multiplier preserving weights and labels.
    word = [(weights[a], labels[(center + a) % p]) for a in offsets]
    period = _period(word)
    result = [-1] * p
    for j, a in enumerate(offsets):
        result[(center + a) % p] = j % period
    return tuple(result)
