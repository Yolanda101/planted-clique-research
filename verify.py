"""Verify the fixed-size planted-clique likelihood ratio on all graphs of order <= 6.

The default cases compare every individual Fourier coefficient and every degree
cutoff. All probabilities and norms are computed exactly using the standard library.
"""

from fractions import Fraction
from itertools import combinations
from math import comb


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def enumerate_plantings(n, k, edges):
    """Count all (planted set, unforced edge configuration) for each graph."""
    edge_index = {edge: i for i, edge in enumerate(edges)}
    graph_count = 1 << len(edges)
    multiplicities = [0] * graph_count
    clique_masks = []
    for vertices in combinations(range(n), k):
        required = sum(1 << edge_index[e] for e in combinations(vertices, 2))
        clique_masks.append(required)
        free = (graph_count - 1) ^ required
        subset = free
        while True:
            multiplicities[required | subset] += 1
            if subset == 0:
                break
            subset = (subset - 1) & free
    return multiplicities, clique_masks


def fourier_sums(values):
    """Walsh sums for the parity convention (-1)^(number of present edges)."""
    output = values.copy()
    half = 1
    while half < len(output):
        for start in range(0, len(output), 2 * half):
            for left in range(start, start + half):
                right = left + half
                a, b = output[left], output[right]
                output[left], output[right] = a + b, a - b
        half *= 2
    return output


def support_group_mass(n, k, degree):
    """Squared mass at one exact degree, grouped by vertices incident to edges."""
    mass = Fraction(0)
    for vertices in range(k + 1):
        # Inclusion-exclusion removes the isolated vertices on this fixed set.
        labeled_graphs = sum(
            (-1) ** (vertices - kept) * comb(vertices, kept)
            * choose(comb(kept, 2), degree)
            for kept in range(vertices + 1)
        )
        coefficient = Fraction(comb(n - vertices, k - vertices), comb(n, k))
        mass += comb(n, vertices) * labeled_graphs * coefficient ** 2
    return mass


def overlap_mass(n, k, degree):
    """Average the number of degree-edge sets inside two plants' intersection."""
    numerator = sum(
        choose(k, overlap) * choose(n - k, k - overlap)
        * choose(comb(overlap, 2), degree)
        for overlap in range(k + 1)
    )
    return Fraction(numerator, comb(n, k))


def verify_case(n, k):
    edges = list(combinations(range(n), 2))
    edge_count = len(edges)
    multiplicities, clique_masks = enumerate_plantings(n, k, edges)
    total = comb(n, k) * (1 << (edge_count - comb(k, 2)))
    if sum(multiplicities) != total:
        raise AssertionError(f"planting sample-space size disagrees for n={n}, k={k}")

    expected_cliques = Fraction(comb(n, k), 1 << comb(k, 2))
    for graph, multiplicity in enumerate(multiplicities):
        clique_count = sum((graph & mask) == mask for mask in clique_masks)
        density = Fraction(multiplicity * len(multiplicities), total)
        if density != clique_count / expected_cliques:
            raise AssertionError(f"likelihood ratio disagrees for graph {graph}")

    # XOR parity is -1 on an odd number of present edges. The paper takes
    # each present edge to +1, which introduces the sign (-1)^degree below.
    raw_sums = fourier_sums(multiplicities)
    vertex_mask = [0] * len(raw_sums)
    edge_vertices = [(1 << u) | (1 << v) for u, v in edges]
    squares = [0] * (edge_count + 1)
    for mask, value in enumerate(raw_sums):
        if mask:
            last_bit = mask & -mask
            vertex_mask[mask] = vertex_mask[mask ^ last_bit] | edge_vertices[last_bit.bit_length() - 1]
        v = vertex_mask[mask].bit_count()
        degree = mask.bit_count()
        coefficient = Fraction((-1) ** degree * value, total)
        if coefficient != Fraction(choose(n - v, k - v), comb(n, k)):
            raise AssertionError(f"Fourier coefficient disagrees for edge mask {mask}")
        squares[degree] += value * value

    norms = []
    current = Fraction(0)
    for degree, square_sum in enumerate(squares):
        mass = Fraction(square_sum, total * total)
        if mass != support_group_mass(n, k, degree) or mass != overlap_mass(n, k, degree):
            raise AssertionError(f"degree mass disagrees for n={n}, k={k}, degree={degree}")
        current += mass
        norms.append(current)
    return len(multiplicities), norms


if __name__ == "__main__":
    print("n k  labeled graphs   D=0    D=1     D=2     all degrees")
    for n, k in [(4, 0), (4, 2), (4, 4), (5, 3), (6, 3), (6, 4)]:
        graph_count, norms = verify_case(n, k)
        print(f"{n} {k}  {graph_count:>14}   {norms[0]!s:>3}  {norms[1]!s:>5}"
              f"  {norms[2]!s:>6}  {norms[-1]!s:>12}")
    print("All likelihood ratios, Fourier coefficients and degree cutoffs agree exactly.")
