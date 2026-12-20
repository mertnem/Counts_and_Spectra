"""Verify the finite table in the paper. Standard Python 3.10 or later.

Run python3 check_counts.py for orders 2 through 9, or
python3 check_counts.py 10 for all the rows. Isomorphism testing is the
slow step. For each row the last column lists all width-at-most-two counts.
"""
from itertools import combinations, permutations, product
from collections import defaultdict
import sys


def members(mask):
    return [i for i in range(mask.bit_length()) if (mask >> i) & 1]


def lattices(downs, n):
    """Add elements in linear extension order. A mask includes the element."""
    k = len(downs)
    if k == n - 1:
        yield downs + [(1 << n) - 1]
        return
    # Each intersection with an old principal ideal must be principal.
    # This simultaneously enforces downward closure and existence of meets.
    prior = set(downs)
    for mask in range(1, 1 << k, 2):
        if all((old & mask) in prior for old in downs):
            yield from lattices(downs + [mask | (1 << k)], n)


def canonical(downs):
    """Canonical order matrix, permuting only within isomorphism invariants."""
    groups = defaultdict(list)
    for i, mask in enumerate(downs):
        up_size = sum((old >> i) & 1 for old in downs)
        groups[mask.bit_count(), up_size].append(i)
    choices = [permutations(groups[g]) for g in sorted(groups)]
    best = None
    for blocks in product(*choices):
        order = sum(blocks, ())
        matrix = tuple(sum(((downs[i] >> j) & 1) << k for k, j in enumerate(order))
                       for i in order)
        if best is None or matrix < best:
            best = matrix
    return best


def inspect(downs):
    n = len(downs)
    ups = [sum(((mask >> j) & 1) << i for i, mask in enumerate(downs))
           for j in range(n)]
    joins = [[ups.index(a & b) for b in ups] for a in ups]
    meets = [[downs.index(a & b) for b in downs] for a in downs]
    edges = [(i, j) for j, mask in enumerate(downs) for i in members(mask)
             if i != j and (ups[i] & mask).bit_count() == 2]

    # Adjoin each edge identification to every congruence obtained so far.
    # Close under all translations by meet and join. Represent each block
    # by its least numerical index, to remove duplicate congruences.
    functions = joins + meets
    congruences = {tuple(range(n))}
    for a, b in edges:
        for blocks in list(congruences):
            if blocks[a] == blocks[b]:
                continue
            v = list(blocks)
            pending = [(a, b)]
            while pending:
                i, j = pending.pop()
                if v[i] == v[j]:
                    continue
                lo, hi = sorted((v[i], v[j]))
                v = [lo if z == hi else z for z in v]
                pending.extend((f[i], f[j]) for f in functions if v[f[i]] != v[f[j]])
            congruences.add(tuple(v))

    skeleton = set()
    for i in range(n):
        for neighbors in ([a for a, b in edges if b == i], [b for a, b in edges if a == i]):
            if len(neighbors) >= 2:
                skeleton.update(neighbors + [i])
    width_at_most_two = all(any((downs[j] >> i) & 1 for i, j in combinations(triple, 2))
                            for triple in combinations(range(n), 3))
    return len(congruences), len(skeleton), width_at_most_two


def check(n):
    seen, counts, narrow = set(), set(), set()
    equalities = width_two = 0
    for lattice in lattices([1], n):
        key = canonical(lattice)
        if key in seen:
            continue
        seen.add(key)
        m, k, w = inspect(lattice)
        counts.add(m)
        # Use integers only, so equality in the sharp bound is exact.
        assert (m**4 << k) <= (1 << (4 * (n - 1)))
        if k > 0 and (m**4 << k) == (1 << (4 * (n - 1))):
            equalities += 1
        if w:
            width_two += 1
            narrow.add(m)
            assert m % 3 != 0
    print(n, len(seen), width_two, len(counts), len(narrow), equalities, sorted(narrow), flush=True)


if __name__ == "__main__":
    max_order = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    print("n all_lattices narrow_lattices a a2 nonchain_equalities narrow_counts", flush=True)
    for order in range(2, max_order + 1):
        check(order)
