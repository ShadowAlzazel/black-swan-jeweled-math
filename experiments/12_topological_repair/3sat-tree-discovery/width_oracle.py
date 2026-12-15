"""Exact width oracle for at most eleven repairs.

The full and projected columns are packed binary vectors. The projected
columns must be the images of the full columns under a common linear map.
At a tree node S, the feasible partial syndromes for any globally feasible
target have dimension rank(full[S]) - rank(projected all) +
rank(projected outside S).

For a leaf set S, every rooted binary tree splits at its root into two
nonempty complementary parts A and B. Its width is the largest of d(S)
and the widths of the two subtrees. Minimizing over those splits gives
the recurrence used here. Forcing the least significant bit of S into A
visits each unordered split once, with O(3^n) split visits overall.
"""

MAX_COLUMNS = 11


def _rank(vectors):
    pivots = {}
    for vector in vectors:
        while vector:
            pivot = vector.bit_length() - 1
            previous = pivots.get(pivot)
            if previous is None:
                pivots[pivot] = vector
                break
            vector ^= previous
    return len(pivots)


def _selected(vectors, mask):
    while mask:
        bit = mask & -mask
        yield vectors[bit.bit_length() - 1]
        mask ^= bit


def optimal_tree_width(full, projected):
    """Find the minimum of the peak live dimension across all binary trees.

    Include both leaves and root when measuring the peak. An empty repair
    set has width zero.
    """
    full, projected = tuple(full), tuple(projected)
    size = len(full)
    if len(projected) != size or size > MAX_COLUMNS:
        raise ValueError(f"expected equally many full and projected columns, at most {MAX_COLUMNS}")
    if any(type(value) is not int or value < 0 for value in full + projected):
        raise ValueError("columns must be nonnegative packed binary integers")
    offset = max(full, default=0).bit_length()
    joint = (value | (charge << offset) for value, charge in zip(full, projected))
    if _rank(joint) != _rank(full):
        raise ValueError("projected columns must come from a common linear map")

    whole = (1 << size) - 1
    projected_rank = _rank(projected)
    best = [0] * (whole + 1)
    for mask in range(1, whole + 1):
        dimension = (_rank(_selected(full, mask)) - projected_rank
                     + _rank(_selected(projected, whole ^ mask)))
        anchor = mask & -mask
        remainder = mask ^ anchor
        if not remainder:
            best[mask] = dimension
            continue
        best[mask] = size
        # Each nonempty subset of remainder is a possible right subtree.
        right = remainder
        while right:
            left = mask ^ right
            candidate = max(dimension, best[left], best[right])
            best[mask] = min(best[mask], candidate)
            if best[mask] == dimension:
                break
            right = (right - 1) & remainder
    return best[whole]


def _check_small_cases():
    """Compare with bottom-up merge enumeration and explicit syndrome sets."""
    from functools import lru_cache
    from itertools import combinations
    from random import Random

    rng = Random(582421)
    for _ in range(100):
        size = rng.randint(1, 6)
        full = [rng.randrange(16) for _ in range(size)]
        images = [rng.randrange(8) for _ in range(4)]

        def projection(value):
            output = 0
            for image in _selected(images, value):
                output ^= image
            return output

        sums = [0]
        for column in full:
            sums += [value ^ column for value in sums]
        target = projection(rng.choice(sums))
        feasible = [selection for selection, value in enumerate(sums) if projection(value) == target]
        widths = [(len({sums[mask & choice] for choice in feasible}) - 1).bit_length()
                  for mask in range(1 << size)]

        @lru_cache(maxsize=None)
        def finish(groups):
            if len(groups) == 1:
                return widths[groups[0]]
            return min(
                max(widths[left | right], finish(tuple(sorted(
                    [mask for mask in groups if mask != left and mask != right]
                    + [left | right]
                ))))
                for left, right in combinations(groups, 2)
            )

        leaves = tuple(1 << bit for bit in range(size))
        expected = max(max(widths[leaf] for leaf in leaves), finish(leaves))
        assert optimal_tree_width(full, map(projection, full)) == expected
    assert optimal_tree_width([], []) == 0
    assert optimal_tree_width([1, 2, 3], [1, 2, 3]) == 1
    assert optimal_tree_width([1, 2, 3], [0, 0, 0]) == 2


if __name__ == "__main__":
    _check_small_cases()
    print("Verified 100 small cases against exact syndrome sets and merge enumeration.")
