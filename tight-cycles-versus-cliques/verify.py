"""Finite tree and cut checks for tight cycles versus cliques.
Use Python 3.9+ without -O. No extra packages.
A leaf is None. A pair of children is an internal node. Ranks start at 0.
"""
from functools import lru_cache
from math import comb


@lru_cache(None)
def trees(n):
    if n == 1:
        return (None,)
    return tuple((a, b) for i in range(1, n)
                 for a in trees(i) for b in trees(n-i))


@lru_cache(None)
def size(t):
    return 1 if t is None else size(t[0]) + size(t[1])


def erase(t, i):
    a, b = t
    if i < size(a):
        return b if a is None else (erase(a, i), b)
    return a if b is None else (a, erase(b, i-size(a)))


def monotone(t, up):
    while t is not None:
        if t[int(up)] is not None:
            return False
        t = t[1-int(up)]
    return True


def cut(n, d):
    assert 0 < d < n
    return 'L'*d + 'R'*(n-d)


def omit(word, i):
    return word[:i] + word[i+1:]


def extra_types(r, z, q):
    # (d,p) specifies a root cut d, then a cut p on the larger side
    # if p is not None.
    if r == 5:
        return ((2, 2),) if z != 2 % q else ((3, 1),)
    if r == 6:
        return ((3, None),) if z != 3 % q else ((2, 3), (4, 1))
    return ((3, None),) if z != 3 % q else ((4, None),)


def check_shapes(r, types):
    # Equal face shapes must have equal parent counts and equal surviving
    # labels, even for the two simultaneous types at r = 6.
    faces = {}
    selected = 0
    for t in trees(r):
        a, b = t
        for d, p in types:
            if size(a) != d:
                continue
            larger = a if size(a) > size(b) else b
            if p is not None and size(larger[0]) != p:
                continue
            selected += 1
            for i in range(r):
                f = erase(t, i)
                assert not monotone(f, True) and not monotone(f, False)
                assert size(f) == r-1
                signature = d, omit(cut(r, d), i)
                assert faces.setdefault(f, signature) == signature
    assert selected > 0
    return selected


def check_monotone(r):
    for up in (True, False):
        t, = [tree for tree in trees(r) if monotone(tree, up)]
        gaps = list(range(1, r))
        if not up:
            gaps.reverse()
        for d in range(1, r-1):
            # With reflected coordinates on descending gaps, lower labels
            # read from left to right are always in increasing rank order.
            lower = cut(r-1, d)
            full = ('L'+lower) if up else (lower+'R')
            assert full == cut(r, d + int(up))
            for i in range(r):
                face = erase(t, i)
                assert monotone(face, up) and not monotone(face, not up)
                rem = [j for j in range(r) if j != i]
                smaller = [max(gaps[a:b]) for a, b in zip(rem, rem[1:])]
                induced = ''.join(lower[gaps.index(g)] for g in smaller)
                lifted = ('L'+induced) if up else (induced+'R')
                assert lifted == omit(full, i)


def check_residues(r):
    options = set()
    for q in range(2, 2*r+2):
        for z in range(q):
            if r == 4:
                d = 1 if z != 1 % q else 2
                assert d % q != z
                continue
            types = extra_types(r, z, q)
            options.add(types)
            for d, _ in types:
                assert d % q != z
            for inc in (0, 1):
                for d in range(1, r-1):
                    if d % q != (z-inc) % q:
                        assert (d+inc) % q != z
    return sorted(options)


def main():
    if not __debug__:
        raise SystemExit('Run without -O so assertions are enabled.')
    check_residues(4)
    for r in range(5, 13):
        assert len(trees(r)) == comb(2*r-2, r-1)//r
        check_monotone(r)
        totals = [check_shapes(r, t) for t in check_residues(r)]
        print(f'r={r:2d}   trees={len(trees(r)):5d}   extra shapes by rule={totals}   OK')
    print('All finite checks passed.')


if __name__ == '__main__':
    main()
