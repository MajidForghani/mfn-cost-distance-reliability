"""Diagnostic for Appendix A's charging argument, not a proof of the asymptotic bound.
Independent lexicographic products, positive bounds after zero-bound compression.
No experimental solver is modified.
"""
from collections import defaultdict
from itertools import product


def audit(U, solutions):
    k = len(U)
    prior_end = 0
    used = set()
    blocks = 0
    for e in range(1, len(solutions)):
        old, new = solutions[e-1], solutions[e]
        j = next(i for i in range(k) if old[i] != new[i])
        r = max(i for i in range(k) if old[i] > 0)
        assert new[j] == old[j] + 1
        assert j == max(i for i in range(r) if old[i] < U[i])
        assert sum(new[j+1:]) == sum(old[j+1:]) - 1
        if not any(new[j+1:]):
            continue
        b = next(i for i in range(j+1, k) if new[i] > 0)
        h = k - 1 - max(r, b)
        if h == 0:
            continue
        i = max(q for q in range(j+1, k) if new[q] < U[q])
        assert i <= b and i < k-1
        assert new[i+1:] == U[i+1:]
        end = e + k - 1 - i
        assert e > prior_end and end < len(solutions)
        prior_end = end
        blocks += 1
        for a in range(1, k-i):
            deficit = i + a
            x = solutions[e+a]
            assert solutions[e+a-1][-1] == U[-1] > 0
            expected = new[:i] + (new[i]+1,) + U[i+1:deficit] + (U[deficit]-1,) + U[deficit+1:]
            assert x == expected, (U, old, new, e, a, expected, x)
        for q in range(max(r,b)+1, k):
            assert old[q] == 0 and new[q] == U[q]
            t = e + q - i
            assert t not in used
            used.add(t)
    assert len(used) <= max(0, len(solutions)-1)
    return blocks, len(used), max(0, len(solutions)-1)


def main():
    systems = blocks = charges = transitions = 0
    for k in range(1, 7):
        for U in product(range(1, 4), repeat=k):
            groups = defaultdict(list)
            for f in product(*(range(u+1) for u in U)):
                groups[sum(f)].append(f)
            for F in groups.values():
                b, c, t = audit(U, F)
                systems += 1; blocks += b; charges += c; transitions += t
    # Explicit trace used in the proof (one-based indices in the manuscript).
    U = (1,)*8
    F = [x for x in product(range(2), repeat=8) if sum(x)==4]
    e = F.index((1,0,0,0,0,1,1,1))
    assert F[e-1:e+4] == [(0,1,1,1,1,0,0,0), (1,0,0,0,0,1,1,1), (1,0,0,0,1,0,1,1), (1,0,0,0,1,1,0,1), (1,0,0,0,1,1,1,0)]
    audit(U, F)
    print(f'{systems:,} positive-bound systems; {transitions:,} transitions; {blocks:,} positive-charge blocks; {charges:,} distinct charges; all interval and trace assertions passed.')
    print('The eight-coordinate illustrative trace also agrees with independent lexicographic enumeration.')


if __name__ == '__main__':
    main()
