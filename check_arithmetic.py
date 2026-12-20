"""Verify transfer counts, rate certificates and graph proportions in the paper."""
from fractions import Fraction as F
from itertools import product
from math import log2, sqrt, ceil


def transfer(t, vec, diagonal=False):
    a, b = vec
    v = 2 ** (t - 4)
    return ((v + 1)*a, 2*b) if diagonal else (v*a+b, a+b)


def word(ts, diagonal=False):
    vec = (1, 1)
    for t in ts:
        vec = transfer(t, vec, diagonal)
    return vec


assert word([5, 5, 6]) == (37, 13)
assert word([5, 6, 5]) == (33, 19)
assert word([5, 6, 7, 5]) == (253, 136)
assert word([5, 7, 6, 5]) == (249, 140)
s = 4 + ceil(log2(10 * 135))
assert s == 15
assert sum(word([5, 6, 7, 5, s])) == 518669
assert sum(word([5, 7, 6, 5, s])) == 510481
assert sum(word([5, 5, 5])) == 34
assert sum(word([5, 5, 5], True)) == 35
print("Transfer counts verified.")

# The two rate tests use only integer and rational arithmetic.
upper_cost = {t: 2**(t - 2) * (2**(t - 4) + F(2, 3)) for t in range(5, 15)}
ks = [360, 237, 153, 97, 62, 39, 24, 15, 9, 6]
assert sum(ks) == 1002
assert all(k**3 * upper_cost[t] < 1000**3 for t, k in enumerate(ks, start=5))
extra = [upper_cost[5]*16*5, upper_cost[5]**2*8*3]
costs = [upper_cost[t] for t in range(5, 12)] + extra
ks = [342, 221, 139, 87, 54, 33, 20, 73, 38]
assert sum(ks) == 1007
assert all(k**20 * B**7 < 1000**20 for k, B in zip(ks, costs))
print("Both rational certificates verified.")


def root(h):
    tau = (sqrt(5) - 1) / 2
    c = [t-2+log2(2**(t-4)+tau) for t in range(5, h+1)]
    lo, hi = 0.0, 1.0
    for _ in range(55):
        mid = (lo + hi) / 2
        if sum(2**(-mid*x) for x in c) > 1:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


print("Three-piece exponent", 3*log2(3)/(12+log2(135)))
for h in (14, 20):
    print("rho", h, root(h))


def proportion(pairs):
    n = 1 + max(max(pair) for pair in pairs)
    count = sum(2**sum(v[i] * v[j] for i, j in pairs) for v in product((0, 1), repeat=n))
    return F(count, 2**(n+len(pairs)))


graphs = [[(0, 1), (1, 2), (0, 2)], [(0, 1), (0, 2), (0, 3)],
          [(0, 1), (1, 2), (2, 3)], [(0, 1), (1, 2), (3, 4)],
          [(0, 1), (2, 3), (4, 5)]]
assert list(map(proportion, graphs)) == [F(18,64), F(35,128), F(34,128), F(65,256), F(125,512)]
print("The five three-edge proportions are correct.")

assert [5*2**m for m in range(6)] == [5,10,20,40,80,160]
assert [2**(m+1)+3 for m in range(6)] == [5,7,11,19,35,67]
for ts, diagonal, expected in [
    ([5,5],False,(8,5)), ([5,5],True,(9,4)),
    ([5,5,5],False,(21,13)), ([5,5,5],True,(27,8)),
    ([5,6,7,5,15],False,(518280,389)),
    ([5,7,6,5,15],False,(510092,389))]:
    assert word(ts,diagonal) == expected
print("Pentagon and final vector tables verified.")
