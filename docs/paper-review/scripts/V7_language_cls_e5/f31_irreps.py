from sympy.utilities.iterables import partitions
from math import factorial
def hook_dim(p):
    # p: list of row lengths (non-increasing)
    n = sum(p); cols = [sum(1 for r in p if r > j) for j in range(p[0])]
    prod = 1
    for i, r in enumerate(p):
        for j in range(r):
            prod *= (r - j - 1) + (cols[j] - i - 1) + 1
    return factorial(n)//prod
n = 10
dims = []
for part in partitions(n):
    p = sorted([k for k, m in part.items() for _ in range(m)], reverse=True)
    dims.append((hook_dim(p), tuple(p)))
dims.sort()
print("smallest irrep dimensions of S_10:", dims[:6])
print("sum of squares check:", sum(d*d for d,_ in dims) == factorial(n))
