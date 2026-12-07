# Subset-sum -> unbounded walk reachability on a layered DAG with labels in S_k (k = sum of primes, group order exponential in #primes)
import itertools, random
from sympy.combinatorics import Permutation
from sympy import primerange
random.seed(3)
primes = list(primerange(2, 30))          # 2..29, product ~ 6.5e9
k = sum(primes); M = 1
cyc, off = [], 0
for p in primes:
    cyc.append(list(range(off, off+p))); off += p; M *= p
c = Permutation(cyc, size=k)
def cpow(e):  # c^e computed per cycle (poly time even for huge e)
    arr = list(range(k)); off = 0
    for p in primes:
        r = e % p
        for i in range(p): arr[off+i] = off + (i + r) % p
        off += p
    return Permutation(arr)
ok = tot = 0
for trial in range(300):
    n = random.randint(3, 9)
    a = [random.randint(1, 10**8) for _ in range(n)]
    T = sum(random.sample(a, random.randint(0, n))) if random.random() < 0.5 else random.randint(0, sum(a))
    # DAG: layers 0..n, two parallel arcs per layer labelled I or c^{a_i}; any s->t walk = one choice per layer
    target = cpow(T)
    reach = set([Permutation(list(range(k))).array_form.__repr__()])
    cur = [Permutation(list(range(k)))]
    for ai in a:
        g = cpow(ai)
        nxt = {}
        for x in cur:
            for y in (x, x*g):
                nxt[repr(y.array_form)] = y
        cur = list(nxt.values())
    dag_yes = any(x == target for x in cur)
    brute_yes = any(sum(s) == T for r in range(n+1) for s in itertools.combinations(a, r))
    ok += (dag_yes == brute_yes); tot += 1
print(f"k={k}, |<c>|={M}; DAG walk-reachability == subset-sum on {ok}/{tot} instances")
