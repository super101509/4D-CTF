# E21: 2-variable XOR-SAT == balance of a signed graph == undirected connectivity in the double cover
import itertools, random
import networkx as nx
import numpy as np
random.seed(7)
def brute(n, clauses):
    for x in itertools.product([0,1], repeat=n):
        if all((x[i] ^ x[j]) == c for (i, j, c) in clauses):
            return True
    return False
def double_cover_sat(n, clauses):
    G = nx.Graph(); G.add_nodes_from((v, b) for v in range(n) for b in (0, 1))
    for (i, j, c) in clauses:
        for b in (0, 1):
            G.add_edge((i, b), (j, b ^ c))
    # UNSAT iff some (v,0) and (v,1) are connected (undirected s-t connectivity -> in L by Reingold)
    return not any(nx.has_path(G, (v, 0), (v, 1)) for v in range(n))
def holonomy_sat(n, clauses):
    # paper's criterion: SAT iff every cycle has holonomy +I, i.e. parity sum of c along every cycle is even
    G = nx.MultiGraph(); G.add_nodes_from(range(n))
    for (i, j, c) in clauses: G.add_edge(i, j, c=c)
    # check fundamental cycles via spanning forest potentials
    pot = {}
    for comp in nx.connected_components(G):
        r = next(iter(comp)); pot[r] = 0
        for (u, v) in nx.bfs_edges(G, r):
            # pick any edge label between u and v (consistency checked below)
            c = next(iter(G.get_edge_data(u, v).values()))['c']; pot[v] = pot[u] ^ c
    return all((pot[i] ^ pot[j]) == c for (i, j, c) in clauses)
agree = 0; tot = 0; nsat = 0
for t in range(3000):
    n = random.randint(2, 9); m = random.randint(1, 14)
    clauses = []
    for _ in range(m):
        i, j = random.sample(range(n), 2); clauses.append((i, j, random.randint(0, 1)))
    b = brute(n, clauses); d = double_cover_sat(n, clauses); hh = holonomy_sat(n, clauses)
    agree += (b == d == hh); tot += 1; nsat += b
print(f"brute force == double-cover connectivity == holonomy criterion on {agree}/{tot} random instances ({nsat} SAT)")
