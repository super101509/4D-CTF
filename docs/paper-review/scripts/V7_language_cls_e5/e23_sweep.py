import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from e23_sim import simulate, check_tree, grid_maze
tot = {}
for dt in [0.05, 0.1, 0.2]:
    agg = dict(runs=0, fail=0, recross=0, nocr=0, ptrbad=0, cyc=0)
    for sd in range(10):
        for extra in [0.0, 0.15, 0.3]:
            adj, st = grid_maze(45, 'perfect', extra, 100+sd)
            res = simulate(adj, st, dt=dt, Tmax=400000)
            ok, cyc = check_tree(res, st)
            agg['runs'] += 1; agg['fail'] += (not res['all_crossed'])
            agg['recross'] += res['recross_events']; agg['nocr'] += res['crossed_without_crossed_nb']
            agg['ptrbad'] += res['ptr_to_uncrossed']; agg['cyc'] += cyc
    print("dt=",dt, agg)
