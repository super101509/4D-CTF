import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from e23_sim import simulate, check_tree, grid_maze, plus_graph
for kind, extra, seeds in [('serpentine',0,[0]), ('perfect',0,[0,1,2]), ('perfect',0.15,[0,1,2]), ('open',0,[0])]:
    for sd in seeds:
        for dt in [0.05, 0.2]:
            for od in [False]:
                adj, st = grid_maze(45, kind, extra, sd)
                res = simulate(adj, st, dt=dt, overdamped=od, Tmax=400000)
                deg = np.array([len(a) for a in adj])
                ok, cyc = check_tree(res, st)
                print(f"{kind:10s} extra={extra} seed={sd} dt={dt} od={od} deg4={int((deg==4).sum())} steps={res['t']} all={res['all_crossed']} crossed={res['ncrossed']}/{res['n']} recross={res['recross_events']} noCrossedNb={res['crossed_without_crossed_nb']} ptrUncrossed={res['ptr_to_uncrossed']} tree_ok={ok} cyc={cyc}")
