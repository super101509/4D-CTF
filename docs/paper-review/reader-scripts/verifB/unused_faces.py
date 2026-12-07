import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from complex import build, cell_faces
for (X0, Y0) in [(5,3),(3,2),(6,6),(33,20),(257,3)]:
    K = build(X0, Y0)
    allF = K['Psq']+K['Ptri']+K['Ptrap']
    use = {frozenset(f): 0 for f in allF}
    for cell in K['CA']+K['CB']+K['CC']:
        for f in cell_faces(K, cell): use[frozenset(f)] += 1
    unused = [f for f in allF if use[frozenset(f)] == 0]
    kinds = {}
    for f in unused:
        k = 'sq' if f in K['Psq'] else ('tri' if f in K['Ptri'] else 'trap')
        kinds[k] = kinds.get(k, 0) + 1
    print((X0, Y0), 'Xz', K['Xz'], 'Yz', K['Yz'], 'unused faces:', len(unused), kinds, unused[:4])
