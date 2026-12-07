import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp
from check_mhfatrg import assemble
for (X0, Y0) in [(4, 4), (8, 8), (16, 16), (6, 6), (5, 5), (15, 15), (12, 12)]:
    Kmat, mass, info = assemble(X0, Y0, K0=1, dh=2)
    A = (sp.diags(mass**-0.5) @ Kmat @ sp.diags(mass**-0.5)).toarray()
    ev = np.linalg.eigvalsh(A)
    print(f'{X0}x{Y0}: smallest eigenvalues of M^-1/2 K M^-1/2 (U=I):', np.array2string(ev[:3], precision=3))
