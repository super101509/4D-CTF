import sympy as sp, math
N, d0, dh, k = sp.symbols('N d0 d_h k', positive=True)
cut3D = N**sp.Rational(2,3)                       # vectors/step across bisection of an M^3 cube
cutFat = sp.sqrt(N)*sp.log(N)                     # Theta(sqrt N log N), Thm 5.9(iii)/5.10 proof
work_step = N*d0*dh
attn = N**2*d0
print("== Table 7 recomputation (lower bounds T >= B_vec/Cut_vec) ==")
for name, B in [("modular p=3/4", N**sp.Rational(3,4)), ("expander p=1", N)]:
    T3 = sp.simplify(B/cut3D); TF = sp.simplify(B/cutFat)
    print(f"{name}: T_3D >= {T3}, T_FatRG >= {TF}; work_3D >= {sp.simplify(T3*work_step)}; ratio attn/work_3D <= {sp.simplify(attn/(T3*work_step))}")
# generic achievable bound on an M^3 mesh for any bounded-degree graph: O(M)=O(N^(1/3)) per round (h-relation routing)
T3_up = N**sp.Rational(1,3)
print("generic achievable T_3D = O(N^(1/3)) => guaranteed gain attn/work >=", sp.simplify(attn/(T3_up*work_step)))
print("so for p=3/4 the gain lies between Omega(N^(2/3)/d_h) [proved by generic routing] and O(N^(11/12)/d_h) [paper's 'Omega']")
print("expander check: N^(4/3) d0 dh << N^2 d0  <=> N >> d_h^(3/2):", sp.solve(sp.Eq(N**sp.Rational(4,3)*dh, N**2), N))
# binary tree dilation lower bound in Z^3 (L1 metric): all nodes within D*h of root image
def ball3(R):  # number of Z^3 points with |x|+|y|+|z| <= R
    return (4*R**3 + 6*R**2 + 8*R + 3)//3
print("\n== complete binary tree (treewidth 1, Rent p=0) into 3D mesh: dilation lower bound vs claimed T=O(k log N) ==")
for hgt in [19, 29, 39, 59, 89]:
    n = 2**(hgt+1) - 1
    R = 0
    lo, hi = 0, 10**12
    while lo < hi:
        mid = (lo+hi)//2
        if ball3(mid) >= n: hi = mid
        else: lo = mid+1
    R = lo
    D = math.ceil(R/hgt)
    print(f"N=2^{hgt+1}-1: dilation >= {D} (radius {R} needed, height {hgt}); compare k*log2 N with k=1: {hgt+1};  N^(1/3)/log2 N = {n**(1/3)/(hgt+1):.1f}")
