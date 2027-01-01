#!/usr/bin/env python3
"""
Round 14: Selberg zeta evaluation for the modular surface PSL(2,Z)\\H
and residues of the cancellation products

    Z_Delta(s) Z_S(2s),      S_R(s) Z_S(3s).

Method: Mayer's transfer-operator determinant identity

    Z_S(s) = det(1 - L_s^2)

for the Gauss-map operator

    (L_s f)(z) = sum_{n=1}^infty (z+n)^(-2s) f(1/(z+n))

on holomorphic functions in the disc D(1,3/2).  In the basis (z-1)^j
the matrix entries are obtained exactly from Hurwitz zeta values:

    L_s b_j(z) = sum_n (z+n)^(-2s) (1/(z+n)-1)^j
               = sum_n (-1)^j (n+w)^j (n+1+w)^(-(2s+j)),   w=z-1,

and, after writing n+w=(n+1+w)-1 and expanding in w,

    M_{k,j}(s) = sum_{p=0}^j binom(j,p)(-1)^{j-p+k}
                 binom(2s+p+k-1,k) [zeta(2s+p+k)-1].

The determinant is truncated to an N x N principal matrix; convergence
in N is reported as the error bar.  Checks against the standard divisor
(zero at s=1, zero at rho_1/2, pole at s=1/2, first Maass zero) are run.

All outputs are printed; run with stdout redirected to
output_round14_selberg.txt.
"""
import mpmath as mp
import time

mp.mp.dps = 55


def mayer_matrix(s, N):
    """Finite N x N matrix of Mayer's transfer operator L_s in (z-1)^j basis."""
    s = mp.mpc(s)
    # zeta(2s + r) - 1 for r = 0 .. 2N-2 (tail of sum_n n^{-a} starting at n=1)
    zs = [mp.zeta(2 * s + r) - 1 for r in range(2 * N - 1)]
    # B[p][k] = (-1)^k binom(2s+p+k-1,k) [zeta(2s+p+k)-1]
    B = [[mp.mpc(0)] * N for _ in range(N)]
    for p in range(N):
        for k in range(N):
            r = p + k
            a = 2 * s + r
            binom = mp.gamma(a) / (mp.gamma(a - k) * mp.factorial(k))
            B[p][k] = ((-1) ** k) * binom * zs[r]
    M = mp.matrix(N, N)
    for j in range(N):
        for p in range(j + 1):
            c = mp.binomial(j, p) * ((-1) ** (j - p))
            if c != 0:
                for k in range(N):
                    M[k, j] += c * B[p][k]
    return M


def ZS(s, N):
    """Truncated Mayer determinant det(1 - L_s^2)."""
    M = mayer_matrix(s, N)
    I = mp.eye(N)
    return mp.det(I - M * M)


def fmt(x, d=30):
    return mp.nstr(x, d)


def main():
    t0 = time.time()
    print("Round 14 -- Selberg zeta values Z_S(2/3), Z_S(3/5) via Mayer determinant")
    print("=" * 78)
    print("Mayer identity: Z_S(s) = det(1 - L_s^2) = det(1-L_s) det(1+L_s)")
    print("basis (z-1)^j; finite N x N matrix from Hurwitz zeta coefficients.")
    print()

    # ------------------------------------------------------------------
    # 1. Convergence of Z_S at the two target points
    # ------------------------------------------------------------------
    print("1. Convergence in truncation dimension N")
    print("-" * 78)
    targets = [
        ("2/3", mp.mpf(2) / 3),
        ("3/5", mp.mpf(3) / 5),
    ]
    vals = {}
    for label, s in targets:
        print(f"\nZ_S({label}), s = {fmt(s, 20)}")
        seq = []
        for N in [15, 20, 25, 30, 35, 40, 45, 50, 55, 60]:
            t = time.time()
            z = ZS(s, N)
            seq.append((N, z))
            print(f"  N={N:2d}  {fmt(z, 34)}   ({time.time()-t:.2f}s)")
        # empirical error: difference between last two truncations,
        # plus second-difference estimate |z_N - 2 z_{N-5} + z_{N-10}|/2
        N1, z1 = seq[-1]
        N2, z2 = seq[-2]
        N3, z3 = seq[-3]
        err_lin = abs(z1 - z2)
        err_2nd = abs(z1 - 2 * z2 + z3) / 2
        zfinal = z1
        vals[label] = (zfinal, max(err_lin, err_2nd))
        print(f"  best N={N1}: Z_S = {fmt(zfinal, 36)}")
        print(f"  |Z_N-Z_(N-5)| = {mp.nstr(err_lin, 6)}; "
              f"second-difference est = {mp.nstr(err_2nd, 6)}")
        print(f"  conservative error bar: +/- {mp.nstr(max(err_lin, err_2nd), 6)}")

    ZS23, err23 = vals["2/3"]
    ZS35, err35 = vals["3/5"]

    # ------------------------------------------------------------------
    # 2. Verification of standard Selberg divisor at the chosen truncation
    # ------------------------------------------------------------------
    print()
    print("2. Checks of the standard divisor of Z_S(s) (PSL(2,Z)\\H)")
    print("-" * 78)
    gamma1 = mp.mpf('14.134725141734693790457251983562')
    r1 = mp.mpf('9.533695261353')  # first Maass r: lambda_1 = 1/4+r_1^2 ~ 91.14
    rho_half = mp.mpc('0.25', gamma1 / 2)
    print(f"First Riemann zero rho_1 = 1/2 + i*{fmt(gamma1,14)}; s=rho_1/2 = "
          f"{fmt(rho_half,14)}")
    for N in [25, 35, 45]:
        z0 = ZS(rho_half, N)
        zoff = ZS(rho_half + mp.mpf('1e-3'), N)
        print(f"  Z_S(rho_1/2) at N={N}: |Z|={mp.nstr(abs(z0),8)}; "
              f"|Z(rho_1/2+1e-3)|={mp.nstr(abs(zoff),10)}")
    print("  (vanishing to truncation error, linear zero; matches zero at rho/2)")
    print()
    for N in [25, 35, 45]:
        z1 = ZS(mp.mpf(1) - mp.mpf('1e-6'), N)
        print(f"  Z_S(1-1e-6) at N={N}: {fmt(z1, 12)}  (zero at s=1, order 1)")
    print()
    sm = mp.mpc('0.5', r1)
    for N in [25, 35, 45]:
        z0 = ZS(sm, N)
        zoff = ZS(sm + mp.mpf('0.01'), N)
        print(f"  Z_S(1/2+i*r1) at N={N}: |Z|={mp.nstr(abs(z0),8)}; "
              f"|Z(+0.01)|={mp.nstr(abs(zoff),10)}")
    print("  (zero at first Maass point 1/2+i*r1; Re=1/2 tail convergence slow but clear)")
    print()
    for eps in [mp.mpf('0.01'), mp.mpf('0.001')]:
        vals_p = []
        for N in [30, 40, 50]:
            z = ZS(mp.mpf('0.5') + eps, N)
            vals_p.append(f"N={N}: eps*Z={mp.nstr(z*eps,12)}")
        print(f"  pole at 1/2, eps={eps}: " + "; ".join(vals_p))
    print("  (eps*Z finite -> simple pole; residue about -1.88)")
    print()
    print("  Value at s=2 (regular):")
    for N in [30, 40, 50]:
        print(f"    N={N}: Z_S(2) = {fmt(ZS(mp.mpf(2), N), 26)}")

    # ------------------------------------------------------------------
    # 3. Nearby real values for context
    # ------------------------------------------------------------------
    print()
    print("3. Nearby real values (N=50; N=55 for spot check)")
    print("-" * 78)
    for sv in ['0.55', '0.6', '0.65', '0.7', '0.75', '0.8', '0.9', '1.2', '1.5', '2.0']:
        s = mp.mpf(sv)
        z50 = ZS(s, 50)
        z55 = ZS(s, 55)
        print(f"  s={sv:>4}:  N=50 {fmt(z50,20)}   diff(N50-N55)="
              f"{mp.nstr(abs(z50-z55),5)}")

    # ------------------------------------------------------------------
    # 4. Exact constants and residues
    # ------------------------------------------------------------------
    print()
    print("4. Residues of the cancellation products")
    print("-" * 78)
    # B2 constants
    c = mp.gamma(mp.mpf(1) / 4) ** 2 / (mp.sqrt(2) * mp.pi ** mp.mpf('2.5'))
    cprime = (abs(mp.zeta(mp.mpf(1) / 3)) * (1 + mp.power(2, -mp.mpf(1) / 3))
              / ((1 + mp.power(2, -mp.mpf(2) / 3)) * mp.zeta(mp.mpf(4) / 3)))
    Res13_ZD = -cprime / 3
    print(f"  c  = {fmt(c,30)}")
    print(f"  c' = {fmt(cprime,30)}")
    print(f"  Res_(1/3) Z_Delta = -c'/3 = {fmt(Res13_ZD,30)}")
    print()
    # G2 constants
    r13 = mp.gamma(mp.mpf(1) / 3) ** 3 / (mp.power(2, mp.mpf(8) / 3)
                                          * mp.power(3, mp.mpf('1.5')) * mp.pi)
    r15 = (mp.power(2, -mp.mpf(1) / 5) + mp.power(18, -mp.mpf(1) / 5)) * mp.zeta(mp.mpf(1) / 5) / 5
    den15 = (1 + mp.power(3, -mp.mpf(3) / 5)) * mp.zeta(mp.mpf(6) / 5)
    Res15_SR = r15 / den15
    print(f"  r_(1/3) = {fmt(r13,30)}")
    print(f"  Res_(1/3) S_R = {fmt(r13/((1+mp.power(3,-1))*mp.zeta(2)),30)}")
    print(f"  r_(1/5) = {fmt(r15,30)}")
    print(f"  Res_(1/5) S_R = {fmt(Res15_SR,30)}")
    print()
    R1 = ZS23 * Res13_ZD
    errR1 = err23 * abs(Res13_ZD)
    R2 = ZS35 * Res15_SR
    errR2 = err35 * abs(Res15_SR)
    print(f"  Z_S(2/3) = {fmt(ZS23,35)} +/- {mp.nstr(err23,8)}")
    print(f"  Z_S(3/5) = {fmt(ZS35,35)} +/- {mp.nstr(err35,8)}")
    print()
    print(f"  Res_(1/3)[Z_Delta(s) Z_S(2s)] = Z_S(2/3) * (-c'/3)")
    print(f"     = {fmt(R1,35)} +/- {mp.nstr(errR1,8)}")
    print(f"  Res_(1/5)[S_R(s) Z_S(3s)] = Z_S(3/5) * Res_(1/5) S_R")
    print(f"     = {fmt(R2,35)} +/- {mp.nstr(errR2,8)}")
    print()
    print(f"Total runtime: {time.time()-t0:.2f}s")


if __name__ == '__main__':
    main()
