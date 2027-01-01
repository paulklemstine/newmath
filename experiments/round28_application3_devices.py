#!/usr/bin/env python3
"""
Round 28 Application 3: Berggren fractal Lambda_AC photonic/acoustic devices.

Independent audit + exact 2x2 transfer-matrix benchmark.
Reads/writes only under ~/newmath; ~/lean is never touched.
"""
from fractions import Fraction
from math import gcd, pi, sqrt, log10, atan2
import numpy as np
from numpy import unwrap
import sys

# ----------------------------------------------------------------------------
# 0. Exact IFS geometry (rational arithmetic)
# ----------------------------------------------------------------------------
# Möbius IFS maps on u in [0,1]:
#   g_C(u)=u/(1+2u)   on [0,1/3]
#   g_B(u)=1/(2+u)    on [1/3,1/2]
#   g_A(u)=1/(2-u)    on [1/2,1]
# These are the projective actions of M_C, M_B, M_A from Rounds 24-25.

def mobius_apply(kind, x: Fraction) -> Fraction:
    p, q = x.numerator, x.denominator
    if kind == 'C':
        return Fraction(p, q + 2*p)
    if kind == 'A':
        return Fraction(q, 2*q - p)
    if kind == 'B':
        return Fraction(q, 2*q + p)
    raise ValueError(kind)

def image_interval(kind, lo: Fraction, hi: Fraction):
    # all maps are increasing on [0,1]
    return (mobius_apply(kind, lo), mobius_apply(kind, hi))

def bands_at_depth(kind, N):
    """Return sorted list of closed cylinder intervals for word length N."""
    if kind == 'AC':
        maps = ('C', 'A')
    elif kind == 'Cantor':
        # symmetric middle-third Cantor: x/3 and (x+2)/3
        intervals = [(Fraction(0), Fraction(1))]
        for _ in range(N):
            new = []
            for lo, hi in intervals:
                # x -> (x)/3 on [0,1]
                new.append((lo/3, hi/3))
                # x -> (x+2)/3
                new.append(((lo+2)/3, (hi+2)/3))
            intervals = new
        return sorted(intervals)
    else:
        raise ValueError(kind)
    intervals = [(Fraction(0), Fraction(1))]
    for _ in range(N):
        new = []
        for lo, hi in intervals:
            for m in maps:
                new.append(image_interval(m, lo, hi))
        intervals = new
    return sorted(intervals)

def make_stack(kind, N):
    """
    Return ordered list of layers (material, thickness_fraction) spanning [0,1].
    Material 'H' = IFS attractor cylinders (fractal bands), 'L' = deleted gaps.
    Generations N>=1 have 2^N H layers and 2^N-1 L layers alternating.
    """
    if N == 0:
        return [('H', Fraction(1))]
    bands = bands_at_depth(kind, N)
    # gaps are complement intervals between consecutive bands
    layers = []
    for i, (lo, hi) in enumerate(bands):
        layers.append(('H', hi - lo))
        if i + 1 < len(bands):
            nxt_lo = bands[i+1][0]
            gap = nxt_lo - hi
            if gap > 0:
                layers.append(('L', gap))
            elif gap < 0:
                raise RuntimeError('overlapping cylinders')
    total = sum(t for _, t in layers)
    if total != 1:
        raise RuntimeError(f'stack total {total} != 1')
    return layers

def stack_endpoints(kind, N):
    if N == 0:
        return [Fraction(0), Fraction(1)]
    bands = bands_at_depth(kind, N)
    pts = []
    for i, (lo, hi) in enumerate(bands):
        pts.append(lo)
        pts.append(hi)
        if i + 1 < len(bands):
            nxt_lo = bands[i+1][0]
            if nxt_lo > hi:
                pts.append(nxt_lo)  # gap endpoint = next band start; will dedup adjacent?
    # easier: build from layers
    pts = [Fraction(0)]
    cur = Fraction(0)
    for _, t in make_stack(kind, N):
        cur += t
        pts.append(cur)
    return pts

def frac_str(f):
    return str(f)

def interval_list_str(kind, N):
    layers = make_stack(kind, N)
    cur = Fraction(0)
    out = []
    for mat, t in layers:
        nxt = cur + t
        out.append((mat, cur, nxt, t))
        cur = nxt
    return out

# ----------------------------------------------------------------------------
# 1. Exact 2x2 transfer matrix
# ----------------------------------------------------------------------------
# General lossless transmission-line layer:
#   M_j = [[cos(delta), -i*zeta*sin(delta)],
#          [-i/zeta*sin(delta), cos(delta)]]
# Optical convention (user formula M=[[cos,-i/n sin],[-i n sin,cos]]):
#   zeta_j = 1/n_j, reference zeta0 = 1 (air on both sides).
# Acoustic convention with Z_ac=rho*c/A:
#   zeta_j = Z_j, reference zeta0 = Z_H (narrow tube leads, A_ref=A_H).
#   In normalized units Z_H=1, Z_L=1/4 (so A_L/A_H=4).
#
# For any lossless stack M=[[A,B],[C,D]], det M=1, with equal reference
# impedance zeta0 on both sides:
#   den = A + B/zeta0 + zeta0*C + D
#   t_L = 2/den,  t_R = 2*det(M)/den = 2/den
#   r_L = (A + B/zeta0 - zeta0*C - D)/den
#   r_R = (-A + B/zeta0 - zeta0*C + D)/den
#   T = |t_L|^2, R = |r_L|^2 (and R+T=1 for lossless real zeta)
# ----------------------------------------------------------------------------

def tmm_spectrum(layers_frac, x, zeta_H, zeta_L, zeta0, kind):
    """
    layers_frac: list of (material, Fraction thickness/L)
    x: array of normalized frequency x = L/lambda0 (optical) or L*f/c (acoustic)
    kind: 'optical' or 'acoustic'
    Optical delta_j = 2*pi*n_j*phi_j*x, zeta_j=1/n_j.
    Acoustic delta_j = 2*pi*phi_j*x, zeta_j in normalized Z units.
    Returns dict with T,R,rL,rR,t.
    """
    x = np.asarray(x, dtype=float)
    A = np.ones_like(x, dtype=complex)
    B = np.zeros_like(x, dtype=complex)
    C = np.zeros_like(x, dtype=complex)
    D = np.ones_like(x, dtype=complex)
    for mat, phi in layers_frac:
        phif = float(phi)
        if kind == 'optical':
            # zeta = 1/n; phase = 2*pi*n*phi*x = 2*pi*(phi/zeta)*x
            zeta = zeta_H if mat == 'H' else zeta_L
            delta = 2*pi * phif * x / zeta
        elif kind == 'acoustic':
            zeta = zeta_H if mat == 'H' else zeta_L
            delta = 2*pi * phif * x
        else:
            raise ValueError(kind)
        cd = np.cos(delta)
        sd = np.sin(delta)
        a = cd
        b = -1j * zeta * sd
        c = -1j / zeta * sd
        d = cd
        A, B, C, D = (A*a + B*c, A*b + B*d,
                      C*a + D*c, C*b + D*d)
    den = A + B/zeta0 + zeta0*C + D
    t = 2.0 / den
    rL = (A + B/zeta0 - zeta0*C - D) / den
    rR = (-A + B/zeta0 - zeta0*C + D) / den
    T = np.abs(t)**2
    R = np.abs(rL)**2
    R_R = np.abs(rR)**2
    return dict(T=T, R=R, R_R=R_R, t=t, rL=rL, rR=rR)

def periodic_stack(N, kind, nH=3.48, nL=1.45):
    """
    Matched layer count M=2^(N+1)-1 and matched total physical thickness L=1.
    H layers: 2^N, L layers: 2^N-1, alternating H,L,...,H.
    Optical: quarter-wave at x_Q, with n_H*d_H = n_L*d_L = lambda_Q/4; matched L.
    Acoustic: equal thickness quarter-wave at x_Q=M/4.
    """
    M = 2**(N+1) - 1
    nHc = 2**N
    nLc = 2**N - 1
    layers = []
    if kind == 'optical':
        xQ = (nHc/nH + nLc/nL) / 4.0  # since L=1, lambda_Q=1/xQ
        dH = 1.0 / (4.0 * nH * xQ)
        dL = 1.0 / (4.0 * nL * xQ)
        # convert to Fractions for consistency
        # dH = 1/(4*xQ*H) = nH/(nH*nHc + nL*nLc)? check below
        # xQ = (nHc/nH+nLc/nL)/4 => 4*xQ*nH = nH*nHc/nH + nH*nLc/nL
        # just use float fractions object? we return Fraction via exact ratio formula
        # dH/d? use Fraction from rational values of n? nH/nL decimals; store exact Fraction(348,100) etc.
    # use Fraction-friendly exact for optics and acoustic
    nHf = Fraction(348, 100)
    nLf = Fraction(145, 100)
    if kind == 'optical':
        xQ = (Fraction(nHc)/nHf + Fraction(nLc)/nLf) / 4
        dH = Fraction(1,1) / (4 * nHf * xQ)
        dL = Fraction(1,1) / (4 * nLf * xQ)
    else:
        dH = dL = Fraction(1, M)
        xQ = Fraction(M, 4)
    for i in range(M):
        mat = 'H' if i % 2 == 0 else 'L'
        layers.append((mat, dH if mat == 'H' else dL))
    return layers, xQ

def periodic_equal_stack(N):
    """Periodic equal-thickness H/L alternating, matched M and L (acoustic q-wave)."""
    M = 2**(N+1) - 1
    d = Fraction(1, M)
    return [('H' if i % 2 == 0 else 'L', d) for i in range(M)], Fraction(M, 4)

def toggle_b_gap(layers):
    """
    Identify the central gap [1/3,1/2] (Branch B interval) in a Lambda_AC stack
    and switch its material L<->H. For N>=1 that is the unique layer of length 1/6
    with L material; identify by cumulative interval [1/3,1/2].
    Return new stack with adjacent equal materials merged (physically equivalent).
    """
    out = []
    cur = Fraction(0)
    target = None
    for idx, (mat, t) in enumerate(layers):
        nxt = cur + t
        if cur == Fraction(1,3) and nxt == Fraction(1,2):
            target = idx
            break
        cur = nxt
    if target is None:
        raise RuntimeError('B gap [1/3,1/2] not found as one layer')
    for idx, (mat, t) in enumerate(layers):
        if idx == target:
            mat = 'H' if mat == 'L' else 'L'
        if out and out[-1][0] == mat:
            out[-1] = (mat, out[-1][1] + t)
        else:
            out.append((mat, t))
    return out, target

# ----------------------------------------------------------------------------
# 2. Metrics
# ----------------------------------------------------------------------------
def contiguous_regions(mask):
    """Return list of (start_idx, end_idx) inclusive for True runs."""
    idx = np.flatnonzero(mask)
    if len(idx) == 0:
        return []
    splits = np.where(np.diff(idx) > 1)[0]
    starts = np.r_[idx[0], idx[splits+1]]
    ends = np.r_[idx[splits], idx[-1]]
    return list(zip(starts.tolist(), ends.tolist()))

def metrics(T, x, thresh=0.01):
    dx = x[1] - x[0]
    total_span = x[-1] - x[0]
    cov01 = np.mean(T < 0.01)
    cov05 = np.mean(T < 0.5)
    # passband ripple over T>=0.5
    pb = T[T >= 0.5]
    if len(pb) > 1:
        rip_var = float(np.var(pb))
        rip_pp_db = float(10*np.log10(np.max(pb)/max(np.min(pb),1e-300)))
        rip_rms_db = float(np.sqrt(np.mean((10*np.log10(np.maximum(pb,1e-300)))**2)))
        pass_mean = float(np.mean(pb))
    else:
        rip_var = float('nan'); rip_pp_db = float('nan'); rip_rms_db = float('nan')
        pass_mean = float('nan')
    p90 = T[T >= 0.9]
    if len(p90) > 1:
        rip_var90 = float(np.var(p90))
        rip_pp_db90 = float(10*np.log10(np.max(p90)/max(np.min(p90),1e-300)))
    else:
        rip_var90 = float('nan'); rip_pp_db90 = float('nan')
    # passband T>=0.01 variance (all non-deep-stop points)
    pb2 = T[T >= 0.01]
    rip_var2 = float(np.var(pb2)) if len(pb2)>1 else float('nan')
    # number of distinct T<0.01 stop regions wider than 2 grid points
    regions = contiguous_regions(T < 0.01)
    stop_regions = [(a,b) for a,b in regions if b-a+1 >= 3]
    # local maxima of T with 0.01 <= peak < 0.99 and narrow FWHM (defect needles)
    peaks = []
    for i in range(1, len(T)-1):
        if T[i] > T[i-1] and T[i] >= T[i+1] and T[i] > 0.01:
            half = 0.5*T[i]
            # walk left/right to half max
            jl = i
            while jl > 0 and T[jl] > half:
                jl -= 1
            jr = i
            while jr < len(T)-1 and T[jr] > half:
                jr += 1
            width = (jr - jl) * dx
            if width > 0:
                Q = x[i] / width
                peaks.append((float(x[i]), float(T[i]), float(Q)))
    # max Q among peaks that sit inside/adjacent to a stopband: require surrounding
    # local minimum on a wider window below 0.01? We compute all peaks too.
    return dict(cov01=float(cov01), cov05=float(cov05),
                rip_var=rip_var, rip_var2=rip_var2,
                rip_pp_db=rip_pp_db, rip_rms_db=rip_rms_db,
                pass_mean=pass_mean, rip_var90=rip_var90,
                rip_pp_db90=rip_pp_db90,
                n_stop_regions=len(stop_regions), peaks=peaks,
                minT=float(np.min(T)), maxT=float(np.max(T)))

def needle_summary(T, x, floor=0.01, window=0.4):
    """
    A 'defect needle in a stopband' is a local maximum with T>floor such that
    there exist points with T<floor within +/-window in normalized x on BOTH
    sides (i.e. the peak is enclosed by stopband on both sides). Return best
    (x, T, Q), count of needles, and list. Q is FWHM-based:
    Q = x_peak / Delta_x(FWHM).
    """
    dx = x[1] - x[0]
    peak_mask = (T[1:-1] > T[:-2]) & (T[1:-1] >= T[2:])
    pidx = np.flatnonzero(peak_mask) + 1
    low_idx = np.flatnonzero(T < floor)
    out = []
    if len(low_idx) >= 2:
        for i in pidx:
            if T[i] <= floor:
                continue
            pos = int(np.searchsorted(low_idx, i))
            if pos == 0 or pos >= len(low_idx):
                continue
            il = int(low_idx[pos-1]); ir = int(low_idx[pos])
            if x[i] - x[il] > window or x[ir] - x[i] > window:
                continue
            half = 0.5 * T[i]
            jl = i
            while jl > 0 and T[jl] > half:
                jl -= 1
            jr = i
            while jr < len(T)-1 and T[jr] > half:
                jr += 1
            width = (jr - jl) * dx
            if width > 0:
                out.append((float(x[i]), float(T[i]), float(x[i]/width)))
    if out:
        best = max(out, key=lambda p: p[2])
    else:
        best = None
    return best, len(out), out

# ----------------------------------------------------------------------------
# 3. Geometry audit printout
# ----------------------------------------------------------------------------
def print_geometry():
    print('='*78)
    print('GEOMETRY AUDIT: Lambda_AC from Möbius IFS g_C=u/(1+2u), g_A=1/(2-u)')
    print('='*78)
    print('g_B(u)=1/(2+u) maps [0,1] to [1/3,1/2] (deleted Branch-B gap).')
    print('Fixed points: g_C(0)=0, g_C\'(0)=1; g_A(1)=1, g_A\'(1)=1 (parabolic).')
    print('Images: g_C([0,1])=[0,1/3]; g_A([0,1])=[1/2,1]; gap=[1/3,1/2].')
    print('Asymmetry: |g_C\'(0)|=1, |g_C\'(1)|=1/9; |g_A\'(1)|=1, |g_A\'(0)|=1/4.')
    print('True delta_AC = 0.8289509287 +/- 2e-9 (Round 26/27), NOT 0.703.')
    print('Round 25 bracket [0.80,0.86]; Lean rigorous upper bound only <=49/50.')
    print()
    for N in range(0, 4):
        layers = make_stack('AC', N)
        eps = stack_endpoints('AC', N)
        nb = 2**N
        nL = max(nb-1, 0)
        print(f'--- Lambda_AC generation N={N}: {nb} H bands, {nL} L gaps, {len(layers)} layers ---')
        print('endpoints:', ', '.join(frac_str(e) for e in eps))
        print('layers (M, fraction, cumulative interval):')
        cur = Fraction(0)
        for mat, t in layers:
            nxt = cur + t
            print(f'  {mat}  {frac_str(t):>7}  [{frac_str(cur):>6}, {frac_str(nxt):>6}]')
            cur = nxt
        Ltot = sum(t for m,t in layers if m=='L')
        Htot = sum(t for m,t in layers if m=='H')
        print(f'  total H fraction={frac_str(Htot)} ({float(Htot):.6f}), '
              f'L fraction={frac_str(Ltot)} ({float(Ltot):.6f})')
        # repeat interval gene
        print()
    # Cantor N=2 comparison
    print('--- symmetric middle-third Cantor N=2 (control) ---')
    layers = make_stack('Cantor', 2)
    eps = stack_endpoints('Cantor', 2)
    print('endpoints:', ', '.join(frac_str(e) for e in eps))
    print('layers:', [(m, frac_str(t)) for m,t in layers])
    print()
    # Branch-B gap identity for all N
    for N in range(1,4):
        layers = make_stack('AC', N)
        cur=Fraction(0)
        found=[]
        for i,(m,t) in enumerate(layers):
            nxt=cur+t
            if cur==Fraction(1,3) and nxt==Fraction(1,2):
                found.append((i,m,t))
            cur=nxt
        print(f'N={N}: B-gap [1/3,1/2] as single layer: {found} (0-based index)')
    print()
    # Rational thickness sums = claimed list
    L2 = make_stack('AC',2)
    print('N=2 ordered thicknesses:', [frac_str(t) for m,t in L2])
    print('N=2 thickness sum:', frac_str(sum(t for m,t in L2)))
    print('N=2 * 30 cm:', [float(30*t) for m,t in L2], 'cm; sum=', sum(float(30*t) for m,t in L2))
    print()

# ----------------------------------------------------------------------------
# 4. Benchmark spectra
# ----------------------------------------------------------------------------
def run_benchmark():
    # grids
    x_common = np.linspace(0.1, 5.0, 120001)
    # acoustic 200--6000 Hz on L=0.30 m, c=343 m/s
    c_ac = 343.0
    L_ac = 0.30
    f_ac = np.linspace(200.0, 6000.0, 120001)
    x_ac = f_ac * L_ac / c_ac
    print('='*78)
    print('TMM BENCHMARK')
    print('='*78)
    print(f'Optical: n_H=3.48 (Si), n_L=1.45 (SiO2), zeta=1/n, air reference zeta0=1.')
    print(f'Acoustic: A_L/A_H=4 -> Z_H/Z_L=4; normalized Z_H=1, Z_L=0.25, leads Z0=Z_H=1.')
    print(f'Common normalized range x=L/lambda0 or x=fL/c: [{x_common[0]},{x_common[-1]}], '
          f'{len(x_common)} points.')
    print(f'Acoustic 30 cm range: f=[200,6000] Hz -> x=[{x_ac[0]:.6f},{x_ac[-1]:.6f}].')
    print()

    configs = [
        ('optical', 'optical', 1/3.48, 1/1.45, 1.0, x_common),
        ('acoustic', 'acoustic', 1.0, 0.25, 1.0, x_common),
        ('acoustic30', 'acoustic', 1.0, 0.25, 1.0, x_ac),
    ]

    all_results = {}
    for label, kind, zH, zL, z0, xgrid in configs:
        print('-'*78)
        print(f'CONFIG: {label}')
        print('-'*78)
        rows = []
        for N in range(1, 6):
            stacks = {}
            stacks['Lambda_AC'] = make_stack('AC', N)
            stacks['Cantor'] = make_stack('Cantor', N)
            pstack, xQ = periodic_stack(N, 'optical' if kind=='optical' else 'acoustic')
            stacks['Periodic_QW'] = pstack
            if kind == 'optical':
                estack, xQe = periodic_equal_stack(N)
                stacks['Periodic_equal'] = estack
            # compute
            for name, layers in stacks.items():
                spec = tmm_spectrum(layers, xgrid, zH, zL, z0, 'optical' if kind=='optical' else 'acoustic')
                T = spec['T']; R = spec['R']; RR = spec['R_R']
                err = float(np.max(np.abs(R + T - 1.0)))
                errR = float(np.max(np.abs(RR - R)))
                errRT = float(np.max(np.abs(RR + T - 1.0)))
                m = metrics(T, xgrid)
                best, nn_needles, needle_list = needle_summary(T, xgrid)
                # reflection phase asymmetry
                phL = np.unwrap(np.angle(spec['rL']))
                phR = np.unwrap(np.angle(spec['rR']))
                # wrap phase difference to [-pi,pi] pointwise? compare unwrapped difference after aligning means
                dph = phL - phR
                dph = (dph + pi) % (2*pi) - pi
                phase_asym_rms = float(np.sqrt(np.mean(dph**2)))
                phase_asym_max = float(np.max(np.abs(dph)))
                # left reflection phase nonlinearity: std of group delay? derivative
                rows.append((N, name, m['cov01'], m['cov05'], m['rip_var'], m['rip_var2'],
                             m['rip_pp_db'], m['n_stop_regions'], best, nn_needles,
                             phase_asym_rms, phase_asym_max, err, errRT, xgrid.size))
                print(f'N={N} {name:<15} cov01={m["cov01"]:.4f} cov05={m["cov05"]:.4f} '
                      f'ripVar={m["rip_var"]:.4e} rip90Var={m["rip_var90"]:.4e} '
                      f'ripple90_pp_dB={m["rip_pp_db90"]:.3f} passMean={m["pass_mean"]:.4f} '
                      f'nStop={m["n_stop_regions"]} '
                      f'Qneedle={best[2] if best else float("nan"):.2f} '
                      f'xNeedle={best[0] if best else float("nan"):.4f} '
                      f'Tneedle={best[1] if best else float("nan"):.4f} '
                      f'nNeedles={nn_needles} phAsymRMS={phase_asym_rms:.3f} maxerrRT={err:.2e}')
        all_results[label] = rows
        print()
    return all_results

def run_extra_checks():
    print('='*78)
    print('ENERGY CONSERVATION, MATERIAL ASSIGNMENT, BRANCH-B SWITCH, ACOUSTIC N=2')
    print('='*78)
    x = np.linspace(0.1, 5.0, 120001)
    # optical params
    zH_o, zL_o, z0_o = 1/3.48, 1/1.45, 1.0
    zH_a, zL_a, z0_a = 1.0, 0.25, 1.0

    print('-- Max |R+T-1| over all N=1..5, all x (both configs) --')
    worst = 0.0
    for kind, zH, zL, z0 in [('optical', zH_o, zL_o, z0_o), ('acoustic', zH_a, zL_a, z0_a)]:
        for N in range(1,6):
            for name, layers in [('AC', make_stack('AC',N)), ('Cantor', make_stack('Cantor',N))]:
                spec = tmm_spectrum(layers, x, zH, zL, z0, kind)
                e = float(np.max(np.abs(spec['R'] + spec['T'] - 1.0)))
                worst = max(worst, e)
    print(f'   worst = {worst:.3e}')

    print()
    print('-- N=2 material assignment H<->L (fractal bands high vs low) --')
    layers = make_stack('AC', 2)
    swapped = [('L' if m=='H' else 'H', t) for m,t in layers]
    for kind, zH, zL, z0 in [('optical', zH_o, zL_o, z0_o), ('acoustic', zH_a, zL_a, z0_a)]:
        s1 = tmm_spectrum(layers, x, zH, zL, z0, kind)
        s2 = tmm_spectrum(swapped, x, zH, zL, z0, kind)
        m1 = metrics(s1['T'], x); m2 = metrics(s2['T'], x)
        dT = float(np.max(np.abs(s1['T']-s2['T'])))
        print(f'{kind}: std (bands=H) cov01={m1["cov01"]:.4f} ripVar={m1["rip_var"]:.3e}; '
              f'swapped cov01={m2["cov01"]:.4f} ripVar={m2["rip_var"]:.3e}; max|dT|={dT:.3f}')

    print()
    print('-- Branch-B switch: toggle central gap [1/3,1/2] between L and H --')
    for N in range(2,5):
        layers = make_stack('AC', N)
        switched, idx = toggle_b_gap(layers)
        for kind, zH, zL, z0, xg in [
            ('optical', zH_o, zL_o, z0_o, x),
            ('acoustic', zH_a, zL_a, z0_a, x)]:
            s0 = tmm_spectrum(layers, xg, zH, zL, z0, kind)
            s1 = tmm_spectrum(switched, xg, zH, zL, z0, kind)
            T0, T1 = s0['T'], s1['T']
            contrast = np.abs(T0 - T1)
            imax = int(np.argmax(contrast))
            # find frequency with max T1/T0 where T0 small and T1 high, or max ratio
            # extinction ratio at points with one low other high
            # compute max ratio (T1/T0) and max reverse
            ratio = T1 / np.maximum(T0, 1e-300)
            ratio_r = T0 / np.maximum(T1, 1e-300)
            # only count points where high > 0.5 and low < 0.01
            on_hi = (T1 > 0.5) & (T0 < 0.01)
            off_hi = (T0 > 0.5) & (T1 < 0.01)
            print(f'N={N} {kind}: switched layer idx={idx}; max|dT|={contrast.max():.3f} at x={xg[imax]:.4f} '
                  f'(T0={T0[imax]:.4f}, T1={T1[imax]:.4f}); '
                  f'frac(T1>0.5,T0<0.01)={np.mean(on_hi):.4f}; '
                  f'frac(T0>0.5,T1<0.01)={np.mean(off_hi):.4f}; '
                  f'max T1/T0={ratio.max():.2e} at x={xg[np.argmax(ratio)]:.4f}; '
                  f'max T0/T1={ratio_r.max():.2e} at x={xg[np.argmax(ratio_r)]:.4f}')

    print()
    print('-- B-gap defect-mode quality factor (toggled spectrum, peak T>0.5 inside baseline stopband) --')
    xb = np.linspace(0.1, 5.0, 240001)
    for N in range(2,5):
        layers = make_stack('AC', N)
        switched, idx = toggle_b_gap(layers)
        for kind, zH, zL, z0 in [('optical', zH_o, zL_o, z0_o),
                                 ('acoustic', zH_a, zL_a, z0_a)]:
            s0 = tmm_spectrum(layers, xb, zH, zL, z0, kind)
            s1 = tmm_spectrum(switched, xb, zH, zL, z0, kind)
            T0, T1 = s0['T'], s1['T']
            pk = (T1[1:-1] > T1[:-2]) & (T1[1:-1] >= T1[2:])
            pidx = np.flatnonzero(pk) + 1
            best = None
            w = int(0.2 / (xb[1] - xb[0]))
            for i in pidx:
                if T1[i] <= 0.5:
                    continue
                if T0[max(0,i-w):min(len(xb),i+w)].min() >= 0.01:
                    continue
                half = 0.5*T1[i]; a = i; b = i
                while a > 0 and T1[a] > half: a -= 1
                while b < len(xb)-1 and T1[b] > half: b += 1
                Q = xb[i] / ((b-a)*(xb[1]-xb[0]))
                if best is None or Q > best[2]:
                    best = (float(xb[i]), float(T1[i]), float(Q))
            print(f'  N={N} {kind}: B-defect best (x,T,Q) = '
                  f'{None if best is None else (round(best[0],4), round(best[1],4), round(best[2],1))}')
    print()
    print('-- Acoustic N=2 30 cm tube: exact dimensions and transmission --')
    layers_ac2 = make_stack('AC', 2)
    lengths_cm = [float(30*t) for m,t in layers_ac2]
    print('materials:', ''.join(m for m,t in layers_ac2))
    print('lengths cm:', [round(v,6) for v in lengths_cm], 'sum=', sum(lengths_cm))
    # spectrum on 200-6000 Hz
    c = 343.0; L = 0.30
    f = np.linspace(100.0, 8000.0, 79001)  # 0.1 Hz? 100-8000 / 79000 = 0.1 Hz
    xac = f * L / c
    s = tmm_spectrum(layers_ac2, xac, zH_a, zL_a, z0_a, 'acoustic')
    T = s['T']
    # report at specific bands
    print(f'energy max|R+T-1|={np.max(np.abs(s["R"]+s["T"]-1)):.2e}')
    # stopbands below 8000
    mask_stop = T < 0.01
    regs = contiguous_regions(mask_stop)
    print('Stop regions T<0.01 (Hz) in 100-8000 Hz:')
    for a,b in regs:
        if b-a+1 >= 2:
            print(f'  [{f[a]:7.1f}, {f[b]:7.1f}] Hz  width={f[b]-f[a]:6.1f} Hz, minT={T[a:b+1].min():.2e}')
    # passband / resonances peaks T>0.5 regions? report local maxima and minima
    # values at key frequencies
    keys = [50,60,100,120,150,200,250,300,400,500,600,800,1000,1500,2000,2500,3000,4000,5000,6000]
    print('T at key frequencies (Hz):')
    for kf in keys:
        if kf < f[0]:
            xx = kf*L/c
            val = tmm_spectrum(layers_ac2, np.array([xx]), zH_a, zL_a, z0_a, 'acoustic')['T'][0]
        else:
            idx = int(round((kf-f[0])/(f[1]-f[0])))
            val = T[idx] if 0 <= idx < len(T) else float('nan')
        print(f'  {kf:5d} Hz  x={kf*L/c:.4f}  T={val:.5f}  ({10*log10(max(val,1e-30)):.1f} dB)')
    # max Q peaks in 8000 range
    m = metrics(T, f)  # note x is frequency here okay for Q
    peaks = m['peaks']
    peaks_sorted = sorted(peaks, key=lambda p: -p[2])[:15]
    print('Top Q local maxima in 100-8000 Hz (freq Hz, T, Q):')
    for p in peaks_sorted:
        print(f'  f={p[0]:8.2f} Hz  T={p[1]:.4e}  Q={p[2]:.2f}')
    # average/mean transmission in bands
    for lo,hi in [(20,200),(200,500),(500,2000),(2000,6000),(6000,8000)]:
        if lo < f[0]:
            # compute
            if hi < f[0]: continue
            lo2 = f[0]
        else: lo2 = lo
        sel = (f >= lo2) & (f <= hi)
        if np.any(sel):
            print(f'band {lo}-{hi} Hz: mean T={T[sel].mean():.4e}, frac T<0.01={np.mean(T[sel]<0.01):.3f}, frac T<0.1={np.mean(T[sel]<0.1):.3f}')
    print()

def run_optics_telecom():
    print('='*78)
    print('OPTICAL TELECOM ALIGNMENT CHECK (1310/1550 nm)')
    print('='*78)
    nH, nL = 3.48, 1.45
    zH, zL, z0 = 1/nH, 1/nL, 1.0
    # choose L for N=2 matched periodic QW at 1550 nm
    N=2
    M=2**(N+1)-1
    nHc=2**N; nLc=2**N-1
    xQ=(nHc/nH+nLc/nL)/4
    L_opt = xQ*1.550  # microns, periodic QW at 1550 nm
    print(f'N=2 periodic quarter-wave matched L=1 has x_Q={xQ:.6f};')
    print(f'For lambda_Q=1550 nm choose L={L_opt:.4f} um.')
    print('Then x(1310)=L/1310nm=%.6f, x(1550)=%.6f' % (L_opt/1.310, L_opt/1.550))
    # evaluate T at those x for Lambda_AC and Cantor and periodic
    for name, layers in [('Lambda_AC', make_stack('AC', N)),
                         ('Cantor', make_stack('Cantor', N)),
                         ('Periodic_QW', periodic_stack(N,'optical')[0])]:
        for lam_um in [1.310, 1.550]:
            xx = L_opt/lam_um
            s = tmm_spectrum(layers, np.array([xx]), zH, zL, z0, 'optical')
            print(f'  {name:<12} lambda={lam_um*1000:.0f} nm (x={xx:.4f}): T={s["T"][0]:.5e} R={s["R"][0]:.5e}')
    # If instead choose L so Lambda_AC has a stopband at 1550? scan L for max stop at 1310 and 1550 simultaneously
    # Search L over range for N=2 Lambda_AC maximizing min(-log10 T at 1310, -log10 T at 1550) or average
    Ls = np.linspace(0.5, 5.0, 901) # um
    best = None
    for Lc in Ls:
        xx = np.array([Lc/1.310, Lc/1.550])
        s = tmm_spectrum(make_stack('AC',N), xx, zH, zL, z0, 'optical')
        score = float(np.mean(np.minimum(-np.log10(np.maximum(s['T'],1e-12)), 6)))
        if best is None or score > best[0]:
            best = (score, Lc, s['T'].copy())
    print(f'Best L for Lambda_AC N=2 blocking both 1310 & 1550 nm: L={best[1]:.4f} um, '
          f'score={best[0]:.2f}, T1310={best[2][0]:.2e}, T1550={best[2][1]:.2e}')
    # Also check N=3 maybe
    for Ntest in [2,3,4]:
        best = None
        for Lc in Ls:
            xx = np.array([Lc/1.310, Lc/1.550])
            s = tmm_spectrum(make_stack('AC',Ntest), xx, zH, zL, z0, 'optical')
            score = float(np.mean(np.minimum(-np.log10(np.maximum(s['T'],1e-12)), 8)))
            if best is None or score > best[0]:
                best = (score, Lc, s['T'].copy())
        Lb = best[1]
        xx = np.array([Lb/1.310, Lb/1.550])
        sC = tmm_spectrum(make_stack('Cantor',Ntest), xx, zH, zL, z0, 'optical')
        sP = tmm_spectrum(periodic_stack(Ntest,'optical')[0], xx, zH, zL, z0, 'optical')
        print(f'N={Ntest} best double-block L={Lb:.4f} um score={best[0]:.2f} '
              f'Lambda T1310={best[2][0]:.2e} T1550={best[2][1]:.2e}; '
              f'Cantor T1310={sC["T"][0]:.2e} T1550={sC["T"][1]:.2e}; '
              f'PeriodicQW T1310={sP["T"][0]:.2e} T1550={sP["T"][1]:.2e}')
    # min layer thickness fractions for N=2..5
    print('Minimum layer thickness fraction / nm at L=4.165 um, and H fill fraction:')
    for Ntest in [2,3,4,5]:
        ls = make_stack('AC',Ntest)
        mn = min(float(t) for m,t in ls)
        Hfr = sum(float(t) for m,t in ls if m=='H')
        print(f'  N={Ntest}: min frac={mn:.6f} -> {mn*4165:.2f} nm; '
              f'H fill={Hfr:.4f}; layers={len(ls)}')
    print()

if __name__ == '__main__':
    print_geometry()
    run_benchmark()
    run_extra_checks()
    run_optics_telecom()
