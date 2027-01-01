#!/usr/bin/env python3
"""
Round 28 Track 5 -- exact 1D Transfer Matrix Method benchmark of the
Berggren Lambda_AC fractal multilayer against matched controls.

Conventions (all documented in round28/track5-fractal-filter.md):
  * Optical materials: n_H = 3.48 (Si), n_L = 1.45 (SiO2), air n0 = n_sub = 1.
  * Acoustic material: c0 = 343 m/s, area ratio A_L/A_H = 4.0, i.e.
    acoustic impedance ratio Z_L/Z_H = 1/4 (Z ~ 1/area).
  * Lambda_AC IFS on [0,1]:
        g_C(x) = x/(1+2x)   on [0,1/3]
        g_B(x) = 1/(2+x)    on [1/3,1/2]  (the B-gap)
        g_A(x) = 1/(2-x)    on [1/2,1]
    Generation N is the binary {A,C} depth-N cylinder partition of [0,1]
    plus its complement gaps (images of the B-branch). There are 2^N
    cylinders and 2^N-1 gap layers, hence L_N = 2^(N+1)-1 layers filling
    [0,1]. Cylinder layers are n_H, gap layers are n_L unless switched.
    For N=2 the seven exact layer widths in order are
    [1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3], matching the directive.
  * Control A: symmetric middle-third Cantor depth-N cylinders + complement
    gaps, same layer count L_N and total thickness 1 (widths differ).
  * Control B: alternating H/L periodic quarter-wave Bragg mirror, same
    layer count L_N (starting and ending H: N_H=(L+1)/2, N_L=(L-1)/2) and
    total thickness 1. The quarter-wave condition fixes the design angular
    frequency w0 = (pi/2)(N_H/n_H + N_L/n_L), where w = k0 L_tot.
  * Dimensionless optical frequency w = omega L_tot / c = 2*pi*f*L_tot/c.
    Main broad band: w in [0.05, 100.0] (~11 octaves), uniform grid 200001
    points (dw ~ 5e-4). Sensitivity to grid and band is audited separately.

Exact 2x2 layer characteristic matrix (normal incidence):
    M_j = [[cos(delta_j), i sin(delta_j)/n_j],
           [i n_j sin(delta_j), cos(delta_j)]],   delta_j = w n_j d_j/L_tot
    M_tot = M_1 M_2 ... M_L,  den = A + B + C + D,
    r = (A + B - C - D)/den,  t = 2/den,  R=|r|^2, T=|t|^2.
The acoustic transfer matrix uses the identical form with n_j -> 1/Z_j
normalised by Z_H = 1 (Z_L = 1/4); R+T=1 is audited to machine precision.
"""

import numpy as np
from fractions import Fraction as F
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar, brentq

# ----------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------
N_H = 3.48
N_L = 1.45
C_AC = 343.0          # m/s
L_AC = 0.30           # m, 30 cm acoustic tube
W_MAIN_MAX = 100.0
W_MAIN_MIN = 0.05
NF_MAIN = 200001
DIRECTIVE_FRACS_N2 = [F(1, 5), F(1, 20), F(1, 12), F(1, 6),
                      F(1, 10), F(1, 15), F(1, 3)]

# Berggren Mobius matrices (a x + b)/(c x + d)
MOBIUS = {
    'C': (1, 0, 2, 1),
    'B': (0, 1, 1, 2),
    'A': (0, 1, -1, 2),
}


def mmul(m1, m2):
    a, b, c, d = m1
    e, f, g, h = m2
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def mapply(m, x):
    a, b, c, d = m
    return (a * x + b) / (c * x + d)


def ifs_interval(word):
    """Exact interval g_{w[0]} o g_{w[1]} o ... ([0,1]) over Fraction."""
    m = (1, 0, 0, 1)
    for ch in reversed(word):
        m = mmul(MOBIUS[ch], m)
    x0 = mapply(m, F(0))
    x1 = mapply(m, F(1))
    return (min(x0, x1), max(x0, x1))


# ----------------------------------------------------------------------
# Exact layer constructions
# ----------------------------------------------------------------------
def fractal_layers(N):
    """Lambda_AC generation N: 2^N {A,C} cylinders + 2^N-1 gaps, exact Fraction."""
    cylinders = []
    for k in range(2 ** N):
        word = ['A' if (k >> (N - 1 - j)) & 1 else 'C' for j in range(N)]
        cylinders.append(ifs_interval(word))
    cylinders.sort()
    layers = []
    pos = F(0)
    for lo, hi in cylinders:
        if lo > pos:
            layers.append((pos, lo, 'gap'))
        layers.append((lo, hi, 'cyl'))
        pos = hi
    if pos < 1:
        layers.append((pos, F(1), 'gap'))
    return layers


def cantor_layers(N):
    """Symmetric middle-third Cantor depth-N cylinders + gaps, exact Fraction."""
    cylinders = []
    for k in range(2 ** N):
        x = F(0)
        for j in range(N):
            bit = (k >> (N - 1 - j)) & 1
            x = (x + 2 * bit) / 3
        cylinders.append((x, x + F(1, 3 ** N)))
    cylinders.sort()
    layers = []
    pos = F(0)
    for lo, hi in cylinders:
        if lo > pos:
            layers.append((pos, lo, 'gap'))
        layers.append((lo, hi, 'cyl'))
        pos = hi
    if pos < 1:
        layers.append((pos, F(1), 'gap'))
    return layers


def bragg_layers(N):
    """Matched-count/matched-thickness quarter-wave periodic Bragg stack."""
    L = 2 ** (N + 1) - 1
    nHc = (L + 1) // 2
    nLc = (L - 1) // 2
    w0 = np.pi / 2.0 * (nHc / N_H + nLc / N_L)
    dH = np.pi / (2.0 * w0 * N_H)
    dL = np.pi / (2.0 * w0 * N_L)
    layers = []
    off = 0.0
    for i in range(L):
        d = dH if i % 2 == 0 else dL
        layers.append((off, off + d, 'H' if i % 2 == 0 else 'L'))
        off += d
    return layers, w0


def layer_arrays(layers, gap_n=N_L, cyl_n=N_H, bragg_H=N_H, bragg_L=N_L):
    ds = []
    ns = []
    for a, b, kind in layers:
        ds.append(float(b - a))
        if kind == 'cyl':
            ns.append(cyl_n)
        elif kind == 'gap':
            ns.append(gap_n)
        elif kind == 'H':
            ns.append(bragg_H)
        elif kind == 'L':
            ns.append(bragg_L)
        else:
            raise ValueError(kind)
    return np.asarray(ds, dtype=float), np.asarray(ns, dtype=float)


def central_gap_index(layers):
    """Index of the widest gap layer (root B gap: [1/3,1/2] for Lambda_AC)."""
    best = None
    for i, (a, b, kind) in enumerate(layers):
        if kind == 'gap':
            w = b - a
            if best is None or w > best[0]:
                best = (w, i)
    return best[1]


# ----------------------------------------------------------------------
# Transfer matrices
# ----------------------------------------------------------------------
def tmm_optical(ds, ns, w):
    """Exact 2x2 TMM vectorised over angular frequency array w."""
    M00 = np.ones_like(w, dtype=np.complex128)
    M01 = np.zeros_like(w, dtype=np.complex128)
    M10 = np.zeros_like(w, dtype=np.complex128)
    M11 = np.ones_like(w, dtype=np.complex128)
    for d, n in zip(ds, ns):
        delta = w * n * d
        c = np.cos(delta)
        s = np.sin(delta)
        a00 = c
        a01 = 1j * s / n
        a10 = 1j * n * s
        a11 = c
        M00, M01, M10, M11 = (
            M00 * a00 + M01 * a10, M00 * a01 + M01 * a11,
            M10 * a00 + M11 * a10, M10 * a01 + M11 * a11,
        )
    den = M00 + M01 + M10 + M11
    r = (M00 + M01 - M10 - M11) / den
    t = 2.0 / den
    return np.abs(r) ** 2, np.abs(t) ** 2


def scalar_T_optical(ds, ns, w):
    """Scalar transmission at one frequency (same matrix conventions)."""
    M00 = 1.0 + 0j
    M01 = 0j
    M10 = 0j
    M11 = 1.0 + 0j
    for d, n in zip(ds, ns):
        delta = w * n * d
        c = np.cos(delta)
        s = np.sin(delta)
        a00 = c
        a01 = 1j * s / n
        a10 = 1j * n * s
        a11 = c
        M00, M01, M10, M11 = (
            M00 * a00 + M01 * a10, M00 * a01 + M01 * a11,
            M10 * a00 + M11 * a10, M10 * a01 + M11 * a11,
        )
    den = M00 + M01 + M10 + M11
    return abs(2.0 / den) ** 2


def tmm_acoustic(ds, Z, w):
    """Exact acoustic TMM with normalised impedance Z=Z_j/Z_H (Z_H=1)."""
    M00 = np.ones_like(w, dtype=np.complex128)
    M01 = np.zeros_like(w, dtype=np.complex128)
    M10 = np.zeros_like(w, dtype=np.complex128)
    M11 = np.ones_like(w, dtype=np.complex128)
    for d, z in zip(ds, Z):
        delta = w * d
        c = np.cos(delta)
        s = np.sin(delta)
        a00 = c
        a01 = 1j * z * s
        a10 = 1j * s / z
        a11 = c
        M00, M01, M10, M11 = (
            M00 * a00 + M01 * a10, M00 * a01 + M01 * a11,
            M10 * a00 + M11 * a10, M10 * a01 + M11 * a11,
        )
    den = M00 + M01 + M10 + M11
    r = (M00 + M01 - M10 - M11) / den
    t = 2.0 / den
    return np.abs(r) ** 2, np.abs(t) ** 2


# ----------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------
def half_cross_scalar(ds, ns, wpr, half, dw, direction, wmin, wmax):
    """Locate local half-maximum crossing of T(w) from a refined peak."""
    x = wpr + direction * dw * 0.05
    step = dw * 0.05
    n = 0
    while wmin < x < wmax and scalar_T_optical(ds, ns, x) > half and n < 600:
        step *= 1.08
        x = wpr + direction * step
        n += 1
    if not (wmin < x < wmax) or scalar_T_optical(ds, ns, x) > half:
        return None
    a, b = (x, wpr) if direction < 0 else (wpr, x)
    try:
        return brentq(lambda t: scalar_T_optical(ds, ns, t) - half, a, b, xtol=1e-13)
    except Exception:
        return None


def defect_modes_inside_stopband(ds, ns_base, ns_switch, w, T_base, T_switch,
                                 height=0.2, refine=True):
    """
    Narrow transmission peaks of the switched stack that lie inside a
    baseline stop band (T_base(w_peak) < 0.01).  The adjacent baseline
    transmission is low on both sides of the peak within the baseline gap.
    Q = w_peak / FWHM (half-maximum power width) and contrast = T_switch/T_base.
    """
    wmin, wmax = w[0], w[-1]
    dw = w[1] - w[0]
    pk, _ = find_peaks(T_switch, height=height)
    out = []
    for i in pk:
        if T_base[i] >= 0.01:
            continue
        if refine:
            res = minimize_scalar(
                lambda x: -scalar_T_optical(ds, ns_switch, x),
                bounds=(w[i - 1], w[i + 1]), method='bounded',
                options={'xatol': 1e-13})
            wpr = res.x
            tpr = -res.fun
        else:
            wpr, tpr = w[i], T_switch[i]
        half = tpr / 2.0
        xl = half_cross_scalar(ds, ns_switch, wpr, half, dw, -1, wmin, wmax)
        xr = half_cross_scalar(ds, ns_switch, wpr, half, dw, +1, wmin, wmax)
        if xl is None or xr is None or xr <= xl:
            continue
        base = scalar_T_optical(ds, ns_base, wpr) if refine else T_base[i]
        q = wpr / (xr - xl)
        contrast = tpr / max(base, 1e-300)
        out.append({
            'Q': q, 'w': wpr, 'T_switch': tpr, 'T_base': base,
            'fwhm': xr - xl, 'contrast': contrast,
            'contrast_dB': 10.0 * np.log10(max(contrast, 1e-300)),
        })
    out.sort(key=lambda rec: rec['Q'], reverse=True)
    return out


def defect_modes_baseline(ds, ns, w, T, height=0.2):
    """Baseline defect-like peaks: immediate local valleys T<0.01 both sides."""
    pk, _ = find_peaks(T, height=height)
    val, _ = find_peaks(-T)
    out = []
    for i in pk:
        lv = val[val < i]
        rv = val[val > i]
        if not len(lv) or not len(rv):
            continue
        if not (T[lv[-1]] < 0.01 and T[rv[0]] < 0.01):
            continue
        res = minimize_scalar(
            lambda x: -scalar_T_optical(ds, ns, x),
            bounds=(w[i - 1], w[i + 1]), method='bounded',
            options={'xatol': 1e-13})
        wpr = res.x
        tpr = -res.fun
        half = tpr / 2.0
        xl = half_cross_scalar(ds, ns, wpr, half, w[1] - w[0], -1, w[0], w[-1])
        xr = half_cross_scalar(ds, ns, wpr, half, w[1] - w[0], +1, w[0], w[-1])
        if xl is None or xr is None:
            continue
        out.append({'Q': wpr / (xr - xl), 'w': wpr, 'T_peak': tpr,
                    'fwhm': xr - xl})
    out.sort(key=lambda rec: rec['Q'], reverse=True)
    return out


def structure_metrics(ds, ns, w):
    R, T = tmm_optical(ds, ns, w)
    audit = float(np.max(np.abs(R + T - 1.0)))
    stop = T < 0.01
    passband = T >= 0.5
    metrics = {
        'R': R, 'T': T, 'audit': audit,
        'stop_frac': float(np.mean(stop)),
        'passband_frac': float(np.mean(passband)),
        'var_T_passband': float(np.var(T[passband])) if passband.any() else float('nan'),
        'var_logT_passband': (float(np.var(np.log10(T[passband])))
                              if passband.any() else float('nan')),
        'mean_T': float(np.mean(T)),
    }
    return metrics


def band_layout(w, T, thresh=0.01):
    """List of contiguous stop-band intervals [w_lo, w_hi] with T<thresh."""
    idx = np.where(T < thresh)[0]
    regs = []
    if len(idx):
        s = idx[0]
        p = idx[0]
        for i in idx[1:]:
            if i != p + 1:
                regs.append((float(w[s]), float(w[p])))
                s = i
            p = i
        regs.append((float(w[s]), float(w[p])))
    return regs


def stop_fraction_band_scan(N, fn, wmax, nf):
    w = np.linspace(W_MAIN_MIN, wmax, nf)
    lay = fn(N)
    ds, ns = layer_arrays(lay)
    R, T = tmm_optical(ds, ns, w)
    return float(np.mean(T < 0.01)), float(np.var(T[T >= 0.5])), float(np.mean(T >= 0.5)), float(np.max(np.abs(R + T - 1)))


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    print("=" * 78)
    print("ROUND 28 TRACK 5 -- EXACT 1D TRANSFER MATRIX BENCHMARK")
    print("=" * 78)
    print("Model: 1D normal-incidence dielectric multilayer, n_H=%.2f, n_L=%.2f, air n0=n_sub=1" % (N_H, N_L))
    print("Acoustic: c0=%.1f m/s, area ratio A_L/A_H=4.0 (Z_L/Z_H=1/4), L=%.2f m" % (C_AC, L_AC))
    print("Dimensionless frequency w = omega*L_tot/c = 2*pi*f*L_tot/c.")
    print("Main band w in [%.4f, %.2f], uniform %d points (dw=%.3e)." %
          (W_MAIN_MIN, W_MAIN_MAX, NF_MAIN, (W_MAIN_MAX - W_MAIN_MIN) / (NF_MAIN - 1)))
    print("Layer convention: Lambda_AC depth-N {A,C} cylinders (material H) + complement B-gaps (material L);")
    print("Control A: symmetric middle-third Cantor depth-N cylinders + gaps; Control B: matched L_N,L_tot quarter-wave Bragg.")
    print()

    # ---------------- Section 1: exact geometry -----------------------
    print("-" * 78)
    print("SECTION 1. EXACT LAYER GEOMETRY AND FRACTION AUDIT")
    print("-" * 78)
    all_audits = []
    exact_ok = True
    for N in range(2, 6):
        lam = fractal_layers(N)
        lam_fracs = [hi - lo for lo, hi, _ in lam]
        assert sum(lam_fracs) == 1
        n_cyl = sum(1 for _, _, t in lam if t == 'cyl')
        n_gap = sum(1 for _, _, t in lam if t == 'gap')
        if N == 2:
            match = (lam_fracs == DIRECTIVE_FRACS_N2)
            print("N=2 Lambda_AC fractions (exact):", " ".join(str(x) for x in lam_fracs))
            print("N=2 directive fractions      :", " ".join(str(x) for x in DIRECTIVE_FRACS_N2))
            print("N=2 exact match to directive :", match, "| sum =", sum(lam_fracs))
            print("N=2 (start,end,type,width):")
            for lo, hi, t in lam:
                print("   [%s, %s] %-3s width=%s (%.6f)" %
                      (lo, hi, t, hi - lo, float(hi - lo)))
            exact_ok = match
        cant = cantor_layers(N)
        cant_fracs = [hi - lo for lo, hi, _ in cant]
        assert sum(cant_fracs) == 1
        brag, w0 = bragg_layers(N)
        ds_b, ns_b = layer_arrays(brag)
        print("N=%d: Lambda_AC layers=%2d (cyl=%2d,gap=%2d) sum=1; min/max width=%.5f/%.4f; "
              "Cantor layers=%2d sum=1; Bragg layers=%2d w0=%.5f L=%.12f" %
              (N, len(lam), n_cyl, n_gap, min(float(x) for x in lam_fracs),
               max(float(x) for x in lam_fracs), len(cant), len(brag), w0, float(np.sum(ds_b))))
    print()
    print("Exact N=2 fraction match to directive:", exact_ok)
    print("Layer counts N=2,3,4,5 = 7,15,31,63 = 2^(N+1)-1 (matched for all three structures).")
    print()

    # ---------------- Section 2: optical benchmark --------------------
    w = np.linspace(W_MAIN_MIN, W_MAIN_MAX, NF_MAIN)
    results = {}
    print("-" * 78)
    print("SECTION 2. OPTICAL BENCHMARK ON MAIN GRID w in [0.05,100], N=2..5")
    print("-" * 78)
    print("Stop band: T(w) < 0.01. Passband: T(w) >= 0.5.")
    print("Passband ripple variance: Var(T) over all passband grid points.")
    print("Energy audit: max |R+T-1| over all grid points (must be <1e-12).")
    print()
    print("%-4s %-7s %6s %10s %10s %12s %12s %10s %10s" %
          ("N", "struct", "layers", "stopfrac", "passfrac", "Var(T)_pb", "Var(logT)_pb", "meanT", "max|R+T-1|"))
    for N in range(2, 6):
        lam = fractal_layers(N)
        cant = cantor_layers(N)
        brag, w0 = bragg_layers(N)
        entries = [
            ('Lambda_AC', layer_arrays(lam)[0], layer_arrays(lam)[1]),
            ('CantorA', layer_arrays(cant)[0], layer_arrays(cant)[1]),
            ('BraggB', layer_arrays(brag)[0], layer_arrays(brag)[1]),
        ]
        for tag, ds, ns in entries:
            m = structure_metrics(ds, ns, w)
            results[(N, tag)] = m
            all_audits.append(m['audit'])
            print("%-4d %-7s %6d %10.5f %10.5f %12.5f %12.5f %10.5f %10.2e" %
                  (N, tag, len(ds), m['stop_frac'], m['passband_frac'],
                   m['var_T_passband'], m['var_logT_passband'], m['mean_T'], m['audit']))
    print()

    # ---------------- Section 2b: switch and defect Q -----------------
    print("-" * 78)
    print("SECTION 3. BRANCH-B SWITCH, DEFECT MODES AND Q-FACTORS")
    print("-" * 78)
    print("Baseline: cylinders n_H, gaps n_L.  B-gap switch toggles the gap index")
    print("between n_L and n_H. Two switches reported:")
    print(" (S1) CENTRAL B-GAP DEFECT SWITCH: only the root/widest B-gap layer changes L->H.")
    print("      Defect modes = narrow peaks (T_switch>0.2) with baseline T_base(w_peak)<0.01.")
    print("      Q = w_peak / FWHM (half-power); contrast = T_switch/T_base at the peak.")
    print(" (S2) GLOBAL BRANCH-B SWITCH: all gap (B-type) layers toggle L->H (stack becomes all H).")
    print("      Contrast averaged over baseline stop-band grid points.")
    print()
    print("S1: central B-gap defect switch")
    print("%-4s %-8s %7s %7s %12s %10s %10s %10s %12s %12s" %
          ("N", "struct", "gap_idx", "n_def", "max_Q", "w_peak", "T_switch", "T_base", "contrast", "contrast_dB"))
    switch_records = {}
    for N in range(2, 6):
        for tag, builder in [('Lambda_AC', fractal_layers), ('CantorA', cantor_layers), ('BraggB', None)]:
            if builder is None:
                brag, _ = bragg_layers(N)
                ds, ns = layer_arrays(brag)
                # central layer of odd-length Bragg stack is L; toggle L->H
                root_i = len(brag) // 2
                ns_sw = ns.copy()
                ns_sw[root_i] = N_H
            else:
                lay = builder(N)
                ds, ns = layer_arrays(lay)
                root_i = central_gap_index(lay)
                ns_sw = ns.copy()
                ns_sw[root_i] = N_H
            T_base = results[(N, tag)]['T']
            R_sw, T_sw = tmm_optical(ds, ns_sw, w)
            all_audits.append(float(np.max(np.abs(R_sw + T_sw - 1.0))))
            dm = defect_modes_inside_stopband(ds, ns, ns_sw, w, T_base, T_sw)
            if dm:
                top = dm[0]
                switch_records[(N, tag)] = {'modes': dm, 'T_sw': T_sw, 'audit_sw': float(np.max(np.abs(R_sw + T_sw - 1.0))),
                                            'contrast_mean': float(np.mean(np.abs(T_sw[T_base < 0.01] - T_base[T_base < 0.01])))}
                print("%-4d %-8s %7d %7d %12.2f %10.4f %10.4f %10.2e %12.2e %12.2f" %
                      (N, tag, root_i, len(dm), top['Q'], top['w'], top['T_switch'],
                       top['T_base'], top['contrast'], top['contrast_dB']))
            else:
                switch_records[(N, tag)] = {'modes': [], 'T_sw': T_sw, 'audit_sw': float(np.max(np.abs(R_sw + T_sw - 1.0))),
                                            'contrast_mean': float(np.mean(np.abs(T_sw[T_base < 0.01] - T_base[T_base < 0.01])))}
                print("%-4d %-8s %7d %7d %12s %10s %10s %10s %12s %12s" %
                      (N, tag, root_i, 0, "none", "-", "-", "-", "-", "-"))
    print()
    print("Baseline defect-like peaks (immediate local valleys T<0.01 on both sides):")
    for N in range(2, 6):
        for tag in ['Lambda_AC', 'CantorA', 'BraggB']:
            if tag == 'BraggB':
                brag, _ = bragg_layers(N)
                ds, ns = layer_arrays(brag)
            elif tag == 'Lambda_AC':
                ds, ns = layer_arrays(fractal_layers(N))
            else:
                ds, ns = layer_arrays(cantor_layers(N))
            Tb = results[(N, tag)]['T']
            dm = defect_modes_baseline(ds, ns, w, Tb)
            if dm:
                print("   N=%d %-8s n=%2d maxQ=%12.2f at w=%.4f T=%.4f" %
                      (N, tag, len(dm), dm[0]['Q'], dm[0]['w'], dm[0]['T_peak']))
            else:
                print("   N=%d %-8s n= 0 maxQ=%12s" % (N, tag, "none"))
    print()

    print("S2: global Branch-B switch (all B-type gap layers toggle n_L -> n_H; stack becomes all H)")
    print("%-4s %-10s %10s %12s %14s %14s %14s" %
          ("N", "structure", "stopfrac", "mean|dT|", "med(Tsw/Tbase)", "frac Tsw>0.5", "min Tsw@stop"))
    for N in range(2, 6):
        ds, ns = layer_arrays(fractal_layers(N))
        Tb = results[(N, 'Lambda_AC')]['T']
        stop = Tb < 0.01
        ns_allH = np.full_like(ns, N_H)
        R_sw, T_sw = tmm_optical(ds, ns_allH, w)
        all_audits.append(float(np.max(np.abs(R_sw + T_sw - 1.0))))
        ratio = T_sw[stop] / np.maximum(Tb[stop], 1e-300)
        print("%-4d %-10s %10.5f %12.5f %14.3e %14.5f %14.5f" %
              (N, "Lambda_AC", float(np.mean(stop)), float(np.mean(np.abs(T_sw[stop] - Tb[stop]))),
               float(np.median(ratio)), float(np.mean(T_sw[stop] > 0.5)), float(np.min(T_sw[stop]))))
    print()

    # ---------------- Section 4: convergence / sensitivity ------------
    print("-" * 78)
    print("SECTION 4. GRID AND BANDWIDTH SENSITIVITY AUDIT")
    print("-" * 78)
    print("Stop-band fraction T<0.01: main grid vs finer/wider scans.")
    print("%-4s %-8s %14s %14s %14s %14s %14s" %
          ("N", "struct", "wmax=50", "wmax=100", "wmax=200", "100k @100", "400k @100"))
    for N in range(2, 6):
        for tag, fn in [('Lambda_AC', fractal_layers), ('CantorA', cantor_layers)]:
            s50 = stop_fraction_band_scan(N, fn, 50.0, 50001)[0]
            s100 = results[(N, tag)]['stop_frac']
            s200 = stop_fraction_band_scan(N, fn, 200.0, 100001)[0]
            s100_lo = stop_fraction_band_scan(N, fn, 100.0, 100001)[0]
            s100_hi = stop_fraction_band_scan(N, fn, 100.0, 400001)[0]
            print("%-4d %-8s %14.5f %14.5f %14.5f %14.5f %14.5f" %
                  (N, tag, s50, s100, s200, s100_lo, s100_hi))
    print("Grid convergence of audit and max-Q for Lambda_AC central B-gap switch:")
    for nf in [100001, 200001, 400001]:
        wg = np.linspace(W_MAIN_MIN, W_MAIN_MAX, nf)
        for N in [2, 3, 4, 5]:
            lay = fractal_layers(N)
            ds, ns = layer_arrays(lay)
            R, T = tmm_optical(ds, ns, wg)
            ns_sw = ns.copy()
            ns_sw[central_gap_index(lay)] = N_H
            _, Tsw = tmm_optical(ds, ns_sw, wg)
            dm = defect_modes_inside_stopband(ds, ns, ns_sw, wg, T, Tsw)
            q = dm[0]['Q'] if dm else float('nan')
            print("   nf=%6d N=%d audit=%.2e stopfrac=%.5f varT_pb=%.5f maxQ=%s" %
                  (nf, N, float(np.max(np.abs(R + T - 1))), float(np.mean(T < 0.01)),
                   float(np.var(T[T >= 0.5])), ("%.1f" % q) if np.isfinite(q) else "none"))
    print()
    print("Maximum |R+T-1| over all optical TMM runs above: %.3e" % max(all_audits))
    print("Energy conservation threshold <1e-12:", max(all_audits) < 1e-12)
    print()

    # ---------------- Section 5: acoustic tube export -----------------
    print("-" * 78)
    print("SECTION 5. 30 cm N=2 ACOUSTIC TUBE EXPORT (c0=343 m/s, A_L/A_H=4.0)")
    print("-" * 78)
    lay = fractal_layers(2)
    lam_fracs = [hi - lo for lo, hi, _ in lay]
    print("Exact layer fractions for N=2: " + ", ".join(str(x) for x in lam_fracs))
    print("Layer table (30 cm = 300 mm total):")
    print("%3s %-5s %-10s %10s %10s %10s %8s %8s %12s %12s" %
          ("#", "type", "fraction", "len_mm", "x0_mm", "x1_mm", "area", "Z/Z_H", "f_qw_Hz", "f_hw_Hz"))
    cum = 0.0
    for i, ((lo, hi, kind), frac) in enumerate(zip(lay, lam_fracs), start=1):
        d_mm = float(frac) * L_AC * 1000.0
        d_m = d_mm / 1000.0
        area = 4.0 if kind == 'gap' else 1.0
        Zrel = 1.0 / area
        f_qw = C_AC / (4.0 * d_m)
        f_hw = C_AC / (2.0 * d_m)
        print("%3d %-5s %-10s %10.3f %10.3f %10.3f %8.3f %8.3f %12.2f %12.2f" %
              (i, kind, str(frac), d_mm, cum, cum + d_mm, area, Zrel, f_qw, f_hw))
        cum += d_mm
    print("Sum of layer lengths = %.3f mm" % cum)
    print("Material map: type 'cyl' (A/C) -> area A_H=1.0 (relative), Z_H=1.0;")
    print("              type 'gap' (B)  -> area A_L=4.0 (relative), Z_L=0.25.")
    print("Reference duct impedance Z0=Z_H at both ends (energy-conserving 2-port).")
    print()

    ds_a = np.asarray([float(hi - lo) for lo, hi, _ in lay])
    Zrel = np.asarray([0.25 if kind == 'gap' else 1.0 for _, _, kind in lay])
    f = np.linspace(10.0, 5000.0, 100001)
    w_ac = 2.0 * np.pi * f * L_AC / C_AC
    R_a, T_a = tmm_acoustic(ds_a, Zrel, w_ac)
    audit_a = float(np.max(np.abs(R_a + T_a - 1.0)))
    stop_a = T_a < 0.01
    regs_a = band_layout(f, T_a, 0.01)
    print("Acoustic TMM frequency scan 10-5000 Hz, 100001 points (df=%.4f Hz):" % (f[1] - f[0]))
    print("  max |R+T-1| = %.3e (threshold <1e-12: %s)" % (audit_a, audit_a < 1e-12))
    print("  stop-band coverage fraction T<0.01 = %.5f" % float(np.mean(stop_a)))
    print("  stop bands (T<0.01) [Hz]:")
    for a, b in regs_a:
        print("    %.1f -- %.1f Hz (width %.1f Hz)" % (a, b, b - a))
    pk_a, _ = find_peaks(T_a, height=0.5)
    print("  transmission resonance peaks T>=0.5 (first 20):")
    for i in pk_a[:20]:
        print("    f=%8.2f Hz  T=%.4f  w=%.4f" % (f[i], T_a[i], w_ac[i]))
    print("  T at sample frequencies:")
    for fs in [100, 500, 857.5, 1027.6, 1429.2, 2000, 2276.8, 2500, 3004.7, 3414.4, 3746.4, 4500, 4906.9]:
        wi = 2.0 * np.pi * fs * L_AC / C_AC
        # scalar acoustic T via same matrices
        M00 = 1.0 + 0j; M01 = 0j; M10 = 0j; M11 = 1.0 + 0j
        for d, z in zip(ds_a, Zrel):
            delta = wi * d; c = np.cos(delta); s = np.sin(delta)
            a00 = c; a01 = 1j * z * s; a10 = 1j * s / z; a11 = c
            M00, M01, M10, M11 = (M00 * a00 + M01 * a10, M00 * a01 + M01 * a11,
                                  M10 * a00 + M11 * a10, M10 * a01 + M11 * a11)
        den = M00 + M01 + M10 + M11
        Ts = abs(2.0 / den) ** 2
        print("    %8.1f Hz : T=%.5f" % (fs, Ts))
    print()

    # ---------------- Section 6: falsification summary ----------------
    print("-" * 78)
    print("SECTION 6. FALSIFICATION / HONEST COMPARISON SUMMARY")
    print("-" * 78)
    print("Per generation N, Lambda_AC vs symmetric Cantor control (matched L_tot=1, L_N):")
    print("%-3s %14s %14s %10s %14s %14s %10s" %
          ("N", "stop(Lambda)", "stop(Cantor)", "d_stop", "varT(Lambda)", "varT(Cantor)", "d_varT"))
    for N in range(2, 6):
        lf = results[(N, 'Lambda_AC')]
        cf = results[(N, 'CantorA')]
        print("%-3d %14.5f %14.5f %+10.5f %14.5f %14.5f %+10.5f" %
              (N, lf['stop_frac'], cf['stop_frac'], lf['stop_frac'] - cf['stop_frac'],
               lf['var_T_passband'], cf['var_T_passband'], lf['var_T_passband'] - cf['var_T_passband']))
    print()
    print("Interpretation flags (honest, no cherry-picking):")
    for N in range(2, 6):
        lf = results[(N, 'Lambda_AC')]
        cf = results[(N, 'CantorA')]
        bf = results[(N, 'BraggB')]
        wider = lf['stop_frac'] > cf['stop_frac']
        lower_ripple = lf['var_T_passband'] < cf['var_T_passband']
        print("  N=%d: stopband coverage Lambda_AC %s Cantor (%.5f vs %.5f); "
              "passband ripple Var(T) Lambda_AC %s Cantor (%.5f vs %.5f); "
              "Bragg stopfrac=%.5f." %
              (N, "WIDER than" if wider else "NARROWER than", lf['stop_frac'], cf['stop_frac'],
               "LOWER than" if lower_ripple else "HIGHER than", lf['var_T_passband'], cf['var_T_passband'],
               bf['stop_frac']))
    print("  Note: conclusions are frequency-band dependent; see Section 4 sensitivity.")
    print("  Note: maxima Q in S1 for CantorA at N=4 is grid-limited (very narrow peak);")
    print("        high-Q values are grid-resolved lower bounds, not exact continuum extrema.")
    print()
    print("END ROUND 28 TRACK 5")


if __name__ == '__main__':
    main()
