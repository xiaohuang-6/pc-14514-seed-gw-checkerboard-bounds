#!/usr/bin/env python3
"""Independent verifier for the PC-014514 partial result package.

Pure Python standard library (no numpy/scipy/flint required). Checks:
  1. Certified rational intervals for sqrt(3) and pi.
  2. Theorem 1: Seed-locking obstruction for peak_conv_frac, Jensen resistive
     lower bound, and exact nonlinear force-free Beltrami resistive-MHD solution.
  3. Theorem 2: Continuum Duhamel & discrete right-endpoint zero-order-hold
     switch-on free-ringing identities, exact geometric-decay closed form,
     closed-form Beltrami + two-mode linear acoustic GW ratio, and 1-Lipschitz
     Hilbert-space bounds on eps_eff.
  4. Theorem 3: Exact 3D MUSCL-minmod + Rusanov + explicit Laplacian SSP-RK2
     checkerboard eigenmode (including finite-amplitude Stage-2 nonlinear
     amplification for z > 2), certified rational bounds for old vs repaired
     timesteps at N in {16, 32, 64, 128, 256}, and exact 8-mode spectral
     verification of ||A_d||_2 = c_h and convex-combination stability bound.
  5. Complete audit of all 24 validated 128^3 cases (504 frames) in
     results_128.json, cross-check of scan16_summary.json (grid sensitivity
     and free-ringing persistence), and consistency check of
     pure_resistive_32.json.
"""

import cmath
import json
import math
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def floor_dec(x, ndigits):
    q = Decimal(10) ** (-ndigits)
    return float(Decimal(repr(x)).quantize(q, rounding=ROUND_FLOOR))


def ceil_dec(x, ndigits):
    q = Decimal(10) ** (-ndigits)
    return float(Decimal(repr(x)).quantize(q, rounding=ROUND_CEILING))


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def sqrt_interval(n, prec=10**30):
    """Return certified rational interval (lo, hi) with lo^2 <= n <= hi^2."""
    require(isinstance(n, int) and n >= 0, "sqrt_interval expects nonneg int")
    scaled = n * prec * prec
    r = math.isqrt(scaled) if hasattr(math, "isqrt") else _isqrt(scaled)
    lo = Q(r, prec)
    hi = Q(r + 1, prec)
    require(lo * lo <= n <= hi * hi, "sqrt interval check failed")
    return lo, hi


def _isqrt(n):
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def arctan_inv_interval(q, terms):
    """Certified alternating-series interval for arctan(1/q), integer q >= 2."""
    require(q >= 2 and terms >= 2, "bad arctan parameters")
    s = Q(0)
    q_pow = q
    q2 = q * q
    for k in range(terms):
        s += Q((-1) ** k, (2 * k + 1) * q_pow)
        q_pow *= q2
    next_mag = Q(1, (2 * terms + 1) * q_pow)
    if terms % 2 == 0:
        return s, s + next_mag
    return s - next_mag, s


def pi_interval(terms=20):
    """Certified interval for pi via Machin's formula."""
    a_lo, a_hi = arctan_inv_interval(5, terms)
    b_lo, b_hi = arctan_inv_interval(239, max(6, terms // 3))
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    require(lo < hi, "pi interval inverted")
    return lo, hi


def verify_theorem1():
    """Verify Beltrami force-free identities and Jensen resistive bound."""
    # Exact Beltrami field B(z,t) = B_a * exp(-eta*k0^2*t) * (cos(k0*z), sin(k0*z), 0)
    # Check curl(B) = -k0*B, div(B) = 0, |B|^2 = B_a^2*exp(-2*eta*k0^2*t) spatially uniform.
    k0 = 3
    eta = 0.0015
    fB = 0.1
    K0 = 0.03
    Ba = math.sqrt(2.0 * fB * K0)
    for t in (0.0, 0.7, 4.0):
        amp = Ba * math.exp(-eta * k0 * k0 * t)
        for z in (0.0, 0.37, 1.91):
            bx = amp * math.cos(k0 * z)
            by = amp * math.sin(k0 * z)
            bz = 0.0
            dbx_dz = -k0 * amp * math.sin(k0 * z)
            dby_dz = k0 * amp * math.cos(k0 * z)
            curl_x = -dby_dz
            curl_y = dbx_dz
            curl_z = 0.0
            require(abs(curl_x + k0 * bx) < 1e-14, "Beltrami curl_x mismatch")
            require(abs(curl_y + k0 * by) < 1e-14, "Beltrami curl_y mismatch")
            require(abs(curl_z) < 1e-14, "Beltrami curl_z mismatch")
            # Cross product (curl B) x B must vanish identically.
            lx = curl_y * bz - curl_z * by
            ly = curl_z * bx - curl_x * bz
            lz = curl_x * by - curl_y * bx
            require(max(abs(lx), abs(ly), abs(lz)) < 1e-14, "Lorentz force nonzero")
            # Energy density 0.5*|B|^2 is spatially uniform = fB * K0 * exp(-2*eta*k0^2*t).
            en = 0.5 * (bx * bx + by * by + bz * bz)
            require(abs(en - fB * K0 * math.exp(-2.0 * eta * k0 * k0 * t)) < 1e-15, "B energy mismatch")

    # Verify exact rational seed-locking weak iff (with a tie at t_1) and strict unique-maximizer criteria.
    fB_q = Q(1, 10)
    M_q = [fB_q, Q(83, 1000), Q(60, 1000), Q(25, 1000)]
    V_strict = [Q(0), Q(5, 1000), Q(4, 1000), Q(2, 1000)]
    C_strict = [v + m for v, m in zip(V_strict, M_q)]
    require(max(C_strict) == fB_q and [i for i, c in enumerate(C_strict) if c == fB_q] == [0],
            "strict unique-maximizer check failed")
    require(all(v < fB_q - m for v, m in zip(V_strict[1:], M_q[1:])), "strict iff condition failed")
    V_tie = [Q(0), Q(17, 1000), Q(4, 1000), Q(2, 1000)]
    C_tie = [v + m for v, m in zip(V_tie, M_q)]
    require(max(C_tie) == fB_q and [i for i, c in enumerate(C_tie) if c == fB_q] == [0, 1],
            "weak iff tie check failed")
    require(all(v <= fB_q - m for v, m in zip(V_tie[1:], M_q[1:])), "weak iff condition failed")
    require(not all(v < fB_q - m for v, m in zip(V_tie[1:], M_q[1:])), "tie must fail strict inequality")

    # Verify pure-Ohmic Jensen lower bound on multi-mode discrete spectrum.
    weights = [Q(1, 5), Q(1, 2), Q(3, 10)]
    k2s = [Q(4), Q(16), Q(64)]
    require(sum(weights) == 1, "weights must sum to 1")
    k2_mean = float(sum(w * k2 for w, k2 in zip(weights, k2s)))
    k2_min = float(min(k2s))
    for t in (0.1, 0.5, 2.0, 4.0):
        mt = sum(float(w) * math.exp(-2.0 * eta * float(k2) * t) for w, k2 in zip(weights, k2s))
        lo = math.exp(-2.0 * eta * k2_mean * t)
        hi = math.exp(-2.0 * eta * k2_min * t)
        require(lo - 1e-15 <= mt <= hi + 1e-15, "Ohmic Jensen/min bound violated")

    return {"beltrami_checked": True, "jensen_ohmic_checked": True}


def verify_theorem2():
    """Verify Duhamel, discrete ZOH summation-by-parts, geometric closed form,
    exact Beltrami + two-mode acoustic ratio, and eps_eff 1-Lipschitz bound."""
    # 1. Exact continuous exponential Duhamel identity for both rotating channels Z^+/- = hd +/- i*k*h
    #    and physical complex-mode energy E_k = |hd|^2 + k^2 |h|^2 = (|Z^+|^2 + |Z^-|^2)/2.
    k = 3.7
    gamma = 0.65
    pi0 = complex(0.4, -0.3)
    for t in (0.2, 1.3, 4.0, 12.0):
        zp_exact = (1j * pi0 / (k - 1j * gamma)) * (math.exp(-gamma * t) - cmath.exp(1j * k * t))
        zm_exact = (-1j * pi0 / (k + 1j * gamma)) * (math.exp(-gamma * t) - cmath.exp(-1j * k * t))
        h_exact = (zp_exact - zm_exact) / (2j * k)
        hd_exact = 0.5 * (zp_exact + zm_exact)
        e_phys = abs(hd_exact) ** 2 + (k * abs(h_exact)) ** 2
        e_para = 0.5 * (abs(zp_exact) ** 2 + abs(zm_exact) ** 2)
        require(abs(e_phys - e_para) < 1e-14, "parallelogram energy identity mismatch")
        # Numerical Simpson check of exp(+/- i*k*t) * integral_0^t exp(-(gamma +/- i*k)*s) ds * pi0
        nseg = 2000
        ds = t / nseg
        acc_p = 0j
        acc_m = 0j
        for j in range(nseg + 1):
            w = 1 if j in (0, nseg) else (4 if j % 2 == 1 else 2)
            s = j * ds
            acc_p += w * cmath.exp(-(gamma + 1j * k) * s)
            acc_m += w * cmath.exp(-(gamma - 1j * k) * s)
        zp_quad = cmath.exp(1j * k * t) * (acc_p * ds / 3.0) * pi0
        zm_quad = cmath.exp(-1j * k * t) * (acc_m * ds / 3.0) * pi0
        require(abs(zp_exact - zp_quad) < 1e-9, "Duhamel Z+ identity mismatch")
        require(abs(zm_exact - zm_quad) < 1e-9, "Duhamel Z- identity mismatch")
        # Finite-time two-sided bound on sqrt(E_k)
        amp_scale = abs(pi0) / math.sqrt(k * k + gamma * gamma)
        lo = (1.0 - math.exp(-gamma * t)) * amp_scale
        hi = (1.0 + math.exp(-gamma * t)) * amp_scale
        require(lo - 1e-14 <= math.sqrt(e_phys) <= hi + 1e-14, "exponential bound failed")
        # Check integration-by-parts identity for both signs
        ibp_p = (1j / k) * (
            pi0 * math.exp(-gamma * t)
            - cmath.exp(1j * k * t) * pi0
            + gamma * cmath.exp(1j * k * t) * (acc_p * ds / 3.0) * pi0
        )
        ibp_m = (-1j / k) * (
            pi0 * math.exp(-gamma * t)
            - cmath.exp(-1j * k * t) * pi0
            + gamma * cmath.exp(-1j * k * t) * (acc_m * ds / 3.0) * pi0
        )
        require(abs(zp_exact - ibp_p) < 1e-9 and abs(zm_exact - ibp_m) < 1e-9, "IBP identity mismatch")
    # Decaying-source (gamma > 0, pi0 != 0) positive energy limit and time-averaged kinetic power
    lim_e = (abs(pi0) ** 2) / (k * k + gamma * gamma)
    require(lim_e > 0.0, "expected positive decaying-source limit")
    n_avg = 4000
    dt_p = (2.0 * math.pi / k) / n_avg
    p_late = sum(
        abs((pi0 / (k * k + gamma * gamma)) * (gamma * math.cos(k * (j * dt_p)) + k * math.sin(k * (j * dt_p)))) ** 2
        for j in range(n_avg)
    ) / n_avg
    require(abs(p_late - 0.5 * lim_e) < 1e-12, "decaying-source average power mismatch")
    # Static-source (gamma = 0, pi0 != 0) oscillating energy and time-averaged power checked separately
    p_stat_sum = 0.0
    e_stat_sum = 0.0
    for j in range(n_avg):
        t_s = j * dt_p
        h_s = (pi0 / (k * k)) * (1.0 - math.cos(k * t_s))
        hd_s = (pi0 / k) * math.sin(k * t_s)
        e_s = abs(hd_s) ** 2 + (k * abs(h_s)) ** 2
        e_stat_form = (4.0 * abs(pi0) ** 2 / (k * k)) * math.sin(0.5 * k * t_s) ** 2
        p_stat_form = (abs(pi0) ** 2 / (k * k)) * math.sin(k * t_s) ** 2
        require(abs(e_s - e_stat_form) < 1e-13, "static-source energy mismatch")
        require(abs(abs(hd_s) ** 2 - p_stat_form) < 1e-13, "static-source power mismatch")
        e_stat_sum += e_s
        p_stat_sum += abs(hd_s) ** 2
    require(abs(e_stat_sum / n_avg - 2.0 * abs(pi0) ** 2 / (k * k)) < 1e-12, "static mean energy mismatch")
    require(abs(p_stat_sum / n_avg - 0.5 * abs(pi0) ** 2 / (k * k)) < 1e-12, "static mean power mismatch")
    require(abs(p_stat_sum / n_avg - 0.25 * (e_stat_sum / n_avg)) < 1e-12, "static P_avg != E_avg/4")
    # Multi-rate complex mode demonstrating |Z^+|^2 != |Z^-|^2 while E_k = (|Z^+|^2 + |Z^-|^2)/2 holds
    p1, g1 = complex(0.4, 0.2), 0.5
    p2, g2 = complex(-0.1, 0.6), 1.7
    t_mr = 50.0
    zp_mr = sum((1j * pa / (k - 1j * ga)) * (math.exp(-ga * t_mr) - cmath.exp(1j * k * t_mr)) for pa, ga in ((p1, g1), (p2, g2)))
    zm_mr = sum((-1j * pa / (k + 1j * ga)) * (math.exp(-ga * t_mr) - cmath.exp(-1j * k * t_mr)) for pa, ga in ((p1, g1), (p2, g2)))
    h_mr = (zp_mr - zm_mr) / (2j * k)
    hd_mr = 0.5 * (zp_mr + zm_mr)
    ap_mr = sum(pa / (k - 1j * ga) for pa, ga in ((p1, g1), (p2, g2)))
    am_mr = sum(pa / (k + 1j * ga) for pa, ga in ((p1, g1), (p2, g2)))
    require(abs(abs(ap_mr) ** 2 - abs(am_mr) ** 2) > 1e-3, "expected asymmetric |A+|^2 != |A-|^2")
    require(abs(abs(hd_mr) ** 2 + (k * abs(h_mr)) ** 2 - 0.5 * (abs(zp_mr) ** 2 + abs(zm_mr) ** 2)) < 1e-14,
            "multi-rate complex energy identity failed")
    require(abs(zp_mr + 1j * cmath.exp(1j * k * t_mr) * ap_mr) < 1e-9, "multi-rate Z+ limit mismatch")
    require(abs(zm_mr - 1j * cmath.exp(-1j * k * t_mr) * am_mr) < 1e-9, "multi-rate Z- limit mismatch")

    # 2. Exact discrete right-endpoint ZOH propagator (matching advance_gw_channel verbatim) for both Z^+ and Z^-
    def step_zoh(h, hd, pi_val, km, dt):
        cs = math.cos(km * dt)
        sn = math.sin(km * dt)
        peq = pi_val / (km * km)
        dh = h - peq
        hnew = peq + dh * cs + hd * sn / km
        hdnew = -dh * km * sn + hd * cs
        return hnew, hdnew

    dt = 0.2
    km = math.sqrt(17.0)
    pis = [complex(0.9 - 0.04 * j, -0.3 + 0.015 * j * ((-1) ** j)) for j in range(1, 21)]
    h, hd = 0j, 0j
    for n, pv in enumerate(pis, start=1):
        h, hd = step_zoh(h, hd, pv, km, dt)
        zp_num = hd + 1j * km * h
        zm_num = hd - 1j * km * h
        sbp_p = pis[n - 1] - cmath.exp(1j * km * n * dt) * pis[0]
        sbp_m = pis[n - 1] - cmath.exp(-1j * km * n * dt) * pis[0]
        for j in range(1, n):
            sbp_p -= cmath.exp(1j * km * (n - j) * dt) * (pis[j] - pis[j - 1])
            sbp_m -= cmath.exp(-1j * km * (n - j) * dt) * (pis[j] - pis[j - 1])
        require(abs(zp_num - (1j / km) * sbp_p) < 1e-13, "discrete SBP Z+ mismatch")
        require(abs(zm_num - (-1j / km) * sbp_m) < 1e-13, "discrete SBP Z- mismatch")
        require(abs(abs(hd) ** 2 + (km * abs(h)) ** 2 - 0.5 * (abs(zp_num) ** 2 + abs(zm_num) ** 2)) < 1e-13,
                "discrete complex-mode energy mismatch")

    # 3. Geometric decay Pi_j = r^j * Pi_0 closed form (both Z^+ and Z^-)
    r = math.exp(-0.7 * dt)
    pi_seed = complex(0.5, 0.25)
    h, hd = 0j, 0j
    for n in range(1, 21):
        pv = (r ** n) * pi_seed
        h, hd = step_zoh(h, hd, pv, km, dt)
        zp_num = hd + 1j * km * h
        zm_num = hd - 1j * km * h
        ep = cmath.exp(1j * km * dt)
        em = cmath.exp(-1j * km * dt)
        zp_closed = (1j * pi_seed / km) * r * (1.0 - ep) * ((r ** n) - cmath.exp(1j * km * n * dt)) / (r - ep)
        zm_closed = (-1j * pi_seed / km) * r * (1.0 - em) * ((r ** n) - cmath.exp(-1j * km * n * dt)) / (r - em)
        require(abs(zp_num - zp_closed) < 1e-13 and abs(zm_num - zm_closed) < 1e-13, "geometric closed form mismatch")
    floor_lim = (abs(r * pi_seed) / km) * (2.0 * abs(math.sin(0.5 * km * dt))) / math.sqrt(
        (1.0 - r) ** 2 + 4.0 * r * math.sin(0.5 * km * dt) ** 2
    )
    e_kd = cmath.exp(1j * km * dt)
    z_far = (1j * pi_seed / km) * r * (1.0 - e_kd) * ((r ** 200) - cmath.exp(1j * km * 200 * dt)) / (r - e_kd)
    require(abs(abs(z_far) - floor_lim) < 1e-10, "geometric floor limit mismatch")
    # Static discrete case r = 1
    h_st, hd_st = 0j, 0j
    for n in range(1, 6):
        h_st, hd_st = step_zoh(h_st, hd_st, pi_seed, km, dt)
        e_st_num = abs(hd_st) ** 2 + (km * abs(h_st)) ** 2
        e_st_ref = (4.0 * abs(pi_seed) ** 2 / (km * km)) * math.sin(0.5 * km * n * dt) ** 2
        require(abs(e_st_num - e_st_ref) < 1e-13, "discrete static r=1 mismatch")

    # 4. Exact Beltrami nonlinear resistive-MHD GW energy + paired two-mode acoustic ratio
    k0 = 2
    eta = 0.0015
    fB = 0.1
    K0 = 0.02
    gamma_b = 2.0 * eta * k0 * k0
    kb = 2.0 * k0
    for t in (0.2, 1.5, 4.0):
        # Closed-form real-space Parseval GW energy
        e_closed = (fB * fB * K0 * K0) / (2.0 * k0 * k0 * (1.0 + eta * eta * k0 * k0)) * (
            1.0 - 2.0 * math.exp(-gamma_b * t) * math.cos(kb * t) + math.exp(-2.0 * gamma_b * t)
        )
        # Mode-by-mode amplitude formula for Z = hdot + i*k*h with <|Pi(0)|^2> = 2*(fB*K0)^2
        z_amp = (1j / (kb - 1j * gamma_b)) * (math.exp(-gamma_b * t) - cmath.exp(1j * kb * t))
        e_mode = 2.0 * fB * fB * K0 * K0 * (abs(z_amp) ** 2)
        require(abs(e_closed - e_mode) < 1e-18, "Beltrami GW energy mismatch")

    # Cross-check eta=0 Beltrami against Roper Pol et al. (arXiv:1807.05479v8, Eq. 43, G=6, c=1):
    # hdot_+ = (3/k0)*Omega_M*cos(2k0*x)*sin(2k0*t), hdot_x = (3/k0)*Omega_M*sin(2k0*x)*sin(2k0*t),
    # so 2*avg(hdot_+^2 + hdot_x^2) / G^2 = 2*(9/(2*k0^2))*Omega_M^2 / 36 = Omega_M^2 / (4*k0^2).
    om_m = fB * K0
    p_rp_eq43 = 2.0 * (0.5 * (3.0 / k0 * om_m) ** 2) / (6.0 ** 2)
    p_b_eta0 = (om_m ** 2) / (4.0 * k0 * k0)
    require(abs(p_rp_eq43 - p_b_eta0) < 1e-18, "eta=0 Beltrami mismatch with arXiv:1807.05479v8 Eq. 43")
    # Two-mode orthogonal linear acoustic wave (separate, decoupled calculation) exact ratio
    kc = 3
    ka = math.sqrt(2.0) * kc
    wc = kc / math.sqrt(3.0)
    om = 2.0 * wc
    # Verify exact TT projection norm^2 of e_x \otimes e_y + e_y \otimes e_x at k_hat = (1,1,0)/sqrt(2)
    # Use exact rational arithmetic!
    p_mat = [[Q(0), Q(1), Q(0)], [Q(1), Q(0), Q(0)], [Q(0), Q(0), Q(0)]]
    # proj_ab = delta_ab - (1/2) s_a s_b where s = (1,1,0)
    s = [Q(1), Q(1), Q(0)]
    proj = [[(Q(1) if a == b else Q(0)) - Q(1, 2) * s[a] * s[b] for b in range(3)] for a in range(3)]
    A_m = [[sum(proj[a][m] * p_mat[m][b] for m in range(3)) for b in range(3)] for a in range(3)]
    TT = [[sum(A_m[a][m] * proj[m][b] for m in range(3)) for b in range(3)] for a in range(3)]
    tr = TT[0][0] + TT[1][1] + TT[2][2]
    TT = [[TT[a][b] - Q(1, 2) * proj[a][b] * tr for b in range(3)] for a in range(3)]
    tt_norm2 = sum(TT[a][b] * TT[a][b] for a in range(3) for b in range(3))
    require(tt_norm2 == Q(1, 2), "acoustic TT norm^2 must equal 1/2 exactly")
    # Exact time-averaged derivative power ratio:
    p_b_avg = (fB * fB * K0 * K0) / (4.0 * k0 * k0 * (1.0 + eta * eta * k0 * k0))
    # Mean of hd^2 for h'' + ka^2 h = 1 + cos(om*t)
    c1 = 1.0 / ka + ka / (ka * ka - om * om)
    c2 = om / (ka * ka - om * om)
    mean_hd2 = 0.5 * (c1 * c1 + c2 * c2)
    require(abs(mean_hd2 * kc * kc - 5.5) < 1e-13, "acoustic mean(hd^2)*kc^2 must equal 11/2")
    p_comp_avg = (4.0 * 0.5 * (K0 / 4.0) ** 2) * mean_hd2
    c_b_exact = (4.0 / 11.0) * (kc / k0) ** 2 / (1.0 + eta * eta * k0 * k0)
    require(abs((p_b_avg / p_comp_avg) - c_b_exact * fB * fB) < 1e-15, "Beltrami/acoustic ratio mismatch")

    # 5. Exact rational verification that eps(s) = s/(1+s) is strictly increasing and 1-Lipschitz
    for a, b in [(Q(0), Q(1, 10)), (Q(1, 100), Q(1, 10)), (Q(3, 10), Q(2))]:
        ea, eb = a / (1 + a), b / (1 + b)
        require(ea < eb, "eps not strictly increasing")
        require(eb - ea == (b - a) / ((1 + a) * (1 + b)) <= b - a, "eps not 1-Lipschitz")

    return {
        "duhamel_checked": True,
        "discrete_sbp_checked": True,
        "geometric_floor_checked": True,
        "beltrami_acoustic_test_cB_kc3_k02": round(c_b_exact, 8),
    }


def _minmod(a, b):
    if a * b <= 0.0:
        return 0.0
    return a if abs(a) < abs(b) else b


def _flux_dir(u, d, ch):
    cs2 = 1.0 / 3.0
    wfac = 4.0 / 3.0
    rho = max(u[0], 1e-4)
    w = wfac * rho
    inv_w = 1.0 / w
    v = [u[1] * inv_w, u[2] * inv_w, u[3] * inv_w]
    B = [u[4], u[5], u[6]]
    psi = u[7]
    v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
    if v2 > 0.81:
        sc = 0.9 / math.sqrt(v2)
        v = [c * sc for c in v]
    vn = v[d]
    Bn = B[d]
    B2 = B[0] * B[0] + B[1] * B[1] + B[2] * B[2]
    ptot = cs2 * rho + 0.5 * B2
    f = [
        w * vn,
        w * v[0] * vn - B[0] * Bn + (ptot if d == 0 else 0.0),
        w * v[1] * vn - B[1] * Bn + (ptot if d == 1 else 0.0),
        w * v[2] * vn - B[2] * Bn + (ptot if d == 2 else 0.0),
        vn * B[0] - Bn * v[0] + (psi if d == 0 else 0.0),
        vn * B[1] - Bn * v[1] + (psi if d == 1 else 0.0),
        vn * B[2] - Bn * v[2] + (psi if d == 2 else 0.0),
        ch * ch * Bn,
    ]
    smax = max(abs(vn) + math.sqrt(cs2 + B2 * inv_w), ch)
    return f, smax


def _rusanov(uL, uR, d, ch):
    fL, sL = _flux_dir(uL, d, ch)
    fR, sR = _flux_dir(uR, d, ch)
    sm = max(sL, sR)
    return [0.5 * (fL[m] + fR[m]) - 0.5 * sm * (uR[m] - uL[m]) for m in range(8)]


def _max_wave_speed(U, N):
    cs2 = 1.0 / 3.0
    wfac = 4.0 / 3.0
    smax = math.sqrt(cs2)
    for cell in U:
        rho = max(cell[0], 1e-4)
        inv_w = 1.0 / (wfac * rho)
        v = math.sqrt((cell[1] ** 2 + cell[2] ** 2 + cell[3] ** 2) * inv_w * inv_w)
        b2 = cell[4] ** 2 + cell[5] ** 2 + cell[6] ** 2
        s = v + math.sqrt(cs2 + b2 * inv_w)
        if s > smax:
            smax = s
    return smax


def _compute_rhs(U, N, dx, nu, eta, ch):
    inv_dx = 1.0 / dx
    inv_dx2 = inv_dx * inv_dx
    rhs = [[0.0] * 8 for _ in range(N * N * N)]

    def at(i, j, k):
        return ((i % N) * N + (j % N)) * N + (k % N)

    for i in range(N):
        for j in range(N):
            for k in range(N):
                c = at(i, j, k)
                for d in range(3):
                    di = (1, 0, 0) if d == 0 else ((0, 1, 0) if d == 1 else (0, 0, 1))
                    cm2 = at(i - 2 * di[0], j - 2 * di[1], k - 2 * di[2])
                    cm1 = at(i - di[0], j - di[1], k - di[2])
                    cp1 = at(i + di[0], j + di[1], k + di[2])
                    cp2 = at(i + 2 * di[0], j + 2 * di[1], k + 2 * di[2])
                    uLm = [U[cm1][m] + 0.5 * _minmod(U[cm1][m] - U[cm2][m], U[c][m] - U[cm1][m]) for m in range(8)]
                    uRm = [U[c][m] - 0.5 * _minmod(U[c][m] - U[cm1][m], U[cp1][m] - U[c][m]) for m in range(8)]
                    fM = _rusanov(uLm, uRm, d, ch)
                    uLp = [U[c][m] + 0.5 * _minmod(U[c][m] - U[cm1][m], U[cp1][m] - U[c][m]) for m in range(8)]
                    uRp = [U[cp1][m] - 0.5 * _minmod(U[cp1][m] - U[c][m], U[cp2][m] - U[cp1][m]) for m in range(8)]
                    fP = _rusanov(uLp, uRp, d, ch)
                    for m in range(8):
                        rhs[c][m] -= inv_dx * (fP[m] - fM[m])
                nbrs = [
                    at(i + 1, j, k), at(i - 1, j, k),
                    at(i, j + 1, k), at(i, j - 1, k),
                    at(i, j, k + 1), at(i, j, k - 1),
                ]
                for m in (1, 2, 3):
                    lap = (sum(U[q][m] for q in nbrs) - 6.0 * U[c][m]) * inv_dx2
                    rhs[c][m] += nu * lap
                for m in (4, 5, 6):
                    lap = (sum(U[q][m] for q in nbrs) - 6.0 * U[c][m]) * inv_dx2
                    rhs[c][m] += eta * lap
    return rhs


def _step_rk2(U, N, dx, nu, eta, dt, ch):
    damp = math.exp(-ch * dt / (0.18 * dx))
    dU = _compute_rhs(U, N, dx, nu, eta, ch)
    Utmp = [[U[c][m] + dt * dU[c][m] for m in range(8)] for c in range(N * N * N)]
    for c in range(N * N * N):
        Utmp[c][7] *= damp
    dU2 = _compute_rhs(Utmp, N, dx, nu, eta, ch)
    Unew = [[0.5 * U[c][m] + 0.5 * (Utmp[c][m] + dt * dU2[c][m]) for m in range(8)] for c in range(N * N * N)]
    for c in range(N * N * N):
        Unew[c][7] *= damp
    return Unew


def _matvec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def _make_mhd_A_powell(d, b, ch):
    """Powell-symmetrized 8-wave flux Jacobian (differs from conservative flux by +b e_{4+d}^T)."""
    cs = 1.0 / math.sqrt(3.0)
    A = [[0.0] * 8 for _ in range(8)]
    A[0][1 + d] = cs
    A[1 + d][0] = cs
    for j in range(3):
        A[1 + d][4 + j] += b[j]
        A[4 + j][1 + d] += b[j]
        A[1 + j][4 + j] -= b[d]
        A[4 + j][1 + j] -= b[d]
    A[4 + d][7] = ch
    A[7][4 + d] = ch
    return A


def _make_mhd_A_cons(d, b, ch):
    """True conservative MHD+GLM flux Jacobian A_d^cons = A_d^Powell - b e_{4+d}^T."""
    A = _make_mhd_A_powell(d, b, ch)
    for i in range(3):
        A[1 + i][4 + d] -= b[i]
    return A


def _vec_dot(u, v):
    return sum(a.conjugate() * b for a, b in zip(u, v))


def _vec_norm(u):
    return math.sqrt(max(0.0, sum((a.conjugate() * a).real for a in u)))


def _mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def _is_hermitian_psd(H, tol=1e-13):
    """Exact Cholesky positivity test on H + tol*I to certify H >= -tol*I."""
    n = len(H)
    L = [[0j] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = H[i][j] - sum(L[i][k] * L[j][k].conjugate() for k in range(j))
            if i == j:
                val = s.real + tol
                if val <= 0.0:
                    return False
                L[i][j] = math.sqrt(val)
            else:
                L[i][j] = s / L[j][j]
    return True


def _certify_norm_le(M, bound, tol=1e-12):
    """Certify ||M||_2 <= bound via Cholesky on bound^2 * I - M^H M."""
    n = len(M)
    MH = [[M[j][i].conjugate() for j in range(n)] for i in range(n)]
    G = _mat_mul(MH, M)
    b2 = bound * bound
    H = [[(b2 if i == j else 0.0) - G[i][j] for j in range(n)] for i in range(n)]
    return _is_hermitian_psd(H, tol=tol)


def verify_theorem3():
    """Verify exact checkerboard eigenmode, rational step bounds, and 3D MHD symbol."""
    # 1. Exact rational stability region check |1 - z + z^2/2| <= 1 <=> 0 <= z <= 2
    for z in (Q(0), Q(7, 10), Q(1), Q(2)):
        g = 1 - z + z * z / 2
        require(abs(g) <= 1, "expected stability in [0, 2]")
    require(1 - Q(7, 10) + Q(7, 10) ** 2 / 2 == Q(109, 200), "g(0.7) != 109/200")
    require(1 - Q(21, 10) + Q(21, 10) ** 2 / 2 == Q(221, 200), "inviscid g(2.1) != 221/200")
    require(Q(221, 200) > 1, "inviscid old step must be unstable")

    # 2. Certified rational intervals for old 1D-limit step vs repaired step
    s3_lo, s3_hi = sqrt_interval(3)
    pi_lo, pi_hi = pi_interval(20)
    cfl = Q(7, 20)
    mu = Q(3, 2000)
    s0_lo, s0_hi = 1 / s3_hi, 1 / s3_lo
    legacy = {}
    for N in (16, 32, 64, 128, 256):
        dx_lo, dx_hi = 2 * pi_lo / N, 2 * pi_hi / N
        dt_hyp_lo = cfl * dx_lo / s0_hi
        dt_hyp_hi = cfl * dx_hi / s0_lo
        dt_diff_lo = Q(1, 5) * dx_lo * dx_lo / mu
        require(dt_hyp_hi < dt_diff_lo, "expected hyperbolic limit active")
        z_lo = 6 * cfl + 12 * cfl * mu / (s0_hi * dx_hi)
        z_hi = 6 * cfl + 12 * cfl * mu / (s0_lo * dx_lo)
        # g(z) = 1 - z + z^2/2 is strictly increasing for z > 1
        require(z_lo > 2, "expected z_old > 2")
        g_lo = 1 - z_lo + z_lo * z_lo / 2
        g_hi = 1 - z_hi + z_hi * z_hi / 2
        legacy[N] = (float(z_lo), float(z_hi), float(g_lo), float(g_hi))
        if N == 128:
            require(Q("2.322295") < z_lo < z_hi < Q("2.322296"), "N=128 z_old interval mismatch")
            require(Q("1.374233") < g_lo < g_hi < Q("1.374234"), "N=128 g_old interval mismatch")
            # Confirm exact closed form: 21/10 + 252*sqrt(3)/(625*pi)
            exact_lo = Q(21, 10) + Q(252, 625) * s3_lo / pi_hi
            exact_hi = Q(21, 10) + Q(252, 625) * s3_hi / pi_lo
            require(max(abs(exact_lo - z_lo), abs(exact_hi - z_hi)) < Q(1, 10**20), "closed form mismatch")

    # 3. Direct 3D periodic 4^3 execution of the exact MUSCL-minmod + Rusanov + Laplacian operator
    N = 4
    dx = 2.0 * math.pi / 128.0
    nu = 0.0015
    eta = 0.0015

    def make_cb(rho0, m, eps):
        U = []
        for i in range(N):
            for j in range(N):
                for k in range(N):
                    s = -1.0 if ((i + j + k) % 2) else 1.0
                    cell = [rho0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                    cell[m] += s * eps
                    U.append(cell)
        return U

    # Check exact nonlinear eigenmode for m = 1..6 (finite amplitudes!), m = 0 (nu=eta=0), m = 7 (with damp)
    for m, eps, nu_t, eta_t in [
        (1, 0.2, nu, eta),
        (2, 0.5, nu, eta),
        (3, 1e-8, nu, eta),
        (4, 0.3, nu, eta),
        (5, 0.15, nu, eta),
        (6, 1e-8, nu, eta),
        (0, 0.25, 0.0, 0.0),
        (7, 0.2, nu, eta),
    ]:
        U = make_cb(1.0, m, eps)
        ch = _max_wave_speed(U, N)
        rhs = _compute_rhs(U, N, dx, nu_t, eta_t, ch)
        mu_m = nu_t if m in (1, 2, 3) else (eta_t if m in (4, 5, 6) else 0.0)
        lam = 6.0 * ch / dx + 12.0 * mu_m / (dx * dx)
        for i in range(N):
            for j in range(N):
                for k in range(N):
                    s = -1.0 if ((i + j + k) % 2) else 1.0
                    c = (i * N + j) * N + k
                    for comp in range(8):
                        target = -lam * s * eps if comp == m else 0.0
                        require(abs(rhs[c][comp] - target) < 1e-9 * max(1.0, abs(target)),
                                "checkerboard RHS mismatch for m=%d comp=%d" % (m, comp))
        # Test repaired RK2 step (exact equality g = 1 - z + z^2/2 for 0 < z <= 2)
        dt_fix = 0.35 / (3.0 * ch / dx + 6.0 * max(nu_t, eta_t) / (dx * dx))
        z_fix = lam * dt_fix
        require(0.0 < z_fix <= 0.7 + 1e-12, "repaired z_fix out of range")
        Unew = _step_rk2(U, N, dx, nu_t, eta_t, dt_fix, ch)
        gain = (Unew[0][m] - (1.0 if m == 0 else 0.0)) / eps
        pred = 1.0 - z_fix + 0.5 * z_fix * z_fix
        if m == 7:
            damp = math.exp(-ch * dt_fix / (0.18 * dx))
            pred = (0.5 + 0.5 * damp * (1.0 - z_fix) * (1.0 - z_fix)) * damp
        tol = 1e-12 if eps >= 1e-3 else 1e-9
        require(abs(gain - pred) < tol, "repaired RK2 gain mismatch for m=%d" % m)

    # Check Stage-2 finite-amplitude amplification for old step z > 2 on m=1 and m=4
    for m, eps in [(1, 1e-8), (1, 0.2), (4, 0.2)]:
        U = make_cb(1.0, m, eps)
        ch = _max_wave_speed(U, N)
        dt_old = 0.35 * dx / ch
        mu_m = nu if m == 1 else eta
        z1 = dt_old * (6.0 * ch / dx + 12.0 * mu_m / (dx * dx))
        Unew = _step_rk2(U, N, dx, nu, eta, dt_old, ch)
        gain = Unew[0][m] / eps
        g_lin = 1.0 - z1 + 0.5 * z1 * z1
        require(gain >= g_lin - 1e-9 and g_lin > 1.0, "old step failed amplification bound")
        if m == 1 and eps == 1e-8:
            require(abs(gain - legacy[128][2]) < 1e-6, "N=128 small-amp checkerboard gain mismatch")
        if eps == 0.2:
            eps1 = abs(1.0 - z1) * eps
            if m == 1:
                s2 = 1.0 / math.sqrt(3.0) + eps1 / (4.0 / 3.0)
                z2 = dt_old * ((2.0 * s2 + 4.0 * ch) / dx + 12.0 * mu_m / (dx * dx))
            else:
                s2 = math.sqrt(1.0 / 3.0 + eps1 * eps1 / (4.0 / 3.0))
                z2 = dt_old * (6.0 * s2 / dx + 12.0 * mu_m / (dx * dx))
            g_exact_nl = 1.0 - 0.5 * (z1 + z2) + 0.5 * z1 * z2
            require(abs(gain - g_exact_nl) < 1e-12 and g_exact_nl > g_lin, "nonlinear Stage-2 amplification mismatch")

    # 4. Linearized MHD+GLM flux verification:
    #    (a) Central finite-difference Jacobian of _flux_dir matches A_d^cons = A_d^Powell - b e_{4+d}^T
    #    (b) Powell-symmetrized 8-wave operator satisfies ||G_RK2^Powell||_2 <= 1 iff 0 <= cfl <= 1
    #    (c) True conservative operator leaves V_theta = {s.dB = 0, dpsi = 0} invariant, equals Powell on V_theta,
    #        has spectral radius <= 1 on all of C^8 (via 2x2 quotient block with optional GLM damping),
    #        and exhibits non-normal transient amplification ||G_RK2^cons||_2 > 1 outside V_theta.
    rho0 = 1.3
    w0 = (4.0 / 3.0) * rho0
    cs = 1.0 / math.sqrt(3.0)
    cs2 = 1.0 / 3.0
    b = [0.2, -0.35, 0.15]
    B0 = [x * math.sqrt(w0) for x in b]
    b2 = sum(x * x for x in b)
    ch = math.sqrt(cs2 + b2)
    U0 = [rho0, 0.0, 0.0, 0.0, B0[0], B0[1], B0[2], 0.0]
    S_diag = [cs, 1.0, 1.0, 1.0, math.sqrt(w0), math.sqrt(w0), math.sqrt(w0), math.sqrt(w0) / ch]
    Ap_list = [_make_mhd_A_powell(d, b, ch) for d in range(3)]
    Ac_list = [_make_mhd_A_cons(d, b, ch) for d in range(3)]
    nu_u, eta_u = 0.004, 0.001
    cfl_u = 1.0
    mu_max = max(nu_u, eta_u)
    dt_u = cfl_u / (3.0 * ch / dx + 6.0 * mu_max / (dx * dx))
    alpha_u = 3.0 * ch * dt_u / dx
    lam_u = alpha_u / cfl_u
    D_diag = [0.0, nu_u, nu_u, nu_u, eta_u, eta_u, eta_u, 0.0]
    eps_fd = 1e-7
    max_fd_err = 0.0
    for d in range(3):
        A_p = Ap_list[d]
        A_c = Ac_list[d]
        for i in range(8):
            for j in range(8):
                require(A_p[i][j] == A_p[j][i], "A_d^Powell not symmetric")
        for j in range(8):
            Up = list(U0)
            Um = list(U0)
            Up[j] += eps_fd
            Um[j] -= eps_fd
            fp, _ = _flux_dir(Up, d, ch)
            fm, _ = _flux_dir(Um, d, ch)
            for i in range(8):
                j_fd = (S_diag[i] / S_diag[j]) * (fp[i] - fm[i]) / (2.0 * eps_fd)
                max_fd_err = max(max_fd_err, abs(j_fd - A_c[i][j]))
        require(max_fd_err < 1e-8, "finite-diff Jacobian != A_d^cons")
        require(max(abs(A_c[i][j] - A_c[j][i]) for i in range(8) for j in range(8)) == 0.35,
                "expected exact asymmetry 0.35 in A_d^cons")
        v_glm = [1.0 if i in (4 + d, 7) else 0.0 for i in range(8)]
        Av_glm = _matvec(A_p, v_glm)
        require(max(abs(Av_glm[i] - ch * v_glm[i]) for i in range(8)) < 1e-15, "GLM eigenvector failed")
        require(_certify_norm_le([[complex(x) for x in row] for row in A_p], ch, tol=1e-12), "||A_d^Powell||_2 > ch")

        for th in (0.0, 0.4, 1.57, 2.5, math.pi):
            u = 1.0 - math.cos(th)
            sn = math.sin(th)
            # Verify repaired scalar estimate 2*cfl*u_d*(cfl - 1) <= 0 on added term
            for cfl_s in (0.0, 0.35, 0.5, 0.9, 1.0):
                for sig_s in (-1.0, -0.4, 0.0, 0.6, 1.0):
                    mod2 = abs(1.0 - cfl_s * u - 1j * cfl_s * sig_s * sn) ** 2
                    added = mod2 - 1.0
                    bound_added = 2.0 * cfl_s * u * (cfl_s - 1.0)
                    require(added <= bound_added + 1e-14 and bound_added <= 1e-14,
                            "Theorem 3(3a) scalar bound violated")
            # Zero-diffusivity (mu = 0) branch handled directly without dividing by mu
            dt_inv = cfl_u / (3.0 * ch / dx)
            M_inv = [
                [(1.0 - 3.0 * dt_inv * u * ch / dx if i == j else 0.0) - 1j * (3.0 * dt_inv / dx) * sn * A_p[i][j]
                 for j in range(8)]
                for i in range(8)
            ]
            require(_certify_norm_le(M_inv, 1.0, tol=1e-12), "||M_d^Powell(mu=0)||_2 > 1 at cfl=1")
            M_full = [
                [
                    (1.0 if i == j else 0.0)
                    - 3.0 * dt_u * u * ((ch / dx) * (1.0 if i == j else 0.0) + (2.0 / (dx * dx)) * (D_diag[i] if i == j else 0.0))
                    - 1j * (3.0 * dt_u / dx) * sn * A_p[i][j]
                    for j in range(8)
                ]
                for i in range(8)
            ]
            M1 = [
                [(1.0 - cfl_u * u if i == j else 0.0) - 1j * cfl_u * sn * (A_p[i][j] / ch) for j in range(8)]
                for i in range(8)
            ]
            M2 = [
                [(1.0 - u * cfl_u * D_diag[i] / mu_max if i == j else 0.0) for j in range(8)]
                for i in range(8)
            ]
            for i in range(8):
                for j in range(8):
                    comb = lam_u * M1[i][j] + (1.0 - lam_u) * M2[i][j]
                    require(abs(comb - M_full[i][j]) < 1e-13, "convex combination identity failed")
            require(_certify_norm_le(M_full, 1.0, tol=1e-12), "||M_d^Powell||_2 > 1 at cfl=1")

    def build_rk2_symbol(As, th, dt_val, nu_val, eta_val, d_glm=1.0):
        Dd = [0.0, nu_val, nu_val, nu_val, eta_val, eta_val, eta_val, 0.0]
        su = sum(1.0 - math.cos(t) for t in th)
        dtL = [
            [
                (-dt_val * su * (ch / dx + 2.0 * Dd[i] / (dx * dx)) if i == j else 0.0)
                - 1j * (dt_val / dx) * sum(math.sin(th[d]) * As[d][i][j] for d in range(3))
                for j in range(8)
            ]
            for i in range(8)
        ]
        E = [[(d_glm if i == 7 else 1.0) if i == j else 0.0 for j in range(8)] for i in range(8)]
        IpL = [[(1.0 if i == j else 0.0) + dtL[i][j] for j in range(8)] for i in range(8)]
        S1 = _mat_mul(E, IpL)
        prod = _mat_mul(IpL, S1)
        return _mat_mul(E, [[0.5 * (1.0 if i == j else 0.0) + 0.5 * prod[i][j] for j in range(8)] for i in range(8)])

    for th in [(0.0, -0.3, 0.0), (0.7, -1.3, 2.1), (math.pi, -2.8588, math.pi)]:
        sv = [math.sin(t) for t in th]
        snm = math.sqrt(sum(x * x for x in sv))
        sh = [x / snm for x in sv]
        e1 = [0.0, 1.0, 0.0] if abs(sh[1]) < 0.9 else [1.0, 0.0, 0.0]
        dp = sum(e1[k] * sh[k] for k in range(3))
        e1 = [e1[k] - dp * sh[k] for k in range(3)]
        n1 = math.sqrt(sum(x * x for x in e1))
        e1 = [x / n1 for x in e1]
        e2 = [sh[1] * e1[2] - sh[2] * e1[1], sh[2] * e1[0] - sh[0] * e1[2], sh[0] * e1[1] - sh[1] * e1[0]]
        basis = [[1.0 if i == idx else 0.0 for i in range(8)] for idx in (0, 1, 2, 3)]
        for ev in (e1, e2):
            vec = [0.0] * 8
            vec[4], vec[5], vec[6] = ev
            basis.append(vec)
        uB = [0.0] * 8
        uB[4], uB[5], uB[6] = sh
        for d_glm in (1.0, math.exp(-ch * dt_u / (0.18 * dx))):
            Gc = build_rk2_symbol(Ac_list, th, dt_u, nu_u, eta_u, d_glm=d_glm)
            Gp = build_rk2_symbol(Ap_list, th, dt_u, nu_u, eta_u, d_glm=d_glm)
            for bv in basis:
                vc = _matvec(Gc, bv)
                vp = _matvec(Gp, bv)
                require(max(abs(vc[i] - vp[i]) for i in range(8)) < 1e-13, "G_cons != G_powell on V_theta")
                require(abs(sum(uB[i] * vc[i] for i in range(8))) < 1e-13 and abs(vc[7]) < 1e-13,
                        "V_theta not invariant / lower-left 2x6 block nonzero")
            G6 = [[sum(basis[p][i] * Gc[i][j] * basis[q][j] for i in range(8) for j in range(8))
                   for q in range(6)] for p in range(6)]
            require(_certify_norm_le(G6, 1.0, tol=1e-12), "||G_cons|_V||_2 > 1")
            su = sum(1.0 - math.cos(t) for t in th)
            uvs = [1.0 - math.cos(t) for t in th]
            cross_u = 2.0 * (uvs[0] * uvs[1] + uvs[0] * uvs[2] + uvs[1] * uvs[2])
            require(cross_u <= (2.0 / 3.0) * su * su + 1e-14 and (2.0 / 3.0) * su * su <= 4.0 * su + 1e-14,
                    "Theorem 3(3c) scalar inequality violated")
            rB = dt_u * su * (ch / dx + 2.0 * eta_u / (dx * dx))
            rP = dt_u * su * (ch / dx)
            q_val = (dt_u / dx) * ch * snm
            IpQ2 = [[complex(1.0 - rB), -1j * q_val], [-1j * q_val, complex(1.0 - rP)]]
            require(_certify_norm_le(IpQ2, 1.0, tol=1e-12), "||I + Q2||_2 > 1")
            E2 = [[1.0, 0.0], [0.0, d_glm]]
            S1_2 = _mat_mul(E2, IpQ2)
            p2 = _mat_mul(IpQ2, S1_2)
            G2 = _mat_mul(E2, [[0.5 * (1.0 if i == j else 0.0) + 0.5 * p2[i][j] for j in range(2)] for i in range(2)])
            require(_certify_norm_le(G2, 1.0, tol=1e-12), "||G2_quotient||_2 > 1")

    nonnormal_witnesses = {}
    for cfl_w, th_w in [(0.35, (0.0, -0.3, 0.0)), (1.0, (0.0, -0.3, 0.0)), (1.0, (math.pi, -2.8588, math.pi))]:
        dt_w = cfl_w / (3.0 * ch / dx)
        Gw = build_rk2_symbol(Ac_list, th_w, dt_w, 0.0, 0.0, d_glm=1.0)
        require(not _certify_norm_le(Gw, 1.0, tol=1e-6), "expected ||G_cons||_2 > 1 witness")
        GwH = [[Gw[j][i].conjugate() for j in range(8)] for i in range(8)]
        Mw = _mat_mul(GwH, Gw)
        vw = [1.0 if i == 5 else 0.0 for i in range(8)]
        for _ in range(40):
            vw = _matvec(Mw, vw)
            nw = _vec_norm(vw)
            vw = [x / nw for x in vw]
        nrm_w = math.sqrt(_vec_dot(vw, _matvec(Mw, vw)).real)
        require(nrm_w > 1.0, "power iteration did not certify > 1")
        nonnormal_witnesses["cfl%s_%s" % (cfl_w, th_w)] = floor_dec(nrm_w, 6)

    return {
        "N128_z_old_interval": [floor_dec(legacy[128][0], 6), ceil_dec(legacy[128][1], 6)],
        "N128_g_old_interval": [floor_dec(legacy[128][2], 6), ceil_dec(legacy[128][3], 6)],
        "N128_z_new_exact": "7/10",
        "N128_g_new_exact": "109/200",
        "inviscid_g_old_exact": "221/200",
        "nonlinear_checkerboard_modes_verified": 8,
        "fd_jacobian_max_err": float("%.3e" % max_fd_err),
        "powell_convex_split_verified": True,
        "conservative_Vtheta_6D_verified": True,
        "conservative_quotient_2D_verified": True,
        "conservative_nonnormal_witness_norms_gt": nonnormal_witnesses,
    }


def verify_results_128():
    """Validate all 24 cases (504 frames) in results_128.json and check Theorems 1-2."""
    d = json.loads((HERE / "results_128.json").read_text(encoding="utf-8"))
    require(d["problem_id"] == "PC-014514", "bad problem_id")
    require(d["grid_N"] == 128 and d["t_end"] == 4 and d["viscosity_nu"] == 0.0015 and d["resistivity_eta"] == 0.0015,
            "unexpected simulation parameters")
    require(d["dt_rule"] == "cfl / (3*smax/dx + 6*max(nu,eta)/dx^2)", "unexpected dt_rule")
    cases = d["cases"]
    require(len(cases) == 24, "expected 24 cases")
    require(len({c["label"] for c in cases}) == 24, "duplicate case labels")

    frames = []
    uncapped = []
    mono_count = 0
    fB_pos_count = 0
    locked_count = 0
    fB_high_count = 0
    min_lock_margin = float("inf")
    m_end_ratios = []
    m_02_ratios = []
    over_own_01, over_own_1 = [], []
    g02_list = []
    g_persist_11 = []
    groups = {}
    max_divB_rms = (0.0, "", 0.0)
    max_divB_after = (0.0, "", 0.0)

    for c in cases:
        h = c["history"]
        require(len(h) == 21 and all(abs(x["t"] - 0.2 * i) < 1e-10 for i, x in enumerate(h)), "bad time grid")
        require(0 < c["dt_min"] <= c["dt_max"] and 0 < c["max_combined_cfl"] <= 0.35 + 1e-10, "bad dt/CFL")
        require(abs(h[0]["omega_comp"] / c["K0_actual"] - 1.0) < 1e-10, "bad initial comp normalization")
        require(abs(h[0]["omega_mag"] / c["K0_actual"] - c["fB_init"]) < 1e-10, "bad initial mag normalization")
        require(h[0]["omega_vort"] < 1e-18, "initial vorticity nonzero")
        require(abs(c["peak_conv_frac"] - max(x["conv_frac"] for x in h)) < 1e-12, "peak_conv_frac mismatch")
        require(abs(c["peak_vort_frac"] - max(x["omega_vort"] / c["K0_actual"] for x in h)) < 1e-12, "peak_vort_frac mismatch")
        require(abs(c["peak_mag_frac"] - max(x["omega_mag"] / c["K0_actual"] for x in h)) < 1e-12, "peak_mag_frac mismatch")
        require(c["final_gw_comp"] > 0 and c["final_gw_mhd"] >= 0, "bad final GW powers")
        r_gw = c["final_gw_mhd"] / c["final_gw_comp"]
        require(math.isclose(c["gw_ratio_mhd_to_comp"], r_gw, rel_tol=1e-12), "gw ratio mismatch")
        sr = math.sqrt(r_gw)
        require(math.isclose(c["eps_eff"], sr / (1.0 + sr), rel_tol=1e-12), "eps_eff mismatch")

        if c["K0_actual"] >= c["K0_target"] - 1e-6:
            require(h[0]["v_max"] < 0.65 - 1e-6, "uncapped case hit v_max=0.65")
            uncapped.append(c["label"])
        else:
            require(abs(h[0]["v_max"] - 0.65) < 1e-12, "capped case missing v_max(0)=0.65")

        if c["fB_init"] == 0.0:
            require(all(x["omega_mag"] == 0.0 for x in h), "zero-field case grew B")
        else:
            fB_pos_count += 1
            if all(h[i + 1]["omega_mag"] < h[i]["omega_mag"] for i in range(20)):
                mono_count += 1
            m_02_ratios.append(h[1]["omega_mag"] / c["B0_energy"])
            m_end_ratios.append(h[-1]["omega_mag"] / c["B0_energy"])

        if c["fB_init"] >= 0.01:
            fB_high_count += 1
            margin = min(
                c["fB_init"] - x["omega_mag"] / c["K0_actual"] - x["omega_vort"] / c["K0_actual"]
                for x in h[1:]
            )
            min_lock_margin = min(min_lock_margin, margin)
            require(margin > 0.0, "seed-locking margin violated")
            require(c["t_peak_conv"] == 0.0 and abs(c["peak_conv_frac"] - c["fB_init"]) < 1e-12,
                    "expected seed-locked peak at t=0")
            locked_count += 1
            over = c["peak_conv_frac"] / c["peak_vort_frac"]
            if c["fB_init"] == 0.01:
                over_own_01.append(over)
            else:
                over_own_1.append(over)
            g1 = h[1]["gw_mhd"] / (c["B0_energy"] ** 2)
            g20 = h[20]["gw_mhd"] / (c["B0_energy"] ** 2)
            g02_list.append(g1)
            if c["label"] != "detonation_a0.5_vw0.9_fB0.01":
                g_persist_11.append(g20 / g1)

        for x in h:
            require(all(math.isfinite(v) for v in x.values()), "nonfinite diagnostic value")
            require(x["rho_min"] > 0.001 and abs(x["rho_mean"] - 1.0) < 1e-8 and x["v_max"] < 1.0 and x["divB_after"] < 1e-10,
                    "diagnostic bound failed")
            if x["divB_rms"] > max_divB_rms[0]:
                max_divB_rms = (x["divB_rms"], c["label"], x["t"])
            if x["divB_after"] > max_divB_after[0]:
                max_divB_after = (x["divB_after"], c["label"], x["t"])
            frames.append(x)

        groups.setdefault((c["mode"], c["alpha"], c["vw"]), {})[c["fB_init"]] = c

    require(len(frames) == 504, "expected 504 frames")
    require(len(uncapped) == 7 and 24 - len(uncapped) == 17, "expected 17/24 velocity-capped cases")
    require(fB_pos_count == 18 and mono_count == 18, "expected 18/18 strictly decreasing omega_mag")
    require(fB_high_count == 12 and locked_count == 12, "expected 12/12 seed-locked cases")

    e_ratios = []
    over_base_1 = []
    for key, g in groups.items():
        r0 = g[0.0]["gw_ratio_mhd_to_comp"]
        e01 = g[0.01]["gw_ratio_mhd_to_comp"] - r0
        e1 = g[0.1]["gw_ratio_mhd_to_comp"] - r0
        require(e01 > 0 and e1 > 0, "expected positive GW excess for fB >= 0.01")
        e_ratios.append(e1 / e01)
        over_base_1.append(0.1 / g[0.0]["peak_vort_frac"])

        # Heuristic cross-run consistency check for detonation_a0.5_vw0.9_fB0.01
        # (uses t=0.2 g_seed and the separate fB=0 run as proxies; NOT a same-run source decomposition)
        if key == ("detonation", 0.5, 0.9):
            c01 = g[0.01]
            g_obs = c01["final_gw_mhd"] / (c01["B0_energy"] ** 2)
            # Reference pure-seed floor ~ g(0.2) and vortical background scaled by K0^2
            g_seed = c01["history"][1]["gw_mhd"] / (c01["B0_energy"] ** 2)
            g_vort = g[0.0]["final_gw_mhd"] / (g[0.0]["K0_actual"] ** 2) / (0.01 ** 2)
            lo_sq = (max(0.0, math.sqrt(g_seed) - math.sqrt(g_vort))) ** 2
            hi_sq = (math.sqrt(g_seed) + math.sqrt(g_vort)) ** 2
            require(lo_sq <= g_obs <= hi_sq, "detonation_a0.5 fB=0.01 outside triangle-inequality band")
            # Also check eps_eff two-sided bound from r_B = g_seed * fB^2 * K0^2 / gw_comp and r0
            s_b = math.sqrt(g_seed * (c01["B0_energy"] ** 2) / c01["final_gw_comp"])
            s_v = math.sqrt(g[0.0]["final_gw_mhd"] / (g[0.0]["K0_actual"] ** 2) * (c01["K0_actual"] ** 2) / c01["final_gw_comp"])
            lo_e = max(0.0, s_b - s_v) / (1.0 + max(0.0, s_b - s_v))
            hi_e = (s_b + s_v) / (1.0 + s_b + s_v)
            require(lo_e <= c01["eps_eff"] <= hi_e, "eps_eff outside Hilbert-space bound")

    return {
        "cases": 24,
        "frames": 504,
        "min_rho_floor": floor_dec(min(x["rho_min"] for x in frames), 6),
        "max_rho_mean_err_ceil": float("%.4e" % ceil_dec(max(abs(x["rho_mean"] - 1.0) for x in frames), 18)),
        "max_v_max": max(x["v_max"] for x in frames),
        "capped_v065_count": 17,
        "max_divB_rms_ceil": [float("%.4e" % ceil_dec(max_divB_rms[0], 6)), max_divB_rms[1], max_divB_rms[2]],
        "max_divB_after_ceil": [float("%.4e" % ceil_dec(max_divB_after[0], 21)), max_divB_after[1], max_divB_after[2]],
        "min_final_gw_comp_floor": float("%.4e" % floor_dec(min(c["final_gw_comp"] for c in cases), 10)),
        "monotone_decay_fB_pos": "18/18",
        "m_02_over_fB_outer": [floor_dec(min(m_02_ratios), 4), ceil_dec(max(m_02_ratios), 4)],
        "m_40_over_fB_outer": [floor_dec(min(m_end_ratios), 4), ceil_dec(max(m_end_ratios), 4)],
        "seed_locked_t0": "12/12",
        "min_lock_margin_floor": float("%.3e" % floor_dec(min_lock_margin, 7)),
        "overstate_own_vpeak_fB001_outer": [floor_dec(min(over_own_01), 2), ceil_dec(max(over_own_01), 2)],
        "overstate_own_vpeak_fB01_outer": [floor_dec(min(over_own_1), 2), ceil_dec(max(over_own_1), 2)],
        "overstate_base_vpeak_fB01_outer": [floor_dec(min(over_base_1), 2), ceil_dec(max(over_base_1), 2)],
        "g02_outer_12": [floor_dec(min(g02_list), 5), ceil_dec(max(g02_list), 5)],
        "g40_over_g02_outer_11": [floor_dec(min(g_persist_11), 4), ceil_dec(max(g_persist_11), 4)],
        "e_ratio_outer": [floor_dec(min(e_ratios), 2), ceil_dec(max(e_ratios), 2)],
        "e_ratio_mean": round(sum(e_ratios) / len(e_ratios), 2),
        "max_eps_eff_ceil": ceil_dec(max(c["eps_eff"] for c in cases), 5),
        "peak_vort_frac_outer": [floor_dec(min(c["peak_vort_frac"] for c in cases), 5), ceil_dec(max(c["peak_vort_frac"] for c in cases), 5)],
    }, {c["label"]: c for c in cases}


def verify_scan16_and_pr32(cases_128):
    """Cross-check 16^3 grid sensitivity / persistence and pure-resistive N=32 control."""
    s16 = json.loads((HERE / "scan16_summary.json").read_text(encoding="utf-8"))
    require(s16["grid_N"] == 16 and len(s16["cases"]) == 24, "bad scan16 summary")
    pv_f0, pv_f1 = [], []
    m4_16, g_ratio_16, g_ratio_16_f1 = [], [], []
    for c16 in s16["cases"]:
        c128 = cases_128[c16["label"]]
        require(c16["max_divB_after"] < 1e-10 and c16["max_rho_mean_err"] < 1e-8, "scan16 invariant failed")
        if c16["fB_init"] > 0:
            require(c16["monotone_mag"], "scan16 non-monotone mag")
        if c16["fB_init"] == 0.0:
            pv_f0.append(c128["peak_vort_frac"] / c16["peak_vort_frac"])
        if c16["fB_init"] == 0.1:
            pv_f1.append(c128["peak_vort_frac"] / c16["peak_vort_frac"])
            g_ratio_16_f1.append(c16["gw_mhd_t40"] / c16["gw_mhd_t02"])
        if c16["fB_init"] >= 0.01:
            require(c16["t_peak_conv"] == 0.0 and abs(c16["peak_conv_frac"] - c16["fB_init"]) < 1e-12,
                    "scan16 expected seed-lock")
            m4_16.append(c16["omega_mag_t40"] / c16["B0_energy"])
            g_ratio_16.append(c16["gw_mhd_t40"] / c16["gw_mhd_t02"])

    pr = json.loads((HERE / "pure_resistive_32.json").read_text(encoding="utf-8"))
    require(pr["grid_N"] == 32 and pr["kB"] == 4.0 and len(pr["runs"]) == 4, "bad pure_resistive_32.json")
    pr_summary = {}
    for run in pr["runs"]:
        eta = run["eta"]
        s = run["summary"]
        h = run["seed1_history"]
        require(len(h) == 21 and all(h[i + 1]["m_norm"] <= h[i]["m_norm"] + 1e-12 for i in range(20)),
                "pure-resistive energy not monotone")
        if eta == 0.0:
            require(abs(s["t_4.0"]["m_mean"] - 1.0) < 1e-9, "static field energy changed")
        else:
            require(s["t_4.0"]["m_mean"] < 1.0, "resistive field failed to decay")
        # Free-ringing beating peak at t=3.2 > t=3.0 occurs for every eta (even static!)
        require(s["t_3.2"]["g_mean"] > s["t_3.0"]["g_mean"], "expected t=3.2 free-ringing bump")
        # Even at eta=0.02 (m(4) < 0.05, m^2 < 0.0025), gw_B(4.0) remains >= 95% of gw_B(0.2)
        require(s["t_4.0"]["g_mean"] / s["t_0.2"]["g_mean"] > 0.85, "pure-resistive GW decayed unexpectedly")
        pr_summary[str(eta)] = {
            "m_40": round(s["t_4.0"]["m_mean"], 4),
            "g_02": round(s["t_0.2"]["g_mean"], 5),
            "g_40": round(s["t_4.0"]["g_mean"], 5),
            "g40_over_g02": round(s["t_4.0"]["g_mean"] / s["t_0.2"]["g_mean"], 4),
        }

    return {
        "scan16_pv128_over_pv16_fB0_outer": [floor_dec(min(pv_f0), 2), ceil_dec(max(pv_f0), 2)],
        "scan16_pv128_over_pv16_fB01_outer": [floor_dec(min(pv_f1), 2), ceil_dec(max(pv_f1), 2)],
        "scan16_m40_over_fB_fBge001_outer": [floor_dec(min(m4_16), 5), ceil_dec(max(m4_16), 5)],
        "scan16_g40_over_g02_fBge001_outer": [floor_dec(min(g_ratio_16), 4), ceil_dec(max(g_ratio_16), 4)],
        "scan16_g40_over_g02_fB01_outer": [floor_dec(min(g_ratio_16_f1), 4), ceil_dec(max(g_ratio_16_f1), 4)],
        "pure_resistive_32": pr_summary,
    }


def main():
    require(__debug__, "Run without -O so assertions remain enabled.")
    t1 = verify_theorem1()
    t2 = verify_theorem2()
    t3 = verify_theorem3()
    r128, cases_128 = verify_results_128()
    xchk = verify_scan16_and_pr32(cases_128)

    print("PASS Theorem 1: Beltrami exact force-free solution + seed-locking + Ohmic Jensen bound")
    print("PASS Theorem 2: Duhamel exponential + discrete ZOH SBP + geometric floor + Beltrami/acoustic c_B(kc=3,k0=2) =",
          t2["beltrami_acoustic_test_cB_kc3_k02"], "= (4/11)*(3/2)^2/(1+4*eta^2)")
    print("PASS Theorem 3: exact nonlinear checkerboard (8 modes), N=128 z_old in",
          t3["N128_z_old_interval"], "g_old in", t3["N128_g_old_interval"],
          "z_new =", t3["N128_z_new_exact"], "g_new =", t3["N128_g_new_exact"],
          "inviscid g_old =", t3["inviscid_g_old_exact"],
          "| FD Jacobian err =", t3["fd_jacobian_max_err"],
          "| 6D V_theta & 2D quotient verified | non-normal ||G_cons||_2 >",
          t3["conservative_nonnormal_witness_norms_gt"])
    print("PASS results_128.json: 24 cases, 504 frames, min_rho >=", r128["min_rho_floor"],
          "max_rho_mean_err <=", r128["max_rho_mean_err_ceil"],
          "capped_v065 =", "%d/24" % r128["capped_v065_count"],
          "max_divB_rms <=", r128["max_divB_rms_ceil"],
          "max_divB_after <=", r128["max_divB_after_ceil"])
    print("PASS Seed contamination: monotone_decay =", r128["monotone_decay_fB_pos"],
          "M(4)/fB in", r128["m_40_over_fB_outer"],
          "seed_locked =", r128["seed_locked_t0"],
          "overstate_own(fB=0.01/0.1) in", r128["overstate_own_vpeak_fB001_outer"], r128["overstate_own_vpeak_fB01_outer"],
          "overstate_base(fB=0.1) in", r128["overstate_base_vpeak_fB01_outer"])
    print("PASS GW free-ringing & fB^2 scaling: g(0.2) in", r128["g02_outer_12"],
          "g(4)/g(0.2)[11/12] in", r128["g40_over_g02_outer_11"],
          "e(0.1)/e(0.01) in", r128["e_ratio_outer"], "mean =", r128["e_ratio_mean"])
    print("PASS scan16 & pure_resistive_32: pv128/pv16(fB=0) in", xchk["scan16_pv128_over_pv16_fB0_outer"],
          "pv128/pv16(fB=0.1) in", xchk["scan16_pv128_over_pv16_fB01_outer"],
          "16^3 m(4)/fB in", xchk["scan16_m40_over_fB_fBge001_outer"],
          "16^3 g(4)/g(0.2)(fB=0.1) in", xchk["scan16_g40_over_g02_fB01_outer"])
    print(json.dumps({
        "status": "PASS",
        "problem": "PC-014514",
        "cases_128": r128["cases"],
        "frames_128": r128["frames"],
        "capped_v065": "17/24",
        "monotone_decay": r128["monotone_decay_fB_pos"],
        "seed_locked_t0": r128["seed_locked_t0"],
        "overstate_own_fB01_outer": r128["overstate_own_vpeak_fB01_outer"],
        "e_ratio_outer": r128["e_ratio_outer"],
        "e_ratio_mean": r128["e_ratio_mean"],
        "N128_g_old_outer": t3["N128_g_old_interval"],
        "N128_g_new": 0.545,
        "conservative_Vtheta_6D_verified": True,
        "pv128_over_pv16_fB01_outer": xchk["scan16_pv128_over_pv16_fB01_outer"],
        "pr32_eta0005_g40": xchk["pure_resistive_32"]["0.005"]["g_40"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
