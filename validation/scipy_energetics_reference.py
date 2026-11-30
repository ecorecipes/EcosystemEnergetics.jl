#!/usr/bin/env python3
"""Independent Python (numpy/scipy) cross-validation for EcosystemEnergetics.jl.

Verifies directly from published mathematical equations:
  1. Ecopath linear mass-balance solver (mixed missing B_i and missing EE_i) +
     independent scipy.optimize.linprog L1 mass rebalancing on an over-fished food web.
  2. Ulanowicz & Puccia (1990) Mixed Trophic Impact MTI = (I - Q)^(-1) - I on Cone Spring
     and the 6-group coastal marine food web.
  3. Ecosim exact zero-drift equilibrium and central finite-difference Jacobian at B*.
  4. Weitzman (1998) certainty-equivalent declining discount factors, forward rates,
     asymptotic convergence to min(r_k), and natural-capital NPV.
  5. Jager et al. (2011) GUTS-RED-SD and GUTS-RED-IT LC50(t) curves via scipy.optimize.brentq.

Writes provenance-stamped fixture test/fixtures/validation/python_energetics_reference.json.
"""

import json
import os
import platform
import numpy as np
import scipy
from scipy import optimize


def solve_ecopath_coastal():
    # Six-group coastal marine food web with mixed unknowns:
    # Solve for missing biomass of zooplankton (idx 1) and forage_fish (idx 2)
    # given their known EE values, while solving missing EE for phyto (0), demersal (3), apex (4).
    pb = np.array([90.0, 25.0, 2.4, 0.85, 0.35, 0.0])
    qb = np.array([0.0, 90.0, 10.0, 4.0, 2.0, 0.0])
    gs = np.array([0.0, 0.2, 0.2, 0.2, 0.2, 0.0])
    DC = np.array([
        [0.00, 0.00, 0.00, 0.00, 0.00, 0.00],
        [0.88, 0.00, 0.00, 0.00, 0.00, 0.12],
        [0.15, 0.77, 0.00, 0.00, 0.00, 0.08],
        [0.00, 0.22, 0.58, 0.00, 0.00, 0.20],
        [0.00, 0.00, 0.48, 0.52, 0.00, 0.00],
        [0.00, 0.00, 0.00, 0.00, 0.00, 0.00],
    ])
    landings = np.array([
        [0.00, 0.00],
        [0.00, 0.00],
        [2.40, 0.10],
        [0.05, 0.85],
        [0.02, 0.04],
        [0.00, 0.00],
    ])
    discards = np.array([
        [0.00, 0.00],
        [0.00, 0.00],
        [0.15, 0.05],
        [0.02, 0.08],
        [0.01, 0.01],
        [0.00, 0.00],
    ])
    Y = (landings + discards).sum(axis=1)

    # First compute exact baseline with all B known
    B_true = np.array([12.0, 5.0, 6.0, 3.5, 0.6, 40.0])
    P = B_true * pb
    Q = B_true * qb
    F = np.zeros((6, 6))
    for j in range(1, 5):
        F[:, j] = Q[j] * DC[j, :]
    EE_true = np.zeros(6)
    for i in range(5):
        EE_true[i] = (F[i, :5].sum() + Y[i]) / P[i]
    R = np.zeros(6)
    for i in range(1, 5):
        R[i] = Q[i] * (1.0 - gs[i]) - P[i]
    for i in range(5):
        F[i, 5] = P[i] * (1.0 - EE_true[i]) + gs[i] * Q[i] + discards[i].sum()
    det_in = F[:5, 5].sum()
    det_cons = F[5, :5].sum()
    EE_true[5] = det_cons / det_in

    # Verify mixed missing solve: B_1 (zoo) and B_2 (forage) unknown, given EE_1 & EE_2
    # 2x2 system: pb[i]*EE[i]*B[i] - sum_{j in {1,2}} qb[j]*DC[j,i]*B[j] = Y[i] + sum_{j not in {1,2}} B[j]*qb[j]*DC[j,i]
    unk = [1, 2]
    known = [0, 3, 4]
    A = np.zeros((2, 2))
    b = np.zeros(2)
    for r, i in enumerate(unk):
        b[r] = Y[i] + sum(B_true[j] * qb[j] * DC[j, i] for j in known)
        A[r, r] += pb[i] * EE_true[i]
        for c, j in enumerate(unk):
            A[r, c] -= qb[j] * DC[j, i]
    B_solved_sub = np.linalg.solve(A, b)

    # Unbalanced L1 LP rebalancing check: triple forage landings (Y_2_land = [7.2, 0.3], so EE_forage > 1)
    landings_over = landings.copy()
    landings_over[2, :] = [7.2, 0.3]
    Y_over = (landings_over + discards).sum(axis=1)
    # Variables: [P_0..P_4 (5), Q_1..Q_4 (4), dP_0..dP_4 (5), dQ_1..dQ_4 (4)] -> 18 vars
    P0 = B_true[:5] * pb[:5]
    Q0 = B_true[1:5] * qb[1:5]
    ee_max = 0.95
    r_min = 0.05
    c_obj = np.zeros(18)
    for k in range(5):
        c_obj[9 + k] = 1.0 / P0[k]
    for k in range(4):
        c_obj[14 + k] = 1.0 / Q0[k]

    bounds = []
    for k in range(5):
        bounds.append((0.25 * P0[k], 4.0 * P0[k]))
    for k in range(4):
        bounds.append((0.25 * Q0[k], 4.0 * Q0[k]))
    for k in range(9):
        bounds.append((0.0, None))

    A_ub = []
    b_ub = []
    # L1 epigraphs
    for k in range(5):
        row1 = np.zeros(18); row1[k] = 1.0; row1[9 + k] = -1.0
        A_ub.append(row1); b_ub.append(P0[k])
        row2 = np.zeros(18); row2[k] = -1.0; row2[9 + k] = -1.0
        A_ub.append(row2); b_ub.append(-P0[k])
    for k in range(4):
        row1 = np.zeros(18); row1[5 + k] = 1.0; row1[14 + k] = -1.0
        A_ub.append(row1); b_ub.append(Q0[k])
        row2 = np.zeros(18); row2[5 + k] = -1.0; row2[14 + k] = -1.0
        A_ub.append(row2); b_ub.append(-Q0[k])
    # Thermo: P_j <= (1 - gs_j - r_min) Q_j for j = 1..4
    for k in range(4):
        j = k + 1
        row = np.zeros(18)
        row[j] = 1.0
        row[5 + k] = -(1.0 - gs[j] - r_min)
        A_ub.append(row); b_ub.append(0.0)
    # Living mass balance: sum_{j=1..4} Q_j DC[j, i] - ee_max * P_i <= -Y_over[i]
    for i in range(5):
        row = np.zeros(18)
        row[i] = -ee_max
        for k in range(4):
            j = k + 1
            row[5 + k] += DC[j, i]
        A_ub.append(row); b_ub.append(-Y_over[i])
    # Detritus balance: sum_{j=1..4} Q_j DC[j, 5] <= ee_max * (sum_i (P_i - pred_i - Y_over[i]) + sum_j gs_j Q_j + sum discards)
    row_det = np.zeros(18)
    rhs_det = ee_max * (discards.sum() - Y_over[:5].sum())
    for i in range(5):
        row_det[i] -= ee_max
    for k in range(4):
        j = k + 1
        pred_from_j_on_living = DC[j, :5].sum()
        row_det[5 + k] += DC[j, 5] + ee_max * (pred_from_j_on_living - gs[j])
    A_ub.append(row_det); b_ub.append(rhs_det)

    lp_res = optimize.linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                              bounds=bounds, method="highs")
    assert lp_res.success, f"LP failed: {lp_res.message}"

    return {
        "biomass": B_true.tolist(),
        "ee": EE_true.tolist(),
        "ge": [0.0] + (P[1:5] / Q[1:5]).tolist() + [0.0],
        "respiration": R.tolist(),
        "other_mortality": (pb * (1.0 - EE_true)).tolist(),
        "mixed_solved_B_zoo_forage": B_solved_sub.tolist(),
        "rebalance_lp_objective": float(lp_res.fun),
        "rebalance_lp_P": lp_res.x[:5].tolist(),
        "rebalance_lp_Q": lp_res.x[5:9].tolist(),
    }, F, np.array([P[0], 0.0, 0.0, 0.0, 0.0, 0.0]), np.array([0.0, 0.0, 2.5, 0.9, 0.06, det_in - det_cons]), R, B_true, pb, qb, gs, DC, landings, discards, EE_true


def compute_mti(F, IN, EX, R, living, detritus_negative_feedback=True):
    n = F.shape[0]
    T_in = IN + F.sum(axis=0)
    T_net = EX + F.sum(axis=1)
    Q = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            g_ij = F[i, j] / T_in[j] if T_in[j] > 0 else 0.0
            if (not detritus_negative_feedback and not living[j]) or T_net[j] <= 0:
                f_ji = 0.0
            else:
                f_ji = F[j, i] / T_net[j]
            Q[i, j] = g_ij - f_ji
    MTI = np.linalg.inv(np.eye(n) - Q) - np.eye(n)
    return Q, MTI


def ecosim_rhs_py(B, B0, F0, pb, gs, GE, M0, F_fish, disc_rate, det_exp_rate, v=2.0, fe=(1.0, 1.0)):
    n = 6
    Q_tot = np.zeros(n)
    pred_loss = np.zeros(n)
    for j in range(1, 5):
        rj = B[j] / B0[j]
        q_sum = 0.0
        for i in range(n):
            q0 = F0[i, j]
            if q0 > 0:
                ri = B[i] / B0[i]
                qij = q0 * v * ri * rj / ((v - 1.0) + rj)
                q_sum += qij
                pred_loss[i] += qij
        Q_tot[j] = q_sum
    dB = np.zeros(n)
    r1 = B[0] / B0[0]
    dB[0] = 2.0 * pb[0] * B[0] / (1.0 + r1) - pred_loss[0] - M0[0] * B[0]
    for i in range(1, 5):
        Ft = fe[0] * F_fish[i, 0] + fe[1] * F_fish[i, 1]
        dB[i] = GE[i] * Q_tot[i] - pred_loss[i] - (M0[i] + Ft) * B[i]
    in_d = np.sum(M0[:5] * B[:5] + gs[:5] * Q_tot[:5]) + np.sum(
        (fe[0] * disc_rate[:, 0] + fe[1] * disc_rate[:, 1]) * B
    )
    out_d = pred_loss[5] + det_exp_rate * B[5]
    dB[5] = in_d - out_d
    return dB


def compute_weitzman():
    rates = np.array([0.01, 0.02, 0.04, 0.06])
    weights = np.array([0.25, 0.25, 0.25, 0.25])
    horizons = [0.0, 10.0, 25.0, 50.0, 100.0, 200.0, 500.0, 1000.0]
    factors = []
    fwd_rates = []
    avg_rates = []
    for t in horizons:
        rmin = rates.min()
        ek = weights * np.exp(-(rates - rmin) * t)
        denom = ek.sum()
        A = np.exp(-rmin * t) * denom
        r_ce = np.dot(ek, rates) / denom
        r_avg = np.dot(weights, rates) if t == 0.0 else rmin - np.log(denom) / t
        factors.append(float(A))
        fwd_rates.append(float(r_ce))
        avg_rates.append(float(r_avg))

    # Multi-service natural capital account on t = 0..100 (annual grid, trapezoidal)
    ts = np.arange(0.0, 101.0, 1.0)
    fisheries = 12.0 * np.ones_like(ts)
    blue_carbon = 4.0 + 0.12 * ts
    storm_prot = 8.0 * (1.0 - np.exp(-0.08 * ts))
    df_const = np.exp(-0.0325 * ts)
    df_weitz = np.array([np.sum(weights * np.exp(-rates * t)) for t in ts])
    npv_const = float(
        np.trapezoid(df_const * fisheries, ts)
        + np.trapezoid(df_const * blue_carbon, ts)
        + np.trapezoid(df_const * storm_prot, ts)
    )
    npv_weitz = float(
        np.trapezoid(df_weitz * fisheries, ts)
        + np.trapezoid(df_weitz * blue_carbon, ts)
        + np.trapezoid(df_weitz * storm_prot, ts)
    )
    return {
        "rates": rates.tolist(),
        "weights": weights.tolist(),
        "horizons": horizons,
        "factors": factors,
        "forward_rates": fwd_rates,
        "average_rates": avg_rates,
        "npv_constant_00325": npv_const,
        "npv_weitzman": npv_weitz,
    }


def compute_guts_lc50():
    kd, bw, zw = 0.5, 0.4, 1.0
    mw, beta = 2.0, 3.0
    times = [1.0, 2.0, 4.0, 7.0, 14.0, 30.0]
    lc50_sd = []
    lc50_it = []
    target = np.log(2.0)
    for t in times:
        frac = 1.0 - np.exp(-kd * t)
        lc50_it.append(float(mw / frac))
        c_low = zw / frac

        def f(C):
            if C <= c_low:
                return -target
            tz = -np.log(1.0 - zw / C) / kd
            htox = bw * ((C - zw) * (t - tz) + (C * np.exp(-kd * t) - (C - zw)) / kd)
            return htox - target

        c_hi = max(c_low + 1.0, 2.0 * (c_low + target / (bw * t)))
        while f(c_hi) < 0:
            c_hi *= 2.0
        lc50_sd.append(float(optimize.brentq(f, c_low, c_hi, xtol=1e-14, rtol=1e-14)))
    return {"times": times, "lc50_sd": lc50_sd, "lc50_it": lc50_it}


def main():
    eco_ref, cm_F, cm_IN, cm_EX, cm_R, cm_B, cm_pb, cm_qb, cm_gs, cm_DC, cm_land, cm_disc, cm_EE = solve_ecopath_coastal()

    # Cone Spring MTI
    cs_F = np.array([
        [0, 8881, 0, 0, 0],
        [0, 0, 5205, 2309, 0],
        [0, 1600, 0, 75, 0],
        [0, 200, 0, 0, 370],
        [0, 167, 0, 0, 0],
    ], dtype=float)
    cs_IN = np.array([11184, 635, 0, 0, 0], dtype=float)
    cs_EX = np.array([300, 860, 255, 0, 0], dtype=float)
    cs_R  = np.array([2003, 3109, 3275, 1814, 203], dtype=float)
    cs_liv = [True, False, True, True, True]
    _, mti_cs_true = compute_mti(cs_F, cs_IN, cs_EX, cs_R, cs_liv, True)
    _, mti_cs_false = compute_mti(cs_F, cs_IN, cs_EX, cs_R, cs_liv, False)

    cm_liv = [True, True, True, True, True, False]
    _, mti_cm_true = compute_mti(cm_F, cm_IN, cm_EX, cm_R, cm_liv, True)

    # Ecosim exact zero-drift & central finite-difference Jacobian at B*
    M0 = np.array([cm_pb[i] * (1.0 - cm_EE[i]) if i < 5 else 0.0 for i in range(6)])
    GE = np.array([0.0] + [(cm_B[i] * cm_pb[i]) / (cm_B[i] * cm_qb[i]) for i in range(1, 5)] + [0.0])
    F_fish = (cm_land + cm_disc) / cm_B[:, None]
    disc_rate = cm_disc / cm_B[:, None]
    det_exp_rate = cm_EX[5] / cm_B[5]

    drift_v2 = ecosim_rhs_py(cm_B, cm_B, cm_F, cm_pb, cm_gs, GE, M0, F_fish, disc_rate, det_exp_rate, v=2.0)
    eps = 1e-6
    J_v2 = np.zeros((6, 6))
    for k in range(6):
        e = np.zeros(6); e[k] = eps
        fp = ecosim_rhs_py(cm_B + e, cm_B, cm_F, cm_pb, cm_gs, GE, M0, F_fish, disc_rate, det_exp_rate, v=2.0)
        fm = ecosim_rhs_py(cm_B - e, cm_B, cm_F, cm_pb, cm_gs, GE, M0, F_fish, disc_rate, det_exp_rate, v=2.0)
        J_v2[:, k] = (fp - fm) / (2.0 * eps)
    eigs_v2 = np.linalg.eigvals(J_v2)
    spectral_abscissa_v2 = float(np.max(np.real(eigs_v2)))

    out = {
        "provenance": {
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "script": "validation/scipy_energetics_reference.py",
        },
        "ecopath_coastal": eco_ref,
        "mti": {
            "cone_spring_det_feedback_true": mti_cs_true.tolist(),
            "cone_spring_det_feedback_false": mti_cs_false.tolist(),
            "coastal_marine_det_feedback_true": mti_cm_true.tolist(),
        },
        "ecosim_equilibrium": {
            "baseline_drift_inf": float(np.max(np.abs(drift_v2))),
            "jacobian_v2": J_v2.tolist(),
            "spectral_abscissa_v2": spectral_abscissa_v2,
        },
        "weitzman": compute_weitzman(),
        "guts_lc50": compute_guts_lc50(),
    }

    os.makedirs("test/fixtures/validation", exist_ok=True)
    with open("test/fixtures/validation/python_energetics_reference.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print("Wrote test/fixtures/validation/python_energetics_reference.json successfully.")


if __name__ == "__main__":
    main()
