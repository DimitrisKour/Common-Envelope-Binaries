"""Paired RKF/DP plots used for the thesis orbit diagnostics."""
import matplotlib.pyplot as plt

from .catalogue import CASES, load_star
from .constants import G
from .diagnostics import dEdt, eccentricity, energy, get_x_y_coordinates, velocity
from .plotting import (FigureSaver, angle_plots, plot_E_dot_num, plot_energy_loss,
                       plot_orbital_separation, plot_precessions, plot_two_bodies,
                       time_plots, time_velocity_plots)
from .tidal import F_tidal, dEdt_tidal, energy_tidal, k2, plot_F_tidal


def compare_solvers(records, fig_folder):
    """Compare two saved trajectories of the same case, one for each method."""
    if len(records) != 2 or {meta["solver"] for _, meta in records} != {"rkf", "dp"}:
        raise ValueError("Solver diagnostics require one RKF and one DP trajectory.")
    if any(records[0][1].get(key) != records[1][1].get(key) for key in ("case", "m1", "m2")):
        raise ValueError("Select the same physical case and masses for both solvers.")
    by_solver = {meta["solver"]: orbit for orbit, meta in records}
    dp, rkf = by_solver["dp"], by_solver["rkf"]
    meta = records[0][1]
    case = CASES[meta["case"]]
    _, m1, R1, _, _, m, *_ = load_star(case.model)
    m2 = meta["m2"]
    t_DP, r_DP, phi_DP, vr_DP, vphi_DP = dp
    t_RKF, r_RKF, phi_RKF, vr_RKF, vphi_RKF = rkf
    saver = FigureSaver()
    x_RKF, y_RKF, x_DP, y_DP, x1_RKF, x2_RKF, y1_RKF, y2_RKF, x1_DP, x2_DP, y1_DP, y2_DP = \
    get_x_y_coordinates(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                        r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                        m1=m1, m2=m2)

    v_RKF, v_DP = velocity(r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                           r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP)

    plot_orbital_separation(x_1=x_RKF, y_1=y_RKF,
                            x_2=x_DP, y_2=y_DP)
    saver.save_last_figure(fig_folder) 
    plt.close()

    plot_two_bodies(x1_1=x1_RKF, y1_1=y1_RKF, x2_1=x2_RKF, y2_1=y2_RKF,
                    x1_2=x1_DP, y1_2=y1_DP, x2_2=x2_DP, y2_2=y2_DP)
    saver.save_last_figure(fig_folder)
    plt.close()

    energy_options = {"G": G, "m1": m1, "m2": m2}
    energy_function = energy
    if case.tides:
        energy_function = energy_tidal
        energy_options["lambda1"] = 2 * k2(1.5)
    E_RKF, E_DP = energy_function(*rkf[1:], *dp[1:], **energy_options)

    t_e1, t_e2, t_phi_max_RKF, t_phi_min_RKF, t_phi_max_DP, t_phi_min_DP, phi_max_DP, phi_min_DP, phi_max_RKF, phi_min_RKF, e_DP, e_RKF, \
    trp_RKF, te_RKF, rp_RKF, e_dot_RKF, rp_dot_RKF, mean_e_RKF, mean_rp_RKF, trp_DP, te_DP, rp_DP, e_dot_DP, rp_dot_DP, mean_e_DP, mean_rp_DP = \
    eccentricity(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF,
                 t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP,
                 max_t1=t_RKF[-1], max_t2=t_DP[-1])

    plot_precessions(te_1=te_RKF, te_2=te_DP, trp_1=trp_RKF, trp_2=trp_DP,
                         e_dot_1=e_dot_RKF, e_dot_2=e_dot_DP, rp_dot_1=rp_dot_RKF, rp_dot_2=rp_dot_DP)
    saver.save_last_figure(fig_folder) 
    plt.close()

    time_plots(t_e1=t_e1, t_e2=t_e2,
               t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF,
               t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP,
               log=False)
    saver.save_last_figure(fig_folder)
    plt.close()

    time_velocity_plots(t_1=t_RKF, r_1=r_RKF, phi_1=phi_RKF, vr_1=vr_RKF, vphi_1=vphi_RKF, E_1=E_RKF, e_1=e_RKF, v_1=v_RKF,
                        t_2=t_DP, r_2=r_DP, phi_2=phi_DP, vr_2=vr_DP, vphi_2=vphi_DP, E_2=E_DP, e_2=e_DP, v_2=v_DP,
                        log=False)
    saver.save_last_figure(fig_folder)
    plt.close()

    angle_plots(t_phi_min_1=t_phi_min_RKF, t_phi_max_1=t_phi_max_RKF,
                t_phi_min_2=t_phi_min_DP, t_phi_max_2=t_phi_max_DP,
                phi_max_1=phi_max_RKF, phi_min_1=phi_min_RKF,
                phi_max_2=phi_max_DP, phi_min_2=phi_min_DP)
    saver.save_last_figure(fig_folder)
    plt.close()

    if case.tides:
        rates = dEdt_tidal(t_DP, r_DP, E_DP, t_RKF, r_RKF, E_RKF)
        plot_E_dot_num(r_DP, r_RKF, *rates, sensitivity=1e-1)
        saver.save_last_figure(fig_folder)
        plt.close()
        plot_F_tidal(*dp, *rkf, F_tidal=F_tidal, m=m, Mwd=m2, MMS=m1, RMS=R1, n=1.5, log=False)
    else:
        rates = dEdt(t_DP, r_DP, E_DP, t_RKF, r_RKF, E_RKF, m, m2, m1, R1)
        plot_energy_loss(r_DP, r_RKF, *rates)
    saver.save_last_figure(fig_folder)
    plt.close()
