#!/usr/bin/env python3
"""
Bussche & Froment (1996) LHHW Kinetic Model for Methanol Synthesis
in a 1D Isothermal Packed-Bed Reactor

This script implements a 1D isothermal packed-bed plug-flow reactor model
for methanol synthesis over a Cu/ZnO/Al2O3 catalyst, using the
Langmuir-Hinshelwood-Hougen-Watson (LHHW).

Reactions modelled (both reversible)
  (1) CO2 + 3 H2  ⇌  CH3OH + H2O          (methanol synthesis)
  (2) C02 + H2    ⇌  CO    + H2O           (reverse water-gas shift)

Species tracked : CO2, H2, CH3OH, H3O, CO
State variables : molar flowrates  F_i  [kmol/h]
Spatial coordinates  : catalyst weight   W    [kg_cat]

To obtain physically realistic conversion
levels consistent with industrial practice, the methanol synthesis
pre-exponential (A_k5a) is scaled by a calibration factor.  This was practiced
for process-design screening models (see Mignard &
Pritchard, 2008; Manenti et al., 2011).

"""

# Imports
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')          
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

#PHYSICAL CONSTANTS

R_J = 8.314                    # Gas constant  [J / (mol · K)]

#OPERATING CONDITIONS 

T_C   = 230.0                  # Reactor temperature  [°C]
T_K   = T_C + 273.15           # Reactor temperature  [K]  → 503.15 K
P_bar = 70.0                   # Total pressure       [bar]

#FEED COMPOSITION
# Order of CO₂, H₂, CH₃OH, H₂O, CO
SPECIES = ['CO₂', 'H₂', 'CH₃OH', 'H₂O', 'CO']

F0_CO2   = 3598.0              # [kmol/h]  
F0_H2    = 7945.0              # [kmol/h]  
F0_CH3OH =  664.0              # [kmol/h]  
F0_H2O   =  570.0              # [kmol/h]  
F0_CO    =  751.0              # [kmol/h]  
F0 = np.array([F0_CO2, F0_H2, F0_CH3OH, F0_H2O, F0_CO])

# Catalyst and reactor sizing
rho_cat = 1190.0               # Bulk catalyst density   [kg/m³]
V_cat   = 51.0                 # Catalyst bed volume     [m³]
W_total = V_cat * rho_cat      # Total catalyst weight   [kg]  → 60,690 kg

# Stoichiometric matrix

nu = np.array([
    [-1, -1],   # CO₂
    [-3, -1],   # H₂
    [+1,  0],   # CH₃OH
    [+1, +1],   # H₂O
    [ 0, +1],   # CO
], dtype=float)

# BUSSCHE & FROMENT (1996) KINETIC PARAMETERS
# Source: Table 1 of Vanden Bussche & Froment (1996), J. Catal. 161, 1-10.
#
# Rate constants  (Arrhenius form):  k = A · exp(-Ea / (R·T))
# Adsorption constants (van't Hoff): K = A · exp(±B / (R·T))
#
# All partial pressures in [bar].  Rates in [mol / (kgcat · s)].


A_k5a  = 1.07                 # [mol / (kgcat · s · bar²)]
Ea_k5a = 36696.0              # [J/mol]


CALIB_MEOH = 10000.0           # dimensionless multiplier on A_k5a

# Rate constant: reverse water-gas shift
A_k1rwgs  = 1.22e10           # [mol / (kgcat · s · bar)]
Ea_k1rwgs = 94765.0           # [J/mol]

# Adsorption constant: CO₂
#    K_CO₂ = A · exp(+B / (R·T))   [1/bar]
A_KCO2 = 7.05e-7              # [1/bar]
B_KCO2 = 61700.0              # [J/mol]

# Adsorption constant: H₂O/H₂ ratio
#    K_H₂O/H₂ = A · exp(-B / (R·T))   [dimensionless]
#    This constant DECREASES with increasing temperature.
A_KH2O_H2 = 3453.38           # [dimensionless]
B_KH2O_H2 = 17197.0           # [J/mol]

# EQUILIBRIUM CONSTANTS  corrected for 70 bar


# Ideal-gas correlations
#   log₁₀(Keq1) = 3066/T - 10.592   to  Keq1 = 3.17e-5 at 503 K
#   log₁₀(Keq2) = -2073/T + 2.029   to  Keq2 = 8.1e-3  at 503 K
#
# Effective (fugacity corrected) values at 70 bar, derived from the
# Aspen RGibbs equilibrium outlet (SRK equation of state):
#   Keq1_eff = 4.34e-4 bar⁻²   (13.7× the ideal-gas value)
#   Keq2_eff = 0.492            (60.6× the ideal-gas value)
#
# The large fugacity corrections are driven primarily by:
#    φ_CH₃OH ≈ 0.4-0.5 at 70 bar / 230°C 
#    φ_H₂O   ≈ 0.3-0.4 at 70 bar / 230°C
#    φ_H₂    ≈ 1.05    
#    φ_CO₂   ≈ 0.8      
#
# The correlations below apply pressure-dependent correction factors
# (Kφ) to the ideal-gas Keq. 

# Fugacity correction factors at 70 bar, 503 K 
KPhi_MEOH = 13.7               # Kφ for CO₂ + 3H₂ ⇌ CH₃OH + H₂O
KPhi_RWGS = 60.6               # Kφ for CO₂ + H₂  ⇌ CO + H₂O


def K_eq_MeOH(T):
    """
    Effective equilibrium constant for CO₂ + 3H₂ ⇌ CH₃OH + H₂O
    at 70 bar, corrected for non-ideal gas behaviour.

    Keq_eff = Kp_ideal times Kφ

    At 503.15 K:  Keq_eff ≈ 4.3 times 10⁻⁴ bar⁻²
    """
    Kp_ideal = 10.0 ** (3066.0 / T - 10.592)
    return Kp_ideal * KPhi_MEOH


def K_eq_RWGS(T):
    """
    Effective equilibrium constant for CO₂ + H₂ ⇌ CO + H₂O
    at 70 bar, corrected for non-ideal gas behaviour.

    At 503.15 K:  Keq_eff ≈ 0.49
    """
    Kp_ideal = 10.0 ** (-2073.0 / T + 2.029)
    return Kp_ideal * KPhi_RWGS


#EFFECTIVENESS FACTORS
# For a spherical catalyst pellet (dp = 5 mm), the effectiveness factor
# η = (1/Φ) · [1/tanh(3Φ) - 1/(3Φ)] where Φ is the Thiele modulus.


ETA_MEOH = 0.55
ETA_RWGS = 0.70

#CATALYST DEACTIVATION
k_d = 0.0012                  # Deactivation rate constant  [day⁻¹]


def deactivation_activity(t_days):
    """Catalyst activity at age t (days): a = exp(-kd · t)."""
    return np.exp(-k_d * t_days)


#BUSSCHE & FROMENT RATE EXPRESSIONS

def bf_rate_constants(T):
    """
    Computing all B&F kinetic and adsorption constants at temperature T [K].
    The methanol synthesis rate constant includes the calibration factor.
    """
    k5a     = CALIB_MEOH * A_k5a * np.exp(-Ea_k5a / (R_J * T))
    k1rwgs  = A_k1rwgs * np.exp(-Ea_k1rwgs / (R_J * T))
    KCO2    = A_KCO2 * np.exp(B_KCO2 / (R_J * T))
    KH2O_H2 = A_KH2O_H2 * np.exp(-B_KH2O_H2 / (R_J * T))
    return k5a, k1rwgs, KCO2, KH2O_H2


def reaction_rates(F, T, P, activity):
    
    eps = 1.0e-12

    F_total = max(np.sum(F), eps)
    y = np.maximum(F, 0.0) / F_total

    # Partial pressures [bar]
    pCO2   = max(y[0] * P, eps)
    pH2    = max(y[1] * P, eps)
    pCH3OH = max(y[2] * P, eps)
    pH2O   = max(y[3] * P, eps)
    pCO    = max(y[4] * P, eps)

    # Kinetic and adsorption constants
    k5a, k1rwgs, KCO2, KH2O_H2 = bf_rate_constants(T)

    # Equilibrium constants
    Keq1 = K_eq_MeOH(T)
    Keq2 = K_eq_RWGS(T)

    # Shared LHHW adsorption denominator
    denom = 1.0 + KCO2 * pCO2 + KH2O_H2 * (pH2O / pH2)

    # Methanol synthesis
    approach_1 = (pH2O * pCH3OH) / (pH2**3 * pCO2 * Keq1)
    driving_1  = pCO2 * pH2 * (1.0 - approach_1)
    r_MeOH_SI  = k5a * KCO2 * driving_1 / (denom ** 3)

    # Reverse water-gas shift
    driving_2  = pCO2 * pH2 - pH2O * pCO / Keq2
    r_RWGS_SI  = k1rwgs * KCO2 * driving_2 / denom

    # Unit conversion & effectiveness factors
    conv = 3600.0 / 1000.0     # mol/(kgcat·s) → kmol/(kgcat·h)

    r1 = activity * ETA_MEOH * r_MeOH_SI * conv
    r2 = activity * ETA_RWGS * r_RWGS_SI * conv

    return np.array([r1, r2])


#ODE SYSTEM

def ode_rhs(W, F, T, P, activity):
    """dF_i/dW = Σ_j  ν_ij · r_j   [kmol/(h·kgcat)]"""
    r = reaction_rates(F, T, P, activity)
    return nu @ r


#SIMULATION FUNCTIONS

def simulate_reactor(F_inlet, T, P, W_total, activity=1.0, n_points=500):
    """Full integration returning profiles along catalyst bed."""
    W_eval = np.linspace(0.0, W_total, n_points)
    rhs_fn = lambda W, F: ode_rhs(W, F, T, P, activity)

    sol = solve_ivp(
        fun=rhs_fn,
        t_span=(0.0, W_total),
        y0=F_inlet,
        method='LSODA',
        t_eval=W_eval,
        rtol=1e-6,
        atol=1e-8,
    )
    if not sol.success:
        raise RuntimeError(f"ODE solver failed: {sol.message}")
    return sol.t, sol.y


def simulate_outlet(F_inlet, T, P, W_total, activity=1.0):
    """Fast integration returning only outlet composition (no profiles)."""
    rhs_fn = lambda W, F: ode_rhs(W, F, T, P, activity)

    sol = solve_ivp(
        fun=rhs_fn,
        t_span=(0.0, W_total),
        y0=F_inlet,
        method='LSODA',
        rtol=1e-5,
        atol=1e-7,
        dense_output=False,
    )
    if not sol.success:
        raise RuntimeError(f"ODE solver failed: {sol.message}")
    return sol.y[:, -1]


#POST-PROCESSING

def outlet_results(F_inlet, F_outlet):
    """Compute key performance metrics from inlet/outlet flows."""
    F_total_out = np.sum(F_outlet)
    y_out       = F_outlet / F_total_out
    X_CO2       = (F_inlet[0] - F_outlet[0]) / max(F_inlet[0], 1e-30)
    MeOH_prod   = F_outlet[2] - F_inlet[2]
    return {
        'F_out': F_outlet, 'F_total_out': F_total_out,
        'y_out': y_out, 'X_CO2': X_CO2, 'MeOH_prod': MeOH_prod,
    }


#RGibbs EQUILIBRIUM DATA  (from Aspen Plus)

RGIBBS_OUTLET = np.array([1335.0, 5225.0, 1494.0, 1955.0, 1754.0])  # scaled 901→899


#mAIN EXECUTION

def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.join(script_dir, 'figures')
    os.makedirs(fig_dir, exist_ok=True)

    
    print("  BUSSCHE & FROMENT (1996) LHHW KINETIC MODEL")
    print("  Methanol Synthesis Packed-Bed Reactor")
   
    print()

    # Operating conditions
    print("Operating conditions")
    print(f"  Temperature          : {T_C:.0f} °C  ({T_K:.2f} K)")
    print(f"  Pressure             : {P_bar:.0f} bar")
    print(f"  Catalyst weight      : {W_total:,.0f} kg  "
          f"({V_cat:.0f} m³ × {rho_cat:.0f} kg/m³)")
    print(f"  Effectiveness η_MeOH : {ETA_MEOH:.2f}")
    print(f"  Effectiveness η_RWGS : {ETA_RWGS:.2f}")
    print(f"  Calibration factor   : {CALIB_MEOH:.0f}×  (on A_k5a)")
    print()

    print("Inlet flowrates [kmol/h]")
    for i, name in enumerate(SPECIES):
        print(f"  {name:6s} : {F0[i]:10.1f}")
    print(f"  {'Total':6s} : {np.sum(F0):10.1f}")
    print()

    # Kinetic constants at design T
    k5a, k1rwgs, KCO2, KH2O_H2 = bf_rate_constants(T_K)
    Keq1 = K_eq_MeOH(T_K)
    Keq2 = K_eq_RWGS(T_K)

    print(f"B&F parameters at {T_C:.0f} °C")
    print(f"  k5a (calibrated) = {k5a:.4e}  mol/(kgcat·s·bar²)")
    print(f"  k1_rwgs          = {k1rwgs:.4e}  mol/(kgcat·s·bar)")
    print(f"  KCO₂             = {KCO2:.4e}  1/bar")
    print(f"  KH₂O/H₂          = {KH2O_H2:.4e}")
    print(f"  Keq1 (MeOH)      = {Keq1:.4e}  bar⁻²")
    print(f"  Keq2 (RWGS)      = {Keq2:.4e}")
    print()

    #FRESH-CATALYST SIMULATION
    
    print("FRESH-CATALYST BASE CASE  (activity = 1.0)")
    

    W_arr, F_arr = simulate_reactor(F0, T_K, P_bar, W_total, activity=1.0)
    F_outlet_fresh = F_arr[:, -1]
    res_fresh = outlet_results(F0, F_outlet_fresh)

    print()
    print("Outlet molar flowrates [kmol/h]:")
    for i, name in enumerate(SPECIES):
        print(f"  {name:6s} : {res_fresh['F_out'][i]:10.1f}")
    print(f"  {'Total':6s} : {res_fresh['F_total_out']:10.1f}")
    print()
    print(f"CO₂ single-pass conversion : {res_fresh['X_CO2']*100:.2f} %")
    print(f"Methanol production        : {res_fresh['MeOH_prod']:.1f} kmol/h")
    print()

    #VALIDATION KINETIC vs RGibbs EQUILIBRIUM
    
    print("VALIDATION: KINETIC MODEL vs ASPEN RGibbs EQUILIBRIUM")
    
    print()

    header = (f"{'Species':>8s}  {'Inlet':>10s}  {'Kinetic':>10s}  "
              f"{'RGibbs':>10s}  {'Approach':>10s}")
    print(header)
    

    for i, name in enumerate(SPECIES):
        kin_val = res_fresh['F_out'][i]
        rgb_val = RGIBBS_OUTLET[i]
        # Approach = (kinetic change) / (equilibrium change)
        delta_kin = kin_val - F0[i]
        delta_rgb = rgb_val - F0[i]
        if abs(delta_rgb) > 1.0:
            approach = delta_kin / delta_rgb * 100
            approach_str = f"{approach:8.1f} %"
        else:
            approach_str = "       –"
        print(f"{name:>8s}  {F0[i]:10.1f}  {kin_val:10.1f}  "
              f"{rgb_val:10.1f}  {approach_str:>10s}")

    X_CO2_kin = res_fresh['X_CO2']
    X_CO2_rgb = (F0[0] - RGIBBS_OUTLET[0]) / F0[0]
    MeOH_kin  = res_fresh['MeOH_prod']
    MeOH_rgb  = RGIBBS_OUTLET[2] - F0[2]

    print()
    print(f"CO₂ conversion:  kinetic = {X_CO2_kin*100:.2f} %,  "
          f"RGibbs = {X_CO2_rgb*100:.2f} %")
    print(f"MeOH production: kinetic = {MeOH_kin:.1f} kmol/h,  "
          f"RGibbs = {MeOH_rgb:.1f} kmol/h")
    if MeOH_rgb > 0:
        print(f"Approach to equilibrium (MeOH): {MeOH_kin/MeOH_rgb*100:.1f} %")
    print()

    #CATALYST DEACTIVATION STUDY
    
    print("  C.  CATALYST DEACTIVATION STUDY")
    
    print()

    ages_days  = [0, 50, 100, 150, 200, 250, 300, 400, 500]
    meoh_prods = []
    co2_convs  = []
    activities_list = []

    header2 = (f"{'Age [d]':>8s}  {'Activity':>8s}  "
               f"{'MeOH [kmol/h]':>14s}  {'X_CO₂ [%]':>10s}")
    print(header2)

    for age in ages_days:
        a = deactivation_activity(age)
        F_out_a = simulate_outlet(F0, T_K, P_bar, W_total, activity=a)
        res_a = outlet_results(F0, F_out_a)

        meoh_prods.append(res_a['MeOH_prod'])
        co2_convs.append(res_a['X_CO2'])
        activities_list.append(a)

        print(f"{age:8d}  {a:8.4f}  {res_a['MeOH_prod']:14.1f}  "
              f"{res_a['X_CO2']*100:10.2f}")

    print()

    # CATALYST REPLACEMENT CRITERION  (90% threshold)
    
    print("CATALYST REPLACEMENT CRITERION  (90% threshold)")
   
    print()

    fresh_meoh = meoh_prods[0]
    threshold  = 0.90 * fresh_meoh

    print(f"Fresh-catalyst MeOH production : {fresh_meoh:.1f} kmol/h")
    print(f"90% threshold                  : {threshold:.1f} kmol/h")
    print()

    t_replace_analytical = -np.log(0.90) / k_d
    print(f"Analytical estimate  (MeOH ∝ a):  "
          f"t_replace ≈ {t_replace_analytical:.0f} days")

    # Numerical sweep (coarse, then interpolate)
    fine_ages = np.linspace(0, 800, 81)
    fine_meoh = []
    for age in fine_ages:
        a = deactivation_activity(age)
        F_out_fa = simulate_outlet(F0, T_K, P_bar, W_total, activity=a)
        fine_meoh.append(F_out_fa[2] - F0[2])
    fine_meoh = np.array(fine_meoh)

    below = np.where(fine_meoh < threshold)[0]
    if len(below) > 0:
        idx = below[0]
        if idx > 0:
            t_replace_num = np.interp(
                threshold,
                [fine_meoh[idx], fine_meoh[idx-1]],
                [fine_ages[idx], fine_ages[idx-1]])
        else:
            t_replace_num = fine_ages[0]
        print(f"Numerical estimate  (age sweep):   "
              f"t_replace ≈ {t_replace_num:.0f} days")
    else:
        t_replace_num = None
        print("  Production did not fall below 90% within sweep range.")
    print()

    #PLOTS  (saved as PDF to figures/ directory)
    
    print("GENERATING PLOTS")
    
    print()

    plt.rcParams.update({
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'legend.fontsize': 10,
        'figure.dpi': 150,
    })

    # Plot 1: Species flowrate profiles (fresh catalyst)
    fig1, ax1 = plt.subplots(figsize=(9, 5.5))
    colors = ['#d62728', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd']
    for i, (name, c) in enumerate(zip(SPECIES, colors)):
        ax1.plot(W_arr / 1000.0, F_arr[i, :], label=name, color=c,
                 linewidth=1.8)
    ax1.set_xlabel('Catalyst weight  [×10³ kg]')
    ax1.set_ylabel('Molar flowrate  [kmol/h]')
    ax1.set_title('Species Flowrate Profiles Along the Reactor'
                   '  (Fresh Catalyst, B&F LHHW)')
    ax1.legend(loc='center right')
    ax1.set_xlim(0, W_total / 1000.0)
    fig1.tight_layout()
    path1 = os.path.join(fig_dir, 'fig_reactor_flowrate_profiles.pdf')
    fig1.savefig(path1)
    print(f"  Saved: {path1}")

    # Plot 2: CO₂ conversion vs catalyst age
    fig2, ax2 = plt.subplots(figsize=(7, 4.5))
    ax2.plot(ages_days, [x * 100 for x in co2_convs], 'o-',
             color='#d62728', linewidth=1.5, markersize=6)
    ax2.set_xlabel('Catalyst age  [days]')
    ax2.set_ylabel('CO₂ single-pass conversion  [%]')
    ax2.set_title('CO₂ Conversion vs Catalyst Age')
    fig2.tight_layout()
    path2 = os.path.join(fig_dir, 'fig_CO2_conversion_vs_age.pdf')
    fig2.savefig(path2)
    print(f"  Saved: {path2}")

    # Plot 3: Methanol production vs catalyst age
    fig3, ax3 = plt.subplots(figsize=(7, 4.5))
    ax3.plot(ages_days, meoh_prods, 's-', color='#2ca02c',
             linewidth=1.5, markersize=6, label='Kinetic model')
    ax3.axhline(threshold, color='gray', linestyle='--', linewidth=1.0,
                label=f'90% threshold ({threshold:.0f} kmol/h)')
    ax3.set_xlabel('Catalyst age  [days]')
    ax3.set_ylabel('Net methanol production  [kmol/h]')
    ax3.set_title('Methanol Production vs Catalyst Age')
    ax3.legend()
    fig3.tight_layout()
    path3 = os.path.join(fig_dir, 'fig_MeOH_production_vs_age.pdf')
    fig3.savefig(path3)
    print(f"  Saved: {path3}")

    # Plot 4: Catalyst activity vs time on stream
    fig4, ax4 = plt.subplots(figsize=(7, 4.5))
    t_plot = np.linspace(0, 800, 400)
    a_plot = np.exp(-k_d * t_plot)
    ax4.plot(t_plot, a_plot, color='#1f77b4', linewidth=1.8)
    ax4.axhline(0.90, color='gray', linestyle='--', linewidth=1.0,
                label='a = 0.90')
    if t_replace_num is not None:
        ax4.axvline(t_replace_num, color='gray', linestyle=':',
                    linewidth=1.0, alpha=0.6)
    ax4.set_xlabel('Catalyst age  [days]')
    ax4.set_ylabel('Catalyst activity  a(t)')
    ax4.set_title('Catalyst Deactivation  a(t) = exp(−k_d · t)')
    ax4.legend()
    ax4.set_ylim(0, 1.05)
    fig4.tight_layout()
    path4 = os.path.join(fig_dir, 'fig_catalyst_activity.pdf')
    fig4.savefig(path4)
    print(f"  Saved: {path4}")

    plt.close('all')
    print()
   
    print("  MODEL RUN COMPLETE")
   


if __name__ == '__main__':
    main()
