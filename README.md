# Methanol Synthesis Reactor — Bussche–Froment LHHW Kinetics

A 1D isothermal packed-bed plug-flow reactor model for CO₂ hydrogenation to
methanol over Cu/ZnO/Al₂O₃, using the Vanden Bussche & Froment (1996)
Langmuir–Hinshelwood–Hougen–Watson (LHHW) rate expressions. The model
includes the main methanol synthesis reaction, the reverse water–gas shift,
fugacity-corrected equilibrium constants at 70 bar, and a first-order
catalyst deactivation term.

## Inputs / outputs

| | |
|---|---|
| **In** | Feed flowrates of CO₂, H₂, CH₃OH, H₂O, CO `[kmol/h]`; reactor temperature `[°C]`; pressure `[bar]`; total catalyst weight `[kg]`; catalyst age `[days]`. All editable as constants at the top of the script. |
| **Out (console)** | B&F kinetic and adsorption constants at the chosen temperature; species outlet flowrates; CO₂ single-pass conversion; net MeOH production; a kinetic-vs-RGibbs equilibrium comparison table; a catalyst-aging sweep (0–500 days); an analytical and a numerical estimate of the 90 %-of-fresh-production replacement time. |
| **Out (figures)** | `figures/fig_reactor_flowrate_profiles.pdf` — species flowrates along the bed; `figures/fig_CO2_conversion_vs_age.pdf`; `figures/fig_MeOH_production_vs_age.pdf` (with 90 % threshold line); `figures/fig_catalyst_activity.pdf`. |

Two reactions are tracked (both reversible):

```
CO₂ + 3 H₂  ⇌  CH₃OH + H₂O      (methanol synthesis)
CO₂ +   H₂  ⇌  CO    + H₂O      (rWGS)
```

## What the model does

- Solves the steady-state ODE system `dF_i/dW = ν · r(F, T, P, a)` along the
  catalyst weight `W` using `scipy.integrate.solve_ivp` (LSODA).
- Uses the Vanden Bussche & Froment (1996) Table 1 kinetic and adsorption
  parameters, with effectiveness factors `η_MeOH = 0.55`, `η_rWGS = 0.70`
  derived from a Thiele-modulus estimate for 5 mm spherical pellets.
- Applies fugacity-corrected equilibrium constants at 70 bar (Kφ factors
  derived from an Aspen RGibbs equilibrium outlet using the SRK equation of
  state), so the equilibrium driving force is consistent with industrial
  operating pressure rather than ideal-gas Kp.
- Includes a first-order catalyst deactivation model `a(t) = exp(-k_d · t)`
  with `k_d = 0.0012 day⁻¹`.

## Calibration — be aware

The methanol synthesis pre-exponential `A_k5a` is multiplied by a calibration
factor `CALIB_MEOH = 10000` to bring per-pass CO₂ conversion into a range
consistent with industrial methanol-synthesis practice. The script comment
references the screening-model precedent in Mignard & Pritchard (2008) and
Manenti et al. (2011). **This is not the raw B&F parameter set — it is a
calibrated screening model.** If you want to use raw B&F kinetics, set
`CALIB_MEOH = 1.0` (conversion will drop significantly).

## How to run

```bash
pip install -r requirements.txt
python methanol_reactor_kinetic_model.py
```

On Windows, set `PYTHONIOENCODING=utf-8` first (PowerShell:
`$env:PYTHONIOENCODING="utf-8"`; cmd: `set PYTHONIOENCODING=utf-8`) — the
script prints Greek letters and Unicode subscripts which the default
`cp1252` console encoding cannot handle.

## Demo case (what ships with this repo)

The bundled feed is a methanol synthesis loop with substantial recycle:

| Species | Inlet flow `[kmol/h]` |
|---|---|
| CO₂   | 3,598 |
| H₂    | 7,945 |
| CH₃OH |   664 |
| H₂O   |   570 |
| CO    |   751 |

at 230 °C, 70 bar, with 60,690 kg of catalyst (51 m³ bed at 1,190 kg/m³ bulk
density). The inline `RGIBBS_OUTLET` array gives an Aspen RGibbs reference
outlet at the same conditions. Running the script produces:

| | Kinetic (B&F calibrated) | RGibbs equilibrium |
|---|---|---|
| CO₂ single-pass conversion | 48.99 % | 62.90 % |
| Net MeOH production | 545 kmol/h | 830 kmol/h |
| Approach to MeOH equilibrium | 65.7 % | — |

The kinetic model intentionally falls below equilibrium — that is the point
of using a kinetic model rather than an RGibbs block. The catalyst-aging
sweep then gives a 90 %-production-threshold replacement window of ≈88 days
analytically (assuming MeOH ∝ activity) and ≈234 days numerically (the
numerical sweep is more accurate because at lower activity the bed exits
further from equilibrium and the production–activity relationship is no
longer linear).

To run with a different feed or operating condition, edit the constants at
the top of the script (lines 36–58).

## Limitations / scope

- **Isothermal, 1D PFR** — no axial temperature profile, no radial gradients,
  no pellet-internal resolution beyond the lumped effectiveness factors.
- **No pressure drop** — assumed constant across the bed.
- **Screening-grade kinetics** — the 10⁴× calibration on the methanol
  pre-exponential trades parameter purity for industrial conversion levels
  (see "Calibration" above).
- **No heat balance** — reactor heat removal is modelled externally; this
  script only sizes/diagnoses the kinetic bed.
- Suited for design-stage screening, catalyst-age studies, and quick
  sensitivity work. Not suited for control-grade reactor modelling.

## Attribution

- **Kinetics:** Vanden Bussche, K. M. & Froment, G. F. (1996).
  *A Steady-State Kinetic Model for Methanol Synthesis and the Water Gas Shift Reaction
  on a Commercial Cu/ZnO/Al₂O₃ Catalyst.* Journal of Catalysis 161, 1–10.
- **Calibration precedent:** Mignard, D. & Pritchard, C. (2008); Manenti, F.
  et al. (2011) — both cited inline in the source.
- **Equilibrium reference:** Aspen Plus V14 RGibbs block, SRK equation of
  state, 70 bar / 503 K.

## License

MIT — see [LICENSE](LICENSE).
