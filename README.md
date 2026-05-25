# Methanol Synthesis Reactor — Bussche–Froment LHHW Kinetics

A 1D isothermal packed-bed plug-flow reactor model for CO₂ hydrogenation
to methanol over a Cu/ZnO/Al₂O₃ catalyst, using the Vanden Bussche & Froment
(1996) Langmuir–Hinshelwood–Hougen–Watson (LHHW) rate expressions.

The model tracks five species (CO₂, H₂, CH₃OH, H₂O, CO) along the catalyst
bed, with both the main methanol synthesis reaction and the reverse
water–gas shift (rWGS):

```
CO₂ + 3 H₂  ⇌  CH₃OH + H₂O      (methanol synthesis)
CO₂ +   H₂  ⇌  CO    + H₂O      (rWGS)
```

It was developed as the kinetic basis for the reactor block of an industrial
CO₂-to-methanol process (≈213,000 t/yr MeOH from captured cement-plant flue
gas) submitted to the EURECHA 2026 Process Design Contest.

## What the model does

- Solves the steady-state ODE system `dF_i/dW = ν · r(F, T, P, a)` along the
  catalyst weight `W` using `scipy.integrate.solve_ivp` (LSODA).
- Uses the Vanden Bussche & Froment (1996) Table 1 kinetic and adsorption
  parameters, with effectiveness factors `η_MeOH = 0.55`, `η_rWGS = 0.70`
  derived from a Thiele-modulus estimate for 5 mm spherical pellets.
- Applies fugacity-corrected equilibrium constants at 70 bar (Kφ factors
  derived from the Aspen RGibbs equilibrium outlet using the SRK equation of
  state), so the equilibrium driving force is consistent with industrial
  operating pressure rather than ideal-gas Kp.
- Includes a first-order catalyst deactivation model `a(t) = exp(-k_d · t)`
  with `k_d = 0.0012 day⁻¹`, used to estimate catalyst replacement at the 90 %
  production threshold (~88 days for the design feed, per the inline sweep).

## Calibration — be aware

The methanol synthesis pre-exponential `A_k5a` is multiplied by a calibration
factor `CALIB_MEOH = 10000` to bring per-pass CO₂ conversion into a range
consistent with industrial methanol-synthesis practice. The script comment
explicitly notes this and references the screening-model precedent in
Mignard & Pritchard (2008) and Manenti et al. (2011). **This is not the raw
B&F parameter set — it is a calibrated screening model.**

For the design feed at 230 °C / 70 bar with 60,690 kg of catalyst, the
calibrated model gives ≈49 % per-pass CO₂ conversion (≈545 kmol/h MeOH net),
which is roughly 66 % of the Aspen RGibbs equilibrium limit at the same
conditions (62.9 % conversion, 830 kmol/h MeOH). The kinetic model is
intentionally below equilibrium — that is the point of using a kinetic
model rather than an RGibbs block. Both numbers are printed by the script's
"VALIDATION: KINETIC MODEL vs ASPEN RGibbs EQUILIBRIUM" table.

## How to run

```bash
pip install -r requirements.txt
python methanol_reactor_kinetic_model.py
```

On Windows, set `PYTHONIOENCODING=utf-8` first (PowerShell:
`$env:PYTHONIOENCODING="utf-8"`; cmd: `set PYTHONIOENCODING=utf-8`) — the
script prints Greek letters and Unicode subscripts which the default
`cp1252` console encoding cannot handle.

The script prints a console summary (operating conditions, B&F constants at
the design T, outlet flowrates, CO₂ conversion, MeOH production, the
kinetic-vs-RGibbs validation table, the catalyst-aging sweep, and the
analytical/numerical 90 %-threshold replacement estimate) and writes four
plots to `figures/`:

- `fig_reactor_flowrate_profiles.pdf` — species flowrates along the bed (fresh catalyst)
- `fig_CO2_conversion_vs_age.pdf` — CO₂ conversion vs catalyst age (0–500 days)
- `fig_MeOH_production_vs_age.pdf` — MeOH production vs age, with 90 % threshold line
- `fig_catalyst_activity.pdf` — `a(t) = exp(-k_d · t)` curve

## Validation reference

The script compares the kinetic outlet at fresh catalyst against an inline
Aspen RGibbs equilibrium outlet (`RGIBBS_OUTLET` in the source). For the
design feed of 3598 kmol/h CO₂ + 7945 kmol/h H₂ + recycle at 230 °C / 70 bar:

| | Kinetic (B&F calibrated) | RGibbs equilibrium |
|---|---|---|
| CO₂ single-pass conversion | 48.99 % | 62.90 % |
| Net MeOH production | 545 kmol/h | 830 kmol/h |
| Approach to MeOH equilibrium | 65.7 % | — |

The 62.9 % equilibrium figure is the same one referenced in the contest
report. The kinetic model intentionally falls below it (kinetic limitation
at finite catalyst weight). The catalyst-deactivation sweep then estimates
the 90 %-threshold replacement window at ≈88 days analytically and ≈234 days
from the numerical age sweep (the analytical estimate assumes
production ∝ activity, which under-predicts because the kinetic model is
already operating below equilibrium — at low activity the bed becomes more
sensitive to residual driving force).

## Limitations / scope

- **Isothermal, 1D PFR** — no axial temperature profile, no radial gradients,
  no pellet-internal resolution beyond the lumped effectiveness factors.
- **No pressure drop** — assumed constant 70 bar across the bed.
- **Screening-grade kinetics** — the 10× calibration on the methanol
  pre-exponential trades parameter purity for agreement with industrial
  conversion levels (see "Calibration" above).
- **No heat balance** — reactor heat removal is modelled externally in the
  full process flowsheet; this script only sizes/diagnoses the kinetic bed.
- Suited for design-stage screening, catalyst-age studies, and quick
  sensitivity work. Not suited for control-grade reactor modelling.

## Attribution

- **Kinetics:** Vanden Bussche, K. M. & Froment, G. F. (1996).
  *A Steady-State Kinetic Model for Methanol Synthesis and the Water Gas Shift Reaction
  on a Commercial Cu/ZnO/Al₂O₃ Catalyst.* Journal of Catalysis 161, 1–10.
- **Calibration precedent:** Mignard, D. & Pritchard, C. (2008); Manenti, F.
  et al. (2011) — both cited inline in the source.
- **Equilibrium reference:** Aspen Plus V14 RGibbs block, SRK equation of state, 70 bar / 503 K.

## License

MIT — see [LICENSE](LICENSE).
