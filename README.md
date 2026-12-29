# Limits on low-energy phonons in the spin relaxation of molecular qubits: data and code

Derived numbers and analysis code for the manuscript *How much of the spin relaxation of molecular qubits can low-energy phonons carry? Limits from the temperature dependence of T1* by Tomas Rojas (in preparation).

Archived at Zenodo: [10.5281/zenodo.25768085](https://doi.org/10.5281/zenodo.25768085) (all versions); version 1.0.0: [10.5281/zenodo.25768086](https://doi.org/10.5281/zenodo.25768086).

The temperature dependence of the spin-lattice relaxation time T1 limits how much of the relaxation phonons below a chosen energy can carry, for any non-negative couplings and any phonon spectrum. The limits are computed for 31 published series of T1(T) of 19 molecules with spin 1/2. No new measurements were made.

## Files

- `limits.csv`: the limits for the 31 series and two comparison series (columns below).
- `series.csv`: all 131 published series that were considered, with source, licence, role and the reason for each exclusion.
- `code/`: the scripts.
- `results/`: the output of the scripts, as text. The numbers in the manuscript come from these files.
- `input/`: where the published T1 tables go. They are cited, not included; see `input/README.md`.
- `figures/`: the drawing of the molecule used in figure 1. The figure scripts write here.

## Model and settings

R(T) = 1/T1 = sum over modes of c n(n+1) + a + bT, with all coefficients non-negative. Low modes are those up to 48.4 cm-1 (6 meV). The share limit is the largest share of the rate that these modes can carry with chi2 no more than 6.2 above its minimum. The window is 40 to 300 K with T1 of at least 0.3 microseconds.

A share limit below 0.5 excludes that the low modes dominate at that temperature. A limit above 0.5 is no evidence for low modes. The limits assume that the molecules of a sample relax at similar rates. The energy floor is a different statement: some phonon above it must take part, whatever its share.

## Columns of `limits.csv`

- `capT_errors_theory`: share limit at T = 60, 100 or 150 K.
  - errors: `random` (10 % per point, 15 % for series with larger scatter, plus rounding), `random15` (at least 15 %), `realistic` (random plus the worst of four shared faults), `syst5` and `syst10` (every point may also be off by any amount up to 5 or 10 %; `syst10` is the worst case of the manuscript).
  - theory: `harmonic`, or `largest` for the largest limit over 18 combinations of softening (up to 20 % at 300 K), amplitude factor and one extra power of T.
- `cap100_TminX_theory`: the limit at 100 K with random errors and data from X = 50, 60 or 80 K only.
- `bestpossible100_theory`: the limit for noise-free data made from the best fit without low modes.
- `floor_...`: energy floor in cm-1 for `random` and `random15` errors, 20 % softening with the exponent -3 (`soft_m3`) or -2 (`soft_m2`), errors of up to 10 % at every point (`syst10`), one extra power of T (`extraT`), softening with such errors (`soft_syst`) and everything together (`all`).
- `extrapower_...`: the extra power of T that low modes alone would need.

CuTTDPz has 0.45 in the column `cap100_syst10_harmonic`, but the limit reaches 0.55 when the same shifts are used in both fits (`results/p10_fixed.out`). The manuscript therefore does not count it as excluded and gives 11 of 31 series, not 12.

## Rules in `series.csv`

The column `rule` names the rule that a series does not meet:

- R1: diluted to 2 % or less in a solid diamagnetic host, not a glass, a frozen solution or a framework.
- R2: at least six points in the window, up to at least 120 K.
- R3: no identified fault, such as a radical line, a misprint or a step between runs.
- R4: one series per molecule, host and field position.
- R5: no mixed or intermediate field position.

`added_after_pilot` marks the nine series that entered when the rules were applied evenly after a pilot calculation. `base_error` is the relative error used, and `drop_T` a temperature left out.

## Which script gives what

| In the manuscript | Script | Output in `results/` |
|---|---|---|
| Share limits, floors, Table 1, Fig. 4 | `p5.py`, merged by `p5_table.py` | `p5_caps`, `p5_best`, `p5_tmin`, `p5_floors`, `p5_table` |
| Energy below which modes cannot carry half of the rate | `p8.py half` | `p8_half` |
| Worst case with the same shifts in both fits; energy grid | `p10_fixed.py`, `p10_grid.py` | `p10_fixed`, `p10_grid` |
| Threshold 6.2 and coverage | `p3.py`, `p3_summary.py`, `p3b.py`, `p5_cover.py` | `p3`, `p3b`, `p5_cover` |
| Fig. 1, field positions | `p4_*.py`, `p7_field.py`, `p7_field_fig.py` | `p4_*`, `p7_field` |
| Figs. 2 to 5 | `p7_curves.py`, `p7_figs.py` | `p7_curves_a`, `p7_curves_b` |
| Tests of published assignments | `p6.py`, `p6_hot.py`, `p8.py powder`, `p8.py calc` | `p6_*`, `p8_powder`, `p8_calc` |
| Colder, hotter and single points | `p5_tmax.py`, `p5_hot.py`, `p8.py cold`, `first`, `from` | `p5_tmax`, `p5_hot`, `p8_cold_*`, `p8_first`, `p8_from` |
| Extra growth that levels off | `p8.py level`, `sharp`, `levelcov` | `p8_level`, `p8_sharp`, `p8_levelcov` |
| Mixtures of molecules, free form of the remaining rate | `p8.py mix`, `p9.py` | `p8_mix_*`, `p9_*` |
| Checks of the proofs; constructed cases | `p2_checks.py ineq`, `multi`; `p2_at62.py counter` | `p2_ineq`, `p2_multi`; `p2_counter_62` |

## Running

```bash
pip install -r requirements.txt
cd code
export OPENBLAS_NUM_THREADS=1
python3 p5.py caps 0 1 | sort > ../results/p5_caps.out    # also: best, tmin, floors
python3 p5_table.py                                        # writes ../limits.csv
python3 p7_figs.py                                         # figures 2 to 5
```

The two numbers after a section name are the slice and the number of slices, so `p5.py caps 0 4` to `p5.py caps 3 4` share the work among four processes. A computer with one free processor is enough.

## Licence

Code: MIT (`LICENSE`). Derived numbers: CC BY 4.0 (`LICENSE-DATA.md`). The published T1 tables stay under the terms of their publishers.
