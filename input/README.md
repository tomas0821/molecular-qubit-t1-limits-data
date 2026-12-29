# Input files (not included)

The scripts read the measured relaxation times from this folder. The tables belong to the cited papers, most of them under CC BY-NC, and are not redistributed here. To run the scripts, copy the values from the sources listed in `../series.csv` (columns `source_doi` and `source_location`).

- `T1/<series>.csv`: one file per series, named as in the column `series` of `../series.csv`, with the columns `T_K,T1_us` (kelvin, microseconds). Keep the digits as printed, because the rounding error is taken from them.
- `exponents.csv`: stretching exponents, with the columns `series,T_K,exponent`. Needed only for the sections `powder`, `integral` and `small` of `code/p8.py`. Sources: 10.1021/jacs.8b06733 (SI Table S5), 10.1021/acs.jpca.0c07860 (SI Fig. S10) and 10.5281/zenodo.4927421.
- `lohaus/CuPc_T1_figS52.csv` and `lohaus/CuOEP_T1_figS52.csv`: rates read from SI Fig. S52 of 10.1021/jacs.6c03700, with the columns `field,seq,T_K,R_per_us`. Needed only for the last two series of `code/p6.py lohaus`.
