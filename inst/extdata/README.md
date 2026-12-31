# Example data

| File | Contents | Source |
|---|---|---|
| `numpress.mzML`, `scans.mzXML`, `srm.mzML` | Synthetic runs | Written by `tools/fixtures/make_fixtures.py` |
| `isomer-spectra.csv` | Six measured fragment spectra of threonine and homoserine | MassBank, CC BY |

`isomer-spectra.csv` has the peaks of these [MassBank](https://massbank.eu)
records, downloaded on 2026-12-31. The m/z values are rounded to four decimal
places, and columns were renamed. Nothing else was changed.

- `MSBNK-BGC_Munich-RP001001`, `RP001002` and `RP001003`: threonine at collision
  energies 10, 20 and 40. BGC, Helmholtz Zentrum Muenchen, 2017.
- `MSBNK-Antwerp_Univ-METOX_P100902_F638`, `EF88` and `FB57`: homoserine at 10, 20
  and 40 eV. da Silva KM, Iturrospe E, van de Lavoir M, Robeyns R, University of
  Antwerp, Belgium. Copyright 2021 Toxicological Center, University of Antwerp,
  Wilrijk, Belgium.

The records are shared under the
[Creative Commons Attribution license](https://creativecommons.org/licenses/by/4.0/).
