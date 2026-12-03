# The thickness study in the lambda (growth-rate) convention

Everything in this directory is also available in the textbook normal-mode convention
`q' = q_hat * exp(lambda*t)`, in which the **real** part of the eigenvalue is the growth
rate, instead of the FELiCS default `q' = q_hat * exp(-j*omega*t)`, in which it is the
imaginary part.

The two are the same statement rotated by 90 degrees:

```
lambda = -j * omega        omega = j * lambda
lambda_r = omega_i  (growth rate)      lambda_i = -omega_r  (frequency)
```

## How it was produced

No case was solved again. `tools/convert_spectra_to_lambda.py` rotates the spectra that were
already on disk, which is exact. The rotation was validated against a genuine end-to-end
re-solve: `cylinder/modal_analysis_lambda` was run through the lambda build of FELiCS
(`/home/iman/FELICS/FELiCS-lambda`, 51 min) and agrees with the converted
`cylinder/modal_analysis/output_dir/spectrum_lambda.csv` to

* **5.6e-17** on the leading mode,
* **3.1e-11** over the whole 25-eigenvalue spectrum.

Re-solving all 63 spectra would have cost 10-40 h and produced the same numbers, with the
least converged tail of each Krylov basis drifting by ~1e-5.

## What was written

| Path | Content |
| - | - |
| `<case>/<analysis>/output_dir/spectrum_lambda.csv` | 62 converted spectra, columns `lambda_direct_r`, `lambda_direct_i` |
| `<case>/spectrum_lambda.png` | 39 per-case lambda-plane scatters, all analyses of the case merged |
| `leading_modes_lambda.csv` | leading mode of all 39 cases: `lambda_r`, `lambda_i`, `St`, stable/unstable |
| `FELiCS_lambda_plane_allcases.png/pdf` | the thickness sweep in the complex lambda plane |
| `FELiCS_lambda_plane_reynolds.png/pdf` | the bare-cylinder Reynolds sweep in the lambda plane |
| `FELiCS_lambda_growthrate_vs_thickness.png/pdf` | `Re(lambda)` and `St` against `h/D` |

`cylinder/modal_analysis_lambda/` additionally holds a case solved natively in the
convention, including its 25 mode files, named `Mode_Modal_Direct_Lambda_<value>.h5`.

```{note}
The existing `FELiCS_frequency_vs_growthrate_*` and `FELiCS_*_vs_thickness` figures are
already convention independent: they plot `sigma* = omega_i`, which *is* `lambda_r`, against
`St = omega_r / 2pi`, which is `|lambda_i| / 2pi`. Their numbers do not change, only the
symbol they would be labelled with. Only the raw eigenvalue columns and the complex-plane
figures actually differ between the conventions.
```

## Results, unchanged by the convention

The leading mode is taken from the merged spectrum of every analysis directory of a case
(`modal_analysis`, `modal_analysis_scan`, `branch_search`), as `tools/PlotSpectrumAllCases.py`
does, because shift-invert only returns eigenvalues near its shift.

* **Lower transition:** growing up to `h/D = 0.22` (`lambda_r = +0.0038`), damped from
  `h/D = 0.23` (`-0.0026`).
* **Upper transition:** damped up to `h/D = 0.74` (`-0.0012`), growing from `h/D = 0.75`
  (`+0.0017`), on the wide-search branch (`St ~ 0.139`), not on the continuation branch.
* **Critical Reynolds number** of the bare cylinder: damped at `Re = 46` (`-0.0024`), growing
  at `Re = 47` (`+0.0018`).
* 21 of the 39 cases have a growing leading mode.

```{warning}
The Strouhal panel of `FELiCS_lambda_growthrate_vs_thickness` steps down at `h/D = 0.4`.
That is a branch switch, not a numerical artefact: the leading mode of the merged spectrum
belongs to the continuation branch there and to the wide-search branch at 0.5 and above.
The same step is present in the omega-convention data.
```
