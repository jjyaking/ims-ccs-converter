# ims-ccs-converter
Extract ion mobility and mass spectra from Waters RAW and mzML files (Synapt-G2), and calibrate drift time to CCS using power-law, blend-theory, and linear methods.

Author: **jjyaking**

A desktop application for extracting ion-mobility and mass spectra from
Waters RAW or mzML data and calibrating drift time to collision cross section
(CCS). Start it from the repository root:

```sh
python main_convert.py
```

Dependencies: NumPy, pandas, SciPy, matplotlib and PyQt6; pyteomics and lxml
are additionally needed for mzML input. RAW decoding does not use OpenReadout
or vendor libraries.

## Editing the interface in Qt Designer

Open `convert_gui.ui` for the main window or `instrument_settings.ui` for
the instrument dialog. These files now own the static layouts, labels,
button sizes, input defaults and tooltips. Changes are loaded when the app
starts; no `pyuic6` generation step is required.

Keep widget object names unchanged because `main_convert.py` uses them.
Keep the methods in `power law` / `reduced blend` / `full blend` /
`linear` order and the gases in N₂ / He order. `convert_gui.py` assigns their model identifiers.
The plot areas appear as plain QWidget placeholders in Designer.
`convert_gui.py` replaces them with Matplotlib widgets at runtime and adds
font/control scaling, matching rounded load/save buttons, and table-header
behavior. Empty plot panels show loading guidance instead of default axes;
the calibration plot shares available sidebar height with the table so it
remains visible in smaller windows. Do not overwrite this wrapper with generated Python code.

The older `imsConvert.ui` is a legacy TOF layout and is not loaded by this app.

## Using the converter

1. Load a CSV or TSV calibration table. Required column names are `dt`, `m/z`,
   `z`, and `ccs N2`, in any order. Drift time is in **ms**, reference CCS in
   **nm²**, and `z` is a positive integer charge. Optional columns such as
   `ccs he` are retained when editing and saving the table. **Linear uses the selected
   `ccs N2` or `ccs he` column, both in nm².** Use commas or tabs
   as separators because `ccs N2` contains a space.

   **Do not rename the required column headers:** keep `dt`, `m/z`, `z`, and
   `ccs N2` exactly as written, including capitalization and internal spaces.
   For Linear calibration with He output, also keep the header `ccs he` exactly
   as written. For example, `DT`, `mz`, `charge`, `CCS N2`, and `ccs He` are not
   recognized substitutes. Do not add units to these headers; enter values in
   the units specified above. You may edit the data rows, reorder columns, and
   keep extra metadata columns.

   **Select all** checks every **Use** box. When all are checked, the button
   changes to **Deselect all**, which unchecks them without deleting any rows.
   **Add row** inserts a checked row. **Remove row** deletes rows containing
   highlighted cells. Click **Fit calibration** to apply your changes.

2. Open **Instrument settings** and enter the acquisition values or load
   the matching settings JSON. The app starts with illustrative defaults.
   Enter the applied **IMS wave height (V)** from `_extern.inf` once.
   For a 40 V acquisition, enter **40**. The **Voltage factor (Blend)**
   slider starts at **0.414**, giving an estimated on-axis amplitude of
   **16.56 V**. Drag to preview the amplitude or use the arrow keys to
   adjust the factor by 0.001. Both Blend methods use this factor.
   Click **OK** to apply the settings and refit any loaded calibration.
3. Select **power law**, **reduced blend**, **full blend**, or **linear**.
   **reduced blend** fixes a = 1 and limits t₀ to 0–0.8 ms. **full blend**
   fits a, g, t₀ and d together with no limit on t₀. Both include the radial
   charge correction. Power and both Blend options use N₂ references.
   Use **CCS output** to select N₂ or He.
   Linear fits the selected reference column against EDC-corrected drift time;
   JACS 2025 Supporting Information, Figure S1 uses He. Power/Blend He output applies
   the built-in empirical N₂-to-He conversion after calibration.
   Editing the table invalidates the fit; click **Fit calibration** afterward.
4. Enter **m/z minimum**, **m/z maximum**, the target **Ion m/z**, and **Charge z**.
   Charge starts unset (**Set charge**). Enter a positive integer to enable
   DT-to-CCS conversion, CCS export and the CCS pop-out. DT and mass spectra
   can be viewed without a charge. Clearing the charge removes any prior CCS result.
   Changing either range bound automatically sets Ion m/z to their midpoint.
   You can then adjust it manually within the extraction window. The default m/z step
   is 0.01.
5. Click **Load .raw** to select the Waters `.raw` acquisition folder itself.
   The arrow opens a menu with **Load .raw** and **Load .mzML**. Choosing a format
   opens its picker immediately and makes it the button's default for later clicks.
   mzML input must contain `ion mobility drift time` in milliseconds.
   RAW loading uses function 1 and the supported layout described below.
   RAW acquisitions without IMS sidecar files load in **MS-only mode**: the
   mass spectrum remains available, while drift-time and CCS plots are unavailable.
   The main figure shows drift time versus intensity above the
   mass spectrum. The drift-time trace remains available without a CCS fit. Both are extracted using the selected mass window.
   Loading and extraction run in the background with an activity bar and
   scanned-spectrum count. The plot/parameter width ratio is 2:1.
   Range, ion, charge and method changes update the plots.

   **Select drift time** by dragging across the upper plot with the left mouse
   button, or click to select the nearest time bin. Turn off toolbar pan and
   zoom first. The orange highlight marks the selected times. The lower plot
   sums only those spectra and centers on their strongest peak across the
   entire file. Each side spans 10% of the file's full m/z range, clipped at
   the file limits. **Ion m/z** follows the peak, even near an edge.
   You can still zoom the mass plot to refine the extraction. The upper plot
   and CCS conversion keep the full drift-time trace for the displayed m/z
   window. **Reset DT** clears the selection and restores the m/z window and
   Ion m/z from before the first selection.

   **Save mass** saves both displayed spectra for the current m/z extraction
   window in one operation: `<name>_ms.dat` (`mz`, `intensity`) and
   `<name>_dt.dat` (`drift_time_ms`, `intensity`). Both files are tab-separated
   with commented headers; intensities are saved as plotted, without additional
   normalization. Choose a name and location once; `.txt` is also supported for
   both files. The default location is beside the input file or RAW folder.
   Existing output files require overwrite confirmation. No charge or CCS
   calibration is required. MS-only data save only `_ms`, with no `_dt` file.
   With a DT selection, `_ms` contains only the selected times and `_dt`
   retains the full trace shown above. The button is disabled when no mass
   data are available.
6. The resizable pop-out opens after conversion, shows **CCS only**, and
   follows changes in the main window. **Save CCS** exports CCS in **Å²** and normalized intensity.

The underlying module `calibration_ccs_function.py` can also be imported
without starting Qt. It provides data-processing and calibration functions,
`IMSData`, `IMSCalibration`, and batch helpers. Importing the module performs
no file I/O or plotting.
`ccs_n2_he` supplies the empirical conversion when He output is selected
for Power/Blend. Linear instead fits the explicitly selected reference column.

## Included example

The [`Example/`](Example/) folder contains a sample acquisition and calibration
files for trying the complete workflow:

| File | Purpose |
| --- | --- |
| [`ccs_calibration.csv`](Example/ccs_calibration.csv) | Nine calibration rows, including nitrogen and helium reference CCS values. Keep the column headers unchanged. |
| [`instrument_settings.json`](Example/instrument_settings.json) | Instrument settings for the nine-row calibration example. |
| [`ccs_calibration_poly-alanine_neg.csv`](Example/ccs_calibration_poly-alanine_neg.csv) | 25 negative-mode polyalanine calibrants for testing both Blend methods. |
| [`instrument_settings_poly-alanine_neg.json`](Example/instrument_settings_poly-alanine_neg.json) | Matching polyalanine settings (40 V, 1300 m/s, 283 Pa). |
| [`UB_IMS_MS_300-4000.raw/`](Example/UB_IMS_MS_300-4000.raw/) | Ubiquitin RAW acquisition for testing direct RAW loading and plotting. |

To run the example:

1. From the repository root, start the application with `python main_convert.py`.
2. Open **Instrument settings**, click **Load settings…**, select
   `Example/instrument_settings.json`, and click **OK** to apply the settings.
3. Click **Load calibration** and select `Example/ccs_calibration.csv`. Leave
   all nine **Use** boxes checked. Select **power law** and **CCS output: N₂**,
   then click **Fit calibration**.
4. Click **Load .raw** and select the complete
   `Example/UB_IMS_MS_300-4000.raw` folder, not an individual file inside it.
5. After loading finishes, set **m/z minimum** to `1426.84`, **m/z maximum** to
   `1429.24`, **m/z step** to `0.001`, **Ion m/z** to `1428.3333`, and
   **Charge z** to `6` for the ubiquitin 6+ example. Set Ion m/z after the range
   bounds, because changing the bounds resets it to their midpoint. Loading a
   file initially selects its full mass range, so apply this window afterward.
6. Inspect the drift-time distribution and mass spectrum. Use **Pop out CCS**
   to view the converted distribution and **Save CCS** to export CCS in Å²
   with normalized intensity. With **Auto pop-out CCS** enabled, the CCS window
   opens automatically once conversion is available.

These files demonstrate the workflow. For your own measurements, use the
appropriate acquisition settings and calibrants rather than treating the
example calibration as universal. Calibration-table CCS values are in nm²;
exported CCS values are in Å².

## Direct Waters RAW input

The NumPy RAW reader is included in `calibration_ccs_function.py`.
`IMSData` detects `.raw` and `.mzML` extensions automatically:

```python
from calibration_ccs_function import IMSData

data = IMSData("Example/UB_IMS_MS_300-4000.raw", raw_function=1)
data.read()
data.process([1426.84, 1429.24, 0.001])
ims = data.processed_data["ims"]  # dt (ms), intensity
ms = data.processed_data["ms"]   # mz, intensity
```

RAW data remain flat NumPy arrays with bin offsets. Window extraction is
vectorized; only variable scan blocks and profile resampling use scan loops.
Changing the extraction range reuses the loaded data. Existing CCS calibration
and export methods work with either input type. The GUI reads the file's full
mass range initially; select a narrower window after loading.

Supported RAW layout: validated SYNAPT-G2 uncompressed three-array IND/CDT,
22-byte IDX with flags `0x60`, and 8-byte DAT points. Time calibration comes from
STS and `_extern.inf`; m/z calibration comes from `_HEADER.TXT`. Drift bins are
checked against DAT intensities for every scan. Unsupported layouts, missing
timing or inconsistent data produce an error, with no fallback conversion.
CDT point flags `0x00` and `0xFF` are accepted and preserved in
`IMSData.raw_data.point_flags`, aligned with the flat m/z and intensity arrays.
The physical meaning of `0xFF` is unverified; no intensity correction or point
filtering is applied based on it. Stored intensities including flagged points
must reproduce the DAT spectrum exactly for every scan. Other flag values
remain unsupported and produce an error reporting the scan and flag value.
IMS functions require compatible scan indices and valid drift-time metadata.
No additional lock-mass correction is applied. CCS instrument parameters still
need to be set using **Instrument settings**.

### RAW files without IMS data

Use **Load .raw** as usual. If the selected function has neither an `.ind` nor
a `.cdt` file, the application reads its mass spectra directly from `.IDX` and
`.DAT`, using `_HEADER.TXT` for mass calibration. This MS-only path supports the
same 22-byte IDX records with flags `0x60` and 8-byte profile DAT points as the
IMS reader; it does not add support for other RAW encodings. STS and drift-time
metadata are not needed for MS-only loading.

The mass range, m/z step, zoom and refresh controls remain available. The upper
plot states that no IMS data were found. Charge and target-ion controls, CCS
export and CCS pop-out are disabled until an IMS acquisition is loaded again.
Neither a calibration table nor a charge is required to view mass spectra.

For Python use, `IMSData.read()` selects this mode automatically and
`IMSData.has_ims` reports whether drift times are available. `processed_data['ms']`
contains the summed mass spectrum; `processed_data['ims']` is empty in MS-only
mode. `read_raw_ms()` and `process_raw_ms()` are also available to explicitly
read and process the stored mass spectra, including the drift-summed spectra of
an IMS acquisition.

A partial set of IMS sidecars or an IMS decoding error still raises an error;
the automatic fallback does not conceal damaged or unsupported IMS data.
The mzML reader is unchanged and still requires drift-time spectra.

## Reading the calibration plot

The title shows the fitted coefficients, R², root mean square error (RMSE)
and the number of checked calibrants (`n`).

| Method | Response used for R² and RMSE | RMSE unit |
| --- | --- | --- |
| power law | Reference N₂ CCS | Å² |
| reduced blend and full blend | Measured drift time | ms |
| linear | Reference CCS for the selected gas | Å² |

For observed values $y_i$ and fitted values $\hat y_i$, the statistics are

$$
R^2 = 1 - \frac{\sum_i (y_i-\hat y_i)^2}{\sum_i (y_i-\bar y)^2},
\qquad
\mathrm{RMSE} = \sqrt{\frac{1}{n}\sum_i (y_i-\hat y_i)^2}.
$$

R² is shown as **N/A** for a constant response. Both statistics describe the
fit to the selected calibrants. Compare methods on the same response, gas and
calibrant set. A lower training error with an extra parameter does not establish
better CCS predictions for new ions.

## Linear calibration

Following Figure S1 of the Supporting Information to
[Jordan et al., JACS 2025, 147, 3412–3420](https://doi.org/10.1021/jacs.4c14267):

```text
corrected_dt = dt_ms - C_EDC / 1000 * sqrt(m/z)
CCS_selected_gas (Å²) = slope * corrected_dt + intercept
```

The app fits slope and intercept by ordinary linear least squares using
the selected reference column multiplied by 100 to convert nm² to Å². Each calibrant uses its own
m/z for EDC correction; conversion of sample data uses the selected Ion m/z.
There is no charge/reduced-mass normalization in this direct linear method.
The paper's example `112.83 * corrected_dt + 323.15` is not hard-coded.
The reference plot shows corrected drift time versus selected CCS, the fitted
line, coefficients and R², labeled for the selected gas. A constant reference CCS gives undefined R².

The CCS-only pop-out and export headers follow **CCS output**. He exports
default to `*_ccs_he_d.dat` with `CCS_He_Angstrom_squared`; N₂ exports use
`*_ccs_d.dat` with `CCS_N2_Angstrom_squared`. Empirical conversion is applied
once, and output values are recalculated from the original data when switching. Nonpositive corrected times and nonpositive/nonfinite
converted CCS are excluded. Positive corrected times outside the calibration
range are linearly extrapolated; fit quality and range suitability remain
dependent on the loaded calibrants and instrument settings.

The mass spectrum uses profile interpolation and summation;
repeated drift times are averaged for the IMS trace. Isolated mass points
are retained. Constant intensities normalize to zero rather than NaN.
The blend inverse uses a 100–5000 Å² grid. If the curve turns
back at low CCS, it selects the unique contiguous increasing branch covering
the calibrants' reference CCS range, mapped to the target ion using equal
reduced CCS (`CCS * sqrt(mu) / z`). This is an explicit branch-selection
assumption; a fit with no uniquely supported branch is rejected. The curve
is never sorted across a turning point to force an inverse. Invalid or
out-of-domain points are excluded, with their count in the status bar. Power-law
conversion evaluates the fitted function directly for positive corrected
drift times. Power-law least squares uses the initial guess
`[0.1, 1.0]` without bounds on `a` or `b`. A negative fitted exponent is
retained and produces a decreasing drift-time-to-CCS mapping; review its
suitability for your calibration. The reference-versus-fitted comparison
plot displays both parameters and is not a drift-time conversion curve.
Fits are checked for convergence and valid model domains;
these checks do not establish experimental calibration accuracy.

## References

Background references for the calibration methods:

- **Power law:** “Structural analysis of synthetic opioids using travelling
  wave ion mobility-mass spectrometry (TWIM-MS).” *Analytical Methods* (2025),
  17 (38), 7692–7703. [DOI: 10.1039/d4ay02263g](https://doi.org/10.1039/d4ay02263g).
- **Blend theory:** “An Improved Calibration Approach for Traveling Wave Ion
  Mobility Spectrometry.” *Analytical Chemistry* (2021), 93, 3542–3550.
  [DOI: 10.1021/acs.analchem.0c04948](https://doi.org/10.1021/acs.analchem.0c04948).

The built-in empirical gas conversion is
`CCS_He = (CCS_N2 - 295.497698646868) / 1.03912101678137`, with both CCS values
in Å². A verified primary citation for these coefficients has not been
established. This is not a universal gas conversion and is not attributed to
the calibration-method papers listed here. Its suitability must be assessed
for the intended calibrants and conditions.

Reference for the Linear method (Supporting Information, Figure S1):
Jordan, J. S.; Chen, C. J.; Lee, K. J.; Williams, E. R. “Temperature Induced
Unfolding and Compaction of Cytochrome c in the Same Aqueous Solutions.”
*J. Am. Chem. Soc.* **2025**, 147 (4), 3412–3420.
[DOI: 10.1021/jacs.4c14267](https://doi.org/10.1021/jacs.4c14267).

## Appendix: Background of the calibration methods

This appendix describes three calibration models. The Blend model has two
fitting options. Equations, units, and fitted parameters correspond to the
implementation in [`calibration_ccs_function.py`](calibration_ccs_function.py).

All three models relate the measured drift time to reference collision cross
sections (CCS), denoted by $\Omega$. The application uses an
EDC correction to remove an m/z-dependent contribution to the measured time:

$$
t_c = t_d - \frac{C_{\mathrm{EDC}}}{1000}\sqrt{r},
\qquad r = m/z.
$$

Here $t_d$ is the measured drift time, $t_c$ is the corrected time, both in
**milliseconds**, and $C_{\mathrm{EDC}}$ is the instrument-specific coefficient.
Use the acquisition's EDC coefficient when calibrating; the application's
initial setting is `C_EDC = 1.58`. Drift-bin widths must be obtained from the
acquisition metadata, rather than assumed to be a universal constant. Check
that all times are expressed in milliseconds before fitting.

The charge number $z$ is a positive integer. Using the application's approximation
for ion mass, $M \approx zr$, the ion–gas reduced mass is

$$
\mu = \frac{M m_g}{M + m_g},
$$

where $m_g$ is the buffer-gas molecular mass (`m_n2` for nitrogen). The Power law
implementation uses masses in Da; Blend theory converts the reduced mass to kg
for its physical equations. Calibration-table CCS values are supplied in nm²
and multiplied by 100 to obtain Å². The mobility calculation additionally uses
$1\ \text{Å}^2 = 10^{-20}\ \mathrm{m}^2$.

### 1. Power law

Power-law calibration provides an empirical model for simple ions. Rather than
assuming that traveling-wave drift time is directly proportional to CCS, it fits
a power relationship between corrected time and CCS normalized for charge and
reduced mass:

$$
\Omega_C = \Omega\frac{\sqrt{\mu}}{z} = A t_c^B.
$$

The resulting CCS prediction is

$$
\Omega = A\left(t_d - \frac{C_{\mathrm{EDC}}}{1000}\sqrt{r}\right)^B
\frac{z}{\sqrt{\mu}}.
$$

The coefficient $A$ sets the scale and the exponent $B$ describes the time
dependence. The application calls these coefficients `a,b` in `power_law_model`. Their numerical values depend on the units and
acquisition conditions used for the fit.

For each calibrant, the measured $t_d$, m/z, charge, and reference nitrogen CCS
provide one constraint. The application fits the two coefficients by nonlinear
least squares, minimizing residuals in **CCS space**, rather than fitting a line
to logarithms. For an unknown ion, it applies the same EDC correction and the
ion's own charge and reduced mass to convert each drift time to CCS.

This method requires positive corrected times. Its fitted relationship is
empirical, so its usefulness for a target ion depends on the calibrants and
acquisition conditions represented by the fit. The implementation does not
constrain the exponent to be positive; a negative fitted exponent produces a
decreasing time-to-CCS relationship and should be assessed in that context.

Reference: “Structural analysis of synthetic opioids using travelling
wave ion mobility-mass spectrometry (TWIM-MS).” *Analytical Methods* (2025),
17, 7692–7703. [DOI: 10.1039/d4ay02263g](https://doi.org/10.1039/d4ay02263g).

### 2. Blend theory

Blend theory describes traveling-wave ion motion in native-MS applications, including large
protein ions for which velocity relaxation can affect motion through a traveling
wave. It starts from a sinusoidal traveling potential,

$$
V(x,t) = V_0\cos(kx-\omega t+\delta),
\qquad k=\frac{2\pi}{\lambda},\quad \omega=kv_w,
$$

where $V_0$ is the estimated on-axis potential amplitude, $\lambda$ is the
wavelength and $v_w$ is the wave speed.

#### From applied wave height to on-axis amplitude

For comparison, a SYNAPT G2 single-sine estimate can be derived from the
axial electric field in [Mortensen, Chapter 8, Eq. 3 and Table 8.1](https://escholarship.org/content/qt1j71v8cz/qt1j71v8cz.pdf#page=135).
For applied wave height $H$ in volts, the SIMION fit gives field amplitude
$A=(213.5\,\mathrm{m}^{-1})H$ and spatial angular frequency
$\theta=519.5\,\mathrm{m}^{-1}$. Integrating the field gives the
following potential amplitude for the single-sine model.

$$
V_0 = \frac{A}{\theta} = \frac{213.5}{519.5}H
\approx 0.410972\,H.
$$

The app uses $V_0=fH$ with a **session default of $f=0.414$**. The
single-sine estimate above is provided for comparison. The selected
wavelength sets $k=2\pi/\lambda$ in the Blend equations. The app stores
the applied height as `w_height` and applies the factor once in
`mob_to_gamma` for fitting and CCS conversion. Power law and linear
calculations are unchanged.

The slider covers 0.001 to 1.000. After you click **OK**, the value
persists until you change it or restart the app. Saving an instrument
JSON omits `voltage_factor`. Loading a JSON leaves the slider unchanged,
including when an older file contains this field. Set the factor to
**1.000** to use the applied height directly. Changing the factor can
rescale the fitted $g$ because the model uses $gV_0$. The limits on $g$
still apply, so a fit near a limit can also change its residuals and CCS
predictions. Compare fitted $g$ values using the same voltage convention.

#### Ion motion and calibration

With ion mobility $K$, ion mass $m$ in kg, and charge $q=ze$, the equation of
motion is

$$
\frac{Km}{q}\frac{d^2x}{dt^2}
= -\frac{dx}{dt} + KkV_0\sin(kx-\omega t+\delta).
$$

The acceleration term represents velocity relaxation, while the other terms
describe drag and forcing by the traveling field. Two dimensionless parameters
characterize the motion:

$$
\alpha=\omega\frac{Km}{q},
\qquad
\gamma=\frac{E_0K}{v_w},
\qquad E_0=kV_0.
$$

$\alpha$ measures the relaxation time relative to the wave timescale, and
$\gamma$ compares the field-driven drift speed with the wave speed. Using phase
$\phi=kx-\omega t+\delta$ and dimensionless time $\tau=\omega t$ gives

$$
\alpha\frac{d^2\phi}{d\tau^2}
= -\frac{d\phi}{d\tau}-1+\gamma\sin\phi.
$$

The symbol $\phi$ is used here for phase to avoid confusing it with the charge
number $z$. For negligible relaxation and $0\leq\gamma<1$, the
limiting mean ion velocity is

$$
\bar v_{\mathrm{ion}}\approx v_w\left(1-\sqrt{1-\gamma^2}\right).
$$

The model uses two sixth-order approximations: `v_alpha6` expands in small
$\alpha$, while `v_gamma6` expands in small $\gamma$ and retains the dependence
on $\alpha$. The latter has leading term
$v_w\gamma^2/[2(1+\alpha^2)]$. Blend theory combines the two approximations:

$$
\bar v_{\mathrm{blend}} =
\frac{\gamma^{12}}{\gamma^{12}+\alpha^8}\bar v_{\alpha,6}
+\frac{\alpha^8}{\gamma^{12}+\alpha^8}\bar v_{\gamma,6}.
$$

To connect CCS to velocity, `ccs_to_mob` calculates mobility using

$$
K = \frac{3ze}{16P\Omega}
\sqrt{\frac{2\pi k_B T}{\mu}},
$$

with pressure $P$ in Pa, temperature $T$ in K, reduced mass $\mu$ in kg, and
CCS $\Omega$ in m². This provides the chain
$\Omega\rightarrow K\rightarrow(\alpha,\gamma)\rightarrow\bar v$.
Wave voltage, speed, wavelength, gas pressure, temperature, and IMS length
therefore enter the calibration explicitly.

The scaled velocity model includes the radial charge correction described in
Richardson et al. (2021), main text and Supporting Information Section S2:

$$
\bar v_{\mathrm{blend+radial}} =
\exp\!\left(\frac{d}{\sqrt{z}}\right)
\bar v_{\mathrm{blend}}(a\alpha,g\gamma).
$$

The code uses the positive, dimensionless charge state $z$ in this factor and
fits $d$ in that convention. If the formula is expressed using charge in
coulombs, $q=ze$, its coefficient must be rescaled:
$d_{\mathrm{code}}=d_{\mathrm{SI}}/\sqrt{e}$.
The factor multiplies **velocity**, not drift time or CCS directly.

Both Blend options minimize residuals in EDC-corrected time using

$$
t_{c,\mathrm{model}} = \frac{1000L_{\mathrm{IMS}}}
{\exp(d/\sqrt{z})\bar v_{\mathrm{blend}}(a\alpha,g\gamma)} + t_0.
$$

Here $L_{\mathrm{IMS}}$ is in meters, velocity is in m/s, and $t_0$ is in ms.
The plot adds the EDC contribution back to the fitted times for comparison
with the measured drift times. This leaves each residual unchanged.

- **reduced blend** (`fit('blend')`) fixes $a=1$ and fits $(g,t_0,d)$ with
  $0 \le t_0 \le 0.8$ ms and requires at least three calibrants. The interval
  is an application setting. The cited SYNAPT G2 study gives an expected
  offset of approximately 0.6 ms without specifying a standard deviation
  for that expectation.
- **full blend** (`fit('blend_free')`) fits $(a,g,t_0,d)$ with an
  unrestricted offset $t_0$. The velocity depends only on even powers of
  $a$, so the optimizer uses $a^2 \ge 0$ and reports the nonnegative
  $a$. At least four calibrants are required. Inspect the fitted offset
  against the acquisition conditions, especially if it falls outside the
  original interval.

The full model starts at $a=1$. If the fitted scale is close to zero,
the fitted $a\alpha$ term is near zero. Compare the two options on held-out
calibrants and check the instrument settings before interpreting the fitted
scale. A positive lower bound can move the estimate to that limit without
providing evidence for a nonzero value. The two options also differ in their
$t_0$ bounds, so the change in fit quality can reflect both choices.

Each method returns the parameters in the order shown in `result.x`. Both
require at least two charge states and a full-rank fit in the optimized
coordinates. Both keep $0.05 \le g \le \min(0.99,0.999/\max_i\gamma_i)$
to preserve the model domain and $-20 \le d \le 20$ to limit exponential
scaling. Setting $d=0$ removes the radial correction.

For a target m/z and charge, the application evaluates the model over a CCS
grid, adds the EDC contribution back to obtain predicted measured times, and
numerically inverts the relationship. It selects a unique increasing branch
supported by the calibrants, because the truncated approximations can turn
around outside their useful domain. Points outside the selected inverse domain
are excluded rather than assigned an ambiguous CCS.

Reference: “An Improved Calibration Approach for Traveling Wave Ion
Mobility Spectrometry.” *Analytical Chemistry* (2021), 93, 3542–3550.
[DOI: 10.1021/acs.analchem.0c04948](https://doi.org/10.1021/acs.analchem.0c04948).

### 3. Linear

The application's Linear method fits reference CCS directly against
EDC-corrected drift time:

$$
\Omega_{\mathrm{gas}} = s t_c + b
= s\left(t_d-\frac{C_{\mathrm{EDC}}}{1000}\sqrt{r}\right)+b.
$$

Here $s$ is the fitted slope in Å²/ms and $b$ is the fitted intercept in Å².
The intercept belongs to this empirical CCS relationship; it is not the Blend
model's time offset $t_0$. Unlike the Power law method, the Linear method does
not normalize CCS by $z/\sqrt{\mu}$, and unlike Blend theory, it does not model
the ion's velocity in the traveling field.

The implementation uses ordinary least squares on the selected reference gas
column: `ccs he` for He or `ccs N2` for N₂. Each calibrant is corrected using
its own m/z before the fit, while sample conversion uses the selected target
m/z. At least two distinct corrected times are needed to determine the line.
The displayed $R^2$ summarizes the residuals relative to the variation in the
reference CCS values; it is undefined when all reference CCS values are equal.

The reference is Figure S1 of the Supporting Information to Jordan
et al., “Temperature Induced Unfolding and Compaction of Cytochrome c in the
Same Aqueous Solutions.” *JACS* (2025), 147, 3412–3420.
[DOI: 10.1021/jacs.4c14267](https://doi.org/10.1021/jacs.4c14267).
The documented example uses He; fitting an explicitly supplied N₂ reference
column is an option provided by this application. Coefficients are always
fitted from the user's table, not copied from the example.

A direct linear fit is appropriate only where the calibrants support a linear
relationship for the ions and conditions being studied. The application can
evaluate the line beyond the reference time range, but that is extrapolation.
It excludes nonpositive corrected times and nonpositive/nonfinite CCS values.
Although charge is not an explicit factor in this equation, the interface still
requires the user to enter the target charge before any DT-to-CCS conversion.
