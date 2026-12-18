# Appendix: methods, equations and references

*[Version française](fr/methods.md)*

This appendix gathers every equation of the `swot_coastal` chain and gives, for each one, the reference
it comes from and the module that implements it. Threshold values are those of `config/sites.yaml` and
scripts `10` to `16` and `20`.

## 1. Sources of the approach

| Reference | What is taken from it | What differs here |
|---|---|---|
| Fu et al. (2024) | Mission principle, HR products (PIXC, Raster), 21-day sampling | – |
| Salameh et al. (2024) | Idea of **axis 1 (a)**: PIXC heights of exposed flats acquired at low tide give the topography, validated against LiDAR | Their validation relies on airborne and drone LiDAR; here, Arcachon Bay, IGN LiDAR HD, passes selected with the Eyrac tide gauge |
| Sun et al. (2025) | Idea of **axis 1 (c)**: combine SWOT and Sentinel-2 into a 10 m DEM **without a tide gauge** | Sun et al. isolate intertidal points with DBSCAN and validate against ICESat-2 (RMSE 0.24 m multi-cycle). Here, the Sentinel-2 inundation frequency is mapped to elevation by an isotonic regression calibrated on the SWOT DEM, and validated against LiDAR HD |
| Mason et al. (1995) | **Axis 1 (b)**: waterline method, each tide-dated water contour is a contour line | Per-pixel formulation (misclassification minimisation) instead of contour tracking |
| McFeeters (1996), Otsu (1979) | NDWI and automatic per-scene threshold | – |
| Höhle and Höhle (2009) | Robust DEM validation statistics (median, NMAD) | – |
| Theil (1950), Sen (1968) | Robust slope of the **axis 2** profiles | – |
| Barlow et al. (1972) | Isotonic regression (axis 1 c) | – |
| Pavlis et al. (2012), IGN RAF20, Lyard et al. (2021) | EGM2008 geoid of the Raster product, conversion grid to NGF-IGN69, FES load-tide model | – |
| JPL product descriptions (PIXC D-56411, Raster) | Variable names and meaning, quality flags, applied and non-applied corrections | – |

## 2. SWOT measurement (upstream, computed by JPL)

The KaRIn interferometer measures the phase difference between two antennas separated by a baseline
$B = 10$ m:

$$\Phi = \frac{2\pi}{\lambda}\,B\,\sin(\theta-\alpha), \qquad h = H - \rho\cos\theta$$

$\lambda \approx 8.6$ mm (Ka band), $\theta$ look angle, $\alpha$ roll, $\rho$ range, $H$ satellite altitude.
The chain reads the ellipsoidal height `height` (PIXC) or `wse` (Raster) directly. Height noise grows near
nadir, hence the exclusion of 0–3 km (PIXC) and 0–10 km (Raster) from the ground track.

## 3. Corrections and datums (`pixc`, `datum`, `tide`)

**(1) Geophysical tides.** Reported in the PIXC but not applied. They are removed to obtain a crust-fixed
height, comparable with tide gauges and LiDAR:

$$h_c = h - T_\text{solid} - T_\text{load,FES} - T_\text{pole}$$

**(2) NGF-IGN69 altitude.**

$$H_\text{PIXC} = h_c - N_\text{RAF20}, \qquad H_\text{Raster} = \texttt{wse} + N_\text{EGM2008} - N_\text{RAF20}$$

$N_\text{EGM2008} - N_\text{RAF20} \approx 0.64$ m at Arcachon.

**(3) REFMAR tide gauges.** Chart datum (CD) to IGN69, then linear interpolation at the illumination time
$t_s$, never across a gap longer than 15 min:

$$\eta_\text{IGN69}(t) = \eta_\text{CD}(t) + z_\text{CD}, \qquad z_\text{CD}(\text{Eyrac}) = -1.98\ \text{m}$$

**(4) Series quality control** (rejected if any criterion holds):

$$|\eta - \mathrm{med}_{11\,\text{min}}(\eta)| > 0.3\ \text{m} \quad\text{(spike)}, \qquad
|\eta - \mathrm{med}_{61\,\text{min}}(\eta)| > 1\ \text{m} \quad\text{(burst)}$$

plus frozen plateaus ($\ge 20$ identical values), isolated values and values more than 1 m beyond the
0.1 and 99.9 % quantiles.

## 4. Axis 1: intertidal topography of Arcachon Bay (`gridding`, `intertidal`, `sentinel2`)

**(5) Robust 50 m cell aggregation** ($h_i$: PIXC points of cell $c$):

$$\tilde z_c = \mathrm{med}\{h_i\}, \qquad \mathrm{NMAD}_c = 1.4826\cdot\mathrm{med}\,|h_i - \tilde z_c|$$

**(6) Emergence test.** The cell is exposed if

$$\tilde z_c > \eta + \max\!\left(m;\ k\,\frac{\mathrm{NMAD}_c}{\sqrt{n_c}}\right), \qquad k = 2,\ m = 0.30\ \text{m}$$

The exact standard error of the median of a normal law is $\sqrt{\pi/2}\,\sigma/\sqrt n \approx 1.25\,\sigma/\sqrt n$.
The term $\mathrm{NMAD}/\sqrt n$ slightly underestimates it; the factor $k = 2$ and the floor $m$ (water-level
uncertainty, gauge-to-lagoon difference) compensate.

**(7) SWOT DEM, method (a).** Median over low-tide passes $p$ ($\eta_p < 0$ m IGN69) where the cell is exposed:

$$Z_c = \mathrm{med}_p\,\{\tilde z_{c,p}\}$$

**(8) Sentinel-2 water mask.** Bands B3 (green) and B8 (near infrared):

$$\mathrm{NDWI} = \frac{G - NIR}{G + NIR}$$

Per-scene Otsu threshold $\tau^*$, bounded to $[-0.15;\ 0.25]$:

$$\tau^* = \arg\max_\tau\ \omega_0(\tau)\,\omega_1(\tau)\,[\mu_0(\tau) - \mu_1(\tau)]^2$$

Clouds and shadows are masked with the SCL layer.

**(9) Waterlines, method (b).** For each 10 m pixel, with $\eta_j$ the Eyrac level at scene $j$:

$$z^* = \arg\min_z\ \Big[\#\{j : \text{wet}_j \wedge \eta_j < z\} + \#\{j : \text{dry}_j \wedge \eta_j > z\}\Big]$$

$z^*$ is set halfway between the two sorted levels bounding the optimal split. The pixel is rejected if
more than 15 % of its observations remain misclassified.

**(10) Inundation frequency calibrated by SWOT, method (c).**

$$f = \frac{n_\text{wet}}{n_\text{valid}}, \qquad Z = \hat g(f), \qquad
\hat g = \arg\min_{g\ \text{decreasing}} \sum_c \big(Z^\text{SWOT}_c - g(f_c)\big)^2$$

$\hat g$ is learnt on the 50 m cells where the SWOT DEM exists, then applied at 10 m. No tide gauge is used.

## 5. Axis 2: water levels and slopes of the Gironde estuary (`estuary`)

**(11) Raster pixel selection**: $\texttt{wse\_qual} \le 1$, water fraction $\ge 0.5$, at least 10 PIXC
samples, dark-water fraction $< 0.5$, 10–60 km from the ground track, $\le 6$ km from the estuary axis.

**(12) Along-channel profile.** Each pixel gets a curvilinear abscissa $s$ (km from the mouth). For each
2 km reach, median and NMAD are computed after rejecting values such that

$$|H - \mathrm{med}| > \max(0.5\ \text{m};\ 3\,\mathrm{NMAD})$$

**(13) Water-level validation.** SWOT median within 3 km of each gauge, compared with $\eta_\text{IGN69}(t_s)$
at the same time (768 match-ups at 6 gauges).

**(14) Water-surface slope** (Theil–Sen), over a gauge-bounded reach of at least 30 km:

$$\beta = \mathrm{med}_{i<j}\ \frac{H_j - H_i}{s_j - s_i}$$

compared with the slope between gauges, interpolated over the same reach:

$$\beta_g = \frac{\eta_B - \eta_A}{s_B - s_A}$$

## 6. Validation statistics (`stats`)

**(15)** With $d = Z_\text{estimate} - Z_\text{reference}$:

$$\text{bias} = \bar d,\quad \sigma = \sqrt{\overline{(d-\bar d)^2}},\quad
\mathrm{RMSE} = \sqrt{\overline{d^2}},\quad \mathrm{NMAD} = 1.4826\cdot\mathrm{med}\,|d - \mathrm{med}\,d|$$

plus Pearson's $r$ and errors broken down by elevation class, sub-cell relief and cross-track distance.
Because errors are heavy-tailed (channel banks, dykes, salt marshes), median and NMAD describe the typical
case, and RMSE the extremes.

## 7. Extensions: uncertainties, filtering, second reference, time series, bathymetry

Modules `uncertainty`, `litto3d`, `bathymetry`; scripts `13` to `16`.

**(16) PIXC pixel uncertainty** (PIXC product description). Interferometric phase noise propagated to
height:

$$\sigma_h = \left|\frac{\partial h}{\partial \phi}\right| \sigma_\phi
\qquad(\texttt{dheight\_dphase} \times \texttt{phase\_noise\_std})$$

**(17) Uncertainty of a cell median.** For $n$ pixels assumed independent, with the asymptotic
efficiency $2/\pi$ of the Gaussian median:

$$\sigma_c = \sqrt{\frac{\pi}{2}}\sqrt{\frac{\overline{\sigma_h^2}}{n}}$$

For the Raster, $\sigma_h$ is replaced by `wse_uncert`.

**(18) Calibration of the uncertainty.** The median bias (datum) is removed, then the errors are
grouped by class of predicted $\sigma$. Non-negative least squares, weighted by the class counts, then
fit:

$$\sigma_\text{obs}^2 = (a\,\sigma)^2 + b^2$$

The factor $a$ corrects the scale of the predicted noise. The floor $b$ gathers the errors the
prediction ignores: geolocation, classification, sub-cell relief, layover, spatial correlations. The
result is checked with the normalised errors $z = e/\sigma$, whose expected distribution is 68, 95 and
99.7 % below 1, 2 and 3.

**(19) Uncertainty of the multi-pass DEM.** The floor is assumed systematic for a given cell (it does
not average out). For $k$ passes:

$$\sigma_\text{DEM} = \sqrt{\frac{\pi}{2}\,\frac{\overline{(a\sigma)^2}}{k} + b^2}$$

If the floor were instead independent from pass to pass, it would enter the average. Both hypotheses
are tested.

**(20) Filtered DEM variant.** A fixed rule, identical for all sites: a pass $p$ is kept for cell $c$
only if $\sigma_{c,p} \le 0.3$ m. The cell is kept only if the water fraction of the PIXC
classification, taken as a median over its emerged passes, is at least 0.5 (wet, Ka-bright mud).

**(21) Consensus reference.** Only the cells where both LiDAR surveys agree are kept:

$$|Z_\text{LiDAR HD} - Z_\text{Litto3D}| < 0.5 \text{ m},\qquad
Z_\text{ref} = \tfrac12(Z_\text{LiDAR HD} + Z_\text{Litto3D})$$

This criterion removes water at the time of either flight and changes that occurred between the
surveys.

**(22) Change between two periods.** With $D = Z_2 - Z_1$, $\sigma_D = \sqrt{\sigma_1^2 + \sigma_2^2}$ is
computed from the random part ($a\sigma$) alone: the systematic floor cancels in the difference. A cell
changes significantly if $|D| > z_{95}\,\sigma_D$. The threshold $z_{95}$ is the 95th percentile of
$|D|/\sigma_D$ obtained by comparing two random halves of a single period (null test, 20 draws). The
median change of the domain is given with a 1-km block-bootstrap confidence interval.

**(23) Sentinel-2 bathymetry calibrated by SWOT.** Two log-ratio indices are used: blue/green (Stumpf
et al., 2003) and green/red (Caballero & Stumpf, 2020, for turbid shallow water), with $n = 1000$:

$$p = \frac{\ln(n R_{b_1})}{\ln(n R_{b_2})},\qquad d = m_1 p - m_0$$

The calibration depths come from SWOT alone. On a scene near high water, with level $\eta$, the depth
of a submerged intertidal cell is $d = \eta - Z_\text{SWOT}$ (filtered DEM, $d \ge 0.3$ m). The
coefficients $m_1$ and $m_0$ are fitted by Theil–Sen. The index kept is the one best correlated with
these SWOT depths, without using any survey. The estimated elevation, $Z = \eta - d$, is validated
against Litto3D in the subtidal zone that SWOT cannot see. The same method is applied with a
calibration on Litto3D, which serves as a benchmark to separate the optical limit from the calibration
limit.

## 8. References

1. Fu, L.-L., Pavelsky, T., Cretaux, J.-F., Morrow, R., Farrar, J. T., Vaze, P., et al. (2024). The Surface
   Water and Ocean Topography Mission: A breakthrough in radar remote sensing of the ocean and land surface
   water. *Geophysical Research Letters*, 51(4), e2023GL107652. https://doi.org/10.1029/2023GL107652
2. Salameh, E., Desroches, D., Deloffre, J., Fjørtoft, R., Mendoza, E. T., Turki, I., et al. (2024).
   Evaluating SWOT's interferometric capabilities for mapping intertidal topography. *Remote Sensing of
   Environment*, 314, 114401. https://doi.org/10.1016/j.rse.2024.114401
3. Sun, M., Feng, W., Wang, X., Xu, N., Peng, F., Chen, X., et al. (2025). Deriving intertidal topography
   from SWOT data and Sentinel-2 data. *Geophysical Research Letters*, 52(21), e2025GL117329.
   https://doi.org/10.1029/2025GL117329
4. Mason, D. C., Davenport, I. J., Robinson, G. J., Flather, R. A., & McCartney, B. S. (1995). Construction
   of an inter-tidal digital elevation model by the "water-line" method. *Geophysical Research Letters*,
   22(23), 3187–3190. https://doi.org/10.1029/95GL03168
5. McFeeters, S. K. (1996). The use of the Normalized Difference Water Index (NDWI) in the delineation of
   open water features. *International Journal of Remote Sensing*, 17(7), 1425–1432.
   https://doi.org/10.1080/01431169608948714
6. Otsu, N. (1979). A threshold selection method from gray-level histograms. *IEEE Transactions on
   Systems, Man, and Cybernetics*, 9(1), 62–66. https://doi.org/10.1109/TSMC.1979.4310076
7. Höhle, J., & Höhle, M. (2009). Accuracy assessment of digital elevation models by means of robust
   statistical methods. *ISPRS Journal of Photogrammetry and Remote Sensing*, 64(4), 398–406.
   https://doi.org/10.1016/j.isprsjprs.2009.02.003
8. Theil, H. (1950). A rank-invariant method of linear and polynomial regression analysis, I, II, III.
   *Proceedings of the Koninklijke Nederlandse Akademie van Wetenschappen*, 53, 386–392, 521–525,
   1397–1412.
9. Sen, P. K. (1968). Estimates of the regression coefficient based on Kendall's tau. *Journal of the
   American Statistical Association*, 63(324), 1379–1389. https://doi.org/10.1080/01621459.1968.10480934
10. Barlow, R. E., Bartholomew, D. J., Bremner, J. M., & Brunk, H. D. (1972). *Statistical Inference under
    Order Restrictions*. Wiley.
11. Pavlis, N. K., Holmes, S. A., Kenyon, S. C., & Factor, J. K. (2012). The development and evaluation of
    the Earth Gravitational Model 2008 (EGM2008). *Journal of Geophysical Research: Solid Earth*, 117,
    B04406. https://doi.org/10.1029/2011JB008916
12. Lyard, F. H., Allain, D. J., Cancet, M., Carrère, L., & Picot, N. (2021). FES2014 global ocean tide
    atlas: design and performance. *Ocean Science*, 17(3), 615–649. https://doi.org/10.5194/os-17-615-2021
13. IGN. RAF20 height-conversion grid (RGF93 ellipsoid to NGF-IGN69). IGN Géoplateforme.
14. JPL / CNES. *SWOT Product Description: Level 2 KaRIn High Rate Water Mask Pixel Cloud Product
    (L2_HR_PIXC)*, JPL D-56411. PO.DAAC.
15. JPL / CNES. *SWOT Product Description: Level 2 KaRIn High Rate Raster Product (L2_HR_Raster)*. PO.DAAC.
16. Stumpf, R. P., Holderied, K., & Sinclair, M. (2003). Determination of water depth with high-resolution
    satellite imagery over variable bottom types. *Limnology and Oceanography*, 48(1, part 2), 547–556.
    https://doi.org/10.4319/lo.2003.48.1_part_2.0547
17. Caballero, I., & Stumpf, R. P. (2020). Towards routine mapping of shallow bathymetry in environments
    with variable turbidity: contribution of Sentinel-2A/B satellites mission. *Remote Sensing*, 12(3),
    451. https://doi.org/10.3390/rs12030451
18. SHOM, IGN (2022). Litto3D® Nouvelle-Aquitaine 2020–2022. https://doi.org/10.17183/LITTO3D_NAQ_2020_2022
19. SHOM, IGN (2014). Litto3D® Finistère 2014. SHOM catalogue record BATHYMETRIE_LITTO3D_FINISTR_2014.
