# Annexe : méthodes, équations et références

Cette annexe rassemble toutes les équations de la chaîne `swot_coastal` et indique, pour chacune, la
référence dont elle est tirée et le module qui la met en œuvre. Les valeurs numériques des seuils sont
celles de `config/sites.yaml` et des scripts `10` à `20`.

## 1. Sources de la démarche

| Référence | Ce qui en est repris | Ce qui diffère ici |
|---|---|---|
| Fu et al. (2024) | Principe de la mission, produits HR (PIXC, Raster), échantillonnage de 21 jours | – |
| Salameh et al. (2024) | Idée de l'**axe 1 (a)** : les hauteurs PIXC des estrans émergés, acquises à marée basse, donnent la topographie, validée par LiDAR | Leur validation repose sur des LiDAR aéroporté et par drone ; ici, bassin d'Arcachon, LiDAR HD de l'IGN, sélection des passages par le marégraphe d'Eyrac |
| Sun et al. (2025) | Idée de l'**axe 1 (c)** : associer SWOT et Sentinel-2 pour un MNT à 10 m **sans marégraphe** | Sun et al. isolent les points de l'estran par DBSCAN et valident avec ICESat-2 (RMSE 0,24 m en multi-cycle). Ici, la fréquence d'immersion Sentinel-2 est convertie en altitude par une régression isotone calibrée sur le MNT SWOT, et la validation se fait avec le LiDAR HD |
| Mason et al. (1995) | **Axe 1 (b)** : méthode des lignes d'eau, chaque contour d'eau daté par la marée est une isoligne | Formulation par pixel (minimisation des erreurs de classement) au lieu du suivi de contours |
| McFeeters (1996), Otsu (1979) | Indice NDWI et seuil automatique par scène | – |
| Höhle et Höhle (2009) | Statistiques robustes de validation des MNT (médiane, NMAD) | – |
| Theil (1950), Sen (1968) | Pente robuste des profils de l'**axe 2** | – |
| Barlow et al. (1972) | Régression isotone (axe 1 c) | – |
| Pavlis et al. (2012), IGN RAF20, Lyard et al. (2021) | Géoïde EGM2008 du produit Raster, grille de conversion vers NGF-IGN69, modèle de marée de charge FES | – |
| Documents produits du JPL (PIXC D-56411, Raster) | Noms et sens des variables, drapeaux de qualité, corrections appliquées ou non | – |

## 2. Mesure SWOT (en amont, calculée par le JPL)

L'interféromètre KaRIn mesure le déphasage entre deux antennes séparées par une base $B = 10$ m :

$$\Phi = \frac{2\pi}{\lambda}\,B\,\sin(\theta-\alpha), \qquad h = H - \rho\cos\theta$$

$\lambda \approx 8{,}6$ mm (bande Ka), $\theta$ angle de visée, $\alpha$ roulis, $\rho$ distance, $H$ altitude
du satellite. La chaîne lit directement la hauteur ellipsoïdale `height` (PIXC) ou `wse` (Raster).
Le bruit de hauteur augmente près du nadir, d'où l'exclusion des bandes de 0 à 3 km (PIXC) et de 0 à 10 km
(Raster) depuis la trace au sol.

## 3. Corrections et référentiels (`pixc`, `datum`, `tide`)

**(1) Marées géophysiques.** Elles sont fournies dans le PIXC mais pas appliquées. On les retire pour
obtenir une hauteur liée à la croûte, comparable aux marégraphes et au LiDAR :

$$h_c = h - T_\text{solide} - T_\text{charge,FES} - T_\text{polaire}$$

**(2) Altitude NGF-IGN69.**

$$H_\text{PIXC} = h_c - N_\text{RAF20}, \qquad H_\text{Raster} = \texttt{wse} + N_\text{EGM2008} - N_\text{RAF20}$$

$N_\text{EGM2008} - N_\text{RAF20} \approx 0{,}64$ m à Arcachon.

**(3) Marégraphes REFMAR.** Passage du zéro hydrographique (ZH) à l'IGN69, puis interpolation linéaire au
temps d'illumination $t_s$, sans traverser de lacune de plus de 15 min :

$$\eta_\text{IGN69}(t) = \eta_\text{ZH}(t) + z_\text{ZH}, \qquad z_\text{ZH}(\text{Eyrac}) = -1{,}98\ \text{m}$$

**(4) Contrôle qualité des séries** (rejet si l'un des critères est vrai) :

$$|\eta - \mathrm{med}_{11\,\text{min}}(\eta)| > 0{,}3\ \text{m} \quad\text{(pic)}, \qquad
|\eta - \mathrm{med}_{61\,\text{min}}(\eta)| > 1\ \text{m} \quad\text{(salve)}$$

plus les paliers figés ($\ge 20$ valeurs identiques), les valeurs isolées et les valeurs à plus de 1 m
des quantiles 0,1 et 99,9 %.

## 4. Axe 1 : topographie de l'estran d'Arcachon (`gridding`, `intertidal`, `sentinel2`)

**(5) Agrégation robuste par cellule de 50 m** ($h_i$ : points PIXC de la cellule $c$) :

$$\tilde z_c = \mathrm{med}\{h_i\}, \qquad \mathrm{NMAD}_c = 1{,}4826\cdot\mathrm{med}\,|h_i - \tilde z_c|$$

**(6) Test d'émergence.** La cellule est émergée si

$$\tilde z_c > \eta + \max\!\left(m;\ k\,\frac{\mathrm{NMAD}_c}{\sqrt{n_c}}\right), \qquad k = 2,\ m = 0{,}30\ \text{m}$$

L'erreur-type exacte de la médiane d'une loi normale vaut $\sqrt{\pi/2}\,\sigma/\sqrt n \approx 1{,}25\,\sigma/\sqrt n$.
Le terme $\mathrm{NMAD}/\sqrt n$ la sous-estime légèrement, ce que compensent le facteur $k = 2$ et le
plancher $m$ (incertitude du niveau d'eau, écart entre le marégraphe et la lagune).

**(7) MNT SWOT, méthode (a).** Médiane sur les passages $p$ de marée basse ($\eta_p < 0$ m IGN69) où la
cellule est émergée :

$$Z_c = \mathrm{med}_p\,\{\tilde z_{c,p}\}$$

**(8) Masque d'eau Sentinel-2.** Bandes B3 (vert) et B8 (proche infrarouge) :

$$\mathrm{NDWI} = \frac{G - NIR}{G + NIR}$$

Seuil d'Otsu $\tau^*$ par scène, borné à $[-0{,}15;\ 0{,}25]$ :

$$\tau^* = \arg\max_\tau\ \omega_0(\tau)\,\omega_1(\tau)\,[\mu_0(\tau) - \mu_1(\tau)]^2$$

Les nuages et les ombres sont masqués avec la couche SCL.

**(9) Lignes d'eau, méthode (b).** Pour chaque pixel de 10 m, avec $\eta_j$ le niveau à Eyrac lors de la
scène $j$ :

$$z^* = \arg\min_z\ \Big[\#\{j : \text{mouillé}_j \wedge \eta_j < z\} + \#\{j : \text{sec}_j \wedge \eta_j > z\}\Big]$$

$z^*$ est placé au milieu des deux niveaux triés qui encadrent la coupure optimale. Le pixel est rejeté si
plus de 15 % des observations restent mal classées.

**(10) Fréquence d'immersion calibrée par SWOT, méthode (c).**

$$f = \frac{n_\text{mouillé}}{n_\text{valide}}, \qquad Z = \hat g(f), \qquad
\hat g = \arg\min_{g\ \text{décroissante}} \sum_c \big(Z^\text{SWOT}_c - g(f_c)\big)^2$$

$\hat g$ est apprise sur les cellules de 50 m où le MNT SWOT existe, puis appliquée à 10 m. Aucun
marégraphe n'intervient.

## 5. Axe 2 : niveaux et pentes de l'estuaire de la Gironde (`estuary`)

**(11) Sélection des pixels Raster** : $\texttt{wse\_qual} \le 1$, fraction d'eau $\ge 0{,}5$,
au moins 10 échantillons PIXC, fraction d'eau sombre $< 0{,}5$, distance à la trace de 10 à 60 km,
distance à l'axe de l'estuaire $\le 6$ km.

**(12) Profil le long du chenal.** Chaque pixel reçoit une abscisse curviligne $s$ (km depuis
l'embouchure). Pour chaque tronçon de 2 km, on calcule la médiane et la NMAD, après rejet des valeurs
telles que

$$|H - \mathrm{med}| > \max(0{,}5\ \text{m};\ 3\,\mathrm{NMAD})$$

**(13) Validation des niveaux.** Médiane SWOT à moins de 3 km de chaque marégraphe, comparée à
$\eta_\text{IGN69}(t_s)$ au même instant (768 couples sur 6 marégraphes).

**(14) Pente de la surface de l'eau** (Theil–Sen), sur un tronçon encadré par des marégraphes d'au moins
30 km :

$$\beta = \mathrm{med}_{i<j}\ \frac{H_j - H_i}{s_j - s_i}$$

comparée à la pente entre marégraphes, interpolée sur le même tronçon :

$$\beta_g = \frac{\eta_B - \eta_A}{s_B - s_A}$$

## 6. Statistiques de validation (`stats`)

**(15)** Avec $d = Z_\text{estimé} - Z_\text{référence}$ :

$$\text{biais} = \bar d,\quad \sigma = \sqrt{\overline{(d-\bar d)^2}},\quad
\mathrm{RMSE} = \sqrt{\overline{d^2}},\quad \mathrm{NMAD} = 1{,}4826\cdot\mathrm{med}\,|d - \mathrm{med}\,d|$$

plus le coefficient $r$ de Pearson et les erreurs ventilées par classe d'altitude, par relief interne à
la cellule et par distance à la trace. Comme les erreurs ont des queues lourdes (berges de chenaux,
digues, prés salés), la médiane et la NMAD décrivent le cas typique, et le RMSE les cas extrêmes.

## 7. Références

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
13. IGN. Grille de conversion altimétrique RAF20 (ellipsoïde RGF93 vers NGF-IGN69). Géoplateforme de l'IGN.
14. JPL / CNES. *SWOT Product Description: Level 2 KaRIn High Rate Water Mask Pixel Cloud Product
    (L2_HR_PIXC)*, JPL D-56411. PO.DAAC.
15. JPL / CNES. *SWOT Product Description: Level 2 KaRIn High Rate Raster Product (L2_HR_Raster)*. PO.DAAC.
