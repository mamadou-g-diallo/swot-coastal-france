# Architecture de la chaîne de traitement

*[English version](../architecture.md)*

![Schéma](../../results/figures/architecture_fr.png)

La chaîne va de la recherche des acquisitions jusqu'au poster. Chaque bloc est un module du paquet
`swot_coastal`, appelé par un script numéroté de `scripts/`. Les données lourdes sont rangées dans
`$SWOT_COASTAL_DATA`, hors de Git. Les identifiants Earthdata restent dans `~/.netrc`.

## 1. Accès et sélection des données (`granules`, `opendap`)

| Choix | Justification |
|---|---|
| Recherche CMR via `earthaccess` (`scripts/01_inventory.py`) | Point d'accès officiel de la NASA. La recherche part du 26/07/2023 pour exclure l'orbite d'étalonnage à 1 jour. |
| Une granule par acquisition (`best_granules`) | Une même acquisition est archivée plusieurs fois (traitement direct `PI*`, retraitement `PG*`, compteurs de production). On garde la version la plus récente et, à version égale, le retraitement. |
| Sous-ensemble côté serveur par OPeNDAP/Hyrax (`opendap.subset_pixc`) | Une tuile PIXC pèse environ 0,9 Go, et le site n'en occupe que quelques pour cent. On lit un échantillon de latitudes une valeur sur 200, puis on demande seulement 13 variables sur la plage d'indices utile. Chaque acquisition donne un fichier Parquet de 20 à 75 Mo, au lieu d'une granule de 0,9 Go. La méthode a aussi contourné une panne du serveur de téléchargement de PO.DAAC (erreur HTTP 502) survenue pendant l'étude. |
| Choix des tuiles | La passe 348 survole Arcachon dans sa demi-fauchée droite (076R, à 3–22 km de la trace au sol). Les tuiles 075R et 076L ne frôlent la baie qu'au nadir, elles sont écartées. La passe 113 la survole dans sa demi-fauchée gauche (233L). Sur la Gironde, les passes 042, 113, 348 et 419 sont couvertes par le **Raster 100 m** (tuiles 037F, 038F, 117F et 118F). |
| PIXC pour l'estran, Raster pour l'estuaire | L'estran a besoin de la résolution native, quelques dizaines de mètres, et des hauteurs des surfaces émergées. Le Raster n'agrège que l'eau. Pour l'estuaire, le Raster 100 m suffit et applique déjà les corrections. |

## 2. Qualité et corrections (`quality`, `pixc`, `datum`)

* **Drapeaux qualité.** Les bits de `geolocation_qual` sont décodés d'après leurs noms (`flag_meanings`).
  On rejette les bits *bad*, *degraded*, *missing* et `large_karin_gap`. Les bits *suspect* sont conservés.
* **Classification.** L'eau sombre (classe 5) est exclue : son interférogramme est trop bruité. Sur
  l'estran, les autres classes sont gardées. Les vasières émergées, humides et brillantes en bande Ka,
  sont souvent classées « eau ». Ce sont pourtant elles qui portent l'information topographique.
* **Géométrie.** Distance à la trace au sol (`cross_track`) de 3 à 64 km pour le PIXC et de 10 à 60 km
  pour le Raster. La précision KaRIn se dégrade près du nadir. L'erreur est ensuite tabulée selon cette
  distance.
* **`sig0`, couverture de glace, sous-couche sombre.** `sig0` et `dark_frac` sont lus. On ne garde que
  les pixels Raster dont `dark_frac` est inférieur à 0,5. Les drapeaux de glace (`ice_clim_flag`,
  `ice_dyn_flag`) n'ont pas d'objet sur ces sites tempérés : ils sont documentés mais non bloquants.
* **Corrections.** Dans le PIXC, `height` intègre déjà les corrections de troposphère sèche et humide,
  d'ionosphère et d'étalonnage aux croisements (*crossover*). Les marées solide, de charge (FES) et
  polaire, elles, ne sont pas appliquées. On les retire pour obtenir des hauteurs liées à la croûte,
  comparables aux marégraphes et au LiDAR :
  `h_corr = height − solid_earth_tide − load_tide_fes − pole_tide`.
  Dans le Raster, `wse` est déjà corrigé de ces marées, mais il est rapporté au géoïde EGM2008.
* **Référentiel vertical.** Altitudes NGF-IGN69 obtenues avec la grille IGN **RAF20** :
  `H = h − N_RAF20` (PIXC) et `H = wse + geoid − N_RAF20` (Raster). L'écart entre EGM2008 et RAF20
  vaut environ 0,64 m à Arcachon, il ne peut donc pas être négligé.

## 3. Attribution de la marée (`tide`)

Les séries REFMAR à la minute (SHOM, source 1) sont téléchargées mois par mois et mises en cache. Un
filtre retire les pics : écart de plus de 0,3 m à la médiane glissante sur 11 minutes. Les hauteurs
passent du zéro hydrographique à l'IGN69 grâce au rattachement publié par le SHOM (`zh_ref`). Pour
chaque passage, on calcule :

* le niveau au temps d'illumination, par interpolation linéaire, sans interpoler à travers une lacune
  de plus de 15 minutes ;
* la phase de la marée : montante ou descendante, et position entre la basse mer et la pleine mer
  locales.

Bassens et Bordeaux ne publient pas de rattachement à l'IGN69 : ces deux marégraphes sont écartés.

## 4. Reconstruction de l'estran (`intertidal`)

1. **Hauteurs interférométriques directes**, d'après Salameh et al. (2024). Les hauteurs PIXC sont
   agrégées par médiane sur une grille de 50 m, avec la NMAD et l'effectif de chaque cellule. Une
   cellule est jugée émergée si sa hauteur dépasse le niveau d'eau de `max(0,30 m, 2·NMAD/√n)`. On ne
   garde que les passages dont le niveau à Eyrac est sous 0 m IGN69 : à marée basse, la surface
   émergée contient toutes celles des marées plus hautes. Le MNT est la médiane des hauteurs émergées.
2. **Ligne d'eau Sentinel-2 et marégraphe.** Pour chaque pixel de 10 m, on cherche le niveau qui
   sépare le mieux ses observations mouillées de ses observations sèches (masque NDWI avec seuil
   d'Otsu, masque nuages SCL). Les pixels qui contredisent ce niveau dans plus de 15 % des
   observations sont rejetés.
3. **Fréquence d'immersion Sentinel-2 calibrée par SWOT**, dans l'esprit de Sun et al. (2025). On
   apprend une relation monotone (régression isotone décroissante) entre la fréquence d'immersion et
   l'altitude, sur les cellules de 50 m où le MNT SWOT existe. On l'applique ensuite à 10 m. Cette
   méthode **n'a pas besoin de marégraphe**.

## 5. Validation (`stats`, `reference`)

* **Référence.** MNT LiDAR HD de l'IGN, lu au format brut (`image/x-bil;bits=32`) sur le service
  WMS-R de la Géoplateforme. Il est lu à 2 m, puis moyenné à 10 m et à 50 m. Les surfaces en eau au
  moment du vol LiDAR (cellules plates, écart-type inférieur à 2 cm, sous -0,9 m) sont masquées.
* **Domaine.** L'intérieur de la lagune, entre -1,0 m (au-dessus de l'eau du vol LiDAR) et +2,9 m (plus
  haute mer astronomique). Les plages océaniques, la flèche du Cap Ferret et les bancs de la passe sont
  exclus : la houle et l'hydrodynamique de la passe y découplent le niveau d'eau de celui d'Eyrac.
* **Statistiques.** Biais, médiane, écart-type, RMSE, NMAD (`1,4826 · médiane|d − médiane(d)|`),
  erreur absolue moyenne, 95e centile des erreurs absolues et r de Pearson. Les erreurs sont aussi
  ventilées par classe d'altitude, par distance à la trace au sol et par hauteur au-dessus de l'eau.
  Les résultats comprennent aussi des profils et des cartes d'écart.

## 6. Estuaire (`estuary`)

L'axe du chenal va de l'embouchure jusqu'à Bordeaux. Chaque pixel reçoit une abscisse curviligne `s`
et une distance à l'axe. Les profils sont des médianes par tronçon de 2 km. Une valeur est rejetée si
elle s'écarte de la médiane de son tronçon de plus de `max(0,5 m, 3 NMAD)`. La pente est obtenue par
moindres carrés. La validation compare la médiane SWOT dans un rayon de 3 km autour de chaque
marégraphe au niveau du marégraphe au même instant. La pente SWOT est aussi comparée à la pente entre
marégraphes, calculée sur la même portion d'estuaire.

## 7. Exécution reprenable

* Chaque étape longue écrit un état JSON (`$SWOT_COASTAL_DATA/logs/*.json`) et des fichiers `.part`
  renommés à la fin. Une étape relancée reprend donc là où elle s'était arrêtée.
* `scripts/run_service.sh` lance une étape comme service transitoire `systemd --user`, avec mémoire
  plafonnée (`MemoryMax`) et `OOMScoreAdjust=900`. Un manque de mémoire tue alors l'étape et pas la
  session. La progression (`i/N`, temps écoulé et restant) est écrite dans
  `$SWOT_COASTAL_DATA/logs/<unité>.log`.
* Les figures et le poster sont générés uniquement à partir des tables de `results/tables` et des
  grilles de résultats.

## Extensions (décembre 2026)

| Module / script | Rôle |
|---|---|
| `pixc.height_uncertainty`, `uncertainty` (`13_uncertainty.py`) | σ par pixel (`dheight_dphase × phase_noise_std`, variable ajoutée à l'extraction OPeNDAP), σ de la médiane d'une cellule, tables de fiabilité, ajustement σ_obs² = (aσ)² + b², erreurs normalisées, filtrage par σ et médiane pondérée. |
| `11_axis1_dem.py` (variante filtrée) | Règle fixe pour tous les sites : σ ≤ 0,3 m par passage, cellule classée « eau » par le PIXC dans la majorité des passages ; écarte les cellules rocheuses ou terrestres et le repliement des versants voisins. |
| `litto3d` (`07_fetch_litto3d.py`, `15_second_reference.py`) | Paquets Litto3D ouverts du service INSPIRE du SHOM (téléchargement reprenable, contrôle MD5, extraction 7z du MNT 1 m, agrégation à 10 m, archives supprimées) ; référence consensus là où LiDAR HD et Litto3D concordent à 0,5 m près. |
| `16_temporal.py` | MNT par période à nombre égal de passages, test nul (moitiés tirées au hasard), seuil de détection empirique, bootstrap par blocs de 1 km du changement médian. |
| `bathymetry`, `sentinel2.read_reflectance` (`14_sdb.py`) | Bathymétrie log-ratio Stumpf (bleu/vert) et Caballero–Stumpf (vert/rouge) étalonnée sur les profondeurs SWOT de l'estran à marée haute ; étalonnage de référence sur Litto3D. |
| `33_production.py`, `34_figures_extensions.py`, `35_values_extensions.py` | Coûts et volumes mesurés, figures et valeurs LaTeX des extensions. |
| `config/sites.yaml` (`brest`) | Second site de l'axe 1 : rade de Brest, passes 070/169/376/475, marégraphe REFMAR 3 (Brest). |
