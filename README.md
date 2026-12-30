# Itinérances alpines en données

Analyse de cinq itinéraires de montagne à partir de leurs traces GPX : distance, dénivelé, étages altitudinaux, classes de pente, points d'intérêt, et une carte interactive.

**Résultat en ligne :** https://martindandoy.github.io/martin.dandoy.github.io/itinerances/

Auteur : Martin Dandoy, élève-ingénieur en génie mécanique (UTC).

## Ce que fait le projet

À partir d'un fichier GPX par itinéraire, le script calcule :

| Indicateur | Méthode |
|---|---|
| Distance | Somme des distances entre points (formule de haversine), après rééchantillonnage tous les 25 m |
| Dénivelé positif et négatif | Altitude lissée (filtre médian, puis moyenne glissante sur 125 m), variations inférieures à 5 m ignorées |
| Pente | Différence d'altitude sur une fenêtre de 100 m |
| Étages altitudinaux | Distance parcourue par tranche d'altitude : < 1 000 m, 1 000–1 600, 1 600–2 200, 2 200–2 800, > 2 800 m |
| Classes de pente | Distance par classe : descente raide, descente, quasi plat, montée, montée raide |
| Points hauts franchis | Sommets du profil avec au moins 150 m d'amplitude (scipy `find_peaks`) |
| Emprise | Aire de l'enveloppe convexe de la trace (km²) |
| Km-effort | Distance (km) + dénivelé positif (m) / 100 |
| Durée de marche estimée | Fonction de Tobler, avec un facteur 0,6 (sac chargé, terrain de montagne). C'est une estimation par un modèle. |
| Points d'intérêt | Lus dans le GPX, classés par type selon leur nom, altitude relevée sur la trace la plus proche |

## Résultats

| Itinéraire | Distance | D+ | Altitude max |
|---|---|---|---|
| Tour des Écrins | 186,3 km | 10 710 m | 2 701 m |
| GR5 Nord | 220,0 km | 12 040 m | 2 753 m |
| GR5 Sud | 202,5 km | 10 650 m | 2 662 m |
| Tour du Mont Thabor | 81,1 km | 4 580 m | 3 139 m |
| Chartreuse | 67,5 km | 4 170 m | 1 669 m |
| **Total** | **757,4 km** | **42 150 m** | **3 139 m** |

Le tableau complet est dans `data/resume_itineraires.csv`.

## Organisation du dossier

```
itinerances/
├── index.html            page interactive (carte, profils, tableaux)
├── assets/leaflet/       bibliothèque Leaflet (cartographie web)
├── code/
│   ├── analyse_gpx.py    script d'analyse
│   └── requirements.txt  dépendances Python
├── data/                 résultats (CSV) et données de la carte (itineraires.js)
│   └── gpx/              les cinq traces GPX (© Martin Dandoy)
├── figures/              graphiques (PNG)
└── README.md
```

## Reproduire l'analyse

```bash
pip install -r code/requirements.txt
python code/analyse_gpx.py data/gpx
```

Le dossier `data/gpx/` contient les cinq traces utilisées. Pour en analyser d'autres, placez un fichier `.gpx` par itinéraire dans un dossier et adaptez le dictionnaire `META` du script (nom affiché, couleur, mot-clé du nom de fichier).

## Limites

- J'ai parcouru ces cinq itinéraires. Les traces sont celles construites sur Komoot, pas des enregistrements GPS de marche. Les horodatages des fichiers ne sont pas exploitables, donc le nombre de nuits n'est pas calculé et la durée est une estimation par un modèle.
- L'altitude vient d'un modèle numérique de terrain. Le dénivelé dépend du lissage : pour le Tour des Écrins, +10 710 m avec lissage et seuil, +10 930 m en brut (environ 2 % d'écart).
- Les étages altitudinaux utilisent des bornes fixes. Dans la réalité, elles varient avec l'exposition et la latitude.
- Les types de points d'intérêt sont déduits des noms par mots-clés : quelques erreurs de classement sont possibles.

## Pistes d'amélioration

- Remplacer les tracés par de vrais enregistrements GPS (avec altitude barométrique) pour obtenir des durées et des vitesses réelles.
- Croiser les traces avec les limites des parcs nationaux et des réserves (données ouvertes) pour mesurer la part de chaque itinéraire en zone protégée.
- Ajouter l'exposition et la pente maximale sur 500 m pour caractériser la difficulté.
- Appliquer la même chaîne de traitement à des traces d'animaux équipés d'un collier GPS (longueur de pas, domaine vital, étage altitudinal fréquenté).

## Outils

Python 3 · gpxpy · numpy · pandas · scipy · matplotlib · Leaflet · fonds de carte OpenTopoMap, IGN Géoportail.

## Transparence

Script développé avec l'aide d'un assistant IA. Le code a été relu, testé et compris par l'auteur, qui peut en expliquer chaque étape.

## Droits

© 2026 Martin Dandoy. Tous droits réservés. Le code, les textes, les figures et les traces GPX sont publiés pour consultation et pour reproduire l'analyse. Toute copie, republication ou réutilisation (notamment commerciale) nécessite l'accord écrit de l'auteur. Ce dépôt n'est pas placé sous licence libre. Fonds de carte : voir les mentions dans la page.
