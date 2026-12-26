# Trous noirs et accélération de l’Univers

**Miguel Canada · Édition 3 · 26 décembre 2026 · Travaux exploratoires sans évaluation par les pairs**

La matière pourrait-elle libérer de l’espace-temps en s’effondrant ? Nous testons les conséquences de cette idée sur l’expansion, le sens du transfert d’énergie et la quantité de matière nécessaire.

[Lire le mémoire en français, 23 pages](Audit-cosmologie-v2.pdf) · [Cosmology paper](Cosmology.pdf) · [Elasticity paper](Elasticity.pdf) · [Methods and data](Research-v2.md)

## Le résultat principal

En imposant un transfert de la matière vers le vide, le modèle demande **4,12 fois la masse des étoiles formées depuis z = 2,33** avec le calendrier et l’étalonnage choisis. Même une conversion totale des étoiles formées durant cette période couvrirait environ 24 % du besoin. Ce calcul compare deux masses sur la même période. Il ne mesure pas ce que les trous noirs ont avalé.

![Masse requise divisée par la masse formée sur chaque période](Bilan.png)

## Ce que disent les distances

| Modèle | χ² supernovæ | χ² BAO | χ² total |
|---|---:|---:|---:|
| ΛCDM plat | 39,300 | 10,271 | 49,572 |
| Formation stellaire et réponse libre | 39,906 | 9,061 | 48,967 |
| Même famille, transfert à sens unique | 39,397 | 11,965 | 51,362 |

Les totaux sont arrondis après addition. Avec un paramètre de plus, le modèle libre a un ΔAIC de +1,395 par rapport à ΛCDM. Les données utilisées ne justifient pas de préférer cette extension.

![Densité et sens du transfert reconstruits pour l’ajustement libre](Reconstruction.png)

Dans une interprétation en relativité générale avec matière sans pression et vide, le transfert change de sens vers z = 1,10 pour la courbe libre. Le temps avance de droite à gauche. Ce changement est déduit des hypothèses du calcul.

## Reproduire les résultats

Utiliser Python 3.12 depuis la racine du dépôt. Le premier calcul lit deux fichiers Pantheon locaux ou tente de les télécharger depuis la révision indiquée dans [supernova_v2.py](supernova_v2.py).

```bash
python -m pip install -r requirements.txt
python liaison.py
python response.py
python noyaux.py
python elasticity.py
```

- [liaison.py](liaison.py) ajuste les distances et appelle [constraint.py](constraint.py) pour vérifier le sens du transfert.
- [response.py](response.py) utilise les paramètres publiés en dur. Une modification des ajustements exige de les reporter dans ce fichier.
- [noyaux.py](noyaux.py) teste des énergies de liaison nucléaire. [elasticity.py](elasticity.py) teste une analogie mécanique indépendante. Aucun de ces calculs ne démontre la production d’espace-temps.
- Les pages 2 à 17 reprennent le bilan de conversion de la deuxième édition. Les pages 18 à 23 développent le nouveau modèle. Les noms contenant v2 sont conservés pour maintenir les liens. [Archives avant révision](https://github.com/mglcan-hash/spacetime-notes/tree/a95cd356feb7ff10d6c96a41464037381440c6e8).

## Contributions

Miguel Canada a proposé la question et les analogies. ChatGPT a formulé les modèles, effectué les calculs et rédigé les documents. Les manuscrits sont ouverts à la critique scientifique. [Signaler une erreur ou proposer un test](https://github.com/mglcan-hash/spacetime-notes/issues).
