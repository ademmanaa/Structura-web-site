# Outil RDM simplifie

Petit site Flask pour etudier une poutre horizontale 2D avec des appuis aux
extremites et tracer les diagrammes d'effort normal N, d'effort tranchant T et
de moment flechissant M.

## Lancer le site

```text
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe app.py
```

Ouvrir ensuite `http://127.0.0.1:5000`.

## Modele et limites

- Appuis disponibles : appui simple (Ry), articulation (Rx, Ry), encastrement
  (Rx, Ry, rotation bloquee) ou aucun appui aux extremites, avec des appuis
  intermediaires facultatifs.
- Charges disponibles : force ponctuelle avec composantes Fx et Fy, moment
  ponctuel, charge repartie uniforme ou lineairement variable.
- Les charges et reactions sont exprimees en N, N.m et N/m; les distances sont
  exprimees en m.
- La poutre est classee isostatique, hyperstatique ou hypostatique a partir
  des contraintes imposees par ses appuis. Les poutres hyperstatiques sont
  resolues par un modele d'elements finis de poutre Euler-Bernoulli.
- Le modele suppose une poutre uniforme et une rigidite constante. Les reactions
  et les diagrammes ne necessitent donc pas de saisir E, A ou I.
- Une poutre hypostatique est signalee comme instable et ses reactions ne sont
  pas affichees comme si elles etaient uniques.
- Les coupures sont faites sur chaque intervalle delimite par une charge
  ponctuelle, un moment ou le debut/la fin d'une charge repartie.

Dans les equations, x est mesure depuis l'extremite gauche. Fx positif va vers
la droite, Fy positif vers le haut et un moment positif est anti-horaire. N est
positif en traction, T est la somme des forces verticales exterieures sur la
partie gauche, et M positif correspond a une flexion sagitante.

## API

`POST /api/analyze` accepte un objet JSON avec `length`, `supports` (`left` et
`right`), `intermediate_supports` (liste facultative d'objets `{x, type}`),
et `loads`. La reponse contient la classification,
les reactions, les equations par intervalle, les points des trois diagrammes,
les maxima de N, T et M avec leurs positions, ainsi que les valeurs de ces
efforts de part et d'autre de chaque appui. Les diagrammes affichent leurs axes,
graduations et unites.
