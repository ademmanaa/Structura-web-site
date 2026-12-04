# Structura

Site statique d'analyse des structures. Les calculs s'exécutent dans le
navigateur avec JavaScript : aucun serveur ni runtime Python n'est nécessaire.

## Utilisation locale

Ouvrir `index.html` dans un navigateur. Les analyses de poutres, poteaux,
dalles, semelles, portiques, voiles, contreventements et murs de soutènement
sont effectuées localement.

## Publication sur GitHub Pages

Le workflow `.github/workflows/pages.yml` teste les calculs, prépare les
fichiers statiques et publie le site à chaque push sur `main`.

Dans les réglages du dépôt, choisir **Settings > Pages > Build and deployment >
Source: GitHub Actions**. L'URL du site est ensuite disponible dans l'exécution
du workflow.

## Modele et limites

- Les appuis et les charges de poutre alimentent un modèle d'éléments finis
  Euler-Bernoulli; les réactions, équations et diagrammes N, T et M sont calculés
  côté navigateur.
- Les calculateurs de composants utilisent les hypothèses simplifiées indiquées
  dans chaque résultat. Ils ne remplacent pas une vérification normative ou une
  étude d'ingénierie.
- Les projets enregistrés restent dans le stockage local du navigateur.
