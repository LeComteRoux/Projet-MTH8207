# Solveur adaptatif du projet

Ce dossier contient un pilote distinct pour les questions 1 et 2 du projet.
Les fichiers et le pilote de l'ancien devoir restent disponibles.

## Lancement

Dans MATLAB, ouvrir ce dossier puis exécuter :

```matlab
resultats = mainProjetResidual();
```

Le pilote résout le problème pour
\(\varepsilon=10^{-1},10^{-2},10^{-3},10^{-4}\), avec des éléments \(P_1\),
un maillage initial de deux éléments, dix adaptations et le marquage de
Dörfler avec \(\theta=0.5\).

Les résultats sont enregistrés dans `resultats_adaptation_residuelle.csv`;
la courbe log-log est écrite dans `Graphiques/convergence_residuelle.png` et
les maillages finaux dans `Graphiques/maillages_adaptes.png`. Le tableau
retourné par la fonction contient également les erreurs, les estimateurs,
le nombre d'éléments et le nombre de degrés de liberté libres.

## Organisation

- `mainProjetResidual.m` assemble et résout le problème, lance les
  adaptations et exporte les résultats.
- `estimateurResiduelProjet.m` calcule le résidu élémentaire, les sauts du
  flux diffusif et l'estimateur global.
- `raffineDorflerProjet.m` bisecte les éléments marqués par le critère de
  Dörfler.
- `erreurEnergieProjet.m` évalue l'erreur exacte dans la norme
  \(\left(\int_0^1\varepsilon |u'-u_h'|^2\,dx\right)^{1/2}\).
- Le cas de chargement `e` de `evals.m` représente le problème du projet.
  `mesh.m` accepte désormais soit un nombre d'éléments uniformes, soit un
  vecteur de nœuds strictement croissants.
