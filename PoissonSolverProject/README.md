# Projet de Résolution de l'Équation de Poisson 1D

## Vue d'ensemble
Ce projet résout l'équation de Poisson 1D $-\lambda \frac{d^2 T}{dx^2} = f(x)$ sur $[0, 1]$ avec des conditions aux limites de Dirichlet $T(0) = 0$, $T(1) = 1$, en utilisant trois méthodes itératives : 
- Descente de gradient (pas fixe)
- Descente de gradient (pas optimal) 
- Gradient conjugué

Le terme source est $f(x) = 0$, et la solution est calculée sur une grille avec $N = 500$ points.

## Structure du Projet
```
PoissonSolverProject/
├── src/                          # Scripts MATLAB
│   ├── main.m                   # Script principal
│   ├── read_arguments.m         # Paramètres du problème
│   └── heat_equation_solver.m   # Solveur avec les 3 méthodes
├── doc/                         # Documentation
│   └── report.tex              # Rapport LaTeX détaillé
├── figures/                     # Graphiques générés
│   ├── solution_plot.png       # Graphique de la solution T(x)
│   └── convergence_plot.png    # Courbes de convergence
└── README.md                   # Ce fichier
```

## Prérequis
- **MATLAB** (testé avec R2023a ou plus récent)
- **Distribution LaTeX** (ex: TeX Live, MiKTeX) avec les packages :
  - `amsmath`, `amsfonts`, `graphicx`
  - `geometry`, `booktabs`, `parskip`
  - `babel` (pour le français)

## Instructions d'utilisation

### 1. Exécuter le code MATLAB
```matlab
% Dans MATLAB, naviguer vers le dossier src/

% Exécuter le script principal
main
```

Ceci génère :
- `solution_plot.png` : Solution T(x) vs x pour chaque méthode
- `convergence_plot.png` : Historique des résidus
- Sortie console avec informations de convergence

### 2. Compiler le rapport LaTeX
```bash
# Naviguer vers doc/
cd doc/
# Compiler le rapport
pdflatex report.tex
# Ou utiliser latexmk pour une compilation automatique
latexmk -pdf report.tex
```

### 3. Visualiser les résultats
- Consulter `figures/` pour les graphiques
- Ouvrir `doc/report.pdf` pour le rapport détaillé

## Résultats Attendus

### Graphique de Solution
- Toutes les méthodes produisent $T(x) \approx x$ (solution linéaire)
- Différences numériques mineures dues à la convergence itérative

### Graphique de Convergence
- **Gradient Conjugué** : Convergence la plus rapide (< 500 itérations)
- **Gradient Optimal** : Convergence modérée 
- **Gradient Fixe** : Convergence lente (peut ne pas converger en 5000 itérations)

### Sortie Console (Exemple)
```
Gradient (Fixed Step): did NOT converge, final residual = 8.51e+01
Gradient (Optimal Step): did NOT converge, final residual = 1.11e+02
Conjugate Gradient: converged in 498 iterations, final residual = 4.76e-09
```

**Note**: Pour ce problème de grande taille (N=500), les méthodes de gradient peuvent nécessiter plus de 20,000 itérations pour converger. Le gradient conjugué est beaucoup plus efficace.

## Paramètres du Problème
- **Domaine** : $[0, 1]$
- **Coefficient** : $\lambda = 1$
- **Points de grille** : $N = 500$
- **Conditions aux limites** : $T(0) = 0$, $T(1) = 1$
- **Terme source** : $f(x) = 0$
- **Tolérance** : $\epsilon = 10^{-6}$
- **Itérations max** : 5000

## Méthodes Implémentées

### 1. Descente de Gradient (Pas Fixe)
- Pas fixe : $\alpha = 0.4 h^2$
- Mise à jour : $T^{(k+1)} = T^{(k)} - \alpha (A T^{(k)} - b)$

### 2. Descente de Gradient (Pas Optimal)
- Pas optimal : $\alpha_k = \frac{r^T r}{r^T A r}$
- Minimise l'erreur à chaque itération

### 3. Gradient Conjugué
- Utilise des directions conjuguées
- Convergence théorique en $n$ itérations pour des matrices SPD

## Extensions Possibles
1. **Terme source non-nul** : Modifier `f_vec = sin(pi * x_interior)` dans `main.m`
2. **Solveur direct** : Ajouter `T_direct = A\b` pour comparaison
3. **Pas adaptatif** : Expérimenter différentes valeurs de $\alpha$
4. **Analyse d'erreur** : Calculer $\|T - x\|$ pour quantifier la précision

## Dépannage

### Erreurs MATLAB
- Vérifier que tous les fichiers sont dans `src/`
- S'assurer que les chemins pour sauvegarder les graphiques sont corrects

### Erreurs LaTeX
- Vérifier que tous les packages sont installés
- Utiliser `pdflatex` si `latexmk` échoue
- S'assurer que les fichiers images existent dans `figures/`

### Problèmes de Convergence
- Si la méthode à pas fixe ne converge pas, augmenter $\alpha$ (ex: à $h^2$)
- Vérifier que la tolérance n'est pas trop restrictive

## Contact et Support
Pour toute question ou problème, consulter :
- La documentation MATLAB pour les fonctions utilisées
- Les références dans le rapport LaTeX pour la théorie mathématique
- Les commentaires dans le code pour les détails d'implémentation

## Licence
Projet éducatif - Usage académique libre.