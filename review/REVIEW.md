# Relecture adverse, 30 déc. 2026

## Verdict
**Théorème 1 (PoS_m(3) = 141/92) : correct.** **Théorème 2 (PoS(3) >= 413/262) : correct.**
Aucune erreur de fond trouvée dans l'énoncé, la preuve ou verify.py. Corrections demandées : rédaction et statuts seulement (ci-dessous).
La nouveauté n'est pas établie : le texte de Bilò-Bove 2011 n'a été lu par personne ici.

## Ce qui a été refait
**Bornes inférieures** (`check_lower.py`, code propre, Fractions ; seules les données w, d, paires sont reprises). Chemins trouvés par
essai de tous les sous-ensembles d'arêtes. Pour chaque profil on calcule l'ensemble exact des eps > 0 où il est un équilibre.
| | profils | équilibre unique et optimum annoncé pour tout eps dans | PoS à 1e-4 ; 1e-5 ; 1e-7 |
|---|---|---|---|
| multicast | 9x10x8 = 720 | ]0, 1/28[ | 1,5321745 ; 1,5325653 ; 1,5326083 |
| général | 6x5x6 = 180 | ]0, 129/2254[ | 1,5759389 ; 1,5762962 ; 1,5763355 |

eps0 = 1e-4 est donc très en dessous du seuil réel. L'argument « a >= 0 et a + b*eps0 > 0 » est juste. À eps = 0 exactement, le PoS des
deux jeux vaut 1 : la limite n'est pas la valeur du jeu limite, il faut bien dire « supremum ».

**Borne supérieure, étape par étape.**
- N existe (nombre fini de profils) et est un équilibre. Ex aequo : la preuve vaut pour tout minimiseur. OK.
- O minimal pour l'inclusion : arbre dont toute arête sert à au moins un joueur, même avec des coûts nuls. Son coût est bien le coût optimal. OK.
- Sources confondues : aucune arête de O ne sépare i et j, trajet vide. Source = puits : chemin vide, aucune classe ne contient i. OK.
- Arête commune à N et O : comptée dans N_S et dans O_S'. Usage réel <= a + b, H croissante et sous-additive (a, b <= 3 vérifiés). OK.
- Trajets non simples : on extrait un chemin simple, l'usage ne monte pas. OK.
- Laminarité : deux paires distinctes sur trois joueurs se coupent sans être emboîtées, donc au plus une paire non nulle. OK.
- Renommage : le jeu, Phi, N et O sont invariants par permutation simultanée des joueurs ; les poids s'appliquent APRÈS renommage. Leur
  asymétrie est sans effet. Contrôle : le programme linéaire donne 141/92 pour chacun des trois choix de paire. OK.
- Certificat (`check_upper_dual.py`, trajets simulés, pas la formule de verify.py) : tous les écarts sont >= 0. Le PL complet
  (63 inégalités) a pour optimum 141/92 : les six poids sont optimaux, cette famille d'inégalités ne donne rien de mieux.

**Recherche de contre-exemple** (`fuzz_upper.cpp`, entiers exacts, N = minimiseur le PLUS cher).
| essai | graphes | violations | max |
|---|---|---|---|
| aléatoire, 3 à 7 sommets, coûts nuls, arêtes multiples, 801 123 cas à bornes confondues | 980 110 | 0 | 1,42857 |
| montée sur c(N)/OPT | 22 307 682 | 0 | 1,529490 |
| montée depuis la famille extrémale, 2 arêtes ajoutées | 3 048 289 | 0 | 1,532493 |
| montée sur meilleur équilibre/OPT | 25 414 432 | 0 | 1,506159 |

Sur les graphes aléatoires, chaque maillon a été testé : O arbre, laminarité, Phi(N) <= Phi(ch) <= borne par classes pour les 64 ch
(62 727 040 contrôles, 0 échec). Commandes : `fuzz 1 40 0`, `fuzz 2 60 1`, `fuzz 5 30 3`, `fuzz 7 75 2` (l'arrêt au temps rend les
nombres de graphes dépendants de la machine).

## Défauts et corrections demandées
1. **1,532 contre 141/92.** 141/92 = 1,53261 > 1,532. Pris au pied de la lettre, le résumé de 2011 contredit le théorème 1. À écrire
   franchement. Indices de troncature à citer : 52/35 = 1,48571 y est écrit 1,485 (un arrondi donnerait 1,486), et le PL a pour
   optimum exact 141/92. Garder [G].
2. **Nouveauté.** Ne pas présenter la borne haute 141/92 comme nouvelle ; ne pas dire « nouveau » pour l'égalité sans lire l'article de 2011.
3. **LAIF.** Préciser le statut donné par la source : instance entière 7253141/4610000 (≈ 1,5733) vérifiée en Lean ; la limite 1451/922
   est une « Claim » assistée par ordinateur. 118/75 est plus faible que 1451/922 : le dire.
4. **« Supremum ».** Dire s'il est atteint. Il ne l'est pas, preuve courte : si meilleur équilibre = (141/92) OPT avec OPT > 0, tout est
   égalité ; le poids de (3,3,3) étant > 0, Phi(profil O) = Phi(N), donc O est un équilibre de coût OPT et PoS = 1. Contradiction.
5. **Convention.** Ajouter : OPT = 0 implique c(N) = 0, rapport posé égal à 1 ; les paires sont supposées reliées ; chemin vide si s_i = t_i.
6. (corrigé depuis) **verify.py** repose sur `assert` : `python3 -O` affiche « certificate valid » même avec un certificat faux (testé). Utiliser une
   exception explicite. Nom `MC_PAIRS` inutile. Sans -O, quatre données altérées sont bien rejetées.
7. **Contrôle broadcast 52/35** et « rien de mieux jusqu'à 8 ou 9 sommets » : aucun journal ni script de preuve cité. Donner la commande et
   le journal, ou marquer « observation non archivée ».
8. **Zenodo** : non couvert ici non plus. L'API a rendu 550 résultats sans rapport pour « "price of stability" multicast » (10 premiers lus),
   puis des refus 429 pour les requêtes exactes. Garder la réserve ; OpenAlex indexe une partie de Zenodo.

Statuts [C] contrôlés et exacts : 1769/1126 (arXiv:1211.2090, sect. 4), 286/175 et théorème 5 (même source), 1451/922 (§10.2.2 et README).
Statuts [S] exacts : l'intervalle [1,524 ; 1,532], 1,485 et 1,634 figurent dans le résumé (OpenAlex).

## Déjà publié ?
Rien trouvé donnant 141/92 ou la valeur exacte à trois joueurs multicast : arXiv (résumés « price of stability » + multicast, undirected ou
broadcast ; textes de 1406.3597, 1507.04222, 1610.06515, 2612.04364, 2612.09624 cherchés par mots-clés), OpenAlex (dont les 28 citations
de l'article de 2011), recherche GitHub (code, PR, tickets). Dépôt Zenodo 25773152 (30 déc. 2026) et arXiv:2612.04364 : nombre de joueurs non borné, pas le cas k = 3.
Limites : l'API GitHub par dépôt n'était pas accessible (recherche seulement ; la PR 820 est connue par sa description).

## Point le plus fragile
Mathématiques : rien de fragile ; le maillon qui porte tout est la laminarité : pour une paire {0,2} ou {1,2} non nulle,
le coefficient du certificat vaut -117/253 < 0. Elle est vraie, donc le théorème tient.
Présentation : l'article de 2011, lu par son seul résumé. S'il donne 141/92 en borne haute, l'apport est la borne inférieure (1,524 -> 141/92).

## Dépendances
Python 3 (Fractions) ; scipy/HiGHS seulement pour l'optimalité du PL (flottant, non utilisée par la preuve) ; g++ pour les essais.
Théorème 1 : potentiel de Rosenthal, rien d'autre d'externe. Théorème 2 : énumération exacte de 180 profils.

## Ce qui ferait changer d'avis
- Un jeu multicast à trois joueurs où un minimiseur de Phi coûte plus de 141/92 OPT.
- Une borne haute 2011 réellement <= 1,532 obligerait à recompter, mais l'instance explicite à eps = 1e-5 (PoS = 1,53257, équilibre unique,
  720 profils) la réfuterait à elle seule.
- Pour la nouveauté : la lecture de l'article de 2011, ou une publication trouvée ailleurs.
