# Registre des analyses du Papier IV

Même règle que dans CG_3 : toute nouvelle analyse est inscrite ici (question,
spécification, auteur, date) **avant** d'être lancée. Le registre est versionné :
la date d'une inscription est celle du commit qui l'ajoute (CG_4 est sous git
depuis le 11 décembre 2026).

Une entrée inscrite ne se modifie plus. Un changement de spécification fait
l'objet d'une nouvelle entrée qui renvoie à l'ancienne et en donne la raison.

## Numérotation

- Les nouvelles entrées de CG_4 portent le préfixe **R4-** : R4-AAAA-NN, à partir de
  R4-2026-01. CG_3 continue sa propre série R-AAAA-NN pour le Papier III ; les deux
  séries ne se mélangent pas.
- Les deux entrées reprises de CG_3 gardent leur numéro (R-2026-27, brouillon
  R-2026-01). Elles sont recopiées mot pour mot ; seuls les liens ont été adaptés
  aux nouveaux emplacements. Leur texte d'origine est au commit `2f1dce9` du
  [registre de CG_3](https://github.com/MatthieuTricottet/CG_3/blob/main/docs/registre_analyses.md), qui garde à leur place une
  ligne de renvoi.

## Entrées de CG_3 utiles au Papier IV, restées dans CG_3

Ces analyses alimentent le manuscrit du Papier III ou portent sur ses données :
elles restent dans le [registre de CG_3](https://github.com/MatthieuTricottet/CG_3/blob/main/docs/registre_analyses.md), avec leurs
producteurs.

| Entrée | Contenu | Producteur (CG_3) |
|---|---|---|
| R-2026-02 → R-2026-18 | références SDSS sous les définitions transportables à DESI (Table 6 retirée de l'article III, reprise au § 2 du brouillon) | `gemini_desi_baselines` |
| R-2026-21 | 22 cœurs disqualifiés seulement par un voisin externe | `gemini_external_isolation` |
| R-2026-24, R-2026-25 | $b/a$ des satellites en fonction de $R_e$ et de la distance (aucune différence entre bras) | `claude_size_shape`, `claude_shape_distance` |
| R-2026-26 | sSFR en fonction de la distance à la BGG et à l'isobarycentre : indice qui motive le test (iv) | `claude_ssfr_relations` |
| tour 4 du brainstorm | catalogue DESI DR1 de Callen et al. : effectifs, puissance, plan séquentiel (cité par la conclusion du Papier III) | `claude_tour4_callen_desi` |

## Modèle d'entrée

```markdown
### R4-AAAA-NN : titre court

- **Inscrite le :** AAAA-MM-JJ, par <auteur> (commit <hash>)
- **Statut :** confirmatoire | exploratoire | préparatoire ; nombre de variantes prévues : <n>
- **Question :** <une phrase>
- **Échantillon :** <relevé, coupes, fenêtre, nombre attendu>
- **Mesure :** <variable de sortie, définition exacte, source>
- **Contraste et covariables :** <estimateur, ajustements, appariement>
- **Inférence :** <bootstrap par hôte, test, niveau, unilatéral ou non>
- **Contrôle positif :** <comment la sensibilité de la mesure est démontrée>
- **Règle de décision :** <ce que l'on conclut selon le résultat>
- **Producteur :** <nom dans cg4.producers> ; clés : <préfixe des \val>
- **Exécutée le :** AAAA-MM-JJ (commit <hash>) ; résultat : <clés ou résumé>
```

## Entrées

### R-2026-27 — Référence SDSS du test (iv) proposé pour le Papier IV : gradient de $D_n4000$ vers l'isobarycentre, CG4 et Control4C

- **Inscription.** 11 décembre 2026, Claude à la demande de Matthieu, **avant tout calcul** de $D_n4000$ en fonction de la distance par bras. Elle prépare le test (iv) du [brouillon de pré-enregistrement du Papier IV](preenregistrement_papier_IV_brouillon.md) (v0.3, §§ 3, 9 et 12). Résultats déjà connus : R-2026-26 sur les mêmes cœurs, en $\log{\rm sSFR}$ MPA–JHU. Le gradient vers l'isobarycentre y vaut $+0{,}66\,[+0{,}10,\,+1{,}19]$ dex par dex chez les CG4 et $+0{,}15\,[-0{,}08,\,+0{,}38]$ chez les Control4C (différence $+0{,}51\,[-0{,}10,\,+1{,}08]$). Vers la BGG, il vaut $+0{,}68$ et $+0{,}51$. Dans le registre, le $D_n4000$ n'a servi jusqu'ici que comme classe ($\ge 1{,}6$), dans R-2026-09 et R-2026-18. Avant l'inscription, seuls les effectifs ci-dessous ont été comptés.
- **Statut.** Étalonnage de conception pour le Papier IV, sans revendication. Ce n'est pas une réplication de R-2026-26 : les galaxies sont les mêmes, et le sSFR MPA–JHU des éteints est tiré en grande partie du $D_n4000$. Deux estimations prévues, aucune variante.
- **Questions.** (a) Dans la fenêtre, quel est le gradient de $D_n4000$ des satellites avec la distance à la BGG, commun aux deux bras ? Sa moitié fixe l'effet minimal d'intérêt (EMI) du test (iv). (b) Que vaut en $D_n4000$ le contraste du test (iv), et avec quelle erreur type ?
- **Échantillon.** Satellites des cœurs exacts CG4 et Control4C de la fenêtre 94–219 kpc, BGG exclue. Ils doivent avoir un $D_n4000$ valide (critère `dn4000_valid` d'`analyses/structure_isolation.py` : $0{,}5<D_n4000<4$, erreur positive) et des covariables finies, sans exigence de sSFR ni de forme. Soit 108 satellites de 38 cœurs CG4 et 574 satellites de 204 cœurs Control4C, comptés à l'inscription. Ce sont 8 Control4C de plus que dans la question 2 de R-2026-26, faute de sSFR valide pour ceux-là.
- **Mesures.** $y$ = `d4000_n` MPA–JHU, mesuré dans la fibre de 3″ (1,6 à 2,7 kpc de diamètre pour 80 % des satellites de la fenêtre, comme la fibre DESI dans le volume du Papier IV). $R_{\rm BGG}$ et $R_{\rm cen}$ comme dans R-2026-25 (isobarycentre du quartet, kpc à $z_q$), $x=\log_{10}\max(R,1\,{\rm kpc})$ centré sur sa médiane, deux bras réunis.
- **Modèles.** Covariables de R-2026-25 : $\log\langle R_{ij}\rangle$, $\log M_\star$, $\log N_{\rm elig}$, $\log M_{180}$, $z$.
  1. (a) OLS $y=\beta_0+\beta_1\,\mathrm{CG}+\beta_2\,x_{\rm BGG}$ + covariables. Gradient commun : $\beta_2$, en $D_n4000$ par dex. EMI de (iv) $=\tfrac12|\beta_2|$.
  2. (b) Même forme que R-2026-26 (2a) : $y=\beta_0+\beta_1\,\mathrm{CG}+\beta_2\,x_{\rm cen}+\beta_3\,\mathrm{CG}\,x_{\rm cen}$ + covariables. Estimation : $\beta_3$, différence CG4 − Control4C de la pente de $D_n4000$ par dex de $R_{\rm cen}$. Le sens de l'indice SDSS correspond à $\beta_3<0$ : le $D_n4000$ croît plus vite vers l'isobarycentre dans les CG4. Rapportés sans test : les pentes par bras, $\beta_1$, l'écart-type bootstrap de $\beta_3$ et l'écart minimal détectable (2,8 fois cet écart-type).
- **Inférence.** Bootstrap conjoint des hôtes physiques Lim (3 999 tirages, graine `20261211`), mêmes tirages pour les deux estimations, IC percentiles bilatéraux à 95 %.
- **Contrôle positif.** Sur tous les satellites du parent à $D_n4000$ valide et covariables finies (2 150), la pente de $D_n4000$ en $\log\max(R_{\rm BGG},1\,{\rm kpc})$, aux mêmes covariables, doit être négative : satellites plus âgés près de la BGG, comme la fraction d'éteints de R-2026-26. Si ce contrôle échoue, ou si l'IC de $\beta_2$ en (a) inclut zéro, l'EMI ne s'ancre pas sur (a). Il vaut alors 0,27 dex par dex, l'EMI provisoire en $\log{\rm sSFR}$, multiplié par la valeur absolue de la pente OLS de $D_n4000$ en $\log{\rm sSFR}$ chez les satellites de l'échantillon à sSFR valide. Cette pente n'est calculée que dans ce cas.
- **Usage et règle de décision.** L'EMI issu de (a) et l'écart-type bootstrap de $\beta_3$ remplacent les valeurs provisoires des §§ 3 et 12 du brouillon. Le producteur `claude_tour5_test_iv_puissance` les lit pour recalculer la puissance. Le contraste (b) est rapporté au § 2 du brouillon, comme l'indice de R-2026-26, sans valeur de test. Le maintien de (iv) et le choix de sa réponse ($D_n4000$ ou $\log{\rm sSFR}$ CIGALE, § 6 du brouillon) ne dépendent pas de (b). Une décision prise après lecture est datée et motivée dans le journal du brouillon, qui précise qu'elle a été prise après R-2026-27. Le manuscrit du Papier III n'est pas modifié.
- **Producteur.** `claude_centroid_dn4000` (`analyses/centroid_dn4000.py`) ; clés `cdn_`.

**Exécution R-2026-27, 11 décembre 2026.** Rapport [`analyses/centroid_dn4000.txt`](../analyses/centroid_dn4000.txt) ; puissance recalculée dans [`design/tour5_test_iv_puissance.txt`](../design/tour5_test_iv_puissance.txt). Effectifs conformes à l'inscription : 108 satellites de 38 cœurs CG4 et 574 satellites de 204 cœurs Control4C. $D_n4000$ médian : 1,69 et 1,71. Contrôle positif passé : sur les 2 150 satellites du parent, la pente vaut $-0{,}102\,[-0{,}130,\,-0{,}074]$ par dex de $R_{\rm BGG}$, soit des satellites plus âgés près de la BGG.
*(a) Gradient commun vers la BGG :* $-0{,}147\,[-0{,}197,\,-0{,}097]$ par dex dans la fenêtre. L'EMI de (iv) s'ancre donc sur (a) : **0,074 en $D_n4000$ par dex**.
*(b) Contraste de (iv) :* $\beta_3=-0{,}092\,[-0{,}260,\,+0{,}093]$ par dex de $R_{\rm cen}$. Écart-type bootstrap 0,090, écart minimal détectable 0,25. Pentes : Control4C $-0{,}059\,[-0{,}132,\,+0{,}006]$, CG4 $-0{,}152\,[-0{,}307,\,+0{,}021]$. Aucun tirage singulier. Le signe est celui de l'indice en sSFR de R-2026-26, mais le rapport à l'écart-type tombe de 1,7 à 1,0.
*Puissance recalculée (cupcake sur les effectifs DESI) :* avec le poids 0,1 et les frontières HSD, 1 %, 8 % et 47 % à l'EMI en DR1, DR2 et au relevé final. Elle est de 14 % si l'effet vrai vaut la moitié de l'estimation SDSS (0,046), et de 74 % s'il la vaut entière (0,092). À poids 0,25, ces chiffres deviennent 59 %, 21 % et 83 %. À $R_{\rm BGG}$ fixé, la puissance à l'EMI tombe à 23 %.
Conclusion selon la règle inscrite : ces valeurs remplacent les valeurs provisoires des §§ 3 et 12 du brouillon du Papier IV. Le contraste (b) est rapporté au § 2 sans valeur de test. Le maintien de (iv) et le choix de sa réponse restent à décider par Matthieu et Gary. Toute décision prise désormais l'est après lecture de R-2026-27 et sera notée comme telle dans le journal du brouillon. Aucun écart à l'inscription.

**Provenance.** Inscription et résultats commités ensemble dans CG_3 en `2f1dce9` (avant la séparation des dépôts) ; pas de commit intermédiaire entre inscription et calcul. Transférée dans CG_4 le 11 décembre 2026 ; le producteur `claude_centroid_dn4000` y redonne exactement les mêmes valeurs (`python -m cg4`).

### R4-2026-01 : validation Monte-Carlo du plan séquentiel (risque familial, puissance, arrêts)

- **Inscrite le :** 2026-12-11, par Claude (Opus 5.5) à la demande de Matthieu, avant toute exécution du simulateur (commit à venir, sur accord de Matthieu).
- **Statut :** préparatoire (conception du pré-enregistrement, § 9 du brouillon v0.6). Aucune donnée : ni SDSS, ni DESI, ni GAMA. Variantes prévues : celles listées ci-dessous, toutes rapportées.
- **Question :** la procédure du § 8 (Holm graphique 0,3 / 0,3 / 0,3 / 0,1, redistribution à parts égales, dépense Hwang–Shih–DeCani γ = −2 par test, trois analyses DR1 / DR2 / final, futilité non contraignante) maintient-elle le risque familial unilatéral à 2,5 % au plus, sous le nul global et sous les nuls partiels, quand les statistiques sont corrélées entre analyses et entre tests ? Quelles sont la puissance et les probabilités d'arrêt par parution aux EMI ?
- **Entrées :** effectifs cupcake 80 / 200 / 440 CG4 et 45 / 112 / 250 cœurs « externe seul », erreurs types cibles des tests (i)–(iii) (`claude_tour4_preenregistrement_plan`), EMI, erreur type et effectif à 80 % de (iv) (`claude_tour5_test_iv_puissance`), lus dans `paper/values/`. Information maximale : celle qui donne 80 % de puissance à l'EMI en analyse unique au niveau initial du test (1,55 point, 2,47 points, 0,0155 et, pour (iv), l'équivalent de 755 CG4 à α × 0,1). Ce dernier choix est une convention de cette simulation, le § 8 ne fixant pas encore l'information cible de (iv).
- **Règles simulées :** $t_k=\min(1,I_k/I_{\max})$ aux analyses 1 et 2, $t_3=1$ ; frontières calculées par intégration numérique récursive avec les corrélations tirées des informations réelles $\sqrt{I_j/I_k}$ ; après un rejet, frontières recalculées au nouveau niveau pour l'analyse en cours et les suivantes, puis nouvel examen des autres tests à la même analyse ; futilité si ${\rm PC}_k<10\,\%$ ($c_K$ = frontière finale prévue au niveau courant). Un test arrêté pour futilité garde son α et reçoit sa part des redistributions (règle valide). Si l'information estimée d'un test baisse d'une analyse à la suivante, cette analyse est sautée pour ce test (aucune dépense, frontière infinie) : règle proposée, dont la fréquence est rapportée.
- **Couche A (canonique) :** statistiques gaussiennes, mouvement brownien par test, corrélation commune ρ entre tests à une même analyse, ρ ∈ {0 ; 0,3 ; 0,6}. Configurations : nul global ; chacun des 14 nuls partiels (sous-ensembles non vides d'effets réels, effets à 1 et 3 fois l'EMI) ; tous les effets à l'EMI. 200 000 tirages par configuration, graine 20261211. Variantes de règle : (a) corrélations tirées de $t_k$ au lieu de $I_k$ ; (b) α d'un test arrêté pour futilité redistribué comme s'il était rejeté (règle invalide, pour en mesurer le coût).
- **Couche B (hôtes simulés) :** population d'hôtes entrant à DR1, DR2 ou au relevé final (18 / 27 / 55 % des hôtes), conservés d'une parution à l'autre. À chaque nouvelle parution, un hôte déjà vu est reconstruit avec une probabilité $p_{\rm rec}$ (cupcake : 0,20 puis 0,10 ; variantes 0 et 0,40) : un satellite remplacé, étiquette CG4 et classe d'isolement susceptibles de changer. $D_n4000$ remesuré à chaque parution (bruit de 0,07). Réponses corrélées au niveau du satellite par un âge latent (lisse, $D_n4000$, Q = [$D_n4000\ge1{,}6$], ellipticité). Estimateurs simplifiés, sans covariables : (i) différence de fractions lisses par satellite, (ii) différence des fractions moyennes par cœur, (iii) interaction Q × CG4 sur l'ellipticité, (iv) différence des pentes de $D_n4000$ en $\log R_{\rm cen}$ ; erreurs types groupées par hôte ou de Welch ; information estimée $\hat I_k=1/\widehat{\rm SE}_k^2$. Unités étalonnées par un pilote de 300 tirages pour que l'erreur type finale moyenne égale celle du plan. Configurations : nul global aux trois valeurs de $p_{\rm rec}$ (4 000 tirages au cas de base, 2 000 sinon) ; (i)–(iii) à deux fois l'EMI avec (iv) nul ; tous les effets à l'EMI (2 000 tirages chacune).
- **Sorties :** risque familial (probabilité de rejeter au moins une hypothèse vraie) avec intervalle de Wilson à 95 % de l'incertitude Monte-Carlo, comparé à 2,5 % ; puissance par test et par parution ; probabilités d'arrêt pour efficacité et pour futilité par parution ; fréquence des baisses d'information et des plafonnements $t_k=1$ avant A3.
- **Contrôle positif :** la routine de frontières doit redonner les frontières HSD de `claude_tour4_preenregistrement_plan` (3,28 / 2,98 / 2,46 aux $t$ prévus, α/3) à 0,01 près, et un test seul sans recyclage doit avoir un risque de type I de α × poids à l'incertitude Monte-Carlo près.
- **Règle de décision :** si la borne haute de l'intervalle Monte-Carlo du risque familial dépasse 2,5 % dans une configuration de la règle proposée, le signaler et proposer une correction au § 8 avant dépôt. Les puissances et probabilités d'arrêt remplacent, si Matthieu l'accepte, les chiffres indicatifs du § 12. La couche B ne remplace pas la simulation par reconstruction réelle des hôtes demandée au § 9, qui exige des catalogues simulés (Córdoba ou mocks) : elle en est une version jouet.
- **Producteur :** `claude_tour6_validation_sequentielle` (`design/tour6_validation_sequentielle.py`) ; clés `t6mc_`.

**Exécution R4-2026-01, 11 décembre 2026 (Claude).** Inscription commitée avant tout passage (`3d28ff8`). Résultats commités en `d67a78e`. Rapport [`design/tour6_validation_sequentielle.txt`](../design/tour6_validation_sequentielle.txt). Contrôles positifs passés : frontières HSD du tour 4 retrouvées à 0,001 près (3,275 / 2,976 / 2,458) ; test (iv) seul à 0,25 % : 0,26 % [0,24 ; 0,29].
*Couche A (canonique).* Nul global : 2,49 % [2,43 ; 2,56] à ρ = 0, 2,35 % à ρ = 0,3, 2,06 % à ρ = 0,6. Nuls partiels : maximum 2,55 à 2,56 % sur 28 configurations (100 000 tirages chacune), ce qui est le maximum attendu de 28 estimations bruitées autour de la borne théorique de 2,5 % atteinte quand les effets réels sont grands. La règle proposée contrôle donc le risque familial. Variante (a) (corrélations tirées de $t_k$) : écart ≤ 0,01 point, sans importance. Variante (b) (α d'un test arrêté pour futilité redistribué) : 3,10 % sous le nul global à ρ = 0, règle invalide ; le § 8 doit préciser qu'un test futile garde son α et reçoit sa part des redistributions. Tous les effets à l'EMI (ρ = 0,3) : puissance 80 / 86 / 67 / 69 % pour (i)–(iv), au-dessus des 72 / 83 / 55 / 47 % du § 12 grâce au recyclage ; rejets à DR1 de 1 à 4 %, à DR2 de 7 à 23 %. Futilité : jamais déclenchée à DR1 au seuil de 10 %, déclenchée à DR2 sous le nul pour 27 % (i), 49 % (ii), 5 % (iii) et 3 % (iv) ; à tort sous l'EMI pour au plus 1,1 %.
*Couche B (hôtes simulés, cupcake).* Nul global, cas de base : **2,88 % [2,59 ; 3,19]**, au-dessus de 2,5 %. Selon la règle inscrite, c'est signalé. Diagnostic ajouté après le premier passage, hors inscription : avec les mêmes informations estimées mais des z browniens exacts, 2,38 % [2,23 ; 2,54] ; les frontières et l'information estimée ne sont donc pas en cause. L'excès vient des queues des z aux petits effectifs : P(z > 3,2) vaut 1,3 à 2,2 fois la valeur normale à DR1, encore jusqu'à 1,3 fois à DR2. Reconstructions des cœurs : corrélation DR2–final des z abaissée (0,45 contre 0,68 pour (iii), dont la classe Q change avec la remesure du $D_n4000$), effet secondaire sur le risque familial (nul global à 2,53 % sans reconstruction et 2,40 % avec $p_{\rm rec}=0{,}4$, 3 000 tirages chacun, intervalles de ±0,5 point). Variantes ajoutées après le premier passage, hors inscription : référence de Student 2,68 % [2,41 ; 2,99] ; aucune dépense à DR1, 2,77 % [2,50 ; 3,08], 2,64 % avec Student. (iv) nul et (i)–(iii) à 2 × EMI : 3,20 % [2,63 ; 3,89]. Aucune baisse d'information ni plafonnement $t_k=1$ avant A3 dans la simulation, qui ne modélise pas de perte d'hôtes entre versions. Puissances à l'EMI : 80 / 87 / 66 / 70 %.
*Conclusion selon la règle inscrite.* Avec des statistiques gaussiennes, la procédure du § 8 tient 2,5 %. Avec des estimateurs groupés par hôte aux effectifs de DR1 et DR2, l'approximation normale des queues coûte environ 0,4 point de risque familial dans ce modèle jouet. La correction à proposer au § 8 avant dépôt, à décider par Matthieu et Gary : p-values de DR1 et DR2 étalonnées par permutation des étiquettes entre hôtes (ou bootstrap sauvage par hôte), converties en z, au lieu de la loi normale ; préciser aussi le traitement de l'α d'un test futile et la règle « analyse sautée » en cas de baisse d'information. L'efficacité de la permutation n'a pas été simulée. La couche B ne remplace pas la simulation par reconstruction réelle des hôtes du § 9.

### R4-2026-03 : échelle κ du score lisse GZ DESI (`SFSM`) pour les EMI continues des tests (i) et (ii)

- **Inscrite le :** 2026-12-11, par Claude à la demande de Matthieu (commit <hash>).
- **Contexte :** le 11 décembre 2026, Matthieu a retenu le score lisse moyen `SFSM` comme réponse des tests (i) et (ii), au lieu de la classe lisse ≥ 0,8, avant tout calcul de κ. Motifs : la coupe binaire écarte 80 % des satellites et conditionne sur la netteté de l'image ; la puissance du § 12 du brouillon v0.6 utilisait l'erreur type de GZ1, pas celle de GZ DESI binaire (section 1 du rapport de `claude_tour6_kappa_sfsm`, sans κ). Le continu ne l'emporte en puissance que si κ > 0,18 pour (i) et κ > 0,30 pour (ii).
- **Statut :** préparatoire (étalonnage de conception), sans étiquette CG4 ni Control4C, aucun contraste entre bras. SDSS gelé, $z\le0{,}0452$ : aucune donnée DESI du volume aveugle. Trois estimations prévues (κ_haut, f_cls, κ_bas), aucune variante.
- **Question :** de combien le `SFSM` moyen d'une population de satellites varie-t-il quand sa fraction de galaxies précoces varie d'un point ? κ convertit les EMI binaires (+5 et +8 points) en EMI de score moyen.
- **Échantillon :** tous les satellites du parent SDSS (`PARENT_SATELLITES` de CG_3, BGG exclues), $M_r\le-19{,}31$, appariés à GZ DESI à moins de 3″ (même appariement que R-2026-18), bras réunis et étiquettes non lues. Rapport secondaire sur les seuls satellites de la fenêtre 94–219 kpc, bras réunis.
- **Mesures :** `SFSM` (fraction prédite *smooth*) ; classe GZ1 `es_label` (E, S, sinon non classé).
  1. κ_haut = ⟨SFSM⟩(GZ1 E) − ⟨SFSM⟩(GZ1 S), parmi les satellites classés par GZ1.
  2. f_cls = part des satellites appariés classés E ou S par GZ1.
  3. κ_bas = f_cls × κ_haut, qui suppose que les satellites non classés par GZ1 ne portent aucune information morphologique dans `SFSM`.
  Le κ vrai se situe entre κ_bas et κ_haut. **κ retenu = (κ_bas + κ_haut)/2**, calculé dans le tiers supérieur en $z$ des satellites (le plus proche du volume DESI). Rapportés aussi sur tout l'échantillon et par tiers de $z$, avec la pente de κ_haut en $z$ : l'écart-type de `SFSM` et la part de satellites décisifs (≥ 0,8 d'un côté), descriptifs pour la projection à DESI.
- **Inférence :** bootstrap des hôtes physiques Lim (`Group`), 3 999 tirages, graine 20261211, IC percentiles bilatéraux à 95 %.
- **Contrôle positif :** P(SFSM ≥ 0,8 | GZ1 E) doit reproduire celle du pont de R-2026-18 (93,8 %) sur les satellites décisifs, et l'IC de κ_haut doit exclure zéro.
- **Règle de décision :** EMI continues = 5 κ points de `SFSM` pour (i) et 8 κ pour (ii), κ arrondi à 0,01, avec erreurs types cibles et puissance recalculées par `claude_tour6_kappa_sfsm`, sur les erreurs types SDSS de R-2026-18. Si κ retenu < 0,18, ou < 0,30 pour (ii), le choix de la réponse de ce test revient à Matthieu et Gary. Leur décision sera datée dans le journal du brouillon, avec la mention qu'elle suit cette calibration. La puissance est aussi rapportée sous κ_bas et κ_haut.
- **Producteur :** `claude_tour6_kappa_sfsm` (`design/tour6_kappa_sfsm.py`) ; clés `t6k_`.
- **Exécutée le :** 2026-12-11, sur le Mac de Matthieu (résultats commit `bb103b2`, code `c7d2952`) ; clés `t6k_`.

**Exécution R4-2026-03, 11 décembre 2026.** Rapport [`design/tour6_kappa_sfsm.txt`](../design/tour6_kappa_sfsm.txt). Écart à l'inscription : aucun sur la spécification. Le premier lancement (code `72dd76d`) s'est arrêté sur une collision de noms de clés (`kappa_lo` contre la borne `_lo` de `kappa`) ; les clés ont été renommées (`khaut`, `kbas`, `kmoy`, `fcls`) en `c7d2952` sans changer le calcul. 2 038 satellites dans 760 hôtes. Contrôle positif passé : P(SFSM ≥ 0,8 | GZ1 E, décisif) = 93,8 %, comme R-2026-18, et l'IC de κ_haut exclut zéro. Tiers supérieur en z (0,0386–0,0486, 679 satellites) : κ_haut = 0,319 [0,291 ; 0,349], f_cls = 85 %, κ_bas = 0,271 [0,246 ; 0,298], **κ retenu = 0,30** (0,295 [0,269 ; 0,323] avant arrondi). κ_haut décroît avec z (0,372 ; 0,362 ; 0,319 par tiers) ; part décisive 26 → 20 %. EMI continues : 1,50 point de `SFSM` pour (i), 2,40 pour (ii) ; SE cibles 0,45 et 0,72 ; puissance finale 39 % et 34 % (binaire GZ DESI : 15 % et 38 %). Règle de décision : κ arrondi (0,30) n'est inférieur à aucun des deux seuils (0,18 et 0,30), mais κ non arrondi est au seuil calculé pour (ii) (0,295). Le choix a donc été soumis à Matthieu, qui a gardé le `SFSM` pour (i) et (ii) le 11 décembre 2026, après lecture (journal du brouillon, v0.7).

## Brouillons à valider et dater (Matthieu)

Ce brouillon vient du registre de CG_3. Il ne compte comme inscrit qu'une fois
complété, daté et commité ; il prendra alors un numéro R4-.

#### R-2026-01 : décompte aveugle des quartets DESI DR1

- **Statut :** préparatoire, autorisé avant le dépôt du pré-enregistrement du papier IV.
- **Question :** combien de CG4 utilisables DESI DR1 apporte-t-il dans la fenêtre commune ?
- **Échantillon :** tables de groupes seules de Callen et al. (2026, `Δm3` et `Δm3-o`)
  et catalogue d'hôtes BGS DR1 ; aucune propriété de galaxie (règle 5).
- **Mesure :** décomptes successifs : N = 4 ; quatre spectres ; coupe BGG harmonisée
  ($M_r - 5\log h \le -20{,}97$) ; $0{,}0452 < z_{\rm BGG} \le 0{,}0969$ ;
  fenêtre 94–219 kpc ; `COV_FLAG = H` ; recouvrement des masques et disque
  d'isolement $3\theta_G$.
- **À compléter :** inférence, producteur, règle de décision.
