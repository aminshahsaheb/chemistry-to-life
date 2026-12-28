# chemistry-to-life (de la chimie à la vie)

[English](../README.md) · [فارسی](README.fa.md) · [العربية](README.ar.md) · [中文](README.zh-CN.md) · [Español](README.es.md) · **Français** · [Русский](README.ru.md) · [हिन्दी](README.hi.md)

**Un registre de preuves et un ensemble de calculs testés autour d'une question : comment un système chimique peut-il transformer les propriétés de ses parties en propriétés d'un tout, sans perdre son intégrité face à la compétition, aux parasites et au mélange ?** La question part de l'origine de la vie (réplicateurs, compartiments, protocellules) et vise à s'étendre à la coopération, aux grandes transitions évolutives, à l'intelligence, à la civilisation et aux autres planètes.

## Ce qu'est ce projet (en toute franchise)
- Un enregistrement structuré d'un échange écrit en plusieurs tours entre deux analystes IA (Claude et GPT) avec un humain dans la boucle ; chaque affirmation porte un type, un niveau de confiance et un niveau de vérification de la source.
- Quelques calculs et modèles jouets testés.
- **Pas** une recherche expérimentale originale, **pas** évalué par les pairs, et l'accord entre deux IA ne vaut pas vérification. Vérifiez les sources citées avant de vous appuyer sur une affirmation.

## Par où commencer
1. [`PROJECT_STATE.md`](../PROJECT_STATE.md) : l'état actuel dans un seul fichier (miroir persan : `PROJECT_STATE.fa.md`).
2. [`ledger/`](../ledger) : affirmations, sources, désaccords et corrections.
3. [`PROTOCOL.md`](../PROTOCOL.md) : étiquettes et méthode de mise à jour.
4. [`rounds/`](../rounds) : messages et réponses brutes (en persan).

## État (2026-12-28)
Le cycle 1 (cinq tours) est clos et le responsable a accepté le 2026-12-16 la décision des deux analystes : poursuite limitée, sans lancer S2 ni S4 ([`decisions/001_cycle1_decision.md`](../decisions/001_cycle1_decision.md)). Le cycle 2 a trois étapes : l'analyse des lectures de QT45 (étape 2), un criblage de compatibilité des membranes (étape 3), puis l'achèvement de S0 et S1. L'échange en est au tour 34. Les fichiers réels de l'archive Zenodo ont été inspectés (7 fichiers FASTA traités, 3 778 487 lectures, sans identifiant de molécule) ; la fenêtre de 45 nt du brin (+) et ses 13 triplets sont tirés des fichiers de référence et reproduisent les 14 identités de bases citées dans le texte de l'article. La préinscription (v0.17) est un brouillon non gelé et aucune lecture réelle n'a encore été analysée avec les statistiques au niveau des lectures. Au tour 30, des lectures synthétiques ont montré que la règle de l'ensemble principal écarte les paires d'erreurs proches ; elle ne sera pas gelée telle quelle. Au tour 31, on a constaté que garder les lectures à égalité supprime cette sélection, mais laisse entrer des paires délétion-insertion compensées qui font monter le même rapport ; aucun ensemble principal unique n'est encore désigné. Au tour 32, toujours sur des lectures synthétiques, des délétions et insertions placées aux frontières des triplets ont aussi augmenté le contraste de cadre, qui ne protège donc pas contre elles. Au tour 33, les tables du second analyste ont concordé avec la sortie du code figé, et les deux analystes ont admis qu'une lecture ne permet pas de distinguer les paires compensées des substitutions ; c'est noté comme une limite de la méthode. Au tour 34, une vérification sur des lectures synthétiques a montré que la règle proposée pour un résultat positif ne traite pas de la même façon les deux ensembles de lectures, et que les taux de calibration prévus sont inférieurs au niveau d'erreur indiqué par les chiffres publiés ; elle n'est donc pas adoptée. Ce qui a été calculé et ce qui reste à faire figure dans [`RESULTS.md`](../RESULTS.md). Les figures sont dans [`figures/`](../figures) et les détails dans [`PROJECT_STATE.md`](../PROJECT_STATE.md).

Licence suggérée : code MIT, texte CC BY 4.0.
