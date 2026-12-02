# Assembleur de génome (graphe de De Bruijn) - mitochondrie du varan de Komodo

TP noté d'assemblage de génomes (M2). L'outil reconstruit le génome mitochondrial du varan de Komodo à partir de reads de séquençage (FASTQ) et écrit les contigs dans un fichier FASTA.

## Lancer le code

Il faut Python 3 (aucune bibliothèque externe n'est nécessaire). Depuis le dossier du projet :
```
python main.py
```

Le programme lit `reads.fastq.fq` et écrit les contigs dans `contigs.fa`.
Les paramètres (`k = 21`, seuil de fiabilité = 3) ajustables sont au début de `main.py`.

Résultat attendu : 11 contigs, dont un de 9 928 pb.

## Fichiers principaux (dans src)

| Fichier | Rôle |
|---|---|
| `main.py` | programme principal : enchaîne toutes les étapes |
| `first_steps.py` | lecture du FASTQ, comptage des k-mers, filtrage des k-mers rares |
| `graph_steps.py` | graphe de De Bruijn (successeurs, prédécesseurs) et extraction des unitigs |
| `final_steps.py` | écriture du fichier FASTA |
| `EX6_temps_exec.py` | mesure du temps d'exécution (20 exécutions) |
| `EX6_compa_varan.py` | vérifie que les contigs se retrouvent dans la référence |

## Données et résultats

| Fichier / dossier | Contenu |
|---|---|
| `reads.fastq.fq` | reads d'entrée (1 400 reads de 150 pb) |
| `varankomodo_reference.fasta` | génome de référence |
| `minia.contigs.fa` | assemblage de minia (pour comparaison) |
| `contigs.fa` | contigs produits par notre assembleur |
| `resultats_quast/` | évaluation QUAST (rapport dans `report.html` et `report.pdf`) |
| `TP_Assemblage.pdf` | sujet du TP |

## Ma commande pour évaluer avec QUAST
```
quast.py -o resultats_quast -r varankomodo_reference.fasta -l "Assembleur de cam,minia" contigs.fa minia.contigs.fa
```
