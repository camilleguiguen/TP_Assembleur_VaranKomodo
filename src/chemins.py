# Chemins des fichiers du projet, calculés à partir de l'emplacement de ce fichier :
# le code marche donc quel que soit le dossier depuis lequel on le lance.
import os

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # dossier au-dessus de src/

READS = os.path.join(RACINE, "data", "reads.fastq.fq")
REFERENCE = os.path.join(RACINE, "data", "varankomodo_reference.fasta")
MINIA = os.path.join(RACINE, "data", "minia.contigs.fa")
CONTIGS = os.path.join(RACINE, "contigs.fa")
