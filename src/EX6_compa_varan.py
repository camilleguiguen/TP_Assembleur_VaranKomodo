# Verif sur la ref : chaque contig produit par mon outil est il ds le genome de ref du varan ?
from first_steps import complement_inverse
from chemins import REFERENCE, CONTIGS


def lire_contigs(mon_fichier_contigs):
    """Lit le contigs.fa de mon assembleur et renvoie la liste des contigs (une chaine par contig)"""
    contigs = []
    for ligne in open(mon_fichier_contigs):
        ligne = ligne.strip()                # enlève le retour à la ligne
        if ligne.startswith(">"):            # entete ">contig_i longueur=..." : début d'un nouveau contig
            contigs.append("")               # on ajoute une chaîne vide à remplir
        else:                                # ligne de séquence (coupée en lignes de 80 bases)
            contigs[-1] += ligne             # on la colle au contig en cours (le dernier de la liste)
    return contigs


def lire_reference(varan_file):
    """Lit le fasta du varan et la renvoie seulement sa sequence en chaine"""
    sequence = ""
    for ligne in open(varan_file):
        ligne = ligne.strip()                # enlève le retour à la ligne
        if ligne.startswith(">"):            # on ignore l'entete
            continue
        sequence += ligne                    # on colle toutes les lignes de séquence bout à bout
    return sequence.upper()                  # tt en majuscules, au cas ou


reference = lire_reference(REFERENCE)
contigs = lire_contigs(CONTIGS)

trouves = 0  # compteur de contigs retrouvés dans la réf
for contig in contigs:
    # Un contig peut correspondre à l'un ou l'autre brin de l'ADN alors on teste aussi son rc
    if contig in reference or complement_inverse(contig) in reference:
        trouves += 1

print(trouves, "contigs sur", len(contigs), "retrouvés tels quels dans la référence")