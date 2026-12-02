# Étape 6 : écriture du fichier FASTA.


def ecrire_fasta(contigs, nom_fichier, longueur_min=0):
    """Étape 6 : écrit les contigs (du plus long au plus court) au format FASTA.
    Renvoie le nombre de contigs écrits."""
    contigs = sorted(contigs, key=len, reverse=True)
    fichier = open(nom_fichier, "w")
    numero = 0
    for contig in contigs:
        if len(contig) < longueur_min:
            continue
        fichier.write(">contig_%d longueur=%d\n" % (numero, len(contig)))
        for i in range(0, len(contig), 80):      # lignes de 80 lettres
            fichier.write(contig[i:i + 80] + "\n")
        numero += 1
    fichier.close()
    return numero

