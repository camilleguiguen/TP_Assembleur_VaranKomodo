# Étapes 1, 2 et 3 : lecture fastq, comptage kmers, filtrage.

#1
def extraire_seqs_fastq(nom_fichier):
    """Étape 1 : renvoie la liste des seq uniquement (seq = 2e ligne de tt blocs de 4)"""
    reads = []
    fichier = open(nom_fichier)
    lignes = fichier.readlines()
    fichier.close()
    for i in range(1, len(lignes), 4):  # lignes 1, 5, 9 -> saute les infos fastq hors seq
        reads.append(lignes[i].strip())
    return reads

#-------------------------------------------------------------------------------------------
#2

def complement_inverse(seq):
    """Renvoie le brin complémentaire lu à l'envers (AAGC -> GCTT)"""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    resultat = ""
    for base in seq:
        resultat = comp[base] + resultat  # on ajoute au début => inversion
    return resultat


def canonique(kmer):
    """Renvoie/choisi le plus petit (ordre alphabétique) entre le k-mer et son
    complément inverse : comme ca on compte les deux brins ensemble."""
    rc = complement_inverse(kmer)
    if kmer < rc:
        return kmer
    return rc


def compter_kmers(reads, k):
    """Étape 2 : dictionnaire {k-mer canonique : nombre d'occurrences}."""
    dico_kmers = {}
    for read in reads:
        for i in range(len(read) - k + 1):   # un read donne len-k+1 k-mers
            kmer = canonique(read[i:i + k])
            if kmer in dico_kmers:
                dico_kmers[kmer] += 1
            else:
                dico_kmers[kmer] = 1
    return dico_kmers

#-------------------------------------------------------------------------------------------
#3

def filtrer_kmers_fiables(dico_kmers, seuil_fiabilite):
    """Étape 3 : ensemble des k-mers vus au moins `seuil` fois."""
    fiables = set()
    for kmer in dico_kmers:
        if dico_kmers[kmer] >= seuil_fiabilite:
            fiables.add(kmer)
    return fiables