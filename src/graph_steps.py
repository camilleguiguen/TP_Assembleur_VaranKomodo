# Étapes 4 et 5 : graphe de De Bruijn (successeurs / prédécesseurs) et unitigs.
from first_steps import complement_inverse, canonique

BASES = "ACGT"

def successeurs(kmer, fiables):
    """Étape 4 : liste des successeurs d'un k-mer.
    On enlève la 1re lettre (kmer[1:]), on essaie d'ajouter A, C, G ou T à la fin,
    et on garde ceux qui sont retrouvés dans les k-mers fiables."""
    succ = []
    suffixe = kmer[1:]
    for b in BASES:
        candidat = suffixe + b
        if canonique(candidat) in fiables:   # fiables ne contient que des canoniques
            succ.append(candidat)
    return succ


def predecesseurs(kmer, fiables):
    """Étape 4 : liste des prédécesseurs d'un k-mer.
    On enlève la dernière lettre (kmer[:-1]), on essaie d'ajouter A, C, G ou T au début."""
    pred = []
    prefixe = kmer[:-1]
    for b in BASES:
        candidat = b + prefixe
        if canonique(candidat) in fiables:
            pred.append(candidat)
    return pred


def prolonger_seq(sequence, k, fiables, visites):
    """Étape 5 : prolonge `sequence` vers la droite tant que le chemin est unique.
    A chaque pas on ajoute UNE lettre. On s'arrête si :
      - le dernier k-mer n'a pas exactement 1 successeur
      - le successeur a plusieurs prédécesseurs (jonction)
      - le successeur a déjà été utilisé (pour ne pas de tourner en rond)"""
    while True:
        dernier = sequence[-k:]                  # le k-mer au bout de la séquence
        suivants = successeurs(dernier, fiables)
        if len(suivants) != 1:
            break
        suivant = suivants[0]
        if len(predecesseurs(suivant, fiables)) != 1:
            break
        if canonique(suivant) in visites:        # déjà dans un unitig -> stop
            break
        visites.add(canonique(suivant))          # on marque ce k-mer comme utilisé
        sequence = sequence + suivant[-1]        # on ajoute la dernière lettre
    return sequence


def construire_unitigs(fiables, k):
    """Étape 5 : liste de tous les unitigs (séquences)."""
    unitigs = []
    visites = set()   # k-mers (canoniques) déjà placés dans un unitig (visités)
    for kmer in sorted(fiables):   
        if kmer in visites:        # déjà dans un unitig -> on refait pas
            continue
        visites.add(kmer)          # ce k-mer = départ d'un nouvel unitig
        droite = prolonger_seq(kmer, k, fiables, visites)   # vers la droite
        
        # vers la gauche : on retourne la séquence (complément inverse),
        retournee = complement_inverse(droite)
        # on prolonge à droite, puis on la remet à l'endroit
        retournee = prolonger_seq(retournee, k, fiables, visites)
        unitigs.append(complement_inverse(retournee))
    return unitigs


if __name__ == "__main__":
    # Test sur exemple cam papier avec des 4-mers
    from first_steps import compter_kmers
    k = 4
    reads = ["ATTGCTAACT", "TGCTCC"]
    print("reads de l'exemple : ", reads)
    fiables = set(compter_kmers(reads, k))       # seuil 1 : on garde tout
    print("k-mers fiables triés (sans filtres):", sorted(fiables))
    print("successeurs de TGCT :", successeurs("TGCT", fiables))
    print("prédécesseurs de GCTA :", predecesseurs("GCTA", fiables))
    print("unitigs :", construire_unitigs(fiables, k))
