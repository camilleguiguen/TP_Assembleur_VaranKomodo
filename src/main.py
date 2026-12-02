from first_steps import extraire_seqs_fastq, compter_kmers, filtrer_kmers_fiables
from graph_steps import construire_unitigs
from final_steps import ecrire_fasta
from chemins import READS, CONTIGS


if __name__ == "__main__":
    k = 21
    seuil_fiabilite = 3 #si vus au moins 3 fois alors considéré comme kmer fiable (sans erreurs)

    #----------ETAPE 1 schéma : Extraire seqs du fastq------------
    reads = extraire_seqs_fastq(READS)
    print("Nombre de reads :", len(reads))
    print("Longueur du 1er read :", len(reads[0]))

    #----------ETAPE 2 schéma : Comptage et stockage des k-mers------------
    dico_kmers = compter_kmers(reads, k)
    print("K-mers distincts :", len(dico_kmers))

    #----------ETAPE 3 schéma : Gestion erreurs séquencage------------
    # histogramme : cmb de k-mers apparaissent 1, 2, 3 fois...
    histo = {}
    for kmer in dico_kmers:
        c = dico_kmers[kmer]
        histo[c] = histo.get(c, 0) + 1
    for c in sorted(histo)[:10]:
        print("  vus", c, "fois :", histo[c], "k-mers")

    fiables = filtrer_kmers_fiables(dico_kmers, seuil_fiabilite)
    print("K-mers fiables (vus >= %d) : %d" % (seuil_fiabilite, len(fiables)))

    #----------ETAPE 4-5 schéma : Construction graphe et unitigs------------
    unitigs = construire_unitigs(fiables, k)
    print("Nombre d'unitigs :", len(unitigs))
    print("Longueurs :", sorted([len(u) for u in unitigs], reverse=True))

    #----------ETAPE 6 schéma : Écriture des contigs------------
    nb_contigs = ecrire_fasta(unitigs, CONTIGS)
    print(nb_contigs, "contigs écrits dans contigs.fa")
