# Exercice 6 : mesure du temps d'exécution de l'assembleur sur le varan
import time
import statistics
from first_steps import extraire_seqs_fastq, compter_kmers, filtrer_kmers_fiables
from graph_steps import construire_unitigs
from final_steps import ecrire_fasta
from chemins import READS, CONTIGS

NB_EXECUTIONS = 20
K = 21
SEUIL = 3


def assembler():
    """Lance toutes les étapes et renvoie le temps de chaque étape."""
    temps = {}

    t = time.perf_counter()
    reads = extraire_seqs_fastq(READS)
    temps["1 lecture"] = time.perf_counter() - t

    t = time.perf_counter()
    dico_kmers = compter_kmers(reads, K)
    temps["2 comptage"] = time.perf_counter() - t

    t = time.perf_counter()
    fiables = filtrer_kmers_fiables(dico_kmers, SEUIL)
    temps["3 filtrage"] = time.perf_counter() - t

    t = time.perf_counter()
    unitigs = construire_unitigs(fiables, K)
    temps["4-5 unitigs"] = time.perf_counter() - t

    t = time.perf_counter()
    ecrire_fasta(unitigs, CONTIGS)
    temps["6 ecriture"] = time.perf_counter() - t

    return temps


if __name__ == "__main__":
    assembler()                       # une exécution à blanc (cache disque)
    totaux = []
    par_etape = {}
    for i in range(NB_EXECUTIONS):
        debut = time.perf_counter()
        temps = assembler()
        totaux.append(time.perf_counter() - debut)
        for nom in temps:
            par_etape.setdefault(nom, []).append(temps[nom])

    print("Nombre d'exécutions :", NB_EXECUTIONS)
    print("Temps total moyen   : %.3f s" % statistics.mean(totaux))
    print("Écart-type          : %.3f s" % statistics.stdev(totaux))
    print("Min / max           : %.3f s / %.3f s" % (min(totaux), max(totaux)))
    print("Temps moyen par étape :")
    for nom in par_etape:
        print("  %-12s %.3f s" % (nom, statistics.mean(par_etape[nom])))
