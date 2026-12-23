#!/usr/bin/env bash
# LD pruning, PLINK PCA, and ADMIXTURE v1.3.0 across K clusters

Admixture tool: https://dalexander.github.io/admixture/news.html (si installa scaricando ed estraendo il binary file)

Steps:

-LD pruning (come al solito con plink, vedi PCA)
-Generi file plink con il comando make bed --extract file prune.in

# ADMIXTURE does not accept chromosome names that are not human chromosomes. We will thus just exchange the first column by 0
awk '{$1="0";print $0}' snp_def.bim > snp_def.bim.tmp
mv snp_def.bim.tmp snp_def.bim


Poi, se vuoi verificare qual è il migliore valore di k (cmq useremo 2): usare admixture tool con l'opzione --cv, ha questa funzione: To identify the best value of k clusters which is the value with lowest cross-validation error.
Quindi permette di provare diversi valori di k e ti restituisce l'errore associato ad ogni valore di k

Io avevo usato un ciclo così:

for K in 2 3 4
do
./bin/dist/admixture_linux-1.3.0/admixture --cv snp_def.bed $K -j42 > log${K}.out
done

Nei log poi sono riportati i vari cross validation errors.
Puoi estrarre così gli errori (se hai usato ciclo qui sopra).

awk '/CV/ {print $3,$4}' *out | cut -c 4,7-20 > $FILE.cv.error

Per plottare diversi valori di K nello stesso grafico ho usato questo script:
https://github.com/speciationgenomics/scripts/blob/master/plotADMIXTURE.r
(Questo script ha vari parametri che sono spiegati nel link qui sopra)

Io ho usato questo comando nel mio caso:

nohup Rscript plotADMIXTURE.r -p snp_def -i file.ind.pop.txt -k 4 -l ita,spain,isr &
