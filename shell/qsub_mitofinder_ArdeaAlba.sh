#!/bin/bash
## name of Job
#PBS -N MitoFinder_ArdeaAlba
## Redirect output stream to this file.
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/MitoFinder_ArdeaAlba.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select 32 cores and 50gb of RAM
#PBS -l select=1:ncpus=32:mem=50gb

echo ">>> Running MitoFinder for Ardea alba..."
echo "    Assembly:  /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/mitofinder/ArdeaAlba_GCA_045788385.fa"
echo "    Reference: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/mito/refseq_genbank/all_references_combined.gb"
echo "    Started:   $(date)"

cd "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/mitofinder"

singularity exec --bind "/media/inter/mkapun/projects/ArdeaInsignis_PopGen:/work" "/opt/bioinformatics/containers/mitofinder_v1.4.1.sif" mitofinder     -a "/work/results/mitofinder/ArdeaAlba_GCA_045788385.fa"     -j "Ardea_alba"     -o 2     -r "/work/data/mito/refseq_genbank/all_references_combined.gb"     -p 32     --override

echo "    Finished:  $(date)"
