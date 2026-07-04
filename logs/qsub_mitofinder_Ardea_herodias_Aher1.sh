#!/bin/bash
#PBS -N MF_Ardea_herodias_Aher1
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/MitoFinder_Ardea_herodias_Aher1.log
#PBS -j oe
#PBS -l select=1:ncpus=32:mem=100gb

set -euo pipefail

echo ">>> MitoFinder: Ardea_herodias_Aher1 (raw Illumina reads)"
echo "    Read 1:    /media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/Illumina/Aher_1/Aher_1_1_trimmed.fastq.gz"
echo "    Read 2:    /media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/Illumina/Aher_1/Aher_1_2_trimmed.fastq.gz"
echo "    Reference: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/mito/refseq_genbank/all_references_combined.gb"
echo "    Started:   $(date)"

mkdir -p "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/mitofinder/Ardea_herodias_Aher1"
cd "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/mitofinder/Ardea_herodias_Aher1"

# Remove stale symlinks/files if present
rm -f reads_1.fastq.gz reads_2.fastq.gz

# Copy input files to working directory (symlinks may not work in singularity)
cp "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/Illumina/Aher_1/Aher_1_1_trimmed.fastq.gz" reads_1.fastq.gz
cp "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/Illumina/Aher_1/Aher_1_2_trimmed.fastq.gz" reads_2.fastq.gz

singularity exec --bind "/media/inter/mkapun/projects/ArdeaInsignis_PopGen:/work" "/opt/bioinformatics/containers/mitofinder_v1.4.1.sif" mitofinder \
    -1 "/work/results/mitofinder/Ardea_herodias_Aher1/reads_1.fastq.gz" \
    -2 "/work/results/mitofinder/Ardea_herodias_Aher1/reads_2.fastq.gz" \
    -j "Ardea_herodias_Aher1" \
    -o 2 \
    -r "/work/data/mito/refseq_genbank/all_references_combined.gb" \
    -p 32 \
    --override

echo "    Finished:  $(date)"
