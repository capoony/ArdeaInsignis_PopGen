#!/bin/bash
## name of Job
#PBS -N BUSCO_download_lineage
## Redirect output stream to this file.
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_download_lineage.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select 4 cores and 16gb of RAM
#PBS -l select=1:ncpus=4:mem=16gb

eval "$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Downloading BUSCO lineage aves_odb10..."
busco --download aves_odb10     --download_path "/media/inter/pipelines/busco_downloads"
