Cell Ranger aligns scRNASeq data to a reference genome and counts the number of reads aligned to genes of this reference. As this analysis used 10X white-listed barcodes, I used the `count` command. Information on obtaining the mouse genome is found in my [earlier documentation.](https://github.com/MattHuff/SingleCellDocumentation_112023/wiki/Cell-Ranger)

Cell Ranger cannot be run as a For loop, so you have to submit each run individually. For this documentation, I will show the last sample run. For the sake of privacy, I am scrubbing the sample IDs.

As an additional note, Cell Ranger is listed as the "3rd" step in the documentation because there was initially a step between [[FastQC]] and here - read trimming. However, because this step removes the bar codes needed to run `count`, I skipped this step and used the raw reads. You may feel free to relabel this, and all subsequent steps, based on the lack of a trimming step in the final pipeline.

```
#!/bin/bash

#SBATCH --job-name 3_cellranger
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=80gb
#SBATCH --time=01:00:00
#SBATCH -p musc3

cd /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/3_cellranger

apptainer exec -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/3_cellranger /project/stefanoberto/musc/singularity_images/biocm-cellranger_latest.sif cellranger count --id=run_KLK_10 \
	--fastqs=/project/stefanoberto/musc/huffmat/KLKSeq_010225/raw_data/30-1121677427/00_fastq/ \
	--create-bam true \
	--sample=<sample_id> \
	--transcriptome=refdata-gex-mm10-2020-A
```