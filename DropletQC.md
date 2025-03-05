[DropletQC](https://github.com/powellgenomicslab/DropletQC) calculates the nuclear fraction (NF) score for each cell bar code in a single-cell experiment. This can be used to filter out "empty" droplets with ambient RNA or droplets containing damaged cells. We will use these results to help filter out cells during the Seurat initialization steps.

This step, like Cell Ranger, is run one file at a time. The final file is shown here, with sample names scrubbed:

```
#!/bin/bash

#SBATCH --job-name=3_dropletQC_sample9
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --mem=200gb
#SBATCH --time=04:00:00
#SBATCH -p musc3

cd /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/5_dropletQC

singularity exec -B /project/stefanoberto/musc:/project/stefanoberto/musc --pwd /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/5_dropletQC /project/stefanoberto/musc/singularity_images/misc_tools/dropletQC.sif \
	Rscript /project/stefanoberto/musc/reference/tools/NF_dropletQC.R \
	--annotation_path /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/3_cellranger/refdata-gex-mm10-2020-A/genes/genes.gtf  \
	--bam_file /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/3_cellranger/run_KLK_10/outs/possorted_genome_bam.bam \
	--barcodes /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/3_cellranger/run_KLK_10/outs/raw_feature_bc_matrix/barcodes.tsv.gz  \
	--sample_name 9_<sample_id> \
	--output_path /project/stefanoberto/musc/huffmat/KLKSeq_010225/analysis/5_dropletQC
```

Note: This step can be run before or after [[Cellbender]], as the outputs of DropletQC are not contingent on the outputs of Cellbender or vice versa. Additionally, while this was the 10th sample run on Cell Ranger, it is the 9th sample overall due to a quirk regarding numerical indexing. The final sample is "sample 10", but this sample is often placed after "sample 1." Keep this in mind throughout the analysis, as this issue carries over to R.

Once the Droplet QC files are copied, open a new terminal window and set the working directory to a known location on your computer. Within this directory, run the following command to copy the DropletQC outputs:

```
setwd ~/Downloads/KLK_scRNASeq_010225/4_cellbender/DropletQC/
rsync -avzh -e ssh "<user_id>@hpcdtn01.rcd.clemson.edu:/path/to/results/KLKSeq_010225/analysis/5_dropletQC/*.csv
```