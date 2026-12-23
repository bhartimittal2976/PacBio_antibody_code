#!/usr/bin/env Rscript

### From primer-matching prePFM.fasta files, create Position Frequency Matrices (PFMs) and Sequence Logo plots

# setwd="/mnt/lustre/RDS-ephemeral/jarman/projects/IMBIN028_PacBio_Gallus/TPI_KR_ENQ-5235_A_02_Batch_25_11_2022/Project_Analysis/pipeline_processing/all_samples/clusMSA_resultsALL_all_samples_AA/sixFrames/primer_alignment/primer_alignment_results/MMsets/1MM_minus_0MM/Heavy/PFM"


#library(readr)
library(ggplot2)
library(ggseqlogo)
library(Biostrings)

files <- list.files(pattern="*_prePFM.fasta")

for(i in files){
  if (!file.size(i) == 0){
    filebasename <- tools::file_path_sans_ext(i)
    ## Read fasta into a DNAStringSet
    raw_seqs <- readDNAStringSet(i)
    ## Position Frequency Matrix with Numbers
    consensus_raw_baseOnly <- consensusMatrix(raw_seqs, baseOnly=TRUE)
    write.csv(consensus_raw_baseOnly, paste0(filebasename,".pfm.csv"))
    ## Position Frequency Matrix with Probabilities
    consensus_raw_baseOnly_prob <- consensusMatrix(raw_seqs,baseOnly=TRUE,as.prob=TRUE)
    write.csv(consensus_raw_baseOnly_prob, paste0(filebasename,".pfm.prob.csv"))
    ## Sequence Logo plot from ggseqlogo
    glplot2_raw <- ggplot() + geom_logo(consensus_raw_baseOnly, seq_type="dna", method="probability" ) + theme_logo()
    glplot2_raw
    ggsave(filename=paste0(filebasename,".seqlogo.pdf"), device="pdf")
  }
}



