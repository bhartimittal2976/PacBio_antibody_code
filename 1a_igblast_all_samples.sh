#!/bin/bash
#For whole rep data initial processing, generate Ab seqs and annotate with meta data (specific for the gates whole rep)

Usage () { echo "Usage: $0 <Options>
	Mandatory:
		-q PATH TO FILE - Where is/do you want the data? If -s is YES then the path to the fasta
		-r PATH TO READ FILE - Path to the pair of fastq files (optional if -s is YES)
	Optional:
		-s YES Input is fasta of sequences and so does not need QC and merge
		-m PATH TO METADATA (tab seperated. If none leave blank and will be ignored)
		-p YES Runs through the agrep isotype code block. Note that the correct primers will need to be inserted manually. If not used then will run through awk line which adds generic isotype entry to all records.
" ;
}

#Set the starting directory.
DIR=`pwd`

#Getopts for putting file path on command line
while getopts 'q:r:s:m:p:' opt ; do
case $opt in
	q) FILE=$OPTARG ;;
	r) READPATH=$OPTARG ;;
	s) FASTAINPUT=$OPTARG ;;
	m) METADATA=$OPTARG ;;
	p) primersknown=$OPTARG ;;
esac
done

#If file exists then start otherwise exit
if [ -n "$FILE" ]; then 
  if [ -s ${FILE} ]; then
    echo "FILE exists"
  else
    echo "FILE does not exist or is zero"
  exit 1 
  fi
fi

#if [ -n "$FASTAINPUT" ]; then
#echo "Skipping initial cd"
#else
#cdcd ${FILE} ${FILE}
#fi
## mj fasta input change
cd ${FILE}


#Sort out the file name varaible by removing the slashes and full path
file1=$(basename "$FILE")
file=${file1%%/*}
echo "FILE var is: ${file}"

#Set middle directory
readDIR=`pwd`

#Set working directory for this sample. If it already exists remove it and start again
SUBDIR=clusMSA_resultsALL_${file}_AA
if [ -d ${SUBDIR} ] ; then
	rm -r ${SUBDIR}
        mkdir ${SUBDIR}
	cd    ${SUBDIR}
else
        mkdir ${SUBDIR}
        cd    ${SUBDIR}
fi

#if input is fasta and -s option has been used skip the QC and merge steps
if [ -n "$FASTAINPUT" ]; then

  echo "SKIPPING QC AND JOIN"
  ## mj fasta input chnage
  #cp ${FILE} Sequences.fasta
  cp ${FILE}/*.fasta  Sequences.fasta 
  cat Sequences.fasta | fasta-tabular > Sequences.tab

else

  ##Copy the read file to here (it makes cleaning up easier without the risk of deleting through symlinks)
  cp ${readDIR}/*R1*.fastq.gz ./
  cp ${readDIR}/*R2*.fastq.gz ./


  #Set up variables for the read files
  workDIR=`pwd`
  sub1=*R1*.fastq.gz
  sub2=*R2*.fastq.gz
  echo "sub1 is " ${sub1}
  echo "sub2 is " ${sub2}
  echo ${workDIR}

  #Work out number of reads 
  R1reads=`echo $(zcat ../${sub1} | wc -l)/4 | bc`
  AllReads=`echo "scale=5; "${R1reads}*2 | bc`


  echo "QC timming"
  trim_galore --paired --retain_unpaired -q 30 ${sub1} ${sub2}

  echo "FLASH merge read pairs"
  ##Merge overlapping reads
  /data/robinson/bin/FLASH-1.2.11-Linux-x86_64/flash -O -M 300 *R1*_val_1.fq.gz *R2*_val_2.fq.gz
  #Below used if wanting to look at unmerged reads, commented out for now
  #/data/robinson/bin/FLASH-1.2.11-Linux-x86_64/flash -O -M 300 -To *R1*_val_1.fq.gz *R2*_val_2.fq.gz 
  #awk '{if ($5!="") {print $1"_"$2, $3, $5}}' out.readsAndPairs.tab | awk '{for (i=1; i<=NF; i++) {print $1, $i}}' | awk '{if ($1!=$2) {print $0}}' | awk '{print ">"$1"\n"$2}' > FILE${file}_NONmerged


  ###Convert fastq files into fasta for running through BLAST, IgMAT.
  seqtk seq -A out.extendedFrags.fastq | fasta-tabular | awk '{OFS=""} {print ">"$1"-"$2"\n"$3}' > Sequences.fasta
  seqtk seq -A out.extendedFrags.fastq | fasta-tabular | awk '{OFS="\t" } {print $1"-"$2, $3}' > Sequences.tab

fi




#Seperate the heavy and light chain nucleotide sequences and assign VDJ (NOTE SPECIES SPECIFIC DATABASES USED)
echo "NT BLASTING"
sed -i 's/?/N/g' Sequences.fasta
#NEW; maybe try sorting VDJ out seperately and joining together. top 5 genes used
## mj comment: this is orgiginal line from Dan
#igblastn -query Sequences.fasta -germline_db_V /data/robinson/Bos_IMGT/nucl/Bos_V_nt_IMGT_21112019.fa -germline_db_D /data/robinson/Bos_IMGT/nucl/Bos_D_ntIMGT.fa -germline_db_J /data/robinson/Bos_IMGT/nucl/Bos_J_ntIMGT.fa -outfmt "7 qseqid sseqid qstart pident qlen length mismatch bitscore evalue qseq sseq qend sstart send" -out ${file}_contigs_IGBLASTn -num_threads 1 -num_alignments_V 5 -num_alignments_D 5 -num_alignments_J 5

## mj comment: ensure that the 8th column (including the 7) in -outfmt is mismatch as this is what is pulled out in the awk $8 code below it in the cat statements that make the V_temp and Germling_genes
igblastn -query Sequences.fasta \
  -germline_db_V /mnt/lustre/RDS-live/jarman/projects/spp_fasta/Gallus/Gal_IMGT/Gallus_IGV.fa \
  -germline_db_D /mnt/lustre/RDS-live/jarman/projects/spp_fasta/Gallus/Gal_IMGT/Gallus_IGD.fa \
  -germline_db_J /mnt/lustre/RDS-live/jarman/projects/spp_fasta/Gallus/Gal_IMGT/Gallus_IGJ.fa \
  -outfmt "7 qseqid sseqid qstart pident qlen length mismatch bitscore evalue qseq sseq" \
  -out ${file}_contigs_IGBLASTn \
  -num_threads 1 \
  -num_alignments_V 1 \
  -num_alignments_D 1 \
  -num_alignments_J 1



### print out the contig name, whether it was rev or for orientation and then remove the reverse annotation from the contig name to enable join
awk '{if ($0~"Query" || $1~"IG" || $0~"# 0 hits found") {print $0}}' ${file}_contigs_IGBLASTn | paste -s -d' \n' | 
awk '$4~"V" && $4~"IG" {print $3, $4 >> "Vgenes"} $4~"D" && $4~"IG" {print $3, $4 >> "Dgenes"} $5~"D" && $5~"IG" {print $3, $5 >> "Dgenes"} $4~"J" && $4~"IG" {print $3, $4 >> "Jgenes"} $5~"J" && $5~"IG" {print $3, $5 >> "Jgenes"} $6~"J" && $6~"IG" {print $3, $6 >> "Jgenes"}'

cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="V") {print $2, $8}}' | sed 's/reversed|//g' | awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Vgenes) <(sort -k1,1 -) > V_temp

cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="D") {print $2, $8}}' | sed 's/reversed|//g' | awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Dgenes) <(sort -k1,1 -) > D_temp

cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="J") {print $2, $8}}' | sed 's/reversed|//g' | awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Jgenes) <(sort -k1,1 -) > J_temp


join -a1 -a2 -o 0,1.2,1.3,2.2,2.3 -e "NoneAssigned" <(sort -k1,1 V_temp) <(sort -k1,1 D_temp) |
join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,2.2,2.3 -e "NoneAssigned" <(sort -k1,1 -) <(sort -k1,1 J_temp) > ${file}_Germline_genes

awk '{print $1, $2, $4, $6}' ${file}_Germline_genes > ${file}_geneusage
awk '{if ($2~"H") {print $1 >> "HEAVYids"} else if ($2~"L" || $2~"K") {print $1 >> "LIGHTids"}}' ${file}_Germline_genes
join <(cat HEAVYids | sort | uniq | sort -k1,1) <(cat Sequences.fasta | fasta-tabular | sort -k1,1) | awk '{OFS=""} {print ">"$1"\n"$2}' > HEAVYchain.fasta
join <(cat LIGHTids | sort | uniq | sort -k1,1) <(cat Sequences.fasta | fasta-tabular | sort -k1,1) | awk '{OFS=""} {print ">"$1"\n"$2}' > LIGHTchain.fasta



#Run the heavy chain file first then the light chain file. Used printf to make  alist file so no doubt which file is used.
printf "HEAVYchain.fasta\nLIGHTchain.fasta\n" > CHAINLIST


### mj: Loop through HEAVYchain.fasta and LIGHTchain.fasta
while read chainfile; do

  ### mj ammendment - Get all 6 Reading Frames here then below find seqs with no stop in specified number of bps 
  ##Translate to all ORFs and filter out seqs with stop codons
  /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/translate6frames.sh in=${chainfile} out=merged_translated_${chainfile%%.*}.fa
  #cat merged_translated_${chainfile%%.*}.fa | fasta-tabular | grep -v '*' | awk '{print ">"$1"\n"$3}' > all.translated.filt_${chainfile%%.*}.fa

  ## add igblastn chain annotation to id and duplicate the sequence to use as one to cut to first 233AA to find no stop codons (duplicate to be removed afterwards)
  cat merged_translated_${chainfile%%.*}.fa | fasta-tabular | awk '{print $1"_HEAVYchain",$2,$3, $3}' > sixframe_translated_${chainfile%%.*}.tab_tmp

  ## substring of duplicate AAseq $3 from 1-233
  cat sixframe_translated_${chainfile%%.*}.tab_tmp | awk '{s=substr($3,1,233)}{print $1,$2,s}' > cut_${chainfile%%.*}.tab_tmp

  ## Select sequences with no stop codons in first 233AA (699bp) and remove substring sequence
  cat cut_${chainfile%%.*}.tab_tmp |  awk '$3 !~ "*"' | awk '{print ">"$1"\n"$3}' > all.translated.filt_${chainfile%%.*}.fa


  ### Run IgMAT to annotate the Ab regions. Output TSV of the full AA seq and the region AA breakdown.
  echo "Running IgMAT"
  ## mj comment: igmat run parameters - N.B. not providing --model cattle, so will revert to IMGT (which is about 10 species) - not sure if I need to build a Gallus gallus dataset and how - talk to Giuseppe Maccari?
  /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/igmat run \
    --bit_score_threshold 0 \
    --verbose \
    -p 1 \
    -i all.translated.filt_${chainfile%%.*}.fa \
    -an ${file}_All_Contigs_GREMLIN_${chainfile%%.*} \
    --log ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 \
    -hp /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/ > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log2

  awk '{FS=" "} {OFS="\t"} {print $1, $2, $3, $1 "_" $4}' ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.bed > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed
  samtools faidx ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa
  bedtools getfasta -fi ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa -bed ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed -fo ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta -name



  #### Get AA Sequence after FR4 =======================

  ## pulls out ID and position of last AA in FR4
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR4" - | tr ':' ' ' | awk '{print $2"-"$3}' | tr '-' ' ' | awk '{print $1, $3}' > FR4_coordinates_${chainfile%%.*}.tmp

  ## join the full sequence to this coordinates file
  join -a1 -o 0,1.2,2.2  <(sort -k1,1 FR4_coordinates_${chainfile%%.*}.tmp) <(cat all.translated.filt_${chainfile%%.*}.fa | fasta-tabular | sort -k1,1 ) > FR4_coordinates_fullAAseq_${chainfile%%.*}.tmp

  ### cut the AA sequence at the coordinates
  cat FR4_coordinates_fullAAseq_${chainfile%%.*}.tmp | awk ' {g=substr($3,$2,length($3))} {print ">"$1"\n"g}' > postFR4seq_${chainfile%%.*}.fa




done < CHAINLIST









