#!/bin/bash

##### igMAT won't work with stop codons (does not annotate these reads) to few reads passing as lots of stop codons
#### So am converting stop codon asterisk to an N and running all reading frames
### Take file with all 6 reading frames, transpose a star (stop codon) to an N, then run igMAT and rest of code to strip to sequence after FR4 region


file=all_samples

while read chainfile; do

  cat merged_translated_${chainfile%%.*}.fa | fasta-tabular | tr '*' 'N' | awk '{print ">"$1"_"$2"\n"$3}' > translated6fr_star_to_N_${chainfile%%.*}.fa

  /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/igmat run \
    --bit_score_threshold 0 \
    --verbose \
    -p 1 \
    -i translated6fr_star_to_N_${chainfile%%.*}.fa \
    -an ${file}_All_Contigs_GREMLIN_${chainfile%%.*} \
    --log ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 \
    -hp /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/ > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log2


  awk '{FS=" "} {OFS="\t"} {print $1, $2, $3, $1 "_" $4}' ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.bed > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed
  samtools faidx ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa
  bedtools getfasta -fi ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa -bed ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed -fo ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta -name

  # #### Get AA Sequence after FR4 =======================


  ## pulls out ID and position of last AA in FR4
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR4" - | tr ':' ' ' | awk '{print $2"-"$3}' | tr '-' ' ' | awk '{print $1, $3}' > FR4_coordinates_${chainfile%%.*}.tmp

  ## join the full sequence to this coordinates file
  join -a1 -o 0,1.2,2.2  <(sort -k1,1 FR4_coordinates_${chainfile%%.*}.tmp) <(cat  translated6fr_star_to_N_${chainfile%%.*}.fa | fasta-tabular | sort -k1,1 ) > FR4_coordinates_fullAAseq_${chainfile%%.*}.tmp

  ### cut the AA sequence at the coordinates
  cat FR4_coordinates_fullAAseq_${chainfile%%.*}.tmp | awk ' {g=substr($3,$2,length($3))} {print ">"$1"\n"g}' > postFR4seq_${chainfile%%.*}.fa

  ### Cut sequence to max length of heavy and cut sequence to max of light BUT ONLY IF SEQUENCE IS LONGER THAN THIS

  if [ ${chainfile} == "HEAVYchain.fasta" ]; then
    # If Heavy chain is < 447 AA (maximum size of refseq Heavy chain isotypes) then keep it as is, else cut it to this size
    cat postFR4seq_${chainfile%%.*}.tab.tmp | 
    awk '{
      {g=substr($2,1,446)} 
      if(length($2)<447) {
        print $1, $2
      } else {
        print $1, g
      }
    }' > postFR4seq_max_${chainfile%%.*}.tab.tmp 
   elif [ ${chainfile} == "LIGHTchain.fasta" ]; then
    # If Litht chain is < 104 AA (maximum size of refseq Light chain isotypes) then keep it as is, else cut it to this size
    cat postFR4seq_${chainfile%%.*}.tab.tmp | 
    awk '{
      {g=substr($2,1,103)} 
      if(length($2)<104) {
        print $1, $2
      } else {
        print $1, g
      }
    }' > postFR4seq_max_${chainfile%%.*}.tab.tmp 
  fi

  ## create fastas
  cat  postFR4seq_max_${chainfile%%.*}.tab.tmp | awk '{print ">"$1"\n"$2}' >  postFR4seq_max_${chainfile%%.*}.fasta


done < CHAINLIST

