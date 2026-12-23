#!/bin/bash

## Purpose: Generate eg 1MM minus 0MM primer matches

## Inputs: ================================================================================
# $1 sequencesFile is tab of igMATpssed sequences eg Heavy_igMATpassAbs_nucleotides_tab
# $2 primerFile is tab of primer IDs and sequencess eg single_cell_Ab_primers.tab
# $3 mismatches is for agrep eg: 2

#sequencesFile="Heavy_igMATpassAbs_nucleotides_tab"
#sequencesFile="Light_igMATpassAbs_nucleotides_tab"
sequencesFile=$1

primersFile="single_cell_Ab_primers.tab"

#mismatches=1

## creating 2 mismatches to find differences between the two
mmA=0 # mismatch A
mmB=1 # mismatch B

## Code: ===================================================================================
# Number of sequences queried
totalSeqs=$(wc -l < $sequencesFile)

echo  -e "\n seqeunces file = " ${sequencesFile}
echo -e "\n Total number of sequences passing pipeline = " $totalSeqs


# make new output directory if it doesn't already exist
#mkdir -p ./primer_alignment_results/${mismatches}MM/
mkdir -p "primer_alignment_results/MMsets/1MM_minus_0MM/"${sequencesFile%%_*}
#filePrefix=./primer_alignment_results/${mismatches}MM/${mismatches}"MM_"${sequencesFile%%_*}
filePrefix="primer_alignment_results/MMsets/1MM_minus_0MM/${sequencesFile%%_*}/"

# remove output if already created
#rm -f $filePrefix*
#rm -f $filePrefix"_primer_hits_count_tab"
#rm -f $filePrefix"_seqs_with_matching_primers.tab"
#rm -f $filePrefix"_unique_seqs_with_matching_primers.tab" # remove only these as these are only ones with a >> that is concatenating
#rm -f $filePrefix"_matched_primer_seqs"
#rm -f $filePrefix"_"$primerID"_clastalwOut"
rm -f ${filePrefix}${sequencesFile%%_*}*

#line="IgY_406_HPYC3_Reverse_PCR1_Seq_NonDegen GGACGAAGGGGACAACAG"

while read line; do

  primerID=$(echo $line | awk '{print $1}')
  primerSeq=$(echo $line | awk '{print $2}')

  ## Table summary of number of sequences aligning for each primer
  #primerHitsCount=$(agrep -i -h -$mismatches $primerSeq $sequencesFile | wc -l)
  primerHitsCountmmA=$(agrep -i -h -$mmA $primerSeq $sequencesFile | wc -l)
  primerHitsCountmmB=$(agrep -i -h -$mmB $primerSeq $sequencesFile | wc -l)
  echo "${primerID}_${primerSeq}_${totalSeqs}_MM${mmA}_${primerHitsCountmmA}"
  echo "${primerID}_${primerSeq}_${totalSeqs}_MM${mmB}_${primerHitsCountmmB}"
  
  #primerHitsPercent=$(awk -v primerHitsCount=$primerHitsCount -v totalSeqs=$totalSeqs '{primerHitsCount/totalSeqs}')
  #echo "${primerID}_${primerSeq}_${totalSeqs}_${primerHitsCount}_${primerHitsPercent}"

  ##Output file: isotype_Pnumb_Pname_Direction_PCR_seqORrc_Degen_Pseq_TotalSeqs_Phits
  #echo "${primerID}_${primerSeq}_${totalSeqs}_${primerHitsCount}" >> $filePrefix"_primer_hits_count_tab"

  ## Get all sequences that align to primers (but not the actual match as agrep doesn't do this!)
  #agrep -i -h -$mismatches $primerSeq $sequencesFile |
  #awk -v primerID="$primerID" -v primerSeq="$primerSeq" ' {OFS="\t"} {print $1, $2, primerIDprimerSeq}' >> $filePrefix"_seqs_with_matching_primers.tab"

  ###### Addition to get the primer match in the sequence -------------------------------------------------------------------------------------------------------------------------
 
  ##### Mismatch A
  agrep -i -h -$mmA $primerSeq $sequencesFile | sort > "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqs_with_matching_primers.tab"
  # get primer match  from above sequences
  cat "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqs_with_matching_primers.tab"|awk '{print $2}' | agrep -i -h --show-position -$mmA $primerSeq - |
  sed 's/:/ /'| sed 's/-/ /' |awk ' {m=substr($3, $1+1,$2-$1)} {print m}' > "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_matched_primer_seqs"
  # combine them vertically: Result: |SequenceID|Sequence|PrimerMatchSequence|
  paste \
  "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqs_with_matching_primers.tab" \
  "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_matched_primer_seqs" \
  > "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqID_seq_primerMatch"
  # make it into a fasta file (with just the Sequence ID and primer match sequence
  cat "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqID_seq_primerMatch" | awk '{print ">"$1"\n"$3}' > "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_primerMatch.fasta"
  
  #### Mismatch B
  agrep -i -h -$mmB $primerSeq $sequencesFile | sort > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqs_with_matching_primers.tab"
  # get primer match  from above sequences
  cat "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqs_with_matching_primers.tab"|awk '{print $2}' | agrep -i -h --show-position -$mmB $primerSeq - |
  sed 's/:/ /'| sed 's/-/ /' |awk ' {m=substr($3, $1+1,$2-$1)} {print m}' > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_matched_primer_seqs"
  # combine them vertically: Result: |SequenceID|Sequence|PrimerMatchSequence|
  paste \
  "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqs_with_matching_primers.tab" \
  "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_matched_primer_seqs" \
  > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqID_seq_primerMatch"
  # make it into a fasta file (with just the Sequence ID and primer match sequence
  cat "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqID_seq_primerMatch" | awk '{print ">"$1"\n"$3}' > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_primerMatch.fasta"

  ##### 1MM minus 0MM Sequences -------------------------------------------------------------------------
  comm -23 \
    <(sort "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerID}_seqID_seq_primerMatch") \
    <(sort "${filePrefix}${sequencesFile%%_*}_${mmA}MM_${primerID}_seqID_seq_primerMatch") |
    awk '{print ">"$1"\n"$3 }' > "${filePrefix}${sequencesFile%%_*}_Only_${mmB}MM_${primerID}_primerMatch.fasta"
  
  ### make an alignment file of matched sequences
  # clustalw -INFILE=$filePrefix"_"$primerID"_primerMatch.fasta" -OUTFILE=$filePrefix"_"$primerID"_clastalwOut" -OUTPUT=fasta
done < ${primersFile}


##### Convert Reverse Complement Matches to +ve Strand sequence - to add to +ve strand sequences of same primer ============================================
for rc_fasta in $filePrefix/*Only*_RC_*.fasta; do
  seqtk seq -r $rc_fasta > ${rc_fasta%%.*}"_pos_compl.fasta"
done

##### Combine Reverse Complement (converted) with positive strand seqs  ==================================================

## N.B. Label all with "prePFM"

### For Non-degenerate files -----------------------------------------------

### Non-degenerate primers List
cat $primersFile | awk '$1 ~ "_NonDegen" {print $0}' > non_degen_primers_list
cat non_degen_primers_list | awk '{print $1}' > non_degen_primers_ids
cat non_degen_primers_list | awk '{print $1}' | sed 's/_Seq.*//' | sed 's/_RC.*//' | uniq > non_degen_primers_stub
# combine Seq and RC(converted)
while read primerStub; do
  #echo $primerStub
  for file in ${filePrefix}*Only_*${primerStub}*; do
    #get +ve and reverse complement  converted sequence pairs
    if [[ $file == *_Seq_* ]]
    then
      cat ${file} >> "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerStub}_nondegen_comb_prePFM.fasta"
    elif [[ $file == *pos_compl* ]]
    then
      cat ${file} >> "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerStub}_nondegen_comb_prePFM.fasta"
    fi
  done
done < non_degen_primers_stub

### For Degen Primers List ----------------------------------------------------------------------------------
cat $primersFile | awk '$1 ~ "_Degen" {print $0}' > degen_primers_list
cat degen_primers_list | awk '{print $1}' > degen_primers_ids
cat degen_primers_list | awk '{print $1}' | sed 's/_Seq.*//' | sed 's/_RC.*//' | uniq > degen_primers_stub

## copy all to individual prePFM files --------------
while read degenPrimer; do
  #echo $degenPrimer
  for file in ${filePrefix}*Only_*${degenPrimer}*; do
    #get +ve and reverse complement  converted sequence pairs
    if [[ $file == *_Seq_* ]]
    then
      cat ${file} > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${degenPrimer}_degen_indiv_prePFM.fasta"
    elif [[ $file == *pos_compl* ]]
    then
      cat ${file} > "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${degenPrimer}_degen_indiv_prePFM.fasta"
    fi
  done
done < degen_primers_ids

## Concatenate all with same primer number -------------
while read primerStub; do
  #echo $primerStub
  for file in ${filePrefix}*Only_*${primerStub}*; do
    #get +ve and reverse complement  converted sequence pairs
    if [[ $file == *_Seq_* ]]
    then
      cat ${file} >> "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerStub}_degen_comb_prePFM.fasta"
    elif [[ $file == *pos_compl* ]]
    then
      cat ${file} >> "${filePrefix}${sequencesFile%%_*}_${mmB}MM_${primerStub}_degen_comb_prePFM.fasta"
    fi
  done
done < degen_primers_stub


# testing
while read primerStub; do
  for file in ${filePrefix}*Only_*${primerStub}*; do
    echo $file
  done
done < degen_primers_stub


## Get all sequences that align to primers and condense to unique sequenceIDs per line with all primers that match on same line - first column is number of primers aligning to each sequence (NF-1)
#awk '{print $1, $3 "_" $4}' $filePrefix"_seqs_with_matching_primers.tab" |
#awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
#awk '{print NF-1, $0}' > $filePrefix"_unique_seqs_with_matching_primers.tab"

#echo -e "\n"


