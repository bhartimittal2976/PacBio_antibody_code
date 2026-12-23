#!/bin/bash

## inputs:
# $1 sequencesFile is tab of igMATpssed sequences eg Heavy_igMATpassAbs_nucleotides_tab
# $2 primerFile is tab of primer IDs and sequencess eg single_cell_Ab_primers.tab
# $3 mismatches is for agrep eg: 2
sequencesFile=$1

totalSeqs=$(wc -l < $sequencesFile)
primersFile=$2
mismatches=$3
echo  -e "\n seqeunces file = " ${sequencesFile}
echo -e "\n Total number of sequences passing pipeline = " $totalSeqs
echo -e "\n Number of mismatches = " $mismatches "\n"

# make new output directory
mkdir -p ./primer_alignment_results/${mismatches}MM/

filePrefix=./primer_alignment_results/${mismatches}MM/${mismatches}"MM_"${sequencesFile%%_*}

# remove output if already created
#rm -f $filePrefix*
rm -f $filePrefix"_primer_hits_count_tab"
#rm -f $filePrefix"_seqs_with_matching_primers.tab"
rm -f $filePrefix"_unique_seqs_with_matching_primers.tab" # remove only these as these are only ones with a >> that is concatenating
#rm -f $filePrefix"_matched_primer_seqs"
#rm -f $filePrefix"_"$primerID"_clastalwOut"

while read line; do
  
  primerID=$(echo $line | awk '{print $1}')
  primerSeq=$(echo $line | awk '{print $2}')
  rm -f $filePrefix"_"$primerID"_clastalwOut"
  ## Table summary of number of sequences aligning for each primer
  primerHitsCount=$(agrep -i -h -$mismatches $primerSeq $sequencesFile | wc -l)
  echo "${primerID}_${primerSeq}_${totalSeqs}_${primerHitsCount}"
  #primerHitsPercent=$(awk -v primerHitsCount=$primerHitsCount -v totalSeqs=$totalSeqs '{primerHitsCount/totalSeqs}')
  #echo "${primerID}_${primerSeq}_${totalSeqs}_${primerHitsCount}_${primerHitsPercent}"
  
  ##Output file: isotype_Pnumb_Pname_Direction_PCR_seqORrc_Degen_Pseq_TotalSeqs_Phits
  echo "${primerID}_${primerSeq}_${totalSeqs}_${primerHitsCount}" >> $filePrefix"_primer_hits_count_tab"
  
  ## Get all sequences that align to primers (but not the actual match as agrep doesn't do this!)
  agrep -i -h -$mismatches $primerSeq $sequencesFile |
  awk -v primerID="$primerID" -v primerSeq="$primerSeq" ' {OFS="\t"} {print $1, $2, primerIDprimerSeq}' >> $filePrefix"_seqs_with_matching_primers.tab"
  
  ### Addition to get the primer match in the sequence
  ## get match, primerID and readID
  # get SequenceID and Sequence 
  agrep -i -h -$mismatches $primerSeq $sequencesFile | sort > $filePrefix"_"$primerID"_seqs_with_matching_primers.tab"
  # get primer match  from above sequences
  cat $filePrefix"_"$primerID"_seqs_with_matching_primers.tab"|awk '{print $2}' | agrep -i -h --show-position -$mismatches $primerSeq - |
  sed 's/:/ /'| sed 's/-/ /' |awk ' {m=substr($3, $1+1,$2-$1)} {print m}' > $filePrefix"_"$primerID"_matched_primer_seqs"
  # combine them vertically: Result: |SequenceID|Sequence|PrimerMatchSequence|  
  paste $filePrefix"_"$primerID"_seqs_with_matching_primers.tab" $filePrefix"_"$primerID"_matched_primer_seqs" > $filePrefix"_"$primerID"_seqID_seq_primerMatch"
  # make it into a fasta file (with just the Sequence ID and primer match sequence
  cat $filePrefix"_"$primerID"_seqID_seq_primerMatch" | awk '{print ">"$1"\n"$3}' > $filePrefix"_"$primerID"_primerMatch.fasta"
  
  
  
  
  ### make an alignment file of matched sequences
  # clustalw -INFILE=$filePrefix"_"$primerID"_primerMatch.fasta" -OUTFILE=$filePrefix"_"$primerID"_clastalwOut" -OUTPUT=fasta
  
done < ${primersFile}

## Get all sequences that align to primers and condense to unique sequenceIDs per line with all primers that match on same line - first column is number of primers aligning to each sequence (NF-1)
awk '{print $1, $3 "_" $4}' $filePrefix"_seqs_with_matching_primers.tab" |
awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
awk '{print NF-1, $0}' > $filePrefix"_unique_seqs_with_matching_primers.tab"

echo -e "\n"


