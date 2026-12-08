READS=/path/to/reads

#Load python 
module load python/3.11.2

#Change to directory containing input files

cd /path/to/reads

for i in $READS/*R1.fastq; do
    base=$(basename "$i"| cut -d"_" -f1 ) 
    python3 spades.py --meta -1 $READS/${base}_R1.fastq -2 $READS/${base}_R2.fastq \
    -o /path/to/output${base} \
    
done
