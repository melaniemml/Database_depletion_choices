READS=/path/to/reads
RESULTS=/path/to/output
TRIMMO=/path/to/trimmomatic

#Load Java
module load jdk/1.8.0

#Change pattern to appropriate file naming structure

for R1 in $READS/*_R1.fq; do
    base=$(basename "$R1"| cut -d"_" -f1) 
    java -jar $TRIMMO/trimmomatic-0.40.jar PE -phred33 \
    $READS/${base}_R1.fq $READS/${base}_R2.fq \
    $RESULTS/${base}.R1.paired.fastq $RESULTS/${base}.R1.unpaired.fastq \
    $RESULTS/${base}.R2.paired.fastq $RESULTS/${base}.R2.unpaired.fastq \
    ILLUMINACLIP:$TRIMMO/adapters/NexteraPE-PE.fa:2:30:10 \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:100
done