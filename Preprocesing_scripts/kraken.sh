
# Define Paths
KRAKEN_EXE="/path/to/kraken2"
DB="/path/to/database"
INPUT_DIR="/path/to/input"
OUTPUT_DIR="/path/to/output"

mkdir -p $OUTPUT_DIR

# Run Loop
# This looks for files ending in .R1.paired.fastq in your trimmomatic output
for R1 in ${INPUT_DIR}/*.R1.paired.fastq; do
    # Get base name for output files
    BASE=$(basename $R1 .R1.paired.fastq)
    R2=${INPUT_DIR}/${BASE}.R2.paired.fastq

    echo "Processing $BASE"

    $KRAKEN_EXE --db $DB \
        --threads 56 \
        --paired \
        --report ${OUTPUT_DIR}/${BASE}.report \
        --output ${OUTPUT_DIR}/${BASE}.kraken \
        $R1 $R2
done