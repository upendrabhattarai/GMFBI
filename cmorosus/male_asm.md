#flye
#!/bin/bash
#SBATCH -p shared #sapphire #test #shared #serial_requeue
#SBATCH -J flye
#SBATCH -c 1
#SBATCH -n 20
#SBATCH --mem=150gb
#SBATCH --open-mode=append
#SBATCH -t 3-00:00:00
#SBATCH -e logs/%x_%j.err
#SBATCH -o logs/%x_%j.out


# Step 1 assembly
export PATH="/n/home12/upendrabhattarai/bin/miniconda3/bin/:$PATH"

flye --nano-hq \
        cmor_male_ont_adapter_trimmed.fastq \
        --out-dir flye_out_all_male \
        --scaffold \
        --threads 20 \
        --iterations 3


# Jellyfish
#!/bin/bash
#SBATCH -p test #shared #sapphire #test #shared #serial_requeue
#SBATCH -J jellyfish
#SBATCH -c 1
#SBATCH -n 10
#SBATCH --mem=50gb
#SBATCH --open-mode=append
#SBATCH -t 08:00:00
#SBATCH -e logs/%x_%j.err
#SBATCH -o logs/%x_%j.out


# Step 1 assembly
export PATH="/n/home12/upendrabhattarai/bin/miniconda3/bin/:$PATH"

#jellyfish count -C -m 21 -s 1000000000 -t 10 ../cmor_male_ont_adapter_trimmed.fastq -o reads.jf

jellyfish histo -t 10 reads.jf > reads.histo

# quast on the flye assembly
export PATH="/n/holyscratch01/hsph_bioinfo/users/upen/bin:$PATH"

singularity exec --cleanenv \
        /n/netscratch/hsph_bioinfo/Lab/cassandra_extavour/01.assembly/05.male_flye/flye_out_50k_male/quast_latest.sif \
        quast.py \
        -t 10 \
        --eukaryote \
        --large \
        --conserved-genes-finding \
        assembly.fasta \
        -o quast_output

# purge haplotigs on flye assembly

module load R/4.4.3-fasrc01

# Step 1 align reads
export PATH="~/bin/miniconda3/bin:$PATH"

#minimap2 -t 16 -ax map-ont \
#       ../assembly.fasta \
#       ../../50k_male_ONT_adapter_trimmed.fastq \
#       --secondary=no | samtools sort -m 5G -o aligned.bam -T tmp.ali

#purge_haplotigs hist -b aligned.bam -g ../assembly.fasta -t 16

# Third, coverage step with custom parameters, still needs path to purgehaplotigs installation as in second step
#purge_haplotigs cov -i aligned.bam.200.gencov -l 5 -m 15 -h 190 -o coverage_stats.csv

#purge_haplotigs purge -g ../assembly.fasta -c coverage_stats.csv -b aligned.bam


purge_haplotigs clip -p curated.fasta -h curated.haplotigs.fasta -t 16

# quast out on purged curated.fasta
All statistics are based on contigs of size >= 3000 bp, unless otherwise noted (e.g., "# contigs (>= 0 bp)" and "Total length (>= 0 bp)" include all contigs).

Assembly                    curated  
# contigs (>= 0 bp)         3120     
# contigs (>= 1000 bp)      3114     
# contigs (>= 5000 bp)      2916     
# contigs (>= 10000 bp)     2868     
# contigs (>= 25000 bp)     2746     
# contigs (>= 50000 bp)     2509     
Total length (>= 0 bp)      471281830
Total length (>= 1000 bp)   471276536
Total length (>= 5000 bp)   470931226
Total length (>= 10000 bp)  470594730
Total length (>= 25000 bp)  468411848
Total length (>= 50000 bp)  459723822
# contigs                   2938     
Largest contig              780366   
Total length                471020258
GC (%)                      39.42    
N50                         207492   
N90                         106070   
auN                         227560.6 
L50                         805      
L90                         2059     
# N's per 100 kbp           0.42

# Kraken on curated fasta

#SBATCH -p test #shared #serial_requeue
#SBATCH -J kraken
#SBATCH -c 1
#SBATCH -n 4
#SBATCH --mem=40gb
#SBATCH --open-mode=append
#SBATCH -t 01:00:00
#SBATCH -e logs/%x_%j.err
#SBATCH -o logs/%x_%j.out


export PATH="/n/netscratch/hsph_bioinfo/Lab/cassandra_extavour/bin/kraken2/kraken2:$PATH"
export PATH="/n/netscratch/hsph_bioinfo/Lab/cassandra_extavour/bin/kraken2/kraken2-build:$PATH"
export PATH="/n/netscratch/hsph_bioinfo/Lab/cassandra_extavour/bin/kraken2/kraken2-inspect:$PATH"
export KRAKEN2_USE_FTP=1

#kraken2-build --standard --threads 32 --db ./kraken_database
#kraken2 --db kraken_database --threads 32 --output kraken2.out --report kraken2_report.txt ../Cmor_male_flye_purge_assembly.fasta

python3 /n/netscratch/hsph_bioinfo/Lab/cassandra_extavour/bin/KrakenTools/extract_kraken_reads.py \
        -k kraken2.out \
        -s ../Cmor_male_flye_purge_assembly.fasta \
        -o ../Cmor_male_flye_purge_assembly_nobac.fasta \
        -r kraken2_report.txt \
        -t 2 \
        --exclude \
        --include-children


