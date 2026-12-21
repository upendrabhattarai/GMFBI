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

## Annotation liftoff
#!/bin/bash

#SBATCH -p shared #serial_requeue
#SBATCH -J liftoff
#SBATCH -c 32
#SBATCH --mem=80gb
#SBATCH --open-mode=append
#SBATCH -t 01-00:00:00
#SBATCH -e %x_%j.err
#SBATCH -o %x_%j.out


export PATH="/n/home12/upendrabhattarai/bin/miniconda3/bin:$PATH"

liftoff -p 32 -g CMOR_GAv1.gff3 -o CMOR_MALE_GAv1.gff3 Cmor_male_flye_purge_assembly.fasta CMOR_GAv1.fasta

# agat_stats.txt
--------------------------------------------------------------------------------

------------------------------------- mrna -------------------------------------
Number of gene                                              4795
Number of mrna                                              5471
Number of mrnas with utr both sides                         384
Number of mrnas with at least one utr                       3035
Number of cds                                               4121
Number of exon                                              14012
Number of five_prime_utr                                    1519
Number of start_codon                                       1018
Number of stop_codon                                        1052
Number of three_prime_utr                                   1900
Number of exon in cds                                       12242
Number of exon in five_prime_utr                            1829
Number of exon in three_prime_utr                           1980
Number of intron in cds                                     8121
Number of intron in exon                                    8541
Number of intron in five_prime_utr                          310
Number of intron in start_codon                             5
Number of intron in stop_codon                              1
Number of intron in three_prime_utr                         80
Number gene overlapping                                     92
Number of single exon gene                                  2672
Number of single exon mrna                                  2895
mean mrnas per gene                                         1.1
mean cdss per mrna                                          0.8
mean exons per mrna                                         2.6
mean five_prime_utrs per mrna                               0.3
mean start_codons per mrna                                  0.2
mean stop_codons per mrna                                   0.2
mean three_prime_utrs per mrna                              0.3
mean exons per cds                                          3.0
mean exons per five_prime_utr                               1.2
mean exons per three_prime_utr                              1.0
mean introns in cdss per mrna                               1.5
mean introns in exons per mrna                              1.6
mean introns in five_prime_utrs per mrna                    0.1
mean introns in start_codons per mrna                       0.0
mean introns in stop_codons per mrna                        0.0
mean introns in three_prime_utrs per mrna                   0.0
Total gene length (bp)                                      70376111
Total mrna length (bp)                                      94424354
Total cds length (bp)                                       5082007
Total exon length (bp)                                      7639901
Total five_prime_utr length (bp)                            749128
Total start_codon length (bp)                               4374
Total stop_codon length (bp)                                4183
Total three_prime_utr length (bp)                           1808762
Total intron length per cds (bp)                            80612115
Total intron length per exon (bp)                           86784453
Total intron length per five_prime_utr (bp)                 4576201
Total intron length per start_codon (bp)                    9617
Total intron length per stop_codon (bp)                     2576
Total intron length per three_prime_utr (bp)                934711
mean gene length (bp)                                       14677
mean mrna length (bp)                                       17259
mean cds length (bp)                                        1233
mean exon length (bp)                                       545
mean five_prime_utr length (bp)                             493
mean start_codon length (bp)                                4
mean stop_codon length (bp)                                 4
mean three_prime_utr length (bp)                            952
mean cds piece length (bp)                                  415
mean five_prime_utr piece length (bp)                       410
mean three_prime_utr piece length (bp)                      914
mean intron in cds length (bp)                              9926
mean intron in exon length (bp)                             10161
mean intron in five_prime_utr length (bp)                   14762
mean intron in start_codon length (bp)                      1923
mean intron in stop_codon length (bp)                       2576
mean intron in three_prime_utr length (bp)                  11684
median gene length (bp)                                     893
median mrna length (bp)                                     1229
median cds length (bp)                                      278
median exon length (bp)                                     304
median five_prime_utr length (bp)                           205
median start_codon length (bp)                              3
median stop_codon length (bp)                               3
median three_prime_utr length (bp)                          383
median cds piece length (bp)                                278
median five_prime_utr piece length (bp)                     205
median three_prime_utr piece length (bp)                    383
median intron in cds length (bp)                            5336
median intron in exon length (bp)                           5391
median intron in five_prime_utr length (bp)                 6303
median intron in start_codon length (bp)                    632
median intron in stop_codon length (bp)                     2576
median intron in three_prime_utr length (bp)                6822
90 percentile gene length (bp)                              50524
90 percentile mrna length (bp)                              57815
90 percentile cds length (bp)                               734
90 percentile exon length (bp)                              1096
90 percentile five_prime_utr length (bp)                    870
90 percentile start_codon length (bp)                       3
90 percentile stop_codon length (bp)                        3
90 percentile three_prime_utr length (bp)                   2337
90 percentile cds piece length (bp)                         734
90 percentile five_prime_utr piece length (bp)              870
90 percentile three_prime_utr piece length (bp)             2337
90 percentile intron in cds length (bp)                     23526
90 percentile intron in exon length (bp)                    24426
90 percentile intron in five_prime_utr length (bp)          40181
90 percentile intron in start_codon length (bp)             na
90 percentile intron in stop_codon length (bp)              na
90 percentile intron in three_prime_utr length (bp)         32757
Longest gene (bp)                                           345508
Longest mrna (bp)                                           345508
Longest cds (bp)                                            27573
Longest exon (bp)                                           22588
Longest five_prime_utr (bp)                                 19430
Longest start_codon (bp)                                    53
Longest stop_codon (bp)                                     69
Longest three_prime_utr (bp)                                11559
Longest cds piece (bp)                                      22588
Longest five_prime_utr piece (bp)                           19430
Longest three_prime_utr piece (bp)                          11559
Longest intron into cds part (bp)                           233153
Longest intron into exon part (bp)                          233153
Longest intron into five_prime_utr part (bp)                223267
Longest intron into start_codon part (bp)                   5171
Longest intron into stop_codon part (bp)                    2576
Longest intron into three_prime_utr part (bp)               50531
Shortest gene (bp)                                          18
Shortest mrna (bp)                                          6
Shortest cds piece (bp)                                     1
Shortest five_prime_utr piece (bp)                          1
Shortest three_prime_utr piece (bp)                         1
Shortest intron into cds part (bp)                          4
Shortest intron into exon part (bp)                         4
Shortest intron into five_prime_utr part (bp)               23
Shortest intron into start_codon part (bp)                  346
Shortest intron into stop_codon part (bp)                   2576
Shortest intron into three_prime_utr part (bp)              34

mrna have isoforms! Here are the statistics without isoforms shortest isoforms excluded):

Number of gene                                              4795
Number of mrna                                              4818
Number of mrnas with utr both sides                         244
Number of mrnas with at least one utr                       2453
Number of cds                                               3550
Number of exon                                              11300
Number of five_prime_utr                                    1121
Number of start_codon                                       825
Number of stop_codon                                        847
Number of three_prime_utr                                   1576
Number of exon in cds                                       9842
Number of exon in five_prime_utr                            1255
Number of exon in three_prime_utr                           1618
Number of intron in cds                                     6292
Number of intron in exon                                    6482
Number of intron in five_prime_utr                          134
Number of intron in start_codon                             4
Number of intron in stop_codon                              1
Number of intron in three_prime_utr                         42
Number gene overlapping                                     89
Number of single exon gene                                  2690
Number of single exon mrna                                  2713
mean mrnas per gene                                         1.0
mean cdss per mrna                                          0.7
mean exons per mrna                                         2.3
mean five_prime_utrs per mrna                               0.2
mean start_codons per mrna                                  0.2
mean stop_codons per mrna                                   0.2
mean three_prime_utrs per mrna                              0.3
mean exons per cds                                          2.8
mean exons per five_prime_utr                               1.1
mean exons per three_prime_utr                              1.0
mean introns in cdss per mrna                               1.3
mean introns in exons per mrna                              1.3
mean introns in five_prime_utrs per mrna                    0.0
mean introns in start_codons per mrna                       0.0
mean introns in stop_codons per mrna                        0.0
mean introns in three_prime_utrs per mrna                   0.0
Total gene length (bp)                                      70376111
Total mrna length (bp)                                      68568818
Total cds length (bp)                                       4192129
Total exon length (bp)                                      6006071
Total five_prime_utr length (bp)                            513838
Total start_codon length (bp)                               3362
Total stop_codon length (bp)                                3380
Total three_prime_utr length (bp)                           1300101
Total intron length per cds (bp)                            60268668
Total intron length per exon (bp)                           62562747
Total intron length per five_prime_utr (bp)                 1727764
Total intron length per start_codon (bp)                    4446
Total intron length per stop_codon (bp)                     2576
Total intron length per three_prime_utr (bp)                316436
mean gene length (bp)                                       14677
mean mrna length (bp)                                       14232
mean cds length (bp)                                        1181
mean exon length (bp)                                       532
mean five_prime_utr length (bp)                             458
mean start_codon length (bp)                                4
mean stop_codon length (bp)                                 4
mean three_prime_utr length (bp)                            825
mean cds piece length (bp)                                  426
mean five_prime_utr piece length (bp)                       409
mean three_prime_utr piece length (bp)                      804
mean intron in cds length (bp)                              9579
mean intron in exon length (bp)                             9652
mean intron in five_prime_utr length (bp)                   12894
mean intron in start_codon length (bp)                      1112
mean intron in stop_codon length (bp)                       2576
mean intron in three_prime_utr length (bp)                  7534
median gene length (bp)                                     893
median mrna length (bp)                                     863
median cds length (bp)                                      280
median exon length (bp)                                     300
median five_prime_utr length (bp)                           205
median start_codon length (bp)                              3
median stop_codon length (bp)                               3
median three_prime_utr length (bp)                          354
median cds piece length (bp)                                280
median five_prime_utr piece length (bp)                     205
median three_prime_utr piece length (bp)                    354
median intron in cds length (bp)                            5003
median intron in exon length (bp)                           5014
median intron in five_prime_utr length (bp)                 5354
median intron in start_codon length (bp)                    527
median intron in stop_codon length (bp)                     2576
median intron in three_prime_utr length (bp)                2527
90 percentile gene length (bp)                              50524
90 percentile mrna length (bp)                              48307
90 percentile cds length (bp)                               779
90 percentile exon length (bp)                              1042
90 percentile five_prime_utr length (bp)                    822
90 percentile start_codon length (bp)                       3
90 percentile stop_codon length (bp)                        3
90 percentile three_prime_utr length (bp)                   1986
90 percentile cds piece length (bp)                         779
90 percentile five_prime_utr piece length (bp)              822
90 percentile three_prime_utr piece length (bp)             1986
90 percentile intron in cds length (bp)                     23310
90 percentile intron in exon length (bp)                    23608
90 percentile intron in five_prime_utr length (bp)          33490
90 percentile intron in start_codon length (bp)             na
90 percentile intron in stop_codon length (bp)              na
90 percentile intron in three_prime_utr length (bp)         25439
Longest gene (bp)                                           345508
Longest mrna (bp)                                           345508
Longest cds (bp)                                            27573
Longest exon (bp)                                           22588
Longest five_prime_utr (bp)                                 19430
Longest start_codon (bp)                                    53
Longest stop_codon (bp)                                     69
Longest three_prime_utr (bp)                                11414
Longest cds piece (bp)                                      22588
Longest five_prime_utr piece (bp)                           19430
Longest three_prime_utr piece (bp)                          11414
Longest intron into cds part (bp)                           233153
Longest intron into exon part (bp)                          233153
Longest intron into five_prime_utr part (bp)                132286
Longest intron into start_codon part (bp)                   3047
Longest intron into stop_codon part (bp)                    2576
Longest intron into three_prime_utr part (bp)               43095
Shortest gene (bp)                                          18
Shortest mrna (bp)                                          18
Shortest cds piece (bp)                                     1
Shortest five_prime_utr piece (bp)                          1
Shortest three_prime_utr piece (bp)                         1
Shortest intron into cds part (bp)                          4
Shortest intron into exon part (bp)                         4
Shortest intron into five_prime_utr part (bp)               23
Shortest intron into start_codon part (bp)                  346
Shortest intron into stop_codon part (bp)                   2576
Shortest intron into three_prime_utr part (bp)              34



