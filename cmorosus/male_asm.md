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

