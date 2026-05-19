#!/bin/bash
# Download FASTQ files from ENA
mkdir -p data/raw_fastq
cd data/raw_fastq
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/088/SRR11937488/SRR11937488_1.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/088/SRR11937488/SRR11937488_2.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/089/SRR11937489/SRR11937489_1.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/089/SRR11937489/SRR11937489_2.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/090/SRR11937490/SRR11937490_1.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/090/SRR11937490/SRR11937490_2.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/091/SRR11937491/SRR11937491_1.fastq.gz
wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR119/091/SRR11937491/SRR11937491_2.fastq.gz
# 重命名
mv SRR11937488_1.fastq.gz control_rep1_R1.fastq.gz
mv SRR11937488_2.fastq.gz control_rep1_R2.fastq.gz
mv SRR11937489_1.fastq.gz control_rep2_R1.fastq.gz
mv SRR11937489_2.fastq.gz control_rep2_R2.fastq.gz
mv SRR11937490_1.fastq.gz heat_rep1_R1.fastq.gz
mv SRR11937490_2.fastq.gz heat_rep1_R2.fastq.gz
mv SRR11937491_1.fastq.gz heat_rep2_R1.fastq.gz
mv SRR11937491_2.fastq.gz heat_rep2_R2.fastq.gz
echo "Download and rename completed."
