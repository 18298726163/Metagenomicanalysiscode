# ###########################################################
# Metagenomic Analysis Pipeline
# Data processing: quality control, host removal, taxonomic annotation, assembly, gene catalog, functional annotation
# ###########################################################

# --------------------------
# Step 1: Quality control (fastp)
# --------------------------
fastp -i sample1_1.fq.gz -I sample1_2.fq.gz -o sample1_1.clean.fq.gz -O sample1_2.clean.fq.gz

# --------------------------
# Step 2: Remove host sequences (human genome) using bowtie2 + samtools
# --------------------------
bowtie2 -p 20 -x Homo_sapiens_assembly38bowtie2 \
-1 sample1_1.clean.fq.gz -2 sample1_2.clean.fq.gz | \
samtools sort -@ 8 -O bam -o sample1.bam

# Extract unmapped (non-human) reads
samtools fastq -@ 8 -f 4 sample1.bam \
-1 sample1_nohuman.r1.fastq.gz \
-2 sample1_nohuman.r2.fastq.gz

# --------------------------
# Step 3: Taxonomic annotation with MetaPhlAn4
# --------------------------
metaphlan sample1_nohuman.r1.fastq.gz,sample1_nohuman.r2.fastq.gz \
--bowtie2db mpa \
-x mpa_vOct22_CHOCOPhlAnSGB_202403 \
--nproc 20 \
--input_type fastq \
--output_file sample1.txt \
--bowtie2out sample1.bowtie2.bz2

# --------------------------
# Step 4: Merge all sample abundance tables
# --------------------------
merge_metaphlan_tables.py *.txt > 00_merged_abundance_table.txt

# Extract abundance profiles at different taxonomic levels
grep -E '(p__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 'c__' | sed 's/|/;/g' > 01_metaphlan_phylum.txt
grep -E '(c__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 'o__' | sed 's/|/;/g' > 02_metaphlan_class.txt
grep -E '(o__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 'f__' | sed 's/|/;/g' > 03_metaphlan_order.txt
grep -E '(f__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 'g__' | sed 's/|/;/g' > 04_metaphlan_family.txt
grep -E '(g__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 's__' | sed 's/|/;/g' > 05_metaphlan_genus.txt
grep -E '(s__)|(clade_name)' 00_merged_abundance_table.txt | grep -v 't__' | sed 's/|/;/g' > 06_metaphlan_species.txt

# --------------------------
# Step 5: De novo assembly using MEGAHIT
# --------------------------
megahit -1 sample1_nohuman.r1.fastq.gz -2 sample1_nohuman.r2.fastq.gz \
-o ./sample1_megahit \
--out-prefix sample1 \
-t 8

# Filter contigs ≥ 500 bp
seqkit seq -m 500 ./sample1_megahit/sample1.contigs.fa --remove-gaps > sample1.contigs_500.fa
sed -i 's/>/>sample1_/g' sample1.contigs_500.fa

# --------------------------
# Step 6: Construct non-redundant gene catalog
# --------------------------
# Concatenate gene sequences from all samples
cat sample1_prot.faa sample2_prot.faa > prot.faa
cat sample1_nucl.fna sample2_nucl.fna > nucl.fna

# CD-HIT to build non-redundant protein gene set
cd-hit -i prot.faa -o prot_nonredundant.faa -c 0.95 -T 8 -n 5 -d 0 -aS 0.9 -g 1 -sc 1 -sf 1 -M 0

# Extract corresponding non-redundant DNA sequences
grep '>' prot_nonredundant.faa | awk -F ' ' '{print $1}' | sed 's/>//g' > prot_nonredundant.list
seqtk subseq nucl.fna prot_nonredundant.list > nucl_nonredundant.fna

# --------------------------
# Step 7: Functional annotation using eggNOG-mapper
# --------------------------
emapper.py -i prot_nonredundant.faa -o eggnog --cpu 0 --usemem

# Extract KEGG KO and Pathway information
cut -f1,12 eggnog.emapper.annotations | grep -v "^#" | sed 's/ko://g' | sed '1i gene\tko' | grep -v "-" > KEGG_KO.txt
cut -f1,13 eggnog.emapper.annotations | grep -v "^#" | sed '1i gene\tpathway' | grep -v "-" > KEGG_PATHWAY.txt

# --------------------------
# Step 8: Gene abundance quantification
# --------------------------
bwa mem -t 4 geneset_bwa sample1_nohuman.r1.fastq.gz sample1_nohuman.r2.fastq.gz | \
samtools view -bS - | \
samtools sort - > sample1_mapping_geneset.bam

samtools view -F 4 -F 256 -F 2048 sample1_mapping_geneset.bam | \
awk '{if($3!="*") print $3}' | sort | uniq -c | \
awk 'BEGIN {FS=" ";OFS="\t"} {print $2,$1}' | \
awk 'BEGIN {FS="\t";OFS="\t"} {if ($2 > 1) print $1"\t"$2; else print $1"\t0"}' | \
sed '1i gene\tcount' > sample1.count