[TOC]

# QIIME2 2026.10 analysis workflow

See Appendix 1 to install the environment first. Choose one of the two methods in Section 2. Choose a database training method in the appendix as needed. Set all paths, primers, and example parameters for your own data.

## 0. Software installation (Appendix 1)

    # Install and run on Linux, Mac, or Windows Subsystem for Linux (right-click to paste).
    # See the official guide for details: https://docs.qiime2.org/en/2026.10/
    # Install Windows Subsystem for Linux: https://mp.weixin.qq.com/s/0PfA0bqdvrEbo62zPVq4kQ

## 1. Preparation

    # Set the working directory.
    wd=~/amplicon/qiime2
    # Windows Subsystem for Linux example: wd=/mnt/d/amplicon/qiime2
    # Enter the working directory.
    mkdir -p "${wd}"
    cd "${wd}"
    # Activate the QIIME2 environment. See Appendix 1 for installation steps.
    conda activate rachis-qiime2-2026.10
    qiime info
    # Set the thread count based on your server or system resources.
    threads=4
    
    # Prepare metadata.txt as a UTF-8, tab-separated sample metadata file.
    # If you choose "Method 2. Import external data" in Section 2, skip raw read preparation and import below.
    # For DADA2, prepare seq/sampleID_1.fq.gz and seq/sampleID_2.fq.gz.
    
    ## Download public sequencing data based on metadata.txt. Use the GSA CRA (batch) and CRR (sample) IDs.
    mkdir -p seq
    # # Download from the public server.
    # cd seq
    # awk '{system("wget -c ftp://download.big.ac.cn/gsa/"$5"/"$6"/"$6"_f1.fq.gz -O "$1"_1.fq.gz")}' \
    #     <(tail -n+2 ../metadata.txt)
    #  awk '{system("wget -c ftp://download.big.ac.cn/gsa/"$5"/"$6"/"$6"_r2.fq.gz -O "$1"_2.fq.gz")}' \
    #     <(tail -n+2 ../metadata.txt)
    # cd .. && ls -lsh seq
    # Optional: create symbolic links to files elsewhere. Skip if inputs are ready. Replace the paths before uncommenting.
    # ln -s /path/to/your/seq/*.fq.gz seq/
    # ln -s /path/to/your/result/metadata.txt metadata.txt
    # Create a manifest from the metadata. Read tab-separated fields and write the actual absolute paths.
    awk -F '\t' -v OFS='\t' -v wd="$PWD" '
      NR==1 {print "sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"; next}
      /^#/ || /^[[:space:]]*$/ {next}
      {sub(/\r$/, "", $1); print $1, wd"/seq/"$1"_1.fq.gz", wd"/seq/"$1"_2.fq.gz"}
    ' metadata.txt > manifest
    head -n3 manifest
    
    # Import paired-end reads into qiime2 in Phred33 format.
    qiime tools import \
      --type 'SampleData[PairedEndSequencesWithQuality]' \
      --input-path manifest \
      --output-path demux.qza \
      --input-format PairedEndFastqManifestPhred33V2
    # Create a quality plot. Download and view demux.qzv, then set DADA2 trimming parameters for your data.
    qiime demux summarize \
      --i-data demux.qza \
      --o-visualization demux.qzv


## 2. Create the feature table and representative sequences

Choose either Method 1 or Method 2 below. Then go to "Summarize the feature table and representative sequences". Do not run both methods in sequence. This would replace your chosen input results.

### Method 1. DADA2 
	# raw paired-end reads; slow, 50m; many R and Python packages; errors may occur.
    # Multiple threads are supported. View demux.qzv first, then set trimming and truncation parameters for your experiment.
    # 29/18 are example lengths to trim from the two read starts. If primers are already removed, usually assess 0/0 first.
    # trunc-len=0 means no fixed-length truncation. You still need to check read quality.
    # The retained read pairs should cover the target and overlap by at least 12 nt. Check merging rates in the denoising statistics.
    time qiime dada2 denoise-paired \
      --i-demultiplexed-seqs demux.qza \
      --p-n-threads "${threads}" \
      --p-trim-left-f 29 --p-trim-left-r 18 \
      --p-trunc-len-f 0 --p-trunc-len-r 0 \
      --p-no-retain-unmerged \
      --o-table dada2-table.qza \
      --o-representative-sequences dada2-rep-seqs.qza \
      --o-denoising-stats denoising-stats.qza \
      --o-base-transition-stats base-transition-stats.qza
    # Check read retention at each step and the base transition error models.
    qiime metadata tabulate \
      --m-input-file denoising-stats.qza \
      --o-visualization denoising-stats.qzv
    qiime dada2 plot-base-transitions \
      --i-base-transition-stats base-transition-stats.qza \
      --o-visualization base-transition-stats.qzv
    # Use the dada2 results in the main workflow. Then skip Method 2.
    cp dada2-table.qza table.qza
    cp dada2-rep-seqs.qza rep-seqs.qza

### Method 2. Import an external feature table and representative sequences (commonly used)

    # Run this block only for external table input. Skip it if you chose Method 1.
    # Upload otutab.txt with raw integer OTU/ASV counts and otus.fa with representative sequences. Feature IDs must match.
    # The table must not have a final taxonomy column. Use raw, unrarefied counts for differential analysis, rather than relative abundance.
    # Use biom from the current environment to convert the table to HDF5 format.
    biom convert -i otutab.txt -o otutab.biom \
      --table-type="OTU table" --to-hdf5
    # Import the feature table.
    qiime tools import --input-path otutab.biom \
      --type 'FeatureTable[Frequency]' --input-format BIOMV210Format \
      --output-path table.qza
    # Import the representative sequences.
    qiime tools import --input-path otus.fa \
      --type 'FeatureData[Sequence]' \
      --output-path rep-seqs.qza

### Summarize the feature table and representative sequences

    qiime feature-table summarize \
      --i-table table.qza \
      --m-metadata-file metadata.txt \
      --o-summary table.qzv \
      --o-sample-frequencies sample-frequencies.qza \
      --o-feature-frequencies feature-frequencies.qza
    qiime feature-table tabulate-seqs \
      --i-data rep-seqs.qza \
      --m-metadata-file feature-frequencies.qza \
      --o-visualization rep-seqs.qzv
    # Download the qzv files and view them at https://view.rachis.org/. Result counts depend on your analysis.


## 3. Alpha and beta diversity analysis

### Build a phylogenetic tree for diversity analysis

    # Use this for amplicons such as 16S that can be aligned by homology. Choose a suitable analysis method separately for ITS data.
    qiime phylogeny align-to-tree-mafft-fasttree \
      --i-sequences rep-seqs.qza \
      --p-n-threads "${threads}" \
      --o-alignment aligned-rep-seqs.qza \
      --o-masked-alignment masked-aligned-rep-seqs.qza \
      --o-tree unrooted-tree.qza \
      --o-rooted-tree rooted-tree.qza

### Calculate core diversity metrics 

    # Choose the sampling depth using sample read counts in table.qzv and the number of retained samples in each group.
    # 10000 below is an example. Set it for your data. Samples below this depth will be excluded.
    sampling_depth=10000
    qiime diversity core-metrics-phylogenetic \
      --i-phylogeny rooted-tree.qza \
      --i-table table.qza \
      --p-sampling-depth "${sampling_depth}" \
      --p-n-jobs-or-threads "${threads}" \
      --p-random-seed 20261130 \
      --m-metadata-file metadata.txt \
      --output-dir core-metrics-results

### Test and visualize alpha diversity differences between groups

    # Available alpha metrics include faith_pd, shannon, observed_features, and evenness.
    index=observed_features
    qiime diversity alpha-group-significance \
      --i-alpha-diversity core-metrics-results/${index}_vector.qza \
      --m-metadata-file metadata.txt \
      --o-visualization core-metrics-results/${index}-group-significance.qzv

### Alpha diversity rarefaction curves

    # Set the maximum curve depth based on table.qzv. 13000 below is an example. Set it for your data.
    max_depth=13000
    qiime diversity alpha-rarefaction \
      --i-table table.qza \
      --i-phylogeny rooted-tree.qza \
      --p-max-depth "${max_depth}" \
      --m-metadata-file metadata.txt \
      --o-visualization alpha-rarefaction.qzv
    # Results include metrics such as observed_features, shannon, and faith_pd.

### Test and visualize beta diversity differences between groups

    # Available beta metrics include unweighted_unifrac, bray_curtis, weighted_unifrac, and jaccard.
    # Set the actual grouping column. This example compares independent groups. Each group needs enough biological replicates.
    distance=weighted_unifrac
    column=Group
    qiime diversity beta-group-significance \
      --i-distance-matrix core-metrics-results/${distance}_distance_matrix.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column "${column}" \
      --p-method permanova --p-permutations 999 \
      --o-visualization core-metrics-results/${distance}-${column}-significance.qzv \
      --p-pairwise

### Optional: test within-group dispersion in beta diversity

    # PERMDISP helps interpret PERMANOVA. Use the grouping column and distance metric set above.
    qiime diversity beta-group-significance \
      --i-distance-matrix core-metrics-results/${distance}_distance_matrix.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column "${column}" \
      --p-method permdisp --p-permutations 999 \
      --o-visualization core-metrics-results/${distance}-${column}-permdisp.qzv \
      --p-pairwise


## 4. Taxonomic composition analysis

    # See Appendix 2 to train a classifier in the current environment, or use a pre-trained model with confirmed compatibility.
    # The filename below matches the GG2 full-length model in the appendix. This keeps the original full-length model approach.
    # For the V5-V7 region model, change this to classifier_gg22_V5-V7.qza. Set it as needed for other regions.
    classifier=classifier-gg22-full.qza
	# classifier=classifier_gg_13_8_99_V5-V7.qza
    time qiime feature-classifier classify-sklearn \
      --i-classifier "${classifier}" \
      --i-reads rep-seqs.qza \
      --p-n-jobs 1 \
      --o-classification taxonomy.qza
    # Visualize taxonomic assignments.
    qiime metadata tabulate \
      --m-input-file taxonomy.qza \
      --o-visualization taxonomy.qzv
    # Show taxonomic composition as stacked bar plots.
    qiime taxa barplot \
      --i-table table.qza \
      --i-taxonomy taxonomy.qza \
      --m-metadata-file metadata.txt \
      --o-visualization taxa-bar-plots.qzv


## 5. Differential abundance analysis

### Method 1. ANCOM

    # Use the raw, unrarefied count table. Add a pseudocount before running ANCOM.
    qiime composition add-pseudocount \
      --i-table table.qza \
      --o-composition-table comp-table.qza
    
    # Find differential features. Set the actual grouping column.
    column=Group
    time qiime composition ancom \
      --i-table comp-table.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column ${column} \
      --o-visualization ancom-${column}.qzv
    
    # Collapse the table at the genus level and analyze it.
    ## Collapse at the genus level. In the standard seven-rank taxonomy, level 6 is genus.
    qiime taxa collapse \
      --i-table table.qza \
      --i-taxonomy taxonomy.qza \
      --p-level 6 \
      --o-collapsed-table table-l6.qza
    # Prepare the feature table by adding a pseudocount.
    qiime composition add-pseudocount \
      --i-table table-l6.qza \
      --o-composition-table comp-table-l6.qza
    # Find differential genera. Set the grouping column.
    qiime composition ancom \
      --i-table comp-table-l6.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column ${column} \
      --o-visualization ancom-l6-${column}.qzv


### Method 2. ANCOM-BC2 (optional)

    # Optional method. Use raw integer counts. Do not rarefy or manually add pseudocounts first.
    column=Group
    reference=WT
    # WT is a group in the example data. You can replace it with an actual group name from your metadata.
    time qiime composition ancombc2 \
      --i-table table.qza \
      --m-metadata-file metadata.txt \
      --p-fixed-effects-formula "${column}" \
      --p-reference-levels "${column}::${reference}" \
      --p-num-processes "${threads}" \
      --o-ancombc2-output ancombc2-${column}.qza
    qiime composition tabulate \
      --i-data ancombc2-${column}.qza \
      --o-visualization ancombc2-${column}-table.qzv
    qiime composition da-barplot \
      --i-data ancombc2-${column}.qza \
      --i-taxonomy taxonomy.qza \
      --o-visualization ancombc2-${column}-barplot.qzv

    # Collapse and model the genus-level table separately. Use separate filenames to compare with the original ANCOM results.
    qiime taxa collapse \
      --i-table table.qza \
      --i-taxonomy taxonomy.qza \
      --p-level 6 \
      --o-collapsed-table table-l6-ancombc2.qza
    time qiime composition ancombc2 \
      --i-table table-l6-ancombc2.qza \
      --m-metadata-file metadata.txt \
      --p-fixed-effects-formula "${column}" \
      --p-reference-levels "${column}::${reference}" \
      --p-num-processes "${threads}" \
      --o-ancombc2-output ancombc2-l6-${column}.qza
    qiime composition tabulate \
      --i-data ancombc2-l6-${column}.qza \
      --o-visualization ancombc2-l6-${column}-table.qzv
    qiime composition da-barplot \
      --i-data ancombc2-l6-${column}.qza \
      --o-visualization ancombc2-l6-${column}-barplot.qzv


# Appendix

    # Run software installation and reference database training as needed. Use the working directory set above.
    # If Conda is already installed on the server, go directly to "Method 1. Online QIIME installation with Conda".

## 1. Install qiime2 2026.10

### Install Conda

    # Run this only for a first-time Conda installation. Skip it if Conda is already installed.
    wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b -p "${HOME}/miniconda3"
    ~/miniconda3/condabin/conda init bash
    # Close the terminal and open it again.

### Method 1. Online QIIME installation with Conda

    # This is the official installation specification for Linux x86_64 / Windows WSL2.
    n=rachis-qiime2-2026.10
    wget -c -O "${n}-linux-64-conda.yml" \
      https://raw.githubusercontent.com/qiime2/distributions/1d22c63635413d06917d56408e58ce0f71338904/2026.10/qiime2/released/rachis-qiime2-linux-64-conda.yml
    # Create a separate new environment and check it after installation.
    conda env create -n "${n}" --file "${n}-linux-64-conda.yml"
    conda activate "${n}"
    qiime info
    # Optional: pack the environment. Install conda-pack first. Test the environment before packing it for distribution.
    # conda pack -n "${n}" -o "${n}.tar.gz"

### Method 2. Local QIIME installation (optional; choose this or Method 1)

    # Copy your packed environment to the target server before running this. Use the same operating system and architecture.
    n=rachis-qiime2-2026.10
    env_dir="$(conda info --base)/envs/${n}"
    mkdir -p "${env_dir}"
    tar -xzf "${n}.tar.gz" -C "${env_dir}"
    # Activate the packed environment and fix its paths.
    conda activate "${n}"
    conda-unpack
    qiime info

## 2. Training data for taxonomic classification

    # Pre-trained model directory: https://library.qiime2.org/data-resources
    # Check the sklearn version and amplicon region before downloading a pre-trained model.
	
### Greengenes2 2022.10 full length sequences database
    # Train the full-length model used by the default classifier in Section 4. For a region-specific model, skip this and change classifier.
	# Retrain the model in the 2026.10 environment. This keeps the same database version and matches the current sklearn.
    wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.full-length.fna.qza
    wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.tax.qza
	# Time: 3h+
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads 2022.10.backbone.full-length.fna.qza \
      --i-reference-taxonomy 2022.10.backbone.tax.qza \
      --o-classifier classifier-gg22-full.qza 
	  
    # Region-specific model: the example uses V5 (799F) - V7 (1193R) primers. Set these for your experiment.
    # trunc-len=350 is a training example. Choose the value based on the lengths of your representative sequences.
    time qiime feature-classifier extract-reads \
      --i-sequences 2022.10.backbone.full-length.fna.qza \
      --p-f-primer AACMGGATTAGATACCCKG \
      --p-r-primer ACGTCATCCCCACCTTCC \
      --p-trunc-len 350 \
      --o-reads ref-seqs-gg22.qza \
      --o-read-extraction-stats read-extraction-stats-gg22.qza
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads ref-seqs-gg22.qza \
      --i-reference-taxonomy 2022.10.backbone.tax.qza \
      --o-classifier classifier_gg22_V5-V7.qza
	
    # Pre-trained classifier: fast backup link in China.
	# Older pre-trained models may not match the current sklearn. Prefer training in the current environment.
	# You can also check https://library.qiime2.org/data-resources for updated pre-trained models that match your current version.
    # wget -c ftp://download.nmdc.cn/tools/amplicon/GreenGenes/2022.10.backbone.full-length.nb.qza
    # Download from the QIIME or Greengene website (overseas servers may be slower).
    # wget -c https://data.qiime2.org/classifiers/greengenes/gg_2022_10_backbone_full_length.nb.qza
    # wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.full-length.nb.qza
    # Use a consistent filename.
    # mv 2022.10.backbone.full-length.nb.qza gg_2022_10_backbone_full_length.nb.qza
	
### Silva 138 99% OTUs full-length sequences database

    # Reference sequences and taxonomy from the official website.
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-seqs.qza
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-tax.qza
	
	# Train a full-length classifier (optional).
	qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads silva-138-99-seqs.qza \
      --i-reference-taxonomy silva-138-99-tax.qza \
      --o-classifier classifier-silva138-99-full.qza
  
### Greengenes 13_8 database

    # Download the database files (greengenes, 320M).
    # wget -c ftp://greengenes.microbio.me/greengenes_release/gg_13_5/gg_13_8_otus.tar.gz
    # Backup link in China.
    wget -c ftp://download.nmdc.cn/tools/amplicon/GreenGenes/gg_13_8_otus.tar.gz
    # Extract the archive.
    tar -zxvf gg_13_8_otus.tar.gz
    
    # Use 99_otus.fasta in rep_set and 99_OTU_taxonomy.txt in taxonomy as the reference data for taxonomic classification.
    # Import the reference sequences.
    qiime tools import \
      --type 'FeatureData[Sequence]' \
      --input-path gg_13_8_otus/rep_set/99_otus.fasta \
      --output-path 99_otus.qza
    
    # Import the reference taxonomy.
    qiime tools import \
      --type 'FeatureData[Taxonomy]' \
      --input-format HeaderlessTSVTaxonomyFormat \
      --input-path gg_13_8_otus/taxonomy/99_otu_taxonomy.txt \
      --output-path ref-taxonomy.qza
    
    # Train a full-length classifier (optional).
	# 20m
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads 99_otus.qza \
      --i-reference-taxonomy ref-taxonomy.qza \
      --o-classifier classifier_gg_13_8_99.qza
	# Pre-trained classifier, backup download link: wget -c http://bailab.genetics.ac.cn/db/GreenGenes/classifier_gg_13_8_99.qza
	# Older pre-trained models may not match the current sklearn. Prefer training in the current environment.
	# You can also check https://library.qiime2.org/data-resources for updated pre-trained models that match your current version.
    
    # Train a region-specific classifier (optional).
	# 10m
    # Extract reference reads from the amplicon region using the primers.
    # Common classifier: Greengenes 13_8 99% OTUs from 341F CCTACGGGNGGCWGCAG/805R GACTACHVGGGTATCTAATCC region of sequences. Supply your sequencing primers. Extract the matching region for alignment and classification.
    # This example uses 799F-1193R. Replace them with your actual primers. Write both primers in the 5'→3' direction.
    time qiime feature-classifier extract-reads \
      --i-sequences 99_otus.qza \
      --p-f-primer AACMGGATTAGATACCCKG \
      --p-r-primer ACGTCATCCCCACCTTCC \
      --o-reads ref-seqs-gg13.qza \
      --o-read-extraction-stats read-extraction-stats-gg13.qza
    # Train the classifier.
    # Use the extracted region to create a classifier for your experiment.
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads ref-seqs-gg13.qza \
      --i-reference-taxonomy ref-taxonomy.qza \
      --o-classifier classifier_gg_13_8_99_V5-V7.qza
    
    # Common issue 1: incompatible scikit-learn versions.
    # Use reference sequences and taxonomy from the same database. Retrain the model in the current 2026.10 environment.
    # Do not downgrade sklearn alone in the new environment to fit an old model.
    # Common issue 2: DADA2 returns a non-zero exit code.
    # Check the current standard output and QIIME2 debug log. Check input quality, overlap length, and the specific R error.
    # conda-unpack is only needed for environments restored from conda-pack archives.

## Citation

    If used this script, please cited:
    If you use this script, please cite the papers below:
    
    Bolyen et al. 2019. Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. 
    **Nature Biotechnology** 37: 852-857. https://doi.org/10.1038/s41587-019-0209-9

    Yong-Xin Liu, Lei Chen, Tengfei Ma, et al. 2023. 
    EasyAmplicon: An easy-to-use, open-source, reproducible, and community-based pipeline for amplicon data analysis in microbiome research. 
    iMeta 2: e83. https://doi.org/10.1002/imt2.83
    
    Yousuf, et al. 2024. Unveiling microbial communities with EasyAmplicon: 
    A user-centric guide to perform amplicon sequencing data analysis. 
    iMetaOmics 1: e42. https://doi.org/10.1002/imo2.42
    
    Lin and Peddada. 2024. Analysis of compositions of microbiomes with bias correction 2.
    Nature Methods 21: 83-91. https://doi.org/10.1038/s41592-023-02092-7

    Copyright 2016-2025 Yong-Xin Liu <liuyongxin@caas.cn>
