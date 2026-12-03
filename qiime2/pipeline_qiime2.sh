[TOC]

# QIIME2 2026.10 Pipeline (分析流程)

    # 在Linux、Mac、Windows内置Linux子系统(支持右键粘贴)下安装并运行

## 0. Install in Appendex 1 (安装见“附录1”)

    # 首次使用先参考附录1安装；附录中的数据库训练方案也按实际需要选择。各处路径、引物和示例参数须按自己的数据修改。
    # 详细教程参阅官网 https://docs.qiime2.org/en/2026.10/
    # 安装Windows子系统参考 https://mp.weixin.qq.com/s/0PfA0bqdvrEbo62zPVq4kQ

## 1. Initial (准备工作)

    # 设置工作目录
    wd=/mnt/d/amplicon/qiime2
    db=/mnt/d/db/amplicon
    # Windows子系统示例：wd=/mnt/d/amplicon/qiime2
    # 进入工作目录
    mkdir -p "${wd}"
    cd "${wd}"
    # 激活QIIME2工作环境，安装步骤见附录1
    conda activate rachis-qiime2-2026.10
    qiime info
    # 按服务器/系统资源设置线程数
    threads=4
    
    # 准备UTF-8、制表符分隔的样本元数据metadata.txt
    # 若第2章选择“方法2. 外部导入”，可跳过本章下面的原始序列准备和导入
    # 若选择DADA2，准备seq/样本ID_1.fq.gz和seq/样本ID_2.fq.gz
    
    ## 此处代码基于metadata.txt从公共数据下载测序数据，按GSA的CRA(批次)和CRR(样品)编号下载数据
    mkdir -p seq result temp
    # # 公网下载
    # cd seq
    # awk '{system("wget -c ftp://download.big.ac.cn/gsa/"$5"/"$6"/"$6"_f1.fq.gz -O "$1"_1.fq.gz")}' \
    #     <(tail -n+2 ../metadata.txt)
    #  awk '{system("wget -c ftp://download.big.ac.cn/gsa/"$5"/"$6"/"$6"_r2.fq.gz -O "$1"_2.fq.gz")}' \
    #     <(tail -n+2 ../metadata.txt)
    # cd .. && ls -lsh seq
    # 从其他地方建立软链接（可选；已有输入文件时跳过，请先替换路径再取消注释）
    # ln -s /path/to/your/seq/*.fq.gz seq/
    # ln -s /path/to/your/result/metadata.txt metadata.txt
    # # 链接数据
    ln -s /mnt/d/amplicon/seq/*.fq.gz seq/
    ln -s /mnt/d/amplicon/result/metadata.txt metadata.txt
    # 根据metadata生成manifest；按制表符读取，并写入实际绝对路径
    awk -F '\t' -v OFS='\t' -v wd="$PWD" '
      NR==1 {print "sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"; next}
      /^#/ || /^[[:space:]]*$/ {next}
      {sub(/\r$/, "", $1); print $1, wd"/seq/"$1"_1.fq.gz", wd"/seq/"$1"_2.fq.gz"}
    ' metadata.txt > manifest
    head -n3 manifest
    
    # Import to qiime2 (数据导入)
    qiime tools import \
      --type 'SampleData[PairedEndSequencesWithQuality]' \
      --input-path manifest \
      --output-path demux.qza \
      --input-format PairedEndFastqManifestPhred33V2
    # Visualization https://view.qiime2.org/ show demux.qzv 查看后根据实际数据情况设置DADA2剪切参数
    qiime demux summarize \
      --i-data demux.qza \
      --o-visualization demux.qzv


## 2. Generate feature table (生成特征表和代表序列)

    # 以下方法1和方法2二选一，完成选定方法后进入“特征表和代表序列统计”。不要顺序执行两种方法，以免更换已经选定的输入结果。

### Opt 1. DADA2

    # 从双端原始序列开始;慢，耗时50m，依赖R和Python包多容易报错
    # 支持多线程；先查看demux.qzv，再按本实验设置剪切/截断参数
    # 29/18是示例的两端前缀剪切长度；输入已去引物时通常从0/0开始评估
    # trunc-len=0表示不做定长截断，不代表可以跳过质量检查
    # 双端有效片段应覆盖目标片段并保留至少12 nt重叠，结合去噪统计评估拼接率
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
    # 查看各阶段读段保留率和碱基转换错误率模型
    qiime metadata tabulate \
      --m-input-file denoising-stats.qza \
      --o-visualization denoising-stats.qzv
    qiime dada2 plot-base-transitions \
      --i-base-transition-stats base-transition-stats.qza \
      --o-visualization base-transition-stats.qzv
    # 确定使用dada2结果并导入主流程；然后跳过方法2
    cp dada2-table.qza table.qza
    cp dada2-rep-seqs.qza rep-seqs.qza

### Opt 2. Import (外部导入特征表和代表序列)

    # 仅选择外部表入口时运行本段；已选择方法1时跳过
    # 上传OTU/ASV原始整数计数表otutab.txt和代表序列otus.fa，二者特征ID应一致
    # 表中不应包含taxonomy末列；差异分析使用未抽平的原始计数，不使用相对丰度
    # 使用当前环境自带的biom，转换为HDF5格式
    biom convert -i otutab.txt -o otutab.biom \
      --table-type="OTU table" --to-hdf5
    # 导入特征表
    qiime tools import --input-path otutab.biom \
      --type 'FeatureTable[Frequency]' --input-format BIOMV210Format \
      --output-path table.qza
    # 导入代表序列
    qiime tools import --input-path otus.fa \
      --type 'FeatureData[Sequence]' \
      --output-path rep-seqs.qza

### Stat (特征表和代表序列统计)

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
    # 下载qzv，在 https://view.rachis.org/ 查看；结果数目以实际分析为准


## 3. Alpha & beta diversity (多样性分析)

### 构建进化树用于多样性分析

    # 用于16S等可进行同源比对的扩增子；ITS数据需另行选择合适分析方案
    qiime phylogeny align-to-tree-mafft-fasttree \
      --i-sequences rep-seqs.qza \
      --p-n-threads 4 \
      --o-alignment aligned-rep-seqs.qza \
      --o-masked-alignment masked-aligned-rep-seqs.qza \
      --o-tree unrooted-tree.qza \
      --o-rooted-tree rooted-tree.qza

### 计算核心多样性 

    # 结合table.qzv中的样本深度、各组保留样本数选择采样深度
    # 以下20000为示例值，请按实际数据修改；低于此深度的样本会被排除
    sampling_depth=20000
    qiime diversity core-metrics-phylogenetic \
      --i-phylogeny rooted-tree.qza \
      --i-table table.qza \
      --p-sampling-depth "${sampling_depth}" \
      --p-n-jobs-or-threads 4 \
      --p-random-seed 261205 \
      --m-metadata-file metadata.txt \
      --output-dir core-metrics-results

### Alpha多样性组间显著性分析和可视化

    # 可选的alpha指数有 faith_pd、shannon、observed_features、evenness
    index=observed_features
    qiime diversity alpha-group-significance \
      --i-alpha-diversity core-metrics-results/${index}_vector.qza \
      --m-metadata-file metadata.txt \
      --o-visualization core-metrics-results/${index}-group-significance.qzv

### Alpha多样性稀疏曲线

    # 根据table.qzv设置曲线最大深度；以下20000为示例值，请按实际数据修改
    max_depth=20000
    qiime diversity alpha-rarefaction \
      --i-table table.qza \
      --i-phylogeny rooted-tree.qza \
      --p-max-depth "${max_depth}" \
      --m-metadata-file metadata.txt \
      --o-visualization alpha-rarefaction.qzv
    # 结果可查看observed_features、shannon和faith_pd等指数

### Beta多样性组间显著性分析和可视化

    # 可选的beta指数有 unweighted_unifrac、bray_curtis、weighted_unifrac和jaccard
    # 指定实际分组列；以下为独立组比较示例，每组应有足够生物学重复
    distance=weighted_unifrac
    column=Group
    qiime diversity beta-group-significance \
      --i-distance-matrix core-metrics-results/${distance}_distance_matrix.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column "${column}" \
      --p-method permanova --p-permutations 999 \
      --o-visualization core-metrics-results/${distance}-${column}-significance.qzv \
      --p-pairwise

### 可选：Beta多样性组内离散度检验

    # PERMDISP用于辅助解释PERMANOVA，分组列和距离指数沿用上面的设置
    qiime diversity beta-group-significance \
      --i-distance-matrix core-metrics-results/${distance}_distance_matrix.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column "${column}" \
      --p-method permdisp --p-permutations 999 \
      --o-visualization core-metrics-results/${distance}-${column}-permdisp.qzv \
      --p-pairwise


## 4. Taxonomic composition (物种组成分析)

    # 先参考附录2在当前环境训练分类器，或使用已确认兼容的预训练模型
    # 下面文件名对应附录中的GG2全长模型，沿用原流程的全长模型策略, 3min
    classifier=$db/greengenes/classifier-gg22-full.qza
    time qiime feature-classifier classify-sklearn \
      --i-classifier "${classifier}" \
      --i-reads rep-seqs.qza \
      --p-n-jobs 1 \
      --o-classification taxonomy.qza
    # 可视化物种注释
    qiime metadata tabulate \
      --m-input-file taxonomy.qza \
      --o-visualization taxonomy.qzv
    # 堆叠柱状图展示
    qiime taxa barplot \
      --i-table table.qza \
      --i-taxonomy taxonomy.qza \
      --m-metadata-file metadata.txt \
      --o-visualization taxa-bar-plots.qzv


## 5. Differential analysis (差异分析)

### 方法1. ANCOM

    # 使用未抽平的原始计数表；ANCOM需要先添加伪计数
    qiime composition add-pseudocount \
      --i-table table.qza \
      --o-composition-table comp-table.qza
    
    # 计算差异特征，指定分组列Group，6min
    column=Group
    time qiime composition ancom \
      --i-table comp-table.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column ${column} \
      --o-visualization ancom-${column}.qzv
    
    # 按属水平合并，并统计
    ## 按属水平合并；标准七级分类中level 6为属
    qiime taxa collapse \
      --i-table table.qza \
      --i-taxonomy taxonomy.qza \
      --p-level 6 \
      --o-collapsed-table table-l6.qza
    # 格式化特征表，添加伪计数
    qiime composition add-pseudocount \
      --i-table table-l6.qza \
      --o-composition-table comp-table-l6.qza
    # 计算差异属，指定分组列
    qiime composition ancom \
      --i-table comp-table-l6.qza \
      --m-metadata-file metadata.txt \
      --m-metadata-column ${column} \
      --o-visualization ancom-l6-${column}.qzv

### 方法2. ANCOM-BC2（可选）

    # 可选方法；使用原始整数计数，不先抽平或手动加伪计数
    column=Group
    reference=WT
    # WT为示例数据分组，可改为元数据中实际的分组名称，2m
    time qiime composition ancombc2 \
      --i-table table.qza \
      --m-metadata-file metadata.txt \
      --p-fixed-effects-formula "${column}" \
      --p-reference-levels "${column}::${reference}" \
      --p-num-processes 4 \
      --o-ancombc2-output ancombc2-${column}.qza
    qiime composition tabulate \
      --i-data ancombc2-${column}.qza \
      --o-visualization ancombc2-${column}-table.qzv
    qiime composition da-barplot \
      --i-data ancombc2-${column}.qza \
      --i-taxonomy taxonomy.qza \
      --o-visualization ancombc2-${column}-barplot.qzv

    # 属水平单独合并、建模，使用独立文件名，便于与原ANCOM结果对照，2min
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


# Appendix 附录

    # 软件安装与参考库训练按需运行；使用前面设置的工作目录
    # 已安装Conda的服务器直接跳到“### 安装Conda”

## 1. qiime2 2026.10安装

### 安装Conda

    # 仅首次安装Conda时运行；已有Conda请跳过，避免重复安装
    wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b
    ~/miniconda3/condabin/conda init bash
    # 关闭终端重新打开

### 方法1. Conda在线安装QIIME

    # 以下为Linux x86_64 / Windows WSL2的官方安装清单
    n=rachis-qiime2-2026.10
    wget -c -O "${n}-linux-64-conda.yml" \
      https://raw.githubusercontent.com/qiime2/distributions/1d22c63635413d06917d56408e58ce0f71338904/2026.10/qiime2/released/rachis-qiime2-linux-64-conda.yml
    # 创建独立新环境，安装后检查；
    conda env create -n "${n}" --file "${n}-linux-64-conda.yml"
    conda activate "${n}"
    qiime info
    # 环境打包（可选，需预先安装conda-pack；成功测试后再打包分发）
    # conda pack -n "${n}" -o "${n}.tar.gz"

### 方法2. 本地安装QIIME

    # 百度网盘下载rachis-qiime2-2026.10.tar.gz，并进入下载目录
    n=rachis-qiime2-2026.10
    env_dir="$(conda info --base)/envs/${n}"
    mkdir -p "${env_dir}"
    tar -xzf "${n}.tar.gz" -C "${env_dir}"
    # 激活并修复打包环境中的路径
    conda activate "${n}"
    conda-unpack
    qiime info

## 2. 物种注释数据训练集

    # 预训练模型目录：https://library.qiime2.org/data-resources
    # 下载预训练模型前核对sklearn版本及扩增区域
	
### Greengenes2 2022.10 full length sequences数据库
    # 全长模型训练，对应第4章的默认classifier；选择区域模型时跳过并修改classifier
    # 在2026.10环境中手动重新训练模型，可保持原有数据库版本并匹配当前sklearn
    db=/mnt/d/db/amplicon
    mkdir -p $db/greengenes && cd $db/greengenes
    wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.full-length.fna.qza
    wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.tax.qza
    # 耗时3h+
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads 2022.10.backbone.full-length.fna.qza \
      --i-reference-taxonomy 2022.10.backbone.tax.qza \
      --o-classifier classifier-gg22-full.qza 
	  
    # 区域模型：使用示例V5 (799F) - V7 (1193R) 引物，请按实际实验修改
    # trunc-len=350为训练示例；请结合自己的代表序列长度评估后设置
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
	
### Silva 138 99% OTUs full-length sequences数据库

    # 官网参考序列/分类信息
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-seqs.qza
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-tax.qza
	
	# 训练分类器——全长模型，可选
	qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads silva-138-99-seqs.qza \
      --i-reference-taxonomy silva-138-99-tax.qza \
      --o-classifier classifier-silva138-99-full.qza
  
## Citation (引文)

    If used this script, please cited:
    使用此脚本，请引用下文：

    Bolyen et al. 2019. Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. 
    **Nature Biotechnology** 37: 852-857. https://doi.org/10.1038/s41587-019-0209-9

    Yong-Xin Liu, Lei Chen, Tengfei Ma, et al. 2023. 
    EasyAmplicon: An easy-to-use, open-source, reproducible, and community-based pipeline for amplicon data analysis in microbiome research. 
    iMeta 2: e83. https://doi.org/10.1002/imt2.83
    
    Yousuf, et al. 2024. Unveiling microbial communities with EasyAmplicon: 
    A user-centric guide to perform amplicon sequencing data analysis. 
    iMetaOmics 1: e42. https://doi.org/10.1002/imo2.42
    
    Luo, et al. 2026. EasyAmplicon 2: 
    Expanding PacBio and Nanopore Long Amplicon Sequencing Analysis Pipeline for Microbiome. 
    Advanced Science 13: https://doi.org/10.1002/advs.202512447

    Copyright 2016-2027 Yong-Xin Liu <liuyongxin@caas.cn>
