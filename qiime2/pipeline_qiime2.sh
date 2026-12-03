[TOC]

# QIIME2 2026.10分析流程

先参考附录1安装环境；第2章两种方法二选一；附录中的数据库训练方案也按实际需要选择。各处路径、引物和示例参数须按自己的数据修改。

## 0. 软件安装(附录1)

    # 在Linux、Mac、Windows内置Linux子系统(支持右键粘贴)下安装并运行
    # 详细教程参阅官网 https://docs.qiime2.org/en/2026.10/
    # 安装Windows子系统，https://mp.weixin.qq.com/s/0PfA0bqdvrEbo62zPVq4kQ

## 1. 准备工作

    # 设置工作目录
    wd=~/amplicon/qiime2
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
    mkdir -p seq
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
    # 根据metadata生成manifest；按制表符读取，并写入实际绝对路径
    awk -F '\t' -v OFS='\t' -v wd="$PWD" '
      NR==1 {print "sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"; next}
      /^#/ || /^[[:space:]]*$/ {next}
      {sub(/\r$/, "", $1); print $1, wd"/seq/"$1"_1.fq.gz", wd"/seq/"$1"_2.fq.gz"}
    ' metadata.txt > manifest
    head -n3 manifest
    
    # 数据导入qiime2，格式为双端33格式
    qiime tools import \
      --type 'SampleData[PairedEndSequencesWithQuality]' \
      --input-path manifest \
      --output-path demux.qza \
      --input-format PairedEndFastqManifestPhred33V2
    # 生成质量分布图，下载demux.qzv查看后根据实际数据情况设置DADA2剪切参数
    qiime demux summarize \
      --i-data demux.qza \
      --o-visualization demux.qzv


## 2. 生成特征表和代表序列

以下方法1和方法2二选一，完成选定方法后进入“特征表和代表序列统计”。不要顺序执行两种方法，以免更换已经选定的输入结果。

### 方法1. DADA2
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

### 方法2. 外部导入特征表和代表序列(常用)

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

### 特征表和代表序列统计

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
    # 下载qzv，在https://view.rachis.org/查看；结果数目以实际分析为准


## 3. Alpha和beta多样性分析

### 构建进化树用于多样性分析

    # 用于16S等可进行同源比对的扩增子；ITS数据需另行选择合适分析方案
    qiime phylogeny align-to-tree-mafft-fasttree \
      --i-sequences rep-seqs.qza \
      --p-n-threads "${threads}" \
      --o-alignment aligned-rep-seqs.qza \
      --o-masked-alignment masked-aligned-rep-seqs.qza \
      --o-tree unrooted-tree.qza \
      --o-rooted-tree rooted-tree.qza

### 计算核心多样性 

    # 结合table.qzv中的样本深度、各组保留样本数选择采样深度
    # 以下10000为示例值，请按实际数据修改；低于此深度的样本会被排除
    sampling_depth=10000
    qiime diversity core-metrics-phylogenetic \
      --i-phylogeny rooted-tree.qza \
      --i-table table.qza \
      --p-sampling-depth "${sampling_depth}" \
      --p-n-jobs-or-threads "${threads}" \
      --p-random-seed 20261130 \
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

    # 根据table.qzv设置曲线最大深度；以下13000为示例值，请按实际数据修改
    max_depth=13000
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


## 4. 物种组成分析

    # 先参考附录2在当前环境训练分类器，或使用已确认兼容的预训练模型
    # 下面文件名对应附录中的GG2全长模型，沿用原流程的全长模型策略
    # 选择V5-V7区域模型时，改为classifier_gg22_V5-V7.qza；其他区域按实际修改
    classifier=classifier-gg22-full.qza
	# classifier=classifier_gg_13_8_99_V5-V7.qza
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


## 5. 差异分析

### 方法1. ANCOM

    # 使用未抽平的原始计数表；ANCOM需要先添加伪计数
    qiime composition add-pseudocount \
      --i-table table.qza \
      --o-composition-table comp-table.qza
    
    # 计算差异特征，指定实际分组列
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
    # WT为示例数据分组，可改为元数据中实际的分组名称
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

    # 属水平单独合并、建模，使用独立文件名，便于与原ANCOM结果对照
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


# 附录

    # 软件安装与参考库训练按需运行；使用前面设置的工作目录
    # 已安装Conda的服务器直接跳到“方法1. Conda在线安装QIIME”

## 1. qiime2 2026.10安装

### 安装Conda

    # 仅首次安装Conda时运行；已有Conda请跳过，避免重复安装
    wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b -p "${HOME}/miniconda3"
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

### 方法2. 本地安装QIIME（可选，与方法1二选一）

    # 将自己在相同操作系统/架构上打包的环境复制到目标服务器后执行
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
	
    # 已训练好的分类器，国内高速备份链接
	# 旧版预训练模型可能与当前sklearn不兼容，应优先在当前环境训练
	# 也可以上官网https://library.qiime2.org/data-resources查找是否有已更新的符合当前版本的预训练模型
    # wget -c ftp://download.nmdc.cn/tools/amplicon/GreenGenes/2022.10.backbone.full-length.nb.qza
    # QIIME或Greengene官网下载(国外较慢)
    # wget -c https://data.qiime2.org/classifiers/greengenes/gg_2022_10_backbone_full_length.nb.qza
    # wget -c http://ftp.microbio.me/greengenes_release/2022.10/2022.10.backbone.full-length.nb.qza
    # 统一文件名
    # mv 2022.10.backbone.full-length.nb.qza gg_2022_10_backbone_full_length.nb.qza
	
### Silva 138 99% OTUs full-length sequences数据库

    # 官网参考序列/分类信息
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-seqs.qza
    wget -c https://data.qiime2.org/2024.10/common/silva-138-99-tax.qza
	
	# 训练分类器——全长模型，可选
	qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads silva-138-99-seqs.qza \
      --i-reference-taxonomy silva-138-99-tax.qza \
      --o-classifier classifier-silva138-99-full.qza
  
### Greengenes 13_8数据库

    # 下载数据库文件(greengenes, 320M)
    # wget -c ftp://greengenes.microbio.me/greengenes_release/gg_13_5/gg_13_8_otus.tar.gz
    # 国内备用链接
    wget -c ftp://download.nmdc.cn/tools/amplicon/GreenGenes/gg_13_8_otus.tar.gz
    # 解压
    tar -zxvf gg_13_8_otus.tar.gz
    
    # 使用rep_set文件中的99_otus.fasta数据和taxonomy中的99_OTU_taxonomy.txt数据作为参考物种注释
    # 导入参考序列
    qiime tools import \
      --type 'FeatureData[Sequence]' \
      --input-path gg_13_8_otus/rep_set/99_otus.fasta \
      --output-path 99_otus.qza
    
    # 导入物种分类信息
    qiime tools import \
      --type 'FeatureData[Taxonomy]' \
      --input-format HeaderlessTSVTaxonomyFormat \
      --input-path gg_13_8_otus/taxonomy/99_otu_taxonomy.txt \
      --output-path ref-taxonomy.qza
    
    # 训练分类器——全长模型，可选
	# 20m
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads 99_otus.qza \
      --i-reference-taxonomy ref-taxonomy.qza \
      --o-classifier classifier_gg_13_8_99.qza
	# 已训练好的分类器，备用下载链接wget -c http://bailab.genetics.ac.cn/db/GreenGenes/classifier_gg_13_8_99.qza
	# 旧版预训练模型可能与当前sklearn不兼容，应优先在当前环境训练
	# 也可以上官网https://library.qiime2.org/data-resources查找是否有已更新的符合当前版本的预训练模型
    
    # 训练分类器——区域模型，可选
	# 10m
    # 引物提取参考序列的扩增区段 Extract reference reads
    # 常用Greengenes 13_8 99% OTUs from 341F CCTACGGGNGGCWGCAG/805R GACTACHVGGGTATCTAATCC region of sequences（分类器描述），提供测序的引物序列，截取对应的区域进行比对，达到分类的目的。
    # 示例使用799F-1193R，请按实际引物替换，正反向引物均按5'→3'填写
    time qiime feature-classifier extract-reads \
      --i-sequences 99_otus.qza \
      --p-f-primer AACMGGATTAGATACCCKG \
      --p-r-primer ACGTCATCCCCACCTTCC \
      --o-reads ref-seqs-gg13.qza \
      --o-read-extraction-stats read-extraction-stats-gg13.qza
    # 训练分类器
    # 基于提取的指定区段，生成实验特异的分类器
    time qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads ref-seqs-gg13.qza \
      --i-reference-taxonomy ref-taxonomy.qza \
      --o-classifier classifier_gg_13_8_99_V5-V7.qza
    
    # 常见问题1：scikit-learn版本不兼容
    # 使用同一数据库的参考序列/分类信息，在当前2026.10环境重新训练模型
    # 不用通过单独降级新环境中的sklearn来迁就旧模型
    # 常见问题2：DADA2返回非零退出码
    # 查看本次标准输出和QIIME2调试日志，核对输入质量、拼接长度及具体R报错
    # 仅从conda-pack包恢复的环境需要conda-unpack

## Citation引文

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
    
    Lin and Peddada. 2024. Analysis of compositions of microbiomes with bias correction 2.
    Nature Methods 21: 83-91. https://doi.org/10.1038/s41592-023-02092-7

    Copyright 2016-2025 Yong-Xin Liu <liuyongxin@caas.cn>
