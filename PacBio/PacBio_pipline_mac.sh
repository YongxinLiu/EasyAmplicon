[TOC]

# EasyAmplicon 2 PacBio Pipeline for macOS分析流程 (Usearch/Vsearch)

    # Author作者: Yong-xin Liu(刘永鑫),Tong Chen(陈同), Hao Luo(罗豪), Defeng Bai(白德凤), et al.
    # Update更新时间: 2026-11-30
    # Version版本: 2.2
    # System系统: macOS 10.12+
    # 软件在 EasyMicrobiome/mac。wd 和 db 按自己的安装位置修改。
    # **每次打开 RStudio 必须运行下面几行 Run it**
    wd=~/amplicon/pacbio
    db=~/EasyMicrobiome
    # GNU sed 和 coreutils 放到 PATH 前面后，sed -i、cat -A 与 Linux 流程一致。
    # Apple 芯片目录是 /opt/homebrew，Intel Mac 是 /usr/local。首次使用先运行下面的 Homebrew 段。
    brew_prefix=$(brew --prefix 2>/dev/null || true)
    if [ -n "${brew_prefix}" ] && [ -x "${brew_prefix}/opt/coreutils/libexec/gnubin/cat" ]; then
      export PATH="${brew_prefix}/opt/gnu-sed/libexec/gnubin:${brew_prefix}/opt/coreutils/libexec/gnubin:${PATH}"
    else
      echo "本机没有 GNU coreutils。下面的 cat、sed 函数会让 cat -A 和 sed -i 在 macOS 上可用。"
    fi
    # macOS 自带 cat 没有 -A；conda 里的 sed 可能是 Linux 程序。用函数接到系统命令。
    cat() {
      if [ "${1:-}" = "-A" ]; then
        shift
        command cat -vet "$@"
      else
        command cat "$@"
      fi
    }
    sed() {
      if [ "${1:-}" = "-i" ]; then
        shift
        /usr/bin/sed -i '' "$@"
      else
        /usr/bin/sed "$@"
      fi
    }
    # conda 环境 easyamplicon2 里的 wget 是 Linux 程序，macOS 不能执行。
    wget() {
      mac_wget=""
      if [ -n "${brew_prefix:-}" ] && [ -x "${brew_prefix}/bin/wget" ]; then
        mac_wget="${brew_prefix}/bin/wget"
      elif [ -x /opt/homebrew/bin/wget ]; then
        mac_wget=/opt/homebrew/bin/wget
      elif [ -x /usr/local/bin/wget ]; then
        mac_wget=/usr/local/bin/wget
      fi
      if [ -n "${mac_wget}" ]; then
        "${mac_wget}" "$@"
        return
      fi
      outfile=""
      url=""
      prev=""
      for arg in "$@"; do
        if [ "${prev}" = "-O" ]; then
          outfile="${arg}"
          prev=""
          continue
        fi
        case "${arg}" in
          -O) prev="-O" ;;
          -c|-q) ;;
          *) url="${arg}" ;;
        esac
      done
      if [ -n "${url}" ] && [ -n "${outfile}" ]; then
        mkdir -p "$(dirname "${outfile}")"
        /usr/bin/curl -L --fail --continue-at - -o "${outfile}" "${url}"
        return
      fi
      echo "本机没有 macOS 版 wget。先运行: brew install wget"
      return 127
    }
    bin=${db}/mac
    chmod 755 ${bin}/* ${db}/script/*
    export PATH=${bin}:${db}/script:${PATH}
    mkdir -p ${wd}/seq ${wd}/result ${wd}/temp && cd ${wd}

## 0. macOS tools工具（只需运行一次）

    # Homebrew 把 GNU 工具装成 gsed、gcat，不会替换 /bin/sed 和 /bin/cat。
    # 装完后必须把 gnubin 放到 PATH 前面，当前终端才会用到它们。
    # /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
    brew install coreutils
    brew install gawk
    brew install gnu-sed
    brew install wget
    brew_prefix=$(brew --prefix 2>/dev/null || true)
    if [ -n "${brew_prefix}" ] && [ -x "${brew_prefix}/opt/coreutils/libexec/gnubin/cat" ]; then
      export PATH="${brew_prefix}/opt/gnu-sed/libexec/gnubin:${brew_prefix}/opt/coreutils/libexec/gnubin:${PATH}"
    else
      echo "尚未安装 GNU coreutils。先运行: brew install coreutils gawk gnu-sed"
    fi
    which cat sed

## 1. Start files起始文件

### 1.1. Metadata/Design元数据/实验设计

    # Prepare the sample metadata file准备样本元数据: result/metadata.txt
    # Use csvtk to count the rows (number of samples, excluding header) and columns of the table. -t sets the column separator to tab, default is comma.
    # csvtk统计表行(样本数，不含表头)列数，-t设置列分隔为制表符，默认为;
    csvtk -t stat result/metadata.txt
    # The metadata must have at least 3 columns: the first column is the sample ID (SampleID), and the last column is the description (Description).
    # 元数据至少3列，首列为样本ID(SampleID)，结尾列为描述(Description)
    # Use 'cat -A' to view the file with non-printing characters. '|' is a pipe to chain commands. 'head -n3' displays the first 3 lines.
    # cat查看文件，-A显示符号，"|"为管道符实现命令连用，head显示文件头，-n3控制范围前3行
    cat -A result/metadata.txt | head -n3
    # For Windows users, if there is a ^M at the end of the line, run the sed command to remove it, and then check with 'cat -A'.
    # windows用户结尾有^M，运行sed命令去除，再用cat -A检查
    sed -i 's/\r//g' result/metadata.txt
    cat -A result/metadata.txt | head -n3

### 1.2. Sequencing data测序数据

    # Test data download 测试数据下载
    # 与 Nanopore 同一 BioProject PRJNA925180。S1=HY1，S2=HY2，Zymo=HY3。
    # ENA 提供的是 Sequel II subreads，每个文件约 1–1.5 MB。
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/002/SRR23176502/SRR23176502_subreads.fastq.gz -O seq/HY1_1.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/091/SRR23176491/SRR23176491_subreads.fastq.gz -O seq/HY1_2.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/080/SRR23176480/SRR23176480_subreads.fastq.gz -O seq/HY1_3.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/069/SRR23176469/SRR23176469_subreads.fastq.gz -O seq/HY2_1.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/058/SRR23176458/SRR23176458_subreads.fastq.gz -O seq/HY2_2.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/055/SRR23176455/SRR23176455_subreads.fastq.gz -O seq/HY2_3.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/025/SRR23176525/SRR23176525_subreads.fastq.gz -O seq/HY3_1.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/024/SRR23176524/SRR23176524_subreads.fastq.gz -O seq/HY3_2.fq.gz
    wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR231/013/SRR23176513/SRR23176513_subreads.fastq.gz -O seq/HY3_3.fq.gz

    # Baidu Net Disk link for sequencing data download: https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315; File path: db/pacbio/seq
    # 测序数据下载百度网盘链接：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315；文件路径：db/pacbio/seq
    # The full-length amplicon sequencing results from third-generation sequencing (PacBio or Nanopore) usually consist of one compressed fq/fastq.gz file per sample.
    # 公司返回的三代（Pacbio或者Nanopore）全长扩增子测序结果，通常为一个样品只有一个fq/fastq.gz格式压缩文件
    # If the sequencing data is in a .gz compressed file, it sometimes needs to be decompressed with gunzip before use. Vsearch can usually read compressed files directly.
    # 如果测序数据是.gz的压缩文件，有时需要使用gunzip解压后使用，vsearch通常可直接读取压缩文件
    gunzip seq/*.gz
    # Use 'zless' to view compressed files page by page (space to scroll, q to quit); 'head' displays the first 10 lines by default, -n specifies the number of lines.
    # zless按页查看压缩文件，空格翻页、q退出；head默认查看前10行，-n指定行
    ls -sh seq/
    head seq/HY1_1.fq
    # The lines are too long, so we view only the first 60 characters of each line.
    # 每行太长，指定查看每行的1-60个字符
    head seq/HY1_1.fq | cut -c 1-60
    # Use seqkit to get statistics of the sequencing data.
    # 统计测序数据，依赖seqkit程序
    seqkit stat seq/HY1_1.fq
    # Batch process all sequencing files and summarize the statistics in a table.
    # 批量统计测序数据并汇总表
    seqkit stat seq/*.fq > result/seqkit.txt
    head result/seqkit.txt

### 1.3. Pipeline & Database 流程和数据库

    # The database must be decompressed before the first use. This step can be skipped later.
    # 数据库第一次使用必须解压，以后可跳过此段

    # Available 16S/18S/ITS databases for usearch:
    # usearch可用的16S/18S/ITS数据库：

    # Decompress the Silva database. You need to download it from the official website or the Baidu Net Disk (https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315; db/amplicon/silva).
    # 解压Silva数据库，需自行从官网或百度网盘 (https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315; db/amplicon/silva) 下载

    # Save SILVA_138.2_SSURef_NR99_tax_modified.fasta to ${db}/usearch/
    # 将SILVA数据库SILVA_138.2_SSURef_NR99_tax_modified.fasta保存在${db}/usearch/

    # Save silva_nr99_v138.1_train_DADA2.fa.gz to ${db}/DADA2/
    # 将SILVA数据库silva_nr99_v138.1_train_DADA2.fa.gz保存在${db}/DADA2/

    # Save other optional databases to ${db}/usearch/, for example:
    # 将其他可选数据库从百度网盘 (https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315; db/amplicon/usearch)保存到${db}/usearch/目录，例如：
    #   default_emu_2025.fasta.gz
    gunzip ${db}/usearch/SILVA_138.2_SSURef_NR99_tax_modified.fasta.gz
    seqkit stat ${db}/usearch/SILVA_138.2_SSURef_NR99_tax_modified.fasta
    
## 2. Reads rename and merge序列重命名和合并

    # Example of renaming a single sequence file 单个序列改名测试
    i=HY1_1
    usearch -fastx_relabel seq/${i}.fq -fastqout temp/${i}.rename.fq -prefix ${i}.
    head temp/${i}.rename.fq | cut -c1-60
    
    # Batch reads rename 批量序列重命名
    time for i in `tail -n+2 result/metadata.txt|cut -f1`;do
     usearch -fastx_relabel seq/${i}.fq -fastqout temp/${i}.rename.fq -prefix ${i}.
    done
    # For vsearch method refer to "FAQ 2"

### 2.2 Merge renamed reads改名后序列整合

    cat temp/*.rename.fq > temp/all.fastq
    # File size查看文件大小346 M
    ls -lsh temp/all.fastq

## 3. Cut primers and quality control切除引物与质控

    conda activate easyamplicon2
    # Cutadapt to remove adapters: "forward_primer...reverse_primer", ~12s
    # Cutadapt去除接头："前向引物...反向引物", 12s
    # 引物错误率控制<10%，job任务数0为自动选择，去掉末匹配引物，剩余~243M
    time cutadapt -g "AGAGTTTGATCCTGGCTCAG...AAGTCSTAACAAGGTADCCSTA" \
      --error-rate=0.1 -j 0 \
      --discard-untrimmed \
      -o temp/allfilter.fastq temp/all.fastq
    ls -lsh temp/allfilter.fastq

    # The length of bacterial 16S fragments is usually around 1500 bp. To avoid interference from excessively long or short sequences, use vsearch for fragment length filtering. Filter sequences between 1200 and 1800 bp and output in FASTA format.
    # 细菌16S片段长度通常约为1500bp，为避免过长或过短序列干扰，使用vsearch进行片段长度筛选。筛选长度在1200~1800 bp之间的序列，输出为fasta格式
    vsearch --fastx_filter temp/allfilter.fastq --fastq_minlen 1200 --fastq_maxlen 1800 \
      --fastaout temp/filtered.fa --fastq_qmax 93
    head temp/filtered.fa

## 4. Dereplicate and cluster/denoise去冗余挑选OTU/ASV

### 4.1 Dereplicate sequences序列去冗余

    # Dereplicate: Merge identical sequences, count size information, output unique sequences. -minsize specifies the minimum number of sequences to keep. -sizeout outputs abundance. --fasta_width 0 outputs FASTA without line breaks (single-line sequence) to reduce file size. --relabel must be added with a sequence prefix for better standardization. Takes 1s.
    #去冗余：完全一致的序列合并，统计size信息，输出唯一序列，-minsize表示保留序列的最小条数,-sizeout输出丰度,--fasta_width 0输出FASTA时不换行（单行序列）减少文件体积 --relabel必须加序列前缀更规范, 1s
    time vsearch --derep_fulllength temp/filtered.fa --fasta_width 0 --sizeout --relabel Uni_  \
      --output temp/uniques.fa --minuniquesize 2 --threads 8

    # View查看uniques.fa, 4.1M
    ls -lsh temp/uniques.fa
    head temp/uniques.fa | cut -c 1-60
    # Uni_1;size=2148  - Unique sequence Uni_1 appears 165 times

### 4.2 Cluster聚类OTU/Denoise去噪ASV

    # There are two methods: unoise3 denoising to obtain single-base precision ASVs is recommended. The alternative is traditional 97% clustering for OTUs (genus-level precision).
    #有两种方法：推荐unoise3去噪获得单碱基精度ASV，备选传统的97%聚类OTU(属水平精度)
    # -minsize for secondary filtering, to control the number of OTUs/ASVs to 1-5 thousand, which is convenient for downstream statistical analysis.
    # -minsize二次过滤，控制OTU/ASV数量至1-5千，方便下游统计分析

    # Method方法1. ASV 去噪 Denoise: predict biological sequences and filter chimeras
    # 1s, 331 good, 18 chimeras
    time usearch -unoise3 temp/uniques.fa -minsize 2 \
      -zotus temp/zotus.fa
      
    # Method2. 97% OTU clustering 聚类
    # 3s, produced 264 OTUs, and removed 4 chimeras.
    # time usearch -cluster_otus temp/uniques.fa -minsize 2 \
    #   -otus temp/otus.fa \
    #   -relabel OTU_
 
    # Rename sequences: Change Zotu to ASV for easy identification.
    #修改序列名：Zotu改为ASV方便识别
    sed 's/Zotu/ASV_/g' temp/zotus.fa > temp/otus.fa
    head -n 2 temp/otus.fa

    # Method 3. When the data is too large to use usearch, see "FAQ 3" for the alternative vsearch method.
    #方法3. 数据过大无法使用usearch时，备选vsearch方法见"常见问题3"

### 4.3 Reference-based chimera detection 基于参考去嵌合

    mkdir -p result/raw

    # Option 1. Chimera removal with vsearch + SILVA (Suggest skip 建议跳过)
    # 800M数据库，16GB直接终端3次奔溃，需关闭其他应用，或在32G内存电脑成功 ~1min
    vsearch --uchime_ref temp/otus.fa \
      -db ${db}/usearch/SILVA_138.2_SSURef_NR99_tax_modified.fasta \
      --nonchimeras result/raw/otus.fa
    # 1m, 19 chimeras

    # Option 2. Do not remove chimeras不去嵌合
    cp -f temp/otus.fa result/raw/otus.fa

## 5. Feature table 特征表构建和筛选

    # OTUs and ASVs are collectively referred to as Features. Their differences are:
    # OTU和ASV统称为特征(Feature)，它们的区别是：
    # OTUs are usually representative sequences selected with the highest abundance or from the center after 97% clustering.
    # OTU通常按97%聚类后挑选最高丰度或中心的代表性序列；
    # ASVs are representative sequences obtained by denoising based on sequences (excluding or correcting erroneous sequences and selecting credible sequences with higher abundance).
    # ASV是基于序列进行去噪(排除或校正错误序列，并挑选丰度较高的可信序列)作为代表性序列

### 5.1 Generate a feature table 生成特征表

    # vsearch generates a feature table
    # id(1): 100% similarity alignment: 22148 of 86454 (25.62%), real time 8m16s
    # time vsearch --usearch_global temp/filtered.fa \
    #   --db result/raw/otus.fa \
    #   --id 1 --threads 4 \
    # 	--otutabout result/raw/otutab.txt
    	
    # id(0.97)推荐：(更高数据使用率，更快)82408 of 86454 (95.32%), time 2m53s
    time vsearch --usearch_global temp/filtered.fa \
      --db result/raw/otus.fa \
      --id 0.97 --threads 4 \
    	--otutabout result/raw/otutab.txt
    head -n6 result/raw/otutab.txt | cut -f 1-6
    # csvtk count the rows and columns 统计表行列
    # Be sure to check the number of columns here. Is it equal to your number of samples? If not, there is generally a problem with the sample naming. See the explanation above for details.
    # 这里一定看好列数，是不是等于你的样品数；如果不等，一般是样品命名存在问题，具体看上面解释
    csvtk -t stat result/raw/otutab.txt

### 5.2 Taxonomic annotation, and/or removal of plastids and non-Bacteria 物种注释，且/或去除质体和非细菌

    # Method1. sintax annotation
    # 方法1. vsearch sintax注释
    # Taxonomic annotation - remove plastids and non-bacteria/archaea and calculate the proportion (optional).
    # The SILVA database (SILVA_138.2_SSURef_NR99_tax_silva.fasta) is better for annotating eukaryotic and plastid sequences.
    # SILVA数据库(SILVA_138.2_SSURef_NR99_tax_silva.fasta)更好注释真核、质体序列
    # Modify the format of the SILVA database (SILVA_138.2_SSURef_NR99_tax_silva.fasta) to adapt to the annotation code (download the converted database file SILVA_138.2_SSURef_NR99_tax_modified.fasta from Baidu Net Disk).
    # 修改SILVA数据库(SILVA_138.2_SSURef_NR99_tax_silva.fasta)格式以适应注释代码（百度网盘下载已转换好的数据库文件SILVA_138.2_SSURef_NR99_tax_modified.fasta）
    # python database_silva.py outputs the database file SILVA_138.2_SSURef_NR99_tax_modified.fasta, which contains species and strain information.
    # python database_silva.py 输出数据库文件SILVA_138.2_SSURef_NR99_tax_modified.fasta，包含种和株系的信息
    # default_emu_2025.fasta is from emu pipeline
    # The confidence threshold is usually 0.6/0.8. The minimum for vsearch is 0.1. usearch can optionally be set to 0 to output the most similar species annotation for observing potential classifications. Takes 1m 58s.
    # 置信阈值通常0.6/0.8，vserch最低0.1/usearch可选0输出最相似物种注释用于观察潜在分类,1m58s
    vsearch --sintax result/raw/otus.fa \
      --db ${db}/usearch/default_emu_2025.fasta \
      --sintax_cutoff 0.1 \
      --tabbedout result/raw/otus.sintax 
    head result/raw/otus.sintax 

    # Number of rows in the original feature table, 272
    wc -l result/raw/otutab.txt
    # R script to select bacteria/archaea (eukaryotes), remove chloroplasts, mitochondria, and calculate proportions; output a filtered and sorted OTU table.
    # R脚本选择细菌古菌(真核)、去除叶绿体、线粒体并统计比例；输出筛选并排序的OTU表
    # The input is the OTU table result/raw/otutab.txt and the taxonomic annotation result/raw/otus.sintax.
    # 输入为OTU表result/raw/otutab.txt和物种注释result/raw/otus.sintax
    # The output is the filtered and sorted feature table result/otutab.txt and
    # 输出筛选并排序的特征表result/otutab.txt和
    # the contamination proportion file result/raw/otutab_nonBac.txt and the filtering details otus.sintax.discard.
    # 统计污染比例文件result/raw/otutab_nonBac.txt和过滤细节otus.sintax.discard
    # For fungal ITS data, please use the otutab_filter_nonFungi.R script to filter only fungi.
    # 真菌ITS数据，请改用otutab_filter_nonFungi.R脚本，只筛选真菌
    # 在 macOS 终端中运行。需已安装 R，并且上面的 wd、db 已设置。
    Rscript ${db}/script/otutab_filter_nonBac.R -h # Display parameter description / 显示参数说明
    Rscript ${db}/script/otutab_filter_nonBac.R \
      --input result/raw/otutab.txt \
      --taxonomy result/raw/otus.sintax \
      --output result/otutab.txt\
      --stat result/raw/otutab_nonBac.stat \
      --discard result/raw/otus.sintax.discard
    # Number of rows in the feature table after filtering 筛选后特征表行数, 272
    wc -l result/otutab.txt
    # Filter the corresponding sequences in the feature table
    #过滤特征表对应序列
    cut -f 1 result/otutab.txt | tail -n+2 > result/otutab.id
    usearch -fastx_getseqs result/raw/otus.fa \
        -labels result/otutab.id -fastaout result/otus.fa
    # Filter the corresponding sequence annotations in the feature table
    #过滤特征表对应序列注释
    awk 'NR==FNR{a[$1]=$0}NR>FNR{print a[$1]}'\
        result/raw/otus.sintax result/otutab.id \
        > result/otus.sintax

    # If you think the filtering is unreasonable, you can skip it.
    # 可选. 怀疑筛选不合理跳过
    # cp result/raw/otu* result/

    # Summary OTU table
    usearch -otutab_stats result/otutab.txt \
      -output result/otutab.stat
    cat result/otutab.stat
    # Pay attention to the minimum value, quantiles, or view the detailed sample data volume in result/raw/otutab_nonBac.stat for resampling.
    #注意最小值，如7333、分位数，或查看result/raw/otutab_nonBac.stat中样本详细数据量，用于重采样


    # Method方法2. emu annotation注释(可选)
    # cutadapt by each sample
    # for fq in temp/*.rename.fq; do
    #   sample=$(basename "$fq" .rename.fq)
    #   cutadapt -g "AGAGTTTGATCCTGGCTCAG...AAGTCSTAACAAGGTADCCSTA" \
    #     --error-rate=0.1 --action=trim --rc \
    #     -m 1000 -M 1800 -j 8 \
    #     -o "temp/${sample}.filtered.fq" "$fq";
    # done
    # # emu quantify (可选,~1h)
    # for fastq in temp/*.filtered.fq; do
    # sample=$(basename "$fastq" .filtered.fq)
    # # Create a directory for each sample 为每个样本创建输出目录
    # mkdir -p "result/emu/$sample"
    # # emu abundance丰度估计
    # emu abundance "$fastq" \
    #   --type map-pb \
    #   --db ${db}/emu_db_mar2026 \
    #   --output-dir "result/emu/$sample" \
    #   --threads 4
    # done


### 5.3 Normalization by subsampling 等量抽样标准化

    # Normlize by subsample 通过子抽样进行标准化
    # Use the vegan package for equal resampling. The input is the feature table in reads count format: result/otutab.txt.
    # 使用vegan包进行等量重抽样，输入reads count格式Feature表result/otutab.txt
    # You can specify the input file, sampling depth, and random seed. The output is the rarefied table result/otutab_rare.txt and the diversity file alpha/vegan.txt.
    # 可指定输入文件、抽样量和随机数，输出抽平表result/otutab_rare.txt和多样性alpha/vegan.txt
    mkdir -p result/alpha
    Rscript ${db}/script/otutab_rare.R --input result/otutab.txt \
      --depth 7333 --seed 1 \
      --normalize result/otutab_rare.txt \
      --output result/alpha/vegan.txt
    usearch -otutab_stats result/otutab_rare.txt \
      -output result/otutab_rare.stat
    cat result/otutab_rare.stat

## 6. Alpha diversity α多样性

### 6.1. Calculate alpha diversity 计算α多样性

    # Use USEARCH to calculate 14 alpha diversity indices (Chao1 has errors, do not use).
    # 使用USEARCH计算14种alpha多样性指数(Chao1有错勿用)
    # details in http://www.drive5.com/usearch/manual/alpha_metrics.html
    usearch -alpha_div result/otutab_rare.txt \
      -output result/alpha/alpha.txt

### 6.2. Calculate rarefaction richness 计算稀释丰富度

    # Rarefaction curve: Take the number of OTUs in 1%-100% of the sequences, sampling without replacement each time.
    # 稀释曲线：取1%-100%的序列中OTUs数量，每次无放回抽样
    # Rarefaction from 1%, 2% .. 100% in richness (observed OTUs)-method without_replacement https://drive5.com/usearch/manual/cmd_otutab_subsample.html
    usearch -alpha_div_rare result/otutab_rare.txt \
      -output result/alpha/alpha_rare.txt \
      -method without_replacement
    # Preview the results 预览结果
    head -n2 result/alpha/alpha_rare.txt
    # For samples with low sequencing depth, non-numeric values "-" may appear. See FAQ 8 for details on how to handle this.
    # 样本测序量低出现非数值"-"的处理，详见常见问题8
    sed -i "s/-/\t0.0/g" result/alpha/alpha_rare.txt

### 6.3. Filter by abundance 筛选高丰度菌

    # Calculate the mean of each feature. If there are groups, calculate the group means. You need to modify the group column name according to the experimental design metadata.txt.
    # 计算各特征的均值，有组再求分组均值，需根据实验设计metadata.txt修改组列名
    # The input files are the feature table result/otutab.txt and the experimental design metadata.txt.
    # 输入文件为feautre表result/otutab.txt，实验设计metadata.txt
    # The output is the mean of the feature table by group. An experiment may have multiple grouping methods.
    # 输出为特征表按组的均值-一个实验可能有多种分组方式
    # -h displays the script help (parameter description).
    # -h显示脚本帮助(参数说明)
    Rscript ${db}/script/otu_mean.R -h
    # scale: whether to standardize; zoom: standardize the sum; all: output the mean of all samples; type: calculation type, mean or sum.
    # scale是否标准化，zoom标准化总和，all输出全部样本均值，type计算类型mean或sum
    Rscript ${db}/script/otu_mean.R --input result/otutab.txt \
      --metadata result/metadata.txt \
      --group Group --thre 0 \
      --scale TRUE --zoom 100 --all TRUE --type mean \
      --output result/otutab_mean.txt
    # The result is the mean of all samples and each group.
    # 结果为全部和各组均值
    head -n3 result/otutab_mean.txt

    # For example, filter by an average abundance of >0.1% (you can choose 0.5 or 0.05) to get the OTU combination for each group. i=3 means starting from the third column. If you want to keep the 'all' column, change it to i=2. Here, the 'all' column is kept for drawing a Venn diagram for four-group comparison.
    # 如以平均丰度>0.1%筛选，可选0.5或0.05，得到每个组的OTU组合，i=3为从第三列开始，要保留all列的话改为i=2,这里为了进行四组比较的韦恩图绘制保留了all列
    awk 'BEGIN{OFS=FS="\t"}{if(FNR==1) {for(i=2;i<=NF;i++) a[i]=$i; print "OTU","Group";} \
        else {for(i=2;i<=NF;i++) if($i>0.1) print $1, a[i];}}' \
        result/otutab_mean.txt > result/alpha/otu_group_exist.txt
    head result/alpha/otu_group_exist.txt
    cut -f 2 result/alpha/otu_group_exist.txt | sort | uniq -c
    # Try it: How many OTUs/ASVs are there in each group at different abundances?
    # 试一试：不同丰度下各组有多少OTU/ASV
    # You can draw and display the common and unique Venn or network diagrams of each group at http://ehbio.com/test/venn/.
    # 可在 http://ehbio.com/test/venn/ 中绘图并显示各组共有和特有维恩或网络图
    # You can also draw Venn, upSetView, and Sankey diagrams at http://www.ehbio.com/ImageGP.
    # 也可在 http://www.ehbio.com/ImageGP 绘制Venn、upSetView和Sanky

## 7. Beta diversity β多样性

    # The results have multiple files, so a directory is needed.
    #结果有多个文件，需要目录
    mkdir -p result/beta/
    # Build a phylogenetic tree based on OTUs. Takes 6.7s.
    #基于OTU构建进化树 Make OTU tree, 6.7s
    usearch -cluster_agg result/otus.fa -treeout result/otus.tree
    # Generate 5 distance matrices in 1s: bray_curtis, euclidean, jaccard, manhattan, unifrac.
    #1s生成5种距离矩阵：bray_curtis, euclidean, jaccard, manhatten, unifrac
    usearch -beta_div result/otutab_rare.txt -tree result/otus.tree \
    -filename_prefix result/beta/

## 8. Taxonomic summary 物种注释分类汇总

    # 2-column format for OTU corresponding species annotation: remove the confidence value in sintax, keep only the species annotation, replace ":" with "_", and delete quotation marks.
    # OTU对应物种注释2列格式：去除sintax中置信值，只保留物种注释，替换:为_，删除引号
    cut -f 1,4 result/otus.sintax \
      |sed 's/\td/\tk/;s/:/__/g;s/,/;/g;s/"//g' \
      > result/taxonomy2.txt
    head -n3 result/taxonomy2.txt

    # 8-column format for OTU corresponding species: Note that the annotation is not uniform.
    # OTU对应物种8列格式：注意注释是非整齐
    # In the generated species table, fill in the blanks in OTU/ASV with "Unassigned".
    # 生成物种表格OTU/ASV中空白补齐为Unassigned
    awk 'BEGIN{OFS=FS="\t"}{delete a; a["k"]="Unassigned";a["p"]="Unassigned";a["c"]="Unassigned";a["o"]="Unassigned";a["f"]="Unassigned";a["g"]="Unassigned";a["s"]="Unassigned"; \
      split($2,x,";");for(i in x){split(x[i],b,"__");a[b[1]]=b[2];} \
      print $1,a["k"],a["p"],a["c"],a["o"],a["f"],a["g"],a["s"];}' \
      result/taxonomy2.txt > temp/otus.tax
    sed 's/;/\t/g;s/.__//g;' temp/otus.tax|cut -f 1-8 | \
      sed '1 s/^/OTUID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n/' \
      > result/taxonomy.txt
    head -n4 result/taxonomy.txt

    # Count phylum, class, order, family, genus, species. Use the rank parameter p, c, o, f, g, s, which are abbreviations for phylum, class, order, family, genus, species.
    # 统计门纲目科属，使用 rank参数 p c o f g s，为phylum, class, order, family, genus, species缩写
    mkdir -p result/tax
    for i in p c o f g s;do
      usearch -sintax_summary result/otus.sintax \
      -otutabin result/otutab_rare.txt -rank ${i} \
      -output result/tax/sum_${i}.txt
    done
    sed -i 's/(//g;s/)//g;s/"//g;s/\#//g;s/\/Chloroplast//g' result/tax/sum_*.txt
    # File line number 检查文件行即分类数量
    wc -l result/tax/sum_*.txt
    head -n3 result/tax/sum_s.txt

## 9. Workspace cleanup and data submission 空间清理及数据提交

    # Delete large intermediate files 删除中间大文件
    rm -rf temp/*.fq
    # Calculate md5 values for both ends for data submission
    # 分双端统计md5值，用于数据提交
    cd seq
    gzip *.fq
    md5sum *.fq.gz > ../result/md5sum.txt
    cat ../result/md5sum.txt
    cd ..


```
# The above is the pipeline based on Vsearh and Uusearch. Next, we also provide a method to process PacBio amplicon reads using the DADA2 R package to obtain accurate ASVs, which can provide species and diversity information.
# 以上是基于Vsearh、Usearch的流程，接下来我们还提供利用DADA2 R软件包处理PacBio扩增子reads获得精准的ASVs，可以得到物种及其多样性信息
# DADA2 uses a naive Bayesian classification algorithm combined with a database to annotate ASVs, which may produce false positives.
# DADA2使用朴素贝叶斯分类算法结合数据库注释ASVs，可能会出现假阳性
# Users can choose according to their own needs.
# 用户可根据自己的需求选择
```

# EasyAmplicon 2 PacBio Pipeline 分析流程 (DADA2,选学，视频待更新)

```
  # Before you run this pipeline for the first time, you must ensure that DADA2 and other R packages that the script depends on have been installed. This step only needs to be done once.
  # 在您第一次运行此流程之前，必须确保已经安装了DADA2及其他脚本依赖的R包。这个步骤只需要做一次。
  # The DADA2 package is hosted on Bioconductor and needs to be installed via BiocManager. Please open your R or Rstudio and enter and execute the following commands in the Console:
  # DADA2包托管在Bioconductor上，需要通过BiocManager来安装。请打开您的R或Rstudio，在控制台(Console)中输入并执行以下命令：
  # First, install Bioconductor's core management tool, BiocManager
  # 首先，安装Bioconductor的核心管理工具 BiocManager
  if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager")
  # Then, install DADA2 via BiocManager
  # 然后，通过 BiocManager 安装 DADA2
  BiocManager::install("dada2")
  # In addition, this script also requires the argparse package to parse command-line arguments, which can be installed in the conventional way.
  # 此外，该脚本还需要 argparse 包来解析命令行参数，通过常规方式安装
  install.packages("argparse")
  # Note: When installing DADA2, a large amount of compilation and installation information may appear in the console. Please wait patiently for it to complete. If you encounter problems, please check your R language environment or network connection according to the prompt.
  # 注意： 安装DADA2时，控制台可能会出现大量的编译和安装信息，请耐心等待其完成。如果遇到问题，请根据提示信息检查您的R语言环境或网络连接。
```
     # Define paths for input, output, metadata, and the R script
       # INPUT_DIR: Directory containing the raw FASTQ sequence files.
       # OUTPUT_DIR: Directory where the DADA2 analysis results will be saved.
       # METADATA: Path to the metadata file, which should contain sample information.
       # SCRIPT_PATH: Path to the R script that will be executed.
       # TAXONOMY_DB: Path to the taxonomy database file.
     # 定义输入、输出、元数据和R脚本的路径
       # INPUT_DIR: 包含原始FASTQ序列文件的目录。
       # OUTPUT_DIR: 用于保存DADA2分析结果的目录。
       # METADATA: 元数据文件的路径，应包含样本信息。
       # SCRIPT_PATH: 将要执行的R脚本的路径。
       # TAXONOMY_DB: 物种注释数据库文件的路径。
       INPUT_DIR="${wd}/seq"
       OUTPUT_DIR="${wd}/result/pacbio_dada2_output"
       METADATA="${wd}/result/metadata.txt"
       SCRIPT_PATH="${db}/script/DADA2_PB.R"
       TAXONOMY_DB="${db}/DADA2/silva_nr99_v138.1_train_DADA2.fa.gz"
       # Run the R script using Rscript
       # This command executes the DADA2_PB.R script with several command-line arguments.
       # --input_dir: Specifies the directory with the input FASTQ files.
       # --output_dir: Specifies the directory to store the output results.
       # --metadata_file: Provides the path to the metadata file.
       # --taxonomy_db: Provides the path to the taxonomy database.
       # --threads: Sets the number of threads for parallel processing to improve performance.
       # 使用 Rscript 运行 R 脚本
       # 该命令使用多个命令行参数执行 DADA2_PB.R 脚本。
       # --input_dir: 指定输入FASTQ文件所在的目录。
       # --output_dir: 指定存放输出结果的目录。
       # --metadata_file: 提供元数据文件的路径。
       # --taxonomy_db: 提供物种注释数据库的路径。
       # --threads: 设置用于并行处理的线程数，以提高性能。
       Rscript ${db}/script/DADA2_PB.R \
           --input_dir ${INPUT_DIR} \
           --output_dir ${OUTPUT_DIR} \
           --metadata_file ${METADATA} \
           --taxonomy_db ${TAXONOMY_DB} \
           --threads 8

       # --- DADA2_PB.R --help information ---
       # --- DADA2_PB.R 的 --help 帮助信息 ---
       # usage: DADA2_PB.R [-h] --input_dir INPUT_DIR --output_dir OUTPUT_DIR
       #                   --metadata_file METADATA_FILE [--fwd_primer FWD_PRIMER]
       #                   [--rev_primer REV_PRIMER] [--min_len MIN_LEN]
       #                   [--max_len MAX_LEN] [--max_ee MAX_EE] [--threads THREADS]
       #
       # DADA2 pipeline for PacBio data. (用于PacBio数据的DADA2流程)
       #
       # options:
       #   -h, --help            show this help message and exit
       #   --input_dir INPUT_DIR
       #                         Path to the directory containing input FASTQ files.
          (输入FASTQ文件所在目录的路径)
       #   --output_dir OUTPUT_DIR
       #                         Path to the directory where results will be saved.
          (用于保存结果的目录路径)
       #   --metadata_file METADATA_FILE
       #                         Path to the metadata file. Must contain a 'SampleID' column.
          (元数据文件路径，必须包含'SampleID'列)
       #   --fwd_primer FWD_PRIMER
       #                         Forward primer sequence (e.g., 27F). (正向引物序列，例如27F)
       #   --rev_primer REV_PRIMER
       #                         Reverse primer sequence (e.g., 1492R). (反向引物序列，例如1492R)
       #   --min_len MIN_LEN     Minimum length of reads to keep after filtering.
          (过滤后保留序列的最小长度)
       #   --max_len MAX_LEN     Maximum length of reads to keep after filtering.
          (过滤后保留序列的最大长度)
       #   --max_ee MAX_EE       Maximum expected errors allowed. (允许的最大期望误差)
       #   --threads THREADS     Number of threads for multithreading. (用于多线程的线程数)
       #   --taxonomy_db TAXONOMY_DB    Path to the taxonomy database file (e.g., SILVA, GTDB). (物种注释数据库文件路径，例如SILVA、GTDB)
# PICRUSt2 Functional Prediction
# PICRUSt2功能预测

    # (Optional) PICRUSt2 (Linux/Linux subsystem on Windows, requires >16GB memory)
    # (可选)PICRUSt2(Linux/Windows下Linux子系统，要求>16GB内存)
    # Method 1. Direct installation
    # 方法1. 直接安装
    n=picrust2
    conda create -n ${n} -c bioconda -c conda-forge ${n}=2.3.0_b
    # Method 2. Import installation environment (recommended)
    # 方法2. 导入安装环境(推荐)
    n=picrust2
    # Copy the installation package, or download my packaged environment
    # 复制安装包，或下载我的环境打包
    wget -c ftp://download.nmdc.cn/tools/conda/${n}.tar.gz
    # Specify the installation directory and decompress
    # 指定安装目录并解压
    condapath=~/miniconda3
    mkdir -p ${condapath}/envs/${n}
    tar -xvzf ${n}.tar.gz -C ${condapath}/envs/${n}
    # Activate the environment and initialize
    # 激活环境并初始化
    conda activate picrust2
    conda unpack
    # Load the environment
    # 加载环境
    conda activate picrust2
    # Enter the working directory. The working directory needs to be modified on the server.
    # 进入工作目录，服务器要修改工作目录
    mkdir -p ${wd}/result/picrust2
    cd ${wd}/result/picrust2
    # Run the pipeline. Memory: 15.7GB, time: 12m. Insufficient memory will cause the program to be interrupted. The out directory will only have an intermediate/ folder. A device with large memory is required.
    # 运行流程，内存15.7GB，耗时12m；内存不足会导致程序中断，out目录里只有一个intermediate/文件夹，需使用大内存设备运行
    picrust2_pipeline.py -s ../otus.fa -i ../otutab.txt -o ./out -p 8
    # Add EC/KO/Pathway annotations
    # 添加EC/KO/Pathway注释
    cd out
    add_descriptions.py -i pathways_out/path_abun_unstrat.tsv.gz -m METACYC \
    -o pathways_out/path_abun_unstrat_descrip.tsv.gz
    add_descriptions.py -i EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -m EC \
      -o EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz
    add_descriptions.py -i KO_metagenome_out/pred_metagenome_unstrat.tsv.gz -m KO \
      -o KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz 
    # Merge KEGG by hierarchy
    # KEGG按层级合并
    db=~/EasyMicrobiome
    zcat KO_metagenome_out/pred_metagenome_unstrat.tsv.gz > KEGG.KO.txt
    python3 ${db}/script/summarizeAbundance.py \
      -i KEGG.KO.txt \
        -m ${db}/kegg/KO1-4.txt \
        -c 2,3,4 -s ',+,+,' -n raw \
        -o KEGG
    # Count the number of features at each level
    # 统计各层级特征数量
    wc -l KEGG*

# Evolution Tree
# Evolution进化树

    # Switch to gitbash
    #切换gitbash
    cd ${wd}
    mkdir -p result/tree
    cd ${wd}/result/tree

## Filter high-abundance/specified features
## 筛选高丰度/指定的特征

    # Method 1. Filter features by abundance, usually 0.001 or 0.005, and the number of OTUs is in the range of 30-150.
    #方法1. 按丰度筛选特征，一般选0.001或0.005，且OTU数量在30-150个范围内
    # Count the number of ASVs in the feature table, e.g., a total of 1234.
    #统计特征表中ASV数量，如总计1234个
    tail -n+2 ../otutab_rare.txt | wc -l
    # Filter high-abundance OTUs by a relative abundance of 0.2%.
    #按相对丰度0.2%筛选高丰度OTU
    usearch -otutab_trim ../otutab_rare.txt \
        -min_otu_freq 0.002 \
        -output otutab.txt
    # Count the number of features in the filtered OTU table, a total of ~105.
    #统计筛选OTU表特征数量，总计~105个
    tail -n+2 otutab.txt | wc -l

    # Method 2. Filter by quantity
    #方法2. 按数量筛选
    # # Sort by abundance, from largest to smallest by default.
    # #按丰度排序，默认由大到小
    # usearch -otutab_sortotus ../otutab_rare.txt  \
    #     -output otutab_sort.txt
    # # Extract the specified number of top OTU IDs from the high-abundance OTUs, e.g., Top100.
    # #提取高丰度中指定Top数量的OTU ID，如Top100,
    # sed '1 s/#OTU ID/OTUID/' otutab_sort.txt \
    #     | head -n101 > otutab.txt

    # Modify the feature ID column name
    #修改特征ID列名
    sed -i '1 s/#OTU ID/OTUID/' otutab.txt
    # Extract IDs for sequence extraction
    #提取ID用于提取序列
    cut -f 1 otutab.txt > otutab_high.id

    # Filter the OTU sequences corresponding to high-abundance bacteria/specified differential bacteria.
    # 筛选高丰度菌/指定差异菌对应OTU序列
    usearch -fastx_getseqs ../otus.fa -labels otutab_high.id \
        -fastaout otus.fa
    head -n 2 otus.fa

    ## Filter OTU for species annotation
    ## 筛选OTU对物种注释
    awk 'NR==FNR{a[$1]=$0} NR>FNR{print a[$1]}' ../taxonomy.txt \
        otutab_high.id > otutab_high.tax

    # Get the mean of the OTU corresponding group for the sample heatmap.
    #获得OTU对应组均值，用于样本热图
    # Depends on the mean calculated by group in the previous otu_mean.R.
    #依赖之前otu_mean.R计算过按Group分组的均值
    awk 'NR==FNR{a[$1]=$0} NR>FNR{print a[$1]}' ../otutab_mean.txt otutab_high.id \
        | sed 's/#OTU ID/OTUID/' > otutab_high.mean
    head -n3 otutab_high.mean

    # Merge species annotation and abundance into an annotation file.
    #合并物种注释和丰度为注释文件
    cut -f 2- otutab_high.mean > temp
    paste otutab_high.tax temp > annotation.txt
    head -n 3 annotation.txt

## Build a phylogenetic tree
## 构建进化树

    # The starting files are otus.fa (sequences) and annotation.txt (species and relative abundance) in the result/tree directory.
    # 起始文件为 result/tree目录中 otus.fa(序列)、annotation.txt(物种和相对丰度)文件
    # Use Muscle for sequence alignment, takes 3s.
    # Muscle软件进行序列对齐，3s
    muscle -in otus.fa -out otus_aligned.fas

    ### Method 1. Use IQ-TREE to quickly build an ML phylogenetic tree, takes 2m.
    ### 方法1. 利用IQ-TREE快速构建ML进化树，2m
    # rm -rf iqtree
    # mkdir -p iqtree
    # iqtree -s otus_aligned.fas \
    # -bb 1000 -redo -alrt 1000 -nt AUTO \
    # -pre iqtree/otus

    ### Method 2. FastTree for fast tree building (Linux)
    ### 方法2. FastTree快速建树(Linux)
    # Note that the input file for FastTree is in FASTA format, not the commonly used Phylip format. The output file is in Newick format.
    # 注意FastTree软件输入文件为fasta格式的文件，而不是通常用的Phylip格式。输出文件是Newick格式。
    # This method is suitable for big data, such as phylogenetic trees with hundreds of OTUs!
    # 该方法适合于大数据，例如几百个OTUs的系统发育树！
    # On Ubuntu, you can use `sudo apt install fasttree` to install fasttree.
    # Ubuntu上安装fasttree可以使用`sudo apt install fasttree`
    cd result/tree
    fasttree -gtr -nt otus_aligned.fas > otus.nwk