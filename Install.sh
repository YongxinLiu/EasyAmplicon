[TOC]

# EasyAmplicon 2 Software and Database Installation Tutorial(软件与数据库安装教程)

    # Author作者: Yong-xin Liu(刘永鑫),,Tong Chen(陈同), Hao Luo(罗豪), Defeng Bai(白德凤), et al.
    # Update更新时间: 2026-11-28
    # Version版本: 2.2

Software download软件下载:
* GitHub: [https://github.com/YongxinLiu/EasyAmplicon](https://github.com/YongxinLiu/EasyAmplicon)*

---
## 0. Install安装 Git、R、RStudio

Please install the dependency software according to your system (Win/Mac/Linux).

# R 4.x.x is recommended for running R scripts
https://www.r-project.org/. It is also recommended that Rtools be installed for source code packages.
RStudio 2025.xx.x is a integrated development environment for R https://posit.co/download/rstudio-desktop/

# Git (Windows users need to install it separately)
# Git（仅Windows用户需单独安装）
Git for Windows 2.xx.x (Windows only) http://gitforwindows.org/

# R packages quick install
The statistics and visualization may require > 500 R packages. Installation is time-consuming and may also rely on other compilation tools. 
You can download all needed R packages in https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315 db/win/4.x.zip or db/mac/R4.2_mac_libraryX86_64.zip, then unzip and take the `4.x` folder in C:\Users\[$UserName]\AppData\Local\R\win-library\
    # Note: If an R package is missing, you can install it separately using the following methods
    # 注意：如显示缺少某个R包，可以通过以下方法单独安装
    # For example, the DADA2 package is hosted on Bioconductor and needs to be installed via BiocManager.
    # 例如DADA2包托管在Bioconductor上，需要通过BiocManager来安装。
    # Please open your R or Rstudio, and enter and execute the following commands in the Console:
    # 请打开您的R或Rstudio，在控制台(Console)中输入并执行以下命令：
    # First, install BiocManager's core management tool, BiocManager
    # 首先，安装Bioconductor的核心管理工具 BiocManager
    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
    # Then, install DADA2 via BiocManager
    # 然后，通过 BiocManager 安装 DADA2
    BiocManager::install("dada2")
    # In addition, some R packages can be installed in the conventional way. For example, if you need the argparse package to parse command line arguments, you can use:
    # 此外，一些R包可以通过常规方式安装，比如需要 argparse 包来解析命令行参数，就可以使用：
    install.packages("argparse")
    # When installing various R packages, a large amount of compilation and installation information may appear in the console. Please wait patiently for it to complete. If you encounter problems, please check your R language environment or network connection according to the prompt.
    # 安装各类R包时，控制台可能会出现大量的编译和安装信息，请耐心等待其完成。如果遇到问题，请根据提示信息检查您的R语言环境或网络连接。



## 1. EasyAmplicon 2 conda enviroment

需要在Linux环境下和Windows中Ubuntu子系统中下运行

    # Software installation directory (conda is recommended)
    # 软件安装目录（推荐conda）
    soft=~/miniconda3
    # Database storage location
    # 数据库保存位置，Linux服务器建议~/db，子系统推荐 /mnt/d/amplicon2/db，无d盘改为c
    wd=/mnt/d/amplicon
    db=/mnt/d/amplicon/db

    mkdir -p ${db}
    export PATH=${soft}/bin:${soft}/condabin:${PATH}
    echo $PATH
    cd $wd

Conda Installation 安装 Conda 和常用工具包

    # Download the latest version of miniconda3 v24.9.2, installation date 2024/11/12, 141.47 Mb
    # 下载最新版miniconda3 v24.9.2 , 安装日期2024/11/12, 141.47 Mb
    wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
    
    # Install, -b for batch, -f for no prompt, -p for directory, type yes for license agreement
    # 安装，-b批量，-f无提示，-p目录，许可协议打yes
    bash Miniconda3-latest-Linux-x86_64.sh -b -f 
    # Activate, then close and reopen the terminal, success if (base) appears before the prompt
    # 激活，然后关闭终端重开，提示符前出现(base)即成功
    ~/miniconda3/condabin/conda init
    source ~/.bashrc
    # Check version, conda 25.5.1, python 3.13.5
    # 查看版本，conda 25.5.1, python 3.13.5
    conda -V  # 25.5.1
    python --version  # 3.13.5
    # Add frequently used channels添加常用频道
    conda config --add channels bioconda # Bioconda for bioinformatics software / 生物软件
    conda config --add channels conda-forge # Highest priority / Conda-forge has the highest priority
    # Show channels 查看软件安装渠道
    conda config --show channels
  
    # The default conda configuration file is ~/.condarc. Check the configuration file location
    # conda默认配置文件为 ~/.condarc 查看配置文件位置
    # You are using a new version of Conda (≥24), which requires users to manually accept the Terms of Service (ToS) for each source, otherwise the corresponding channel cannot be used.
    # 你使用的是新版本 Conda（≥24），它要求用户必须手动接受各个源的服务条款（ToS），否则不能使用对应的频道。
    # conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
    # conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
    # mamba is a CLI tool for managing environments. Compared to conda, mamba rewrites some of conda's functions in C++, significantly improving operational efficiency. It can perform parallel downloads and uses libsolv from the rpm package management tool to resolve environment dependencies faster.
    # mamba是用于管理环境的 CLI 工具。相比于 conda，mamba 是用 c++重写了 conda 的部分功能，运行效率显著提高，可以进行并行的下载，使用 rpm 包管理工具中的 libsolv，可以更快的解决环境依赖问题。
    conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
    conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
    conda install mamba -y
    mamba install pandas -y
    mamba install conda-pack -y
    
    #conda config --set channel_priority strict # Set strict channel priority (better not to use) / 设置严格的仓库优先级（最好不要使用）
    #conda config --set channel_priority flexible # Disable channel priority / 禁用仓库优先级
    
    conda config --show-sources
    # List conda environments
    # 查看虚拟环境列表 
    conda env list

For more Chinese tutorials on conda installation and use, please refer to: [Nature Method: Bioconda solves the trouble of biological software installation](https://mp.weixin.qq.com/s/SzJswztVB9rHVh3Ak7jpfA)
更多conda中文安装使用教程参考：[Nature Method：Bioconda解决生物软件安装的烦恼](https://mp.weixin.qq.com/s/SzJswztVB9rHVh3Ak7jpfA)
[Mastering Conda Software Installation in One Article: Virtual Environments, Software Channels, Accelerating Solving, and Cross-Server Migration](https://mp.weixin.qq.com/s/tKAU09_w7Cu7khA9M2EGEQ)
[一文掌握Conda软件安装：虚拟环境、软件通道、加速solving、跨服务器迁移](https://mp.weixin.qq.com/s/tKAU09_w7Cu7khA9M2EGEQ)

---

## 2. Software Installation 软件安装

### 2.1 Install安装 EasyAmplicon 2

下载EasyAmplicon最新版 https://github.com/YongxinLiu/EasyAmplicon 作为正对照模板

    git clone https://github.com/YongxinLiu/EasyAmplicon

### 3. Install dependency 安装依赖 EasyMicrobiome

EasyAmplicon 2 depends on EasyMicrobiome, which includes a collection of many scripts, software and databases. Website: https://github.com/YongxinLiu/EasyMicrobiome
EasyAmplicon 2 依赖EasyMicrobiome，其包括众多脚本、软件和数据库的集合，网址：https://github.com/YongxinLiu/EasyMicrobiome

    # Method 1. Download from the webpage
    # 方法1. 网页中下载
    # In https://github.com/YongxinLiu/EasyMicrobiome, click Code -> Download ZIP to download the compressed package, upload it to the server, and unzip it.
    # https://github.com/YongxinLiu/EasyMicrobiome 中Code Download ZIP下载压缩包，上传至服务器，并解压
    unzip EasyMicrobiome-master.zip
    mv EasyMicrobiome-master EasyMicrobiome
    
    # Method 2. Download from an alternative link
    # 方法2. 备用链接下载
    wget -c ftp://download.nmdc.cn/tools/soft/EasyMicrobiome.tar.gz
    tar -xvzf EasyMicrobiome.tar.gz
    
    # Method 3. Download with git, git needs to be installed, pay attention to network issues
    # 方法3. git下载，需安装git，注意网络问题
    git clone https://github.com/YongxinLiu/EasyMicrobiome
    # Update old version
    # 旧版更新
    cd EasyMicrobiome && git pull && cd ../
    
    # Software installation
    # 软件安装
    # Add executable permission to linux commands
    # 添加linux命令可执行权限
    # cd /mnt/d/
    chmod +x `pwd`/EasyMicrobiome/linux/* `pwd`/EasyMicrobiome/script/*
    # Add environment variables
    # 添加环境变量
    echo "export PATH=\"$PATH:`pwd`/EasyMicrobiome/linux:`pwd`/EasyMicrobiome/script\"" >> ~/.bashrc
    source ~/.bashrc
    echo $PATH

### 4. Create environment and install core tools创建环境并安装核心工具

    # Create, install and activate the EasyAmplicon2 environment
    # **Note: Choose one of the two options: direct installation or download and unzip for installation. If one method fails, try the other.**
    # **注：直接安装、下载解压安装，二选一。一种方法不成功，尝试另一种。**
    cd $wd

    # Method方法1.Download & install下载安装(recommended推荐)
    ### Specify conda file name指定conda文件名
    s=easyamplicon2
    soft=~/miniconda3
    ### Download and install Baidu Net Disk 百度网盘下载链接：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315
    # File path文件路径：db/amplicon/easyamplicon2.tar.gz
    ### Specify installation directory 指定安装目录，~21s(SSD)
    mkdir -p ${soft}/envs/${s}
    time tar -xvzf ${s}.tar.gz -C ${soft}/envs/${s}
    ### Activate the environment
    ### 启动环境
    conda activate ${s}
    ### Initialize the environment 初始化环境
    conda-unpack

    # Method方法2.Direct installation直接安装
    conda env create -f EasyAmplicon2.yaml
    conda activate easyamplicon2

    ## Method 3. Download and run with Singularity (recommended)
    ## 方法3.下载singularity
    ### Download Singularity image下载Singularity镜像
    # Baidu Net Disk 百度网盘下载链接: https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315  
    # File path 文件路径: db/amplicon/easyamplicon2.sif  
    ### Specify storage directory指定存放目录
    mkdir -p ~/singularity/easyamplicon2
    mv easyamplicon2.sif ~/singularity/easyamplicon2/
    ### Run the environment运行环境
    singularity exec ~/singularity/easyamplicon2/easyamplicon2.sif bash

## 4. Database Installation 数据库下载

**Note: Choose one of two options: direct installation or download and unzip for installation. If one method fails, try the other.**
**注：直接下载转换好格式的数据库、下载原始数据库，二选一。一种方法不成功，尝试另一种。**

### Download the pre-formatted database 方法1. 下载数据库

Baidu Net Disk 数据库百度网盘下载链接：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315 

File path 文件路径:  
- db/amplicon/silva/SILVA_138.2_SSURef_NR99_tax_modified.fasta.gz  
- db/amplicon/usearch/gtdb_bac120_ssu_r226.fasta.gz  
- db/amplicon/usearch/default_emu_2025.fasta.gz  
- db/amplicon/usearch/ncbi_16S2025.fasta.gz  
- db/amplicon/GTDB/GTDB_Emu/bac120_taxonomy_r226.tsv
- db/amplicon/GTDB/GTDB_Emu/bac120_ssu_reps_r226.fna.gz
- db/amplicon/silva/Silva_Emu/Silva_Emu_reps_2025.fasta.gz
- db/amplicon/silva/Silva_Emu/Silva_Emu_taxonomy_2025.tsv

全部存放在EasyMicrobiome/db/amplicon文件夹中

### Download the original reference databases (manual conversion required) 方法2. 下载原始参考数据库及格式化

Silva: https://www.arb-silva.de/current-release/Exports
  - SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz  
 
GTDB: https://data.gtdb.aau.ecogenomic.org/releases/release226/226.0/  
  - bac120_taxonomy_r226.tsv; bac120_ssu_reps_r226.fna.gz ; ssu_all_r226.fna.gz

NCBI: https://ftp.ncbi.nlm.nih.gov/blast/db/  
  - 16S_ribosomal_RNA.tar.gz  

Emu: https://osf.io/56uf7/files/osfstorage  
  - emu_default.tar.gz  

## 5. Add environment variables (optional) 添加环境变量

    echo "export PATH=\"$PATH:${wd}/EasyMicrobiome/db/amplicon\"" >> ~/.bashrc
    echo "export PATH=\"$PATH:${soft}/bin\"" >> ~/.bashrc
    source ~/.bashrc

---


## 6. Software packaging (optional) 软件打包

    mkdir -p ~/project/easyamplicon2/package
    cd ~/project/easyamplicon2/package
    conda activate easyamplicon2
    conda pack -f -n easyamplicon2 -o easyamplicon2.tar.gz

---

## 7. Reference 参考链接

* [amplicon2 GitHub](https://github.com/YongxinLiu/EasyAmplicon)
* [QIIME2 Official Tutorial / 官方教程](https://docs.qiime2.org/)
* [PICRUSt2 Documentation / 文档](https://github.com/picrust/picrust2/wiki)
* [SILVA Database / 数据库](https://www.arb-silva.de/)
* [UNITE Fungal Database / 真菌数据库](https://unite.ut.ee/)
* [GTDB Official Website / 官网](https://gtdb.ecogenomic.org/)
* [RDP Classifier](https://sourceforge.net/projects/rdp-classifier/)

---
