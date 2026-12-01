[TOC]

# EasyAmplicon 2 Software and Database Installation Tutorial (macOS)
# EasyAmplicon 2 软件与数据库安装教程（macOS）

    # Author作者: Yong-xin Liu(刘永鑫), Tong Chen(陈同), Hao Luo(罗豪), Defeng Bai(白德凤), et al.
    # Update更新时间: 2026-11-30
    # Version版本: 2.2
    # System系统: macOS 10.12+，默认 shell 为 zsh
    # 在 RStudio 中打开本文件，把命令发到 Terminal，不要发到 Console。

Software download软件下载:
* GitHub: [https://github.com/YongxinLiu/EasyAmplicon](https://github.com/YongxinLiu/EasyAmplicon)


## 1. Install安装 Git、R、RStudio

macOS 上用官网安装包或 Homebrew。Git 也可随 Xcode Command Line Tools 安装。

    # xcode-select --install
    # /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
    # brew install git wget
    # brew install --cask r
    # brew install --cask rstudio

R 4.x.x: https://www.r-project.org/
RStudio: https://posit.co/download/rstudio-desktop/

统计和绘图需要较多 R 包。Apple Silicon 不要使用 Windows 的 `db/win/4.x.zip`。Intel Mac 可以选用百度网盘里的 `db/mac/R4.2_mac_libraryX86_64.zip`：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315

在 RStudio 的 Console 中安装常用包：

    if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
    BiocManager::install("dada2")
    install.packages(c("argparse", "tidyverse", "vegan"))

也可以在 Terminal 里一次安装：

    Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager"); BiocManager::install("dada2", ask=FALSE, update=FALSE); install.packages(c("argparse","tidyverse","vegan"), ask=FALSE)'

安装时控制台会出现大量编译信息，等它结束。报错时按提示检查 R 和网络。

---

## 2. Paths and Homebrew路径与命令行工具

    # 软件目录、分析目录、EasyMicrobiome 目录。按自己的位置修改。
    soft=~/miniconda3
    wd=~/amplicon
    db=~/EasyMicrobiome

    # GNU sed 和 coreutils 放到 PATH 前面后，sed -i、cat -A 与 Linux 版一致。
    # Apple 芯片的 Homebrew 在 /opt/homebrew，Intel Mac 在 /usr/local。
    brew install coreutils gawk gnu-sed wget
    brew_prefix=$(brew --prefix 2>/dev/null || true)
    if [ -n "${brew_prefix}" ] && [ -x "${brew_prefix}/opt/coreutils/libexec/gnubin/cat" ]; then
      export PATH="${brew_prefix}/opt/gnu-sed/libexec/gnubin:${brew_prefix}/opt/coreutils/libexec/gnubin:${PATH}"
    else
      echo "尚未安装 GNU coreutils。先运行: brew install coreutils gawk gnu-sed"
    fi

    mkdir -p ${soft} ${wd} $(dirname ${db})
    export PATH=${soft}/bin:${soft}/condabin:${PATH}
    echo $PATH
    echo $SHELL
    cd ${wd}

`$SHELL` 应显示 `/bin/zsh`。

---

## 3. Install Conda安装 Conda 和常用工具包

按 CPU 架构下载 Miniconda。安装后关闭 Terminal 再打开，提示符前出现 `(base)` 即成功。

    arch=$(uname -m)
    if [[ "$arch" == "arm64" ]]; then
      echo "Apple Silicon，下载 arm64"
      wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh
      installer="Miniconda3-latest-MacOSX-arm64.sh"
    elif [[ "$arch" == "x86_64" ]]; then
      echo "Intel Mac，下载 x86_64"
      wget -c https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh
      installer="Miniconda3-latest-MacOSX-x86_64.sh"
    else
      echo "未知架构: $arch"
      exit 1
    fi

    bash "$installer" -b -f -p ${soft}
    ~/miniconda3/condabin/conda init zsh
    source ~/.zshrc
    conda -V
    python --version

    conda config --add channels bioconda
    conda config --add channels conda-forge
    conda config --show channels
    conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
    conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
    conda install mamba -y
    mamba install pandas -y
    mamba install conda-pack -y
    conda config --show-sources
    conda env list

更多 conda 教程：[Nature Method：Bioconda解决生物软件安装的烦恼](https://mp.weixin.qq.com/s/SzJswztVB9rHVh3Ak7jpfA)
[一文掌握Conda软件安装：虚拟环境、软件通道、加速solving、跨服务器迁移](https://mp.weixin.qq.com/s/tKAU09_w7Cu7khA9M2EGEQ)

---

## 4. Install EasyAmplicon安装流程

    cd ${wd}
    git clone https://github.com/YongxinLiu/EasyAmplicon
    cd EasyAmplicon
    chmod +x *.sh

---

## 5. Install EasyMicrobiome安装依赖

EasyAmplicon 2 依赖 EasyMicrobiome，其中包括脚本、macOS 软件和数据库。网址：https://github.com/YongxinLiu/EasyMicrobiome

三种下载方式选一种。目录已经存在时跳过下载。

    # 方法1. 网页下载 Code -> Download ZIP，再解压
    # unzip EasyMicrobiome-master.zip
    # mv EasyMicrobiome-master EasyMicrobiome

    # 方法2. 备用链接
    # cd $(dirname ${db})
    # wget -c ftp://download.nmdc.cn/tools/soft/EasyMicrobiome.tar.gz
    # tar -xvzf EasyMicrobiome.tar.gz

    # 方法3. git
    cd $(dirname ${db})
    git clone https://github.com/YongxinLiu/EasyMicrobiome
    # 旧版更新
    # cd ${db} && git pull

    chmod +x ${db}/mac/* ${db}/script/*
    echo "export PATH=\"\$PATH:${db}/mac:${db}/script\"" >> ~/.zshrc
    source ~/.zshrc
    echo $PATH

---

## 6. Create the easyamplicon2 environment创建环境并安装核心工具

**macOS 推荐方法 1。** 百度网盘里的 `easyamplicon2.tar.gz` 是 Linux 打包环境，不能在 Mac 上运行。只有在同一台 Mac 上用 `conda pack` 打出来的包，才使用方法 2。

    cd ${wd}/EasyAmplicon

    # 方法1. 按本机架构直接安装（推荐）
    conda env create -f EasyAmplicon2.yaml
    conda activate easyamplicon2

    # 方法2. 解压同一架构的 Mac 打包环境
    # s=easyamplicon2
    # soft=~/miniconda3
    # 百度网盘：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315
    # 文件路径：db/amplicon/easyamplicon2.tar.gz
    # mkdir -p ${soft}/envs/${s}
    # tar -xvzf ${s}.tar.gz -C ${soft}/envs/${s}
    # conda activate ${s}
    # conda-unpack

Singularity 镜像 `easyamplicon2.sif` 是 Linux 容器，macOS 不使用这一步。

---

## 7. Database Installation数据库下载

**转换好的数据库和原始数据库二选一。** 文件放在 `EasyMicrobiome/db/amplicon`，流程通过 `${db}` 读取。

### 方法1. 下载转换好的数据库

百度网盘：https://pan.baidu.com/s/1Ikd_47HHODOqC3Rcx6eJ6Q?pwd=0315

文件路径:
- db/amplicon/silva/SILVA_138.2_SSURef_NR99_tax_modified.fasta.gz
- db/amplicon/usearch/gtdb_bac120_ssu_r226.fasta.gz
- db/amplicon/usearch/default_emu_2025.fasta.gz
- db/amplicon/usearch/ncbi_16S2025.fasta.gz
- db/amplicon/GTDB/GTDB_Emu/bac120_taxonomy_r226.tsv
- db/amplicon/GTDB/GTDB_Emu/bac120_ssu_reps_r226.fna.gz
- db/amplicon/silva/Silva_Emu/Silva_Emu_reps_2025.fasta.gz
- db/amplicon/silva/Silva_Emu/Silva_Emu_taxonomy_2025.tsv

### 方法2. 下载原始数据库后自行格式化

Silva: https://www.arb-silva.de/current-release/Exports
  - SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz

GTDB: https://data.gtdb.aau.ecogenomic.org/releases/release226/226.0/
  - bac120_taxonomy_r226.tsv; bac120_ssu_reps_r226.fna.gz; ssu_all_r226.fna.gz

NCBI: https://ftp.ncbi.nlm.nih.gov/blast/db/
  - 16S_ribosomal_RNA.tar.gz

Emu: https://osf.io/56uf7/files/osfstorage
  - emu_default.tar.gz

---

## 8. Add environment variables (optional)添加环境变量

    echo "export PATH=\"\$PATH:${db}/mac:${db}/script:${soft}/bin\"" >> ~/.zshrc
    source ~/.zshrc

---

## 9. Software packaging (optional)软件打包

在 Mac 上打包，得到的压缩包只能在相同架构的 Mac 上用方法 2 解压。

    mkdir -p ~/project/easyamplicon2/package
    cd ~/project/easyamplicon2/package
    conda activate easyamplicon2
    conda pack -f -n easyamplicon2 -o easyamplicon2.tar.gz

---

## 10. macOS notes注意事项

    # 1. 本脚本按 uname -m 选择 arm64 或 x86_64 的 Miniconda。
    # 2. 环境变量写入 ~/.zshrc，不写入 ~/.bashrc。
    # 3. 权限不够时，确认 ${db}/mac 和 ${db}/script 属于当前用户，再执行 chmod +x。
    # 4. 下载慢时改用百度网盘。Linux 的 conda-pack 和 Singularity 镜像不要拿到 Mac 上运行。
    # 5. Apple Silicon 上如果 usearch 报 Bad CPU type，改用 vsearch。
    # 6. 编译 R 包前先安装 Xcode Command Line Tools：xcode-select --install

---

## 11. Reference参考链接

* [EasyAmplicon GitHub](https://github.com/YongxinLiu/EasyAmplicon)
* [QIIME2 Official Tutorial / 官方教程](https://docs.qiime2.org/)
* [PICRUSt2 Documentation / 文档](https://github.com/picrust/picrust2/wiki)
* [SILVA Database / 数据库](https://www.arb-silva.de/)
* [UNITE Fungal Database / 真菌数据库](https://unite.ut.ee/)
* [GTDB Official Website / 官网](https://gtdb.ecogenomic.org/)
* [RDP Classifier](https://sourceforge.net/projects/rdp-classifier/)

---
