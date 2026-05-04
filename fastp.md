# fast是什么

`fastp` 是一个**高性能的 FASTQ 文件预处理工具**，专为高通量测序数据（NGS）设计。

## 主要功能

### 1. 质量控制（QC）
- 过滤低质量的 reads
- 去除 N 碱基过多的 reads
- 过滤过短或过长的 reads
- 生成质量统计报告（JSON + HTML 格式）

### 2. 接头序列去除（Adapter Trimming）
- 自动检测并去除测序接头（adapter）序列
- 支持手动指定接头序列
- 支持双端测序（paired-end）的接头检测

### 3. 序列修剪（Trimming）
- 按质量值修剪 read 两端的低质量碱基
- 去除 poly-G 尾巴（Illumina NextSeq/NovaSeq 特有问题）
- 按固定长度截断

### 4. 双端 reads 合并（Merge）
- 将 paired-end 的 R1 和 R2 reads 按重叠区域合并成一条更长的 read
- 这在 CRISPResso2 中非常关键，因为扩增子通常比较短，R1/R2 会有重叠

## 在 CRISPResso2 中的用途

| 场景 | 用法 |
|------|------|
| 单端测序 + `--trim_sequences` | 修剪低质量碱基和接头 |
| 双端测序（默认） | 将 R1+R2 合并成单条 read，再进行后续比对分析 |
| `--auto` 自动推断扩增子 | 先用 fastp 处理 reads，再推断扩增子序列 |

## 为什么选择 fastp

- **速度快**：用 C++ 编写，支持多线程，比 Trimmomatic 快数倍
- **一体化**：QC + 修剪 + 合并 一个工具全搞定
- **报告完善**：自动生成可视化 HTML 报告

官网/下载地址：[http://opengene.org/fastp/fastp](http://opengene.org/fastp/fastp)，GitHub：[OpenGene/fastp](https://github.com/OpenGene/fastp)