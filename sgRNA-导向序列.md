## CRISPRessoCORE.py中代码第2902行的guides是什么，为什么还有guide_name，是干什么用的


这段代码是 CRISPResso2 中用于处理 **sgRNA 导向序列（guide RNA）** 的初始化逻辑。下面逐步解释：

---

### `guides` 是什么？

```2893:2899:CRISPResso2/CRISPResso2/CRISPRessoCORE.py
guides = []
if args.guide_seq:
    for current_guide_seq in args.guide_seq.split(','):
        wrong_nt = CRISPRessoShared.find_wrong_nt(current_guide_seq)
        if wrong_nt:
            raise CRISPRessoShared.NTException('The sgRNA sequence contains bad characters:%s' % ' '.join(wrong_nt))
        guides.append(current_guide_seq)
```

`guides` 是一个列表，存储用户通过 `--guide_seq` 参数传入的 **所有 sgRNA 序列**。用户可以用逗号分隔传入多条 guide，例如：

```
--guide_seq ATCGATCG,GCTAGCTA
```

解析后 `guides = ['ATCGATCG', 'GCTAGCTA']`，同时会检查是否含有非法碱基字符。

---

### `guide_names` / `guide_name` 是什么？

```2902:2909:CRISPResso2/CRISPResso2/CRISPRessoCORE.py
guide_names = [""] * len(guides)
if args.guide_name:
    guide_name_arr = args.guide_name.split(",")
    if len(guide_name_arr) > len(guides):
        raise CRISPRessoShared.BadParameterException("More guide names were given than guides. Guides: %d Guide names: %d" % (len(guides), len(guide_name_arr)))
    for idx, guide_name in enumerate(guide_name_arr):
        if guide_name != "":
            guide_names[idx] = guide_name
```

`guide_names` 是与 `guides` **一一对应**的名称列表，用于给每条 guide RNA 起一个可读的标签（默认为空字符串 `""`）。

用户通过 `--guide_name` 参数传入，例如：

```
--guide_name sgRNA_exon1,sgRNA_exon2
```

这些名称的作用是：
- 在**输出报告、图表、统计表格**中用更直观的名字来标识每条 guide，而不是直接显示裸序列
- 允许**部分命名**——名称数量可以少于 guide 数量，没有对应名称的 guide 保留空字符串

---

### 整体关系总结

| 变量 | 来源参数 | 含义 |
|---|---|---|
| `guides` | `--guide_seq` | sgRNA 核苷酸序列列表 |
| `guide_names` | `--guide_name` | 对应每条 guide 的可读名称列表 |
| `guide_qw_centers` | `--quantification_window_center` | 每条 guide 的定量窗口中心位置 |
| `guide_qw_sizes` | `--quantification_window_size` | 每条 guide 的定量窗口大小 |

这四个列表**索引对齐**，后续分析时会一起使用，例如在绘图和编辑效率统计时，用 `guide_names[i]` 来标注第 `i` 条 guide 的结果。



## sgRNA是什么，为什么要手动输入，不应该是放到文件里面吗


### sgRNA 是什么？

**sgRNA（single guide RNA，单链向导 RNA）** 是 CRISPR-Cas9 基因编辑系统中的核心组件之一。它的作用是：

1. **引导 Cas9 蛋白**找到基因组上的特定位置
2. Cas9 在该位置切割双链 DNA，产生断裂
3. 细胞修复断裂时会引入插入/缺失（Indel）等编辑

sgRNA 本质上就是一段 **20bp 左右的核苷酸序列**，由实验人员根据想要编辑的基因组位置来设计，是实验设计的一部分，不是测序数据的一部分。

---

### 为什么要手动输入，而不是从文件读取？

这是实验设计决定的，有几个原因：

**1. sgRNA 是实验人员事先设计好的，数量通常很少**

一次 CRISPResso2 分析一般只用 1~3 条 sgRNA，用命令行参数 `--guide_seq ATCGATCG` 直接传入非常方便，不需要单独建文件。

**2. 测序数据（fastq/bam）才是"文件"，sgRNA 是分析参数**

CRISPResso2 的逻辑是：
- **输入文件** = 测序 reads（`.fastq` / `.bam`）→ 这是数据
- **分析参数** = sgRNA 序列、扩增子序列等 → 这是实验设计信息

sgRNA 属于参数，跟 `--quantification_window_size` 这类参数一样，通过命令行传入。

**3. 批量分析时确实支持文件输入**

当你需要同时分析多个样本、多条 sgRNA 时，CRISPResso2 提供了 **CRISPRessoPooled** 和 **CRISPRessoWGS** 等批处理工具，它们支持通过 **CSV/TSV 文件**传入多条 sgRNA 及扩增子信息，例如：

```
Amplicon_Sequence, sgRNA, ...
ATCG...., GCTAGCTA, ...
GCTA...., ATCGATCG, ...
```

---

### 总结

| 场景 | 输入方式 |
|---|---|
| 单样本、1~3条 sgRNA | 命令行参数 `--guide_seq` |
| 多样本、多条 sgRNA | CRISPRessoPooled 的 CSV 文件 |

所以并不是"不能用文件"，而是**单次分析用参数更简便**，批量分析就用文件。CRISPRessoCORE.py 处理的是单次分析的核心逻辑，所以你看到的是命令行参数解析方式。

## sgrna既然设计好了，那为什么还要分析了，是分析什么，要得到什么结果

这是一个很好的问题！sgRNA 设计好只是实验的**第一步**，后面还有大量需要验证和量化的工作。

---

### 实验流程全景

```
① 设计 sgRNA（20bp 序列）
        ↓
② 把 sgRNA + Cas9 导入细胞，对基因组进行切割
        ↓
③ 细胞修复切割位点（这里会产生各种编辑结果）
        ↓
④ 提取 DNA，PCR 扩增切割区域
        ↓
⑤ 高通量测序（得到 fastq 文件）
        ↓
⑥ 【CRISPResso2 分析】← 你现在看的代码就在这一步
        ↓
⑦ 得到编辑效率、编辑类型分布等结果
```

---

### CRISPResso2 具体分析什么？

细胞在修复 DNA 双链断裂时，修复过程是**不精确的**，会产生各种不同的结果：

| 修复结果 | 说明 |
|---|---|
| **Indel（插入/缺失）** | 最常见，修复时随机插入或删除几个碱基 |
| **完全未编辑** | 有些细胞没被编辑到，read 和参考序列一模一样 |
| **HDR（精确替换）** | 如果提供了模板，可以精确修复成目标序列 |
| **点突变** | 碱基编辑（Base Editing）模式下产生 |

CRISPResso2 把测序得到的**几万到几百万条 reads**，逐条和参考扩增子序列比对，然后统计：

- **编辑效率**：有多少 % 的细胞被成功编辑了
- **Indel 的位置分布**：插入/缺失集中在哪里（通常在切割位点附近）
- **Indel 的大小分布**：插了几个碱基、缺了几个碱基
- **移码突变比例**：Indel 是否破坏了阅读框（用于基因敲除实验）
- **各种编辑模式的频率**：把每一种不同的编辑结果都列出来

---

### 为什么需要这个分析？

sgRNA 设计好、实验做完，并不代表编辑一定成功，也不知道效率高不高：

- **验证实验是否成功**：Cas9 有没有在正确位置切割
- **量化编辑效率**：10% 的细胞被编辑了，还是 80%？
- **筛选克隆**：在细胞系实验中，找到纯合/杂合编辑的单克隆
- **评估脱靶效应**：在 off-target 位点有没有不期望的编辑
- **发表论文需要数据**：编辑效率必须有定量结果

---

### 简单比喻

> sgRNA 是一张**施工图纸**，知道要在哪里挖洞。
> 但实际施工（细胞修复）是随机的、不可控的。
> CRISPResso2 就是**质检员**，拿着测序数据去统计：挖了多少个洞、每个洞多大、有多少地方没挖到。

所以 sgRNA 是**输入参数**（告诉软件去哪里找切割位点），测序 reads 才是**待分析的数据**，结果就是**编辑效率和编辑类型的定量统计**。 