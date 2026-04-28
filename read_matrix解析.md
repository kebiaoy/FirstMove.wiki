现在我对整个实现有了清晰的了解。下面是详细分析：

---

## `read_matrix` 函数分析

### 一、函数用途

`read_matrix` 的作用是**读取 NCBI 格式的核苷酸替换评分矩阵文件**，将其解析为一个二维 NumPy 数组，供后续序列比对打分使用。

在第 2764 行，它读取的是内置的 `EDNAFULL` 文件——这是一个专为 DNA（含简并碱基）设计的标准替换评分矩阵，由 Todd Lowe 于 1992 年创建。

---

### 二、EDNAFULL 文件格式

```33:61:CRISPResso2/CRISPResso2Align.pyx
def read_matrix(path):
    """
    Read a matrix in the NCBI format
    The score for a 'C' changing to an 'A' is stored in the matrix as:
        mat[ord('C'), ord('A')] = score
    """
```

文件内容示例（前几行）：

```1:13:CRISPResso2/EDNAFULL
#
# This matrix was created by Todd Lowe   12/10/92
#
# Uses ambiguous nucleotide codes, probabilities rounded to
#  nearest integer
#
# Lowest score = -4, Highest score = 5
#
    A   T   G   C   S   W   R   Y   K   M   B   V   H   D   N   U
A   5  -4  -4  -4  -4   1   1  -4  -4   1  -4  -1  -1  -1  -2  -4
T  -4   5  -4  -4  -4   1  -4   1   1  -4  -1  -4  -1  -1  -2   5
G  -4  -4   5  -4   1  -4   1  -4   1  -4  -1  -1  -4  -1  -2  -4
C  -4  -4  -4   5   1  -4  -4   1  -4   1  -1  -1  -1  -4  -2  -4
```

- `#` 开头的行是注释
- 首个非注释行是列标题（碱基字符）
- 之后每行：行首是行标题字符，后面是对应的评分数值

---

### 三、算法步骤详解

```33:61:CRISPResso2/CRISPResso2Align.pyx
def read_matrix(path):
    """
    Read a matrix in the NCBI format
    The score for a 'C' changing to an 'A' is stored in the matrix as:
        mat[ord('C'), ord('A')] = score
    """
    cdef np.ndarray[DTYPE_LONG, ndim=2] a
    cdef size_t ai = 0, i
    cdef int v, mat_size

    with open(path) as fh:
        headers = None
        while headers is None:
            line = fh.readline().strip()
            if line[0] == '#': continue
            headers = [ord(x) for x in line.split(' ') if x]
        mat_size = max(headers) + 1

        a = np.zeros((mat_size, mat_size), dtype=np.int64)

        line = fh.readline()
        while line:
            line_vals = [int(x) for x in line[:-1].split(' ')[1:] if x]
            for ohidx, val in zip(headers, line_vals):
                a[headers[ai], ohidx] = val
            ai += 1
            line = fh.readline()

    return a
```

**步骤 1：跳过注释，读取列标题**

```python
headers = [ord(x) for x in line.split(' ') if x]
```
将 `A T G C S W R Y K M B V H D N U` 转换为对应的 ASCII 码列表，例如：`A → 65, T → 84, G → 71, C → 67, N → 78, ...`

**步骤 2：确定矩阵尺寸**

```python
mat_size = max(headers) + 1
```
取所有碱基 ASCII 码的最大值 + 1 作为矩阵边长。例如 `U` 的 ASCII 是 85，所以矩阵大小为 `86×86`。

**步骤 3：以 ASCII 码为下标直接存储评分**

```python
a[headers[ai], ohidx] = val
```
核心设计：**用碱基的 ASCII 码作为数组下标**，避免了额外的字符-索引映射表。

比对时可直接用 `matrix[ord('A'), ord('T')]` 取分，极其高效（对应 Cython 热循环中的 `matrix[ci, cj]`）。

---

### 四、矩阵评分含义（EDNAFULL 规则）

| 情况 | 分值 |
|------|------|
| 完全匹配（A-A, T-T, G-G, C-C） | **+5** |
| 完全不匹配（A-T, A-G 等） | **-4** |
| 与模糊碱基 N 匹配 | **-2** |
| N 与 N | **-1** |
| 半简并碱基（如 S, W, R, Y 等） | -1 ~ +1 |

---

### 五、在比对流程中的作用

`aln_matrix` 作为参数传入 `global_align`（Needleman-Wunsch 全局比对），在动态规划的每一步通过：

```python
matrix[ci, cj]   # ci, cj 直接是碱基的 C 字符（即 ASCII 码）
```

来查询当前两个碱基对齐的得分，驱动整个仿射 gap 罚分的全局序列比对算法。

**总结**：`read_matrix` 是序列比对打分系统的基础设施模块，将磁盘上的标准评分矩阵文件一次性加载为稀疏二维数组，以 ASCII 码直接寻址的技巧实现了 O(1) 的打分查询，支撑后续 CRISPR 编辑序列与参考序列的高效全局比对。