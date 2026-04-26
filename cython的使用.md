# hello world的搭建

下面是一个简单的 Cython Hello World 示例，分三步完成：

## 1. 创建 `.pyx` 文件

新建 `hello.pyx`：

```python
# hello.pyx
def say_hello(name: str):
    print(f"Hello, {name}!")
```

## 2. 创建 `setup.py` 编译脚本

```python
# setup.py
from setuptools import setup
from Cython.Build import cythonize

setup(
    ext_modules=cythonize("hello.pyx")
)
```

## 3. 编译并运行

```bash
# 安装 Cython（如未安装）
pip install cython

# 编译生成 .so / .pyd 文件
python setup.py build_ext --inplace

# 在 Python 中调用
python -c "import hello; hello.say_hello('World')"
```

输出：

```
Hello, World!
```

---

## 利用 Cython 类型注解提升性能（进阶版）

```python
# hello.pyx
def say_hello(str name):
    print(f"Hello, {name}!")

# 纯 C 函数，速度更快
cdef int add(int a, int b):
    return a + b

def py_add(int a, int b):
    return add(a, b)
```

**关键文件说明：**

| 文件 | 作用 |
|------|------|
| `hello.pyx` | Cython 源码（类 Python 语法） |
| `hello.c` | 编译时自动生成的 C 代码 |
| `hello.so` / `hello.pyd` | 最终编译产物，可直接 `import` |

编译后会在当前目录生成 `hello.cpython-3x-*.so`（Linux/macOS）或 `hello.pyd`（Windows），直接 `import hello` 即可使用。

# 在pycharm中安装cython不成功

这是 Python 开发的最佳实践。你应该为你的项目创建一个独立的虚拟环境，而不是使用系统的 Python。
点击 OK​ 关闭当前弹窗。
在 PyCharm 右下角（或设置 -> 项目 -> Python 解释器），找到当前使用的解释器。
点击它，选择 Add Interpreter（添加解释器）​ -> Virtualenv Environment（虚拟环境）。
创建一个新的虚拟环境（例如命名为 my_crispr_project）。
在新的虚拟环境下，再次打开包管理器安装 cython，就不会报错了。



# 为什么我pycharm直接运行setup.py会报错


这个错误是因为 **直接运行 `setup.py` 不带任何参数**，setuptools 不知道要执行什么操作。

PyCharm 把 `setup.py` 当普通 Python 脚本运行了，相当于执行：

```bash
python setup.py   # 没有带 build_ext --inplace 参数
```

所以报 `error: no commands supplied`。

---

## 解决方法

**不要用 PyCharm 的"运行"按钮来执行 setup.py**，应该在终端里带参数运行。

### 方法一：用 PyCharm 内置终端（推荐）

在 PyCharm 底部打开 **Terminal** 标签页，输入：

```bash
cd cython_hello
python setup.py build_ext --inplace
```

因为 PyCharm Terminal 会自动激活虚拟环境，所以直接用 `python` 即可。

### 方法二：配置 PyCharm 运行参数

1. 点击右上角 **Edit Configurations...**
2. 找到 `setup.py` 的运行配置
3. 在 **Parameters** 栏填入：`build_ext --inplace`
4. 点击运行

---

简单说，`setup.py` 是一个**需要传参数才能工作的脚本**，不是普通的可直接运行的程序。推荐用终端方式，更直观。