# 非键合与邻居表自动调优

`pygamd.autotune` 在当前 GPU 上运行短程动力学，按同步墙钟 TPS 选择配置。调优为显式操作。每个候选从相同的输入和随机种子在独立子进程中启动，生产模拟从用户指定的初态开始。

## 启动

把模拟脚本的建模部分放入一个 Python 文件，例如 `model.py`，提供 `build(output_dir)` 函数。函数读同一批输入、添加原来的力场、积分器、排序及输出器，返回已配置的 `app`。让调优器调用 `app.run`。输入路径相对 `Path(__file__).parent` 解析，日志和轨迹写入传入的 `output_dir`。每次调用都会得到一个新的临时目录，运行结束后仅保留计时、验证结果和控制台日志。工厂文件及其输入须对子进程可见。

从可导入 PyGAMD 的解释器调用

```python
from pygamd import autotune
profile = autotune.tune("model.py", "tuning-run")
```

也可用 `python -m pygamd.autotune model.py tuning-run` 或 `python F:/AI/codes/pygamd-cupy/autotune.py model.py tuning-run`。输出目录使用新名字。默认每次预热 100 步、初筛 200 步，入围者与基线各复测 3 轮，每轮计时 1000 步；可通过 `--warmup`、`--steps`、`--confirm-steps`、`--repeats` 调整。确认窗口宜覆盖生产脚本的排序、邻居重建和常规输出周期。

在生产脚本创建力对象和邻居表之前加载配置

```python
from pathlib import Path
from pygamd import autotune
from model import build

out = Path("production").resolve()
out.mkdir(parents=True, exist_ok=True)
with autotune.use_profile("tuning-run/profile.json"):
    app = build(out)
app.run(100000)
```

配置通过进程环境变量生效，离开上下文时恢复原值。请在同一线程内依次创建应用。在另一种硬件、模型、密度或输出周期上应用配置之前，应重新计时。配置文件记录 GPU、驱动、CuPy、粒子数和初态摘要。

## 搜索范围与判定

| 参数 | 搜索方法 |
|---|---|
| `PYGAMD_PAIRLIST_MODE` | 测量普通表与簇表，保留各分支最快配置参加复测。 |
| `PYGAMD_PAIR_CHARGE_THREADS_PER_PARTICLE` | 对内置带电势测试当前配置及 1、4、8、16、32。自定义带电势保留原线程配置。 |
| `PYGAMD_NLIST_RBUFF_SCALE` | 测量当前缓冲与 0.05、0.15、0.20。每步检查位移；短程和长程力场参数取自工厂。 |
| `PYGAMD_CLUSTER_SIZE` | 在簇表分支测试 4、8、16。 |
| `PYGAMD_CLUSTER_NLIST_INITIAL_WIDTH` | 在簇表分支比较原配置、观测到的行容量、预留约 12.5% 的容量。该参数影响首次扩容、行跨度和显存。TPS 以预热后的耗时计。 |
| `PYGAMD_CLUSTER_PAIR_THRESHOLD` | 单一粒子数上比较两条路径。多个粒子数的结果用于单独拟合切换阈值，见下。 |

已有的显式线程数、缓冲或簇参数视为固定值。显式邻居表模式或粒子数阈值可以约束算法搜索。调优要求 `PYGAMD_NLIST_CHECK_PERIOD=1` 或未设置。候选按分支逐项搜索，属于有限预算的搜索，并非全组合穷举。

初态校验对各个使用邻居表的力分别比较每粒子三分力、能量和标量维里，以普通邻居表和每粒子单线程计算作参考。筛选同时检查 RMS 和逐分量误差。每次计时后检查坐标、速度、力、盒长及能量维里缓冲的有限性。失败候选记录在 `trials.json`，基线失败时停止。每轮确认交错运行基线与候选；配对加速中位数达到 `1 + min_gain`（默认 1.03）且多数轮领先时才采用。所有确认都未达标时输出基线配置。

## 多粒子数阈值

```python
settings = autotune.fit_cluster_threshold(["small/profile.json", "large/profile.json"])
# 返回可在构建邻居表前设置的两个环境变量
import os
os.environ.update(settings)
```

拟合使用相同 GPU 型号和软件运行时上、至少两个不同粒子数的调优结果。每个规模必须具备在其余参数相同条件下实测的两种邻居表初筛 TPS。按每个体系等权，使其相对于该体系较快路径的耗时比均值最小，遵循代码中的 `N > threshold` 规则。若所有样本偏好同一后端，只能判定已测范围内的偏好。拟合某种模型随规模的切换点时，输入该模型在相近密度下的多个规模。

## 实空间 Ewald 簇对求力

内置 `lj_coulomb_erfc` 在选用 `cluster_pair` 且每粒子 32 个线程时，默认将空间相近的两个源粒子的邻居存入共享目标列表，以两位掩码保存各自的缓冲截断和拓扑排除信息。其它线程数沿用逐粒子列表。对照时可在建模前设置 `PYGAMD_CLUSTER_FORCE=rows`；`tiles` 为默认值。两种表示使用各自的邻居表，同一步内可与其它力共享模拟状态。

簇内核在 0 ≤ κr < 8 使用三次 Hermite 插值计算 erfc，并从同一插值式取力所需的导数。κr ≥ 8 采用原解析函数。在本实现中 `PYGAMD_CLUSTER_SIZE` 调节簇表构建的并行度，源粒子共享掩码的宽度固定为 2。
