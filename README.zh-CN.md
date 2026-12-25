# MLPATH

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)

[English](README.md) | 简体中文

**给它反应物，它去找反应。**

MLPATH 在机器学习势（MLP）上搜索过渡态和反应网络。输入只有反应物的结构，不需要产物、反应坐标或过渡态初猜。搜索只用能量和力，Hessian 只在找到之后用来检查结果。

> **现状：研究代码。** 在开发用的几个体系上能用；在 6 个没参与开发的分子上，登记的过渡态一个都没找到。使用前请先看[还做不到什么](#还做不到什么)。

## 它怎么工作

```
反应物
   │  摆出很多种相对朝向和构象
   ▼
用一个小的人为力，把选中的原子对推到一起（AFIR）
   │  留下成键情况发生变化的路径
   ▼
定位过渡态：只在键变化的那一段拉一条短链，再往上爬
   │  从过渡态向两侧下降，看它连着什么
   ▼
反应网络：从找到的产物继续推，重复以上步骤
   │
   ▼
检查：Hessian 判阶 → DFT 和 IRC → 短轨迹 → 速率方程
```

想知道每一步为什么这样做，看[方法说明](docs/guide/method.md)。

## 做成了什么

花费用 forward 计：对一个结构算一次能量和力，就是 1 个 forward。每个体系跑两个随机种子（A / B）。

**找已知的过渡态**，和 ASE 的 Dimer 方法在同一个模型上比：

| 反应 | 参照过渡态 | MLPATH 找到（A / B） | Dimer 找到（A / B） |
|---|---:|---:|---:|
| Cl⁻ + CH₃Cl（SN2） | 1 | 1 / 1 | 这次没比 |
| OH⁻ + 叔丁基氯（E2） | 2 | 2 / 2 | 2 / 2 |
| 环戊二烯 + 丙烯醛（Diels–Alder） | 4 | 3 / 4 | 2 / 1 |

互为镜像的算同一个。MLPATH 在 Diels–Alder 上找得更全，但并不总是更快：E2 上谁先找到要看种子，Diels–Alder 上 Dimer 命中的那几个反而更早。

**更难的例子：二甲氧基卡宾 + 环状烯醛（29 个原子）。** 只从反应物出发，两个种子都找到了：

- 通向 (2+1) 环丙烷的半椅式入口，最低的一个按 DFT 自由能比文献的船式过渡态低 5.4 kcal/mol；
- 直接生成 (4+1) 产物的入口；
- 从 (2+1) 重排到 (4+1) 的过渡态，DFT 垒 26.0 kcal/mol。

DFT 级别是 M06-2X/def2-TZVP、SMD（甲苯）、384 K。搜索没有得到文献的那个船式过渡态本身。完整数字见[结果与局限](docs/guide/results.md)。

## 还做不到什么

- **留出测试 0 命中。** RGD1 的 6 个分子，登记的过渡态一个都没定位到；其中 1 个找到了登记的产物，没找到过渡态。多数登记反应的垒高于现在这个推力设计能推过的高度。
- **不能证明搜全了。** 程序没法告诉你"没有遗漏"。现有推法触发不了的反应，重复搜多少次都看不见。
- **有一条入口还没核实。** 卡宾例子里，进攻羰基碳的过渡态在 MLP 上比 (2+1) 入口还略低，但还没做 DFT。所以我们给出的产物随时间变化只是暂定结果。
- **垒高来自模型。** 要引用的垒，请用 DFT 重算。

## 安装

需要 Python 3.10 以上；正式搜索需要 NVIDIA 显卡。

```bash
git clone https://github.com/Cedrus810/MLPATH.git
cd MLPATH
pip install -e ".[mace,test]"
pip install -e explore
```

有两样东西不在仓库里，要自己准备并改路径：

| 东西 | 在哪里改 | 什么时候需要 |
|---|---|---|
| MACE-POLAR-1-M 模型文件（[论文](https://arxiv.org/abs/2602.19411)） | `benchmarks/b04_sn2_chloride/calculator.py` 的 `MODELS` | 下面所有命令 |
| [fast_macepolar](https://github.com/Cedrus810/fast_macepolar)（JAX 求值器） | `benchmarks/afir_mc/run_mc_afir_batch.py` 的 `FAST_MACEPOLAR` | `--evaluator jax`、扩展网络、Hessian 检查 |

我们出数时用的软件版本都列在 `env/openmm_dev.yml`。

## 跑第一个搜索

SN2 是最小的例子：

```bash
python benchmarks/afir_mc/run_mc_afir_batch.py \
    --system b04 --shell 2.0 --seed 20261023 --budget 30000 --out runs/my_first_search \
    --mode sc --sc-poses 64 --wave 32 --sc-split 1 --skip-start-min 1 --confirm-dedup 1 \
    --double-xx first --double-order class --reflow 32 --monomer-lib 1
```

中断后原样再跑一次就会续上。结果在 `runs/my_first_search/`，先看 `summary.json`。换成自己的分子、看懂输出、扩展网络，见[使用说明](docs/guide/running.md)。

## 仓库里有什么

| 路径 | 内容 |
|---|---|
| `explore/` | 搜索核心：加力推、过渡态定位、网络、轨迹、速率方程 |
| `benchmarks/afir_mc/` | 运行搜索和评分的程序 |
| `src/prrs/` | 早期的"扰动—弛豫"方法 PRRS，以及共用的化学代码（[说明](docs/PRRS_GUIDE.zh-CN.md)） |
| `pars/`、`mature/` | 路径选择、轨迹诊断（[PARS](pars/README.md)、[mature](mature/README.md)） |
| `docs/guide/` | 写给读者看的方法、使用和结果说明 |
| `docs/` 其余部分 | 带日期的设计稿和实验记录，保持写下时的原样 |

## 许可证

[AGPL-3.0-only](LICENSE)。模型文件各有自己的许可证。
