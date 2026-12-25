# 使用：从安装到看懂结果

[首页](../../README.zh-CN.md) · [方法](method.md) · **使用** · [结果与局限](results.md)

## 准备

1. 按[首页](../../README.zh-CN.md#安装)装好 Python 包。
2. 下载 MACE-POLAR-1-M 模型，把路径填进 `benchmarks/b04_sn2_chloride/calculator.py` 的 `MODELS["polar1"]`。
3. 可选：下载 [fast_macepolar](https://github.com/Cedrus810/fast_macepolar)，把路径填进 `benchmarks/afir_mc/run_mc_afir_batch.py` 的 `FAST_MACEPOLAR`。用 `--evaluator jax`、扩展网络或做 Hessian 检查时需要它。

所有命令都在仓库根目录运行。

## 跑一个搜索

```bash
python benchmarks/afir_mc/run_mc_afir_batch.py \
    --system b04 --shell 2.0 --seed 20261023 --budget 30000 --out runs/my_first_search \
    --mode sc --sc-poses 64 --wave 32 --sc-split 1 --skip-start-min 1 --confirm-dedup 1 \
    --double-xx first --double-order class --reflow 32 --monomer-lib 1
```

第一行按体系改，后面两行是固定的规则。我们的结果都用这一组，建议不要动。

| 参数 | 意思 |
|---|---|
| `--system` | 体系名，见下一节 |
| `--shell` | 两个分子起始时的间距系数。我们用过 2.0（b04）、2.1（n1）、2.5（b09） |
| `--seed` | 随机种子。至少跑两个，看结果是否一致 |
| `--budget` | 最多花多少 forward |
| `--out` | 输出目录 |
| `--evaluator` | `torch`（默认）、`jax` 或 `jax_fast`。后两个需要 fast_macepolar |

**要跑多久。** 我们实际花的预算和时间：

| 体系 | 原子数 | forward | 时间 |
|---|---:|---:|---|
| b04：Cl⁻ + CH₃Cl | 6 | 约 3.5 万 | 约 6 分钟 |
| b05：OH⁻ + 叔丁基氯 | 16 | 约 15 万 | 约 24 分钟 |
| b09：卡宾 + 烯醛 | 29 | 170 万 | 约 11 小时 |

都是用 `--evaluator jax` 在一张显卡上跑的，时间会随显卡变化。

**中断了怎么办。** 原样再运行一次，已完成的部分会跳过。请在原来那台机器上续跑。

**显存不够怎么办。** 用 JAX 求值器时，设环境变量 `AFIR_MAX_ATOMS_PER_CALL`。11 GB 显存用 512，24 GB 用 2048。

## 看结果

| 文件 | 内容 |
|---|---|
| `summary.json` | 总花费、用时、找到的反应事件个数 |
| `manifest.json` | 这次运行的全部参数 |
| `wave_*.json` | 推一对原子的结果，每个文件 32 条路径 |
| `rwave_*.json` | 换成新构象之后再推的结果 |
| `dwave_*.json` | 同时推两对原子的结果 |
| `*.ledger.jsonl` | 每一步花了多少 forward |

在 `wave_*.json` 里，每条路径是 `paths` 里的一项：

- `bond_change` 为 `true`，说明成键情况变了。
- `ts` 是在这条路径上定位的过渡态候选。`status` 为 `converged_candidate` 表示受力已收敛，`positions` 是坐标，`energy_eV` 是能量。
- `ts` 里的 `link` 说明两侧连着什么。`connected` 表示连着两个不同的状态。

把所有收敛的候选列出来：

```bash
python - runs/my_first_search <<'EOF'
import json, sys
from pathlib import Path
for f in sorted(Path(sys.argv[1]).glob("*wave_*.json")):
    for p in json.loads(f.read_text())["paths"]:
        for t in p.get("ts") or []:
            if t["status"] == "converged_candidate":
                print(f.name, p["label"], round(t["energy_eV"], 3), t["link"]["status"])
EOF
```

**候选还不是结论。** 程序不会在搜索时算 Hessian，所以候选可能不是真正的过渡态。请先判阶，再用 DFT 复核。

## 换成自己的分子

1. 准备一个 `extxyz` 文件，把所有反应物分子放在一起，彼此分开。
2. 在 `benchmarks/explore_d2/systems.py` 的 `SYSTEMS` 里加一项，照着 `b09` 写：结构文件路径、总电荷、自旋多重度、每个分子的电荷和多重度。`hf` 和 `hs_bracket` 填 `None`。
3. 用新名字运行上面的命令。先给几万 forward 的小预算，看流程能不能走通。

只有一个分子也可以，程序会跳过摆朝向的步骤。

## 扩展成网络

需要一个已经跑完的搜索，以及 fast_macepolar：

```bash
python benchmarks/afir_mc/run_afir_network.py \
    --system b09 --import-gen0 runs/my_b09_search --out runs/my_b09_network \
    --budget 3000000 --nav access --grrm-stop 0
```

- `--import-gen0` 是上一步的输出目录。
- `--nav access` 让程序优先展开从反应物最容易到达的产物。它还是试验性选项，默认是 `rotation`。
- 结果是两张表：`min_table.json`（所有极小点）和 `ts_table.json`（所有过渡态以及它们连着谁）。
- 上面的预算在 b09 上要跑约 11 小时。

## 常见问题

**跑完了，什么都没找到。** 先看是不是所有路径的 `bond_change` 都是 `false`。如果是，常见原因是反应的垒高于推力能推过的高度，或者反应需要先拉开一根键，而第一轮只推不拉。

**找到了产物，没有过渡态。** 程序会放弃能量比起点高出 3 eV 以上的候选。另外，势能面很平的地方也容易定位失败。

**两个种子的结果不一样。** 这很常见。两个种子都找到的反应更可信，只有一个种子找到的不要直接丢掉：我们最重要的一个过渡态，在其中一个种子里只出现过一次。
