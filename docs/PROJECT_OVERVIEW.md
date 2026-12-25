# 项目总览（写给开发者）

更新：2026-12-25。想了解方法和结果，先看[读者指南](README.md)；正在跑什么、下一步做什么，看根目录 STATE.md（内部记录，不公开）。

## 目标

只给反应物，在机器学习势上找出反应通道和过渡态。搜索只用能量和力，Hessian 只在事后用来判阶。

## 主线的数据流

```text
反应物
  → 单体构象库 + 64 个朝向                run_mc_afir_batch.py
  → AFIR 推单对 / 双对，成键窗口定位过渡态    （规则 AFIR-W2a）
  → 多代网络扩展（单对推 + 三中心推拉）        run_afir_network.py
  → 事后检查：解析 Hessian 判阶、对参照评分      afir_validate.py
  → DFT 优化 + 频率 + IRC（ORCA）
  → 短轨迹射击 → 主方程                    run_network_shoot.py、analyze_b09_kinetics.py
```

## 代码在哪

| 位置 | 内容 |
|---|---|
| `explore/src/explore/afir*.py` | 加力推、批量路径、片段与原子对、窗口定位、网络 |
| `explore/src/explore/kinetics_*.py` | 射击、废轨迹再播种、MSM 与主方程 |
| `explore/src/explore/{d2,ts_ef,ts_branch,probe,certify}.py` | 旧的 D2 / HF 主线。部分函数仍被 AFIR 运行器调用，不能删 |
| `benchmarks/afir_mc/` | 主线的运行、评分和诊断脚本 |
| `benchmarks/explore_d2/systems.py` | 体系登记，两条线共用 |
| `src/prrs/` | PRRS，以及共用的化学身份、对称和 RMSD。文件内容参与实现指纹，改注释也会变 |
| `pars/`、`mature/` | 路径选择、射击诊断。独立模块，目前不在主线上 |

## 各条线的状态

| 线 | 状态 | 文档 |
|---|---|---|
| 搜索规则 AFIR-W2a | 已冻结（2026-12-22） | [W2 设计](DESIGN_DRAFT_W2_2026-12-07.md)、[W1 冻结](PLAN_FREEZE_AND_HELDOUT_2026-11-26.md) |
| 过渡态定位（成键窗口） | 默认方法 | [定位设计](TS_LOCATOR_DESIGN_2026-11-19.md) |
| 网络扩展、射击、主方程 | 已施工并实跑；导航 `--nav access` 是开关，没有冻结 | [线 2 设计](DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md) |
| b09（卡宾 + 烯醛） | 两个种子都自动得到重排过渡态；羰基进攻通道缺 DFT | [b09 距离](B09_DISTANCE_2026-11-20.md) |
| 留出体系 | 登记过渡态命中 0；参照未认证，名单待定 | [留出计划](PLAN_FREEZE_AND_HELDOUT_2026-11-26.md) §3 |
| 论文 | 数字在[总账](../paper/DATA_LEDGER_2026-12-18.md)；正文和 SI 是 11-13 旧稿，要重写 | [还缺的计算](CALC_GAPS_2026-12-22.md) |
| 下一个科学问题 | 讨论中，待用户定 | [方向讨论](RESEARCH_DIRECTION_2026-12-24.md) |
| PRRS、PARS、mature、connect、D2 / HF | 不再推进，代码保留 | 归档（本地归档，已作废） |

## 证据分几级

"找到了"有不同含义，报告时分开写：

1. 受力收敛的候选
2. 解析 Hessian 判为一阶
3. 两侧下降连着不同的状态
4. DFT 优化后仍是一阶
5. DFT 的 IRC 两端正确

模型上的搜索质量和模型对 DFT 的误差是两件事，不混在一起说。

## 定下来的规矩

- 判据和协议跑前冻结，之后不改原文。要改就另写修订，说明理由和当时看过哪些数据。
- 不为了好看的结果换种子或调参。
- 没跑完记"没跑完"，不算失败；分母是发起的次数。
- 一次只改一个因素，各自命名，方便归因。

## 文档怎么放

- 数字和经过写进 DONE_LOG（内部记录，不公开），论文用的数进总账。
- `STATE.md` 只写现在在哪、下一步和指针。
- 设计稿做完或被取代后，搬到 archive/（本地归档，已作废），文件名不变。
