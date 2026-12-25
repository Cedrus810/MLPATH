# 详细设计：线路 2 —— 多代非 Hessian AFIR 网络扩展 + 废轨迹再利用与混合动力学网络

日期：2026-12-15。状态：**详细设计稿，待用户审定后施工**。  
适用路线：**重 B（打穿 b09 全反应网络 + 动力学选择性闭合）**。  
前置底座：AFIR-W2a（= W1 + `--monomer-lib 1` + `--locator window`，纯 E/F）与 `fast_macepolar` JAX 批量后端。

## 必读依据

- PLAN_AFIR_NETWORK_2026-11-18.md（本地归档，已作废）：多代 MIN 表、$\mu_i$ 导航与 GRRM17 停止判据原设计。
- DESIGN_DRAFT_TPS_MSM_2026-11-26.md（本地归档，已作废）：AFIR 播种短轨迹、回返/超时再利用与 MSM/TPT 验证门槛。
- [TS_LOCATOR_DESIGN_2026-11-19.md](TS_LOCATOR_DESIGN_2026-11-19.md) §2.6、`explore/src/explore/afir_window.py`：成键窗口定位器。
- 2026-12-12 至 12-15 实测证据：
  - `b09_p21_diag`（[diag_r2.log](../benchmarks/afir_mc/results/2026-12-12/b09_p21_diag/diag_r2.log)、[pushpull_g3_check.log](../benchmarks/afir_mc/results/2026-12-12/b09_p21_diag/pushpull_g3_check.log)）：纯推 `O···C:` 到 3γ 为 0/20，纯拉 `C:–Ca` 全解离回反应物，**一推一拉 2.5γ / 3.0γ 分别 5/20、17/20（85%）穿通 `(2+1)→(4+1)`**，定出半椅重排纯一阶 TS `r208#6`（−93.0 cm⁻¹，相对 `(2+1)` 势垒 22.7 kcal/mol，比船式 `TS-2OMe-2` 低 11.8 kcal/mol）。
  - `b09_shoot_200` + `b09_shoot_dt025`（[shoot.log](../benchmarks/afir_mc/results/2026-12-12/b09_shoot_200/shoot.log)）：200 对确认批 + `0.25 fs` 校验证实船式 `TS-2OMe` 强分岔（55.9:44.1 vs 55.2:44.8），三个半椅 TS 100% 走 `(2+1)`，`r41_sA_r55` 100% 直接走 `(4+1)`。
  - `b09_qm_optts`（183 ORCA，`M06-2X/def2-TZVP-SMD(toluene)` OptTS + Freq @ 384 K）：6/6 全收敛纯一阶，半椅 `hcA_r38` 比文献船式 `TS-2OMe` $\Delta\Delta G^\ddagger_{384\text{K}}$ 低 **5.39 kcal/mol**，直接 `(4+1)` `r55` 成立（+0.39 kcal/mol）。

---

## 0. 总体架构（一条贯通的数据流）

全程搜索、网络扩展与短轨迹动力学**严格保持纯 E/F（免 Hessian）**；解析 Hessian 仅用于事后判阶与认证，不进入搜索或采样决策。

```
反应物输入（无产品先验、无手工反应坐标）
   │
   ▼  [支柱 A：第 2 关 — 多代非 Hessian AFIR 网络扩展]
   │  Gen 0 : 冻结版 AFIR-W2a（双分子单对 + 单体构象库回流 + II/IX 双对 + 窗口定位）
   │  Gen ≥1: MIN 表 + 物种优先/μ_i 导航 + 单分子分层展开（U1 单对推 1γ → U2 三中心推拉 a···b—c 2.5–3γ）
   │
   ├──► min_table.json    （去重极小表：键图物种 + 构象 + 能量 + 来源）
   ├──► ts_table.json     （去重鞍点表：几何 + 两侧连通 + 窗口链 16 帧 window_frames）
   │
   ▼  [支柱 B：第 3 关 — AFIR 播种 + 废轨迹再利用 + 混合动力学网络]
   │  3.1 多盆 JAX 批量射击引擎（带 10 fs 滞回首入 + 完整轨迹特征与快照保存）
   │  3.2 等预算对照实验：仅 TS 播种  vs  AFIR 窗口 + 非反应/回返/超时轨迹自适应再播种
   │  3.3 两层闭合动力学：
   │      • 快过程（fs–ps 过渡区/分岔/Cb 平台）：无偏短轨迹建 MSM + ITS/CK 验证 + TPT
   │      • 慢过程（ms–h 跨垒重排）：动力学修正速率矩阵 k = k^TST · κ · P_dyn → 主方程/RCMC
   │
   ▼
宏观时间演化产率 P(t) & 微观分岔/机制图谱（定量对接实验与 DFT 基准）
```

---

## 1. 支柱 A（第 2 关）：多代非 Hessian AFIR 网络扩展

### 1.1 核心痛点与通用解法：三中心推拉原语（3-Center Push-Pull）

12-12 实测已经证伪了“靠标准单推（`ρ=+1, 1γ`）展开深势阱产物”：`(2+1)` 比反应物低 29 kcal/mol，单推到 3γ 仍是 0/20，纯拉则直接解离。但若对单分子产物枚举四原子双对组合，组合数是 $O(N^4)$（b09 达 5.2 万条），预算爆炸。

**通用拓扑规则（零化学特例）**：任何协同键交换/开环闭环/迁移重排（`(2+1)→(4+1)`、SN2、1,2-迁移、扩环/缩环、酰基转移、质子转移）在键图上都对应一个**三中心推拉基元 `a···b—c`**：
- **推对（形成键）**：`(i, j)` 为非成键接触，满足 $r_{ij}/(R_i + R_j) \le r_{\max}$（沿用现行 `PAIR_RATIO_MAX = 3.0`）；
- **拉对（断开键）**：`(b, c)` 为附着在 `i` 或 `j` 上的已有共价键（$b \in \{i, j\}, c \notin \{i, j\}$）；
- **对称去重**：在当前 MIN 的键图自同构群（`prrs.chemistry.automorphisms`）下，每个 `(push, pull)` 轨道只保留 1 个代表；
- **复杂度**：从四原子 $O(N^4)$ 骤降至 **$O(N^2 \cdot \bar{d})$**（$\bar{d} \le 4$ 为平均配位数）。

**实测规模（2026-12-15 在 `b09 (2+1)` 29 原子极小上实测）**：
- `ratio_max = 3.0`：全原子仅 **398 条**（纯重原子三中心 **181 条** + 含 H 三中心 **217 条**），精确包含目标重排 `((1,2), (2,13))`（即 `O_ald···C:—Ca`）；
- 对比四原子双对的 52,000 条缩小 **130 倍**；单卡 JAX 跑完整个单分子 MIN 的全部 398 条仅需约 **10–12 万 forward（~3 分钟）**。

**推力与扰动细节（复现 `b09_p21_diag` 的成功路径）**：
- 扰动起点：将 `explore/afir_fragments.py` 的 `perturbed_structure_pairs` 扩展支持逐对带符号 `[(push, +1), (pull, -1)]`（推对缩 20%、拉对拉 20%，同一次 L-BFGS-B 距离矩阵拟合）；
- 推力坐标：`PairSumDistance([push, pull], weights=[+1/√2, -1/√2])`；
- 派发排序：**纯重原子三中心（类 H）优先 → 含 H 三中心（类 X）在后**，类内按种子打乱（与 W1 双对层 `II→IX→XX` 同一原则：不删任何 H 转移路径，只让骨架重排先付费）。

### 1.2 MIN 表、TS 表与判重合同

新增纯 Python 核心模块 `explore/src/explore/afir_network.py`（零模型依赖，可 CPU 单元测试）：

1. **`MinNode`（写 `min_table.json`）**
   - 字段：`min_id`（`M0000` 起）、`identity`（规范键图哈希，同 `run_mc_afir.identity`）、`edges`、`n_components`（连通分量数：1 = 单分子，≥2 = 复合物）、`energy_eV`、`positions`、`source`（`"gen0_reactant"` / `"gen0_end:..."` / `"ts_side:..."` / `"exp_M0003:..."`）、`expanded_layers`（如 `["U1", "U2"]`）、`forwards_spent`。
   - **判重（沿用 `PLAN_AFIR_NETWORK` §3.1）**：`edges` 规范同构（`identity` 相同）且对称 RMSD（自同构群并集 + 镜像）$\le \text{basin\_rmsd\_A}$ (0.15 Å) 且 $|\Delta E| \le \text{basin\_energy\_eV}$ (0.05 eV) → 合并到已有 `MinNode`，记录额外 `alias_sources`。
   - **入表门槛**：来自路径终点或 TS 两侧下降的收敛极小（`fmax <= quench_fmax_eV_A`）；新物种首次入表前做一次 `confirm_minima`（纯 E/F 扰动确认，防假极小入表）。

2. **`TsNode`（写 `ts_table.json`）**
   - 字段：`ts_id`（`T0000` 起）、`positions`、`energy_eV`、`min_sides`（`[min_id_a, min_id_b]` 或 `None`）、`link_status`（`connected` / `same_basin` / `side_unconverged`）、`source_exp`、`source_layer`、`source_label`、**`window_frames`**（16 帧窗口 String 链坐标，专门留给支柱 B 阶段 3.2 做窗口播种！）。
   - **判重**：对称 RMSD $\le 0.15\text{ Å}$ 且 $|\Delta E| \le 0.05\text{ eV}$ → 合并，计数 `hits += 1`。

### 1.3 导航策略：物种首代表优先 + GRRM17 $\mu_i$

直接套用 GRRM17 的 $\mu_i = \xi_i \frac{\exp(-\Delta E_i / RT_R)}{\sum_j \exp(-\Delta E_j / RT_R)}$（$T_R = 2981.5\text{ K}, RT_R = 0.257\text{ eV}$）在 `b09` 上有一个可预见的偏差：`(2+1)` 极小比反应物低 ~1.25 eV，其 10+ 个构象会在 Boltzmann 权重里以 $e^{1.25/0.257} \approx 130$ 倍碾压其他物种，导致预算全花在重复展开 `(2+1)` 构象上。

**两级通用导航规则（不点名体系）**：
1. **第一优先级（物种广度）**：若 `min_table` 中存在某个 `identity`（键图物种）**所有成员都尚未展开**（且该物种最低能满足 `E_min <= E_ref_reactant + species_energy_cap_eV`，默认 `+2.0 eV` 防垃圾副反应物种吸干预算），先在所有“未展开过的物种”里按各物种最低能极小的 $\mu_i$ 选 1 个展开；
2. **第二优先级（构象深度）**：当所有符合能量窗口的键图物种都至少展开过 1 个代表后，按标准 GRRM17 $\mu_i$ 在全部未展开 MIN 中选择下一个展开。

### 1.4 每一代展开的具体执行流程

- **Gen 0（双分子入口，支持直接导入已有 W2-a 运行目录！）**
  - 若提供 `--import-gen0 DIR`（例如已跑完的 `w2a_b09_sA`），直接零花费解析其 `wave_*.json` / `rwave_*.json` / `dwave_*.json`，将全部收敛终点极小与收敛 TS（及两端）灌入 `min_table.json` / `ts_table.json`；
  - 若从零跑，直接调用冻结版 `AFIR-W2a` 跑完 Gen 0 后导入。
- **Gen ≥ 1（单分子 MIN 展开，写独立子目录 `exp_<min_id>/`）**
  对选中的未展开单分子 `MinNode`，按波次（`--wave 32`）顺序执行两层：
  1. **层 U1（单对推，`γ = 106.9 kJ/mol`）**：`candidate_pairs`，与 W2-a 单分子模式完全一致；发现低垒单分子重排与新构象（键图不变的新构象同样入 `min_table`）；
  2. **层 U2（三中心推拉，`γ = 2.5 × 106.9 = 267.25 kJ/mol` 或可配 `--rearr-gamma-mult 3.0`，推荐默认 `3.0`）**：`three_center_pushpull`，先重原子（181 条）后含 H（217 条）；窗口定位器天花板保持 `start + 3.0 eV`（不放宽，自然过滤高能裂解）。
  - *注：如果某展开产物裂解成 2 个独立片段（`n_components >= 2`），记录入 `min_table` 并标记为复合物节点；默认不再对其重跑 64 朝向双分子搜索（避免把逆反应产物反复重跑），除非用户显式开启 `--expand-complex`。*

### 1.5 平脊鞍点两侧下降修补（`afir_window.py` 通用增强）

12-13 核查发现：半椅重排 TS `r208#6`（−93 cm⁻¹）处势能面极平，`afir_window.locate_windows` 沿近似 String 切向 `±0.05 Å` 下降时，两端都停在 `Cb` 平台而被误标 `same_basin`。
- **纯 E/F 通用补救**（仅在 `same_basin` 时触发，**零改动已连通候选**）：
  当 `±0.05 Å` 下降两端键图相同且与原路径起止不同，追加一次 `±0.20 Å` 沿同一归一化切向 $\tau$ 的两侧 E/F 极小化；若仍 `same_basin` 则保持原判，若分开则更新为 `connected` 并记录 `side_step_used = 0.20`。

### 1.6 停止与续跑合同

- 停止条件（任一触发即停）：① 累计总 forward 达 `--budget`；② 连续 `p_L = 10 N_T` 条路径未更新最低 `n_L = 3 N_T` 个 MIN（GRRM17 判据，可通过 `--max-expansions K` 设硬上限便于开发测试）；③ 无符合条件的未展开 MIN。
- 续跑：`exp_<min_id>/` 内沿用现行按波次落盘（`u1wave_*.json` / `u2wave_*.json`），每次展开完原子重写 `min_table.json` / `ts_table.json` 并追加 `navigation.jsonl`。中断后同命令重跑跳过已完成波次与已完成展开。

---

## 2. 支柱 B（第 3 关）：AFIR 播种 + 废轨迹再利用 + 混合动力学网络

严格承接 DESIGN_DRAFT_TPS_MSM_2026-11-26.md（本地归档，已作废） 的物理口径，把原来的手写原型 [b09_shoot.py](file://<home>/MLPATH/benchmarks/afir_mc/b09_shoot.py) 升级为**数据驱动的通用动力学与再播种引擎**。

### 2.1 阶段 3.1：通用多盆 JAX 批量射击引擎

新增模块 `explore/src/explore/kinetics_shoot.py` + 驱动 `benchmarks/afir_mc/run_network_shoot.py`：

1. **自动盆核定义（读 `min_table.json`，零硬编码）**
   - 将 `min_table.json` 按唯一键图物种聚合为盆集合 $\{B_0, B_1, \dots, B_{K-1}\}$；
   - 对单连通物种（如 `(2+1)`、`(4+1)`）：盆核判定 = 当前帧键图等于该物种键图；
   - 对多连通反应物复合物物种（如 `R`）：键图等于反应物键图 **且** 跨片段最小成键距离（或所有跨片段原子对中在任一 TS 上成键的距离）$\ge d_R$（默认由对应 TS 下降端自动确定，另支持 `--dR-sensitivity` 事后重判）；
   - 不属于任何已定义盆核的键图自动归为 `transition`（如只连 `Cb` 的开链区）或 `other:<edge_diff>`（自动留存完整末帧以便发现新通道）。

2. **积分与记录合同**
   - 积分器：批量 NVE Velocity-Verlet，JAX 后端（`AFIR_MAX_ATOMS_PER_CALL` 自动分块），`dt = 0.5 fs`，总时长 `t_max = 500 fs`（1000 步）；
   - 动量初始化：Maxwell-Boltzmann（`T = 384 K`），去质心平动 + 刚体转动角动量；支持 `paired`（`±v` 对称双向射击，用于 TS 分支/连通认证）与 `single`（单向独立热动量，用于阶段 3.2 非 TS 微态再播种）；
   - **在线滞回首入 + 全程保留**：连续保持 `10 fs` 确认首次进入某盆，确认后**不提前终止**，继续积分至 `500 fs`；每 `5 fs`（10 步）保存：
     * 活跃接触距离矩阵（自动取网络中全部发生过变化的键对 + 2 步邻域接触）；
     * 瞬时盆标签、总能/势能/动能（用于能量漂移守恒审计）；
     * 稀疏 3D 帧抽样（每 `25 fs` + 首入前 20 fs 窗口 + 末帧），写入压缩 `.npz` 供阶段 3.2 直接抽取再播种起点；
   - **续跑与统计**：按 `(start_id, shot_id)` 写 `shots.jsonl`；输出五类守恒计数、条件产物比 95% Wilson CI、零计数单侧 95% 精确上界，以及 `5 / 10 / 20 fs` 滞回灵敏度重判表。

### 2.2 阶段 3.2：核心方法创新 —— AFIR 窗口与废轨迹自适应再播种（等预算对照）

这是重 B 最具方法新意的部分，直接落地用户提出的**“非反应/错误轨迹在 MSM 里不要浪费”**思想，并用严格等预算对照证明其定量收益。

#### 两个对照臂（严格冻结同一总 E/F 预算 $B_{\text{dyn}}$，独立 3 个种子重复）

| 臂 | 起点来源与调度策略 | 预算分配（例：$B_{\text{dyn}} = 1.5\text{M}$ forward / 种子） |
| --- | --- | --- |
| **对照臂 C（TS-only）** | 只从支柱 A 发现的一阶 TS（如 `hcA_r38`, `hcB_r1`, `r41_sA_r55`, `cis_r154`, `r208#6`）均匀发射 `±v` 射击轨迹 | 100% 预算一次性分配给 TS 集合 |
| **实验臂 T（Window + Recycle）** | **Wave 0（30% 预算）**：从一阶 TS **+ 各 TS 的 AFIR `window_frames`（排除已落入盆核的端点帧）** 发射短轨迹；<br>**Wave 1 → 4（70% 预算，每波 17.5%）**：把此前所有有效轨迹（**明确包含 `R\|R` 回返轨迹、`Cb` 平台滞留轨迹、超时未判轨迹**）的全部保存帧投入微态分箱，按**反计数探索策略**自适应选下一波播种点 | 30% 初始播种 + 4 轮 × 17.5% 自适应再播种 |

#### 通用特征空间与自适应选点算法（`explore/src/explore/kinetics_recycle.py`，纯 numpy/scipy，零新依赖）

1. **自动 CV 特征 $\phi(x)$（无需体系特调）**：
   - 从 `min_table.json` 与 `ts_table.json` 自动提取**网络活跃原子对集合 $\mathcal{P}_{\text{act}}$**（所有在任意相邻 MIN/TS 间发生过键图变化的原子对，加上与其共享重原子的 1-hop 重原子接触对）；
   - 对每一帧计算平滑接触向量 $b_{ij}(r) = \big[1 + (r_{ij} / r^0_{ij})^6\big]^{-1}$ 与关键重原子四元组二面角 $(\sin\theta, \cos\theta)$；
   - 标准化后做 PCA（保留 ≥95% 方差，通常 5–10 维）。
2. **微态聚类与反计数选点（FAST / Counts-based Adaptive Sampling）**：
   - 对当前轨迹库中**处于过渡区或盆边界**的帧（排除深陷产物盆核且已稳定 >50 fs 的冗余帧）做 k-means 聚类（$M = 40$ 微态，固定随机种子）；
   - 统计每个微态 $s$ 的帧计数 $c_s$ 与“路径来源多样性”（是否同时被通向不同产物的轨迹或回返/滞留轨迹访问）；
   - 选点权重：$w_s \propto c_s^{-1}$（稀疏过渡区优先；可选加权 $1 + \mathbb{I}[\text{mixed/Cb}]$，先测纯 $c_s^{-1}$ 基线，不引入额外调参）；
   - 按 $w_s$ 抽样微态，从微态内随机取真实无偏轨迹帧作为新起点，赋予新独立 384 K 热动量，发射 500 fs 无偏单向短轨迹（单向即可直接进 MSM 转移计数，不破坏无偏动力学分布）。

#### 预登记评判指标（不看结果挑指标）
1. **稀少分支/中间态发现效率**：在同预算下，首次观测到 `(4+1)` 路径、`(2+1)↔(4+1)` 经 `Cb` 转换及非输入构象访问的累计 forward；
2. **过渡区采样覆盖**：投影到公共参考特征空间（合并两臂定义固定分箱）的已覆盖微态数与最大强连通分量大小；
3. **动力学精度收敛**：两臂各自拟合的 MSM 在独立大样本直接射击测试集上的 committor 均方误差与分支比误差（随预算曲线）。

### 2.3 阶段 3.3：MSM / TPT + 混合速率网络（闭合宏观选择性）

鉴于 `openmm_dev` 是冻结生产环境（`CLAUDE.md` 禁止装新包），新增轻量纯 `numpy + scipy` 模块 `explore/src/explore/kinetics_msm.py`（约 200 行，可完整单元测试）：

#### 层 1：快动力学（fs–ps 过渡区 / 分岔 / `Cb` 平台）—— 验证型 MSM + TPT
1. **滞后计数矩阵 $C(\tau)$**：在所有无偏短轨迹的微态序列上，取候选滞后时间 $\tau \in \{10, 20, 40, 60, 100\}\text{ fs}$ 统计转移计数 $C_{ij}(\tau)$（只用连续无偏步段，不跨轨迹拼接）；
2. **最大似然可逆转移矩阵 $T(\tau)$**：用 Prinz et al. (2011) 迭代定点法在最大强连通子图上求满足细致平衡 $\pi_i T_{ij} = \pi_j T_{ji}$ 的 MLE 转移矩阵（同时输出非可逆行归一化矩阵用于对比，诊断是否远离平衡）；
3. **三道强制验证门**（全部通过才采信 MSM 数值，否则如实报告失配）：
   - **Implied Timescales (ITS)**：$t_k(\tau) = -\tau / \ln|\lambda_k(\tau)|$ 在选定 $\tau^*$ 附近出现平台；
   - **Chapman-Kolmogorov (CK) 检验**：宏态（`R`, `P2`, `P4`, `Cb`）的 $T^n(\tau^*)$ 预测转移概率与直接测得的 $T(n\tau^*)$ 在 95% bootstrap 误差棒内一致；
   - **TPT 交叉检验**：解离散 TPT 前向 committor 方程 $\sum_j T_{ij} q^+_j = q^+_i$（边界 $q^+_{\text{P4}}=1, q^+_{\text{P2}}=0$），检查各 TS 所在微态的 $q^+_i$ 与阶段 3.1 直接射击的条件分支比 $n_{\text{P4}}/(n_{\text{P2}}+n_{\text{P4}})$ 是否相容。

#### 层 2：慢过程（ms–h 跨垒与实验时间尺度产物选择性）—— 动力学修正速率网络（RCMC / 主方程）
不靠 ps 级无偏 MD 硬撞 25 kcal/mol 能垒，而是把支柱 A 的全网自由能垒与支柱 B 的无偏动力学修正严谨耦合：
1. **单通道动力学修正速率**：
   $$k_{I \to J}(T) = \sum_{\alpha \in \text{TS}(I)} \underbrace{\frac{k_B T}{h} \exp\!\left(-\frac{\Delta G^\ddagger_{I \to \alpha}(T)}{RT}\right)}_{k^{\text{TST}}_{I \to \alpha}(T)} \cdot \underbrace{\kappa_\alpha \cdot P_{\text{dyn}}(\alpha \to J)}_{\text{无偏射击 / MSM-TPT}}$$
   - 其中 $\kappa_\alpha = 1 - P_{\text{recross}}(\alpha)$ 扣除回返再穿越；$P_{\text{dyn}}(\alpha \to J)$ 为经由 $\alpha$ 实际落入产物盆 $J$ 的动力学分支概率（ambimodal 船式 `TS-2OMe` 自然分裂为 0.56 `(2+1)` + 0.44 `(4+1)`；半椅 `hcA_r38` 为 1.00 `(2+1)`；`r55` 为 1.00 `(4+1)`；重排 `r208#6` 连接 `(2+1)` 与 `(4+1)`）；
   - $\Delta G^\ddagger(T)$ 分别给两套对比曲线：**① 纯 POLAR-1 势能面** 与 **② 183 ORCA SMD(toluene) DFT 锚定自由能面**（清晰展示 MLP 自身预测与 QM 锚定后的定量差距）。
2. **主方程积分**：$\mathbf{p}(t) = \exp(\mathbf{K}(T)\, t)\,\mathbf{p}(0)$（`scipy.linalg.expm`），直接绘出 384 K 下从 `t = 1 ns` 到 `t = 24 h` 的反应物、`(2+1)`、`(4+1)` 浓度演化，直接验证“短时动力学先出 `(2+1)`（及部分直接 `(4+1)`），长时经重排 TS 全部转化为热力学产物 `(4+1)`”的实验全貌。

---

## 3. 代码清单与 4 步施工里程碑

所有新增代码保持模块化、零侵入既有 W1/W2a 运行器、零新增第三方包依赖：

| 里程碑 | 新增 / 修改文件 | 验证方式（先 CPU 单测 → 再本机 2080 Ti 冒烟 → 正式跑） | 预估工期 |
| --- | --- | --- | --- |
| **M1：网络扩展核心** | • `explore/src/explore/afir_fragments.py`（加 `three_center_pushpull`、带符号 `perturbed_structure_pairs`）<br>• `explore/src/explore/afir_window.py`（平脊 `same_basin` 补救 `±0.20 Å`）<br>• `explore/src/explore/afir_network.py`（`MinNode` / `TsNode` / 去重 / 物种优先+$\mu_i$ 导航 / 停止）<br>• `explore/tests/test_afir_network.py` | CPU 解析势单测全部通过（去重、3-center 计数、导航、续跑、平脊补救） | 0.5 天 |
| **M2：网络运行器 & b09 全网实跑** | • `benchmarks/afir_mc/run_afir_network.py`（支持 `--import-gen0` 导入 `w2a_b09_sA` 零重算 Gen 0，自动展开 Gen 1+） | 1. 本机 2080 Ti 冒烟（导入 `w2a_b09_sA`，`--max-expansions 2`，验证自动选中 `(2+1)` 并用 U2 推出 `(4+1)` 与半椅 `TS-2OMe-2`）；<br>2. 正式全网跑（预算 100 万 forward，~30–40 min） | 0.5 天 |
| **M3：多盆射击 + 废轨迹再利用引擎** | • `explore/src/explore/kinetics_shoot.py`（通用多盆滞回首入 + 特征/快照保存 + 统计）<br>• `explore/src/explore/kinetics_recycle.py`（自动 CV + PCA/k-means + 反计数自适应选点）<br>• `explore/tests/test_kinetics_shoot.py`、`test_kinetics_recycle.py`<br>• `benchmarks/afir_mc/run_network_shoot.py`、`run_recycle_compare.py` | 1. CPU 构造轨迹单测（滞回 5/10/20 fs、零计数上界、续跑不重复、反计数抽样）；<br>2. 本机 2080 Ti 小预算冒烟（每臂 10 万 forward）；<br>3. 正式两臂等预算对照（3 种子 × 每臂 150 万 forward） | 1 天 |
| **M4：MSM / TPT + 混合速率网闭合** | • `explore/src/explore/kinetics_msm.py`（MLE 可逆 MSM、ITS、CK 检验、TPT committor、动力学修正主方程 `expm`）<br>• `explore/tests/test_kinetics_msm.py`<br>• `benchmarks/afir_mc/analyze_b09_kinetics.py`（一键出 ITS / CK / TPT 交叉对比表与 384 K 产率演化图数据） | 1. CPU 解析 3 态马尔可夫链单测（精确复现解析 ITS 与 committor）；<br>2. 在 M3 真实 b09 轨迹库上跑全套检验并产出最终图表数据 | 0.5–1 天 |

---

## 4. 开工前需用户拍板的 4 个设计开关

| # | 开关 | 候选选项 | 建议 |
| --- | --- | --- | --- |
| **D1** | Gen 0 衔接方式 | ① `--import-gen0` 直接导入已跑完的 `w2a_b09_sA` 接着展开 Gen 1+（省 11 h）；② 从零重跑 Gen 0 + Gen 1+ | **选 ① 先快速打通并验证全流程**；论文终版可补一次从零一气呵成的单命令复现 |
| **D2** | 单分子层 U2（三中心推拉）的 $\gamma$ 档位 | ① `2.5γ`（267 kJ/mol，副反应更少，b09 5/20 命中）；② `3.0γ`（321 kJ/mol，b09 17/20 命中，由 `+3 eV` 天花板滤高能） | **选 ② `3.0γ` 作为默认**（且支持命令行 `--rearr-gamma-mult` 调节） |
| **D3** | 阶段 3.2 对照实验的起点池 | ① **纯盲搜池**（只用 AFIR 网络自动找到的 TS 与窗口：半椅 `hcA/hcB/cis`、直接 `r55`、重排 `r208#6`，不含文献船式）；② **盲搜池 + 船式 `TS-2OMe` 参照**（同时检验再播种能否加快 ambimodal 分岔收敛） | **两组分开报**：主表只用 ①（严守无先验盲搜合同），另设独立对照组 ② 展示 ambimodal 分岔加速 |
| **D4** | 183 ORCA 重排 + 绝对能垒小批 | 是否现在同步把重排双雄（`r208#6` vs `TS-2OMe-2`）+ `(2+1)/(4+1)` 极小 + 两孤立反应物挂上 183，为 M4 的 DFT 锚定主方程准备数据 | **建议同步挂上**（与我写 M1/M2 代码完全并行，不冲突） |

---

## 未确认项（需在 M2 / M3 实测验证）

- 三中心推拉在 `b09` 以外的单分子体系（如 `s02` 丙二醛、`b05` 产物）上的副反应比例未测，需在 M2 冒烟后抽查。
- 阶段 3.2 的反计数再播种（`Wave 1–4`）是否能在无偏 384 K 下打通半椅 ↔ 船式环翻转（环翻转能垒约 5–10 kcal/mol），还是主要在 `Cb` 平台与 `(2+1)/(4+1)` 过渡区带来覆盖增益，需由 M3 实测回答，不能预判。
- 若反应物侧到 TS 势垒过高导致无偏短轨迹无法覆盖反应物→过渡区逆向转移，层 1 MSM 只覆盖过渡区与产物盆，反应物进料严格交给层 2 的动力学修正速率矩阵处理（不强行外推平衡布居）。

---

## 实施状态（2026-12-18 整理；数字与出处在 DONE_LOG 12-15 → 12-18）

上文设计未改。本节只记录实现到哪、实测结果与设计的出入。

| 里程碑 | 代码 | 实跑 | 与设计的出入 / 未做 |
|---|---|---|---|
| M1 | `afir_fragments.three_center_pushpull`、带符号扰动；`afir_window` 平脊补救 `wide_side_step`、`keep_frames`、爬坡重试 `retry_nodes`（均默认关）；`afir_network.py`（MIN/TS 表、物种轮转导航、GRRM17 停止）；测试 `test_afir_network.py` | 推拉路径上 retry 3 + 补救 0.20 Å：34 窗口中 8 个连通 (2+1)↔(4+1)（DONE_LOG 12-16） | §1.3「物种首代表」12-16 改为物种轮转；12-22 加开关 `--nav access`（物种和构象按从反应物可达的最低 TS 垒排序，默认关，DONE_LOG 12-22） |
| M2 | `run_afir_network.py`（`--import-gen0`、`--force-expand` 诊断开关） | 第一轮 2 臂各 100 万、第二轮 b09 / n1 各 300 万：**网络没有自动找到 (2+1)→(4+1) 重排 TS**（导航挑中推不动的 (2+1) 构象，副产物物种占掉预算）；手动指定 r0 构象 M0197 可推通但定位器冲过天花板 | 第二轮 b09 日志停在 12-16 21:59，无收尾行，原因未查 |
| M3 | `kinetics_shoot.py`、`kinetics_recycle.py`、`run_network_shoot.py`、`run_recycle_compare.py`；测试 `test_kinetics_shoot.py` / `test_kinetics_recycle.py` | 12-17 正式对照 TS 池选成副反应（作废）；12-18 换成 9 个反应物 ↔ (2+1) / (4+1) TS 重跑两次 | ① 运行器按能量取网络 TS 表前 `--max-ts` 个，不能指定 §2.2 点名的 hcA_r38 / r208#6 等；② 这 9 个 TS 无 `window_frames`，臂 T 第 0 波只有 TS；③ `Cb`（只 +2-15）在 MIN 表里，被当成盆核（§2.1 原意是过渡区），首入判据在臂 C 全记成 `Cb`；12-18 起另报全程滞回确认的盆序列与末态；④ 预登记指标 ③（committor / 分支比对独立测试集）未实现；⑤ 公共微态只 40 个，两臂都占满，指标 ② 只剩强连通分量可比 |
| M4 | `kinetics_msm.py`、`analyze_b09_kinetics.py`；测试 `test_kinetics_msm.py` | 层 1：所有 MSM `converged: false`，ITS 无平台；层 2：DFT 锚定主方程已出数 | 层 1 只算了 ITS，CK 检验、TPT 交叉检验未接入运行器；层 2 通道能垒与分支比写死在脚本里，不读 M3 轨迹；面板里 TS-2OMe-2 用 29.6（SI (2+1) 参照），同一参照下应为 35.8 |

DFT 侧（§4 D4 所指）：r208_6 正反 IRC + 两端优化完成——一端 (4+1)，另一端 `Cb` 平台优化后落到 (2+1)（与 hcA_r38_B 同键图、G 差 0.06 kcal/mol），相对该 (2+1) 垒 23.98 kcal/mol（DONE_LOG 12-17、12-18）。

### 更新（2026-12-23；以本小节为准，数字在 DONE_LOG 12-21 → 12-23）

- **M2**：达成。第三轮（`--nav access`）sA 在第 5 次展开得到重排 TS；sB 的重排 TS 在 W2-a Gen 0 里就有。同一 Gen 0 的 `rotation` 对照用完 300 万没有从 (2+1) 再找到。TS 表的 `min_sides` 对平脊 TS 会标成 `Cb`，要看 ±0.20 Å 下降。
- **M3**：上表 ① 已由 `--extra-ts` / `--extra-ts-only` 解决；④ 指标 ③ 已算，回收臂的 MSM 不比直接射击准。
- **M4**：CK、TPT 已接入 `analyze_b09_kinetics.py`；层 2 的 (2+1) 参照换成 M0342，r208_6 垒 26.03，TS-2OMe-2 37.74（总账表 6）。
