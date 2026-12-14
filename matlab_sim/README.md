# MATLAB 波前重建仿真 —— 使用教程

> 课题：基于改进随机并行梯度下降的波前重建方法研究
> 目录：`毕业设计\matlab_sim\`　运行环境：MATLAB R2026b（实测），**只用基础 MATLAB，不需要任何工具箱**

---

## 一、这套代码是干什么的

对应开题报告"主要研究内容"和 WEEK 2–4 的工作计划，分三步：

1. **正向模型**：Zernike 波前系数 → 夏克-哈特曼（SH）子孔径光斑阵列（`demo1_forward.m`）
2. **重建算法**：标准 SPGD 与改进 SPGD 由光斑反演 Zernike 系数（`demo2_spgd.m`）
3. **对比实验**：消融实验 + 抗噪声 + 重复性统计（`demo3_noise_ablation.m`）

---

## 二、三步跑起来

### 方法 A：在 MATLAB 界面里运行（推荐）

1. 打开 MATLAB，在命令行输入（把当前文件夹切到仿真目录）：
   ```matlab
   cd('C:\Users\hp\Desktop\毕业设计\matlab_sim')
   ```
2. 在命令行依次输入脚本名并回车：
   ```matlab
   demo1_forward          % 第 1 步：正向模型验证（约 10 秒）
   demo2_spgd             % 第 2 步：标准 vs 改进 SPGD（约 30~45 秒）
   demo3_noise_ablation   % 第 3 步：消融 + 抗噪（约 5~8 分钟）
   ```
3. 所有图片和表格保存在 `matlab_sim\results\` 文件夹里。

> 也可以直接打开 `.m` 文件点编辑器上方的绿色 **Run** 按钮（运行前确认"当前文件夹"是 `matlab_sim`）。

### 方法 B：命令行无界面运行（可选）

```powershell
& "D:\Program Files\MATLAB\R2026b\bin\matlab.exe" -batch "cd('C:\Users\hp\Desktop\毕业设计\matlab_sim'); demo1_forward"
```

---

## 三、模型与公式（一句话版本）

| 环节 | 数学表达 | 代码位置 |
|---|---|---|
| 波前展开 | `W(x,y) = Σ aᵢ Zᵢ(x,y)`，Noll 编号 `j = 2..15`（14 项，去活塞），`aᵢ` 单位 λ | `build_model.m` |
| 正交归一化 | 单位圆上 `(1/π)∫ZᵢZⱼ dA = δᵢⱼ`，因此波前 RMS = `√Σaᵢ²`（单位 λ） | `zernike_radial.m`、`noll_nm.m` |
| SH 正向模型 | 光瞳 96×96 → 分 8×8 子孔径（每块 12×12）→ 每块补零到 32×32 做 FFT → `Iₖ=\|FFT{Pₖ·e^{i2πW}}\|²` → 拼成 256×256 光斑阵列 → 全局归一化 `ΣI=1` | `forward_spot.m` |
| 目标函数 | 零均值归一化互相关 `J(a)=ZNCC(I计算, I实测)`，取最大 | `zncc.m` |
| 标准 SPGD | `δa=σ·ξ (ξ=±1 伯努利)`；`ΔJ=J(a+δa)−J(a−δa)`；`a ← a + γ·δa·ΔJ` | `spgd_standard.m` |
| 改进 SPGD ①模态自适应扰动 | 灵敏度 `sᵢ=|∂J/∂aᵢ|`（有限差分，在随机探测点估计）；权重 `ηᵢ∝(1/sᵢ)^α`（归一化均值 1）；`σᵢ=ηᵢ·σₖ` | `spgd_improved.m` |
| 改进 SPGD ②收敛衰减 | `σₖ = σ∞ + (σ₀−σ∞)·exp(−(k−1)/kσ)` | 同上 |
| 改进 SPGD ③Adam 类步长 | `g=δa·ΔJ`；`m=β₁m+(1−β₁)g`，`v=β₂v+(1−β₂)g²`；`a ← a + γ₀·m̂/(√v̂+ε)` | 同上 |

**评价指标**：波前 RMS 误差（`λ` 或 nm，×632.8）、首次达到 0.05λ 的迭代次数、单次耗时、多次重复的均值±标准差。

**仿真"实测"光斑的退化**：在理想光斑上叠高斯噪声（`σ = 峰值/10^(SNR/20)`）、泊松噪声（峰值光子数）、背景偏置（`add_noise.m`）。

---

## 四、文件清单

| 文件 | 作用 |
|---|---|
| `noll_nm.m` | Noll 序号 j → (n, m)（j=4 离焦、5/6 像散、7/8 彗差、9/10 三叶草、11 球差） |
| `zernike_radial.m` | Zernike 径向多项式 R_n^|m|(ρ) |
| `build_model.m` | 建立模型：`build_model(cfg)`，cfg 字段见下 |
| `forward_spot.m` | 正向模型：`[I, W] = forward_spot(mdl, a)`；`a` 为 K×1 系数向量（λ） |
| `zncc.m` | 目标函数 `J = zncc(A, B)` |
| `add_noise.m` | 噪声：`add_noise(I, struct('type','gaussian','snr_db',25))` 等 |
| `spgd_standard.m` | 标准 SPGD，返回 `[a_hat, hist]`（`hist.a` 每步系数，`hist.t` 每步耗时） |
| `spgd_improved.m` | 改进 SPGD，三个开关 `use_modal / use_decay / use_adam`，便于消融 |
| `get_ground_truth.m` | 仿真真值：`'mixed'`（混合像差 RMS=0.209λ）、`'defocus'`、`'astig'`、`'coma'`、`'spherical'` |
| `demo1_forward.m` | 第 1 步：正交性检查、单模态波前/光斑图、不同噪声下的仿真光斑 |
| `demo2_spgd.m` | 第 2 步：离焦 / 混合像差两种工况，标准 vs 改进（收敛曲线、波前图、系数图） |
| `demo3_noise_ablation.m` | 第 3 步：消融实验、抗噪声曲线、泊松噪声、重复性统计 |
| `results\` | 输出文件夹（PNG 图 + CSV 表） |

### `build_model(cfg)` 的配置项

| 字段 | 默认 | 说明 |
|---|---|---|
| `N` | 96 | 光瞳直径上的采样点数；**必须能被 M 整除**；高阶项（J=21/37）建议 128 或 256 |
| `J` | 15 | 最高 Noll 序号；重建项为 j=2..J，共 K=J−1 个系数 |
| `mode` | `'sh'` | `'sh'` 夏克-哈特曼光斑阵列；`'focal'` 全瞳焦面单光斑（对照学习用） |
| `M` | 8 | 每边子孔径数（8×8 微透镜阵列） |
| `S` | 32 | 每个子光斑小图的像素数（子 FFT 大小），要求 `S ≥ N/M` |
| `nfft` | 512 | 仅 `focal` 模式：全瞳 FFT 网格 |

---

## 五、三个 demo 的预期结果

### demo1_forward（正向模型验证）

打印示例：

```
[检查1] Zernike 正交性：对角最大偏差 0.0143，非对角最大绝对值 0.0144（应接近 0）
[检查2] 无像差光斑：sum(I)=1.000000（应为 1），峰值=0.00286017
```

输出图片：
- `demo1_modes.png`：上排为离焦/像散/彗差/球差 4 个单模态波前图，下排为对应的 8×8 子光斑阵列；
- `demo1_noise.png`：无噪声 / 高斯 SNR=25 dB / 泊松+背景 三种仿真"实测"光斑。

> 正交性偏差 ~1.4% 是 96×96 离散网格的截断误差，增大 N 会变小；真值与重建用同一基，不影响比较。

### demo2_spgd（标准 vs 改进，seed=1，1000 次迭代，无噪声）

标准 SPGD 取较优固定参数 `sigma=0.03, gamma=2.0`；改进 SPGD 用默认参数（`gamma0=3e-3` 等）。

| 工况 | 算法 | 到 0.05λ 的迭代次数 | 最终 RMS |
|---|---|---|---|
| 单离焦 0.20λ | 标准 SPGD | 124 | 0.0012λ（0.7 nm） |
| 单离焦 0.20λ | 改进 SPGD | **92** | **<0.0001λ（<0.1 nm）** |
| 混合像差 RMS=0.209λ | 标准 SPGD | 145 | 0.0024λ（1.5 nm） |
| 混合像差 RMS=0.209λ | 改进 SPGD | **99** | **0.0001λ（0.1 nm）** |

输出图片（每种工况 3 张）：`demo2_convergence_*.png`（收敛曲线，对数纵轴）、`demo2_wavefront_*.png`（真值/标准/改进/残差波前）、`demo2_coeff_*.png`（Zernike 系数柱状对比）。

> 说明：标准 SPGD 的结果对固定参数 σ、γ 很敏感（例如同样 1000 次迭代，σ=0.02、γ=1.0 时混合像差最终 RMS 约 0.04λ，而 σ=0.03、γ=2.0 时约 0.004λ）；上表已给标准算法取较优的固定参数，再与改进算法（默认参数、无需精调）对比。

### demo3_noise_ablation（消融 + 抗噪 + 重复性，混合像差，5 次重复，1000 次迭代，阈值 0.05λ）

**A. 消融实验（无噪声）**

| 方法 | 最终 RMS（λ） | 达标迭代次数 | 耗时（s） |
|---|---|---|---|
| 标准 SPGD | 0.00394 ± 0.00118 | 214.0 | 2.83 |
| 仅模态扰动 | 0.00174 ± 0.00165 | 208.4 | 2.90 |
| 仅收敛衰减 | 0.02337 ± 0.00707 | 324.2 | 2.82 |
| 仅 Adam 步长 | 0.00218 ± 0.00058 | 146.4 | 2.83 |
| **完整改进** | **0.00015 ± 0.00008** | **132.2** | 2.93 |

结论：模态自适应扰动与 Adam 类步长单独使用均能降低最终误差、加快收敛；收敛衰减单独使用会因有效步长下降而变慢，但与 Adam 步长配合后（完整改进）效果最好——最终误差约为标准 SPGD 的 1/25，达标迭代次数减少约 38%。

**B. 高斯噪声抗噪（噪声 σ = 峰值/10^(SNR/20)）**

| SNR | 标准 SPGD 最终 RMS（λ） | 改进 SPGD 最终 RMS（λ） |
|---|---|---|
| 无噪声 | 0.0039 ± 0.0012 | 0.0001 ± 0.0001 |
| 30 dB | 0.0076 ± 0.0030 | 0.0061 ± 0.0018 |
| 20 dB | 0.0232 ± 0.0057 | 0.0177 ± 0.0061 |
| 15 dB | 0.0333 ± 0.0074 | 0.0259 ± 0.0058 |
| 10 dB | 0.0565 ± 0.0079 | 0.0481 ± 0.0083 |
| 5 dB | 0.0954 ± 0.0065 | 0.0939 ± 0.0348 |

结论：中高信噪比（30~10 dB）下改进算法误差低于标准算法（约低 15%~25%）；5 dB 强噪声时两者接近（噪声主导）。

**C. 泊松噪声（峰值 2000 光子 + 背景 5×10⁻⁴）**：标准 0.0418 ± 0.0072 λ，改进 0.0408 ± 0.0085 λ（相当）。

**输出文件**：`demo3_ablation.png/.csv`、`demo3_snr.png/.csv`、`demo3_poisson.csv`。
演示用重复次数 `n_rep = 5`；**写论文正式数据时把 `n_rep` 改为 20**（运行时间相应变长）。

---

## 六、自己改参数做实验

在 `matlab_sim` 目录下新建自己的脚本（或复制 `demo2_spgd.m` 改），常用写法：

```matlab
mdl = build_model();                              % 默认模型
mdl = build_model(struct('J', 21));               % 前 21 项（N 建议提到 128）
mdl = build_model(struct('mode', 'focal'));       % 全瞳单光斑对照
mdl = build_model(struct('N', 128, 'M', 8, 'S', 32));  % N 必须能被 M 整除，S ≥ N/M

% 自定义真值（单位 λ，按 mdl.idx 的 Noll 序号赋值）
a_true = zeros(mdl.K, 1);
a_true(mdl.idx == 4) = 0.25;        % 离焦 0.25λ
a_true(mdl.idx == 8) = 0.10;        % 彗差 0.10λ

% 生成"实测"光斑（可加噪声）
Imeas = forward_spot(mdl, a_true);
Im = add_noise(Imeas, struct('type', 'gaussian', 'snr_db', 15));
Im = max(Im, 0);

% 定义目标函数并重建
Jfun = @(a) zncc(forward_spot(mdl, a), Im);
[a_std, h_std] = spgd_standard(Jfun, zeros(mdl.K,1), mdl.K, ...
    struct('sigma', 0.03, 'gamma', 2.0, 'max_iter', 1000, 'seed', 1));
[a_imp, h_imp] = spgd_improved(Jfun, zeros(mdl.K,1), mdl.K, ...
    struct('gamma0', 3e-3, 'max_iter', 1000, 'seed', 1));

% 每步波前 RMS 误差（λ）——画收敛曲线用
rms_std = sqrt(sum((h_std.a - a_true).^2, 1));
rms_imp = sqrt(sum((h_imp.a - a_true).^2, 1));
```

### 消融开关怎么设（`spgd_improved`）

| 方法 | `use_modal` | `use_decay` | `use_adam` | 其他参数 |
|---|---|---|---|---|
| 标准 SPGD | — | — | — | 用 `spgd_standard`：`sigma=0.03, gamma=2.0` |
| 仅模态扰动 | true | false | false | `sigma0=0.03, gamma=2.0`（`alpha` 默认 0.25） |
| 仅收敛衰减 | false | true | false | `sigma0=0.03, sigma_inf=0.01, k_sigma=500, gamma=2.0` |
| 仅 Adam 步长 | false | false | true | `sigma0=0.03, gamma0=3e-3` |
| 完整改进 | true | true | true | 全部默认：`sigma0=0.02, sigma_inf=0.008, k_sigma=600, alpha=0.25, gamma0=3e-3` |

### 噪声参数（`add_noise`）

| 字段 | 说明 |
|---|---|
| `type` | `'gaussian'` / `'poisson'` / `'none'` |
| `snr_db` | 高斯噪声信噪比（**峰值定义**）：`σ = max(I)/10^(snr_db/20)`，常用 30→5 dB |
| `photons` | 泊松噪声峰值光子数，如 2000 |
| `bg` | 常数背景偏置，如 `5e-4` |

---

## 七、常见问题与注意事项

1. **找不到函数/脚本**：确认 MATLAB 当前文件夹是 `matlab_sim`（`cd` 过去），或 `addpath('...\matlab_sim')`。
2. **为什么去掉活塞项 j=1**：活塞相位对光斑强度没有影响，无法也无需重建；所以重建向量为 Noll 2..15 共 14 项。
3. **为什么模态敏感度在"随机探测点"估计**：若在 `a=0` 处做中心差分，纯单模态像差下很多模态因对称性导数为 0，会把权重算错；`spgd_improved.m` 在 RMS=0.1λ 的固定随机探测点估计 `sᵢ`，并用下限 `1e-3·max(s)` 防除零。
4. **公平比较**：标准与改进用同一目标函数、同一 `max_iter`（每步都是 2 次正向计算，计算预算相同）、同样的重复次数与随机种子策略。
5. **重复性**：单次结果会受随机扰动/噪声影响，论文里报**多次重复的均值±标准差**（把 `n_rep` 改 20）。
6. **运行慢**：单次正向计算约 1 ms（N=96、M=8、S=32），1000 次迭代约 3 s；想快就减小 `max_iter` 或 `n_rep`；`S` 从 32 加到 64 会明显变慢。
7. **接实测光斑（后续第 5 阶段）**：实测数据需要先做去背景、归一化、裁剪/配准；把处理后的实测图赋给 `Imeas`，其余流程不变。同时要让 `M / S / 波长 / 光瞳尺寸` 与实验室传感器实际参数一致（必要时重算正向模型的比例）。
8. **版本要求**：在 MATLAB R2026b 上测试通过；需 R2020a 及以上（用到了 `exportgraphics`、`string` 等）。若换旧版 MATLAB，把 `exportgraphics(...)` 换成 `saveas(gcf, ...)` 即可。
9. **泊松噪声**：用纯 MATLAB 的 Knuth 算法抽样，不依赖 Statistics 工具箱。
10. **结果文件**：`results/` 里的 PNG 可直接放进论文初稿；CSV 可用 Excel 打开整理成表格。
