# 第7章　多体系と第二量子化 (Many-Body Systems and Second Quantization)

---

## 7.1　フェルミ統計と多粒子系 (Fermi Statistics and Many-Particle Systems)

### 7.1.1　同種粒子の不可識別性

古典力学では粒子を追跡して区別できるが、量子力学では **同種粒子は根本的に不可識別 (indistinguishable)** である。これは量子力学の公理に基づく要請であり、深遠な物理的帰結をもたらす。

2粒子系の状態ベクトル $|\psi\rangle$ に対して、**粒子交換演算子** $\hat{P}_{12}$ を定義する：

$$
\hat{P}_{12} |\psi(\mathbf{r}_1, \mathbf{r}_2)\rangle = |\psi(\mathbf{r}_2, \mathbf{r}_1)\rangle
$$

$\hat{P}_{12}^2 = \hat{I}$ であるから、$\hat{P}_{12}$ の固有値は $\pm 1$ のみである。

### 7.1.2　ボソンとフェルミオン

自然界の粒子は2種類に分類される（**スピン-統計定理**、Pauli, 1940）：

- **ボソン (bosons)**：整数スピン ($s = 0, 1, 2, \dots$)。対称波動関数。
  
  $$\hat{P}_{12}|\psi\rangle = +|\psi\rangle$$

- **フェルミオン (fermions)**：半整数スピン ($s = 1/2, 3/2, \dots$)。反対称波動関数。
  
  $$\hat{P}_{12}|\psi\rangle = -|\psi\rangle$$

電子、陽子、中性子はフェルミオンであり、光子、フォノン、マグノンはボソンである。

### 7.1.3　パウリの排他原理 (Pauli Exclusion Principle)

反対称性の直接的帰結として、**2つのフェルミオンは同一の量子状態を占有できない**。

もし粒子1と粒子2が同じ状態 $|\alpha\rangle$ にあるならば：

$$
|\psi\rangle = |\alpha\rangle_1 |\alpha\rangle_2
$$

反対称化すると：

$$
|\psi_A\rangle = \frac{1}{\sqrt{2}}(|\alpha\rangle_1|\alpha\rangle_2 - |\alpha\rangle_2|\alpha\rangle_1) = 0
$$

### 7.1.4　スレーター行列式 (Slater Determinant)

$N$ 個のフェルミオンの反対称化された波動関数は **スレーター行列式** で表される：

$$
\Psi(\mathbf{r}_1, \mathbf{r}_2, \dots, \mathbf{r}_N) = \frac{1}{\sqrt{N!}}
\begin{vmatrix}
\phi_{\alpha_1}(\mathbf{r}_1) & \phi_{\alpha_1}(\mathbf{r}_2) & \cdots & \phi_{\alpha_1}(\mathbf{r}_N) \\
\phi_{\alpha_2}(\mathbf{r}_1) & \phi_{\alpha_2}(\mathbf{r}_2) & \cdots & \phi_{\alpha_2}(\mathbf{r}_N) \\
\vdots & \vdots & \ddots & \vdots \\
\phi_{\alpha_N}(\mathbf{r}_1) & \phi_{\alpha_N}(\mathbf{r}_2) & \cdots & \phi_{\alpha_N}(\mathbf{r}_N)
\end{vmatrix}
$$

ここで $\phi_{\alpha_i}$ は1粒子軌道である。行列式の性質から：
- 2つの行が等しい場合（同じ量子状態）→ $\Psi = 0$（パウリの排他原理）
- 2列の入れ替え（粒子の交換）→ 符号反転（反対称性）

### 7.1.5　フェルミ-ディラック分布

熱平衡状態において、エネルギー $\epsilon$ の1粒子準位の占有確率は **フェルミ-ディラック分布** で与えられる：

$$
f(\epsilon) = \frac{1}{e^{(\epsilon - \mu)/k_B T} + 1}
$$

ここで $\mu$ は化学ポテンシャル（$T = 0$ ではフェルミエネルギー $E_F$）。特徴：
- $T = 0$：ステップ関数 — $\epsilon < E_F$ で $f = 1$, $\epsilon > E_F$ で $f = 0$
- 各準位の占有数は $0$ または $1$（排他原理の反映）

---

## 7.2　生成消滅演算子 (Creation and Annihilation Operators)

### 7.2.1　第二量子化の動機

スレーター行列式による多体波動関数の記述は、粒子数 $N$ が大きくなると極めて煩雑になる。**第二量子化 (second quantization)** は、多体系を演算子の代数で簡潔に記述する枠組みである（Fock, 1932; Jordan & Wigner, 1928）。

基本的な着想：1粒子状態 $|\alpha\rangle$ に粒子を1つ追加する操作を **生成演算子 (creation operator)** $\hat{c}_\alpha^\dagger$ で、1つ取り除く操作を **消滅演算子 (annihilation operator)** $\hat{c}_\alpha$ で表す。

### 7.2.2　フォック空間 (Fock Space)

粒子数が変動し得る状態空間を **フォック空間** $\mathcal{F}$ と呼ぶ：

$$
\mathcal{F} = \mathcal{H}^{(0)} \oplus \mathcal{H}^{(1)} \oplus \mathcal{H}^{(2)} \oplus \cdots
$$

ここで $\mathcal{H}^{(n)}$ は $n$ 粒子ヒルベルト空間であり、$\mathcal{H}^{(0)}$ は **真空状態** $|0\rangle$（粒子が1つも存在しない状態）のみを含む。

### 7.2.3　フェルミオンの反交換関係

フェルミオンの生成・消滅演算子は以下の **反交換関係 (anticommutation relations)** を満たす：

$$
\{\hat{c}_\alpha, \hat{c}_\beta^\dagger\} \equiv \hat{c}_\alpha\hat{c}_\beta^\dagger + \hat{c}_\beta^\dagger\hat{c}_\alpha = \delta_{\alpha\beta}
$$

$$
\{\hat{c}_\alpha, \hat{c}_\beta\} = 0, \quad \{\hat{c}_\alpha^\dagger, \hat{c}_\beta^\dagger\} = 0
$$

**重要な帰結**：

1. **パウリの排他原理**：$(\hat{c}_\alpha^\dagger)^2 = 0$（同じ状態を2回占有できない）
2. **数演算子**：$\hat{n}_\alpha = \hat{c}_\alpha^\dagger\hat{c}_\alpha$ の固有値は $0$ または $1$
3. **粒子の交換**：$\hat{c}_\alpha^\dagger\hat{c}_\beta^\dagger = -\hat{c}_\beta^\dagger\hat{c}_\alpha^\dagger$（反対称性）

**証明** ($(\hat{c}_\alpha^\dagger)^2 = 0$)：

$$
\{\hat{c}_\alpha^\dagger, \hat{c}_\alpha^\dagger\} = 2(\hat{c}_\alpha^\dagger)^2 = 0 \implies (\hat{c}_\alpha^\dagger)^2 = 0 \quad \blacksquare
$$

### 7.2.4　フォック状態の構成

真空からの生成：

$$
|\alpha_1, \alpha_2, \dots, \alpha_N\rangle = \hat{c}_{\alpha_1}^\dagger \hat{c}_{\alpha_2}^\dagger \cdots \hat{c}_{\alpha_N}^\dagger |0\rangle
$$

反交換関係により、演算子の順序を入れ替えると符号が変わる：

$$
\hat{c}_{\alpha}^\dagger\hat{c}_{\beta}^\dagger|0\rangle = -\hat{c}_{\beta}^\dagger\hat{c}_{\alpha}^\dagger|0\rangle
$$

これはスレーター行列式の反対称性と等価である。

**占有数表示 (occupation number representation)**：

1粒子基底 $\{|\alpha_1\rangle, |\alpha_2\rangle, \dots\}$ に対して、各状態の占有数 $n_i = 0, 1$ で多体状態を指定する：

$$
|n_1, n_2, n_3, \dots\rangle = (\hat{c}_1^\dagger)^{n_1}(\hat{c}_2^\dagger)^{n_2}(\hat{c}_3^\dagger)^{n_3}\cdots|0\rangle
$$

### 7.2.5　ボソンとの比較

ボソンの生成・消滅演算子 $\hat{b}_\alpha, \hat{b}_\alpha^\dagger$ は **交換関係** を満たす：

$$
[\hat{b}_\alpha, \hat{b}_\beta^\dagger] = \delta_{\alpha\beta}, \quad [\hat{b}_\alpha, \hat{b}_\beta] = 0, \quad [\hat{b}_\alpha^\dagger, \hat{b}_\beta^\dagger] = 0
$$

| 性質 | フェルミオン | ボソン |
|------|-------------|--------|
| 代数 | 反交換関係 $\\{\\cdot, \\cdot\\}$ | 交換関係 $[\\cdot, \\cdot]$ |
| 占有数 | $n_\alpha = 0, 1$ | $n_\alpha = 0, 1, 2, \dots$ |
| 統計 | フェルミ-ディラック | ボース-アインシュタイン |
| スピン | 半整数 | 整数 |

### 7.2.6　計算例：2サイト模型

2つのサイト $A, B$ にスピン $\sigma = \uparrow, \downarrow$ の電子がいる系を考える。演算子 $\hat{c}_{A\uparrow}^\dagger, \hat{c}_{A\downarrow}^\dagger, \hat{c}_{B\uparrow}^\dagger, \hat{c}_{B\downarrow}^\dagger$。

**例1**：サイト $A$ にスピン上向き、サイト $B$ にスピン下向きの電子がある状態

$$
|\psi\rangle = \hat{c}_{A\uparrow}^\dagger \hat{c}_{B\downarrow}^\dagger |0\rangle
$$

**例2**：サイト $A$ にスピン上下の2電子がある状態

$$
|\psi'\rangle = \hat{c}_{A\uparrow}^\dagger \hat{c}_{A\downarrow}^\dagger |0\rangle
$$

反交換関係を用いた演算：

$$
\hat{c}_{A\uparrow} |\psi\rangle = \hat{c}_{A\uparrow}\hat{c}_{A\uparrow}^\dagger\hat{c}_{B\downarrow}^\dagger|0\rangle
$$

$\hat{c}_{A\uparrow}\hat{c}_{A\uparrow}^\dagger = 1 - \hat{c}_{A\uparrow}^\dagger\hat{c}_{A\uparrow}$ を用いて（反交換関係 $\{\hat{c}, \hat{c}^\dagger\} = 1$ より）：

$$
= (1 - \hat{c}_{A\uparrow}^\dagger\hat{c}_{A\uparrow})\hat{c}_{B\downarrow}^\dagger|0\rangle = \hat{c}_{B\downarrow}^\dagger|0\rangle - \hat{c}_{A\uparrow}^\dagger\underbrace{\hat{c}_{A\uparrow}\hat{c}_{B\downarrow}^\dagger}_{-\hat{c}_{B\downarrow}^\dagger\hat{c}_{A\uparrow}}|0\rangle
$$

$$
= \hat{c}_{B\downarrow}^\dagger|0\rangle + \hat{c}_{A\uparrow}^\dagger\hat{c}_{B\downarrow}^\dagger\underbrace{\hat{c}_{A\uparrow}|0\rangle}_{= 0} = \hat{c}_{B\downarrow}^\dagger|0\rangle
$$

すなわち、サイト $A$ からスピン上向き電子を取り除くと、サイト $B$ のスピン下向き電子だけが残る。

---

## 7.3　第二量子化ハミルトニアン (Second-Quantized Hamiltonian)

### 7.3.1　1体演算子の第二量子化

第一量子化での1体演算子：

$$
\hat{O}_1 = \sum_{i=1}^N \hat{h}(\mathbf{r}_i)
$$

第二量子化表示：

$$
\hat{O}_1 = \sum_{\alpha,\beta} \langle \alpha | \hat{h} | \beta \rangle\; \hat{c}_\alpha^\dagger \hat{c}_\beta
$$

ここで $\langle\alpha|\hat{h}|\beta\rangle = \int \phi_\alpha^*(\mathbf{r})\, h(\mathbf{r})\, \phi_\beta(\mathbf{r})\, d\mathbf{r}$ は1粒子行列要素である。

**具体例：運動エネルギー + 外場ポテンシャル**

$$
\hat{H}_0 = \sum_{\alpha,\beta} t_{\alpha\beta}\, \hat{c}_\alpha^\dagger \hat{c}_\beta, \quad t_{\alpha\beta} = \int \phi_\alpha^*(\mathbf{r})\left[-\frac{\hbar^2}{2m}\nabla^2 + V(\mathbf{r})\right]\phi_\beta(\mathbf{r})\, d\mathbf{r}
$$

### 7.3.2　2体演算子の第二量子化

第一量子化での2体相互作用：

$$
\hat{O}_2 = \frac{1}{2}\sum_{i \neq j} v(\mathbf{r}_i, \mathbf{r}_j)
$$

第二量子化表示：

$$
\hat{O}_2 = \frac{1}{2}\sum_{\alpha,\beta,\gamma,\delta} \langle \alpha\beta | v | \gamma\delta \rangle\; \hat{c}_\alpha^\dagger \hat{c}_\beta^\dagger \hat{c}_\delta \hat{c}_\gamma
$$

ここで2体行列要素は：

$$
\langle \alpha\beta | v | \gamma\delta \rangle = \iint \phi_\alpha^*(\mathbf{r}_1)\phi_\beta^*(\mathbf{r}_2)\, v(\mathbf{r}_1, \mathbf{r}_2)\, \phi_\gamma(\mathbf{r}_1)\phi_\delta(\mathbf{r}_2)\, d\mathbf{r}_1\, d\mathbf{r}_2
$$

**注意**：消滅演算子の順序は $\hat{c}_\delta\hat{c}_\gamma$（$\hat{c}_\gamma\hat{c}_\delta$ ではない）であることに注意。これは正しい符号を得るために重要。

### 7.3.3　完全なハミルトニアン

電子系の完全な第二量子化ハミルトニアンは：

$$
\hat{H} = \sum_{\alpha,\beta} t_{\alpha\beta}\, \hat{c}_\alpha^\dagger\hat{c}_\beta + \frac{1}{2}\sum_{\alpha,\beta,\gamma,\delta} V_{\alpha\beta\gamma\delta}\, \hat{c}_\alpha^\dagger\hat{c}_\beta^\dagger\hat{c}_\delta\hat{c}_\gamma
$$

### 7.3.4　強束縛模型 (Tight-Binding Model)

固体中の電子を記述する基本的な模型。格子サイト $i$ 上の局在軌道 $\phi_i(\mathbf{r})$ を基底とすると：

$$
\hat{H}_{\text{TB}} = -t\sum_{\langle i,j \rangle, \sigma} \hat{c}_{i\sigma}^\dagger \hat{c}_{j\sigma} + \epsilon_0 \sum_{i,\sigma} \hat{n}_{i\sigma}
$$

ここで $t$ はホッピング積分（隣接サイト間の運動エネルギー行列要素）、$\langle i, j \rangle$ は最近接サイト対の和、$\sigma$ はスピン。

### 7.3.5　ハバード模型 (Hubbard Model)

強束縛模型にオンサイトクーロン相互作用 $U$ を加えた **ハバード模型** は、強相関電子系の最も基本的な模型である：

$$
\hat{H}_{\text{Hubbard}} = -t\sum_{\langle i,j \rangle, \sigma} \hat{c}_{i\sigma}^\dagger \hat{c}_{j\sigma} + U\sum_i \hat{n}_{i\uparrow}\hat{n}_{i\downarrow}
$$

- 第1項：電子の運動エネルギー（ホッピング）
- 第2項：同一サイト上のスピン上下電子間のクーロン反発

**極限的振舞い**：
- $U/t \to 0$（弱相関極限）：自由電子的バンド描像 → 金属
- $U/t \to \infty$（強相関極限）：各サイトに電子が局在 → モット絶縁体

半充填（$\langle n \rangle = 1$）かつ $U \gg t$ の極限では、有効ハミルトニアンとして **ハイゼンベルク模型** が得られる：

$$
\hat{H}_{\text{Heisenberg}} = J\sum_{\langle i,j \rangle} \hat{\mathbf{S}}_i \cdot \hat{\mathbf{S}}_j, \quad J = \frac{4t^2}{U}
$$

ここで $\hat{\mathbf{S}}_i$ はサイト $i$ のスピン演算子であり、交換相互作用 $J > 0$ は反強磁性を記述する。

### 7.3.6　場の演算子 (Field Operators)

連続的な位置表示での生成・消滅演算子は **場の演算子** と呼ばれる：

$$
\hat{\psi}^\dagger(\mathbf{r}) = \sum_\alpha \phi_\alpha^*(\mathbf{r})\, \hat{c}_\alpha^\dagger, \quad \hat{\psi}(\mathbf{r}) = \sum_\alpha \phi_\alpha(\mathbf{r})\, \hat{c}_\alpha
$$

反交換関係：

$$
\{\hat{\psi}(\mathbf{r}), \hat{\psi}^\dagger(\mathbf{r}')\} = \delta(\mathbf{r} - \mathbf{r}')
$$

場の演算子を用いると、ハミルトニアンは以下のように書ける：

$$
\hat{H} = \int d\mathbf{r}\; \hat{\psi}^\dagger(\mathbf{r})\left[-\frac{\hbar^2}{2m}\nabla^2 + V(\mathbf{r})\right]\hat{\psi}(\mathbf{r}) + \frac{1}{2}\iint d\mathbf{r}\, d\mathbf{r}'\; \hat{\psi}^\dagger(\mathbf{r})\hat{\psi}^\dagger(\mathbf{r}')v(\mathbf{r}, \mathbf{r}')\hat{\psi}(\mathbf{r}')\hat{\psi}(\mathbf{r})
$$

### 7.3.7　粒子数密度演算子と全粒子数

粒子数密度演算子：

$$
\hat{\rho}(\mathbf{r}) = \hat{\psi}^\dagger(\mathbf{r})\hat{\psi}(\mathbf{r})
$$

全粒子数演算子：

$$
\hat{N} = \int d\mathbf{r}\; \hat{\rho}(\mathbf{r}) = \sum_\alpha \hat{c}_\alpha^\dagger \hat{c}_\alpha = \sum_\alpha \hat{n}_\alpha
$$

$\hat{N}$ はハミルトニアンと可換（$[\hat{H}, \hat{N}] = 0$、粒子数保存の場合）であり、粒子数は保存量である。

### 7.3.8　スピン密度演算子

スピンを含む場の演算子 $\hat{\psi}_\sigma(\mathbf{r})$ ($\sigma = \uparrow, \downarrow$) を用いて、スピン密度演算子は：

$$
\hat{\mathbf{S}}(\mathbf{r}) = \frac{\hbar}{2}\sum_{\sigma,\sigma'} \hat{\psi}_\sigma^\dagger(\mathbf{r})\, \boldsymbol{\sigma}_{\sigma\sigma'}\, \hat{\psi}_{\sigma'}(\mathbf{r})
$$

成分で書くと：

$$
\hat{S}_z(\mathbf{r}) = \frac{\hbar}{2}\left[\hat{\psi}_\uparrow^\dagger(\mathbf{r})\hat{\psi}_\uparrow(\mathbf{r}) - \hat{\psi}_\downarrow^\dagger(\mathbf{r})\hat{\psi}_\downarrow(\mathbf{r})\right]
$$

$$
\hat{S}_+(\mathbf{r}) = \hbar\,\hat{\psi}_\uparrow^\dagger(\mathbf{r})\hat{\psi}_\downarrow(\mathbf{r}), \quad \hat{S}_-(\mathbf{r}) = \hbar\,\hat{\psi}_\downarrow^\dagger(\mathbf{r})\hat{\psi}_\uparrow(\mathbf{r})
$$

これにより、多体系のスピンの記述が第二量子化の枠組みで自然に行える。スピントロニクスにおけるスピン流やスピン蓄積の理論的記述は、この形式に基づく。

---

**本章のまとめ**：

| 概念 | 数学的記述 |
|------|-----------|
| 反対称性（フェルミオン） | $\hat{P}_{12}\|\psi\rangle = -\|\psi\rangle$ |
| 反交換関係 | $\\{\hat{c}_\alpha, \hat{c}_\beta^\dagger\\} = \delta_{\alpha\beta}$ |
| パウリの排他原理 | $(\hat{c}_\alpha^\dagger)^2 = 0$ |
| 1体演算子 | $\hat{O}_1 = \sum_{\alpha\beta}\langle\alpha\|\hat{h}\|\beta\rangle \hat{c}_\alpha^\dagger\hat{c}_\beta$ |
| 2体演算子 | $\hat{O}_2 = \frac{1}{2}\sum V_{\alpha\beta\gamma\delta}\hat{c}_\alpha^\dagger\hat{c}_\beta^\dagger\hat{c}_\delta\hat{c}_\gamma$ |
| ハバード模型 | $\hat{H} = -t\sum\hat{c}_{i\sigma}^\dagger\hat{c}_{j\sigma} + U\sum\hat{n}_{i\uparrow}\hat{n}_{i\downarrow}$ |
| 場の演算子 | $\\{\hat{\psi}(\mathbf{r}), \hat{\psi}^\dagger(\mathbf{r}')\\} = \delta(\mathbf{r}-\mathbf{r}')$ |
