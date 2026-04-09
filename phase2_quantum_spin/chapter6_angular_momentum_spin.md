# 第6章　角運動量とスピン (Angular Momentum and Spin)

---

## 6.1　軌道角運動量 (Orbital Angular Momentum)

### 6.1.1　角運動量演算子の定義

古典的な角運動量 $\mathbf{L} = \mathbf{r} \times \mathbf{p}$ に対応する量子力学的演算子は：

$$
\hat{\mathbf{L}} = \hat{\mathbf{r}} \times \hat{\mathbf{p}}
$$

成分で書くと：

$$
\hat{L}_x = \hat{y}\hat{p}_z - \hat{z}\hat{p}_y, \quad \hat{L}_y = \hat{z}\hat{p}_x - \hat{x}\hat{p}_z, \quad \hat{L}_z = \hat{x}\hat{p}_y - \hat{y}\hat{p}_x
$$

### 6.1.2　角運動量の交換関係

正準交換関係 $[\hat{x}_i, \hat{p}_j] = i\hbar\delta_{ij}$ から、角運動量の交換関係が導出される：

$$
[\hat{L}_i, \hat{L}_j] = i\hbar\epsilon_{ijk}\hat{L}_k
$$

具体的に：

$$
[\hat{L}_x, \hat{L}_y] = i\hbar\hat{L}_z, \quad [\hat{L}_y, \hat{L}_z] = i\hbar\hat{L}_x, \quad [\hat{L}_z, \hat{L}_x] = i\hbar\hat{L}_y
$$

**導出** ($[\hat{L}_x, \hat{L}_y]$ の場合)：

$$
[\hat{L}_x, \hat{L}_y] = [\hat{y}\hat{p}_z - \hat{z}\hat{p}_y,\; \hat{z}\hat{p}_x - \hat{x}\hat{p}_z]
$$

展開すると4項が生じるが、$[\hat{z}, \hat{p}_z] = i\hbar$ を用いて：

$$
= \hat{y}\hat{p}_x[\hat{p}_z, \hat{z}] - (-\hat{x}\hat{p}_y)[\hat{z}, \hat{p}_z] + 0 + 0
$$

$$
= -i\hbar\hat{y}\hat{p}_x + i\hbar\hat{x}\hat{p}_y = i\hbar(\hat{x}\hat{p}_y - \hat{y}\hat{p}_x) = i\hbar\hat{L}_z \quad \blacksquare
$$

重要な結果として、$\hat{\mathbf{L}}^2 = \hat{L}_x^2 + \hat{L}_y^2 + \hat{L}_z^2$ は全成分と可換である：

$$
[\hat{\mathbf{L}}^2, \hat{L}_i] = 0 \quad (i = x, y, z)
$$

したがって $\hat{\mathbf{L}}^2$ と $\hat{L}_z$（慣習的に $z$ 成分を選ぶ）の同時固有状態が構成できる。

### 6.1.3　昇降演算子と固有値の決定

**昇降演算子 (ladder operators)** を定義する：

$$
\hat{L}_\pm = \hat{L}_x \pm i\hat{L}_y
$$

交換関係：

$$
[\hat{L}_z, \hat{L}_\pm] = \pm\hbar\hat{L}_\pm, \quad [\hat{L}_+, \hat{L}_-] = 2\hbar\hat{L}_z
$$

$$
\hat{\mathbf{L}}^2 = \hat{L}_-\hat{L}_+ + \hat{L}_z^2 + \hbar\hat{L}_z = \hat{L}_+\hat{L}_- + \hat{L}_z^2 - \hbar\hat{L}_z
$$

$\hat{\mathbf{L}}^2$ と $\hat{L}_z$ の同時固有状態を $|l, m\rangle$ とおく：

$$
\hat{\mathbf{L}}^2 |l, m\rangle = \hbar^2 l(l+1) |l, m\rangle
$$

$$
\hat{L}_z |l, m\rangle = \hbar m |l, m\rangle
$$

昇降演算子の作用：

$$
\hat{L}_\pm |l, m\rangle = \hbar\sqrt{l(l+1) - m(m\pm 1)}\; |l, m\pm 1\rangle
$$

**固有値の導出**：$\hat{L}_z(\hat{L}_+|l,m\rangle) = (m+1)\hbar(\hat{L}_+|l,m\rangle)$ より $\hat{L}_+$ は $m$ を1だけ増加させる。$\langle l,m|\hat{L}_x^2 + \hat{L}_y^2|l,m\rangle \geq 0$ より $l(l+1) - m^2 \geq 0$ であるから $|m| \leq l$ が必要。最大値 $m = l$ で $\hat{L}_+|l,l\rangle = 0$、最小値 $m = -l$ で $\hat{L}_-|l,-l\rangle = 0$。$l$ から $-l$ まで整数刻みで降下するため $2l \in \mathbb{Z}_{\geq 0}$、すなわち：

$$
l = 0, \frac{1}{2}, 1, \frac{3}{2}, 2, \dots, \quad m = -l, -l+1, \dots, l-1, l
$$

ただし **軌道** 角運動量の場合、一価性条件から $l$ は整数に限られる：$l = 0, 1, 2, \dots$

### 6.1.4　球面調和関数 (Spherical Harmonics)

極座標表示における $\hat{L}_z$ と $\hat{\mathbf{L}}^2$ は：

$$
\hat{L}_z = -i\hbar\frac{\partial}{\partial\varphi}
$$

$$
\hat{\mathbf{L}}^2 = -\hbar^2\left[\frac{1}{\sin\theta}\frac{\partial}{\partial\theta}\left(\sin\theta\frac{\partial}{\partial\theta}\right) + \frac{1}{\sin^2\theta}\frac{\partial^2}{\partial\varphi^2}\right]
$$

同時固有関数が **球面調和関数** $Y_l^m(\theta, \varphi)$ である：

$$
Y_l^m(\theta, \varphi) = (-1)^m \sqrt{\frac{(2l+1)}{4\pi}\frac{(l-m)!}{(l+m)!}}\; P_l^m(\cos\theta)\; e^{im\varphi}
$$

低次の例：

$$
Y_0^0 = \frac{1}{\sqrt{4\pi}}, \quad Y_1^0 = \sqrt{\frac{3}{4\pi}}\cos\theta, \quad Y_1^{\pm 1} = \mp\sqrt{\frac{3}{8\pi}}\sin\theta\, e^{\pm i\varphi}
$$

---

## 6.2　パウリ行列とスピン1/2 (Pauli Matrices and Spin-1/2)

### 6.2.1　スピンの導入：シュテルン-ゲルラッハ実験

1922年のシュテルン-ゲルラッハ実験 (Stern-Gerlach experiment) は、銀原子ビームが不均一磁場中で2つのスポットに分裂することを示した。この結果は、電子が軌道角運動量とは独立な内部自由度 — **スピン角運動量 (spin angular momentum)** — を持つことの証拠である。

スピンは空間の回転に付随する角運動量であるが、古典的な「自転」の対応物は持たない。スピン1/2粒子（電子、陽子、中性子など）では $s = 1/2$ であり、$m_s = \pm 1/2$ の2状態のみを取る。

### 6.2.2　スピン演算子とパウリ行列

スピン演算子 $\hat{\mathbf{S}} = (\hat{S}_x, \hat{S}_y, \hat{S}_z)$ は角運動量の一般的交換関係を満たす：

$$
[\hat{S}_i, \hat{S}_j] = i\hbar\epsilon_{ijk}\hat{S}_k
$$

スピン1/2の場合、$\hat{\mathbf{S}} = \frac{\hbar}{2}\boldsymbol{\sigma}$ と書かれ、**パウリ行列** $\boldsymbol{\sigma} = (\sigma_x, \sigma_y, \sigma_z)$ は：

$$
\sigma_x = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \quad
\sigma_y = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}, \quad
\sigma_z = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}
$$

### 6.2.3　パウリ行列の代数的性質

**基本性質**：

$$
\sigma_i^2 = I, \quad \sigma_i\sigma_j = \delta_{ij}I + i\epsilon_{ijk}\sigma_k \quad (i \neq j)
$$

$$
\{\sigma_i, \sigma_j\} = 2\delta_{ij}I, \quad [\sigma_i, \sigma_j] = 2i\epsilon_{ijk}\sigma_k
$$

$$
\text{Tr}(\sigma_i) = 0, \quad \det(\sigma_i) = -1
$$

**計算例**：$\sigma_x\sigma_y$ の計算

$$
\sigma_x\sigma_y = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}\begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix} = \begin{pmatrix} i & 0 \\ 0 & -i \end{pmatrix} = i\sigma_z \quad \checkmark
$$

**ベクトル積公式**：任意のベクトル $\mathbf{A}, \mathbf{B}$ に対して：

$$
(\boldsymbol{\sigma}\cdot\mathbf{A})(\boldsymbol{\sigma}\cdot\mathbf{B}) = \mathbf{A}\cdot\mathbf{B}\; I + i\boldsymbol{\sigma}\cdot(\mathbf{A}\times\mathbf{B})
$$

### 6.2.4　スピノール表現 (Spinor Representation)

スピン1/2の状態空間は2次元であり、$\hat{S}_z$ の固有状態を基底とする：

$$
|\uparrow\rangle = |s=\tfrac{1}{2}, m_s=+\tfrac{1}{2}\rangle = \begin{pmatrix} 1 \\ 0 \end{pmatrix}, \quad
|\downarrow\rangle = |s=\tfrac{1}{2}, m_s=-\tfrac{1}{2}\rangle = \begin{pmatrix} 0 \\ 1 \end{pmatrix}
$$

一般のスピン状態は **スピノール (spinor)** で表される：

$$
|\chi\rangle = \alpha|\uparrow\rangle + \beta|\downarrow\rangle = \begin{pmatrix} \alpha \\ \beta \end{pmatrix}, \quad |\alpha|^2 + |\beta|^2 = 1
$$

**任意方向のスピン固有状態**：方向 $\hat{n} = (\sin\theta\cos\varphi, \sin\theta\sin\varphi, \cos\theta)$ に対する $\hat{\mathbf{S}}\cdot\hat{n}$ の固有状態は：

$$
|\hat{n}, +\rangle = \begin{pmatrix} \cos(\theta/2) \\ e^{i\varphi}\sin(\theta/2) \end{pmatrix}, \quad
|\hat{n}, -\rangle = \begin{pmatrix} -e^{-i\varphi}\sin(\theta/2) \\ \cos(\theta/2) \end{pmatrix}
$$

### 6.2.5　スピンの回転

空間回転に対するスピン1/2の変換は $SU(2)$ 群で記述される。$\hat{n}$ 軸まわりの角度 $\phi$ の回転に対するスピン回転演算子は：

$$
\hat{D}(\hat{n}, \phi) = e^{-i\phi\,\hat{n}\cdot\boldsymbol{\sigma}/2} = \cos\frac{\phi}{2}\, I - i\sin\frac{\phi}{2}\, (\hat{n}\cdot\boldsymbol{\sigma})
$$

**重要な性質**：$\phi = 2\pi$ の回転で $\hat{D} = -I$。すなわちスピノールは $2\pi$ 回転で符号が反転し、$4\pi$ 回転で元に戻る。これはスピン1/2粒子（フェルミオン）に固有の性質であり、整数スピン粒子（ボソン）にはない。

---

## 6.3　スピン軌道相互作用 (Spin-Orbit Interaction, SOI)

### 6.3.1　物理的起源

電子が電場 $\mathbf{E}$ 中を速度 $\mathbf{v}$ で運動すると、電子の静止系では磁場が感じられる：

$$
\mathbf{B}_{\text{eff}} = -\frac{\mathbf{v} \times \mathbf{E}}{c^2}
$$

この有効磁場とスピン磁気モーメント $\boldsymbol{\mu}_s = -g_s\mu_B\hat{\mathbf{S}}/\hbar$ の相互作用が **スピン軌道相互作用** である。

### 6.3.2　水素原子型のSOI

中心力ポテンシャル $V(r)$ 中の電子に対して、$\mathbf{E} = -\nabla V = -(dV/dr)(\mathbf{r}/r)$ であり：

$$
\hat{H}_{\text{SOI}} = \frac{1}{2m_e^2c^2}\frac{1}{r}\frac{dV}{dr}\hat{\mathbf{L}}\cdot\hat{\mathbf{S}}
$$

因子 $1/2$ は **トーマス歳差 (Thomas precession)** による相対論的補正である（トーマス、1926）。

水素原子で $V(r) = -e^2/(4\pi\epsilon_0 r)$ の場合：

$$
\hat{H}_{\text{SOI}} = \frac{e^2}{8\pi\epsilon_0 m_e^2 c^2}\frac{1}{r^3}\hat{\mathbf{L}}\cdot\hat{\mathbf{S}}
$$

### 6.3.3　$\hat{\mathbf{L}}\cdot\hat{\mathbf{S}}$ の評価

全角運動量 $\hat{\mathbf{J}} = \hat{\mathbf{L}} + \hat{\mathbf{S}}$ を導入すると：

$$
\hat{\mathbf{J}}^2 = \hat{\mathbf{L}}^2 + 2\hat{\mathbf{L}}\cdot\hat{\mathbf{S}} + \hat{\mathbf{S}}^2
$$

したがって：

$$
\hat{\mathbf{L}}\cdot\hat{\mathbf{S}} = \frac{1}{2}\left(\hat{\mathbf{J}}^2 - \hat{\mathbf{L}}^2 - \hat{\mathbf{S}}^2\right)
$$

$|j, m_j, l, s\rangle$ 状態での期待値は：

$$
\langle \hat{\mathbf{L}}\cdot\hat{\mathbf{S}} \rangle = \frac{\hbar^2}{2}[j(j+1) - l(l+1) - s(s+1)]
$$

### 6.3.4　スピン軌道分裂のエネルギー準位

電子 ($s = 1/2$) の場合、$j = l \pm 1/2$ であり：

$$
\langle \hat{\mathbf{L}}\cdot\hat{\mathbf{S}} \rangle = \begin{cases} \dfrac{\hbar^2}{2}\, l & (j = l + \frac{1}{2}) \\[10pt] -\dfrac{\hbar^2}{2}\, (l+1) & (j = l - \frac{1}{2}) \end{cases}
$$

分裂幅は：

$$
\Delta E_{\text{SOI}} = E_{j=l+1/2} - E_{j=l-1/2} = \frac{\hbar^2}{2}(2l+1)\left\langle\frac{1}{2m_e^2c^2}\frac{1}{r}\frac{dV}{dr}\right\rangle
$$

<!-- 図の参照 -->
> **図6.1**：スピン軌道分裂の準位図 — $p$ 軌道 ($l=1$) の場合、$j = 3/2$ と $j = 1/2$ に分裂する。$d$ 軌道 ($l=2$) は $j = 5/2$ と $j = 3/2$ に分裂。  
> ![スピン軌道分裂の準位図](images/fig6_1_spin_orbit_splitting.png)

```
            l = 1 (p軌道)                    l = 2 (d軌道)
         ┌──────────────┐               ┌──────────────┐
         │              │               │              │
    ─────┤  SOI = 0     │          ─────┤  SOI = 0     │
         │              │               │              │
    ┌────┘              │          ┌────┘              │
    │                   │          │                   │
  ──┴── j = 3/2         │        ──┴── j = 5/2         │
         (4重縮退)       │               (6重縮退)       │
                        └────┐                        └────┐
                             │                             │
                           ──┴── j = 1/2                 ──┴── j = 3/2
                              (2重縮退)                     (4重縮退)
```

### 6.3.5　固体中のスピン軌道相互作用

結晶中では、SOIは以下の重要な現象を引き起こす：

**ラシュバ効果 (Rashba Effect)**：構造的反転対称性の破れに伴うSOI

$$
\hat{H}_{\text{Rashba}} = \alpha_R (\hat{\boldsymbol{\sigma}} \times \hat{\mathbf{p}}) \cdot \hat{z} = \alpha_R (\sigma_x p_y - \sigma_y p_x)
$$

**ドレッセルハウス効果 (Dresselhaus Effect)**：結晶の体積反転対称性の欠如に伴うSOI

$$
\hat{H}_{\text{Dresselhaus}} = \beta_D (\sigma_x p_x - \sigma_y p_y) \quad \text{(線形項)}
$$

これらはスピントロニクスにおけるスピン流の生成と制御に不可欠な相互作用である。

---

## 6.4　全角運動量の合成 (Addition of Angular Momenta)

### 6.4.1　問題の設定

2つの角運動量 $\hat{\mathbf{J}}_1$, $\hat{\mathbf{J}}_2$ の合成において、合成角運動量 $\hat{\mathbf{J}} = \hat{\mathbf{J}}_1 + \hat{\mathbf{J}}_2$ を考える。

**非結合基底 (uncoupled basis)**：$|j_1, m_1\rangle \otimes |j_2, m_2\rangle = |j_1, m_1; j_2, m_2\rangle$

**結合基底 (coupled basis)**：$|j, m; j_1, j_2\rangle$

$j$ の取り得る値は：

$$
j = |j_1 - j_2|, |j_1 - j_2| + 1, \dots, j_1 + j_2
$$

### 6.4.2　クレプシュ-ゴルダン係数

基底変換は **クレプシュ-ゴルダン (Clebsch-Gordan) 係数** で与えられる：

$$
|j, m\rangle = \sum_{m_1 + m_2 = m} \langle j_1, m_1; j_2, m_2 | j, m \rangle\; |j_1, m_1; j_2, m_2\rangle
$$

**計算例**：スピン軌道結合 $l = 1$, $s = 1/2$ の場合

$j = 3/2, m = 3/2$ 状態（最大磁気量子数）：

$$
|j=\tfrac{3}{2}, m=\tfrac{3}{2}\rangle = |l=1, m_l=1\rangle \otimes |s=\tfrac{1}{2}, m_s=+\tfrac{1}{2}\rangle = |1, 1; \tfrac{1}{2}, +\tfrac{1}{2}\rangle
$$

$\hat{J}_-$ を作用させて $m = 1/2$ 状態を構成する：

$$
|j=\tfrac{3}{2}, m=\tfrac{1}{2}\rangle = \sqrt{\frac{2}{3}}|1, 0; \tfrac{1}{2}, +\tfrac{1}{2}\rangle + \sqrt{\frac{1}{3}}|1, 1; \tfrac{1}{2}, -\tfrac{1}{2}\rangle
$$

直交する $j = 1/2, m = 1/2$ 状態は：

$$
|j=\tfrac{1}{2}, m=\tfrac{1}{2}\rangle = \sqrt{\frac{1}{3}}|1, 0; \tfrac{1}{2}, +\tfrac{1}{2}\rangle - \sqrt{\frac{2}{3}}|1, 1; \tfrac{1}{2}, -\tfrac{1}{2}\rangle
$$

### 6.4.3　次元の検算

非結合基底の次元：$(2j_1+1)(2j_2+1)$

結合基底の次元：$\sum_{j=|j_1-j_2|}^{j_1+j_2}(2j+1) = (2j_1+1)(2j_2+1)$ ← 一致 $\checkmark$

$l = 1, s = 1/2$ の場合：$3 \times 2 = 6 = 4 + 2$ ($j = 3/2$ の4状態 $+ j = 1/2$ の2状態)

---

## 6.5　ディラック方程式 (Dirac Equation)

### 6.5.1　クライン-ゴルドン方程式の問題点

特殊相対論のエネルギー-運動量関係 $E^2 = (pc)^2 + (m_e c^2)^2$ を量子化すると **クライン-ゴルドン方程式** が得られる：

$$
\left(\frac{1}{c^2}\frac{\partial^2}{\partial t^2} - \nabla^2 + \frac{m_e^2 c^2}{\hbar^2}\right)\phi = 0
$$

この方程式には負エネルギー解と負の確率密度の問題がある。

### 6.5.2　ディラックの着想

ディラック (P.A.M. Dirac, 1928) は、時間に対して1階の方程式を追求した：

$$
i\hbar\frac{\partial\psi}{\partial t} = \left(c\,\boldsymbol{\alpha}\cdot\hat{\mathbf{p}} + \beta m_e c^2\right)\psi
$$

この方程式がクライン-ゴルドン方程式と整合するための条件：

$$
\alpha_i\alpha_j + \alpha_j\alpha_i = 2\delta_{ij}I, \quad \alpha_i\beta + \beta\alpha_i = 0, \quad \beta^2 = I
$$

これらは反交換関係であり、$\alpha_i, \beta$ は通常の数では満たせない — **行列** でなければならない。最小の次元は $4 \times 4$ である。

### 6.5.3　ディラック行列の標準表現

**ディラック-パウリ表現 (Dirac-Pauli representation)**：

$$
\boldsymbol{\alpha} = \begin{pmatrix} 0 & \boldsymbol{\sigma} \\ \boldsymbol{\sigma} & 0 \end{pmatrix}, \quad
\beta = \begin{pmatrix} I & 0 \\ 0 & -I \end{pmatrix}
$$

ここで各要素は $2 \times 2$ 行列であり、$\boldsymbol{\sigma} = (\sigma_x, \sigma_y, \sigma_z)$ はパウリ行列。

**ガンマ行列 (Gamma matrices)**：共変的記法では $\gamma^\mu = (\gamma^0, \boldsymbol{\gamma})$ を定義する：

$$
\gamma^0 = \beta, \quad \gamma^i = \beta\alpha_i = \begin{pmatrix} 0 & \sigma_i \\ -\sigma_i & 0 \end{pmatrix}
$$

クリフォード代数：

$$
\{\gamma^\mu, \gamma^\nu\} = 2g^{\mu\nu}I_4
$$

ここで $g^{\mu\nu} = \text{diag}(+1, -1, -1, -1)$ はミンコフスキー計量。

### 6.5.4　共変形式のディラック方程式

$$
(i\hbar\gamma^\mu\partial_\mu - m_e c)\psi = 0
$$

フェインマンの slash 記法 $\not{a} = \gamma^\mu a_\mu$ を用いると：

$$
(i\hbar\not{\partial} - m_e c)\psi = 0
$$

### 6.5.5　ディラックスピノールの構造

ディラック方程式の解は **4成分スピノール** である：

$$
\psi = \begin{pmatrix} \psi_L \\ \psi_R \end{pmatrix}
$$

ここで $\psi_L, \psi_R$ はそれぞれ2成分の **ワイルスピノール (Weyl spinor)** である。

静止系での正エネルギー解（$E = +m_e c^2$）：

$$
\psi^{(1)} = \begin{pmatrix} 1 \\ 0 \\ 0 \\ 0 \end{pmatrix}e^{-im_ec^2t/\hbar}, \quad
\psi^{(2)} = \begin{pmatrix} 0 \\ 1 \\ 0 \\ 0 \end{pmatrix}e^{-im_ec^2t/\hbar}
$$

負エネルギー解（$E = -m_e c^2$）：

$$
\psi^{(3)} = \begin{pmatrix} 0 \\ 0 \\ 1 \\ 0 \end{pmatrix}e^{+im_ec^2t/\hbar}, \quad
\psi^{(4)} = \begin{pmatrix} 0 \\ 0 \\ 0 \\ 1 \end{pmatrix}e^{+im_ec^2t/\hbar}
$$

正エネルギー解の2つの自由度はスピンの上下に対応する。

### 6.5.6　スピンの自然な出現

ディラック方程式の非相対論的極限をとると（パウリ近似）、スピン軌道相互作用が自然に現れる：

$$
\hat{H} \approx \frac{\hat{p}^2}{2m_e} + V(r) - \frac{\hat{p}^4}{8m_e^3 c^2} + \frac{1}{2m_e^2 c^2}\frac{1}{r}\frac{dV}{dr}\hat{\mathbf{L}}\cdot\hat{\mathbf{S}} + \frac{\hbar^2}{8m_e^2 c^2}\nabla^2 V
$$

第3項は相対論的運動エネルギー補正、第4項がスピン軌道相互作用（6.3節で導入）、第5項はダーウィン項である。このように、**スピンは相対論的量子力学から必然的に出現する**。

> **図6.2**：ディラック方程式の構造 — 4成分スピノールとエネルギー準位
> ![ディラック方程式の構造](images/fig6_2_dirac_structure.png)

```
  エネルギー
    ↑
    │
  +mc²  ═══════════  正エネルギー帯（電子）
    │    ┌─ スピン↑ (ψ₁)
    │    └─ スピン↓ (ψ₂)
    │
    │    ← エネルギーギャップ 2mc² →
    │
  -mc²  ═══════════  負エネルギー帯（ディラックの海 → 陽電子）
    │    ┌─ スピン↑ (ψ₃)
    │    └─ スピン↓ (ψ₄)
    │
    
    4成分ディラックスピノール:
    ψ = (ψ_L)  = (ψ₁)    上2成分：大成分 (非相対論的極限で支配的)
        (ψ_R)    (ψ₂)    
                  (ψ₃)    下2成分：小成分 (v/c に比例)
                  (ψ₄)
```

---

**本章のまとめ**：

| 概念 | 数学的記述 |
|------|-----------|
| 角運動量の交換関係 | $[\hat{L}_i, \hat{L}_j] = i\hbar\epsilon_{ijk}\hat{L}_k$ |
| パウリ行列 | $\sigma_i\sigma_j = \delta_{ij} + i\epsilon_{ijk}\sigma_k$ |
| スピン1/2の状態 | 2成分スピノール $\|\chi\rangle = (\alpha, \beta)^T$ |
| SOI | $\hat{H}_{\text{SOI}} \propto \hat{\mathbf{L}}\cdot\hat{\mathbf{S}}$ |
| 角運動量の合成 | $j = \|j_1 - j_2\|, \dots, j_1 + j_2$ |
| ディラック方程式 | $(i\hbar\gamma^\mu\partial_\mu - mc)\psi = 0$ |
