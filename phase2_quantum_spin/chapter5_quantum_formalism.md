# 第5章　量子力学の基本形式 (Fundamental Formalism of Quantum Mechanics)

---

## 5.1　状態ベクトルとヒルベルト空間 (State Vectors and Hilbert Space)

### 5.1.1　古典力学から量子力学へ

古典力学では、粒子の状態は位相空間上の点 $(q, p)$ で完全に指定される。量子力学ではこの描像が根本的に変わり、系の状態は **ヒルベルト空間** $\mathcal{H}$ 上の **状態ベクトル** $|\psi\rangle$ によって記述される（Dirac, 1930; Sakurai, 2017）。

**公理1（状態の記述）**：量子力学的な系の状態は、複素ヒルベルト空間 $\mathcal{H}$ の規格化されたベクトル $|\psi\rangle$ で表される：

$$
\langle \psi | \psi \rangle = 1
$$

### 5.1.2　ディラック記法 (Dirac Notation)

ディラック (P.A.M. Dirac) は、量子力学の記述に極めて便利なブラ-ケット記法を導入した。

- **ケットベクトル (ket)**：$|\psi\rangle \in \mathcal{H}$ — 状態を表す
- **ブラベクトル (bra)**：$\langle \psi | \in \mathcal{H}^*$ — 双対空間の元
- **内積 (inner product)**：$\langle \phi | \psi \rangle \in \mathbb{C}$
- **外積 (outer product)**：$|\phi\rangle\langle\psi|$ — 演算子を形成

内積の性質として、以下が成り立つ：

$$
\langle \phi | \psi \rangle = \langle \psi | \phi \rangle^*
$$

### 5.1.3　重ね合わせの原理 (Superposition Principle)

量子力学の中心的原理として、$|\psi_1\rangle, |\psi_2\rangle \in \mathcal{H}$ ならば、任意の複素数 $c_1, c_2$ に対して：

$$
|\psi\rangle = c_1 |\psi_1\rangle + c_2 |\psi_2\rangle \in \mathcal{H}
$$

もまた許される状態である。これは古典物理学には存在しない、量子力学固有の特徴である。

### 5.1.4　完全性関係と基底展開

正規直交完全基底 $\{|n\rangle\}$ が与えられたとき、**完全性関係 (completeness relation)** が成立する：

$$
\sum_n |n\rangle\langle n| = \hat{I}
$$

連続基底（例えば位置基底 $|x\rangle$）の場合は：

$$
\int_{-\infty}^{\infty} |x\rangle\langle x|\, dx = \hat{I}
$$

任意の状態ベクトルはこの基底で展開できる：

$$
|\psi\rangle = \sum_n c_n |n\rangle, \quad c_n = \langle n | \psi \rangle
$$

ここで $|c_n|^2$ は、測定において状態 $|n\rangle$ が観測される確率を与える（**ボルンの確率規則**, Born, 1926）：

$$
P(n) = |c_n|^2 = |\langle n | \psi \rangle|^2
$$

### 5.1.5　位置表示と波動関数

位置基底 $|x\rangle$ を用いると、波動関数 $\psi(x)$ は状態ベクトルの位置表示として定義される：

$$
\psi(x) = \langle x | \psi \rangle
$$

規格化条件は：

$$
\int_{-\infty}^{\infty} |\psi(x)|^2\, dx = 1
$$

---

## 5.2　演算子と固有値 (Operators and Eigenvalues)

### 5.2.1　物理量と演算子

**公理2（オブザーバブル）**：すべての物理量（オブザーバブル）は、ヒルベルト空間上の **エルミート演算子** $\hat{A}$ に対応する。エルミート性は：

$$
\hat{A} = \hat{A}^\dagger \quad \Longleftrightarrow \quad \langle \phi | \hat{A} | \psi \rangle = \langle \psi | \hat{A} | \phi \rangle^*
$$

これにより固有値が実数となることが保証される。

### 5.2.2　固有値方程式

演算子 $\hat{A}$ の固有値方程式は：

$$
\hat{A} |a\rangle = a |a\rangle
$$

**エルミート演算子の重要な定理**：

1. **固有値は実数**：$a \in \mathbb{R}$
2. **異なる固有値に属する固有ベクトルは直交する**：$a \neq a'$ ならば $\langle a' | a \rangle = 0$
3. **固有ベクトルは完全系をなす**：$\sum_a |a\rangle\langle a| = \hat{I}$

**証明（固有値の実数性）**：

$$
\hat{A}|a\rangle = a|a\rangle \implies \langle a|\hat{A}|a\rangle = a\langle a|a\rangle
$$

エルミート性より $\langle a|\hat{A}|a\rangle = \langle a|\hat{A}^\dagger|a\rangle^* = \langle a|\hat{A}|a\rangle^*$ であるから：

$$
a = a^* \implies a \in \mathbb{R} \quad \blacksquare
$$

### 5.2.3　期待値と不確定性関係

オブザーバブル $\hat{A}$ の状態 $|\psi\rangle$ における **期待値** は：

$$
\langle \hat{A} \rangle = \langle \psi | \hat{A} | \psi \rangle
$$

**分散**（ゆらぎの二乗）は：

$$
(\Delta A)^2 = \langle (\hat{A} - \langle \hat{A} \rangle)^2 \rangle = \langle \hat{A}^2 \rangle - \langle \hat{A} \rangle^2
$$

### 5.2.4　正準交換関係とハイゼンベルクの不確定性原理

位置演算子 $\hat{x}$ と運動量演算子 $\hat{p}$ の間には **正準交換関係 (canonical commutation relation)** が成立する：

$$
[\hat{x}, \hat{p}] \equiv \hat{x}\hat{p} - \hat{p}\hat{x} = i\hbar
$$

**一般の不確定性関係**（Robertson, 1929）：任意の2つのオブザーバブル $\hat{A}, \hat{B}$ に対して：

$$
\Delta A \cdot \Delta B \geq \frac{1}{2} |\langle [\hat{A}, \hat{B}] \rangle|
$$

位置と運動量に適用すると、ハイゼンベルクの不確定性原理が得られる：

$$
\Delta x \cdot \Delta p \geq \frac{\hbar}{2}
$$

**導出**：コーシー・シュワルツの不等式から出発する。$|\alpha\rangle = (\hat{A} - \langle A \rangle)|\psi\rangle$, $|\beta\rangle = (\hat{B} - \langle B \rangle)|\psi\rangle$ とおくと：

$$
\langle\alpha|\alpha\rangle\langle\beta|\beta\rangle \geq |\langle\alpha|\beta\rangle|^2
$$

左辺 $= (\Delta A)^2 (\Delta B)^2$。右辺について $\langle\alpha|\beta\rangle = \frac{1}{2}\langle\{A',B'\}\rangle + \frac{1}{2}\langle[A',B']\rangle$ と分解し（$A' = \hat{A}-\langle A\rangle$ 等）、$|\langle\alpha|\beta\rangle|^2 \geq |\text{Im}\langle\alpha|\beta\rangle|^2 = \frac{1}{4}|\langle[A,B]\rangle|^2$ を得る。$\blacksquare$

### 5.2.5　位置表示における運動量演算子

位置表示において、運動量演算子は微分演算子として作用する：

$$
\hat{p} \to -i\hbar \frac{d}{dx}
$$

これは交換関係 $[\hat{x}, \hat{p}] = i\hbar$ から導出できる。位置表示で $\langle x|\hat{x}|\psi\rangle = x\psi(x)$ であり、$\langle x|[\hat{x},\hat{p}]|\psi\rangle = i\hbar\psi(x)$ を満たす $\hat{p}$ の表示が上式である。

---

## 5.3　シュレーディンガー方程式 (Schrödinger Equation)

### 5.3.1　時間発展の公理

**公理3（時間発展）**：状態ベクトルの時間発展は **シュレーディンガー方程式** に従う：

$$
i\hbar \frac{\partial}{\partial t} |\psi(t)\rangle = \hat{H} |\psi(t)\rangle
$$

ここで $\hat{H}$ は系の **ハミルトニアン** （エネルギー演算子）である。

### 5.3.2　時間発展演算子

$\hat{H}$ が時間に依存しない場合、形式的な解は：

$$
|\psi(t)\rangle = \hat{U}(t) |\psi(0)\rangle, \quad \hat{U}(t) = e^{-i\hat{H}t/\hbar}
$$

$\hat{U}(t)$ は **ユニタリ演算子** であり、$\hat{U}^\dagger\hat{U} = \hat{I}$ を満たす。これは確率の保存（規格化の不変性）を保証する：

$$
\langle\psi(t)|\psi(t)\rangle = \langle\psi(0)|\hat{U}^\dagger\hat{U}|\psi(0)\rangle = \langle\psi(0)|\psi(0)\rangle = 1
$$

### 5.3.3　定常状態とエネルギー固有値問題

時間に依存しないシュレーディンガー方程式（**定常状態方程式**）：

$$
\hat{H} |\phi_n\rangle = E_n |\phi_n\rangle
$$

この固有状態を用いると、一般の時間発展は：

$$
|\psi(t)\rangle = \sum_n c_n e^{-iE_n t/\hbar} |\phi_n\rangle, \quad c_n = \langle \phi_n | \psi(0) \rangle
$$

位置表示では、1粒子のハミルトニアンは：

$$
\hat{H} = -\frac{\hbar^2}{2m}\nabla^2 + V(\mathbf{r})
$$

であり、定常状態方程式は：

$$
\left[-\frac{\hbar^2}{2m}\nabla^2 + V(\mathbf{r})\right]\phi_n(\mathbf{r}) = E_n \phi_n(\mathbf{r})
$$

### 5.3.4　ハイゼンベルク描像 (Heisenberg Picture)

シュレーディンガー描像では状態が時間発展するが、等価な記述として **ハイゼンベルク描像** がある。ここでは状態は固定され、演算子が時間発展する：

$$
\hat{A}_H(t) = e^{i\hat{H}t/\hbar}\, \hat{A}_S\, e^{-i\hat{H}t/\hbar}
$$

**ハイゼンベルクの運動方程式**：

$$
\frac{d\hat{A}_H}{dt} = \frac{i}{\hbar}[\hat{H}, \hat{A}_H] + \left(\frac{\partial \hat{A}_S}{\partial t}\right)_H
$$

これは古典力学におけるポアソン括弧 $\{A, H\}$ との対応 $[\hat{A},\hat{B}]/(i\hbar) \leftrightarrow \{A,B\}$ を与える（**ディラックの量子化条件**）。

---

## 5.4　1次元ポテンシャル問題 (One-Dimensional Potential Problems)

### 5.4.1　無限井戸型ポテンシャル (Infinite Square Well)

最も基本的な量子力学問題として、幅 $L$ の無限井戸を考える：

$$
V(x) = \begin{cases} 0 & (0 < x < L) \\ \infty & (\text{otherwise}) \end{cases}
$$

定常状態方程式を解くと：

$$
\phi_n(x) = \sqrt{\frac{2}{L}}\sin\left(\frac{n\pi x}{L}\right), \quad E_n = \frac{n^2 \pi^2 \hbar^2}{2mL^2} \quad (n = 1, 2, 3, \dots)
$$

重要な特徴：
- エネルギーの **量子化**：$E_n \propto n^2$
- **零点エネルギー** $E_1 > 0$：不確定性原理の帰結

### 5.4.2　調和振動子 (Quantum Harmonic Oscillator)

ポテンシャル $V(x) = \frac{1}{2}m\omega^2 x^2$ に対するハミルトニアン：

$$
\hat{H} = \frac{\hat{p}^2}{2m} + \frac{1}{2}m\omega^2\hat{x}^2
$$

**昇降演算子法 (Ladder Operator Method)**（Dirac, 1930）：

$$
\hat{a} = \sqrt{\frac{m\omega}{2\hbar}}\left(\hat{x} + \frac{i\hat{p}}{m\omega}\right), \quad \hat{a}^\dagger = \sqrt{\frac{m\omega}{2\hbar}}\left(\hat{x} - \frac{i\hat{p}}{m\omega}\right)
$$

交換関係：

$$
[\hat{a}, \hat{a}^\dagger] = 1
$$

ハミルトニアンは以下のように書き直される：

$$
\hat{H} = \hbar\omega\left(\hat{a}^\dagger\hat{a} + \frac{1}{2}\right) = \hbar\omega\left(\hat{n} + \frac{1}{2}\right)
$$

ここで $\hat{n} = \hat{a}^\dagger\hat{a}$ は **数演算子 (number operator)** である。

**エネルギー固有値**：

$$
E_n = \hbar\omega\left(n + \frac{1}{2}\right), \quad n = 0, 1, 2, \dots
$$

**昇降演算子の作用**：

$$
\hat{a}^\dagger|n\rangle = \sqrt{n+1}\,|n+1\rangle, \quad \hat{a}|n\rangle = \sqrt{n}\,|n-1\rangle
$$

基底状態 $|0\rangle$ は $\hat{a}|0\rangle = 0$ で定義される。位置表示では：

$$
\phi_0(x) = \left(\frac{m\omega}{\pi\hbar}\right)^{1/4} \exp\left(-\frac{m\omega x^2}{2\hbar}\right)
$$

### 5.4.3　トンネル効果 (Quantum Tunneling)

高さ $V_0$、幅 $a$ のポテンシャル障壁に対して、粒子のエネルギー $E < V_0$ の場合でも透過確率が有限となる。これは古典力学では起こり得ない現象であり、**トンネル効果** と呼ばれる。

障壁内部での波動関数の減衰定数を $\kappa = \sqrt{2m(V_0 - E)}/\hbar$ とすると、透過係数 $T$ は（$\kappa a \gg 1$ の近似で）：

$$
T \approx \frac{16E(V_0 - E)}{V_0^2}\, e^{-2\kappa a}
$$

**接続条件 (Matching Conditions)** の導出：

障壁の境界 $x = 0, a$ において波動関数とその1階微分の連続性を要求する：

$$
\psi_I(0) = \psi_{II}(0), \quad \psi_I'(0) = \psi_{II}'(0)
$$

$$
\psi_{II}(a) = \psi_{III}(a), \quad \psi_{II}'(a) = \psi_{III}'(a)
$$

各領域の波動関数は：

$$
\psi_I = Ae^{ikx} + Be^{-ikx}, \quad \psi_{II} = Ce^{\kappa x} + De^{-\kappa x}, \quad \psi_{III} = Fe^{ikx}
$$

ここで $k = \sqrt{2mE}/\hbar$ である。4つの接続条件から $B, C, D, F$ を $A$ で表し、透過係数 $T = |F/A|^2$ を得る。

### 5.4.4　WKB近似 (Semiclassical Approximation)

一般のポテンシャルに対するトンネル透過率は、**WKB (Wentzel-Kramers-Brillouin) 近似** で評価できる：

$$
T \approx \exp\left(-\frac{2}{\hbar}\int_{x_1}^{x_2}\sqrt{2m(V(x) - E)}\, dx\right)
$$

ここで $x_1, x_2$ は古典的転回点 ($V(x_i) = E$) である。この結果は走査型トンネル顕微鏡 (STM) や $\alpha$ 崩壊の理論に直接応用される。

---

**本章のまとめ**：

| 概念 | 数学的対応 |
|------|-----------|
| 物理状態 | ヒルベルト空間のベクトル $\|\psi\rangle$ |
| オブザーバブル | エルミート演算子 $\hat{A} = \hat{A}^\dagger$ |
| 測定値 | 固有値 $a$ |
| 測定確率 | $\|c_n\|^2 = \|\langle n \| \psi\rangle\|^2$ |
| 時間発展 | $i\hbar\partial_t\|\psi\rangle = \hat{H}\|\psi\rangle$ |
| 不確定性原理 | $\Delta A \cdot \Delta B \geq \frac{1}{2}\|\langle[A,B]\rangle\|$ |
