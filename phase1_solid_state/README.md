# 固体物理の基礎：結晶構造・バンド理論・半導体物理・ヘテロ構造

---

## 目次

- [第1章　結晶構造と逆格子空間](#第1章結晶構造と逆格子空間)
  - [1.1 ブラベー格子と単位胞](#11-ブラベー格子と単位胞)
  - [1.2 閃亜鉛鉱構造](#12-閃亜鉛鉱構造)
  - [1.3 逆格子とブリルアンゾーン](#13-逆格子とブリルアンゾーン)
  - [1.4 X線回折](#14-x線回折)
- [第2章　バンド理論](#第2章バンド理論)
  - [2.1 自由電子モデル](#21-自由電子モデル)
  - [2.2 ブロッホの定理](#22-ブロッホの定理)
  - [2.3 バンドギャップ生成](#23-バンドギャップ生成)
  - [2.4 有効質量](#24-有効質量)
  - [2.5 状態密度](#25-状態密度)
  - [2.6 k·p理論](#26-kp理論)
- [第3章　半導体物理](#第3章半導体物理)
  - [3.1 フェルミ準位](#31-フェルミ準位)
  - [3.2 ドーピング](#32-ドーピング)
  - [3.3 pn接合](#33-pn接合)
  - [3.4 MOSFET](#34-mosfet)
  - [3.5 ムーアの法則の限界](#35-ムーアの法則の限界)
- [第4章　ヘテロ構造と量子井戸](#第4章ヘテロ構造と量子井戸)
  - [4.1 バンドオフセット分類](#41-バンドオフセット分類)
  - [4.2 量子閉じ込め](#42-量子閉じ込め)
  - [4.3 InAs/GaSb broken-gap構造](#43-inasgasb-broken-gap構造)
  - [4.4 MBE基礎](#44-mbe基礎)

---

## 第1章　結晶構造と逆格子空間

### 1.1 ブラベー格子と単位胞

固体物理学において、結晶（crystal）とは原子が空間的に周期的な配列をとる物質である。この周期構造を数学的に記述する基盤が**ブラベー格子**（Bravais lattice）である。

#### 格子の定義

ブラベー格子は、3本の基本並進ベクトル $\mathbf{a}_1, \mathbf{a}_2, \mathbf{a}_3$ によって生成される離散的な点の集合として定義される：

$$\mathbf{R} = n_1 \mathbf{a}_1 + n_2 \mathbf{a}_2 + n_3 \mathbf{a}_3, \quad n_1, n_2, n_3 \in \mathbb{Z}$$

ここで重要なのは、すべての格子点から見た環境が完全に同一であるという条件である。この条件を満たす格子は、3次元空間においてちょうど**14種類**存在し、7つの結晶系（crystal system）に分類される。

| 結晶系 | 格子パラメータの条件 | ブラベー格子の数 |
|--------|---------------------|-----------------|
| 立方晶（cubic） | $a = b = c$, $\alpha = \beta = \gamma = 90°$ | 3 (SC, BCC, FCC) |
| 正方晶（tetragonal） | $a = b \neq c$, $\alpha = \beta = \gamma = 90°$ | 2 |
| 斜方晶（orthorhombic） | $a \neq b \neq c$, $\alpha = \beta = \gamma = 90°$ | 4 |
| 六方晶（hexagonal） | $a = b \neq c$, $\alpha = \beta = 90°$, $\gamma = 120°$ | 1 |
| 三方晶（trigonal） | $a = b = c$, $\alpha = \beta = \gamma \neq 90°$ | 1 |
| 単斜晶（monoclinic） | $a \neq b \neq c$, $\alpha = \gamma = 90°$, $\beta \neq 90°$ | 2 |
| 三斜晶（triclinic） | $a \neq b \neq c$, $\alpha \neq \beta \neq \gamma$ | 1 |

#### 単位胞

**単位胞**（unit cell）は、格子の並進操作で空間を隙間なく埋め尽くすことのできる最小の領域である。単位胞には2つの重要な種類がある：

1. **原始単位胞**（primitive unit cell）：格子点を1つだけ含む最小体積の単位胞。体積は $V_{\text{prim}} = |\mathbf{a}_1 \cdot (\mathbf{a}_2 \times \mathbf{a}_3)|$ で与えられる。
2. **慣用単位胞**（conventional unit cell）：結晶の対称性をより明確に表すために選ばれた、原始単位胞より大きい単位胞。例えばFCC格子の慣用単位胞は立方体で、格子点を4つ含む。

もう1つの重要な原始単位胞が**ウィグナー・サイツ胞**（Wigner-Seitz cell）である。これは、ある格子点から最も近い格子点への垂直二等分面で囲まれた領域として定義される。ウィグナー・サイツ胞は格子の完全な対称性を保持するという利点がある。

#### 立方晶系の具体例

半導体物理で最も重要な立方晶系について、各格子の原始ベクトルを示す。

**FCC格子**（面心立方、face-centered cubic）の原始ベクトル：

$$\mathbf{a}_1 = \frac{a}{2}(\hat{y} + \hat{z}), \quad \mathbf{a}_2 = \frac{a}{2}(\hat{z} + \hat{x}), \quad \mathbf{a}_3 = \frac{a}{2}(\hat{x} + \hat{y})$$

ここで $a$ は慣用単位胞の格子定数（lattice constant）である。FCC原始単位胞の体積は $a^3/4$ である。

**BCC格子**（体心立方、body-centered cubic）の原始ベクトル：

$$\mathbf{a}_1 = \frac{a}{2}(-\hat{x} + \hat{y} + \hat{z}), \quad \mathbf{a}_2 = \frac{a}{2}(\hat{x} - \hat{y} + \hat{z}), \quad \mathbf{a}_3 = \frac{a}{2}(\hat{x} + \hat{y} - \hat{z})$$

### 1.2 閃亜鉛鉱構造

#### ダイヤモンド構造

ダイヤモンド構造（diamond structure）は、FCC格子に2原子基底を加えたものである。2つの原子はそれぞれ $(0, 0, 0)$ と $(a/4, a/4, a/4)$ に位置する。すなわち、FCC格子を体対角線方向に $a\sqrt{3}/4$ だけずらして重ね合わせた構造である。Si、Ge、Cがこの構造をとる。

各原子は4つの最近接原子と**正四面体配位**（tetrahedral coordination）を形成し、$sp^3$ 混成軌道による共有結合で結ばれている。

#### 閃亜鉛鉱構造

**閃亜鉛鉱構造**（zinc blende structure）は、ダイヤモンド構造の2つの副格子を異なる原子種で置き換えたものである。III-V族化合物半導体（GaAs, InAs, InSb, GaSbなど）およびII-VI族化合物（ZnS, CdTeなど）がこの構造をとる。

GaAsの場合：
- Ga原子：$(0, 0, 0)$ + FCC並進
- As原子：$(a/4, a/4, a/4)$ + FCC並進

閃亜鉛鉱構造はダイヤモンド構造と異なり**反転対称性を持たない**（noncentrosymmetric）。この対称性の破れは、圧電効果やバルクラシュバ効果などの物理現象に直結する。空間群は $F\bar{4}3m$（No. 216）である。

主要な半導体の格子定数：

| 物質 | 格子定数 $a$ (Å) | バンドギャップ $E_g$ (eV) at 300 K |
|------|------|------|
| Si | 5.431 | 1.12（間接） |
| Ge | 5.658 | 0.66（間接） |
| GaAs | 5.653 | 1.42（直接） |
| InAs | 6.058 | 0.354（直接） |
| GaSb | 6.096 | 0.726（直接） |
| InSb | 6.479 | 0.17（直接） |
| AlAs | 5.661 | 2.16（間接） |

GaAsとAlAsの格子定数がほぼ一致する（格子不整合率 $\sim 0.14\%$）ことは、AlGaAs/GaAsヘテロ構造の成長にとって極めて重要である。

### 1.3 逆格子とブリルアンゾーン

#### 逆格子の定義

実空間の格子（直接格子、direct lattice）に対して、**逆格子**（reciprocal lattice）は波数空間（$k$空間）における周期構造を記述する。逆格子ベクトル $\mathbf{G}$ は以下の条件を満たす：

$$e^{i\mathbf{G} \cdot \mathbf{R}} = 1 \quad \text{for all } \mathbf{R}$$

逆格子の基本ベクトルは、直接格子の基本ベクトルから以下のように構成される：

$$\mathbf{b}_1 = 2\pi \frac{\mathbf{a}_2 \times \mathbf{a}_3}{\mathbf{a}_1 \cdot (\mathbf{a}_2 \times \mathbf{a}_3)}, \quad \mathbf{b}_2 = 2\pi \frac{\mathbf{a}_3 \times \mathbf{a}_1}{\mathbf{a}_1 \cdot (\mathbf{a}_2 \times \mathbf{a}_3)}, \quad \mathbf{b}_3 = 2\pi \frac{\mathbf{a}_1 \times \mathbf{a}_2}{\mathbf{a}_1 \cdot (\mathbf{a}_2 \times \mathbf{a}_3)}$$

この定義から直ちに $\mathbf{a}_i \cdot \mathbf{b}_j = 2\pi \delta_{ij}$ が得られる。

重要な性質として、**FCC格子の逆格子はBCC格子**であり、**BCC格子の逆格子はFCC格子**である。

FCC格子の逆格子ベクトル（BCC）：

$$\mathbf{b}_1 = \frac{2\pi}{a}(-\hat{x} + \hat{y} + \hat{z}), \quad \mathbf{b}_2 = \frac{2\pi}{a}(\hat{x} - \hat{y} + \hat{z}), \quad \mathbf{b}_3 = \frac{2\pi}{a}(\hat{x} + \hat{y} - \hat{z})$$

#### ブリルアンゾーン

**第1ブリルアンゾーン**（first Brillouin zone）は、逆格子空間におけるウィグナー・サイツ胞である。これは、結晶中の電子のエネルギーバンド構造を議論する際の基本的な領域となる。

FCC格子（つまり閃亜鉛鉱構造を含む）の第1ブリルアンゾーンは**切頂八面体**（truncated octahedron）の形状をとる。高対称点は以下のように定義される：

| 記号 | 座標 $(2\pi/a)$ | 物理的意味 |
|------|----------------|-----------|
| $\Gamma$ | $(0, 0, 0)$ | ゾーン中心 |
| $X$ | $(1, 0, 0)$ | 正方形面の中心 |
| $L$ | $(1/2, 1/2, 1/2)$ | 六角形面の中心 |
| $K$ | $(3/4, 3/4, 0)$ | 辺の中点 |
| $W$ | $(1, 1/2, 0)$ | 頂点 |

GaAsのバンド構造では、$\Gamma$ 点で伝導帯の底と価電子帯の頂上が一致する（直接遷移型）。一方、Siでは価電子帯の頂上は $\Gamma$ 点にあるが、伝導帯の底は $\Delta$ 線上（$\Gamma$-$X$ 間の約85%の位置）にあるため間接遷移型となる。

![FCC格子の第1ブリルアンゾーン](images/brillouin_zone_fcc.png)

### 1.4 X線回折

#### ブラッグの法則

結晶構造の実験的決定には**X線回折**（X-ray diffraction）が用いられる。格子面間隔 $d$ の結晶面にX線（波長 $\lambda$）を入射角 $\theta$ で照射するとき、回折条件（ブラッグの法則、Bragg's law）は：

$$2d\sin\theta = n\lambda \quad (n = 1, 2, 3, \ldots)$$

これは等価的に、散乱ベクトル $\mathbf{\Delta k} = \mathbf{k}' - \mathbf{k}$ が逆格子ベクトルに等しいという**ラウエ条件**（Laue condition）と同値である：

$$\mathbf{\Delta k} = \mathbf{G}$$

#### 構造因子

回折強度は**構造因子**（structure factor）$S(\mathbf{G})$ の2乗に比例する：

$$S(\mathbf{G}) = \sum_{j} f_j \, e^{-i\mathbf{G} \cdot \mathbf{d}_j}$$

ここで $f_j$ は原子散乱因子（atomic form factor）、$\mathbf{d}_j$ は基底中の第 $j$ 原子の位置ベクトルである。

**FCC格子**の場合、基底原子の位置は $(0,0,0)$, $(a/2)(0,1,1)$, $(a/2)(1,0,1)$, $(a/2)(1,1,0)$ であるから、ミラー指数 $(hkl)$ に対して：

$$S_{hkl} = f \left[ 1 + e^{-i\pi(h+k)} + e^{-i\pi(k+l)} + e^{-i\pi(l+h)} \right]$$

この結果、**FCC格子の選択則**は「$h, k, l$ がすべて偶数またはすべて奇数のときのみ $S \neq 0$」となる。例えば (111), (200), (220) は許容されるが、(100), (110) は禁止される。

**閃亜鉛鉱構造**の場合、2種の原子（原子散乱因子 $f_A$, $f_B$）が $(0,0,0)$ と $(a/4)(1,1,1)$ に位置するため：

$$S_{hkl} = (f_A + f_B \, e^{-i\pi(h+k+l)/2}) \times S_{\text{FCC}}$$

$h + k + l = 4n + 2$ のとき $S \propto (f_A - f_B)$ となり、$f_A \neq f_B$（異種原子）の場合のみ弱い回折ピークが現れる。これにより閃亜鉛鉱構造をダイヤモンド構造と区別できる。

---

## 第2章　バンド理論

### 2.1 自由電子モデル

#### ゾンマーフェルトモデル

**自由電子モデル**（free electron model）は、金属中の伝導電子をポテンシャルの影響を受けない自由粒子として扱う最も単純なモデルである。ゾンマーフェルト（Sommerfeld）はドルーデモデルに量子力学とフェルミ・ディラック統計を導入した。

辺の長さ $L$ の立方体中に閉じ込められた電子の波動関数は、周期的境界条件のもとで平面波となる：

$$\psi_\mathbf{k}(\mathbf{r}) = \frac{1}{\sqrt{V}} e^{i\mathbf{k} \cdot \mathbf{r}}$$

エネルギー分散関係は：

$$E(\mathbf{k}) = \frac{\hbar^2 k^2}{2m_e} = \frac{\hbar^2}{2m_e}(k_x^2 + k_y^2 + k_z^2)$$

許容される波数ベクトルは $k_i = 2\pi n_i / L$（$n_i$ は整数）であり、$k$空間における状態の密度は（スピン自由度を含めて）$V/(2\pi)^3 \times 2$ である。

#### フェルミエネルギー

絶対零度（$T = 0$）において、$N$ 個の電子が最もエネルギーの低い状態から順に詰まる。最もエネルギーの高い占有状態のエネルギーが**フェルミエネルギー**（Fermi energy）$E_F$ である。3次元では：

$$E_F = \frac{\hbar^2}{2m_e}\left(\frac{3\pi^2 N}{V}\right)^{2/3}$$

この導出は以下の通りである。$k$空間でフェルミ球（半径 $k_F$）内の状態数が電子数に等しいという条件から：

$$N = 2 \times \frac{4\pi k_F^3 / 3}{(2\pi/L)^3} = \frac{V}{3\pi^2} k_F^3$$

よって $k_F = (3\pi^2 n)^{1/3}$（$n = N/V$ は電子密度）、$E_F = \hbar^2 k_F^2 / 2m_e$ が得られる。

有限温度では、占有確率は**フェルミ・ディラック分布関数**（Fermi-Dirac distribution）に従う：

$$f(E) = \frac{1}{e^{(E - \mu)/k_B T} + 1}$$

ここで $\mu$ は化学ポテンシャル（$T = 0$ で $\mu = E_F$）、$k_B$ はボルツマン定数である。

### 2.2 ブロッホの定理

#### 定理の内容

自由電子モデルは金属の多くの性質を定性的に説明するが、バンドギャップの存在を説明できない。結晶中の電子は格子と同じ周期性を持つポテンシャル $V(\mathbf{r}) = V(\mathbf{r} + \mathbf{R})$ の中を運動する。

**ブロッホの定理**（Bloch's theorem）は、このような周期ポテンシャル中のシュレーディンガー方程式：

$$\left[-\frac{\hbar^2}{2m_e}\nabla^2 + V(\mathbf{r})\right]\psi(\mathbf{r}) = E\psi(\mathbf{r})$$

の固有状態が以下の形をとることを主張する：

$$\psi_{n\mathbf{k}}(\mathbf{r}) = e^{i\mathbf{k} \cdot \mathbf{r}} u_{n\mathbf{k}}(\mathbf{r})$$

ここで $u_{n\mathbf{k}}(\mathbf{r})$ は格子と同じ周期性を持つ関数：$u_{n\mathbf{k}}(\mathbf{r} + \mathbf{R}) = u_{n\mathbf{k}}(\mathbf{r})$、$n$ はバンド指標、$\mathbf{k}$ は第1ブリルアンゾーン内の波数ベクトルである。

#### 証明の概略

証明は並進演算子 $\hat{T}_\mathbf{R}$ の性質に基づく。$\hat{T}_\mathbf{R} f(\mathbf{r}) = f(\mathbf{r} + \mathbf{R})$ と定義すると：

1. $V(\mathbf{r})$ の周期性から $[\hat{H}, \hat{T}_\mathbf{R}] = 0$（ハミルトニアンと並進演算子が交換する）
2. 異なる $\mathbf{R}$ に対する並進演算子同士も交換する：$[\hat{T}_{\mathbf{R}}, \hat{T}_{\mathbf{R}'}] = 0$
3. よって $\hat{H}$ と全ての $\hat{T}_\mathbf{R}$ の同時固有状態が存在する
4. $\hat{T}_\mathbf{R}$ の固有値は $e^{i\mathbf{k} \cdot \mathbf{R}}$ の形でなければならない（$\hat{T}_\mathbf{R} \hat{T}_{\mathbf{R}'} = \hat{T}_{\mathbf{R}+\mathbf{R}'}$ から）
5. $\psi(\mathbf{r} + \mathbf{R}) = e^{i\mathbf{k} \cdot \mathbf{R}} \psi(\mathbf{r})$ を満たす $\psi$ はブロッホ関数の形をとる

ブロッホの定理の物理的帰結として、$\mathbf{k}$ は**結晶運動量**（crystal momentum）$\hbar\mathbf{k}$ と関連付けられる。これは真の運動量ではないが、外力に対する電子の応答を記述する際に運動量と同様の役割を果たす。

### 2.3 バンドギャップ生成

#### 自由電子近似

**自由電子近似**（nearly free electron model）は、周期ポテンシャルを摂動として扱うことでバンドギャップの生成機構を理解する手法である。

自由電子の場合、$k$空間でのエネルギーは放物線 $E = \hbar^2 k^2 / 2m_e$ である。ブリルアンゾーンの境界（$k = \pm \pi / a$、1次元の場合）において、逆格子ベクトル $G = 2\pi/a$ だけ異なる2つの平面波 $e^{ikx}$ と $e^{i(k-G)x}$ は同じエネルギーを持つ（縮退する）。

弱い周期ポテンシャル $V(x) = \sum_G V_G e^{iGx}$ を摂動として導入すると、この縮退は解消される。ゾーン境界 $k = \pi/a$ における2準位系のハミルトニアンは：

$$H = \begin{pmatrix} E_k^{(0)} & V_G \\ V_G^* & E_{k-G}^{(0)} \end{pmatrix}$$

ゾーン境界では $E_k^{(0)} = E_{k-G}^{(0)}$ であるから、固有値は：

$$E_\pm = E_k^{(0)} \pm |V_G|$$

すなわち、**バンドギャップ** $E_g = 2|V_G|$ がゾーン境界に生じる。対応する固有状態は、2つの平面波の定在波的な重ね合わせとなる：

$$\psi_+ \propto \cos(\pi x / a) \quad (\text{結合状態、低エネルギー})$$
$$\psi_- \propto \sin(\pi x / a) \quad (\text{反結合状態、高エネルギー})$$

$|\psi_+|^2$ はイオンコアの位置にピークを持ち（ポテンシャルエネルギーが低い）、$|\psi_-|^2$ はイオン間にピークを持つ（ポテンシャルエネルギーが高い）。この電荷密度分布の差がバンドギャップの物理的起源である。

### 2.4 有効質量

結晶中の電子は、外部電場 $\mathbf{E}_{\text{ext}}$ に対してあたかも質量が変化したかのように応答する。この見かけの質量が**有効質量**（effective mass）である。

半古典的な運動方程式：

$$\hbar \frac{d\mathbf{k}}{dt} = \mathbf{F}_{\text{ext}}$$

と群速度 $\mathbf{v}_g = \frac{1}{\hbar} \nabla_\mathbf{k} E(\mathbf{k})$ から、加速度を計算すると：

$$\frac{dv_{g,i}}{dt} = \sum_j \frac{1}{\hbar^2} \frac{\partial^2 E}{\partial k_i \partial k_j} F_{\text{ext},j}$$

したがって、**有効質量テンソル**（effective mass tensor）は以下のように定義される：

$$\left(\frac{1}{m^*}\right)_{ij} = \frac{1}{\hbar^2} \frac{\partial^2 E}{\partial k_i \partial k_j}$$

等方的放物線バンド $E = \hbar^2 k^2 / 2m^*$ の場合、$m^*$ はスカラーとなる。

バンドの底（伝導帯の底）ではバンドの曲率が正であるため $m^* > 0$。バンドの頂上（価電子帯の頂上）では曲率が負であるため $m^* < 0$ となる。価電子帯の頂上付近の「空いた状態」は、正の電荷 $+e$ と正の有効質量を持つ準粒子**正孔**（hole）として記述するのが便利である。

主要な半導体の有効質量（$m_0$ 単位）：

| 物質 | $m_e^*$ (伝導帯) | $m_{hh}^*$ (重い正孔) | $m_{lh}^*$ (軽い正孔) |
|------|------|------|------|
| GaAs | 0.067 | 0.50 | 0.082 |
| InAs | 0.023 | 0.41 | 0.026 |
| Si | $m_l^* = 0.19$, $m_t^* = 0.92$ | 0.49 | 0.16 |

GaAsの伝導帯電子の有効質量が自由電子質量のわずか6.7%であることは、高い電子移動度の主因である。

### 2.5 状態密度

**状態密度**（density of states, DOS）$g(E)$ は、単位エネルギー幅あたりの状態数を表す。$g(E) dE$ はエネルギー $E$ から $E + dE$ の間にある電子状態の数である。

#### 3次元の状態密度

等方的放物線バンド $E = \hbar^2 k^2 / 2m^*$ に対して、3次元の状態密度は：

$$g_{3D}(E) = \frac{1}{2\pi^2}\left(\frac{2m^*}{\hbar^2}\right)^{3/2} \sqrt{E}$$

$E^{1/2}$ に比例する。

#### 次元による変化

量子閉じ込めにより系の有効次元が減少すると、状態密度の関数形は劇的に変化する：

- **2次元**（量子井戸）：$g_{2D}(E) = \frac{m^*}{\pi \hbar^2}$（エネルギーに依存しない階段関数的な振る舞い。各サブバンドごとに一定値）
- **1次元**（量子細線）：$g_{1D}(E) \propto E^{-1/2}$（ファン・ホーベ特異性、van Hove singularity）
- **0次元**（量子ドット）：$g_{0D}(E) = \delta(E - E_n)$（離散的なエネルギー準位、デルタ関数的）

この次元性の低下に伴うDOSの変化は、量子井戸レーザーの高効率性の物理的根拠である。2次元DOSではバンド端近傍の状態が集中し、反転分布の形成が容易になる。

### 2.6 k·p理論

#### 理論の枠組み

**k·p理論**（k·p perturbation theory）は、バンド端の近傍で有効的にバンド構造を記述する手法である。ブロッホ関数 $\psi_{n\mathbf{k}} = e^{i\mathbf{k}\cdot\mathbf{r}} u_{n\mathbf{k}}(\mathbf{r})$ をシュレーディンガー方程式に代入すると、$u_{n\mathbf{k}}$ に対する方程式は：

$$\left[\frac{p^2}{2m_0} + V(\mathbf{r}) + \frac{\hbar}{m_0}\mathbf{k} \cdot \mathbf{p} + \frac{\hbar^2 k^2}{2m_0}\right] u_{n\mathbf{k}} = E_{n\mathbf{k}} \, u_{n\mathbf{k}}$$

$\mathbf{k} = 0$（$\Gamma$ 点）を基準として、$\frac{\hbar}{m_0}\mathbf{k} \cdot \mathbf{p}$ の項を摂動として扱う。これが「k·p」の名前の由来である。

#### 2バンドモデルと有効質量

伝導帯と価電子帯の2バンドのみを考えると、2次摂動論から有効質量が以下のように表される：

$$\frac{1}{m^*} = \frac{1}{m_0} + \frac{2|\langle u_c | \hat{p} | u_v \rangle|^2}{m_0^2 E_g}$$

ここで $E_g$ はバンドギャップ、$\langle u_c | \hat{p} | u_v \rangle$ は伝導帯と価電子帯のブロッホ関数間の運動量行列要素である。バンドギャップが小さい半導体ほど有効質量が小さくなるという実験事実を自然に説明する。

#### ケインモデル

**ケインモデル**（Kane model）は、$\Gamma$ 点近傍の伝導帯（$\Gamma_6$）、重い正孔帯・軽い正孔帯（$\Gamma_8$）、スピン軌道分離帯（$\Gamma_7$）を含む8バンドモデルである。スピン軌道相互作用（spin-orbit interaction）$H_{\text{SO}} = \frac{\hbar}{4m_0^2 c^2}(\nabla V \times \mathbf{p}) \cdot \boldsymbol{\sigma}$ を含み、エネルギー分散は次の3次方程式で与えられる：

$$E(E - E_g)(E + \Delta_{\text{SO}}) = k^2 P^2 (E + \frac{2}{3}\Delta_{\text{SO}})$$

ここで $P = -i\frac{\hbar}{m_0}\langle s | p_x | x \rangle$ はケインの運動量行列要素、$\Delta_{\text{SO}}$ はスピン軌道分裂エネルギー（GaAsで $\Delta_{\text{SO}} = 0.34$ eV）である。

---

## 第3章　半導体物理

### 3.1 フェルミ準位

#### 真性半導体

**真性半導体**（intrinsic semiconductor）では、ドーピングなしの純粋な半導体中のキャリア濃度を考える。伝導帯の底 $E_c$ と価電子帯の頂上 $E_v$ として、$E_g = E_c - E_v$ がバンドギャップである。

伝導帯の電子濃度 $n$ と価電子帯の正孔濃度 $p$ は：

$$n = N_c \exp\left(-\frac{E_c - E_F}{k_B T}\right), \quad p = N_v \exp\left(-\frac{E_F - E_v}{k_B T}\right)$$

ここでボルツマン近似（$E_F$ がバンド端から数 $k_B T$ 以上離れている場合）を用いた。$N_c$ と $N_v$ は有効状態密度（effective density of states）：

$$N_c = 2\left(\frac{m_e^* k_B T}{2\pi\hbar^2}\right)^{3/2}, \quad N_v = 2\left(\frac{m_h^* k_B T}{2\pi\hbar^2}\right)^{3/2}$$

真性半導体では電荷中性条件 $n = p = n_i$ から：

$$n_i = \sqrt{N_c N_v} \exp\left(-\frac{E_g}{2k_B T}\right)$$

この**真性キャリア濃度**（intrinsic carrier concentration）は、室温（300 K）でSi: $n_i \approx 1.0 \times 10^{10}$ cm$^{-3}$, GaAs: $n_i \approx 2.1 \times 10^{6}$ cm$^{-3}$ である。

真性フェルミ準位 $E_i$ は $n = p$ から：

$$E_i = \frac{E_c + E_v}{2} + \frac{3}{4}k_B T \ln\left(\frac{m_h^*}{m_e^*}\right)$$

ほぼバンドギャップの中央に位置するが、有効質量の異方性による補正項がある。

#### 質量作用の法則

$n$ と $p$ の積は、フェルミ準位の位置に依存しない：

$$np = n_i^2 = N_c N_v \exp\left(-\frac{E_g}{k_B T}\right)$$

これは**質量作用の法則**（law of mass action）と呼ばれ、ドーピングされた半導体でも成り立つ（熱平衡状態において）。

### 3.2 ドーピング

#### ドナーとアクセプター

半導体の電気特性を制御するため、不純物原子を意図的に導入する過程が**ドーピング**（doping）である。

**n型ドーピング**：Siに対してV族元素（P, As, Sb）を導入する。5つの価電子のうち4つがSi-Si結合に使われ、残り1つが伝導帯に電子を供与する。このような不純物を**ドナー**（donor）と呼ぶ。ドナー準位のイオン化エネルギーは水素原子モデルから：

$$E_d = \frac{m_e^*}{m_0} \frac{1}{\varepsilon_r^2} \times 13.6 \text{ eV}$$

Siの場合 $m_e^* \approx 0.26 m_0$, $\varepsilon_r = 11.7$ であるから $E_d \approx 25$ meV。これは室温の熱エネルギー $k_B T \approx 26$ meV と同程度であり、室温ではドナーのほとんどがイオン化している（完全イオン化近似）。

**p型ドーピング**：III族元素（B, Al, Ga）を導入する。3つの価電子では結合が1つ不足し、価電子帯から電子を受け取る。この不純物を**アクセプター**（acceptor）と呼ぶ。

完全イオン化近似と電荷中性条件から：

$$n - p = N_D^+ - N_A^- \approx N_D - N_A$$

質量作用の法則 $np = n_i^2$ と連立すると：

- n型（$N_D \gg N_A, n_i$）：$n \approx N_D$, $p \approx n_i^2 / N_D$
- p型（$N_A \gg N_D, n_i$）：$p \approx N_A$, $n \approx n_i^2 / N_A$

### 3.3 pn接合

#### ビルトインポテンシャル

p型半導体とn型半導体を接合すると、キャリアの拡散と再結合により接合界面付近にキャリアが枯渇した**空乏層**（depletion region）が形成される。空乏層内の固定イオン化不純物が内蔵電界を生み出し、拡散電流と平衡する。

熱平衡時のフェルミ準位は接合を通じて一定であることから、**ビルトインポテンシャル**（built-in potential）$V_{bi}$ は：

$$V_{bi} = \frac{k_B T}{q} \ln\left(\frac{N_A N_D}{n_i^2}\right)$$

Si pn接合（$N_A = N_D = 10^{16}$ cm$^{-3}$, 300 K）では $V_{bi} \approx 0.72$ V。

#### 空乏層幅

空乏近似（depletion approximation：空乏層内は完全にキャリアが枯渇している）のもと、ポアソン方程式を解くと、空乏層幅 $W$ は：

$$W = \sqrt{\frac{2\varepsilon_s}{q}\left(\frac{1}{N_A} + \frac{1}{N_D}\right)(V_{bi} - V)}$$

ここで $V$ は外部印加電圧（順方向バイアスで正）、$\varepsilon_s$ は半導体の誘電率である。

#### 電流-電圧特性

理想的なpn接合のI-V特性は**ショックレーのダイオード方程式**（Shockley diode equation）で記述される：

$$I = I_0 \left[\exp\left(\frac{qV}{k_B T}\right) - 1\right]$$

逆方向飽和電流 $I_0$ は：

$$I_0 = qA\left(\frac{D_n n_i^2}{L_n N_A} + \frac{D_p n_i^2}{L_p N_D}\right)$$

ここで $A$ は接合面積、$D_n, D_p$ は電子・正孔の拡散定数、$L_n, L_p$ は少数キャリアの拡散長である。

### 3.4 MOSFET

**MOSFET**（Metal-Oxide-Semiconductor Field-Effect Transistor）は、現代のVLSI回路の基本素子である。

#### 基本構造と動作原理

n型MOSFET（nMOS）は、p型基板上にn$^+$ソースとn$^+$ドレインを形成し、チャネル領域上にゲート酸化膜（SiO$_2$）とゲート電極を設けた構造である。

![MOSFETの断面構造](images/mosfet_cross_section.png)

ゲート電圧 $V_G$ を印加すると、ゲート酸化膜を挟んだ電界がp型基板の表面に電子を誘起する。$V_G$ が**しきい値電圧**（threshold voltage）$V_T$ を超えると、表面に反転層（inversion layer）が形成され、ソース-ドレイン間に電流が流れる。

$$V_T = V_{FB} + 2\phi_F + \frac{\sqrt{2\varepsilon_s q N_A (2\phi_F)}}{C_{ox}}$$

ここで $V_{FB}$ はフラットバンド電圧、$\phi_F = (k_B T / q)\ln(N_A / n_i)$ はフェルミポテンシャル、$C_{ox} = \varepsilon_{ox} / t_{ox}$ は酸化膜容量である。

#### ドレイン電流

線形領域（$V_D < V_G - V_T$）：

$$I_D = \mu_n C_{ox} \frac{W}{L}\left[(V_G - V_T)V_D - \frac{V_D^2}{2}\right]$$

飽和領域（$V_D \geq V_G - V_T$）：

$$I_{D,\text{sat}} = \frac{1}{2}\mu_n C_{ox} \frac{W}{L}(V_G - V_T)^2$$

ここで $\mu_n$ は電子移動度、$W$ はゲート幅、$L$ はゲート長である。

#### サブスレッショルド特性

$V_G < V_T$ でもチャネルには弱い反転層が形成され、拡散電流が流れる。このサブスレッショルド領域での電流は：

$$I_D \propto \exp\left(\frac{qV_G}{nk_BT}\right)$$

**サブスレッショルド・スイング**（subthreshold swing, SS）は電流を1桁変化させるのに必要なゲート電圧変化であり：

$$SS = n \frac{k_BT}{q} \ln 10 \geq \frac{k_BT}{q}\ln 10 \approx 60 \text{ mV/dec} \quad (\text{at 300 K})$$

この60 mV/decという限界は、フェルミ・ディラック統計に基づく熱力学的な限界であり、従来型MOSFETでは突破できない。

### 3.5 ムーアの法則の限界

**ムーアの法則**（Moore's law）は、集積回路のトランジスタ数が約2年ごとに倍増するという経験則である（1965年、Gordon Moore）。これを実現してきたのが**デナードスケーリング**（Dennard scaling, 1974年）である：トランジスタの寸法を $\kappa$ 倍（$\kappa < 1$）に縮小すると、電圧も $\kappa$ 倍にすることで電界を一定に保ち、動作速度の向上と消費電力密度の維持が同時に達成される。

しかし、2005年頃からデナードスケーリングは破綻した。主な要因は：

1. **リーク電流**：ゲート長が短くなるとサブスレッショルドリーク電流が増大。SSの60 mV/dec限界により、$V_T$ を下げると指数関数的にリーク電流が増加する。
2. **ゲート酸化膜の限界**：$t_{ox}$ を1 nm以下に薄くするとトンネル電流が急増。これはhigh-k誘電体（HfO$_2$など）の導入で部分的に解決された。
3. **短チャネル効果**（short channel effect, SCE）：ゲート長が短くなるとソース-ドレイン間の電界がチャネルポテンシャルに影響し、$V_T$ の低下（DIBL: drain-induced barrier lowering）を引き起こす。
4. **配線遅延**：微細化に伴い配線の抵抗-容量（RC）遅延が支配的になる。

これらの課題に対する技術的対応として：
- **FinFET**（3次元ゲート構造）：ゲートのチャネル制御性を向上
- **GAA-FET**（Gate-All-Around）：さらにゲート制御を強化
- **SOI**（Silicon on Insulator）：寄生容量の低減
- **歪みSi**（strained Si）：キャリア移動度の向上

将来的には、トンネルFET（TFET、バンド間トンネルを利用しSSの60 mV/dec限界を突破）やスピントロニクスデバイスなど、新しい動作原理に基づくデバイスが期待されている。

---

## 第4章　ヘテロ構造と量子井戸

### 4.1 バンドオフセット分類

**ヘテロ構造**（heterostructure）とは、異なる半導体材料を接合した構造である。接合界面でのバンドの不連続（バンドオフセット、band offset）の配列により、3つの型に分類される。

#### アンダーソン則

2つの半導体A, Bの接合において、伝導帯オフセット $\Delta E_c$ は**アンダーソン則**（Anderson's rule, electron affinity rule）により近似的に与えられる：

$$\Delta E_c = \chi_A - \chi_B$$

ここで $\chi$ は電子親和力（electron affinity）である。価電子帯オフセットは：

$$\Delta E_v = (E_{g,B} - E_{g,A}) - \Delta E_c$$

ただし、アンダーソン則は界面双極子の効果を無視しているため、実験値からの乖離が大きい場合がある。

#### 3つの型

**Type I（Straddling型）**：狭ギャップ材料のバンドギャップが広ギャップ材料のバンドギャップ内に完全に収まる。電子と正孔が同じ層に閉じ込められる。

- 例：GaAs/AlGaAs、InGaAs/InP
- $\Delta E_c > 0$ かつ $\Delta E_v > 0$（狭ギャップ側から見て）
- 量子井戸レーザー、LED等に利用

**Type II（Staggered型）**：2つの材料のバンドギャップが互いにずれて重なる。電子と正孔が異なる層に閉じ込められる。

- 例：InAs/AlSb、GaAs/GaAsSb
- 電子と正孔が空間的に分離するため、間接遷移的な光学特性を示す

**Type III（Broken-gap型）**：一方の材料の伝導帯の底が他方の価電子帯の頂上よりも低い。バンドギャップの重なりがない。

- 例：InAs/GaSb
- 界面で電子-正孔のハイブリダイゼーションが生じる

![バンドオフセットの3分類](images/band_offset_types.png)

### 4.2 量子閉じ込め

#### 無限井戸ポテンシャル

厚さ $L$ の量子井戸（quantum well）中の電子は、井戸に垂直な方向（$z$方向とする）に閉じ込められる。最も単純なモデルとして、無限井戸ポテンシャル（infinite square well）を考える：

$$V(z) = \begin{cases} 0 & (0 < z < L) \\ \infty & (\text{それ以外}) \end{cases}$$

シュレーディンガー方程式の解は：

$$\psi_n(z) = \sqrt{\frac{2}{L}} \sin\left(\frac{n\pi z}{L}\right), \quad n = 1, 2, 3, \ldots$$

$$E_n = \frac{\hbar^2 \pi^2 n^2}{2m^* L^2}$$

エネルギーは量子数 $n$ の2乗に比例し、井戸幅 $L$ の2乗に反比例する。GaAs量子井戸（$m^* = 0.067 m_0$, $L = 10$ nm）の場合、基底状態エネルギー $E_1 \approx 56$ meV。

#### 有限井戸ポテンシャル

現実的には、井戸の深さ $V_0$ は有限である。有限井戸の場合、波動関数はバリア層にも染み出す（エバネッセント波）。

井戸内（$|z| < L/2$）：$\psi \propto \cos(k z)$ または $\sin(k z)$

バリア内（$|z| > L/2$）：$\psi \propto e^{-\kappa |z|}$

接続条件から、偶パリティ解に対して：

$$k\tan\left(\frac{kL}{2}\right) = \kappa$$

奇パリティ解に対して：

$$-k\cot\left(\frac{kL}{2}\right) = \kappa$$

ここで $k = \sqrt{2m_w^* E}/\hbar$、$\kappa = \sqrt{2m_b^*(V_0 - E)}/\hbar$（$m_w^*$, $m_b^*$ はそれぞれ井戸内・バリア内の有効質量）。これらは超越方程式であり、グラフ的または数値的に解く必要がある。

有限井戸では：(i) 準位の数が有限、(ii) エネルギーが無限井戸より低い、(iii) バリアへの染み出しにより実効的な井戸幅が広がる。

#### サブバンド構造

量子井戸中の電子の全エネルギーは、閉じ込め方向のエネルギー $E_n$ と面内方向の自由電子的なエネルギーの和である：

$$E_{n,\mathbf{k}_\parallel} = E_n + \frac{\hbar^2 k_\parallel^2}{2m^*}$$

ここで $\mathbf{k}_\parallel = (k_x, k_y)$ は面内波数ベクトルである。各 $n$ に対応するバンドを**サブバンド**（subband）と呼ぶ。状態密度は2.5節で述べた2次元の階段関数型になる。

### 4.3 InAs/GaSb broken-gap構造

InAs/GaSb系は、III-V族半導体ヘテロ構造の中で最も特異なバンドアラインメントを持つ。

#### バンドパラメータ

- InAs：$E_g = 0.354$ eV, $\chi = 4.90$ eV, $m_e^* = 0.023 m_0$
- GaSb：$E_g = 0.726$ eV, $\chi = 4.06$ eV, $m_e^* = 0.041 m_0$

InAsの伝導帯の底はGaSbの価電子帯の頂上よりも約150 meV低い。すなわち、Type III（broken-gap）のバンドアラインメントを形成する。

$$E_c(\text{InAs}) - E_v(\text{GaSb}) \approx -150 \text{ meV}$$

#### 物理的帰結

この特異なバンドアラインメントにより：

1. **界面での電荷移動**：InAs伝導帯の電子とGaSb価電子帯の正孔が界面で共存し、自発的な電荷移動が生じる。
2. **トポロジカル相**：InAs/GaSb量子井戸ではバンド反転が起こり、量子スピンホール効果（quantum spin Hall effect）が理論的に予測され、実験的にも観測されている。臨界層厚付近でバンドギャップが閉じ、トポロジカル絶縁体相が実現する。
3. **赤外線検出器**：バンドギャップを層厚で制御できるため、中赤外〜遠赤外領域の光検出器（Type-II superlattice detector）に応用される。HgCdTe検出器の代替として活発に研究されている。

InAs/GaSb超格子の有効バンドギャップは、各層の厚さを調整することで50 meV以下まで縮小でき、波長10 μm以上の長波長赤外線の検出が可能になる。

### 4.4 MBE基礎

**分子線エピタキシー**（Molecular Beam Epitaxy, MBE）は、超高真空（UHV: $< 10^{-10}$ Torr）中で基板上に原子層レベルの精度で薄膜を成長させる技術である。

#### 基本原理

1. **原料の蒸発**：固体原料（Ga, In, As, Sb等）を個別のエフュージョンセル（Knudsen cell）で加熱し、分子線（molecular beam）として放出する。
2. **基板への到達**：超高真空のため分子の平均自由行程が成長チャンバーの寸法より十分長く、分子線は散乱されずに基板に到達する。
3. **表面での反応**：基板温度を適切に制御（GaAsの場合580-620°C）することで、原子が表面をマイグレーション（表面拡散）し、エピタキシャルに結晶成長する。
4. **シャッター制御**：各セルの前に機械的シャッターを設け、開閉により原子フラックスを切り替える。シャッター応答時間は約0.1秒であり、これが組成変調の時間分解能を決定する。

#### RHEED

MBEの最大の特長の一つが、成長中のin-situ観察が可能なことである。**RHEED**（Reflection High-Energy Electron Diffraction）では、低角度で入射した高速電子線の回折パターンから表面の結晶性と平坦性をリアルタイムでモニターする。

RHEED振動（RHEED oscillation）は、1単原子層の成長周期に対応する鏡面反射強度の振動である。振動の1周期が正確に1単分子層（monolayer, ML）の成長に対応するため、成長速度と膜厚を原子層精度で制御できる。GaAsの場合、1 MLの厚さは $a/2 \approx 2.83$ Åである。

#### III-V族MBE成長の特徴

GaAs系MBEでは、V族元素（As）は常に過剰供給され、成長速度はIII族元素（Ga）のフラックスで決定される。これは以下の理由による：

- As$_2$（またはAs$_4$）分子はGaと結合しない限り基板から再蒸発する（sticking coefficient $\approx 0$ for excess As）
- Gaは基板温度 $< 650°C$ では再蒸発しない（sticking coefficient $\approx 1$）

したがって、Gaフラックスのみで成長速度が決まり、化学量論比が自動的に保たれる。典型的な成長速度は0.5〜1.0 μm/hour（約1 ML/s）である。

MBEで成長されたInAs/GaSb超格子やGaAs/AlGaAs量子井戸は、界面の急峻性が原子層レベルであり、量子閉じ込め効果を利用したデバイスの作製に不可欠な技術である。

---

*本書の内容は、Kittel, Ashcroft & Mermin, Sze, Daviesの標準的教科書に基づく。詳細な参考文献リストは [references.md](references.md) を参照のこと。*
