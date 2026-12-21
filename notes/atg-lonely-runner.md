# Arithmetic Tensor Geometry と Lonely Runner の待ち時間

> **未査読の研究メモ**　[全体の案内](../README.md) · [Review guide](../REVIEW.md)

2026年12月21日　[前回のメモ](./schanuel-lonely-runner.md)

**結論**　摂動の向きを選ぶために何個の整数を調べればよいかについて、無限に多くの区間長で誤差の上界が得られた。一方、短時間に走者が実際に通る場所には、整数速度の線形関係がそのまま残る。ATG 本体の対角テンソルに対する不等式も試したが、下記の分解からは予想を証明できなかった。

## 1. 何が制御できればよいか

$n\ge2$、$v=(v_1,\ldots,v_n)$ を相異なる正の整数速度とする。静止した1人を含む総人数を $q=n+1$ とし、$\|x\|$ は最近整数までの距離とする。

$$
F_v(t)=\min_j\|tv_j\|,\qquad
M(v)=\max_{0\le t\le1}F_v(t),\qquad
\delta=(r-M(v))_+,\quad 0<r<1/2.
$$

前回と同じく $\alpha=e+\pi$、$\beta=(\alpha,\ldots,\alpha^n)$ とし、

$$
u_j(m)=\sin(2\pi m\alpha^j),\qquad
w(m)=v+u(m)/m,\qquad
T_m(r)=\inf\{t\ge0:F_{w(m)}(t)>r\}.
$$

$m$ は摂動を選ぶ正整数、$t$ は走る実時間である。この区別が重要になる。前回は $\liminf_m T_m(r)/m=\delta$ を示した。予想は $r=1/q$ で全ての $v$ について $\delta=0$ という主張になる。

### 原論文のどこを使ったか

- [OpenAI, Schanuel’s conjecture, 定理 1.1](https://github.com/openai/math/blob/main/preprints/Schanuels-conjecture-December-11-2026/build/main.tex#L149-L166) から $\alpha$ の超越性を得る。各 $m$ での $w(m)$ の代数的独立性は前回の §2 で示した。
- [Monodromy and algebraic relations among periods, 補題 2.2](https://github.com/openai/math/blob/main/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L447-L492) は、一変数の整数多項式が小さくなりすぎないスケールを与える。§3 で使う。これは ATG 関連論文の準備補題であり、証明は代数的数の分離に基づく。
- 同論文の [定理 6.1](https://github.com/openai/math/blob/main/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L2516-L2554) はガロア群などの作用で得る $2$ 進加群の指数と有理基底の高さを制御する。[命題 7.1](https://github.com/openai/math/blob/main/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L2778-L2844) は所定の条件を満たすフィルトレーションの平均消滅次数を扱う。前者の群作用を $t\mapsto tw(m)\bmod1$ と同一視する根拠はなく、後者に必要な消滅条件も、実数の円弧を避けるという不等式だけからは得られない。
- [Arithmetic tensor geometry, 定理 1.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L219-L259) のスペクトル汎関数については、§4 で有限時刻の被覆を対角テンソルにして直接適用した。

以下の待ち時間の評価と被覆への適用は、このメモでの計算である。

## 2. 短時間で残る整数関係

$h\in\mathbb Z^n$ が $h\cdot v=0$ を満たすとする。例えば $h=(v_2,-v_1,0,\ldots,0)$ が取れる。任意の $T>0$ について

$$
\left|\frac1T\int_0^T e^{2\pi i t h\cdot w(m)}\,dt-1\right|
\le\frac{\pi T}{m}\|h\|_1. \tag{1}
$$

実際 $|h\cdot w(m)|\le\|h\|_1/m$ と $|e^{ix}-1|\le |x|$ を使えばよい。従って $T=o(m)$ では、各固定された非零の関係に対する平均は $1$ に収束する。トーラス全体での一様平均は $0$ である。どれほど強い超越性の評価でも、この時間範囲で全トーラスへの一様分布を証明することはできない。

さらに正整数 $N$ と滑らかな周期関数 $f$ に対して

$$
\left|\frac1N\int_0^N f(tw(m))\,dt
 -\sum_{h\cdot v=0}\widehat f(h)\right|
\le \operatorname{Lip}_\infty(f)\frac{N}{2m}. \tag{2}
$$

右辺は $tw(m)$ を $tv$ に置き換える誤差である。$tv$ での積分は $h\cdot v$ が整数なので、フーリエ展開のうち $h\cdot v=0$ の項だけを残す。ここでリプシッツ定数は座標の最大距離に関して取る。

**帰結。** 非零周波数の全てを小さくする方法は使えない。目標の円弧に合わせた関数を選び、残る項の和が正になることを別途示す余地はある。§4 にその有限版を示す。

## 3. 摂動を選ぶ整数区間についての定量評価

正整数 $A,L$ に対して

$$
D(A,L)=\min_{A\le m<A+L}\frac{T_m(r)}m
$$

と置く。次の評価を得る。

**命題。** 任意の $0<\sigma<2/(2n-1)$ に対し、無限に多くの正整数 $L$ で、全ての整数 $A\ge L$ および全ての速度列 $v$ に対し

$$
0\le D(A,L)-\delta\le C_{n,r,\sigma}L^{-\sigma}. \tag{3}
$$

特に $\sigma=1/n$ が使える。これは区間内で最良の $m$ を選んだ場合の評価であり、全ての $L$ に対する評価ではない。良い $L$ が次にいつ現れるかの上限も与えない。

### 3.1. 多項式の分離から摂動の向きを選ぶ

まず $H>1$、$0<\gamma\le1$ が

$$
\|h\cdot\beta\|\ge\gamma
\quad(0<|h|_\infty\le H,\ h\in\mathbb Z^n) \tag{4}
$$

を満たすとする。次元定数 $C_n$ を十分大きく取り、$\rho=C_n/H$、$L=\lceil 2C_n/\gamma\rceil$ とする。任意の $y\in\mathbb R^n$ と整数 $A$ について

$$
A\le m<A+L,\qquad \max_j\|m\beta_j-y_j\|<\rho \tag{5}
$$

となる整数 $m$ が存在する。

**証明。** $R=L/2$ として格子とその双対を

$$
\Lambda=\{((k\beta-p)/\rho,k/R):k\in\mathbb Z,\ p\in\mathbb Z^n\},
\quad
\Lambda^*=\{(\rho h,R(l-h\cdot\beta)):h\in\mathbb Z^n,\ l\in\mathbb Z\}
$$

と書く。(4) より双対の非零点の最大ノルムは $C_n$ 以上である。実際、$|h|_\infty>H$ なら第1成分群、その他の場合は最後の成分で分かる。

$(-1,1)^{n+1}$ 内に台を持つ滑らかな非負関数 $\psi$ を積分が1になるように取る。双対の点の間隔から、最大ノルムが $[jC_n,(j+1)C_n)$ に入る点は高々 $(2j+3)^{n+1}$ 個である。$\widehat\psi$ は任意の多項式の逆数より速く減衰するため、十分大きな $C_n$ で $\sum_{\xi\in\Lambda^*\setminus\{0\}}|\widehat\psi(\xi)|<1$ となる。ポアソン和公式により $\sum_{\lambda\in\Lambda}\psi(\lambda-z)>0$ が任意の $z$ で成立する。$z=(y/\rho,(A+L/2)/R)$ で使うと (5) を得る。$\square$

### 3.2. 方向の誤差を待ち時間に換算する

$F_v(x)=M(v)$ となる $0<x<1$ を選び、$a_j=\{v_jx\}$、$d_j=\min(a_j,1-a_j)$ とする。以下では $H,L$ を十分大きく取る。狙う値 $b_j=\sin(2\pi y_j)$ を次のように定める。

- $d_j+\delta\le1/2$ なら、$a_j\le1/2$ の場合は $b_j=1$、それ以外では $b_j=-1$ とする。(5) の $m$ で $|u_j(m)-b_j|\le2\pi^2\rho^2$ となる。正弦の極値を使ったため誤差は二次である。
- $d_j+\delta>1/2$ なら $\delta>0$ で、$b_j=(1/2-a_j)/\delta\in(-1,1)$ とする。この場合は $|u_j(m)-b_j|\le2\pi\rho$ で十分である。

$e_0=4\pi^2\rho^2$、$t=\lceil m(\delta+e_0)\rceil+x$ とする。$s=t/m$ は $\delta+e_0\le s\le\delta+e_0+2/L$ を満たし、$tw_j(m)\equiv a_j+s u_j(m)\pmod 1$ である。

第1の場合、向きをそろえて測った座標は $d_j+s$ から高々 $2\pi^2\rho^2$ しかずれない（$s<1$）。$d_j+\delta\ge r$ なので $r$ を厳密に超え、上端も $1/2+e_0+2/L+2\pi^2\rho^2<1-r$ となる。第2の場合は中心 $1/2$ からのずれが $2\pi\rho+e_0+2/L<1/2-r$ となる。下界には $F_{w(m)}(t)\le M(v)+t/m$ を使って

$$
0\le D(A,L)-\delta\le 4\pi^2 C_n^2 H^{-2}+2/L. \tag{6}
$$

### 3.3. ATG 関連論文から得る範囲と、古典的な補強

$0<|h|_\infty\le H$ に対し、$p$ を $h\cdot\beta$ の最近整数とする。$P(X)=\sum_{j=1}^n h_jX^j-p$ は非零で、次数は高々 $n$、係数の最大絶対値は $C'_n H$ 以下である。ここでは $\alpha$ が固定されている。

**関連論文の補題 2.2 を適用。** 無限に多くの $K=2^k$ で

$$
H=\exp(K^{1/8})/C'_n,\qquad \gamma=\exp(-K^{7/8})
$$

が (4) を満たす。従って (6) はこれらに対応する $L$ で

$$
D(A,L)-\delta=O_{n,r}\big(\exp(-c(\log L)^{1/7})\big)
$$

を与える。ここまでが上記の分離補題をそのまま使った結果である。

**固定次数の補強。** [Poëls, On uniform polynomial approximation, §1](https://arxiv.org/pdf/2405.07219#page=1) にある Davenport–Schmidt の古典的な上界 $\widehat\omega_n(\alpha)\le 2n-1$ を使う。$\nu=2/\sigma>2n-1$ とする。一様指数の定義から、任意に大きい実数 $X$ で、次数が高々 $n$、係数の最大絶対値が $X$ 以下の全ての非零整数多項式に対して $|P(\alpha)|>X^{-\nu}$ となる。超越性により零となる場合はない。従って $H=X/C'_n$、$\gamma=X^{-\nu}$ を取れる。$L\asymp_n X^\nu$ を (6) に代入すれば (3) が従う。$\square$

**限界。** (3) は $\delta$ への近づき方を制御する。$\delta$ 自体がゼロであることは別途必要になる。実際、$v=(1,2),r=2/5$ では $M(v)=1/3$ で、同じ評価が正の値 $\delta=1/15$ への収束を与える。この例の $r$ は予想の閾値より高い。

## 4. ATG 本体のテンソル不等式を試す

### 4.1. 等号ケースを失わない有限化

$r=1/q$、$V=\max_j v_j$ とし、

$$
\eta=\frac1{4qV},\qquad r_0=r-\eta,\qquad
p>2qV^2\ \text{となる素数 }p
$$

を選ぶ。次が成り立つ。

$$
M(v)\ge r\quad\Longleftrightarrow\quad
\exists a\in\mathbb Z/p\mathbb Z,\quad F_v(a/p)>r_0. \tag{7}
$$

左から右へは最大点に最も近い格子点を取れば、誤差が $V/(2p)<\eta$ で済む。逆に $M(v)<r$ なら、最大点は傾き $+v_i$ と $-v_j$ の直線片の交点で、切片は整数である。従って $M(v)$ の分母は $2V$ 以下であり、$M(v)\le r-1/(2qV)=r-2\eta$ となる。これで (7) が従う。

### 4.2. 失敗する時刻を走者別に分解

$b=\lfloor p r_0\rfloor$、$X=(\mathbb Z/p\mathbb Z)\setminus\{0\}$ とする。走者 $j$ が目標を満たさない時刻の集合は

$$
B_j=\{a\in X:av_j\bmod p\in\{\pm1,\ldots,\pm b\}\}.
$$

$p>V$ なので $|B_j|=2b$ である。反例なら $X=\bigcup_j B_j$ であり、各 $a$ を失敗した走者の1人に割り当てることで $X=\bigsqcup_j C_j$、$C_j\subseteq B_j$ と分割できる。

平面上の相異なる2点以上からなる集合 $S$ を取り、全ての点で同じ時刻ラベルを共有する対角テンソルを作る。$Y\subseteq X$ に対し

$$
D_S(Y)=\sum_{a\in Y}\bigotimes_{z\in S}e_a^{(z)},\qquad
D_S(X)=\bigoplus_{j=1}^n D_S(C_j).
$$

ATG 定理 1.1 の正規化されたスペクトル汎関数 $\varphi_S$ は全点を使う対角テンソル上で $\varphi_S(D_S(Y))=|Y|$ となり、直和に対して加法的である。従って

$$
p-1=\sum_j |C_j|\le 2nb. \tag{8}
$$

この符号化では通常の和集合の上界と一致する。$p\to\infty$ で右辺と左辺の比は $2nr_0>1$ に近づく。テンソルを $k$ 乗して同じ分解を使っても、乗法性により $(p-1)^k\le(2nb)^k$ に戻る。直和は厳密なので、定理の実誤差・可除誤差をともにゼロにできる。定理の誤差に対する安定性を使ってもこの分解の値は既に確定している。

**どんな情報が失われるか。** $v=(1,2)$ では $q=3,p=29,r_0=7/24,b=8$ と取れる。実際の $B_1,B_2$ はそれぞれ16要素だが、$\pm9,\pm10$ の4時刻が残る。一方で、同じ大きさで符号反転にも閉じた2集合 $\{\pm1,\ldots,\pm8\}$ と $\{\pm7,\ldots,\pm14\}$ は $X$ 全体を覆う。後者は比較のための集合である。各集合が同じ区間を整数倍写像で引き戻したという制約を (8) は検出できない。

### 4.3. 整数倍という構造を残した式

$g(a)=\mathbf1_{\{\|a/p\|>r_0\}}$ と置き、$\widehat g(h)=p^{-1}\sum_a g(a)e^{-2\pi i ha/p}$ とする。フーリエ反転により、目標を同時に満たす時刻の割合は厳密に

$$
\frac1p\sum_{a\bmod p}\prod_j g(av_j)
=\left(1-\frac{2b+1}{p}\right)^n
+\sum_{\substack{h\in(\mathbb Z/p\mathbb Z)^n\setminus\{0\}\\h\cdot v\equiv0\pmod p}}\prod_j \widehat g(h_j). \tag{9}
$$

ここで $\widehat g(0)=1-(2b+1)/p$、$h\ne0$ では $\widehat g(h)=-\sin((2b+1)\pi h/p)/(p\sin(\pi h/p))$ である。符号が混在するため、右辺の第1項だけからは正値性を結論できない。

| 速度 $v$ | $p$ | 第1項 | 残る項の和 | 全体 |
|---|---:|---:|---:|---:|
| $(1,2)$ | 29 | $144/841$ | $-28/841$ | $4/29$ |
| $(1,2,3)$ | 73 | $64000/389017$ | $-42684/389017$ | $4/73$ |

(7) より、(9) が正となることが必要十分である。例えば、非零の関係を満たす項の和を第1項の負値より厳密に大きくできればよい。ここが今回のテンソル分解では届かなかった箇所である。

**確認範囲。** $\{1,\ldots,9\}$ の要素数2から5の部分集合372組で、区分線形関数の最大値と (7) による判定を有理数で照合した。表の2組では (9) の和も複素数で数値計算し、直接数えた個数との比に一致することを確認した。比較に使った有限検査は一般予想の証明には含めていない。
