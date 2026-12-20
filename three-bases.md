# 三个不同底数的 LPS 归约与计算

**结论和依赖。** 以 [OpenAI 的 `Cyclic.Global Shape.Local` 定理](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Cyclic/Global.lean#L38) 为已知输入，下面的论证排除任意指数、至多三个不同底数的 LPS 反例。同侧允许重复。外部定理的实现和接口已经核对，未在本机重编其依赖。本次的推论、局部估计以及计算没有做端到端 Lean 形式化。所有小数常量均为精确有理数。

与 Beal 猜想的区别是，合并后的项形如 $a x^k$，其中小系数 $a$ 未必是幂。直接调用 Beal 猜想不能得出本结论。这里沿用其 Lean 证明中四次根的构造，在素数处额外支付低阶质因子的代价。

## 1. 高度引理

设三个非零整数构成一个本原零和，即总和为零且整体互素，因而两两互素。令 $M$ 为三个绝对值的最大值。记

$$
 R=\prod_{1\le v_p(|T_1 T_2 T_3|)\le5}p .
$$

则在上述输入下有

$$
 \boxed{M<2^{114}R^{13}.}\tag{1}
$$


从两个绝对值最大的项中选一个奇数，其绝对值记为 $T$。两两互素保证可选，三角不等式保证 $T\ge M/2$。换总符号和次序写成 $X-Y=T$，$X,Y$ 为带符号的另两项。记 $H=\log M$。若 $H<60$ 已有 (1)。以下设 $H\ge60$。

### 1.1 所用的外部输入

固定版本为 [openai/math 25d68c07](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal)。在 `OAI.NumberTheory.Beal` 命名空间中，使用的证明项为

```lean
Cyclic.global_of_spectral @Spectral.inequality Cyclic.localBridge
```

可对照 [Main.lean](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Main.lean)、[谱不等式](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/SpectralBound/Inequality.lean#L21)、[整体推导](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Cyclic/Bridge.lean#L35) 和 [局部推导](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Cyclic/LocalEstimate.lean#L88)。该接口与同组论文里的绝对谱高度不等式不同。以下写出实际使用的特例，以便复核量词及常数。

取 `hex`，取三次本原单位根 $w$，$q=13/4$。给定有限个非零代数数对 $(a_j,b_j)$，所有 $x_j=a_j/b_j$ 落在有限集 $E$ 中，$0,\pm1\notin E$。要求固定 $w$ 的共轭保持 $E$，其他共轭后再取倒数也保持 $E$。所有复嵌入下要求

$$
 \log(|a_j|^{2/3}+|b_j|^{2/3})\le A.
$$

在每个 $p$ 的每个嵌入下用 $v(p)=1$，令 $P_j=\tfrac23\min(v(a_j),v(b_j))$。若 $P_j\le C_p$，且能按下节规则选取局部分数 $d_j$ 使 $g_p\le \operatorname{avg}_j(d_j+P_j)$，其中 $g_p,C_p$ 有有限支撑，又 $9+\sum C_p\log p\le A$，则

$$
 \sum g_p\log p \le
 A+\tfrac12\log3+
 \max\{0,\log(3|E|/2)+B(q)\},\tag{2}
$$


$$
 B(q)=2\log q+2\left(\frac{q\log q}{q-1}-\log(q-1)\right)-4.83 .
$$


### 1.2 局部规则及所需导数界

见 [Jets.lean](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Jets.lean)、[Cover.lean](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Cyclic/Cover.lean) 和 [Local.lean](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/Beal/Cyclic/Local.lean)。设 $e=[p=3]$。以下 $\partial$ 是任意从 $\overline{\mathbb Q}_p$ 到 $\mathbb C_p$ 的映射，满足

$$
 v(\partial(x+y)-\partial x-\partial y)\ge\min(v(x),v(y)),\quad
 v(\partial(xy)-x\partial y-y\partial x)\ge v(x)+v(y).
$$

所有导数下界均需对每个这样的映射成立。对 $v(x)=b$ 且 $v(\partial x)\ge b-D$ 称有损失上界 $D\ge0$。乘除时可取两因子损失上界的最大值。事实上除法可将商乘回分母再运用第二式。由 $1\cdot1=1$ 和加减可知整数的导数整，故整数单位的损失为 0，$p$ 自身损失至多 1。将非零整数写成 $p^a$ 乘单位并反复应用乘法规则，可知它的损失至多 1。又由乘法规则归纳有 $v(\partial(x^r)-r x^{r-1}\partial x)\ge r v(x)$。所以若 $x^r$ 的损失至多 $D$，则 $x$ 的损失至多 $D+v(r)$。

* 基本规则。若 $v(x)=b$，损失至多 $D$，可取
  $d=-e/2-\max(0,D-|b|/3)$。
* 接近符号的规则。记符号 $+$ 或 $-$ 代表 $\eta=1,-1$，$f_+=e/2,\ f_-=0$，
  $\sigma_+=\log(4/3)/4,\ \sigma_-=\log12/4$。
  若 $v(x-\eta)\ge m,\ v(\partial(x-\eta))\ge m-1,\ m>3e/2$，置
  $L=m-e/2-2f_\eta$。可选 $0\le d'\le c\le L,\ d'\le L-1$，得到

$$
 d=2f_\eta+
 \frac{2(\exp(-\sigma_\eta/2)\sqrt{q d'(2c-d')}-c)}{q-1}.
 \tag{3}
$$

这里 $d'$ 是参数，$d$ 是局部分数。实际只需这两种规则。

### 1.3 取四个点

取 $u^4=X,\ v_0^4=Y,\ i^2=-1$，令 $u_j=i^j u$，$0\le j<4$，并取

$$
 a_j=i(u_j+v_0),\quad b_j=u_j-v_0 .
$$

让 $E$ 同时包括两种 $i$ 符号下的比值，总数至多 8。它对共轭及取倒数都封闭。若出现 $0,\pm1$ 或零分母，则 $u_j/v_0$ 为四次单位根，与 $X\ne Y$ 矛盾。平行四边形恒等式和立方根的凹性给出

$$
 |a_j|^{2/3}+|b_j|^{2/3}
 \le 2(\sqrt{|X|}+\sqrt{|Y|})^{1/3}\le2^{4/3}M^{1/6}.
$$

取 $A=H/6+(4/3)\log2$。由于 $T$ 为奇数，$p=2$ 时 $u_j,v_0$ 恰有一个为单位。奇素数处若 $a_j,b_j$ 同时非单位，则 $u_j,v_0$ 都是非单位，与互素矛盾。因此 $P_j=0$，可以取全部 $C_p=0$ 且 $A\ge9$。

### 1.4 局部下界

令 $r=0.226,\ m=v_p(T)$，$l=[p\mid R]$。我们证明所有嵌入均可取

$$
 g_p=r m-[p=2]-\tfrac12[p=3]-\tfrac34 l.\tag{4}
$$


**情形 A，$m=0$。** 此时 $u_j+v_0,u_j-v_0$ 都是单位，由差四次方分解即可看出。两个四次根中至少一个是单位。若根的四次方的阶为 $b>0$，其导数阶至少为 $b/4-1-2[p=2]$。若 $b=0$，则至少为 $-2[p=2]$。因此两根的导数阶均不小于 $-2[p=2]-3l/4$。令 $y=v_0/(u_j-v_0)$，用单位分母相除可保留这一下界。现在用

$$
 x_j=i(1+2y).
$$

乘以 2 在二进处收回一阶，且 $v(\partial i)\ge-[p=2]$。故单位 $x_j$ 的损失至多 $[p=2]+3l/4$。基本规则即得 (4)。

**情形 B，$m>0$。** 此时 $p$ 为奇数，$u_j,v_0$ 都是单位。四个比值 $t=u_j/v_0$ 分别在模 $p$ 下接近 $1,-1,i,-i$，阶恰为 $m$。这是因为 $t^4-1=T/Y$，四根在剩余域中不同。对相应的根 $\eta_0$ 有

$$
 v(\partial(t-\eta_0))\ge m-1.
$$

确切地说，$T/Y$ 的损失至多 1，另外三个因子均为导数整的单位，除去即可。这里 $t$ 本身导数整由 $t^4=X/Y$ 和 $p\ne2$ 得到。

在靠近 $\pm1$ 的两个点，$x=i(t+1)/(t-1)$ 的阶为 $\pm m$，损失至多 1，各得 $-e/2-\max(0,1-m/3)$。在靠近 $i,-i$ 的两个点，$x$ 为单位，分别靠近 $1,-1$。从

$$
 \frac{i(t+1)}{t-1}-\frac{i(\eta_0+1)}{\eta_0-1}
 =\frac{-2i(t-\eta_0)}{(t-1)(\eta_0-1)}
$$

得知接近符号的规则所需导数界成立。这两个点也可以直接取基本分数 $-e/2$。

* 若 $m=1,2$，四点基本分数的均值至少为 $-e/2-(1-m/3)/2$。因为 $rm+(1-m/3)/2\le 3/4$，足够。
* 若 $p=3,\ m\ge3$，对正负两点分别取 $c=m-5/2,m-3/2$，都取 $d'=5c/6$。这些选择满足 (3) 的限制。除去 $2f_\eta$ 后，(3) 中每单位 $c$ 的分数分别大于 $0.635,0.269$。两个基本点各为 $-1/2$，合计正好由 $2f_+=1$ 抵消。四点均值至少为

$$
 \tfrac14\big[0.635(m-5/2)+0.269(m-3/2)\big]
 \ge0.226m-\tfrac12 .
$$

* 若 $p\ge5,\ m\ge6$，取 $c=m,\ d'=5m/6$。四点均值至少 $0.226m$。
* 若 $p\ge5,\ 3\le m\le5$，取 $c=m,\ d'=2m/3$。每单位 $c$ 的分数分别大于 $0.568,0.218$，故均值至少 $0.1965m$，损失小于 $3/4$。

这覆盖了所有素数，证明了 (4)。[check.py](check.py) 用有理数的八次方比较核实四个分数界。

### 1.5 汇总

两边应用 (2)，用 $|E|\le8$ 与 $\log T\ge H-\log2$，得到

$$
 (r-1/6)H
 \le (4/3+r+1)\log2 +\log3+
       \max(0,\log12+B(q)) +\tfrac34\log R.
$$

右侧常数项小于 $4.669$，而 $114(r-1/6)\log2>4.688$，$13(r-1/6)>3/4$。故 (1) 成立。常数的对数比较也由 [check.py](check.py) 的有理区间保证。

## 2. 变为三个底数的有限问题

设 $a x^k+b y^k=c z^k$，三系数为正，$a+b+c<k$，三个正底数两两不同。分别约去系数的总公因子和底数的总公因子。此时底数两两互素，因为若质数同时整除两个底数，则其 $k$ 次方整除第三项的系数，而 $2^k>k$。

设 $d=\gcd(a x^k,b y^k,c z^k)$。每个素数至少有两个底数为单位，故

$$
 d\mid D=\gcd(a,b)\gcd(a,c)\gcd(b,c).
$$

又 $D\mid abc$。将方程中的三项除以 $d$ 得到本原零和。当 $k\ge6$ 时 (1) 的 $R\mid\mathrm{rad}(abc)$，因为不整除 $abc$ 的质数不被 $d$ 除去，出现时阶至少为 $k$。令 $U=\max(x,y,z)$，于是

$$
 U^k<2^{114}D\,\mathrm{rad}(abc)^{13}
 \le2^{114}((k-1)/3)^{42}.\tag{5}
$$

同时最大底数的项必须由其余项抵消，故

$$
 U^k\le (a+b+c-1)(U-1)^k\le(k-2)(U-1)^k.\tag{6}
$$

对 $k\ge78$，(5) 迫使 $U<16$，与 (6) 矛盾。直接检查 $2^{114}77^{42}<3^{42}16^{78}$、$16^{78}>76\cdot15^{78}$。之后前一比较中 $(78/77)^{42}<16$，后一比较中 $77/76<16/15$，相应增长率比随 $k$ 增加而更有利。

对于 $k\le 4$，使用费马大定理即可。$k=5,6,7$ 中系数多重集 $(1,1,1)$ 用同一定理，$(1,1,2)$ 用 [Darmon–Merel 主定理第 1 项](https://www.math.mcgill.ca/darmon/pub/Articles/Research/18.Merel/paper.pdf)。奇指数可将负号放到底数中得到 $u^k+v^k=2w^k$，六次幂则用有符号的平方作底数、用三次幂。两底数情形无需上述输入，约去底数公因子后，较小底数对应的重数至少为 $2^k$。

## 3. 精确筛查 (5) 的其余部分

[sieve.cpp](sieve.cpp) 枚举 $6\le k\le77$，全部本原系数多重集以及所有不同的单项边。程序按严格小于号取 (5) 中第一个界减 1 的整数 $k$ 次根。若最大允许底数都无法通过 (6)，则更小的底数也无法通过。其余共有 125,109 个带符号情形，逐例上界最大为 5,666,731。

下面给出筛查完备性的理由。写带符号的方程 $a x^k+b y^k+c z^k=0$。

1. 对选取的每个互素模数 $q=p^e$，若 $x$ 为单位，可除以 $x^k$，逐个列出 $t=y/x\bmod q$，检查 $-c(z/x)^k$ 的像是否包含 $a+bt^k$。当 $p\mid y$ 时 $z$ 必为单位。若 $x$ 非单位，则 $y,z$ 必为单位，改用 $t=x/y$。这给出一个完整的候选直线并集，允许假阳性。
2. 对一条直线逐次更新二维整格的基。若原基为 $u,v$，新条件为 $\alpha m+\beta n=0\bmod q$，其中点为 $mu+nv$，则 $\alpha,\beta$ 至少有一个是单位，因为原行列式与 $q$ 互素。必要时交换基。若 $\alpha t+\beta=0\bmod q$，新基正是 $qu,v+tu$。其后只作交换、整倍数行变换，逐步断言行列式。浮点数只用于排列可选模数的尝试顺序。
3. 最终令 $D'=|\det(u,v)|$。由克拉默法则，$|n|\le U(|u_x|+|u_y|)/D'$，$|m|\le U(|v_x|+|v_y|)/D'$。当 $n=0$ 时，只需 $|m|=1$，因为 $\gcd(x,y)=1$。枚举矩形中的每个系数对，保留正方形内的点。
4. 第一轮先按 2 的幂取低位作必要条件，最终用 GMP 精确判定商为正整数和完全 $k$ 次幂，并检查所有底数约束。复核时循环置换未知数，改变直查阈值和模数乘积，并禁用低位过滤。两轮共用同一格算法，不能视为两份完全独立的实现。

[首轮](results/sieve.csv) 与 [复核](results/cross.csv) 分别检查 298,543,149 与 639,055,973 个筛后数对，均为零解。程序还找回了 $k=6,\ldots,18$ 的 13 个特意构造的测试恒等式。另有两种纯 Python 算法在更小的范围内交叉检查，见 [研究记录](README.md)。

## 4. 对更多底数能说什么

将一个极小零和分成三个非空块，记各块带符号和为 $S_i=g_i^k A_i$，其中 $g_i$ 是该块底数的最大公因子，所有底数整体互素。极小性保证 $A_i\ne0$。每个素数至少使一个 $g_i$ 为单位。因此 $\gcd_i |S_i|\mid\prod_i |A_i|$。对 $k\ge6$，同理可用 (1) 得到

$$
 \max_i |S_i| < 2^{114}\left|\prod_i A_i\right|
                          \mathrm{rad}(\prod_i A_i)^{13}.
$$

这个条件对每种三块划分都成立。但一个块里有不同的互素大底数时，$A_i$ 本身可能与最大幂同量级。此处失去了 (5) 所需的小系数控制。把四项简单合并为三项不能完成原猜想。
