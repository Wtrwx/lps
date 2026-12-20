# 引理　固定指数的两对幂等和

设 $k\ge5$ 固定，$a^k+b^k=c^k+d_1^k$ 为非平凡正整数解。记 $s$ 为两组底数和的平均，$t$ 为其差的绝对值的一半，$H$ 为四个底数的跨度。则

$$
 \boxed{\log(s/H)\le\tfrac32\sqrt{\log s\log t}+O_k((\log s)^{2/3}).}
$$

以下不用 Vojta 或 ATG。常数依赖于指数。这只排除接近对角线的一部分解。

**换元。** 令 $d=k-1,\ C=(d^2-1)/(3d)$。由严格凸性及奇偶性，$t$ 是正整数。排序为 $a+b=s-t,\ c+d_1=s+t,\ a\ge b,\ c\ge d_1$。令

$$
 S=s/t,\quad u=(a-b)/t>v=(c-d_1)/t\ge0,\quad Q=(u-v)^2,\quad
 W=u^2-v^2,\quad Z=u^2+v^2,\quad
 m=(W-4S/d)/(2C),\quad X=m^2 .
$$

置 $h=m/S,\ z=Z/S^2,\ r=W/S=4/d+2Ch,\ \sigma=S^{-2}$。原方程等价于

$$
 \sum_{\substack{0\le 2j\le k,\ 0\le i\le k-2j,\ 0\le l\le j\\i+l\ {\rm odd}}}
 \frac{\binom k{2j}\binom{k-2j}i(-1)^i\binom jl}{k\,2^j}
 z^{j-l}r^l\sigma^{(i+l-1)/2}=0.  \tag{A}
$$

这是将两组 $S-1\pm u,S+1\pm v$ 展开后除以 $4k S^{k-1}$。

只须考虑 $H/s\to0$。此时 $t\le H,\ S\to\infty,\ z\to0$。因 $r\le S z$，(A) 中 $l\ge1$ 各项除了 $j=l=1,i=0$ 外均为 $o(r)$。所以 $r\to4/d$，从而 $z\gg1/S$。在 $h=z=\sigma=0$ 时 (A) 关于 $z$ 的导数为 $(1-d^2)/6$。局部反解为

$$
 z=h+\alpha h^2+\gamma\sigma+\beta h^3+\delta h\sigma+
 O_k(h^4+h^2\sigma+\sigma^2),
$$


$$
 \alpha=(d^2-4)/30,\quad\gamma=\frac{8(d-3)(2d+1)}{15d^2},
 \quad\beta=\frac{(d^2-4)(4d^2-1)}{6300},\quad
 \delta=\frac{(d^2-4)(2d+1)(106d+87)}{1575d^2}.
$$

代入检验见 [power_check.py](power_check.py)。于是 $h\sim z,\ m\gg1,\ Q\asymp S/m$。令

$$
 E=Z-mS-\alpha X-\gamma .
$$

因 $\beta,\delta>0$，$E\sim m(\beta m^2+\delta)/S\asymp X/Q$。而 $t^2 Q,\ c_k t^4X,\ c_k t^4E$ 为整数，$c_k$ 为固定正整数。所以 $X\gg Q/t^4$。

写 $V=\log s,\ T=\log t,\ R=\log Q,\ K=\log X$。由 $W\sim4S/d,\ u+v\le2H/t$，有

$$
 \log(s/H)\le R/2+O_k(1),\quad K=2(V-T-R)+O_k(1),\quad K\ge R-4T-O_k(1).
$$

若 $K<R/2$，则 $R\le8T+O_k(1)$，结合 $R\le V+O_k(1)$ 已足够。以下 $K\ge R/2$。

**解析分支。** 置 $w=1/Q,\ x=1/X,\ L=Qh,\ y=E/X$。将 $\sigma=h^2x$ 代入解析反解，于是
$y=(z-h)/h^2-\alpha-\gamma x=(\beta+\delta x)h+O_k(h^2)$
在原点解析。又 $W^2=Q(2Z-Q)$ 给出

$$
 (4/d+2CwL)^2=2L+2wL^2(\alpha+\gamma x+y)-xL^2 .\tag{B}
$$

由 $L\asymp1,\ x\to0$，有 $L\to8/d^2$，(B) 可解析反解。于是

$$
 E=XF(Q)+G(Q)+J(Q)/X+O_k(1/(QX^2))
$$

其中前三个函数是 $y$ 关于 $x$ 的前三个系数，均为 $O_k(1/Q)$。记
$J(Q)=j_0/Q+O_k(Q^{-2})$，则 $j_0>0$，因为 $w$ 的系数为
$(\beta+\delta x)(1-\sqrt{1-16x/d^2})/x$。
所有泰勒系数均为有理数，其总次数为 $i$ 时大小和公分母至多 $\exp(O_k(i+1))$。对 (A) 用[整系数缩放](quintic-uniform.md)第 1 节，除以 $h^2$ 只移动两阶。也可把 $z=h+h^2(\alpha+\gamma x+y)$ 直接代回 (A)，约去 $h^2$，同 (B) 一起使用该缩放。

**两个正测度。** 以 $q=\sqrt Q/2,\ \rho=\tanh(\operatorname{artanh}(1/q)/d)$，取从实数 $Q>4$ 延拓的分支。记 $R_0=q\rho,\ h_0=2(R_0-1/d)/C$。则

$$
 F(Q)=2\rho^2/h_0^2-1/h_0-\alpha .\tag{C}
$$

确实，固定 $Q$，令 $\rho'=(u+v)/(2S)$。将原式先按两边对应项作差，得

$$
 (q-1)(1+\rho')^d-(q+1)(1-\rho')^d+
 \sum_{\substack{l\ge3\ {\rm odd}\\l\le k}}\frac{\binom kl}{k S^{l-1}}
 \big[(q-1)^l(1+\rho')^{k-l}-(q+1)^l(1-\rho')^{k-l}\big]=0. \tag{D}
$$

在 $x=0$ 即 $S^{-2}=0$ 的小分支上 $\rho'=\rho$，且 $W/S=4q\rho'$，$Z/S^2=2(\rho')^2+2q^2/S^2$。这证明 (C)。

在割平面 $\mathbb C\setminus[0,4]$ 上，$\operatorname{artanh}(1/q)$ 的虚部绝对值小于 $\pi/2$，改变平方根的符号只使 $\rho$ 变号。$R_0,\rho^2$ 均单值。分母 $h_0$ 在有限割平面没有零点。事实上

$$
 \frac{R_0-1/d}{v_0}=\frac{\rho\coth(d\operatorname{artanh}\rho)-1/d}{\rho^2},
 \qquad v_0=\rho^2
$$

是 $v_0$ 的有理函数，极点为 $v_j=-\tan^2(j\pi/d),\ 1\le j<d/2$，留数 $2(1-v_j)/d>0$。由二项展开或求导可验，常数部分在偶数 $d$ 时为 $1/d$，奇数时为零。这样的部分分式在非实点虚部非零，在 $v_0>v_1$ 为正。若 $v_0$ 为负实数，则 $\rho$ 纯虚，$|v_0|\le\tan^2(\pi/(2d))$。这也证明割线两侧无额外极点，两端有界。

上边界取 $0<q<1,\ a_0=\operatorname{artanh}q,\ \rho=\tanh((a_0-i\pi/2)/d)$。显然 $\Im R_0<0$。下面验证 $\Im F<0$。设 $\xi=1/d,\ c=(1-\xi^2)/3,\ A=d\Re\rho,\ B=d^2|\rho|^2$，由 (C) 等价于

$$
 1+(q^2-2c)B+2(c/q-q)A>0 .
$$

乘以 $12\xi^2\sinh a_0\cosh^2a_0(\cosh(2\xi a_0)+\cos(\pi\xi))$。所得函数在 $a_0^n/n!$ 处的奇数阶系数是

$$
 \tfrac12(U_n(\xi)+U_n(-\xi))+
 \big[(\xi^2-1)3^n+11+\xi^2\big]\cos(\pi\xi),
$$


$$
 U_n(x)=(1-x)^2(1-2x)(3+2x)^n+
          (-11+5x^2+12x-6x^3)(1+2x)^n .
$$

偶数阶全为零。[power_check.py](power_check.py) 中的 `odd` 用有理多项式逐一证明 $n=1,3,5,7$ 的系数为正。方法是对余弦取交错级数的下界或上界，除以 $\xi^2$ 后把负项用 $\xi^2\le1/16$ 控制，正的非常数项舍去。所用的 $\pi$ 区间由 Machin 公式核验。

将系数除以 $3^n$，只保留 $U_n$ 中第一部分及 $(\xi^2-1)\cos(\pi\xi)$，记为主部。同一程序验证 $n=9$ 的主部大于 $1.9\xi^2$。对 $n\ge9$，主部逐阶不减，因为

$$
 2n\operatorname{artanh}(2\xi/3)
 \ge12\xi>4\operatorname{artanh}\xi+2\operatorname{artanh}(2\xi).
$$

最后一步用 $\operatorname{artanh}v\le v/(1-v^2)$。余下部分由 $\cos(\pi\xi)\ge1-5\xi^2$ 及 $(1\pm2\xi)^n$ 在零处的一阶 Taylor 余项，得下界

$$
 -\xi^2\left(55/3^n+\tfrac{176}9\binom n2/2^n\right)>-1.5\xi^2.
$$

其中奇次项与 $12\xi-6\xi^3$ 相乘贡献非负。因此 (C) 的符号成立。

沿割线作 Cauchy 积分，得 $F$ 和 $R_0-1/d$ 均为在 $[0,4]$ 上处处有支撑的正测度的 Cauchy 变换。又 $R_0(0)=0,\ R_0=O(\sqrt Q)$ 于零附近，所以 $R_0/Q$ 也是这种变换，其测度由 $R_0-1/d$ 的测度除以积分变量得到。

**相邻逼近的约束。** 用 [quintic.md](quintic.md) 第 5 节的首一 $P_j$、多项式部分 $B_j,C_j$ 和余项 $\mathcal R_j$。矩阵子式估计见 [quintic-uniform.md](quintic-uniform.md) 第 2 节。记 $a_j>0,b_j$ 分别为 $P_j F-B_j$ 的 $Q^{-j-1}$ 系数和 $P_jG-C_j$ 的 $Q^{-1}$ 系数。相邻行列式为 $-a_{j-1}$。对 $j=n,n-1$，下文把 $\exp(O_k((n+1)^2))$ 简写为 $D$，每次可以扩大常数。这些数及多项式系数大小、公分母和非零数的倒数均至多为 $D$，因为首一化只除以一个非零整数子式，$a_j$ 是两个相邻子式的比值。收敛级数的尾和也以 $D$ 乘首个允许幂次控制。

取 $n=\lfloor K/R+1/2\rfloor\ge1$。证明

$$
                    R\le(4n+8)T+O_k((n+1)^2). \tag{E}
$$

若不成立，取序列使 $(R-(4n+8)T)/(n+1)^2\to+\infty$。特别地 $D=Q^{o(1)}$。由 (16) 所用的三项估计

$$
 |\mathcal R_n|\le D(XQ^{-n-1}+Q^{-1}+Q^{n-1}/X)\le3D Q^{-1/2}.
$$

分母不超过 $D t^{2n+4}$，故最终 $\mathcal R_n=0$。

设 $Z_1=X/Q^n$，则 $Q^{-1/2}\le Z_1\le Q^{1/2}$。把含 $J$ 的展开代入 $\mathcal R_n=0$ 并乘 $QZ_1$，得到

$$
 |a_n Z_1^2+b_n Z_1+j_0|\le
 D(1+Z_1+Z_1^2)(1/Q+1/X).
$$

因 $a_n\ge1/D,\ j_0>0,\ X\ge\sqrt Q$，这先给出 $1/D\le Z_1\le D$，再把右端改进为 $D/Q$。同理

$$
 \theta=\mathcal R_{n-1}=a_{n-1} Z_1+O(D/Q).
$$

故 $a_n(\theta/a_{n-1})^2+b_n\theta/a_{n-1}+j_0$ 绝对值至多为 $D/Q$，分母至多为 $D t^{4n+4}$，必须恰为零。由有理根定理，$\theta$ 的有理高度至多为 $D$。

由 $\mathcal R_n=0,\mathcal R_{n-1}=\theta$ 和相邻行列式，$X,E$ 是 $Q$ 的有理系数多项式在当前点的取值，次数至多 $2n+1$，系数一范数与公分母至多为 $D$。由于 $Q$ 比任何固定次的 $D$ 都大，非零多项式的取值由最高次项控制。于是 $X$ 的次数为 $n$，首项系数正，$E$ 的次数为 $n-1$，后者用 $E\asymp X/Q$。

**一阶情形。** 此时所有上述高度有固定上界，可固定子列使 $X=AQ+B,\ E$ 为常数，$A>0$。记 $f_j,g_j,u_j$ 为 $F,G,J$ 的 $Q^{-j}$ 系数，$v_1$ 为 $y$ 中 $wx^3$ 系数。比较 $E$ 中 $Q^{-1},Q^{-2},Q^{-3}$ 的系数，依次得

$$
 B f_1=-A f_2-g_1,\quad
 A(B f_2+A f_3+g_2)+u_1=0,\quad
 A^2(B f_3+A f_4+g_3)+A u_2-Bu_1+v_1=0 .
$$

将后两式乘 $f_1$ 并消去 $B$，得到关于 $A$ 的二次和三次式，其 Sylvester 行列式严格为正。[first_check.py](first_check.py) 只用有理数做如下有限证明。先把给出的 $y$ 四阶展开代回 (A)、(B)。清掉 $d^{19}$ 的分母后待验各项关于 $d$ 次数至多 32，在 35 个点相等即恒等。再把行列式乘 $d^{80}$，得到次数至多 100 的多项式。它在整数 4 处的 0 至 100 阶前向差分全非负且零阶为正。Newton 插值给出所有整数 $d\ge4$ 上的严格正性。细节和次数界见代码。故 $n=1$ 不可能。

**排除所有 $n\ge2$。** 以下将当前多项式视为函数，用 $Q$ 作自变量。把 $W^2=Q(2Z-Q)$ 写成

$$
 S^2=J_1 mS+K_1,\quad
 J_1=d^2Q/8-dC,\quad
 K_1=\tfrac{d^2}{16}\big[Q(2\alpha X+2\gamma+2E-Q)-4C^2X\big].
$$

记 $Y=mS$，则 $Y^2=X(J_1Y+K_1)$。原始幂和差为 $S,W,Z$ 的多项式。将 $W=4S/d+2Cm,\ Z=mS+\alpha X+\gamma+E$ 代入，它在 $(m,S)\mapsto(-m,-S)$ 下乘以 $(-1)^{k+1}$。若 $k$ 为偶数再乘 $m$，即可用 $m^2=X,\ S^2=J_1Y+K_1$ 和上述二次关系约成 $A_1Y+B_1$。两多项式的一范数与公分母至多 $D$，因为 $k$ 固定。消去 $Y$ 后

$$
 B_1^2+J_1 X A_1 B_1-XK_1 A_1^2=0
$$

必为多项式恒等式，否则有理根定理给出 $Q\le D$。

$A_1,B_1$ 不可同时恒为零。否则两个 $S/m$ 分支都满足原幂和等式。令自变量趋向正无穷，取 $m=\sqrt X$。二次方程有一根 $S/m\to-\alpha\ne0$，另一根 $S/m\sim d^2Q/8$。前一根由 $K_1/X\sim d^2\alpha Q/8$ 得到。由 $u-v=\sqrt Q,\ u+v=W/\sqrt Q$，第一分支有 $u/S,v/S\to0$ 且 $W/S$ 有界。代入 (A) 必有 $W/S\to4/d$，与 $m/S\to-1/\alpha$ 矛盾。故 $Y=-B_1/A_1$ 为有理函数，满足首一整方程，因而为多项式。只可能是第二分支。

因此 $m^2=X,\ S^2,\ mS$ 都是多项式，写 $m=\sqrt{D_0}L_0,\ S=\sqrt{D_0}N$，其中 $D_0,L_0,N$ 均为实多项式，$L_0,N$ 互素。这里只提出两者的共同因子，不要求 $D_0$ 无平方因子。具体可约分 $m/S=L_0/N$ 后用 $L_0^2\mid X$。$D_0$ 首项系数正。令 $b=\deg N,\ e=\deg D_0$，有 $n=e+2b-2$，且 $b\ge1$。

考虑另一个有理函数

$$
 R_1=W/(4S)=1/d+(C/2)L_0/N=q\rho'.
$$

由 (D) 在实无穷远处展开，

$$
 R_1-R_0\sim \frac{d^2-1}{3d}\frac{q^2}{S^2}
           \asymp Q^{-n-1}>0 . \tag{F}
$$

具体地，(D) 中首行对 $\rho'$ 的导数在 $\rho$ 处为 $2dq(1+o(1))$。三次项的方括号在 $\rho$ 处为 $-4(d+1)q^2/d+O(1)$，因 $q\rho\to1/d$。其余项为 $O_k(q^5/S^4)$，且沿 $\rho$ 与 $\rho'$ 的连线，总导数仍为 $2dq(1+o(1))$。故由中值定理得到 (F)。

若 $e\ge2$，则 $n\ge2b$。对正测度的变换 $R_0-1/d$，(F) 要求 $N$ 与次数 $0,\ldots,b-1$ 的幂正交。于是

$$
 R_0-R_1=\frac{1}{N(Q)^2}\int_0^4\frac{N(\xi)^2}{Q-\xi}d\nu(\xi)>0
 \quad(Q\text{ 充分大}),
$$

与 (F) 矛盾。若 $e=1$ 且 $D_0(0)\ne0$，由 $W^2=Q(2Z-Q)$ 得 $4N(0)/d+2CL_0(0)=0$，故 $N(0)\ne0,\ R_1(0)=0$。改用 $R_0/Q$ 和 $R_1/Q$，分母仍是 $N$，逼近阶变为 $n+2=2b+1$，同理矛盾。

只剩 $D_0$ 为正常数或正倍数的 $Q$。前者仍有 $R_1(0)=0$，用 $R_0/Q$ 得正交阶至少 $n+1-b=b-1$。后者用 $R_0-1/d$，正交阶至少 $n-b=b-1$。两者均有 $b\ge2$，所以 $N$ 至少与常数正交，在 $(0,4)$ 中有根。此处 $S=0,\ m\ne0$，而 $u,v$ 由上述重建式为实数。奇数 $k$ 时 $(1+u)^k+(1-u)^k$ 是处处正的偶多项式，原等式左负右正。偶数 $k$ 时同一偶多项式随 $|u|$ 严格递增，必有 $u^2=v^2$，与 $W=2Cm\ne0$ 矛盾。原等式在这里成立是因为约化的是未除以 $S$ 的原始多项式。以上排除了 (E) 的全部例外。

**收尾。** 令 $c=4n+8,\ b=(n+3/2)/2$。有 $c\le9(b+1/c)$，清分母后差是 $(n-1)(2n+1)$。用 $V\ge T+bR-O_k(1)$、(E) 及 $n+1=O_k(V/R)$，得
$R^2\le cTR+O_k(V^2/R)\le9TV+O_k(V^2/R)$。
若 $R>3\sqrt{TV}$，则 $(R-3\sqrt{TV})^3=O_k(V^2)$。结合开头的跨度估计即得引理。

## 推论　固定底数和差

固定 $k\ge5$。假定 Fermat 曲面 $A^k+B^k=C^k+D^k$ 的有理点不 Zariski 稠密。则存在 $c_k,\eta_k>0$，所有上述非平凡解满足 $t\ge c_k s^{\eta_k}$。特别地，固定 $t$ 只有有限多解。这里单独使用了不稠密性，可由[截断 Vojta 命题](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/383.md) 对该光滑曲面取空边界推出，因为典范丛为 $\mathcal O(k-4)$。

如[五次曲面论证](quintic-geometry.md)，有 $a>c\ge d_1>b$。设 $l=a-c,\ p=d_1-b=l+2t,\ \lambda=l/p$。固定有理数 $0<\lambda<1$，以 $X=(a+c)/l,\ Y=(d_1+b)/p$ 为坐标，纤维为以下方程在平面上的开集，

$$
 \lambda^k f(X)=f(Y),\qquad f(X)=((X+1)^k-(X-1)^k)/2 .
$$

该仿射模型的次数 $d=k-1$ 的齐次化光滑。在无穷远处由首项可见。仿射奇点要求两边都取临界值。由 $f'=0$ 得 $X=(\zeta+1)/(\zeta-1)$，其中 $\zeta^d=1,\ \zeta\ne1$，对应临界值为 $2^d/(\zeta-1)^d$。所以奇点会迫使

$$
 \lambda^k=((\zeta-1)/(\zeta'-1))^d .
$$

在整除 $\lambda$ 的既约分母的任一素数处，取 $v(p)=1$。左边赋值绝对值至少为 $k$。对任意非平凡单位根 $\xi$，有 $0\le v(1-\xi)\le1$。若阶含非平凡的素于 $p$ 部分，则其该部分在剩余域仍非平凡。若阶为 $p^a$，由圆分多项式在 1 的值为 $p$ 以及所有共轭因子均为整元即可。故右边赋值绝对值至多为 $d<k$，矛盾。纤维亏格 $(d-1)(d-2)/2\ge3$，故 Faltings 定理给出固定比值的本原解有限。

在比值非常值的每条例外曲线上，沿用[平面投影消元](quintic-geometry.md)得本原解 $\log s\le D_0\log\mathcal H(\lambda)+O_k(1)$，可取统一常数 $D_0$。又

$$
 (l+p)H\le (a-b)^2-(c-d_1)^2\ll_k st.
$$

最后一步可对固定和 $s-t$ 的两幂和视作底数差的平方的多项式，导数至少为 $2^{1-k}\binom{k}{2}(s-t)^{k-2}$。固定差时把和增大 $2t$ 的影响为 $O_k(ts^{k-1})$。此处 $s-t=a+b\ge s/2$，因为 $c+d_1\le2a$。故 $\mathcal H(\lambda)\le p\ll_k st/H$。上面引理给出

$$
 \log\mathcal H(\lambda)\le(5/2)\sqrt{\log s\log t}+O_k((\log s)^{2/3}).
$$

结合两式，充分大的本原解满足 $\log t\ge \log s/(9D_0^2)$。保留一个正乘法常数即可包括有限例外和整体倍数。

若另用[弱多项 abc 命题 W](growth.md)，这组结论还可对所有 $k\ge5$ 同时取同一对正数 $c,\eta$。因为由 W，固定四项的非退化等式只可能出现在有限多个指数。该推论仍允许孤立反例。
