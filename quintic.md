# 两对五次幂等和时的小和差与大跨度

以下为本次研究得到的独立论证，不依赖 Vojta 或算术张量几何。起点是 [Yi Yu 的五次幂预印本](https://doi.org/10.5281/zenodo.24710247) 中的二次修正。该文及[后续分母精化](https://doi.org/10.5281/zenodo.24801562) 给出的固定和差跨度指数为 $2/3$。这里保留两个差的差的平方，用正测度构造各阶 Padé 逼近。论证尚未经过外部同行评阅，不主张优先权。

## 定理

设 $a^5+b^5=c^5+d^5$，四个底数为正整数，两对并非同一无序对。令

$$
 s=\frac{a+b+c+d}{2},\qquad
 t=\frac{|a+b-c-d|}{2},\qquad
 H=\max(a,b,c,d)-\min(a,b,c,d).
$$

则对每个 $0<\epsilon<1/2$，存在 $s_0(\epsilon)$，当 $s\ge s_0(\epsilon)$ 时，

$$
 \boxed{\quad t\le s^{\epsilon^2/1000}
       \quad\Longrightarrow\quad H>s^{1-\epsilon}.\quad} \tag{1}
$$

特别地，固定 $t$ 且 $s\to\infty$ 的任何解列都必须满足 $\log H/\log s\to1$。这个断言不保证这样的解存在。结论也没有排除跨度与底数同量级的解。另见[定量加强](quintic-uniform.md)，它将 $\epsilon^2/1000$ 提高到任意小于 $\epsilon^2/9$ 的常数，并给出固定 $t$ 时的误差估计。

## 1. 两个整数条件

若两边底数和相等，则固定和下的严格凸性给出同一无序对。故可设 $a+b<c+d$，且 $a\ge b,\ c\ge d$。由模 2 的等式，$s,t$ 都是正整数。为使和差固定为 2，将四个底数都除以 $t$，记

$$
 S=s/t,\quad u=(a-b)/t,\quad v=(c-d)/t,\quad
 W=u^2-v^2,\quad Z=u^2+v^2,\quad Q=(u-v)^2.
$$

缩放后两边的和为 $S-1,S+1$。固定和时两项五次幂之和随差的绝对值递增，故 $u>v\ge0$。

再设

$$
 m=\tfrac25(W-S),\qquad X=m^2,\qquad
 E=Z-mS-\tfrac3{10}-\tfrac25 X .
$$

重要的整数性为

$$
 t^2 Q,\quad 25t^4X,\quad 250t^4 E\ \in\mathbb Z .\tag{2}
$$

由五次幂等式与 $W^2=Q(2Z-Q)$ 得到以下两个**精确**方程。所有有限小数都代表有理数。

$$
 \begin{split}
 E S^2-m(0.12X+2.19+0.3E)S+B(X,E)&=0,\\
 B(X,E)&=0.016X^2+0.809X+0.209\\
        &\qquad+0.08XE+0.46E+0.1E^2 .
 \end{split}\tag{3}
$$


$$
 (S+5m/2)^2=Q(2mS+0.8X+0.6+2E-Q).                 \tag{4}
$$

例如，把 $(S-1\pm u)^5$ 两项之和减去 $(S+1\pm v)^5$ 两项之和，恰为 (3) 左端的 $-50$ 倍。这一恒等式不需要 $S\ne0$。

## 2. 反例序列的尺度

反设存在违背 (1) 的序列，$s\to\infty$。此后渐近符号只沿此序列使用。令 $z=Z/S^2$，则

$$
 S\longrightarrow\infty,\qquad 0<z\le2(H/s)^2\le2s^{-2\epsilon}.
$$

展开五次幂等式，得

$$
 (1+3/S^2+z/2)\frac WS=
 1+\frac2{S^2}+\frac1{5S^4}+(3+S^{-2})z
                  +\frac{Z^2+W^2}{4S^4}.\tag{5}
$$

由 $0<W\le Z$ 先得 $W/S\to1$，所以 $z\ge(1+o(1))/S$。再展开到一阶，得

$$
 \frac WS=1+\frac52z+O(z^2+S^{-2}),\qquad
 m\sim Z/S,\quad m\gg1,\quad m=o(S).
$$

由 $Z\le(u+v)^2\le2Z$，有

$$
 Q=\frac{W^2}{(u+v)^2}\asymp\frac Sm\gg s^{2\epsilon},\qquad
 E=o(mS).
$$


先要确认 $m\to\infty$。把 (3) 除以 $S^2$，含 $E$ 的一次和二次项除主项外均为 $o(|E|)$，因为 $m/S\to0,\ E/S^2\to0$。常数部分的误差为 $O(m^4/S^2)=o(m^3/S)$。因此

$$
 E\sim \frac{m(0.12m^2+2.19)}S>0,\qquad
 E\asymp\frac XQ,\quad X\gg Q/t^4.
$$

最后一步用了 (2)。由于 $t\le s^{\epsilon^2/1000}$，$Q\gg s^{2\epsilon}$，故 $X\to\infty$，并由 (4) 得 $Qm/S\to1/2$。

取子列使下列极限存在，

$$
 \tau=\lim\frac{\log t}{\log Q}\le\frac{\epsilon}{2000},\qquad
 \beta=\lim\frac{\log X}{\log Q},\qquad
 1-4\tau\le\beta\le1/\epsilon .
 \tag{6}
$$

上界用了 $m=o(S)$ 和 $S\le s$。

## 3. 解析展开

置 $w=1/Q,\ x=1/X,\ L=Qm/S,\ y=E/X$。在 $(w,x,L,y)\to(0,0,1/2,0)$ 时 (3)、(4) 分别变为

$$
 \begin{split}
 y={}&(0.12+2.19x+0.3y)wL\\
 &-(0.016+0.809x+0.209x^2+0.08y+0.46xy+0.1y^2)w^2L^2,\\
 (1+5wL/2)^2={}&2L+2wL^2(0.4+0.3x+y)-xL^2.
 \end{split}\tag{7}
$$

在原点对 $(y,L)$ 的雅可比行列式为 $-2$，故有唯一局部解析分支。系数逐次解有理线性方程得到，因此泰勒系数全为有理数。又 $y(0,x)=0$，故解析余项可提出一个 $w$。设

$$
 F(Q)=y(1/Q,0),\quad G(Q)=\partial_x y(1/Q,0).
$$

以 $x$ 展开，得到

$$
 E=X F(Q)+G(Q)+O(1/(QX)).\tag{8}
$$

$F,G$ 在无穷远处均有从 $Q^{-1}$ 开始的有理系数收敛展开。这一步保留了 $G$。若只留 $XF$，高阶逼近所需的误差界将不够。

## 4. 首项是正测度的 Cauchy 变换

为使所有阶数的 Padé 逼近都可用，需要证明相应行列式非零。下面给出直接验证。取在 $Q=\infty$ 趋于零的分支

$$
 Q=2+\ell+\ell^{-1},\qquad
 \ell=\frac{4b}{(1+b)^2}.
$$

这里的 $b$ 是局部代数参数，与原来四个底数无关。则

$$
 F(Q)=\frac{10(1+b)}{(5+b)^2}-\frac25.\tag{9}
$$

可直接代回 (7) 的 $x=0$ 验证。具体取 $h=wL=2b(1+b/5)/(1+b)$ 及 $y=F(Q)$，有
$2b=h+(2/5+y)h^2$ 和 $Q=(1+5h/2)^2/(4b)$，同时满足第一条方程。因 $Qh\to1/2$，该分支正是所需分支。

在 $\mathbb C\setminus[0,4]$ 上，$\ell$ 是二次方程中唯一模小于 1 的根。事实上，两根互为倒数，单位圆只映到 $[0,4]$。且
$b=(1-\sqrt{1-\ell})/(1+\sqrt{1-\ell})$，平方根取正实部分支，故 $|b|<1$。若 $\Im Q>0$ 则 $\Im\ell<0$，从而 $\Im b<0$。由 (9)，

$$
 \Im F(Q)=\frac{10\,\Im b\,(15-2\Re b-|b|^2)}{|5+b|^4}<0.
$$

在割线开区间 $0<\xi<4$ 从上侧取极限时仍严格为负，因为 $\ell$ 取下半单位圆的非实点。两端有界，且 $F(Q)=O(1/Q)$。对割线作 Cauchy 积分，上下边界值互为共轭，端点小圆的贡献趋零，得到

$$
 F(Q)=\int_0^4\frac{d\mu(\xi)}{Q-\xi},\qquad
 d\mu(\xi)=-\frac{\Im F(\xi+i0)}{\pi}\,d\xi .\tag{10}
$$

因此 $\mu$ 是有限正测度，每个开子区间都有正质量。其矩由 $F$ 的 Laurent 系数给出，都是有理数。

## 5. 连续两阶的整数约束

令 $P_j$ 是关于 $\mu$ 的 $j$ 次首一正交多项式，$P_0=1$。矩阵严格正定，故所有 $P_j$ 都存在且有理。记 $B_j,C_j$ 分别为 $P_j F,P_j G$ 在无穷远的多项式部分。由 (10) 和正交性，

$$
 P_j F-B_j=\int_0^4\frac{P_j(\xi)}{Q-\xi}\,d\mu(\xi)
          =a_j Q^{-j-1}+O(Q^{-j-2}),\qquad
 a_j=\int_0^4 P_j(\xi)^2\,d\mu(\xi)>0 .
$$

因此 $P_j B_{j-1}-P_{j-1}B_j$ 是非零常数。将 $B_i=P_i F-(P_iF-B_i)$ 代入，所得多项式在无穷远趋于 $-a_{j-1}$。

定义 $\mathcal R_j=P_j(Q)E-B_j(Q)X-C_j(Q)$。由 (8)，

$$
 |\mathcal R_j|\ll_j X Q^{-j-1}+Q^{-1}+Q^{j-1}/X.\tag{11}
$$

由 (2)，存在只依赖 $j$ 的正整数 $D_j$，使
$D_j t^{2j+4}\mathcal R_j\in\mathbb Z$。

现在令 $\lambda=1/100,\ n=\lceil\beta-\lambda\rceil$。由 (6) 有 $1\le n\le1/\epsilon+1$ 及

$$
 n-1+\lambda<\beta\le n+\lambda,\qquad
 (2n+4)\tau\le (2+6\epsilon)/2000<0.003.
$$

(11) 给出 $\mathcal R_n=O(Q^{-\lambda+o(1)})$，故由整数性最终 $\mathcal R_n=0$。同时
$\mathcal R_{n-1}=O(Q^{\lambda+o(1)})$。
记其值为有理数 $\theta$，以 $\mathcal H$ 表示有理数既约分子、分母绝对值的最大值。于是

$$
 \mathcal H(\theta)\le Q^{\lambda+(2n+2)\tau+o(1)}\le Q^{0.014}
 \quad\text{最终成立}.\tag{12}
$$

不假设 $\theta$ 是固定常数。

由两条线性方程 $\mathcal R_n=0,\ \mathcal R_{n-1}=\theta$ 和非零常行列式，克拉默法则给出

$$
 X=X_n(Q,\theta),\quad E=E_n(Q,\theta),
$$

右边是 $Q$ 的多项式，系数为 $\theta$ 的有理仿射函数。不产生依赖 $Q$ 的分母。

## 6. 用 $Q=4$ 排除恒等消去

把 (4) 写成 $S^2=JmS+K$，其中

$$
 J=2Q-5,\qquad K=Q(0.8X+0.6+2E-Q)-25X/4.
$$

记 $z_0=mS,\ A_0=EJ-0.12X-2.19-0.3E,\ C_0=EK+B(X,E)$。则

$$
 z_0^2=X(Jz_0+K),\qquad A_0 z_0+C_0=0 .
$$

故

$$
 \mathcal D=C_0^2+A_0 C_0 XJ-A_0^2 XK=0. \tag{13}
$$

对任意复数 $X,E,Q$，(13) 也足以保证 (3)、(4) 有复数解 $m,S$ 满足 $m^2=X$。若 $A_0\ne0$ 则取 $z_0=-C_0/A_0$，若 $A_0=0$ 则 $C_0=0$ 并任取二次方程的一根。若 $X\ne0$，取 $m^2=X,\ S=z_0/m$。若 $X=0$ 则 $z_0=0$，取 $m=0,\ S^2=K$。

**断言。** $Q=4$ 时，不存在有理数 $X,E$ 使 (13) 成立。

否则按上段构造 $m,S$。取 $u-v=2,\ u+v=(S+5m/2)/2$。由 (4) 得 $u^2+v^2=mS+0.4X+0.3+E$。因此这组复数参数仍满足第 1 节的代数恒等式。令

$$
 a'=(S-1+u)/2,\ b'=(S-1-u)/2,\quad
 c'=(S+1+v)/2,\ d'=(S+1-v)/2 .
$$

此时 $a'=c'$，且 (3) 给出 $b'^5=d'^5$，而 $d'-b'=2$。所以 $b'/d'=\zeta$ 是五次本原单位根，

$$
 b'+d'=2(1+\zeta)/(1-\zeta)=3S/4-5m/8.
$$

左边生成四次圆分域 $\mathbb Q(\zeta)$，因上述分式可逆。右边在 $\mathbb Q(m,S)$，由 $m^2=X$ 及 $S^2=3mS+K$ 可知后者次数至多 4。因此两域相等，$\mathbb Q(m)$ 为圆分域的唯一二次子域，即实二次子域。特别地 $m\ne0$。左边经复共轭变为其相反数，在此二次子域上的相对迹为零。右边的迹为
$(3/4)(3m)-2(5m/8)=m$，矛盾。

最后，将 $X_n,E_n$ 代入 (13)。对每个有理 $\theta$，这是一个不恒为零的 $Q$ 多项式，因为在 $Q=4$ 处按断言非零。关于 $\theta$ 的次数至多 6，由 (13) 逐项计次即可。清分母后得到非零整系数多项式，系数绝对值 $\ll_n\mathcal H(\theta)^6$。由有理根定理，非零有理根 $Q$ 满足

$$
 Q\le\mathcal H(Q)\ll_n\mathcal H(\theta)^6
                     \le Q^{0.084}.
$$

若常数项为零，先除去所有 $Q$ 因子即可。这与 $Q\to\infty$ 矛盾，证明 (1)。

## 7. 检查与局限

[quintic_check.py](quintic_check.py) 用有理多项式运算核对 (3)、(4)、(7) 的换元、(9) 的参数式和 (13)，并从 Laurent 展开直接检验前若干阶的正交性和常行列式。所有阶数的证明由第 4、5 节给出。这个程序不承担复分析论证或渐近量词的形式化验证。

方法仍允许固定 $t$ 且 $H=s^{1-o(1)}$ 的潜在反例。若 $t$ 很大，(2) 的分母可吞掉 (11) 的误差。在一对三的五次幂情形中，改用带符号底数也未必满足这里的小跨度假设。
