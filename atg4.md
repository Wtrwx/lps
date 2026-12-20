# 三维格引理及四项零和的有限素数估计

外部输入为 OpenAI 2026 年 12 月 14 日 [Absolute spectral height inequalities on the projective line 的源码](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex)，下记 AS。用到其二阶维数的绝对谱高度定理、体积比较证明的后半部，以及经典有限处子空间定理。这里按 AS 的推导成立来论证，没有对该输入做独立验证。AS 的体积比较定理原文有 admissible blocks 假设，下面**不把任意三维块当成满足该假设**。给出替换其短行部分的推导。这是待独立审查的研究步骤。

记 $X_1+\cdots+X_4=0$ 为本原非零整数组，无真零子和。
$H=\log\max|X_i|$，

$$
 t_a(x)=\sum_p(v_p(x)-a+1)_+\log p,\qquad S=\sum_i t_a(X_i).
$$

下述各行均给出 $S\le bH+c$，常数核算见 [atg4_check.py](atg4_check.py)。

| $a$ | $T$ | $b$ | $c$ |
|--:|--:|--:|--:|
|16|6/5|3.616|42|
|32|8/7|3.420|89|
|64|11/10|3.289|195|
|128|15/14|3.201|440|

## 一、在一个额外素数上改变三个权

工作在有理行向量空间 $V=\mathbb Q^3$。固定有限多个素数的幺模整基 $F_p$，给三个基行实权 $w_{pj}$，每处和为零。在新素数 $p_0$ 用标准基，权为 $z=(z_i)$，$\sum z_i=0$。其他位置权为零。设 $L>0,\ t=2L/3$。对每个维数为 $j=1,2$ 的有理子空间 $U$，用下式作为假设，

$$
 \sum_{p\ne p_0}\min_{I:\,|I|=j,\ \operatorname{pr}_{I,p}|_U\ {\rm injective}}
                \sum_{i\in I} w_{pi} \le -2t . \tag{1}
$$

投影在行基 $F_p$ 的系数中取。于是当 $z_i\ge-t$ 或 $\max z_i\le 3t/2,\ \min z_i\ge-3t/2$ 时，加入 $p_0$ 的总和仍非正。

在尺度 $s\to\infty$，以
$\log|x_i|_p\le s w_{pi}$
限定各有限处的基系数得到格 $\Lambda^0$。这个格的第一极小值的对数至少为 $-o(s)$，在上述紧集上一致。事实上若有行的无穷范数 $\le\exp(-\epsilon s)$，选定无穷多这类行所处的最小维数有理子空间。对该空间在每个固定素数取达到最小和的独立系数形式，无穷处取独立坐标。可取子列使所有选择固定。清去有限处的公分母并在该空间的固定有理基下写为本原整数向量，由乘积公式，所有这些形式的局部绝对值乘积至多 $\exp(-j\epsilon s+O(1))$。具体地，原行在所选处外均整，改基至多增加有界公分母，所以缩成该本原向量时所选处的倍率乘积至多有界。向量高度至多 $\exp(O(s))$。对无界高度子列用有限处子空间定理得到有限个真子空间，矛盾。固定射影方向时直接把每处至少一个非零系数代入并用 (1) 对该直线的界和乘积公式即可。满空间总权为零，同样适用。

在远离固定处的素数上把这个格扩大，总指数对数为 $s L+o(s)$，记新格为 $\Lambda$。这里只考虑这些扩大与 $z$ 无关的情况。对有理 $j$ 维空间取本原外积坐标 $u$，定义

$$
 f_U(z)=\frac1s\left[\log\|u\|_2+\sum_p
  \max_I\left(\log |u_{I,p}|_p-s\sum_{i\in I}w_{pi}\right)\right].
$$

各处在相应行基的外积基下取坐标，扩大处改在当地新格基下取坐标且权取零。该定义由乘积公式与 $u$ 的缩放无关。它等于 $s^{-1}\log\operatorname{covol}(\Lambda\cap U)$ 加 $O(1/s)$，因为只有固定处的实数权需要向下取整，而格内饱和子格的本原外积处处至少一个坐标为单位。取整误差对所有子空间一致。由上述极小值界、Minkowski 第二定理及总指数界，

$$
 f_U\ge-L-o(1),\quad f_0=0,\quad f_V=-L+o(1).
$$

固定 $s$ 时任意给定上界下参与的子空间有限，可由本原外积的有界性看出。此外
$ f_U+f_W\ge f_{U+W}+f_{U\cap W}$。
无穷处用平行体底高公式，在有限处对角缩放后用外积最大范数的次乘性。具体可先对交空间基作等距消元，余下两组投影外积的范数乘积控制拼接的范数。实权先在有限扩张用有理赋值实现，再取极限。

令 $f_j=\min_{\dim U=j} f_U$。在闭三角形 $z_i\ge-t$ 内，每个 $j=1,2$ 使用开集 $2f_j<f_{j-1}+f_{j+1}$，在其上标注达到最小的空间。严格折点若未处在下凸包上，则不用。精确定义为存在实数 $h$ 使
$f_j-jh<f_i-ih$ 对全部 $i\ne j$ 成立。
由次模性，这样的标注唯一且局部不变。各点至多属于两个带标注开集。若某点不在任何开集，则
$f_j\ge j f_3/3$ 对 $j=1,2$ 成立。

取任意 $\epsilon>0$，仅使用满足 $f_j< -j L/3-\epsilon$ 的上述带标注开集。若覆盖整个三角形，必有一个标注开集与三个边都相交。否则每个开集标一个它不遇的边的对顶点。取足够细的三角剖分，使每个小顶点的闭星包含在其选用的开集内。Sperner 引理给一个三色小三角形，三个不同的开集同时经过它，矛盾。

对直线 $U$，$f_U=\max_i(c_i-z_i)$，允许 $c_i=-\infty$。若在三条边都达到上述严格界，则 $f_U(0)<-L/3-\epsilon-t=-L-\epsilon$。对平面 $U$，$f_U=\max_i(c_i+z_i)$。在三个边各选一点，令 $m_i$ 为三点第 $i$ 坐标的最大值。任意两项的和至少为 $t$，所以 $\sum m_i\ge 3t/2$。可以取 $\sum y_i=0$ 且 $-3t/2\le y_i\le m_i-t/2\le3t/2$，从而 $f_U(y)<-2L/3-\epsilon-t/2=-L-\epsilon$。两种情况都与一致下界矛盾。故有一点不被覆盖。下凸包的各折点给出全部 $f_j\ge-jL/3-\epsilon-o(1)$。取两个独立短行并用 Hadamard 界，前两个对数极小值之和至少为 $-s(2L/3+\epsilon+o(1))$。三个的总和为 $-sL+o(s)$。得到第三极小值上界

$$
             \log\lambda_3\le s(-L/3+\epsilon+o(1)).              \tag{2}
$$


## 二、从随尺度变化的权到固定权

取 $E=\mathbb Q(i), e=2$，AS 的一个三维块，唯一正阶包为本原整行 $P=(X_1,X_2,X_3)$。两个标签均取频带 $[1,T]$，各阶数 $a$ 为 2 的幂，取 $a$ 片等份，每片指标都为整条带。记

$$
 B=\log T,\quad R=1-1/T,\quad L=aR,\quad
 J=T\log T/(T-1)-\log(T-1).
$$

用 AS [短行引理](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L12231) 的格。标签完全相同，所有所用基、权及正阶行有理且同一素数上相同，故找有理格中的三条短行即足够。令 $\rho=e^\delta,s=\rho^n$。在共振素数 $\rho s/T\le p\le s$ 允许极点 $p^{-a}P$，总指数对数由素数定理为 $s a(1-\rho/T)+o(s)$。在固定处要求对整段 $[s,\rho s]$ 成立，替换单点界只需将三条短行乘一个对数为 $O(\delta s)+O(1)$ 的整数，在各固定素数取足够大的幂。因而 (2) 的证明只增加 $O(\delta)$ 的归一化误差，同样适用于这里。先取 $\delta$ 小再取 $s$ 大。

以下仅需要原文证明所用的对数上密度。取 $\delta_j\to0$，每个 $j$ 让 (2) 的误差随 $j$ 趋零，每个充分大的 $n$ 选一个合格的 $z_{jn}$。在紧三角形上，先取 $n$ 的经验分布弱极限子列，再沿 $j$ 取弱极限，取其支撑内任一点 $z_*$。给定任意小误差，在任意小的某个 $\delta_j$ 下，有正上密度的 $n$ 使 $z_{jn}$ 与 $z_*$ 足够接近。将行再乘 $p_0$ 的幂，代价至多 $\rho s\|z_{jn}-z_*\|_\infty+\log p_0$，即可统一为 $z_*$。在 $p_0$ 按固定权重排基。所有标签同时有效。

具体接入 AS 的位置是 [Neutral substitution for filtered rows](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L12508) 中的公共周期。正上密度已足够。对有限组例外素数，原文的周期区间指标和有均值 $\mu=\sum_p\delta/(8\log p)$，方差至多 $\mu$，因为各个对数周期两两不可公度。沿好频带邻域达到正上密度的子列，指标和在该邻域尾部为零，故方差至少为一个固定正数乘 $\mu^2$。这仍给例外和收敛。余下使用的只是覆盖后选出的 $O_\delta(\log P_0)$ 个频带上的基和范数界，其中 $P_0$ 是完全分裂大素数。每次取所需误差时可以选新的 $\delta_j$，再让 $P_0\to\infty$，最后让误差趋零。

于是 AS 从该小节至 [Arbitrary metrics and weighted frames](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L13561) 的体积比较证明可以在此数据上使用。原文的帧缩放时，正阶包乘标量，三角化后的行仍取 $P$，补上零阶包供张成，保留同一个格。这里引用的是这些步骤，三维短行结论及接入是本文另加的部分。

## 三、体积不等式的数值

在行空间取行度量 $4^{-1/3}(I+\mathbf1\mathbf1^t)$，行列式一。令 $\ell_i$ 分别为三个坐标及负坐标和。每个 $p$ 的权重取

$$
 w_{ip}=(v_p(X_i)-a+1)_+\,\log p/T,\qquad W_p=\sum_i w_{ip}.
$$

正权最多两个，因为四项之和为零且本原。将有正权的形式补齐为四个形式中的三个，取对偶行基，行权为 $W_p/3-w_{ip}$，按降序重排。新素数取不除各项的奇素数。若 (1) 成立，除辅助处外 Gram–Schmidt 代价至多 $\sigma W_p$，$\sigma=\log(27/16)/6$。实际上单个目标超平面的行体积等于对偶法向量的长度 $e^\sigma$。两个的交直线体积是两法向量的外积长度，至多 $e^{2\sigma}$。按权差分层即得。辅助处前一行、前两行的对数体积分别为 $(\log2)/6,\sigma$，故代价不超过 $3t(\log2)/6$。另有 $\log\|P\|\le H+(2/3)\log2$。

每条频带在 $1\le u\le T<2$，所以每个素数只有第零频率槽。各层枢轴赋值至少 $uW_p/3$。抽去这个共同移位后，带负移位的系数为整数 $X_i$ 乘移位 $-u w_{ip}$ 的括号。写 $m=v_p(X_i)$。在 $A_{\rm inf}$ 中用 $p=[p]+\xi$，模 $\xi^a$ 取二项式展开，仅留下 $j<a$ 的项，其中 $[p]^{m-j}$ 的赋值足以消除该负移位。此论证先用于有理赋值，再用连续性。故每个输出在所需阶内都有整代表。在 $A_{\rm inf}\otimes\mathcal O_E$ 中标量 $\xi$ 属于每个标签的核，因而同样成立。当前层之前各层为零时整代表可除以对应的核生成元至该层，枢轴非负。辅助处只需抽去最小移位，下界为 $-ut$。

在 AS [Volume comparison for filtered jets](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L12103) 的公式中除以 $e$。$\Delta=L/3$，每片分配比例 $1/a$ 使 dispersion 为零。包能量由 [两个核的公式](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L3260) 丢掉负交叉项，加上 $D_E=\log2$，至多 $a^2R(J-\gamma-\log\pi)/2$。由此得到

$$
 (aB/3-\sigma)S/T\le
 L(H+\tfrac23\log2)+ LaB/3+a^2R(J-\gamma-\log\pi)/2
                   +(aB+\tfrac12\log2)t .
$$

取 $t=2L/3$，化简得

$$
 S\le b_3(H+c_3),\quad
 b_3=\frac{T-1}{B/3-\sigma/a},\qquad
 c_3=\log2+a\left(\frac{J-\gamma-\log\pi}2+B\right).       \tag{3}
$$


## 四、验证无需额外的稳定性假设

反设 $S>bH+c$，先检验 (1)。平面上至少两个形式独立。若平面是一个坐标超平面，失去的有效总权乘 $T$ 至多 $H$。否则，两个形式限制成比例时局部失去两权中较小者。这样的指标对互不相交，因为任意三个形式独立。若有两对 $ij,kl$，两对最大公因子互素，乘积整除非零的 $X_i+X_j$。故总损失乘 $T$ 至多 $H+\log2$。由 $S/3>H+\log2+2tT$ 得 (1) 的平面情形。

直线上至少有两个非零形式，记指标为 $i,j$，其余为 $k,l$。损失乘 $T$ 至多

$$
 t_a(X_k)+t_a(X_l)+t_a(\gcd(X_i,X_j)).
$$

令 $g=\gcd(X_k,X_l)$，把 $X_k,X_l,X_i+X_j$ 各除以 $g$，得到本原三项零和。上式至多为该三项的截断和加 $2\log g$，因为 $\gcd(X_i,X_j)$ 整除第三项。三项最大对数 $H_2\le H+\log2-\log g$。

对本原三项直接用 AS [Absolute spectral height inequality](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L844)。同一频带、阶数及移位办法，在秩二使用 $3^{-1/2}(I+\mathbf1\mathbf1^t)$，每个旗的代价系数为 $\sigma_2=\log(4/3)/4$。若三项截断和 $S_2$ 大于 $2H_2,a(T-1)$，则三条旗的质量各至多 $H_2/T$，被测行质量 $aR$，与各旗不同，满足原文的稳定性。于是

$$
 S_2\le b_2(H_2+c_2),\qquad
 b_2=\frac{T-1}{B/2-\sigma_2/a},\qquad
 c_2=\log(3)/4+\frac a4\max(0,J-\gamma-\log(2\pi)).
$$

这里三项的平方和至多为最大绝对值平方的两倍。若不满足前述充分条件，取 $S_2\le\max(2H_2,a(T-1))$。后一种估计加上 $2\log g$ 时，应使用 $\log g\le H$。在表中每行均有

$$
  2b/3>b_2>2,\qquad
  2c/3> 2tT+\max(2\log2,\ a(T-1),\ b_2(c_2+\log2)).
$$

故直线损失不超过 $2S/3-2tT$，这给出 (1) 的直线情形。于是 (3) 适用，而表中 $b>b_3,\ c>b_3 c_3$，矛盾。

## 五、四底数限制

设 $\sum c_i x_i^k=0,\ \sum|c_i|<k$，正整数底数各异，已约去共同因子，排序 $x_1<\cdots<x_4=U$。两项不能独自抵消，因为约分后重数至少 $2^k$。令 $d=\gcd_i(c_i x_i^k)$，则 $d\mid\prod c_i$，因为每个素数处总有一个底数为单位。将四项除以 $d$ 代入上式，得

$$
 (k-a+1)\log\prod x_i\le b k\log U+(16-3b)\log k+c .
$$

此处用 $t_a(c_i x_i^k)\ge(k-a+1)\log x_i$ 及缩小每项最多损失 $\log d$。又 $x_3\ge U/k^{1/k}$。由有界底数筛查可取 $U\ge37$，故各行分别推出

$$
 k\ge225,\ 500,\ 2000,\ 4200
 \quad\Longrightarrow\quad
 x_1\le U^{0.99},\ U^{7/8},\ U^{0.72},\ U^{0.67}
$$

（逐列对应）。这是对四项形状的限制，不能据此排除一个底数很小的解。
