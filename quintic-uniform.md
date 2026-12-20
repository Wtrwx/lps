# 随阶数增长的五次幂跨度界

这是[五次幂论证](quintic.md)的定量加强。仍然只用经典结果。用到该文的恒等式、正测度和 $Q=4$ 处的代数障碍，不再把逼近阶数固定。本文中的对数都是自然对数，隐常数均为绝对常数。

**定理。** 设 $a,b,c,d$ 是正整数，满足 $a^5+b^5=c^5+d^5$，两对底数并非同一无序对。记 $s=(a+b+c+d)/2,\ t=|a+b-c-d|/2,\ H=\max(a,b,c,d)-\min(a,b,c,d)$。则 $t$ 为正整数，并存在绝对常数 $C$ 使

$$
 \boxed{\quad \log(s/H)\le 3\sqrt{\log s\,\log t}
                     + C(\log s)^{2/3}.\quad} \tag{U}
$$

特别地，对任何固定的 $t$，有 $H\ge s\exp(-O_t((\log s)^{2/3}))$。又对固定的 $0<\epsilon<1$ 和 $0\le \delta<\epsilon^2/9$，当 $s$ 充分大时有

$$
 t\le s^\delta\quad\Longrightarrow\quad H>s^{1-\epsilon}.
$$

这里的常数 $C$ 没有数值化。这个推导没有假定存在无穷多解。

## 1. 控制两个级数的分母

沿用[前文](quintic.md)的记号和编号。令

$$
 F(Q)=\sum_{i\ge1}f_i Q^{-i},\qquad G(Q)=\sum_{i\ge1}g_i Q^{-i}.
$$

存在固定正整数 $M$ 和常数 $A>1$，使

$$
 M^{2i+2} f_i,\ M^{2i+2}g_i\in\mathbb Z,\qquad
 |f_i|+|g_i|\le A^{i+1}.\tag{14}
$$

后者由解析性与 Cauchy 估计得到。前者可以直接从 (7) 看出。记 $U=(y,L-1/2)$，把方程原点处关于 $U$ 的可逆线性部分移到左侧并乘其逆，得到
$U=\Phi(w,x,U)$，其中 $\Phi$ 是有理系数多项式向量，无常数项，也没有只含 $U$ 的一次项。取 $M$ 为其系数的公分母。令
$w=M^2 w',\ x=M^2 x',\ U=M U'$。
在 $U'$ 的方程右侧，每一项都有足够的 $M$ 因子清分母。按总次数递推，$U'$ 的系数全为整数。因 $f_i,g_i$ 分别是 $w^i,w^ix$ 的系数，得 (14)。

## 2. 整系数的连续两阶逼近

下文允许对每阶 $P_j,B_j,C_j$ 同乘一个非零常数，保持三者间的对应。可使它们均为整系数多项式，且

$$
 \deg P_j=j,\qquad \deg B_j,\deg C_j\le j-1,\qquad
 \|P_j\|_1+\|B_j\|_1+\|C_j\|_1\le \exp(O((j+1)^2)).\tag{15}
$$

范数为系数绝对值之和。取 $P_0=1,\ B_0=C_0=0$。对 $j>0$，正交性给出 $j$ 行、$j+1$ 列的矩阵
$(f_{r+l+1})_{0\le r<j,\,0\le l\le j}$。由 (10)，前 $j$ 列组成的方阵正定。用 $M^{4j+2}$ 乘整个矩阵，条目为大小至多 $\exp(O(j+1))$ 的整数。带符号的最大子式给出一个核向量，末项非零。子式展开的 $j!$ 个乘积合计不超过 $\exp(O((j+1)^2))$。以此向量为系数，取两级数乘积的多项式部分，再给三者同乘 $M^{2j+2}$，由 (14) 即得 (15)。

因此 $P_j B_{j-1}-P_{j-1} B_j$ 仍是非零常数，现在是整数。对全部 $j\ge0$ 以及充分大的 $Q,X$，在 (7) 的局部分支上均有

$$
 |\mathcal R_j|=|P_j(Q)E-B_j(Q)X-C_j(Q)|
 \le\exp(O((j+1)^2))\big(XQ^{-j-1}+Q^{-1}+Q^{j-1}/X\big).
 \tag{16}
$$

确切地说，$P_jF-B_j$ 的 $Q^{-i}$ 系数为零直到 $i=j+1$ 才非零，此后绝对值至多 $\|P_j\|_1 A^{i+j+1}$。取 $Q>2A$ 即可以等比级数估计尾和。对于 $G$ 的尾和，从 $i=1$ 起做同样估计。(8) 的余项常数固定，再乘以 $\|P_j\|_1 Q^j$ 即得最后一项。又由 (2) 得到

$$
                  250t^{2j+4}\mathcal R_j\in\mathbb Z .\tag{17}
$$


## 3. 有理根估计中的阶数依赖

若 $n\ge1,\ \mathcal R_n=0,\ \mathcal R_{n-1}=\theta\in\mathbb Q$，则

$$
 \log Q\le4\log\mathcal H(\theta)+O((n+1)^2) \qquad(Q>0). \tag{18}
$$

这里 $\mathcal H$ 是既约分子分母绝对值的最大值。由克拉默法则，$X,E$ 是 $Q$ 的多项式，关于 $\theta$ 仿射，公分母为非零常行列式。用 (15) 和多项式系数一范数的次乘性，分母及各分子的系数一范数至多 $\exp(O((n+1)^2))$。

将二式代入 (13)。按 $X,E$ 的总次数计，$J,K,A_0,C_0$ 的次数分别至多为 $0,1,1,2$，故 $\mathcal D$ 的次数至多为 4。前文用的上界 6 在这里可收紧为 4。代入既约的 $\theta$ 后，清分母只需原式的固定分母、行列式的四次方和 $\theta$ 分母的四次方。所得整系数多项式的一范数至多
$\exp(O((n+1)^2))\mathcal H(\theta)^4$。在 $Q=4$ 处它不为零，因为此处代入的两值都是有理数，而前文第 6 节对所有有理数对排除了 (13)。故有理根定理给出 (18)。

## 4. 选择阶数

令 $V=\log s,\ T=\log t,\ R=\log Q$。证明 (U) 只需考虑 $H/s$ 充分小的解。其余解的左端有绝对上界，可以增大 $C$ 一并处理。因 $t\le H$，当 $H/s\to0$ 时，$S\to\infty,\ Z/S^2\to0$。前文第 2 节直到 $X\gg Q/t^4$ 的推导只需这两个条件，与 $t$ 的增长率无关。于是

$$
 Q\asymp S/m,\qquad m\gg1,\qquad
 \log(s/H)\le R/2+O(1),\qquad R\le V+O(1).
$$

第三式来自 $W\sim S,\ Q=W^2/(u+v)^2$ 和 $u+v\le 2H/t$。特别地 $R\to\infty$。又

$$
 R-4T-O(1)\le\log X=2(V-T-R)+O(1),\qquad
 3R\le 2V+2T+O(1).\tag{19}
$$

若 $R\le16T$，则 $R^2\le16VT+O(V)$，已足够。以下设 $R>16T$。由 (19) 得 $X\gg Q^{3/4}$，所以 $X\to\infty$，且 (4) 给出 $Qm/S\to1/2$，可以使用上文的解析分支。

取

$$
 \lambda=\frac18+\frac{T}{R},\qquad
 n=\left\lceil\frac{\log X}{R}-\lambda\right\rceil .
$$

因为 $1/8\le\lambda<3/16$，$R$ 充分大时 $n\ge1$，且

$$
 Q^{n-1+\lambda}<X\le Q^{n+\lambda},\qquad
 n\le\frac{2V}{R}-\frac98-\frac{3T}{R}+O(1/R).\tag{20}
$$

对 $j=n,n-1$ 应用 (16)，得

$$
 |\mathcal R_n|\le e^{O((n+1)^2)}Q^{-\lambda},\qquad
 |\mathcal R_{n-1}|\le e^{O((n+1)^2)}Q^\lambda.
$$


* 若 $\mathcal R_n\ne0$，(17) 给出 $\lambda R\le(2n+4)T+O((n+1)^2)$，也就是
$R\le(16n+24)T+O((n+1)^2)$。
* 若 $\mathcal R_n=0$，由 (17) 有 $\log\mathcal H(\theta)\le\lambda R+(2n+2)T+O((n+1)^2)$。代入 (18) 得 $R\le R/2+(8n+12)T+O((n+1)^2)$，结论相同。

最后，$n+1=O(V/R)$。将刚得的不等式乘 $R$，再用 (20)、(19)，得到

$$
 \begin{aligned}
 R^2
 &\le (32V+6R-48T)T+O(V^2/R)\\
 &\le 36VT+O(V^2/R).
 \end{aligned}
$$

因为 $T\le V,\ R\le V+O(1)$，前面的 $O(T)$ 也被吸收。若 $R>6\sqrt{VT}$，两边相减再乘 $R$，即有
$(R-6\sqrt{VT})^3\le R(R^2-36VT)\ll V^2$。所以
$R\le 6\sqrt{VT}+O(V^{2/3})$，再由 $\log(s/H)\le R/2+O(1)$ 即得 (U)。

这个估计排除了一大类趋向对角线的候选点。若 $H$ 与 $s$ 同阶，或 $t$ 增长过快，(U) 可以完全没有排除力。对一个固定的低高度点，也不能凭此渐近结论判定它是否存在。
