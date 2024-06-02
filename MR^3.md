## Вступление
Multiple Relatively Robust Representations ($MR^3$) - алгоритм, решающий Tridiagonal Symmetric Eigenvalue Problem ($TSEP$). Подробней о том, как именно он работает и вообще вся данная статья в деталях будет находиться в отдельном pdf-файле. Сейчас нам лишь важно рассмотреть, какие существуют способы использовать данный алгоритм для решения Bidiagonal Singular Value Decomposition ($BSVD$), и как мы их имплементировали. За основу взята [данная диссертация](https://d-nb.info/1002687853/34), 3-я глава.
## Black Box Approaches
Вообще, как вы могли заметить, сам $MR^3$ не решает $BSVD$; стало быть, нам необходимо каким-либо способом преобразовать исходную матрицу $A_{nxn}$ к бидиагональному виду, обозначим его $B_{nxn}$. 
$$\mathbf{B} = diag(a_1, \ldots, a_n) + diag_{+1}(b_1, \ldots, b_{n-1}).$$

$$\mathbf{B} = \mathbf{U} \Sigma \mathbf{V}^*$$

$$\mathbf{U}^* \mathbf{U} = \mathbf{V}^* \mathbf{V} = \mathbf{I}\ ,  \\Sigma = \text{diag}(\sigma_1, \ldots, \sigma_n)\  \\sigma_1 \leq \cdots \leq \sigma_n\.$$

Далее встаёт вопрос: а как привести свести решение $BSVD$ К ($TSEP$), чтобы его обработал $MR^3$?
Существуют 2 простых способа, однако доказано (см. диссертацию), что они не годятся для BSVD. Как раз один из них мы и имплементируем, доказав его непригодность.

### Нормальные уравнения
Зададим 2 уравнения:
$$\mathbf{BB}^* = \mathbf{U} \Sigma^2 \mathbf{U}^* \quad , \quad \mathbf{B}^* \mathbf{B} = \mathbf{V} \Sigma^2 \mathbf{V}^*$$
Обе получившиеся матрицы являются тридиагональными.

$$\mathbf{B}\mathbf{B}^* = diag(a_1^2 + b_1^2, \ldots, a_{n-1}^2 + b_{n-1}^2, a_n^2)  + diag_{\pm 1}(a_2 b_1, \ldots, a_n b_{n-1}) $$

$$\mathbf{B}^* \mathbf{B} = diag(a_1^2, a_2^2 + b_1^2, \ldots, a_n^2 + b_{n-1}^2) + diag_{\pm 1}(a_1 b_1, \ldots, a_{n-1} b_{n-1}) $$
### Матрица Голуба-Кахана

Имея бидиагональную матрицу $\mathbf{B}$ можно рассмотреть задачу нахождения нахождения сингулярных векторов на матрице 

$$\begin{bmatrix}
0 & \mathbf{B} \\
\mathbf{B}^* & 0
\end{bmatrix}$$

Если $\mathbf{B} = \mathbf{U} \Sigma \mathbf{V}^* $
,то $\mathbf{B}^* = \mathbf{V} \Sigma \mathbf{U}^*$
Эти два равенства позволяют сделать следующее разложение:

$$\begin{bmatrix}
0 & \mathbf{B} \\
\mathbf{B}^* & 0
\end{bmatrix}
 = \mathbf{J} 
\begin{bmatrix}
\Sigma & 0 \\
0 & \Sigma
\end{bmatrix}
\Sigma^*
 \quad при \quad \mathbf{J} = \frac{1}{\sqrt{2}}
\begin{bmatrix}
\mathbf{U} & \mathbf{U} \\
-\mathbf{V} & \mathbf{V}
\end{bmatrix}.$$

Пермутацией этой матрицы можно получить матрицу Голуба-Кахана
$$T_{GK}(B) = diag_{+1}(a_1, b_1, a_2, b_2, \ldots, a_{n-1}, b_{n-1}, a_n)$$

$$\text{Сингулярная тройка } (\sigma, u, v) \text{ матрицы } \mathbf{B} \quad
||u|| = ||v|| = 1$$

Взаимно однозначна с собственной парой $(\pm\sigma , q)$ матрицы $T_{GK}(B)$, при 
$||q|| = 1$,
$\sqrt{2} q = P_{ps}$
$\begin{bmatrix}
\mathbf{U} & \mathbf{U} \\
-\mathbf{V} & \mathbf{V}
\end{bmatrix}.$
$\begin{bmatrix}
 u \\
 v
 \end{bmatrix}$