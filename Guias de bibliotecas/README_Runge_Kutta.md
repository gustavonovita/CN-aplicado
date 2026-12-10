# Método de Runge-Kutta (RK1, RK2, RK3, RK4 e RK5)

Guia de consulta de Cálculo Numérico para resolução de equações diferenciais ordinárias (EDOs) em Python. O foco é o RK4 clássico, com comparação entre diferentes ordens.

## 1. Fundamentação matemática

Um problema de valor inicial (PVI) tem a forma

$$
\frac{dy}{dx}=f(x,y),\qquad y(x_0)=y_0.
$$

O objetivo é aproximar a solução nos pontos $x_n=x_0+nh$. O passo $h$ define a distância entre pontos consecutivos. Se forem desejados $N$ passos uniformes, use

$$
h=\frac{x_f-x_0}{N}.
$$

Integrando a EDO em um intervalo:

$$
y(x_{n+1})=y(x_n)+\int_{x_n}^{x_n+h} f(x,y(x))\,dx.
$$

Os métodos de Runge-Kutta aproximam essa integral por uma combinação ponderada de inclinações, sem exigir derivadas de ordem superior de $f$. Neste documento, os $k_i$ são inclinações, **sem** o fator $h$ incorporado.

## 2. Runge-Kutta de primeira ordem — Euler

$$
k_1=f(x_n,y_n)
$$

$$
\boxed{y_{n+1}=y_n+hk_1}
$$

```python
k1 = f(x, y)
y_novo = y + h*k1
```

Uma avaliação da função por passo. Erro global $O(h)$.

## 3. Runge-Kutta de segunda ordem

Uma família de métodos de segunda ordem é dada por

$$
k_1=f(x_n,y_n),\qquad k_2=f(x_n+\alpha h,y_n+\alpha hk_1)
$$

$$
y_{n+1}=y_n+h\left[\left(1-\frac{1}{2\alpha}\right)k_1+\frac{k_2}{2\alpha}\right],\quad \alpha\ne0.
$$

### 3.1. Heun (Euler melhorado, trapézio explícito)

$$
\begin{aligned}
k_1&=f(x_n,y_n)\\
k_2&=f(x_n+h,y_n+hk_1)\\
y_{n+1}&=y_n+\frac h2(k_1+k_2)
\end{aligned}
$$

```python
k1 = f(x, y)
k2 = f(x+h, y+h*k1)
y_novo = y + h*(k1+k2)/2
```

### 3.2. Ponto médio (RK2 padrão do programa)

$$
\begin{aligned}
k_1&=f(x_n,y_n)\\
k_2&=f(x_n+h/2,y_n+hk_1/2)\\
y_{n+1}&=y_n+hk_2
\end{aligned}
$$

```python
k1 = f(x, y)
k2 = f(x+h/2, y+h*k1/2)
y_novo = y + h*k2
```

### 3.3. Ralston

$$
\begin{aligned}
k_1&=f(x_n,y_n)\\
k_2&=f(x_n+2h/3,y_n+2hk_1/3)\\
y_{n+1}&=y_n+\frac h4(k_1+3k_2)
\end{aligned}
$$

```python
k1 = f(x, y)
k2 = f(x+2*h/3, y+2*h*k1/3)
y_novo = y + h*(k1+3*k2)/4
```

Todos os três métodos possuem erro global $O(h^2)$, mas diferentes constantes de erro.

## 4. Runge-Kutta de terceira ordem — Kutta

$$
\begin{aligned}
k_1&=f(x_n,y_n)\\
k_2&=f(x_n+h/2,y_n+hk_1/2)\\
k_3&=f(x_n+h,y_n-hk_1+2hk_2)\\
y_{n+1}&=y_n+\frac h6(k_1+4k_2+k_3)
\end{aligned}
$$

```python
k1 = f(x, y)
k2 = f(x+h/2, y+h*k1/2)
k3 = f(x+h, y-h*k1+2*h*k2)
y_novo = y + h*(k1+4*k2+k3)/6
```

## 5. Runge-Kutta de quarta ordem — RK4 clássico

$$
\begin{aligned}
k_1&=f(x_n,y_n)\\
k_2&=f\left(x_n+\frac h2,y_n+\frac h2k_1\right)\\
k_3&=f\left(x_n+\frac h2,y_n+\frac h2k_2\right)\\
k_4&=f(x_n+h,y_n+hk_3)
\end{aligned}
$$

$$
\boxed{y_{n+1}=y_n+\frac h6(k_1+2k_2+2k_3+k_4)}
$$

$$
x_{n+1}=x_n+h
$$

- $k_1$: inclinação inicial.
- $k_2$: inclinação no ponto médio estimado usando $k_1$.
- $k_3$: inclinação no ponto médio estimado usando $k_2$.
- $k_4$: inclinação no final do intervalo estimado usando $k_3$.

A média ponderada dessas inclinações aproxima a taxa de variação ao longo do passo.

```python
def rk4_passo(f, x, y, h):
    k1 = f(x, y)
    k2 = f(x+h/2, y+h*k1/2)
    k3 = f(x+h/2, y+h*k2/2)
    k4 = f(x+h, y+h*k3)
    return y + h*(k1+2*k2+2*k3+k4)/6
```

Não atualize `y` nem `x` entre os cálculos de `k1` a `k4`. Atualize somente depois de calcular todas as inclinações.

## 6. Exemplo manual de RK4

Considere $y'=y$, $y(0)=1$, $h=0{,}1$. A solução exata é $y(x)=e^x$.

$$
\begin{aligned}
k_1&=1\\
k_2&=1+0{,}05(1)=1{,}05\\
k_3&=1+0{,}05(1{,}05)=1{,}0525\\
k_4&=1+0{,}1(1{,}0525)=1{,}10525
\end{aligned}
$$

$$
y_1=1+\frac{0{,}1}{6}(1+2\cdot1{,}05+2\cdot1{,}0525+1{,}10525)
$$

$$
\boxed{y(0{,}1)\approx1{,}1051708333}
$$

O valor exato é $1{,}1051709181$, com erro absoluto aproximado de $8{,}47\times10^{-8}$ neste passo. Para continuar, use $x_1=0{,}1$ e $y_1$ como dados iniciais do próximo passo.

## 7. Formulação geral e tabela de Butcher

Um Runge-Kutta explícito de $s$ estágios pode ser escrito como

$$
k_i=f\left(x_n+c_i h,y_n+h\sum_{j=1}^{i-1}a_{ij}k_j\right),\qquad i=1,\ldots,s.
$$

$$
y_{n+1}=y_n+h\sum_{i=1}^{s}b_i k_i.
$$

Os coeficientes são organizados em uma tabela de Butcher:

$$
\begin{array}{c|c}
c&A\\ \hline &b^T
\end{array}
$$

Para o RK4 clássico:

$$
\begin{array}{c|cccc}
0&0&0&0&0\\
1/2&1/2&0&0&0\\
1/2&0&1/2&0&0\\
1&0&0&1&0\\ \hline
&1/6&1/3&1/3&1/6
\end{array}
$$

$A$ contém os coeficientes das inclinações anteriores, $c$ os deslocamentos na variável independente e $b$ os pesos finais. O número de estágios não é necessariamente igual à ordem.

## 8. Runge-Kutta de quinta ordem — Cash-Karp

A implementação emprega os seis estágios do par Cash-Karp 5(4), utilizando os pesos de quinta ordem para avançar a solução.

$$
\begin{aligned}
k_1&=f(x,y)\\
k_2&=f(x+h/5,y+hk_1/5)\\
k_3&=f(x+3h/10,y+h(3k_1/40+9k_2/40))\\
k_4&=f(x+3h/5,y+h(3k_1/10-9k_2/10+6k_3/5))\\
k_5&=f(x+h,y+h(-11k_1/54+5k_2/2-70k_3/27+35k_4/27))\\
k_6&=f(x+7h/8,y+h(1631k_1/55296+175k_2/512\\
&\quad+575k_3/13824+44275k_4/110592+253k_5/4096))
\end{aligned}
$$

$$
y^{(5)}=y+h\left(\frac{37k_1}{378}+\frac{250k_3}{621}+\frac{125k_4}{594}+\frac{512k_6}{1771}\right).
$$

Os pesos embutidos de quarta ordem são

$$
b^{(4)}=\left(\frac{2825}{27648},0,\frac{18575}{48384},\frac{13525}{55296},\frac{277}{14336},\frac14\right).
$$

A diferença entre as aproximações de quarta e quinta ordem estima o erro local. O código fornecido usa passo nominal fixo, não implementa a adaptação automática.

## 9. Código Python completo

Instale o NumPy:

```bash
pip install numpy
```

Salve o código abaixo como `runge_kutta.py`.

```python
import numpy as np

# Coeficientes de Butcher: A, b, c
METODOS = {
    'RK1': ([[0]], [1], [0]),
    'Heun': ([[0,0],[1,0]], [1/2,1/2], [0,1]),
    'RK2': ([[0,0],[1/2,0]], [0,1], [0,1/2]),
    'Ralston': ([[0,0],[2/3,0]], [1/4,3/4], [0,2/3]),
    'RK3': ([[0,0,0],[1/2,0,0],[-1,2,0]],
            [1/6,2/3,1/6], [0,1/2,1]),
    'RK4': ([[0,0,0,0],[1/2,0,0,0],[0,1/2,0,0],[0,0,1,0]],
            [1/6,1/3,1/3,1/6], [0,1/2,1/2,1]),
    'RK5': ([[0,0,0,0,0,0], [1/5,0,0,0,0,0],
             [3/40,9/40,0,0,0,0], [3/10,-9/10,6/5,0,0,0],
             [-11/54,5/2,-70/27,35/27,0,0],
             [1631/55296,175/512,575/13824,44275/110592,253/4096,0]],
            [37/378,0,250/621,125/594,0,512/1771],
            [0,1/5,3/10,3/5,1,7/8])
}

def passo_rk(f, x, y, h, metodo='RK4'):
    A, b, c = METODOS[metodo]
    y = np.asarray(y, dtype=float)
    k = []
    for i in range(len(b)):
        estado = y.copy()
        for j in range(i):
            estado += h*A[i][j]*k[j]
        ki = np.asarray(f(x+c[i]*h, estado), dtype=float)
        if ki.shape != y.shape:
            raise ValueError('Dimensoes de f e y0 incompatíveis.')
        k.append(ki)
    return y + h*sum((bi*ki for bi,ki in zip(b,k)), np.zeros_like(y))

def runge_kutta(f, x0, y0, xf, h, ordem=4, metodo=None):
    if not np.isfinite([x0,xf,h]).all() or h <= 0 or xf < x0:
        raise ValueError('Use h > 0 e xf >= x0, com valores finitos.')
    metodo = metodo if metodo is not None else f'RK{ordem}'
    if metodo not in METODOS:
        raise ValueError('Metodo nao implementado.')
    x = float(x0)
    y = np.asarray(y0, dtype=float)
    X, Y = [x], [y.copy()]
    while x < xf:
        xnovo = min(x+h, xf)
        if xnovo <= x:
            raise ValueError('Passo pequeno demais para a precisao numerica.')
        y = passo_rk(f, x, y, xnovo-x, metodo)
        x = xnovo
        if not np.isfinite(y).all():
            raise FloatingPointError('Solucao nao finita.')
        X.append(x)
        Y.append(y.copy())
    return np.array(X), np.array(Y)

if __name__ == '__main__':
    for p in range(1,6):
        x,y = runge_kutta(lambda x,y:y,0,1,1,0.1,ordem=p)
        print(p, y[-1], abs(np.e-y[-1]))
```

## 10. Como utilizar o programa

```python
from runge_kutta import runge_kutta

def f(x, y):
    return y

X, Y = runge_kutta(f, x0=0, y0=1, xf=1, h=0.1, ordem=4)
print(X[-1], Y[-1])
```

| Parâmetro | Significado |
|---|---|
| `f` | Função que representa a derivada, com assinatura `f(x,y)` |
| `x0` | Valor inicial da variável independente |
| `y0` | Condição inicial escalar ou vetorial |
| `xf` | Valor final da variável independente |
| `h` | Passo nominal positivo |
| `ordem` | Inteiro de 1 a 5; padrão 4 |
| `metodo` | Nome opcional que substitui a seleção por ordem: `Heun`, `Ralston`, `RK1`, `RK2`, `RK3`, `RK4`, `RK5` |

A função retorna `X` (pontos da malha) e `Y` (solução aproximada nesses pontos). `Y[-1]` é a solução no ponto final.

`passo_rk` percorre as linhas da tabela de Butcher; `estado` é uma cópia de `y` acrescida das contribuições dos estágios anteriores. Cada `ki` é guardado em `k`. A soma ponderada final calcula o novo estado. O laço em `runge_kutta` repete esse processo e encurta o último passo quando necessário para chegar a `xf`.

Para mudar o método:

```python
X, Y = runge_kutta(f, 0, 1, 1, 0.1, ordem=3)
X, Y = runge_kutta(f, 0, 1, 1, 0.1, metodo='Heun')
X, Y = runge_kutta(f, 0, 1, 1, 0.1, metodo='Ralston')
```

## 11. Comparação numérica das ordens

Para $y'=y$, $y(0)=1$, $h=0{,}1$ e $x_f=1$, o valor exato é $e\approx2{,}718281828459$.

| Método | Solução em x=1 | Erro absoluto |
|---|---:|---:|
| RK1 | 2.593742460100 | 1.24539e-1 |
| RK2 | 2.714080846608 | 4.20098e-3 |
| RK3 | 2.718177262482 | 1.04566e-4 |
| RK4 | 2.718279744135 | 2.08432e-6 |
| RK5 | 2.718281824549 | 3.91030e-9 |

Resultados obtidos executando o programa.

### Gráfico de comparação

Instale `matplotlib` com `pip install matplotlib`.

```python
import numpy as np
import matplotlib.pyplot as plt
from runge_kutta import runge_kutta

xx = np.linspace(0, 1, 200)
plt.plot(xx, np.exp(xx), 'k-', label='Exata')
for p in range(1, 6):
    X, Y = runge_kutta(lambda x,y: y, 0, 1, 1, 0.1, ordem=p)
    plt.plot(X, Y, '--o', label=f'RK{p}')
plt.xlabel('x')
plt.ylabel('y')
plt.legend()
plt.grid()
plt.show()
```

## 12. Sistemas de EDOs e equações de ordem superior

O mesmo algoritmo pode integrar vetores, desde que `f` devolva um vetor com as mesmas dimensões do estado inicial.

Considere o oscilador harmônico:

$$
m\frac{d^2u}{dt^2}+ku=0.
$$

Definindo $v=du/dt$:

$$
\begin{cases}
u'=v\\
v'=-\dfrac{k}{m}u
\end{cases}
$$

$$
\mathbf{Y}=\begin{bmatrix}u\\v\end{bmatrix},\quad
\mathbf{F}(t,\mathbf{Y})=\begin{bmatrix}v\\-ku/m\end{bmatrix}.
$$

```python
import numpy as np
from runge_kutta import runge_kutta

m, k = 2.0, 8.0

def f(t, Y):
    u, v = Y
    return np.array([v, -k*u/m])

T, Y = runge_kutta(f, 0, [1, 0], 10, 0.01, ordem=4)
u = Y[:, 0]
v = Y[:, 1]
```

A condição inicial é $u(0)=1$, $v(0)=0$. A solução exata é $u(t)=\cos(2t)$, $v(t)=-2\sin(2t)$.

Uma EDO de ordem $m$ resolvida em relação à derivada de maior ordem pode ser convertida em um sistema de $m$ equações de primeira ordem. A ordem da EDO não é a ordem de precisão do método numérico.

## 13. Erro, convergência e estabilidade

Para um método de ordem $p$, sob hipóteses adequadas de regularidade e estabilidade:

$$
E_{local}=O(h^{p+1}),\qquad E_{global}=O(h^p).
$$

O erro absoluto e o relativo percentual são

$$
E_a=|y_{exato}-y_{num}|,\qquad E_r=100\frac{E_a}{|y_{exato}|}\quad(y_{exato}\ne0).
$$

| Método | Estágios | Erro local | Erro global |
|---|---:|---|---|
| RK1 | 1 | $O(h^2)$ | $O(h)$ |
| RK2 | 2 | $O(h^3)$ | $O(h^2)$ |
| RK3 | 3 | $O(h^4)$ | $O(h^3)$ |
| RK4 | 4 | $O(h^5)$ | $O(h^4)$ |
| RK5 Cash-Karp | 6 | $O(h^6)$ | $O(h^5)$ |

Ao dividir $h$ por 2, o erro global tende a diminuir por um fator $2^p$ no regime assintótico. Para estimar o erro da solução mais fina sem solução exata, compare os resultados no mesmo ponto:

$$
E_{h/2}\approx\frac{|y_{h/2}-y_h|}{2^p-1}.
$$

Para RK4, o denominador é 15.

```python
_, Yh = runge_kutta(f, 0, [1,0], 10, 0.1, ordem=4)
_, Yh2 = runge_kutta(f, 0, [1,0], 10, 0.05, ordem=4)
erro_estimado = np.abs(Yh2[-1]-Yh[-1])/15
print(erro_estimado)
```

### Estabilidade

Para a equação teste $y'=\lambda y$, o RK4 produz $y_{n+1}=R(z)y_n$, com $z=h\lambda$ e

$$
R(z)=1+z+\frac{z^2}{2}+\frac{z^3}{6}+\frac{z^4}{24}.
$$

A estabilidade absoluta requer $|R(z)|\leq1$. No eixo real negativo, o intervalo é aproximadamente $-2{,}7853\leq z\leq0$. Métodos explícitos podem exigir passos muito pequenos em problemas rígidos.

## 14. Passo adaptativo e tolerância

Ao contrário de métodos de busca de raízes, um RK de passo fixo não termina quando duas soluções consecutivas ficam próximas: ele integra até o ponto final. Para controle automático de erro, use um par embutido como RK45 de Dormand-Prince, disponível no SciPy:

```python
from scipy.integrate import solve_ivp

sol = solve_ivp(lambda t,y: y, (0,1), [1], method='RK45',
                rtol=1e-6, atol=1e-9)
if not sol.success:
    raise RuntimeError(sol.message)
print(sol.y[0,-1])
```

Instalação: `pip install scipy`. O RK45 do SciPy não é o Cash-Karp implementado neste repositório. O controle de erro local não garante uma tolerância global igual ao valor informado.

## 15. Resumo de consulta

- Isole a derivada na forma $y'=f(x,y)$.
- Informe a condição inicial, o intervalo e o passo.
- Use `ordem=4` para o RK4 clássico; altere para 1, 2, 3 ou 5 se necessário.
- Confira o resultado refinando a malha e comparando as soluções.
- Para EDOs de ordem superior, transforme em um sistema de primeira ordem.
- O programa usa passos positivos, integração crescente e aritmética real; não possui controle adaptativo interno nem limite máximo de passos.
