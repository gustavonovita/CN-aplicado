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
