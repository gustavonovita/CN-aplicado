import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# 1. PARÂMETROS FÍSICOS E NUMÉRICOS
# ==========================================
L = 0.005          # Semiespessura da parede (m)
k = 4.0            # Condutividade térmica (W/m.K)
rho = 10500.0      # Densidade (kg/m3)
Cp = 300.0         # Calor específico (J/kg.K)
alpha = k / (rho * Cp) # Difusividade térmica (m2/s)

T_inf = 300.0      # Temperatura do fluido externo (°C)
T_i = 1000.0       # Temperatura inicial uniforme (°C)
q_dot = 3e8        # Taxa de geração interna (W/m3) - CASO 2

h = 30000.0        # Coeficiente de convecção (W/m2.K)
Bi = (h * L) / k   # Número de Biot

# Parâmetros de Malha (Diferenças Finitas)
N_nodes = 51       # Número de nós (incluindo contornos)
dx = L / (N_nodes - 1)
dt = 0.05          # Passo de tempo (s)
t_final = 5.0      # Tempo total de simulação (s)
N_steps = int(t_final / dt)
Fo = (alpha * dt) / (dx**2) # Número de Fourier de malha

# ==========================================
# 2. FUNÇÕES NUMÉRICAS BÁSICAS
# ==========================================
def thomas_algorithm(a, b, c, d):
    """Algoritmo de Thomas para sistemas tridiagonais."""
    n = len(d)
    c_prime = np.zeros(n)
    d_prime = np.zeros(n)
    x = np.zeros(n)
    
    c_prime[0] = c[0] / b[0]
    d_prime[0] = d[0] / b[0]
    
    for i in range(1, n):
        m = 1.0 / (b[i] - a[i] * c_prime[i - 1])
        if i < n - 1:
            c_prime[i] = c[i] * m
        d_prime[i] = (d[i] - a[i] * d_prime[i - 1]) * m
        
    x[-1] = d_prime[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d_prime[i] - c_prime[i] * x[i + 1]
    return x

def get_eigenvalues(Bi, num_roots=50):
    """Encontra raízes de lambda*sin(lambda) = Bi*cos(lambda) por bissecção."""
    roots = []
    for i in range(num_roots):
        left = i * np.pi + 1e-5
        right = (i + 0.5) * np.pi - 1e-5
        for _ in range(50):
            mid = (left + right) / 2
            f_mid = mid * np.sin(mid) - Bi * np.cos(mid)
            f_left = left * np.sin(left) - Bi * np.cos(left)
            if f_mid * f_left < 0:
                right = mid
            else:
                left = mid
        roots.append((left + right) / 2)
    return np.array(roots)

# ==========================================
# 3. SOLUÇÃO EXATA (SEM GERAÇÃO)
# ==========================================
lambdas = get_eigenvalues(Bi)
x_dim = np.linspace(0, L, N_nodes)
x_star = x_dim / L

def exact_solution(t):
    Fo_t = (alpha * t) / (L**2)
    theta = np.zeros_like(x_star)
    for lam in lambdas:
        C_n = (4 * np.sin(lam)) / (2 * lam + np.sin(2 * lam))
        theta += C_n * np.cos(lam * x_star) * np.exp(-(lam**2) * Fo_t)
    return T_inf + theta * (T_i - T_inf)

# ==========================================
# 4. SOLUÇÃO NUMÉRICA IMPLÍCITA 1D
# ==========================================
def solve_numeric(q_geracao):
    T = np.ones(N_nodes) * T_i
    history = [T.copy()]
    
    # Montagem dos vetores das diagonais (Matriz [A])
    a_diag = np.zeros(N_nodes) # Subdiagonal (-Fo)
    b_diag = np.zeros(N_nodes) # Principal (1 + 2Fo)
    c_diag = np.zeros(N_nodes) # Superdiagonal (-Fo)
    
    # Nó 1 (Simetria adiabática)
    b_diag[0] = 1.0 + 2.0 * Fo
    c_diag[0] = -2.0 * Fo
    
    # Nós internos
    for i in range(1, N_nodes - 1):
        a_diag[i] = -Fo
        b_diag[i] = 1.0 + 2.0 * Fo
        c_diag[i] = -Fo
        
    # Nó N (Convecção)
    a_diag[-1] = -2.0 * Fo
    b_diag[-1] = 1.0 + 2.0 * Fo + 2.0 * Fo * Bi
    
    A_term = (q_geracao * dt) / (rho * Cp)
    
    # Loop de Tempo
    for n in range(N_steps):
        d_vet = np.zeros(N_nodes)
        
        # Vetor {b} = T_p + A
        for i in range(N_nodes - 1):
            d_vet[i] = T[i] + A_term
        
        # Vetor {b} nó de contorno
        d_vet[-1] = T[-1] + A_term + 2.0 * Fo * Bi * T_inf
        
        # Resolver sistema via Thomas
        T = thomas_algorithm(a_diag, b_diag, c_diag, d_vet)
        history.append(T.copy())
        
    return np.array(history)

# ==========================================
# 5. EXECUÇÃO E VALIDAÇÃO
# ==========================================
# Caso 1: Validação (q = 0)
hist_num_val = solve_numeric(0.0)
T_exact_1s = exact_solution(1.0)
T_exact_final = exact_solution(t_final)

# Caso 2: Com Geração (q = q_dot)
hist_num_gen = solve_numeric(q_dot)

# ==========================================
# 6. REPRESENTAÇÕES VISUAIS
# ==========================================
plt.style.use('ggplot')
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# Plot 1: Validação Analítica vs Numérica (Sem Geração)
ax1.plot(x_dim*1000, T_exact_1s, 'k-', lw=2, label='Exata (t=1s)')
ax1.plot(x_dim*1000, hist_num_val[int(1.0/dt)], 'ro', markevery=3, label='Numérica (t=1s)')
ax1.plot(x_dim*1000, T_exact_final, 'k--', lw=2, label=f'Exata (t={t_final}s)')
ax1.plot(x_dim*1000, hist_num_val[-1], 'b^', markevery=3, label=f'Numérica (t={t_final}s)')
ax1.set_title('Validação do Modelo Sem Geração ($\dot{q} = 0$)')
ax1.set_xlabel('Posição a partir do centro (mm)')
ax1.set_ylabel('Temperatura (°C)')
ax1.legend()

# Plot 2: Perfil Evolutivo Com Geração
tempos_plot = [0, 0.5, 1.0, 2.0, t_final]
colors = plt.cm.viridis(np.linspace(0, 1, len(tempos_plot)))
for i, t in enumerate(tempos_plot):
    idx = int(t/dt)
    ax2.plot(x_dim*1000, hist_num_gen[idx], color=colors[i], lw=2, label=f't = {t} s')

ax2.set_title('Evolução Térmica com Geração Interna no Combustível')
ax2.set_xlabel('Posição a partir do centro (mm)')
ax2.set_ylabel('Temperatura (°C)')
ax2.legend()
plt.tight_layout()
plt.show()

# Mapa de calor 2D (Tempo x Espaço)
plt.figure(figsize=(10, 5))
plt.imshow(hist_num_gen, aspect='auto', cmap='inferno', origin='lower',
           extent=[0, L*1000, 0, t_final])
plt.colorbar(label='Temperatura (°C)')
plt.title('Mapa de Cores: Temperatura ao longo do Espaço e do Tempo')
plt.xlabel('Posição (mm)')
plt.ylabel('Tempo (s)')
plt.show()