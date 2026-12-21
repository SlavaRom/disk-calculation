import cmath
import copy
import math
import sys
import warnings

from scipy.interpolate import interp1d
from sympy import *
from math import cos, cosh, sin, sinh, exp, pi
from numpy import sign, abs, zeros
from scipy import integrate
import numpy.linalg as lp
import matplotlib.pyplot as plt
from matplotlib.path import Path
import numpy as np
from scipy.optimize import fsolve
from scipy.ndimage import label as nd_label, distance_transform_edt
from bisect import bisect_left
from scipy.special import hyp1f1


def S(i, x):
    if i == 1:
        return (cosh(x) + cos(x)) / 2
    elif i == 2:
        return (sinh(x) + sin(x)) / 2
    elif i == 3:
        return (cosh(x) - cos(x)) / 2
    elif i == 4:
        return (sinh(x) - sin(x)) / 2


def GenerateMatrixWithExp(beta):
    matrix = np.array([[np.exp(-beta * l1) * S(3, beta * l1) / (beta ** 2),
                 np.exp(-beta * l1) * S(4, beta * l1) / (beta ** 3),
                 -np.exp(-beta * l1) * S(1, beta * l1),
                 -np.exp(-beta * l1) * S(2, beta * l1) / beta,
                 -np.exp(-beta * l1) * S(3, beta * l1) / (beta ** 2),
                 -np.exp(-beta * l1) * S(4, beta * l1) / (beta ** 3)],
                [np.exp(-beta * l1) * S(2, beta * l1) / beta,
                 np.exp(-beta * l1) * S(3, beta * l1) / (beta ** 2),
                 -np.exp(-beta * l1) * beta * S(4, beta * l1),
                 -np.exp(-beta * l1) * S(1, beta * l1),
                 -np.exp(-beta * l1) * S(2, beta * l1) / beta,
                 -np.exp(-beta * l1) * S(3, beta * l1) / (beta ** 2)],
                [(1.0 / (beta ** 4)) * (S(1, beta * l1) -
                        J1 * (beta ** 3) * S(2,beta * l1)),
                 (1.0 / (beta ** 4)) * (S(2, beta * l1) / beta
                - J1 * (beta ** 2) * S(3, beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 2) * S(3, beta * l1)),
                 (1.0 / (beta ** 4)) * (-beta * S(4, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(1, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(2, beta * l1) / beta)],
                [(1.0 / (beta ** 4)) * (beta * S(4, beta * l1) + M1 *
                                        (beta ** 2) * S(3,
                                                        beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         S(1, beta * l1) + M1 * beta * S(4,
                                                         beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 3) * S(2, beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 2) * S(3, beta * l1)),
                 (1.0 / (beta ** 4)) * (-beta * S(4, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(1, beta * l1))],
                [0, 0, np.exp(-beta) * S(1, beta),
                 np.exp(-beta) * S(2, beta) / beta,
                 np.exp(-beta) * S(3, beta) / (beta ** 2),
                 np.exp(-beta) * S(4, beta) / (beta ** 3)],
                [0, 0, np.exp(-beta) * beta * S(4, beta),
                 np.exp(-beta) * S(1, beta),
                 np.exp(-beta) * S(2, beta) / beta,
                 np.exp(-beta) * S(3, beta) / (beta ** 2)],
                ])
    return matrix


def GenerateMatrix(beta):
    matrix = np.array([[S(3, beta * l1) / (beta ** 2),
                 S(4, beta * l1) / (beta ** 3),
                 -S(1, beta * l1),
                 -S(2, beta * l1) / beta,
                 -S(3, beta * l1) / (beta ** 2),
                 -S(4, beta * l1) / (beta ** 3)],
                [S(2, beta * l1) / beta,
                 S(3, beta * l1) / (beta ** 2),
                 -beta * S(4, beta * l1),
                 -S(1, beta * l1),
                 -S(2, beta * l1) / beta,
                 -S(3, beta * l1) / (beta ** 2)],
                [(1.0 / (beta ** 4)) * (S(1, beta * l1) - M1 *
                            J1 * (beta ** 3) * S(2,beta * l1)),
                 (1.0 / (beta ** 4)) * (S(2, beta * l1) / beta
                        - M1 * J1 * (beta ** 2) * S(3,beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 2) * S(3, beta * l1)),
                 (1.0 / (beta ** 4)) * (-beta * S(4, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(1, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(2, beta * l1) / beta)],
                [(1.0 / (beta ** 4)) * (beta * S(4, beta * l1) + M1 *
                                (beta ** 2) * S(3,beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         S(1, beta * l1) + M1 * beta * S(4,
                                                         beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 3) * S(2, beta * l1)),
                 (1.0 / (beta ** 4)) * (
                         -(beta ** 2) * S(3, beta * l1)),
                 (1.0 / (beta ** 4)) * (-beta * S(4, beta * l1)),
                 (1.0 / (beta ** 4)) * (-S(1, beta * l1))],
                [0, 0, S(1, beta),
                 S(2, beta) / beta,
                 S(3, beta) / (beta ** 2),
                 S(4, beta) / (beta ** 3)],
                [0, 0, beta * S(4, beta),
                 S(1, beta),
                 S(2, beta) / beta,
                 S(3, beta) / (beta ** 2)],
                ])
    return matrix


def Equation(beta):
    matrix = GenerateMatrix(beta)
    return float(np.linalg.det(matrix))


def Solve(left, right):
    eps = 0.0000000005
    if sign(Equation(left)) != sign(Equation(right)):
        x = (left + right) / 2
        if abs(Equation(x)) < eps:
            return x
        y = Solve(left, x)
        if y == -1:
            y = Solve(x, right)
        if y != -1:
            return y
    return -1


def SolveEquation():
    roots = []
    count = 0
    if minBeta == 0:
        left = minBeta + 0.001
    else:
        left = minBeta
    right = minBeta + 0.01
    while count != 5:
        x = Solve(left, right)
        if x != -1 and x not in roots:
            roots.append(x)
            print("Betta")
            print(x)
            count += 1
        left = right
        right += 0.01
    return roots

def plot_f_beta(beta_max=25.0, step=0.01):
    """График f(beta)=det и выделение кратных/простых корней."""
    X, Y = [], []
    betta = max(step, 0.1)
    while betta < beta_max:
        X.append(betta)
        Y.append(Equation(betta))
        betta += step

    plt.figure()
    plt.plot(X, Y, 'b', label='f(beta)')
    plt.axhline(0, color='black', linewidth=1, linestyle='--')
    plt.xlim(0, 25)
    plt.ylim(-0.0004, 0.0004)
    plt.xlabel('beta')
    plt.ylabel('f(beta)')
    plt.title(f'd1={D}, h1={h1}, l1={l1}, d={d}')
    plt.grid(True)
    return X, Y


def SolveSystem(beta, is_multi_root=False):
    matrix = GenerateMatrix(beta)
    s = sobstv_vect_2(matrix, is_multi_root)
    return s


def GetSolutionValue(i, beta, coef, x):
    if i == 1:  # v1
        return coef[0] * S(3, beta * x) / (beta ** 2) + \
            coef[1] * S(4, beta * x) / (beta ** 3)
    elif i == 2:  # v2
        return coef[2] * S(1, beta * x) + \
            coef[3] * S(2, beta * x) / beta + \
            coef[4] * S(3, beta * x) / (beta ** 2) + \
            coef[5] * S(4, beta * x) / (beta ** 3)
    elif i == 4:  # v1'
        return coef[0] * S(2, beta * x) / beta + \
            coef[1] * S(3, beta * x) / (beta ** 2)
    elif i == 5:  # v2'
        return coef[2] * beta * S(4, beta * x) + \
            coef[3] * S(1, beta * x) + \
            coef[4] * S(2, beta * x) / beta + coef[
                5] * S(3, beta * x) / (beta ** 2)
    elif i == 7:  # v1''
        return coef[0] * S(1, beta * x) + coef[1] * \
            S(2, beta * x) / beta
    elif i == 8:  # v2''
        return coef[2] * S(3, beta * x) * (beta ** 2) + \
            coef[3] * S(4, beta * x) * beta + \
            coef[4] * S(1, beta * x) + \
            coef[5] * S(2, beta * x) / beta


def CalculateNorm(beta, coef):
    v1 = lambda x: GetSolutionValue(1, beta, coef, x) * \
                   GetSolutionValue(1, beta, coef, x)
    v2 = lambda x: GetSolutionValue(2, beta, coef, x) * \
                   GetSolutionValue(2, beta, coef, x)
    norm = (integrate.quad(v1, 0, l1, epsabs=1.49e-40)[0] + \
           integrate.quad(v2, l1, 1, epsabs=1.49e-40)[0] +
            M1 * GetSolutionValue(1, beta, coef, l1) * \
           GetSolutionValue(1, beta, coef, l1) + \
           J1 * GetSolutionValue(4, beta, coef, l1) * \
           GetSolutionValue(4, beta, coef, l1))
    return norm


def Draw(beta, coef, color):
    y1 = []
    y2 = []
    x1 = []
    x2 = []
    x = 0
    while x <= l1:
        y1.append(GetSolutionValue(1, beta, coef, x))
        x1.append(x)
        x += 0.001
    x = l1
    while x <= l:
        y2.append(GetSolutionValue(2, beta, coef, x))
        x2.append(x)
        x += 0.001
    plt.plot(x1, y1, color)
    plt.plot(x2, y2, color)


def P(i, j, sigma, omega_small, mu, E_s, E_c, a0_prev, bigOmega_prev):
    sigma = complex(sigma)
    omega_small = complex(omega_small)
    mu = complex(mu)
    E_s = complex(E_s)
    E_c = complex(E_c)
    a0_prev = complex(a0_prev)
    bigOmega_prev = complex(bigOmega_prev)

    Res = complex(-pow(bigOmega_prev - sigma, 2) +
                  complex(0, 1) * a0_prev * a[i][j] * (
                          bigOmega_prev - sigma) +
                  (pow(omega_small, 2) * (
                          1 - mu * E_c - mu * complex(0,
                                                      1) * E_s)))
    return Res


def P_shtrih(i, j, sigma, omega_small, mu, E_s, E_c, a0_prev,
             bigOmega_prev):
    sigma = complex(sigma)
    omega_small = complex(omega_small)
    mu = complex(mu)
    E_s = complex(E_s)
    E_c = complex(E_c)
    a0_prev = complex(a0_prev)
    bigOmega_prev = complex(bigOmega_prev)

    Res = complex(2 * complex(0, 1) * (sigma - bigOmega_prev) +
                  a0_prev * a[i][j] + omega_small ** 2 * (
                          mu * E_c - mu * complex(0, 1) * E_s))
    return Res


def solveDop(m, n, sigma, omega_small, mu, E_s, E_c, a0_prev,
             bigOmega_prev):
    i_new = 0
    j_new = 0
    zero = complex(1, 1)
    M = np.array([[zero, zero, zero, zero],
                  [zero, zero, zero, zero],
                  [zero, zero, zero, zero],
                  [zero, zero, zero, zero]], complex)
    for i in range(5):
        if (i != m and i_new < 4):
            for j in range(5):
                if (j != n and j_new < 4):
                    if (i == j):
                        M[i_new][j_new] = P(i, j, sigma,
                                            omega_small[i], mu, E_s,
                                            E_c, a0_prev,
                                            bigOmega_prev)
                    else:
                        M[i_new][j_new] = (sigma - bigOmega_prev) * \
                                          complex(0, 1) * a0_prev \
                                          * complex(a[i][j])
                    j_new += 1

            i_new += 1
            j_new = 0
    Res = lp.det(M)

    return Res


def solve_dop(matr, row, column):
    ans = np.delete(matr, (row), axis=0)
    ans = np.delete(ans, (column), axis=1)
    temp = lp.slogdet(ans)
    signum = temp[0]
    logdet = temp[1]
    return signum * np.exp(logdet)


def Phi_1(sigma, omega_small, mu, E_s, E_c, a0_prev, bigOmega_prev,
          print_need=False):
    sigma = complex(sigma)
    mu = complex(mu)
    E_s = complex(E_s)
    E_c = complex(E_c)
    a0_prev = complex(a0_prev)
    bigOmega_prev = complex(bigOmega_prev)

    matr = P_matr(sigma, omega_small, mu, E_s, E_c, a0_prev,
                  bigOmega_prev, 0)
    if print_need:
        print("Phi_1 matr P")
        print(matr)
        print(lp.det(matr))
    dop_12 = solve_dop(matr, 0, 1)
    dop_13 = solve_dop(matr, 0, 2)
    dop_14 = solve_dop(matr, 0, 3)
    dop_15 = solve_dop(matr, 0, 4)
    dop_11 = solve_dop(matr, 0, 0)

    lambd = (complex(0, 1) * (sigma - bigOmega_prev))
    Res = complex((a0_prev * a[0][1] * dop_12 * lambd -
                   a0_prev * a[0][2] * dop_13 * lambd +
                   a0_prev * a[0][3] * dop_14 * lambd -
                   a0_prev * a[0][4] * dop_15 * lambd) / dop_11)
    return Res


def A0_k(omega_small, mu, E_s, E_c, Phi_par, omega):
    znam = sqrt(omega_small ** 2 * (1.0 - mu * E_c) - Phi_par.real)
    if znam.is_Mul:
        return 0
    Res = ((omega_small ** 2) * mu * E_s - Phi_par.imag) / znam
    return Res


def Omega_big_k(sigma, omega_small, mu, E_s, E_c, Phi):
    znam = sqrt(omega_small ** 2 * (1.0 - mu * E_c) - Phi.real)
    if znam.is_Mul:
        return 0
    Res = sigma + znam
    return Res


def P_matr_shtrih(sigma, omega_small, mu, E_s, E_c,
                  a0_prev, bigOmega_prev, func_num):
    zero = complex(1, 1)
    M = np.array([[zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero]], complex)
    for i in range(5):
        for j in range(5):
            if (i == j):
                M[i][j] = P_shtrih(i, j, sigma,
                                   omega_small[i], mu, E_s, E_c,
                                   a0_prev,
                                   bigOmega_prev)
            else:
                M[i][j] = a0_prev * complex(a[i][j])
            if i != func_num:
                M[i][j] = M[i][j] / pow(omega_small[i], 2)
    return M


def P_matr(sigma, omega_small, mu, E_s, E_c,
           a0_prev, bigOmega_prev, func_num):
    zero = complex(1, 1)
    M = np.array([[zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero],
                  [zero, zero, zero, zero, zero]], complex)
    for i in range(5):
        for j in range(5):
            if (i == j):
                elem = P(i, j, sigma, omega_small[i], mu,
                         E_s, E_c, a0_prev, bigOmega_prev)
                M[i][j] = elem
            else:
                M[i][j] = (complex(0, 1) * (bigOmega_prev - sigma) *
                           a0_prev * complex(a[i][j]))
            if i != func_num:
                M[i][j] = M[i][j] / pow(omega_small[i], 2)

    return M


def sobstv_vect(A, func_num):
    B = np.array([-A[x][0] for x in range(1, len(A))])
    A = np.delete(A, (func_num), axis=0)
    A = np.delete(A, (func_num), axis=1)
    x = np.linalg.solve(A, B)
    x = np.insert(x, func_num, complex(1, 0))
    # print(x)
    return x


def sobstv_vect_2(A, is_multi_root=False):
    A = np.asarray(A, dtype=float)
    n = A.shape[0]
    best_abs = -1.0

    if is_multi_root:
        # минор порядка n-2 с максимальным |det| (кратный корень, corank 2)
        row1 = row2 = 0
        col1 = col2 = 1
        for i1 in range(n):
            for i2 in range(i1 + 1, n):
                for j1 in range(n):
                    for j2 in range(j1 + 1, n):
                        minor = np.delete(np.delete(A, [i1, i2], axis=0),
                                          [j1, j2], axis=1)
                        d = abs(np.linalg.det(minor))
                        if d > best_abs:
                            best_abs = d
                            row1, row2 = i1, i2
                            col1, col2 = j1, j2
        # две свободные переменные: x[col1]=1, x[col2]=0
        rows_del = [row1, row2]
        B = -A[:, col1]
        B = np.delete(B, rows_del)
        A_red = np.delete(np.delete(A, rows_del, axis=0),
                          [col1, col2], axis=1)
        x_red = np.linalg.solve(A_red, B)
        x1 = np.zeros(n, dtype=float)
        x2 = np.zeros(n, dtype=float)
        x1[col1] = 1.0
        x1[col2] = 0.0
        x2[col1] = 0.0
        x2[col2] = 1.0
        k = 0
        for j in range(n):
            if j == col1 or j == col2:
                continue
            x1[j] = x_red[k]
            x2[j] = x_red[k]
            k += 1
        print(f'multi minor rows=({row1},{row2}), cols=({col1},{col2}), '
              f'|det|={best_abs}')
        print(x1)
        print(x2)
        return x1, x2

    # минор порядка n-1 с максимальным |det|
    row = 0
    column = 0
    for i in range(n):
        for j in range(n):
            minor = np.delete(np.delete(A, i, axis=0), j, axis=1)
            d = abs(np.linalg.det(minor))
            if d > best_abs:
                best_abs = d
                row = i
                column = j
    B = -A[:, column]
    B = np.delete(B, row)
    A_red = np.delete(np.delete(A, row, axis=0), column, axis=1)
    x = np.linalg.solve(A_red, B)
    x = np.insert(x, column, 1.0)
    print(f'minor row={row}, column={column}, |det|={best_abs}')
    print(x)
    return x


def calculate_norm_sobstv_vect(e):
    summa = 0
    for i in range(len(e)):
        summa += e[i] * e[i].conjugate()
    return summa


def calculate_scalar_dot_L2(v_real, v_imag, w):
    vw_real = lambda x: v_real(x) * w(x)
    vw_imag = lambda x: v_imag(x) * w(x)
    r = integrate.quad(vw_real, 0, 1)[0]
    i = integrate.quad(vw_imag, 0, 1)[0]
    return r + complex(0, 1) * i


def calculate_scalar_dot(v, w):
    summa = 0
    for i in range(5):
        summa += v[i] * w[i].conjugate()
    return summa


def calculate_f0(sigma, mu, v0_two_strih_real, v0_two_strih_imag,
                 w_two_strih, E_c_P, E_s_P):
    return complex(
        complex(0, 1) * (1 + sigma) * mu * (-E_c_P +
                                            complex(0, 1) * E_s_P) *
        calculate_scalar_dot_L2(v0_two_strih_real,
                                v0_two_strih_imag, w_two_strih))


def calculate_f1(sigma, tmp, v0_real, v0_imag, w, v0_strih_real,
                 v0_strih_imag, w_strih, S11, S12, ei):
    return complex(-2 * sigma * ei + tmp *
                   calculate_scalar_dot_L2(v0_real, v0_imag, w) +
                   tmp * S11 * (v0_strih_real(l1) + complex(0, 1) *
                                v0_strih_imag(l1)) * w_strih(
        l1) + tmp * S12 *
                   (v0_real(l1) + complex(0, 1) * v0_imag(l1)) * w(
        l1))


def calculate_f2(sigma, tmp, mu, v0_2, v0_real, v0_imag,
                 v0_sopr_imag, v0_two_strih_real, v0_two_strih_imag,
                 v0_two_strih_sopr_imag, V0_two_strih_2_real,
                 V0_two_strih_2_imag, v0_strih_2, v0_strih_real,
                 v0_strih_sopr_imag, w, w_strih, w_two_strih,
                 E_c, E_s):
    v0v0_sopr_real = lambda x: v0_real(x) * v0_real(x)
    v0v0_sopr_imag = lambda x: v0_imag(x) * v0_sopr_imag(x)

    vo_two_strih_2_v0_two_strih_sopr_real = \
        lambda x: V0_two_strih_2_real(x) * v0_two_strih_real(x)
    vo_two_strih_2_v0_two_strih_sopr_imag = \
        lambda x: V0_two_strih_2_imag(x) * v0_two_strih_sopr_imag(x)

    first = complex(tmp * a1 * complex(0, 1) * (sigma ** 3) *
                    (calculate_scalar_dot_L2(v0v0_sopr_real,
                                             v0v0_sopr_imag, w)))
    second = complex(b1 * (
            1 - mu * E_c + complex(0, 1) * mu * E_s *
            calculate_scalar_dot_L2(
                vo_two_strih_2_v0_two_strih_sopr_real,
                vo_two_strih_2_v0_two_strih_sopr_imag,
                w_two_strih)))
    third = complex(S11 * tmp * a1 * complex(0, 1) * (sigma ** 3) *
                    v0_strih_2(l1) * (v0_strih_real(l1) +
                                      complex(0,
                                              1) * v0_strih_sopr_imag(
                l1)) *
                    w_strih(l1))
    fourth = complex(
        S12 * tmp * a1 * complex(0, 1) * (sigma ** 3) * v0_2(l1) *
        (v0_real(l1) + complex(0, 1) * v0_sopr_imag(l1)) * w(l1))
    return first + second + third + fourth


def calculateV(beta, coef):
    v1 = lambda x: GetSolutionValue(1, beta, coef, x)
    v2 = lambda x: GetSolutionValue(2, beta, coef, x)
    return lambda x: v1(x) if x < l1 else v2(x)


def calculateVStrih(beta, coef):
    v1 = lambda x: GetSolutionValue(4, beta, coef, x)
    v2 = lambda x: GetSolutionValue(5, beta, coef, x)
    return lambda x: v1(x) if x < l1 else v2(x)


def calculateVTwoStrih(beta, coef):
    v1 = lambda x: GetSolutionValue(7, beta, coef, x)
    v2 = lambda x: GetSolutionValue(8, beta, coef, x)
    return lambda x: v1(x) if x < l1 else v2(x)


def iter_proccess_2(sigma, omega_small, mu, E_c, E_s, aij,
                    a0_prev, bigOmega_prev):
    matr = P_matr(sigma, omega_1, mu, E_s, E_c, a0_prev,
                  bigOmega_prev)
    dop_11 = solve_dop(matr, 0, 0)
    dop_12 = solve_dop(matr, 0, 1)
    dop_13 = solve_dop(matr, 0, 2)
    dop_14 = solve_dop(matr, 0, 3)
    dop_15 = solve_dop(matr, 0, 4)

    def func(x):
        return [(-pow((sigma - x[1]), 2) + pow(omega_small, 2) * (
                1 - mu * E_c)) *
                dop_11.real - (x[0] * aij[0][0] * (sigma - x[1]) +
                               mu * pow(omega_small,
                                        2) * E_s) * dop_11.imag +
                complex(-x[0] * (aij[0][1] * complex(0, 1) * (
                        sigma - x[1]) * dop_12 -
                                 aij[0][2] * complex(0, 1) * (
                                         sigma - x[1]) * dop_13) -
                        aij[0][3] * complex(0, 1) * (
                                sigma - x[1]) * dop_14 -
                        aij[0][4] * complex(0, 1) * (
                                sigma - x[1]) * dop_15).real,
                (-pow((sigma - x[1]), 2) + pow(omega_small, 2) *
                 (1 - mu * E_c)) * dop_11.imag - (x[0] * aij[0][0] *
                                                  (sigma - x[
                                                      1]) + mu * pow(
                            omega_small, 2) * E_s) * dop_11.real +
                complex(-x[0] * (aij[0][1] * complex(0, 1) * (
                        sigma - x[1]) *
                                 dop_12 - aij[0][2] * complex(0,
                                                              1) * (
                                         sigma - x[1]) * dop_13) -
                        aij[0][3] * complex(0, 1) * (
                                sigma - x[1]) * dop_14 -
                        aij[0][4] * complex(0, 1) * (
                                sigma - x[1]) * dop_15).imag]

    root = fsolve(func, [float(a0_prev), float(bigOmega_prev)])
    return root[0], root[1]


def iter_proccess(sigma, omega_small, mu, E_c, E_s, Phi,
                  ajj, a0_prev, bigOmega_prev):
    def func(x):
        return [((omega_small ** 2) * mu * E_s - Phi.imag) /
                sqrt(omega_small ** 2 * (1.0 - mu * E_c) - Phi.real)
                - (x[0] * ajj),
                sigma + sqrt(omega_small ** 2 * (1.0 - mu * E_c)
                             - Phi.real) - x[1]]

    root = fsolve(func, [float(a0_prev), float(bigOmega_prev)])
    return root[0], root[1]


def iter_proccess_step(i, sigma, omega_1, mu, E_s, E_c, a0,
                       bigOmega, E_c_P, E_s_P, S11, S12):
    count_iter = 0
    a0_prev = 0
    bigOmega_prev = 0
    while True:
        if count_iter == 0:
            Phi_11 = Phi_1(sigma, omega_1, mu, E_s, E_c,
                           a0[i][-1], bigOmega[i][-1])
        else:
            Phi_11 = Phi_1(sigma, omega_1, mu, E_s, E_c,
                           a0_prev, bigOmega_prev)

        tmp2 = (Omega_big_k(sigma, omega_1[i], mu,
                            E_s, E_c, Phi_11))
        tmp = (A0_k(omega_1[i], mu,
                    E_s, E_c, Phi_11, tmp2))

        if (abs(tmp2 - bigOmega_prev) < 1.0e-20 and
            abs(tmp - a0_prev) < 1.0e-20) or count_iter > 10:
            print(f"{count_iter} iter for sigma = {sigma}")
            det_i = lp.det(P_matr(sigma, omega_1, mu,
                                  E_s, E_c, tmp, tmp2))
            dets.append(abs(det_i))
            print(det_i)
            if abs(sigma - 1) < 1.0e-4:
                mat = P_matr(sigma, omega_1,
                             mu, E_s, E_c, tmp, tmp2)
                print(f"Matrix P for sigma = {sigma}, "
                      f"func_num = {func_num}")
                print(mat)
                print(lp.det(mat))
                e = sobstv_vect(mat)
                norma = calculate_norm_sobstv_vect(e)
                for index in range(len(e)):
                    e[index] = e[index] / sqrt(norma)
                print("Собственный вектор:")
                print(e)
                h = [x.conjugate() for x in e]
                print("Сопряженный вектор:")
                print(h)
                matr_shtrih = P_matr_shtrih(sigma, omega_1,
                                            mu, E_s, E_c, tmp, tmp2)
                Ae = matr_shtrih.dot(e)
                q_massiv = [Ae[k] * e[k] for k in range(len(Ae))]
                q = np.sum(q_massiv)
                for k in range(len(h)):
                    h[k] = h[k] / q
                e = [x.conjugate() for x in h]
                V1 = calculateV(beta[0], coef[0])
                V2 = calculateV(beta[1], coef[1])
                V3 = calculateV(beta[2], coef[2])
                V4 = calculateV(beta[3], coef[3])
                V5 = calculateV(beta[4], coef[4])

                V1_strih = calculateVStrih(beta[0], coef[0])
                V2_strih = calculateVStrih(beta[1], coef[1])
                V3_strih = calculateVStrih(beta[2], coef[2])
                V4_strih = calculateVStrih(beta[3], coef[3])
                V5_strih = calculateVStrih(beta[4], coef[4])

                V1_two_strih = calculateVTwoStrih(beta[0], coef[0])
                V2_two_strih = calculateVTwoStrih(beta[1], coef[1])
                V3_two_strih = calculateVTwoStrih(beta[2], coef[2])
                V4_two_strih = calculateVTwoStrih(beta[3], coef[3])
                V5_two_strih = calculateVTwoStrih(beta[4], coef[4])

                V0_real = lambda x: V1(x) * e[0].real + V2(x) * \
                                    e[1].real + V3(x) * e[
                                        2].real + V4(x) * e[3].real + \
                                    V5(x) * e[4].real
                V0_imag = lambda x: V1(x) * e[0].imag + V2(x) * \
                                    e[1].imag + V3(x) * e[
                                        2].imag + V4(x) * e[3].imag + \
                                    V5(x) * e[4].imag
                V0_sopr_imag = lambda x: -V1(x) * e[0].imag - V2(x) * \
                                         e[1].imag - V3(x) * e[
                                             2].imag - V4(x) * e[
                                             3].imag - \
                                         V5(x) * e[4].imag
                V0_2 = lambda x: V1(x) * V1(x) * (e[0] * e[0]) + V2(
                    x) * \
                                 V2(x) * (e[1] * e[1]) + V3(x) * V3(
                    x) * (e[2] * e[2]) + \
                                 V4(x) * V4(x) * (e[3] * e[3]) + V5(
                    x) * V5(x) * (e[4] * e[4])

                V0_strih_real = lambda x: V1_strih(x) * e[0].real + \
                                          V2_strih(x) * e[
                                              1].real + V3_strih(x) * \
                                          e[2].real + \
                                          V4_strih(x) * e[
                                              3].real + V5_strih(x) * \
                                          e[4].real
                V0_strih_imag = lambda x: V1_strih(x) * e[0].imag + \
                                          V2_strih(x) * e[
                                              1].imag + V3_strih(x) * \
                                          e[2].imag + \
                                          V4_strih(x) * e[
                                              3].imag + V5_strih(x) * \
                                          e[4].imag
                V0_strih_sopr_imag = lambda x: -V1_strih(x) * \
                                               e[0].imag - V2_strih(
                    x) * e[1].imag - V3_strih(x) * \
                                               e[2].imag - V4_strih(
                    x) * e[3].imag - V5_strih(x) * \
                                               e[4].imag
                V0_strih_2 = lambda x: V1_strih(x) * V1_strih(x) * \
                                       (e[0] * e[0]) + V2_strih(
                    x) * V2_strih(x) * (e[1] *
                                        e[1]) + V3_strih(
                    x) * V3_strih(x) * (e[2] * e[2]) + \
                                       V4_strih(x) * V4_strih(x) * (
                                               e[3] * e[3]) + \
                                       V5_strih(x) * V5_strih(x) * (
                                               e[4] * e[4])

                V0_two_strih_real = lambda x: (
                        V1_two_strih(x) * e[0].real + V2_two_strih(x)
                        * e[1].real + V3_two_strih(x) *e[2].real +
                        V4_two_strih(x) * e[3].real +
                        V5_two_strih(x) * e[4].real)
                V0_two_strih_imag = lambda x: (
                        V1_two_strih(x) * e[0].imag + V2_two_strih(
                    x) * e[1].imag + V3_two_strih(x) * e[2].imag
                        + V4_two_strih(x) * e[3].imag +
                        V5_two_strih(x) * e[4].imag)
                V0_two_strih_sopr_imag = lambda x: (
                        -V1_two_strih(x) * e[0].imag -
                        V2_two_strih(x) * e[1].imag -
                        V3_two_strih(x) * e[2].imag -
                        V4_two_strih(x) * e[3].imag -
                        V5_two_strih(x) * e[4].imag)

                V0_two_strih_2_real = lambda x: V1(x) * V1(x) * (
                        e[0] *
                        e[0]).real + V2(x) * V2(x) * (e[1] * e[
                    1]).real + \
                                                V3(x) * V3(x) * (
                                                        e[2] * e[
                                                    2]).real + \
                                                V4(x) * V4(x) * (
                                                        e[3] * e[
                                                    3]).real + \
                                                V5(x) * V5(x) * (
                                                        e[4] * e[
                                                    4]).real
                V0_two_strih_2_imag = lambda x: V1(x) * V1(x) * (
                        e[0] *
                        e[0]).imag + V2(x) * V2(x) * (e[1] * e[
                    1]).imag + \
                                                V3(x) * V3(x) * (
                                                        e[2] * e[
                                                    2]).imag + \
                                                V4(x) * V4(x) * (
                                                        e[3] * e[
                                                    3]).imag + \
                                                V5(x) * V5(x) * (
                                                        e[4] * e[
                                                    4]).imag

                f0 = 0
                f1 = 0
                f2 = 0
                f0 += e[0] * calculate_f0(sigma, mu,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V1_two_strih, E_c_P, E_s_P)
                f1 += e[0] * calculate_f1(sigma, tmp, V0_real,
                                          V0_imag, V1, V0_strih_real,
                                          V0_strih_imag,
                                          V1_strih, S11, S12, e[0])
                f2 += e[0] * calculate_f2(sigma, tmp, mu, V0_2,
                                          V0_real, V0_imag,
                                          V0_sopr_imag,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V0_two_strih_sopr_imag,
                                          V0_two_strih_2_real,
                                          V0_two_strih_2_imag,
                                          V0_strih_2, V0_strih_real,
                                          V0_strih_sopr_imag, V1,
                                          V1_strih,
                                          V1_two_strih, E_c, E_s)

                f0 += e[1] * calculate_f0(sigma, mu,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V2_two_strih, E_c_P, E_s_P)
                f1 += e[1] * calculate_f1(sigma, tmp, V0_real,
                                          V0_imag, V2, V0_strih_real,
                                          V0_strih_imag,
                                          V2_strih, S11, S12, e[1])
                f2 += e[1] * calculate_f2(sigma, tmp, mu, V0_2,
                                          V0_real, V0_imag,
                                          V0_sopr_imag,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V0_two_strih_sopr_imag,
                                          V0_two_strih_2_real,
                                          V0_two_strih_2_imag,
                                          V0_strih_2, V0_strih_real,
                                          V0_strih_sopr_imag, V2,
                                          V2_strih,
                                          V2_two_strih, E_c, E_s)

                f0 += e[2] * calculate_f0(sigma, mu,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V3_two_strih, E_c_P, E_s_P)
                f1 += e[2] * calculate_f1(sigma, tmp, V0_real,
                                          V0_imag, V3, V0_strih_real,
                                          V0_strih_imag,
                                          V3_strih, S11, S12, e[2])
                f2 += e[2] * calculate_f2(sigma, tmp, mu, V0_2,
                                          V0_real, V0_imag,
                                          V0_sopr_imag,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V0_two_strih_sopr_imag,
                                          V0_two_strih_2_real,
                                          V0_two_strih_2_imag,
                                          V0_strih_2, V0_strih_real,
                                          V0_strih_sopr_imag, V3,
                                          V3_strih,
                                          V3_two_strih, E_c, E_s)

                f0 += e[3] * calculate_f0(sigma, mu,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V4_two_strih, E_c_P, E_s_P)
                f1 += e[3] * calculate_f1(sigma, tmp, V0_real,
                                          V0_imag, V4, V0_strih_real,
                                          V0_strih_imag,
                                          V4_strih, S11, S12, e[3])
                f2 += e[3] * calculate_f2(sigma, tmp, mu, V0_2,
                                          V0_real, V0_imag,
                                          V0_sopr_imag,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V0_two_strih_sopr_imag,
                                          V0_two_strih_2_real,
                                          V0_two_strih_2_imag,
                                          V0_strih_2, V0_strih_real,
                                          V0_strih_sopr_imag, V4,
                                          V4_strih,
                                          V4_two_strih, E_c, E_s)

                f0 += e[4] * calculate_f0(sigma, mu,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V5_two_strih, E_c_P, E_s_P)
                f1 += e[4] * calculate_f1(sigma, tmp, V0_real,
                                          V0_imag, V5, V0_strih_real,
                                          V0_strih_imag,
                                          V5_strih, S11, S12, e[4])
                f2 += e[4] * calculate_f2(sigma, tmp, mu, V0_2,
                                          V0_real, V0_imag,
                                          V0_sopr_imag,
                                          V0_two_strih_real,
                                          V0_two_strih_imag,
                                          V0_two_strih_sopr_imag,
                                          V0_two_strih_2_real,
                                          V0_two_strih_2_imag,
                                          V0_strih_2, V0_strih_real,
                                          V0_strih_sopr_imag, V5,
                                          V5_strih,
                                          V5_two_strih, E_c, E_s)

                f = np.array([[(complex(0, 1) * f1).real, f2.real],
                              [(complex(0, 1) * f1).imag, f2.imag]])
                v = np.array([-f0.real, -f0.imag])
                res = np.linalg.solve(f, v)
                print(res)
                if res[1] >= 0:
                    sigma1 = res[0]
                    A = sqrt(res[1])
                    print('sigma1 = ', sigma1)
                    print('A = ', A)
            break
        bigOmega_prev = tmp2
        a0_prev = tmp
        count_iter += 1
    return a0_prev, bigOmega_prev


def f_ii(sigma, beta, coef, g, a0_cur, E_c, E_s,
         w, w_strih, w_two_strih):
    V1 = calculateV(beta[0], coef[0])
    V2 = calculateV(beta[1], coef[1])
    V3 = calculateV(beta[2], coef[2])
    V4 = calculateV(beta[3], coef[3])
    V5 = calculateV(beta[4], coef[4])

    V0 = lambda x: (g[0] * V1(x) + g[1] * V2(x) + g[2] * V3(x) +
                    g[3] * V4(x) + g[4] * V5(x))
    V0_2 = lambda x: V0(x) * V0(x)
    V0_sopr = lambda x: (g[0].conjugate() * V1(x) +
                         g[1].conjugate() * V2(x) + g[
                             2].conjugate() * V3(x) +
                         g[3].conjugate() * V4(x) + g[
                             4].conjugate() * V5(x))

    V0_two_strih = lambda x: (g[0] * V1_two_strih(x) +
                              g[1] * V2_two_strih(x) + g[
                                  2] * V3_two_strih(x) +
                              g[3] * V4_two_strih(x) + g[
                                  4] * V5_two_strih(x))
    V0_two_strih_2 = lambda x: V0_two_strih(x) * V0_two_strih(x)
    V0_two_strih_sopr = lambda x: (
            g[0].conjugate() * V1_two_strih(x) +
            g[1].conjugate() * V2_two_strih(x) +
            g[2].conjugate() * V3_two_strih(x) +
            g[3].conjugate() * V4_two_strih(x) +
            g[4].conjugate() * V5_two_strih(x))

    V0_strih = lambda x: (g[0] * V1_strih(x) + g[1] * V2_strih(x) +
                          g[2] * V3_strih(x) + g[3] * V4_strih(x) + g[
                              4] * V5_strih(x))
    V0_strih_2 = lambda x: V0_strih(x) * V0_strih(x)
    V0_strih_sopr = lambda x: (g[0].conjugate() * V1_strih(x) +
                               g[1].conjugate() * V2_strih(x) +
                               g[2].conjugate() * V3_strih(x) +
                               g[3].conjugate() * V4_strih(x) +
                               g[4].conjugate() * V5_strih(x))

    V1_strih = calculateVStrih(beta[0], coef[0])
    V2_strih = calculateVStrih(beta[1], coef[1])
    V3_strih = calculateVStrih(beta[2], coef[2])
    V4_strih = calculateVStrih(beta[3], coef[3])
    V5_strih = calculateVStrih(beta[4], coef[4])
    V0_strih = lambda x: (g[0] * V1_strih(x) + g[1] * V2_strih(x) +
                          g[2] * V3_strih(x) + g[3] * V4_strih(x) + g[
                              4] * V5_strih(x))

    V1_two_strih = calculateVTwoStrih(beta[0], coef[0])
    V2_two_strih = calculateVTwoStrih(beta[1], coef[1])
    V3_two_strih = calculateVTwoStrih(beta[2], coef[2])
    V4_two_strih = calculateVTwoStrih(beta[3], coef[3])
    V5_two_strih = calculateVTwoStrih(beta[4], coef[4])

    V0_two_strih = lambda x: (g[0] * V1_two_strih(x) +
                              g[1] * V2_two_strih(x) + g[
                                  2] * V3_two_strih(x) +
                              g[3] * V4_two_strih(x) + g[
                                  4] * V5_two_strih(x))
    V0_two_strih_2 = lambda x: V0_two_strih(x) * V0_two_strih(x)

    v123_real = lambda x: complex(V0_two_strih_2(x)).real * complex(
        V0_two_strih_sopr(x)).real * complex(w_two_strih(x)).real
    vv123_real = lambda x: complex(V0_2(x)).real * complex(
        V0_sopr(x)).real * complex(w(x)).real
    vvv123_real = lambda x: complex(V0_strih_2(x)).real * complex(
        V0_strih_sopr(x)).real * complex(w_strih(x)).real

    v123_imag = lambda x: complex(V0_two_strih_2(x)).imag * complex(
        V0_two_strih_sopr(x)).imag * complex(w_two_strih(x)).imag
    vv123_imag = lambda x: complex(V0_2(x)).imag * complex(
        V0_sopr(x)).imag * complex(w(x)).imag
    vvv123_imag = lambda x: complex(V0_strih_2(x)).imag * complex(
        V0_strih_sopr(x)).imag * complex(w_strih(x)).imag

    return -b1 * (1 - mu * (E_c + complex(0, 1) * E_s)) * (
            integrate.quad(v123_real, 0, 1)[0] + complex(0, 1) *
            integrate.quad(v123_imag, 0, 1)[0]) - \
        a0_cur * a1 * complex(0, 1) * pow(sigma, 3) * (
        (integrate.quad(vv123_real,0,1)[0] +
        complex(0, 1) *integrate.quad(vv123_imag,0,1)[0]) +
        S12 * (vv123_real(l1) + complex(0,1) * vv123_imag(l1)) +
        S11 * (vvv123_real(l1) + complex(0,1) * vvv123_imag(l1)))


def f_ij(sigma_n, sigma_n1, a0_cur, E_c, E_s, V0_n1, V0_sopr_n,
         V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
         V0_two_strih_sopr_n, w, w_strih, w_two_strih):
    V0_n1_2 = lambda x: V0_n1(x) * V0_n1(x)
    V0_strih_n1_2 = lambda x: V0_strih_n1(x) * V0_strih_n1(x)
    V0_two_strih_n1_2 = lambda x: V0_two_strih_n1(
        x) * V0_two_strih_n1(x)

    v123_real = lambda x: complex(
        V0_two_strih_n1_2(x)).real * complex(
        V0_two_strih_sopr_n(x)).real * complex(w_two_strih(x)).real
    vv123_real = lambda x: complex(V0_n1_2(x)).real * complex(
        V0_sopr_n(x)).real * complex(w(x)).real
    vvv123_real = lambda x: complex(V0_strih_n1_2(x)).real * complex(
        V0_strih_sopr_n(x)).real * complex(w_strih(x)).real

    v123_imag = lambda x: complex(
        V0_two_strih_n1_2(x)).imag * complex(
        V0_two_strih_sopr_n(x)).imag * complex(w_two_strih(x)).imag
    vv123_imag = lambda x: complex(V0_n1_2(x)).imag * complex(
        V0_sopr_n(x)).imag * complex(w(x)).imag
    vvv123_imag = lambda x: complex(V0_strih_n1_2(x)).imag * complex(
        V0_strih_sopr_n(x)).imag * complex(w_strih(x)).imag

    return (-2 * b1 * (1 - mu * (E_c + complex(0, 1) * E_s)) * (
            integrate.quad(v123_real, 0, 1)[0] + complex(0, 1) *
            integrate.quad(v123_imag, 0, 1)[0]) - \
        2 * a0_cur * a1 * complex(0, 1) * sigma_n * pow(sigma_n1,2) *
            ((integrate.quad(vv123_real,0,1)[0] + complex(0,1) *
              integrate.quad(vv123_imag,0,1)[0]) +
             S12 * (vv123_real(l1) + complex(0,1) * vv123_imag(l1)) +
             S11 * (vvv123_real(l1) + complex(0,1) * vvv123_imag(l1))))


def binary_search(massiv, x):
    i = bisect_left(massiv, x)
    if i:
        return (i - 1)
    else:
        return -1


def _segment_intersection(x1, y1, x2, y2, x3, y3, x4, y4):
    dx12 = x2 - x1
    dy12 = y2 - y1
    dx34 = x4 - x3
    dy34 = y4 - y3
    denom = dx12 * dy34 - dy12 * dx34
    if abs(denom) < 1e-18:
        return None
    dx13 = x3 - x1
    dy13 = y3 - y1
    t = (dx13 * dy34 - dy13 * dx34) / denom
    u = (dx13 * dy12 - dy13 * dx12) / denom
    if 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0:
        return t, u
    return None


def find_curves_intersection(x1, y1, x2, y2):
    hits = []
    n1 = min(len(x1), len(y1))
    n2 = min(len(x2), len(y2))
    for i in range(n1 - 1):
        xa, ya = float(x1[i]), float(y1[i])
        xb, yb = float(x1[i + 1]), float(y1[i + 1])
        for j in range(n2 - 1):
            hit = _segment_intersection(
                xa, ya, xb, yb,
                float(x2[j]), float(y2[j]),
                float(x2[j + 1]), float(y2[j + 1]),
            )
            if hit is None:
                continue
            t, _ = hit
            a0_int = xa + t * (xb - xa)
            omega_int = ya + t * (yb - ya)
            duplicate = False
            for q in hits:
                if (abs(q[0] - a0_int) < 1e-6 and
                        abs(q[1] - omega_int) < 1e-6):
                    duplicate = True
                    break
            if not duplicate:
                hits.append((a0_int, omega_int))
    return hits


def curve_polygon_to_omega_axis(xs, ys):
    xs = [0.0] + [float(x) for x in xs] + [0.0]
    ys = [float(ys[0])] + [float(y) for y in ys] + [float(ys[-1])]
    return np.column_stack([xs, ys])


def _place_mask_labels(ax, mask, xx, yy, text, min_frac=0.008):
    labeled, ncomp = nd_label(mask)
    total = int(mask.sum())
    if total == 0:
        return
    min_pixels = max(80, int(total * min_frac))
    gx = xx[0, :]
    gy = yy[:, 0]
    for i in range(1, ncomp + 1):
        comp = labeled == i
        if int(comp.sum()) < min_pixels:
            continue
        cx = float(xx[comp].mean())
        cy = float(yy[comp].mean())
        ix = int(np.argmin(np.abs(gx - cx)))
        iy = int(np.argmin(np.abs(gy - cy)))
        if not comp[iy, ix]:
            padded = np.pad(comp, 1, mode='constant', constant_values=False)
            dist = distance_transform_edt(padded)[1:-1, 1:-1]
            iy, ix = np.unravel_index(np.argmax(dist), dist.shape)
            cx = float(xx[iy, ix])
            cy = float(yy[iy, ix])
        ax.text(cx, cy, text, ha='center', va='center',
                fontsize=16, zorder=6)


def fill_curve_regions(ax, a0, bigOmega, xlim, ylim, n=400):
    p1 = Path(curve_polygon_to_omega_axis(a0[0], bigOmega[0]))
    p2 = Path(curve_polygon_to_omega_axis(a0[1], bigOmega[1]))
    gx = np.linspace(xlim[0], xlim[1], n)
    gy = np.linspace(ylim[0], ylim[1], n)
    xx, yy = np.meshgrid(gx, gy)
    pts = np.column_stack([xx.ravel(), yy.ravel()])
    in1 = p1.contains_points(pts).reshape(xx.shape)
    in2 = p2.contains_points(pts).reshape(xx.shape)
    only1 = in1 & ~in2
    only2 = in2 & ~in1
    both = in1 & in2
    empty = ~(in1 | in2)
    rgba = np.zeros((*xx.shape, 4))
    rgba[only1 | only2] = (1.0, 0.753, 0.796, 0.55)
    rgba[both] = (1.0, 0.412, 0.706, 0.70)
    ax.imshow(
        rgba,
        origin='lower',
        extent=[xlim[0], xlim[1], ylim[0], ylim[1]],
        aspect='auto',
        zorder=0,
        interpolation='nearest',
    )
    _place_mask_labels(ax, only1 | only2, xx, yy, r'$D_1$')
    _place_mask_labels(ax, both, xx, yy, r'$D_2$')
    _place_mask_labels(ax, empty, xx, yy, r'$D_0$')


if __name__ == "__main__":
    try:
        sys.setrecursionlimit(1000)
        minBeta = 0.0

        if len(sys.argv) == 12:
            d = float(sys.argv[1])
            h1 = float(sys.argv[2])
            l1 = float(sys.argv[3])
            l = float(sys.argv[4])
            D = float(sys.argv[5])
            mu = float(sys.argv[6])
            delta = float(sys.argv[7])
            p = float(sys.argv[8])
            alpha = float(sys.argv[9])
            a1 = float(sys.argv[10])
            b1 = float(sys.argv[11])
        else:
            file = open("input2.txt", "r")
            d = float(file.readline())
            h1 = float(file.readline())
            l1 = float(file.readline())
            l = float(file.readline())
            D = float(file.readline())
            mu = float(file.readline())
            delta = float(file.readline())
            p = float(file.readline())
            alpha = float(file.readline())
            a1 = float(file.readline())
            b1 = float(file.readline())
            file.close()

        D = float(0.5)
        D0 = D - 0.1
        d = float(0.05)
        d0 = float(0.03)
        h1 = float(0.3)
        h0 = h1 - 0.1
        l1 = float(0.25)
        l = float(1)
        minBeta = float(0.0)
        print('d = ', d)
        print('h1 = ', h1)
        print('l1 = ', l1)
        print('l = ', l)
        print('D = ', D)
        print('mu = ', mu)
        print('delta = ', delta)
        print('p = ', p)
        print('alpha = ', alpha)
        print('a1 = ', a1)
        print('b1 = ', b1)
        M1 = (
                (((D * D) / 4) * h1) -
                (((D0 * D0) / 4) * h1) +
                (((D0 * D0) / 4) * h0)
        )
        M1 = M1 / ((d * d - d0 * d0))

        J1 = (h1 * h1 / 12) + (D * D / 16) - (h1 * h1 / 12) + (D0 * D0 / 16) + (h0 * h0 / 12) + (D0 * D0 / 16)
        J1 = J1 / (((d * d - d0 * d0)))


        S11 = 2 * (pi * D * h1) / (l * l)
        S12 = 2 * (D * h1) / (d * l)

        print('M1 = ', M1)
        print('J1 = ', J1)
        print_info = False

        color = ['blue', 'yellow', 'green', 'm', 'red', 'b']
        beta = []
        coef = [[0.0], [0.0], [0.0], [0.0], [0.0], [0.0]]
        a = [[1.0, 1.0, 1.0, 1.0, 1.0],
             [1.0, 1.0, 1.0, 1.0, 1.0],
             [1.0, 1.0, 1.0, 1.0, 1.0],
             [1.0, 1.0, 1.0, 1.0, 1.0],
             [1.0, 1.0, 1.0, 1.0, 1.0]]

        plot_f_beta()
        plt.savefig(
            f'images/f_beta_h1{h1:.2f}_h0{h0:.2f}_'
            f'D{D:.2f}_D0{D0:.2f}_d{d:.2f}_d0{d0:.2f}_'
            f'l1{l1:.2f}.png'
        )


        # multi_root = input('Кратный корень (от 1 до 4): ')
        multi_root = -11
        try:
            multi_root = int(multi_root) - 1
        except ValueError:
            multi_root = -10
        beta = SolveEquation()
        # beta = [0.5312883815076204, 1.2530854672193534, 9.460, 9.462,
        #         15.70643554687471, 15.712392578124708]
        print("betta massiv")
        print(beta)


        i = 0
        while i < 5:
            if i != multi_root:
                coef[i] = SolveSystem(beta[i])
            else:
                coef[i], coef[i+1] = SolveSystem(beta[i], is_multi_root=True)
                i += 1
            i += 1

        i = 0
        while i < 5:
            if i == multi_root or i-1 == multi_root:
                i += 1
                continue
            norm = CalculateNorm(beta[i], coef[i])
            coef[i] = coef[i] / sqrt(norm)
            i += 1
        if multi_root > 0:

            v1 = lambda x: GetSolutionValue(1, beta[multi_root], coef[multi_root], x) * \
                           GetSolutionValue(1, beta[multi_root+1], coef[multi_root+1], x)
            v2 = lambda x: GetSolutionValue(2, beta[multi_root], coef[multi_root], x) * \
                           GetSolutionValue(2, beta[multi_root+1], coef[multi_root+1], x)
            integ_u1 = integrate.quad(v1, 0, l1, epsabs=1.49e-40)[0]
            integ_u2 = integrate.quad(v2, l1, 1, epsabs=1.49e-40)[0]
            v2_v1 = (GetSolutionValue(2, beta[multi_root+1], coef[multi_root+1], l1) *
                     GetSolutionValue(1, beta[multi_root], coef[multi_root], l1))
            v2_strih_v1_strih = (
                    GetSolutionValue(5, beta[multi_root+1], coef[multi_root+1], l1) *
                    GetSolutionValue(4, beta[multi_root], coef[multi_root], l1)
            )
            a21 = - (
                    integ_u1 +
                    integ_u2 +
                    (M1 * v2_v1) +
                    (J1 * v2_strih_v1_strih)
            )

            u2_x = lambda x: (
                    a21 * GetSolutionValue(1, beta[multi_root], coef[multi_root], x) +
                    GetSolutionValue(2, beta[multi_root+1], coef[multi_root+1], x)
            )
            # u2_x_scalar_dot = (
            #         integrate.quad(u2_x, 0, l1, epsabs=1.49e-40)[0] +
            #         integrate.quad(u2_x, l1, 1, epsabs=1.49e-40)[0] +
            #         (M1 * u2_x) +
            #         (J1 * v2_strih_v1_strih)
            # )
            # u2_x = u2_x / sqrt()
        plt.figure()
        Draw(beta[0], coef[0], color[0])
        Draw(beta[1], coef[1], color[1])
        Draw(beta[2], coef[2], color[2])
        Draw(beta[3], coef[3], color[3])
        Draw(beta[4], coef[4], color[4])

        plt.grid(True)
        if print_info:
            plt.text(1.0, 2.0, f'd={d}')
            plt.text(1.0, 1.8, f'h1={h1}')
            plt.text(1.0, 1.6, f'l1={l1}')
            plt.text(1.0, 1.4, f'l={l}')
            plt.text(1.0, 1.2, f'D={D}')
            plt.text(1.0, 1.0, f'mu={mu}')
            plt.text(1.0, 0.8, f'delta={delta}')
            plt.text(1.0, 0.6, f'p={p}')
            plt.text(1.0, 0.4, f'alpha={alpha}')
            plt.text(1.0, 0.2, f'a1={a1}')
            plt.text(1.0, 0.0, f'b1={b1}')
        # plt.savefig(f'images/{M1}-{h1}-{D}.png')

        plt.ylim(-1.75, 1.75)
        plt.show()

        omega_1 = [beta[0] ** 2, beta[1] ** 2, beta[2] ** 2,
                   beta[3] ** 2, beta[4] ** 2]

        for i in range(0, 5):
            for j in range(0, 5):
                v1 = lambda x: (
                GetSolutionValue(1, beta[i], coef[i],x) *
                GetSolutionValue(1, beta[j], coef[j], x))
                v2 = lambda x: (
                GetSolutionValue(2, beta[i], coef[i],x) *
                GetSolutionValue(2, beta[j], coef[j], x))
                a[i][j] = (integrate.quad(v1, 0, l1,
                                          epsabs=1.49e-40)[0] +
                           integrate.quad(v2, l1,1,
                                          epsabs=1.49e-40)[0] +
                           S12 * GetSolutionValue(1, beta[i],
                                                  coef[i],l1) *
                           GetSolutionValue(1, beta[j],
                                coef[j], l1) + S11 *
                           GetSolutionValue(4, beta[i],
                                                  coef[i],
                                                  l1) *
                           GetSolutionValue(4, beta[j],
                            coef[j], l1))

        E_c = 0
        E_s = 0

        E_c_massiv = []
        E_s_massiv = []

        E_c_P_massiv = []
        E_s_P_massiv = []

        sigma_massiv = []

        sigma = 0

        a0 = [[0.0], [0.0], [0.0], [0.0], [0.0]]
        bigOmega = [[0.0], [0.0], [0.0], [0.0], [0.0]]

        sigma_list = []
        func = lambda x: exp(-p * (abs(x) ** (1 + delta))) / \
                         (abs(x) ** alpha)
        answer = integrate.quad(func, 0.0001, 1000,
                                epsabs=1.49e-40)[0]
        while sigma <= 50:
            sigma_list.append(sigma)
            sigma += 0.05

        a0 = [[0.0], [0.0], [0.0], [0.0], [0.0]]
        bigOmega = [[0.0], [0.0], [0.0], [0.0], [0.0]]
        count = 0
        dets = []
        E_c_tochka = 0
        E_s_tochka = 0
        E_c_P_tochka = 0
        E_s_P_tochka = 0
        sigma_tochka = 0
        a0_tochka = 0
        bigOmega_tochka = 0
        X = []
        Y = []

        V0_massiv = [[0], [0], [0], [0], [0]]
        V0_sopr_massiv = [[0], [0], [0], [0], [0]]
        V0_strih_massiv = [[0], [0], [0], [0], [0]]
        V0_sopr_strih_massiv = [[0], [0], [0], [0], [0]]
        V0_two_strih_massiv = [[0], [0], [0], [0], [0]]
        V0_sopr_two_strih_massiv = [[0], [0], [0], [0], [0]]
        infos = [dict(), dict(), dict(), dict(), dict()]

        for sigma in sigma_list:
            # print(sigma)
            count_iter = 0

            E_c = (
                    (pow(p, alpha) / pow(sigma * sigma + p * p,
                                         alpha / 2))
                    * cmath.cos(cmath.atan(sigma / p))
            )
            E_s = (
                    (pow(p, alpha) / pow(sigma * sigma + p * p,
                                         alpha / 2))
                    * cmath.sin(cmath.atan(sigma / p))
            )

            E_c_massiv.append(E_c)
            E_s_massiv.append(E_s)

            ecosPshtrih = lambda x: ((exp(-p * (
                    abs(x) ** (1 + delta))) *
                                     cos(sigma * abs(x))) * x /
                                     ((abs(x) ** alpha) * answer))
            esinPshtrih = lambda x: ((exp(-p * (
                    abs(x) ** (1 + delta))) *
                                     sin(sigma * abs(x))) * x /
                                     ((abs(x) ** alpha) * answer))
            E_c_P = integrate.quad(ecosPshtrih, 0.0001, 1000,
                                   epsabs=1.49e-40)[0]
            E_s_P = integrate.quad(esinPshtrih, 0.0001, 1000,
                                   epsabs=1.49e-40)[0]

            E_c_P_massiv.append(E_c_P)
            E_s_P_massiv.append(E_s_P)

            sigma_massiv.append(sigma)

            a0_prev = [[0], [0], [0], [0], [0]]
            bigOmega_prev = [[0], [0], [0], [0], [0]]

            for func_num in range(5):
                if count == 0:
                    Phi_11 = complex(0, 0)
                    tmp, tmp2 = 0, Omega_big_k(sigma,
                                               omega_1[func_num], mu,
                                               E_s, E_c, Phi_11)
                    a0_prev[func_num].append(tmp)
                    bigOmega_prev[func_num].append(tmp2)
                    infos[func_num][round(sigma, 2)] = {
                        "E_s": E_s,
                        "E_c": E_c,
                        "tmp": tmp,
                        "tmp2": tmp2,
                        "E_s_P": E_s_P,
                        "E_c_P": E_c_P
                    }
                else:
                    Phi_11 = Phi_1(sigma, omega_1, mu, E_s, E_c,
                                   a0_prev[func_num][-1],
                                   bigOmega_prev[func_num][-1])
                    tmp, tmp2 = iter_proccess(sigma,
                                              omega_1[func_num], mu,
                                              E_c, E_s, Phi_11,
                                              a[func_num][func_num],
                                              a0_prev[func_num][-1],
                                              bigOmega_prev[func_num][
                                                  -1])
                    infos[func_num][round(sigma, 2)] = {"E_s": E_s,
                                                        "E_c": E_c,
                                                        "tmp": tmp,
                                                        "tmp2": tmp2,
                                                        "E_s_P": E_s_P,
                                                        "E_c_P": E_c_P}

                    a0_prev[func_num].append(tmp)
                    bigOmega_prev[func_num].append(tmp2)
                p_matr = P_matr(sigma, omega_1, mu, E_s, E_c,
                                a0_prev[func_num][-1],
                                bigOmega_prev[func_num][-1], 0)
                det_p = lp.det(p_matr)
                dets.append(det_p)
                a0[func_num].append(a0_prev[func_num][-1])
                bigOmega[func_num].append(bigOmega_prev[func_num][-1])
            count += 1

        zero = a0[0].pop(0)
        zero = a0[1].pop(0)
        zero = a0[2].pop(0)
        zero = a0[3].pop(0)
        zero = a0[4].pop(0)
        zero = bigOmega[0].pop(0)
        zero = bigOmega[1].pop(0)
        zero = bigOmega[2].pop(0)
        zero = bigOmega[3].pop(0)
        zero = bigOmega[4].pop(0)

        need_calc_Dii = False
        func_first_num_for_D = 0
        func_second_num_for_D = 1
        if need_calc_Dii:
            index_tochki_1 = 0
            for i in range(len(a0[func_first_num_for_D]) - 1):
                if a0[func_first_num_for_D][i + 1] - \
                        a0[func_first_num_for_D][i] < 0:
                    index_tochki_1 = i
                    break

            index_tochki_2 = 0
            for i in range(len(a0[func_second_num_for_D]) - 1):
                if a0[func_second_num_for_D][i + 1] - \
                        a0[func_second_num_for_D][i] < 0:
                    index_tochki_2 = i
                    break

            index_tochki_3 = 0
            for i in range(len(a0[func_second_num_for_D + 1]) - 1):
                if a0[func_second_num_for_D + 1][i + 1] - \
                        a0[func_second_num_for_D + 1][i] < 0:
                    index_tochki_3 = i
                    break

            f1_up = interp1d([a0[func_first_num_for_D][i] for i in
                              range(index_tochki_1,
                                    len(a0[func_first_num_for_D]))],
                             [bigOmega[func_first_num_for_D][i] for i
                              in range(index_tochki_1, len(
                                 a0[func_first_num_for_D]))],
                             kind='linear')
            f2_down = interp1d([a0[func_second_num_for_D][i] for i in
                                range(index_tochki_2)],
                               [bigOmega[func_second_num_for_D][i] for
                                i in range(index_tochki_2)],
                               kind='linear')
            f2_up = interp1d([a0[func_second_num_for_D][i] for i in
                              range(index_tochki_2,
                                    len(a0[func_second_num_for_D]))],
                             [bigOmega[func_second_num_for_D][i] for i
                              in range(index_tochki_2, len(
                                 a0[func_second_num_for_D]))],
                             kind='linear')
            f3_down = interp1d(
                [a0[func_second_num_for_D + 1][i] for i in
                 range(index_tochki_3)],
                [bigOmega[func_second_num_for_D + 1][i] for i in
                 range(index_tochki_3)], kind='linear')
            f3_up = interp1d(
                [a0[func_second_num_for_D + 1][i] for i in
                 range(index_tochki_3,
                       len(a0[func_second_num_for_D + 1]))],
                [bigOmega[func_second_num_for_D + 1][i] for i in
                 range(index_tochki_3,
                       len(a0[func_second_num_for_D + 1]))],
                kind='linear')

            massiv = a0[func_first_num_for_D][index_tochki_1::]
            res = -1
            minRas = 1000
            for g in range(len(massiv)):
                ras = abs(massiv[g] - i)
                if ras < minRas:
                    minRas = ras
                    res = g
            if res == -1:
                print("No value smaller than ", i)
            else:
                print(a0[func_first_num_for_D][index_tochki_1 + res])
                print(i)
                if a0[func_first_num_for_D][index_tochki_1 + res] < i:
                    print(a0[func_first_num_for_D][
                              index_tochki_1 + res - 1])
                else:
                    print(a0[func_first_num_for_D][
                              index_tochki_1 + res + 1])
                sigma1_for1 = 0.05 * (index_tochki_1 + res)
                sigma_for1 = bigOmega[func_first_num_for_D][
                                 0] + sigma1_for1
                print("sigma 1 = ", sigma_for1)
                if print_info:
                    plt.text(20.0, 250.0,
                             f'sigma1={sigma_for1}')

            res_tochka_1 = res

            massiv = a0[func_second_num_for_D][:index_tochki_1:]
            res = -1
            minRas = 1000
            for g in range(len(massiv)):
                ras = abs(massiv[g] - i)
                if ras < minRas:
                    minRas = ras
                    res = g
            if res == -1:
                print("No value smaller than ", i)
            else:
                print(a0[func_second_num_for_D][res])
                print(i)
                if a0[func_second_num_for_D][res] < i:
                    print(a0[func_second_num_for_D][res + 1])
                else:
                    print(a0[func_second_num_for_D][res - 1])
                sigma1_for2 = 0.05 * (res)
                sigma_for2 = bigOmega[func_second_num_for_D][
                                 0] + sigma1_for2
                print("sigma 2 = ", sigma_for2)
                if print_info:
                    plt.text(20.0, 240.0,
                             f'sigma2={sigma_for2}')

            massiv = a0[func_second_num_for_D][index_tochki_2::]
            res = -1
            minRas = 1000
            for g in range(len(massiv)):
                ras = abs(massiv[g] - i)
                if ras < minRas:
                    minRas = ras
                    res = g
            if res == -1:
                print("No value smaller than ", i)
            else:
                print(a0[func_second_num_for_D][res])
                print(i)
                if a0[func_second_num_for_D][
                    index_tochki_2 + res] < i:
                    print(a0[func_second_num_for_D][
                              index_tochki_2 + res - 1])
                else:
                    print(a0[func_second_num_for_D][
                              index_tochki_2 + res + 1])
                print("sigma 1 for 2/3 bisect = ",
                      0.05 * (index_tochki_2 + res))

            V1 = calculateV(beta[0], coef[0])
            V2 = calculateV(beta[1], coef[1])
            V3 = calculateV(beta[2], coef[2])
            V4 = calculateV(beta[3], coef[3])
            V5 = calculateV(beta[4], coef[4])

            V1_strih = calculateVStrih(beta[0], coef[0])
            V2_strih = calculateVStrih(beta[1], coef[1])
            V3_strih = calculateVStrih(beta[2], coef[2])
            V4_strih = calculateVStrih(beta[3], coef[3])
            V5_strih = calculateVStrih(beta[4], coef[4])

            V1_two_strih = calculateVTwoStrih(beta[0], coef[0])
            V2_two_strih = calculateVTwoStrih(beta[1], coef[1])
            V3_two_strih = calculateVTwoStrih(beta[2], coef[2])
            V4_two_strih = calculateVTwoStrih(beta[3], coef[3])
            V5_two_strih = calculateVTwoStrih(beta[4], coef[4])

            mat_n = P_matr(sigma1_for1, omega_1, mu,
                           infos[func_first_num_for_D][
                               round(sigma1_for1, 2)]["E_s"],
                           infos[func_first_num_for_D][
                               round(sigma1_for1, 2)]["E_c"],
                           infos[func_first_num_for_D][
                               round(sigma1_for1, 2)]["tmp"],
                           infos[func_first_num_for_D][
                               round(sigma1_for1, 2)]["tmp2"],
                           func_first_num_for_D)
            print(lp.det(mat_n))
            e = sobstv_vect(mat_n, func_first_num_for_D)
            norma = calculate_norm_sobstv_vect(e)
            for index in range(len(e)):
                e[index] = e[index] / sqrt(norma)
            print("Собственный вектор:")
            print(e)
            h = [x.conjugate() for x in e]
            print("Сопряженный вектор:")
            print(h)
            e_n = copy.deepcopy(e)
            h_n = copy.deepcopy(h)

            E_c_P = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "E_c_P"]
            E_s_P = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "E_s_P"]
            E_s = infos[func_first_num_for_D][round(sigma1_for1, 2)][
                "E_s"]
            E_c = infos[func_first_num_for_D][round(sigma1_for1, 2)][
                "E_c"]
            tmp = infos[func_first_num_for_D][round(sigma1_for1, 2)][
                "tmp"]
            tmp2 = infos[func_first_num_for_D][round(sigma1_for1, 2)][
                "tmp2"]
            eOmega = copy.deepcopy(e_n)
            koef = mu * (E_s_P - complex(0, 1) * E_c_P)
            for inde in range(5):
                if inde != func_first_num_for_D:
                    eOmega[inde] = eOmega[inde] / pow(omega_1[inde],
                                                      2)
            fEps1 = koef * eOmega
            right_side = calculate_scalar_dot(fEps1, h_n)
            matr_shtrih_n = P_matr_shtrih(sigma1_for1, omega_1, mu,
                                          E_s, E_c, tmp, tmp2,
                                          func_first_num_for_D)
            Ae = matr_shtrih_n.dot(e_n)
            left_side = calculate_scalar_dot(Ae, h_n)
            lambda1 = right_side / left_side
            print(f'func {func_first_num_for_D} lambda1 = ', lambda1)
            if print_info:
                plt.text(-2.0, -18.0,
                         f'lambd1={np.round(lambda1, 20)}')

            F = []
            F.append(complex(
                f_ii(sigma1_for1 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V1, V1_strih, V1_two_strih)))
            F.append(complex(
                f_ii(sigma1_for1 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V2, V2_strih, V2_two_strih)))
            F.append(complex(
                f_ii(sigma1_for1 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V3, V3_strih, V3_two_strih)))
            F.append(complex(
                f_ii(sigma1_for1 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V4, V4_strih, V4_two_strih)))
            F.append(complex(
                f_ii(sigma1_for1 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V5, V5_strih, V5_two_strih)))
            for inde in range(5):
                if inde != func_first_num_for_D:
                    F[inde] = F[inde] / pow(omega_1[inde], 2)
            right_side = calculate_scalar_dot(F, h)
            D11 = right_side / left_side
            print(f'func {func_first_num_for_D} D11 = ', D11)
            if print_info:
                plt.text(-2.0, -28.0,
                         f'D11={np.round(D11, 20)}')

            V0_n = lambda x: e_n[0] * V1(x) + e_n[1] * V2(x) + e_n[
                2] * V3(x) + e_n[3] * V4(x) + e_n[4] * V5(x)
            V0_sopr_n = lambda x: h_n[0] * V1(x) + h_n[1] * V2(x) + \
                                  h_n[2] * V3(x) + h_n[3] * V4(x) + \
                                  h_n[4] * V5(x)

            V0_strih_n = lambda x: e_n[0] * V1_strih(x) + e_n[
                1] * V2_strih(x) + e_n[2] * V3_strih(x) + e_n[
                                       3] * V4_strih(x) + e_n[
                                       4] * V5_strih(x)
            V0_strih_sopr_n = lambda x: h_n[0] * V1_strih(x) + h_n[
                1] * V2_strih(x) + h_n[2] * V3_strih(x) + h_n[
                                            3] * V4_strih(x) + h_n[
                                            4] * V5_strih(x)

            V0_two_strih_n = lambda x: e_n[0] * V1_two_strih(x) + e_n[
                1] * V2_two_strih(x) + e_n[2] * V3_two_strih(x) + e_n[
                                           3] * V4_two_strih(x) + e_n[
                                           4] * V5_two_strih(x)
            V0_two_strih_sopr_n = lambda x: h_n[0] * V1_two_strih(x) + \
                                            h_n[1] * V2_two_strih(x) + \
                                            h_n[2] * V3_two_strih(x) + \
                                            h_n[3] * V4_two_strih(x) + \
                                            h_n[4] * V5_two_strih(x)

            mat_n1 = P_matr(sigma1_for2, omega_1, mu,
                            infos[func_second_num_for_D][
                                round(sigma1_for2, 2)]["E_s"],
                            infos[func_second_num_for_D][
                                round(sigma1_for2, 2)]["E_c"],
                            infos[func_second_num_for_D][
                                round(sigma1_for2, 2)]["tmp"],
                            infos[func_second_num_for_D][
                                round(sigma1_for2, 2)]["tmp2"],
                            func_second_num_for_D)
            print(lp.det(mat_n1))
            e = sobstv_vect(mat_n1, func_second_num_for_D)
            norma = calculate_norm_sobstv_vect(e)
            for index in range(len(e)):
                e[index] = e[index] / sqrt(norma)
            print("Собственный вектор:")
            print(e)
            h = [x.conjugate() for x in e]
            print("Сопряженный вектор:")
            print(h)
            e_n1 = copy.deepcopy(e)
            h_n1 = copy.deepcopy(h)

            E_c_P = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "E_c_P"]
            E_s_P = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "E_s_P"]
            E_s = infos[func_second_num_for_D][round(sigma1_for2, 2)][
                "E_s"]
            E_c = infos[func_second_num_for_D][round(sigma1_for2, 2)][
                "E_c"]
            tmp = infos[func_second_num_for_D][round(sigma1_for2, 2)][
                "tmp"]
            tmp2 = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "tmp2"]
            eOmega = copy.deepcopy(e_n1)
            for inde in range(5):
                if inde != func_second_num_for_D:
                    eOmega[inde] = eOmega[inde] / pow(omega_1[inde],
                                                      2)
            koef = mu * (E_s_P - complex(0, 1) * E_c_P)
            fEps1 = koef * eOmega
            right_side = calculate_scalar_dot(fEps1, h_n1)
            matr_shtrih_n1 = P_matr_shtrih(sigma1_for2, omega_1, mu,
                                           E_s, E_c, tmp, tmp2,
                                           func_second_num_for_D)
            Ae = matr_shtrih_n1.dot(e_n1)
            left_side = calculate_scalar_dot(Ae, h_n1)
            lambda1 = right_side / left_side
            print(f'func {func_second_num_for_D} lambda1 = ', lambda1)
            F = []
            F.append(complex(
                f_ii(sigma1_for2 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V1, V1_strih, V1_two_strih)))
            F.append(complex(
                f_ii(sigma1_for2 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V2, V2_strih, V2_two_strih)))
            F.append(complex(
                f_ii(sigma1_for2 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V3, V3_strih, V3_two_strih)))
            F.append(complex(
                f_ii(sigma1_for2 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V4, V4_strih, V4_two_strih)))
            F.append(complex(
                f_ii(sigma1_for2 - tmp2, beta, coef, eOmega, tmp, E_c,
                     E_s, V5, V5_strih, V5_two_strih)))
            for inde in range(5):
                if inde != func_second_num_for_D:
                    F[inde] = F[inde] / pow(omega_1[inde], 2)
            right_side = calculate_scalar_dot(F, h_n1)
            D22 = right_side / left_side
            print(f'func D22 = ', D22)
            if print_info:
                plt.text(-2.0, 242.0, f'D22={np.round(D22, 20)}')

            V0_n1 = lambda x: e_n1[0] * V1(x) + e_n1[1] * V2(x) + \
                              e_n1[2] * V3(x) + e_n1[3] * V4(x) + \
                              e_n1[4] * V5(x)
            V0_sopr_n1 = lambda x: h_n1[0] * V1(x) + h_n1[1] * V2(x) + \
                                   h_n1[2] * V3(x) + h_n1[3] * V4(x) + \
                                   h_n1[4] * V5(x)
            V0_strih_n1 = lambda x: e_n1[0] * V1_strih(x) + e_n1[
                1] * V2_strih(x) + e_n1[2] * V3_strih(x) + e_n1[
                                        3] * V4_strih(x) + e_n1[
                                        4] * V5_strih(x)
            V0_strih_sopr_n1 = lambda x: h_n1[0] * V1_strih(x) + h_n1[
                1] * V2_strih(x) + h_n1[2] * V3_strih(x) + h_n1[
                                             3] * V4_strih(x) + h_n1[
                                             4] * V5_strih(x)
            V0_two_strih_n1 = lambda x: e_n1[0] * V1_two_strih(x) + \
                                        e_n1[1] * V2_two_strih(x) + \
                                        e_n1[2] * V3_two_strih(x) + \
                                        e_n1[3] * V4_two_strih(x) + \
                                        e_n1[4] * V5_two_strih(x)
            V0_two_strih_sopr_n1 = lambda x: h_n1[0] * V1_two_strih(
                x) + h_n1[1] * V2_two_strih(x) + h_n1[
                                                 2] * V3_two_strih(
                x) + h_n1[3] * V4_two_strih(x) + h_n1[
                                                 4] * V5_two_strih(x)

            tmp_n = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "tmp"]
            tmp2_n = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "tmp2"]
            tmp_n1 = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "tmp2"]
            tmp2_n1 = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "tmp2"]
            E_c_n = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "E_c"]
            E_s_n = \
                infos[func_first_num_for_D][round(sigma1_for1, 2)][
                    "E_s"]
            E_c_n1 = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "E_c"]
            E_s_n1 = \
                infos[func_second_num_for_D][round(sigma1_for2, 2)][
                    "E_s"]

            eOmega = copy.deepcopy(e_n)
            Ae = matr_shtrih_n.dot(eOmega)
            left_side = calculate_scalar_dot(Ae, h_n)

            F = []
            F.append(complex(
                f_ij(sigma1_for1 - tmp2_n, sigma1_for2 - tmp2_n1,
                     tmp_n, E_c_n, E_s_n, V0_n1, V0_sopr_n,
                     V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
                     V0_two_strih_sopr_n, V1, V1_strih,
                     V1_two_strih)))
            F.append(complex(
                f_ij(sigma1_for1 - tmp2_n, sigma1_for2 - tmp2_n1,
                     tmp_n, E_c_n, E_s_n, V0_n1, V0_sopr_n,
                     V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
                     V0_two_strih_sopr_n, V2, V2_strih,
                     V2_two_strih)))
            F.append(complex(
                f_ij(sigma1_for1 - tmp2_n, sigma1_for2 - tmp2_n1,
                     tmp_n, E_c_n, E_s_n, V0_n1, V0_sopr_n,
                     V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
                     V0_two_strih_sopr_n, V3, V3_strih,
                     V3_two_strih)))
            F.append(complex(
                f_ij(sigma1_for1 - tmp2_n, sigma1_for2 - tmp2_n1,
                     tmp_n, E_c_n, E_s_n, V0_n1, V0_sopr_n,
                     V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
                     V0_two_strih_sopr_n, V4, V4_strih,
                     V4_two_strih)))
            F.append(complex(
                f_ij(sigma1_for1 - tmp2_n, sigma1_for2 - tmp2_n1,
                     tmp_n, E_c_n, E_s_n, V0_n1, V0_sopr_n,
                     V0_strih_n1, V0_strih_sopr_n, V0_two_strih_n1,
                     V0_two_strih_sopr_n, V5, V5_strih,
                     V5_two_strih)))
            for inde in range(5):
                if inde != func_first_num_for_D:
                    F[inde] = F[inde] / pow(omega_1[inde], 2)
            right_side = calculate_scalar_dot(F, h_n)
            D21 = right_side / left_side
            print(f'D21 = ', D21)
            if print_info:
                plt.text(-2.0, 260.0,
                         f'D21={np.round(D21, 20)}')

            eOmega = copy.deepcopy(e_n1)
            Ae = matr_shtrih_n1.dot(eOmega)
            left_side = calculate_scalar_dot(Ae, h_n1)

            F = []
            F.append(complex(
                f_ij(sigma1_for2 - tmp2_n1, sigma1_for1 - tmp2_n,
                     tmp_n1, E_c_n1, E_s_n1, V0_n, V0_sopr_n1,
                     V0_strih_n, V0_strih_sopr_n1, V0_two_strih_n,
                     V0_two_strih_sopr_n1, V1, V1_strih,
                     V1_two_strih)))
            F.append(complex(
                f_ij(sigma1_for2 - tmp2_n1, sigma1_for1 - tmp2_n,
                     tmp_n1, E_c_n1, E_s_n1, V0_n, V0_sopr_n1,
                     V0_strih_n, V0_strih_sopr_n1, V0_two_strih_n,
                     V0_two_strih_sopr_n1, V2, V2_strih,
                     V2_two_strih)))
            F.append(complex(
                f_ij(sigma1_for2 - tmp2_n1, sigma1_for1 - tmp2_n,
                     tmp_n1, E_c_n1, E_s_n1, V0_n, V0_sopr_n1,
                     V0_strih_n, V0_strih_sopr_n1, V0_two_strih_n,
                     V0_two_strih_sopr_n1, V3, V3_strih,
                     V3_two_strih)))
            F.append(complex(
                f_ij(sigma1_for2 - tmp2_n1, sigma1_for1 - tmp2_n,
                     tmp_n1, E_c_n1, E_s_n1, V0_n, V0_sopr_n1,
                     V0_strih_n, V0_strih_sopr_n1, V0_two_strih_n,
                     V0_two_strih_sopr_n1, V4, V4_strih,
                     V4_two_strih)))
            F.append(complex(
                f_ij(sigma1_for2 - tmp2_n1, sigma1_for1 - tmp2_n,
                     tmp_n1, E_c_n1, E_s_n1, V0_n, V0_sopr_n1,
                     V0_strih_n, V0_strih_sopr_n1, V0_two_strih_n,
                     V0_two_strih_sopr_n1, V5, V5_strih,
                     V5_two_strih)))
            for inde in range(5):
                if inde != func_second_num_for_D:
                    F[inde] = F[inde] / pow(omega_1[inde], 2)
            right_side = calculate_scalar_dot(F, h_n1)
            D12 = right_side / left_side
            print(f'D12 = ', D12)
            if print_info:
                plt.text(-2.0, 270.0,
                         f'D12={np.round(D12, 20)}')

            print((D11.real * D22.real) - (D12.real * D21.real))

        plt.plot(a0[0], bigOmega[0])
        plt.plot(a0[1], bigOmega[1])
        plt.plot(a0[2], bigOmega[2])
        plt.plot(a0[3], bigOmega[3])
        plt.plot(a0[4], bigOmega[4])
        plt.scatter(X, Y)
        plt.ylabel('omega')
        plt.xlabel('a0')
        plt.ylim(0, 100)
        plt.xlim(0, 5)

        lines = []
        color = ['blue', 'red', 'green', 'm', 'red', 'b']
        for i in range(5):
            line, = plt.plot(a0[i], bigOmega[i], label=f'{i}',
                             color=color[i], zorder=3)
            lines.append(line)
        plt.scatter(X, Y, zorder=4)
        hits_12 = find_curves_intersection(a0[0], bigOmega[0],
                                           a0[1], bigOmega[1])
        for a0_int, omega_int in hits_12:
            print(f"Пересечение кривых 1 и 2: a0={a0_int:.6g}, "
                  f"omega={omega_int:.6g}")
            plt.scatter(a0_int, omega_int, color='black', s=70,
                        zorder=5, marker='o')
        plt.ylabel('omega')
        plt.xlabel('a0')
        plt.ylim(0, 20)
        plt.xlim(0, 1)
        if hits_12:
            max_a0 = max(p[0] for p in hits_12)
            max_om = max(p[1] for p in hits_12)
            plt.xlim(0, max(1.0, max_a0 * 1.15))
            plt.ylim(0, max(20.0, max_om * 1.15))
        ax = plt.gca()
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        fill_curve_regions(ax, a0, bigOmega, xlim, ylim)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        # plt.legend()

        annot = ax.annotate(
            "",
            xy=(0, 0),
            xytext=(12, 12),
            textcoords="offset points",
            bbox=dict(boxstyle="round", fc="w", alpha=0.9),
            arrowprops=dict(arrowstyle="->"),
        )
        annot.set_visible(False)

        def on_hover(event):
            if event.inaxes != ax:
                if annot.get_visible():
                    annot.set_visible(False)
                    ax.figure.canvas.draw_idle()
                return
            found = False
            for line in lines:
                cont, ind = line.contains(event)
                if not cont:
                    continue
                idx = ind["ind"][0]
                omega = float(line.get_ydata()[idx])
                sig = float(sigma_massiv[idx])
                annot.xy = (line.get_xdata()[idx], omega)
                annot.set_text(f"Ω-σ = {omega - sig:.6g}\nΩ ="
                               f" {omega:.6g}\nσ = {sig:.4g}")
                annot.set_visible(True)
                found = True
                break
            if not found and annot.get_visible():
                annot.set_visible(False)
            ax.figure.canvas.draw_idle()

        ax.figure.canvas.mpl_connect("motion_notify_event", on_hover)
        print('a0 size:', len(a0), ' / ', len(a0[0]))
        print('bigOmega size:', len(bigOmega), ' / ',
              len(bigOmega[0]))
        print(min(dets))
        print(max(dets))

        plt.grid(True, color='#4d4d4d')
        if print_info:
            plt.text(32.0, 200.0, f'd={d}')
            plt.text(32.0, 190.0, f'h1={h1}')
            plt.text(32.0, 180.0, f'l1={l1}')
            plt.text(32.0, 170.0, f'l={l}')
            plt.text(32.0, 160.0, f'D={D}')
            plt.text(32.0, 150.0, f'mu={mu}')
            plt.text(32.0, 140.0, f'delta={delta}')
            plt.text(32.0, 130.0, f'p={p}')
            plt.text(32.0, 120.0, f'alpha={alpha}')
            plt.text(32.0, 110.0, f'a1={a1}')
            plt.text(32.0, 100.0, f'b1={b1}')
        plt.show()

        # plt.plot(sigma_massiv, E_c_massiv, 'blue')
        # plt.plot(sigma_massiv, E_s_massiv, 'red')
        # plt.legend(('Ec', 'Es'))
        # plt.grid(True, color='#4d4d4d')
        # plt.show()
    except Exception as ex:
        warnings.warn(
            message=f"d={d},h1={h1},l1={l1},l={l},D={D},mu={mu},"
                    f"delta={delta},p={p},alpha={alpha},a1={a1},"
                    f"b1={b1}, {ex}")
