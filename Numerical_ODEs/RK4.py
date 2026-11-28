import sympy as sp

t = sp.Symbol('t')
y = sp.Symbol('y')

"""
User Inputs
"""
#f(t, y), right side of the ODE y' = f(t, y)
function = 10 - y**2 / 20
#Initial time
t_0 = 0
#Initial condition, y(t_0)
y_0 = 0
#Final time
T = 1
#Number of steps
N = [10, 100, 1000]
#Exact solution y(t), used for the error calculation
exact_solution = 10 * sp.sqrt(2) * sp.tanh(t / sp.sqrt(2))


#Fourth Order Runge-Kutta Method
def RK4(f, t_0, y_0, T, steps):
    h = (T - t_0) / steps # Step Length
    t_k = t_0
    y_k = y_0
    ts = [t_k]
    ys = [y_k]

    for k in range(steps):
        k_1 = f.subs({t: t_k, y: y_k}).evalf()                              # Slope at the start
        k_2 = f.subs({t: t_k + h / 2, y: y_k + (h / 2) * k_1}).evalf()      # Slope at the midpoint, using k_1
        k_3 = f.subs({t: t_k + h / 2, y: y_k + (h / 2) * k_2}).evalf()      # Slope at the midpoint, using k_2
        k_4 = f.subs({t: t_k + h, y: y_k + h * k_3}).evalf()                # Slope at the end, using k_3
        y_k = y_k + (h / 6) * (k_1 + 2 * k_2 + 2 * k_3 + k_4)               # Weighted average of the slopes
        t_k = t_0 + (k + 1) * h
        ts.append(t_k)
        ys.append(y_k)

    return ts, ys

if __name__ == "__main__":
    print("Approximations: ")
    approximations = []
    for steps in N:
        ts, ys = RK4(function, t_0, y_0, T, steps)
        approximations.append(ys[-1])
        print(f"N = {steps}, h = {(T - t_0) / steps}: y({T}) ≈ {ys[-1]}")
    print()


    #Error
    print("Errors, | y(T) - y_N |: ")
    exact = exact_solution.subs(t, T).evalf()
    print(f"Exact calculation: {exact}")
    errors = []
    for index, steps in enumerate(N):
        error = abs(approximations[index] - exact)
        errors.append(error)
        print(f"N = {steps}: Error = {error}")
    print()


    #Error verification
    print("C*h^4, convergence, verification (C = error / h^4): ")
    for index, steps in enumerate(N):
        h = (T - t_0) / steps
        print(f"N = {steps}, h = {h}: C ≈ {errors[index] / h**4}")
    print()
