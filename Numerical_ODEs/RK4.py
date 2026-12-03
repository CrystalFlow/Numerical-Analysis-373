import sympy as sp
import matplotlib.pyplot as plt

t = sp.Symbol('t')
y = sp.Symbol('y')

"""
User Inputs
"""
#f(t, y), right side of the ODE y' = f(t, y)
function = y - sp.sin(t) - sp.cos(t)
#Initial time
t_0 = 0
#Initial condition, y(t_0)
y_0 = 1
#Final time
T = 10
#Number of steps (h = 0.1)
N = [100]
#Exact solution y(t), used for the error calculation
exact_solution = sp.cos(t)
#Step counts to draw on the plot
plot_N = [100]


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


    #Plot of the solution on [t_0, T]
    exact_f = sp.lambdify(t, exact_solution, "numpy")
    t_dense = [t_0 + (T - t_0) * i / 400 for i in range(401)]
    plt.plot(t_dense, [float(exact_f(x)) for x in t_dense], "k-", label="Exact solution")
    for steps in plot_N:
        ts, ys = RK4(function, t_0, y_0, T, steps)
        plt.plot([float(x) for x in ts], [float(v) for v in ys], "o--", markersize=4,
                 label=f"RK4, N = {steps} (h = {(T - t_0) / steps:g})")
    plt.xlabel("t")
    plt.ylabel("y(t)")
    plt.title("RK4 vs. exact solution")
    plt.legend()
    plt.grid(True)
    plt.show()
