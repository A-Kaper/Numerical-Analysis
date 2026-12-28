import numpy as np 
import sympy as sp 
u, v = sp.symbols('u v')
F = sp.Matrix(
    [sp.Rational(1, 5)*u**2 + v - sp.Rational(3, 10), 
     u - sp.Rational(1, 5)*v**2 - sp.Rational(2,5)]
    )
def NewtonsMethod(X_p, func, max_iterations):     
    global k
    vars_vec = [u, v]
    X_p = sp.Matrix(X_p).evalf()
    J = func.jacobian(vars_vec)
    k = 1
    tolerance = 10**(-7)
    while k <= max_iterations: 
        subs_dict = dict(zip(vars_vec, X_p))
        # We choose to numerically evaluate the function and Jacobian rather than evaluating them exactly to increase the speed of the algorithm.
        F_val = func.subs(subs_dict).evalf()
        J_val = J.subs(subs_dict).evalf()
        if abs(J_val.det()) < 10**(-14): # We cannot use det(J) = 0 because the determinant is computed numerically rather than exactly. 
            print("Method does not converge because Jacobian is not invertible when using this initial guess.")
            return None 
        J_inv = J_val.inv()
        X_kp1 = X_p - J_inv * F_val
        if (X_kp1 - X_p).norm(sp.oo) < tolerance: 
            roundedX = X_kp1.applyfunc(lambda x: x.round(10))
            print(f"Answer found: {roundedX}")
            return
        else:
            X_p = X_kp1
            k += 1 
    print("Maximum number of iterations reached. Newton's method did not converge with this initial guess.")