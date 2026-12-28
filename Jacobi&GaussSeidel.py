import numpy as np 

def Jacobi(T, c):
    x_k = np.array([[0], [0], [0]])
    for k in range(26): 
        x_kplus1 = T @ x_k + c # The actual iteration scheme
        diff = np.linalg.norm(x_kplus1 - x_k)
        x_k = x_kplus1
        if diff < 10**-6: # We are defining 10^-6 to be our tolerance
            print(f"Converges with x = {x_kplus1}") 
            return 
    print("Failed to converge after 25 iterations.") # Note that this is only triggered if we do not converge within the 25 iterations.

def GaussSeidel(T, c): 
    x_k = np.array([[0], [0], [0]])
    for k in range(30): 
        x_kplus1 = T @ x_k + c 
        diff = np.linalg.norm(x_kplus1 - x_k) 
        x_k = x_kplus1
        if diff < 10**-6: 
            print(f"Converges at step {k}.")
            return 
    print("Failed to converge after 30 iterations.")