import sympy as sp
import itertools as it

def multi_var_disc_sum(variables, func, limits): # Assuming uniform limits for variables. Will be improved to handle non-uniform limits. 
    if not all(isinstance(lim, int) for lim in limits): 
        raise TypeError("Invalid bounds.")
    elif not all(isinstance(variable, sp.core.symbol.Symbol) for variable in variables): 
        raise TypeError("At least one variable is invalid.")
    g = sp.lambdify(variables, func, modules = 'math')
    domain = range(limits[0], limits[1] + 1)

    return sum(g(*element) for element in it.product(domain, repeat = len(variables)))

# Easier to use if you defined your variables as sp.symbol objects ahead of time. 
