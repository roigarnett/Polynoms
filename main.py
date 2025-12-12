from sympy import symbols, Eq, solve, expand, factor

# n is the order of the equation.
# for example, for n = 1, the equation is X^2 - L0^2
# and for n = 2, the equation is (X^2 - L0)^2 - L1^2
n = 3


def G(Y, sign=1, Ls=None):
    if Ls is None:
        symbols_string = ''
        for i in range(n):
            symbols_string += ' L{}'.format(i)
        Ls = symbols(symbols_string, integer=True)

    expr = Y - Ls[0]
    for i in range(1, n - 1):
        expr = expr ** 2 - Ls[i]

    expr += sign * Ls[-1]

    return expr, Ls


def H(Y, base_name):
    symbols_string = ''
    for i in range(2 ** (n - 2)):
        symbols_string += ' {}{}'.format(base_name, i)

    As = symbols(symbols_string, integer=True)
    expr = 1
    for Ai in As:
        expr *= (Y - Ai)

    return expr, As


def get_coefficients(expr, variable):
    power = 2 ** (n - 2)
    expanded = expand(expr)
    coefficients = [expanded.coeff(variable, i) for i in range(power + 1)]
    return coefficients


def main():
    # We want to analyze the function F(X) = (X^2 - L0)^2 - L1^2 ...
    # We first define Y = X^2
    Y = symbols('Y', integer=True)

    print("Calculating functions")
    # We define F(Y) = G+(Y) * G-(Y)
    # Where G+(Y) = X^2 - L0 + L1
    # And G-(Y) = X^2 - L0 - L1
    gp, Ls = G(Y, sign=1)
    gm, _ = G(Y, sign=-1)
    
    # H is just a factorization of the form (Y - a0)(Y - a1)(Y - a2)...
    # We will define G+(Y) = H1(Y), G-(Y) = H2(Y)
    h1, a = H(Y, base_name='a')
    h2, b = H(Y, base_name='b')

    print("Calculating coefficients")
    # Calculate Y's coefficients for each function - we then compare them and get equations for L, a, b
    gp_coefficients = get_coefficients(gp, Y)
    gm_coefficients = get_coefficients(gm, Y)
    h1_coefficients = get_coefficients(h1, Y)
    h2_coefficients = get_coefficients(h2, Y)

    # First, use the equations to find L
    # Notice there is a symmetry between a and b, so we calculate and keep both solutions
    L_solutions_a = dict()
    L_solutions_b = dict()
    var_index = 0
    coefficient_index = len(gp_coefficients) - 2
    while var_index < n - 2:
        variable = Ls[var_index]

        expression = h1_coefficients[coefficient_index] - gp_coefficients[coefficient_index]
        expression = expression.subs(L_solutions_a, simultaneous=True)

        L_solutions_a[variable] = solve([expression], variable, simplify=False)[variable]
        print("Found {}: {}".format(variable,  L_solutions_a[variable]))

        expression = h2_coefficients[coefficient_index] - gm_coefficients[coefficient_index]
        expression = expression.subs(L_solutions_b, simultaneous=True)

        L_solutions_b[variable] = solve([expression], variable, simplify=False)[variable]
        print("Found {}: {}".format(variable,  L_solutions_b[variable]))

        coefficient_index -= 2 ** var_index
        var_index += 1

    variable = Ls[var_index]
    expression = h1_coefficients[0] + h2_coefficients[0] - (gp_coefficients[0] + gm_coefficients[0])
    expression = expression.subs(L_solutions_a, simultaneous=True)
    L_solutions_a[variable] = solve([expression], variable, simplify=False)[variable]
    print("Found {}: {}".format(variable, L_solutions_a[variable]))

    expression = h1_coefficients[0] + h2_coefficients[0] - (gp_coefficients[0] + gm_coefficients[0])
    expression = expression.subs(L_solutions_b, simultaneous=True)
    L_solutions_b[variable] = solve([expression], variable, simplify=False)[variable]
    print("Found {}: {}".format(variable, L_solutions_b[variable]))

    var_index += 1
    variable = Ls[var_index]
    expression = h1_coefficients[0] - gp_coefficients[0]
    expression = expression.subs(L_solutions_a, simultaneous=True)
    L_solutions_a[variable] = solve([expression], variable, simplify=False)[variable]
    print("Found {}: {}".format(variable, L_solutions_a[variable]))

    expression = h2_coefficients[0] - gm_coefficients[0]
    expression = expression.subs(L_solutions_b, simultaneous=True)
    L_solutions_b[variable] = solve([expression], variable, simplify=False)[variable]
    print("Found {}: {}".format(variable, L_solutions_b[variable]))

    #
    # Now that we have the solutions for L, use them to calculate the remaining expressions for a and b
    expressions = []
    for i in range(len(h1_coefficients)):
        expression = h1_coefficients[i] - gp_coefficients[i]
        expression = expression.subs(L_solutions_a, simultaneous=True)
        expression = factor(expression)
        if not expression == 0:
            expressions.append(expression)

        expression = h2_coefficients[i] - gm_coefficients[i]
        expression = expression.subs(L_solutions_b, simultaneous=True)
        expression = factor(expression)
        if not expression == 0:
            expressions.append(expression)

        if i > 0:
            expression = h1_coefficients[i] - h2_coefficients[i]
            expression = expression.subs(L_solutions_a, simultaneous=True)
            expression = factor(expression)
            if not expression == 0:
                expressions.append(expression)

    print("After resolving L, the following expressions remain:")
    for expression in expressions:
        print(expression)


if __name__ == '__main__':
    main()
