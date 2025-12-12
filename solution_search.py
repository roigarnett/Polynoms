from tqdm import tqdm
from sympy import isprime
import math


def build_p_database(limit):
    p_database = dict()
    for i in range(1, limit):
        for j in range(i + 1, limit, 2):
            p = i ** 2 + j ** 2
            if p % 4 == 1 and isprime(p):
                p_database[p] = (i, j)

    return p_database


def nck(n, k):
    return math.factorial(n) // (math.factorial(k) * math.factorial(n - k))


def main():
    # don't search for L0 values with a large number of factors
    l0_factors_threshold = 5

    primes = build_p_database(limit=30)
    print(f"found {len(primes)} numbers consisting of the sum of two squares!")
    prime_list = list(primes.keys())

    l0 = 1
    index = 0
    index_stack = []

    # a stack of gaussian factor combination lists
    gaussian_factor_combinations = [[complex(1, 0)]]

    bar = tqdm(total=sum([nck(len(primes), k) for k in range(1, l0_factors_threshold + 1)]))
    while True:
        # set a cap to the number of allowed factors
        if len(index_stack) >= l0_factors_threshold:
            # remove last added index
            i = index_stack.pop()
            l0 //= prime_list[i]
            gaussian_factor_combinations.pop()

            # now we continue from the next index on the line
            index = i + 1
        if index == len(primes):
            if index_stack[-1] == len(primes) - 1:
                # in this case, we must remove two indices
                i = index_stack.pop()
                l0 //= prime_list[i]
                gaussian_factor_combinations.pop()

                if len(index_stack) == 0:
                    # we are done!
                    break

            # remove another index
            i = index_stack.pop()
            l0 //= prime_list[i]
            gaussian_factor_combinations.pop()

            # now we continue from the next index on the line
            index = i + 1

        # Add the new index
        index_stack.append(index)
        p = prime_list[index]
        l0 *= p
        a, b = primes[p]

        # calculate new gaussian factor combinations
        new_gaussian_factor_combinations = []
        for z in gaussian_factor_combinations[-1]:
            new_gaussian_factor_combinations.append(z * complex(a, b))
            new_gaussian_factor_combinations.append(z * complex(a, -b))

        # If we have enough combinations - search for L1!
        # notice that half the combinations are duplicate ones and we don't use them
        effective_length = len(new_gaussian_factor_combinations) // 2
        if effective_length >= 8:
            values = [(int(z.real) ** 2 - int(z.imag) ** 2) ** 2 for z in new_gaussian_factor_combinations[:effective_length]]

            counts = dict()
            for i in range(len(values)):
                for j in range(i + 1, len(values)):
                    x = values[i] + values[j]
                    counts[x] = counts.get(x, 0) + 1
                    if counts[x] == 2:
                        print(f"Found level 4 solution! L0 = {l0}, L1 = {x}, number of factors = {len(index_stack)}")
                    if counts[x] == 3:
                        print(f"We are close! L0 = {l0}, L1 = {x}, number of factors = {len(index_stack)}")
                    if counts[x] > 4:
                        print(f"Found solution! L0 = {l0}, L1 = {x}, number of factors = {len(index_stack)}")
                        for z in new_gaussian_factor_combinations:
                            print(int(z.real), int(z.imag))
                        for k in index_stack:
                            print(prime_list[k], primes[prime_list[k]])

        gaussian_factor_combinations.append(new_gaussian_factor_combinations)
        index += 1

        bar.update(1)


if __name__ == '__main__':
    main()
