"""Laboratory 4.10: Find prime numbers using a nested loop."""

for number in range(2, 15):
    for divisor in range(2, number):
        if number % divisor == 0:
            break
    else:
        print(number)
