"""Laboratory 3.2: Add, remove and count items in a list."""

samples = ["S1", "S2"]
samples.append("S3")
samples.extend(["S4", "S5"])
print(samples)

removed = samples.pop() # Remove the last item
print(removed)
del samples[0]          # Delete the first item
print(samples.count("S2"))
print(len(samples))

samples.reverse()
print(samples)
