"""Laboratory 3.3: Copy, concatenate and replace list elements."""

bases = ["A", "C", "G", "T"]
copy_bases = bases[:]
copy_bases[0:2] = ["N"]
print(bases)       # Original stays unchanged
print(copy_bases)  # ['N', 'G', 'T']
print(bases + ["N"])
copy_bases[:] = []
print(copy_bases)  # []
