"""Laboratory 2.10: Format numerical and text output."""

gc = 53.12589
print("GC content: %.2f%%" % gc)  # Older formatting style
print(f"GC content: {gc:.2f}%")  # Python 3 f-string
print("%4d" % 12)                # Width of four characters
print("%e" % 0.000002)           # Scientific notation
print("%o %x" % (10, 10))        # Octal and hexadecimal
print("Sequence: %s" % "ATGC")   # String substitution
