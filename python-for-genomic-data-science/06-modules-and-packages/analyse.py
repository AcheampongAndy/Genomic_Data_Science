"""Laboratory 6.1: Save a useful DNA function in a module."""

import dna_tools

print(dna_tools.gc_content("ATGC"))

# Another way: import only the function.
from dna_tools import gc_content

print(gc_content("ATGC"))
