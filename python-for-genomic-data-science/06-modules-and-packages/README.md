# Section 6: Modules and Packages

Modular software organisation

[Return to the complete tutorial](../README.md)

**Learning objectives:** Separate computational functions from calling scripts and explain module imports and package namespaces.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 6.1: Save a useful DNA function in a module

**Objective.** Save a GC content function in a module and call it from another Python file. Try importing the entire module and importing just the function.

**Conceptual foundations and methodology.** Importing a module gives access to definitions stored in another file. A qualified call such as `dna_tools.gc_content()` retains the module namespace; `from dna_tools import gc_content` binds the function name directly. Both use the same implementation, which divides by full sequence length.

**Implementation:** [analyse.py](analyse.py) and [dna_tools.py](dna_tools.py)

```python
"""Save a useful DNA function in a module."""

import dna_tools

print(dna_tools.gc_content("ATGC"))

# Another way: import only the function.
from dna_tools import gc_content

print(gc_content("ATGC"))
```

Supporting module:

```python
"""Reusable DNA functions for Problem 6.1."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/analyse.py
```

**Example output**

```text
50.0
50.0
```

**Independent exercise.** Add a sequence-length function to `dna_tools.py` and import it using both approaches.

### Laboratory 6.2: Find where Python looks for modules

**Objective.** Display the locations where Python searches for modules using sys.path.

**Conceptual foundations and methodology.** `sys.path` is the ordered list of locations consulted when Python resolves imports. Its contents depend on the interpreter, environment and script location. Prefer a deliberate package structure or virtual environment over modifying the path globally.

**Implementation:** [02_module_search_path.py](02_module_search_path.py)

```python
"""Find where Python looks for modules."""

import sys

print(sys.path)
# If needed, append the actual folder containing your module:
# sys.path.append("/path/to/my/modules")
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/02_module_search_path.py
```

**Example output**

The script prints a list of module search paths. Paths are environment-specific.

**Independent exercise.** Compare the printed search path when running in an activated virtual environment and outside it.

### Laboratory 6.3: Organise reusable code into a package

**Objective.** Place the GC content function inside a bioseq package and import it in a separate script. Test it on GGCA.

**Conceptual foundations and methodology.** A package groups related modules under a common namespace. The `bioseq` directory contains `__init__.py` and `dna_tools.py`; the dotted import identifies a specific module within the package. The GC implementation in this lesson uses the full length as denominator.

**Implementation:** [03_analyse_package.py](03_analyse_package.py) and [bioseq package](bioseq/)

```python
"""Organise reusable code into a package."""

from bioseq.dna_tools import gc_content

print(gc_content("GGCA"))
```

Supporting module:

```python
"""DNA utilities used in Problem 6.3."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/03_analyse_package.py
```

**Example output**

```text
75.0
```

**Independent exercise.** Add a complement function to the package and import it from the analysis script.

