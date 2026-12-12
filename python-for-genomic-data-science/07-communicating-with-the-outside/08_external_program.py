"""Laboratory 7.8: Run an external program from Python."""

import subprocess

result = subprocess.run(["ls", "-l"], check=True)
print("Return code:", result.returncode)
