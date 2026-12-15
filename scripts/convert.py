import os
import subprocess
import sys

from data import LIBS, ROOT, caller_events, converter, raw, sensitivity_analyses

for base in [ROOT] + sensitivity_analyses():
    tools = os.path.join(base, "tools")
    for tool in sorted(d for d in os.listdir(tools) if os.path.isdir(os.path.join(tools, d))):
        for lib, _, _ in LIBS:
            if os.path.isdir(raw(lib, tool, base)):
                subprocess.run([sys.executable, "-B", converter(tool, base), raw(lib, tool, base), lib, caller_events(lib, tool, base)], check=True)
                print(os.path.relpath(caller_events(lib, tool, base), ROOT).replace("\\", "/"))
