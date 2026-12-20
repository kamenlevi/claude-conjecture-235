#!/usr/bin/env python3
import sys
cnt_path = sys.argv[1]
n = 0
buf = []
for line in sys.stdin:
    buf.append(line)
    if len(buf) == 4:
        if buf[0].startswith("@") and buf[2].startswith("+") and len(buf[1]) == len(buf[3]):
            sys.stdout.writelines(buf)
            n += 1
        buf = []
with open(cnt_path, "w") as f:
    f.write(f"{n}\n")
