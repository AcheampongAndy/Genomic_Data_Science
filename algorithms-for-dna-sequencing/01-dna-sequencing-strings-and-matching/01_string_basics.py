#!/usr/bin/env python3
"""Work with DNA as a string. Independent practice example."""

seq = "TACGGTACA"
print("Length:", len(seq))
print("First and last:", seq[0], seq[-1])
print("Prefix:", seq[:3])
print("Suffix:", seq[-3:])
print("Substring:", seq[2:6])
print("Join:", seq[:3] + seq[3:])
print("Contains GGT:", "GGT" in seq)
